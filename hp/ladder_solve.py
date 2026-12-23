#!/usr/bin/env python3
"""Solve a form-S start in double-double at moderate D: p1's harmonics freed two at a time (#1326).

    python3 ladder_solve.py solve GUESS.npz OUT.npz [--D=46] [--first=3] [--kf=13] [--ks=260] [--threads=2] [--tol=1e-26] [--partial=1]
            [--ref=DELTA --ref_tol=1e-9] [--mutate=none|sign]
    python3 ladder_solve.py walk OUTDIR --states=S1.npz,S2.npz,... --D=65,55,50,46 [--deg=3] [--ks=260] [--threads=2] [--csv=1] [--partial=1]

solve: Newton steps without damping, stopped when a step moves a scaled unknown by more than 1, at the
floor (|F| below 1e-19, steps below 1e-7, no fall by 10 in four steps), or when |F| fails to meet --tol in
40 steps. First harmonics 1 and 3 of p1 are free and 5 to 13 held at the start's values, then two more are freed at a time up
to --kf; those above --kf are zero. OUT.npz is saved only when every stage converges, with one json line in OUT.npz.jsonl: Delta, A = harmonic 1 of p1 times sqrt(D-2), the harmonics, |F| and Delta's gain (its first-order
error is at most gain |F|). --mutate=sign starts from the start with p1's harmonic 1 halved, which must not reach the same
solution. walk: each D from the polynomial in 1/n through the last deg + 1 solved states (second_walk.plain), solved free;
--partial=1 goes on above D 60 with the
last stage that converged. --csv=1 compares Delta with hp/data/delta_all.csv interpolated (the known solution) and exits 1 if it is off by 1e-6.
Double-double is enough where the weakest direction of the Jacobian (harmonic 13's) is above 1e-20: D up to about 60.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from amplitude_curve import C, Curve  # noqa: E402
from form_s import dd_add, held_field, scale_s  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402


def newton(c, z, held=None, tol=1e-23, it_max=40, say=""):
    """undamped Newton at s = 0; held: p1's harmonics 5-13 (two parts) for a solver with kfreeze 3"""
    from multidouble import dd_solve
    L, M, K = c.L, c.M, c.K
    off = np.zeros((2, L))
    if held is not None:
        off[:, 3 * M * K:3 * M * K + M] = held
    zh, zl = z
    big, seen = np.inf, []
    for it in range(it_max + 1):
        f = c.F((zh, zl), 0.0)
        f = dd_add(f[0], f[1], -off[0], -off[1])
        nF = float(np.abs(f[0]).max())
        if not np.isfinite(nF) or nF <= tol or it == it_max:
            break
        seen.append(nF)
        if len(seen) > 8 and big <= 1e-7 and max(seen[-3:]) <= 1e-19 and min(seen[-4:]) > 0.1 * min(seen[:-4]):
            print(f"    {say} it {it}: |F| {nF:.2e} is double-double's floor here (last step {big:.1e})", flush=True)
            return (zh, zl), nF, True
        t0 = time.time()
        J = c.J((zh, zl))
        d = dd_solve(C(J[0]), C(J[1]), C(-f[0]), C(-f[1]))
        zn = dd_add(zh, zl, np.asarray(d[0]), np.asarray(d[1]))
        big = float(np.abs(scale_s(zn[0], c.D, M, K) - scale_s(zh, c.D, M, K)).max())
        print(f"    {say} it {it}: |F| {nF:.2e}, scaled step {big:.1e}, Delta {zn[0][-1]:.13f}, {time.time() - t0:.0f} s", flush=True)
        if not np.isfinite(big) or big > 1.0:
            return z, nF, False
        zh, zl = zn
    return (zh, zl), nF, bool(nF <= tol)


def setup(meta, D, kf, ks, thr, zh):
    c = Curve(meta, D, kf, "p1c", thr, "none", ks)
    c.plan(zh)
    return c


def staged(meta, D, z, kf, ks, thr, tol, first=3, partial=False):
    """free p1's harmonics from first to kf two at a time, those above still held at their current values; with partial, a stage
    that fails after another one passed returns that one (above D 60 double-double cannot free the last ones)"""
    done = None
    M = int(meta["M"])
    for k in range(first, kf + 1, 2):
        c = setup(meta, D, k, ks, thr, z[0])
        rest = tuple(range(k + 2, kf + 1, 2))
        h = held_field([z[0], z[1]] + [np.zeros(len(z[0]))] * 6, M, rest) if rest else None
        z, nF, ok = newton(c, z, None if h is None else np.array([h[0], h[1]]), tol, say=f"to {k}")
        if not ok and done:
            print(f"  harmonics to {k} do not converge: those above {k - 2} stay at the start's values", flush=True)
            return done
        if not ok:
            print(f"  NOT SOLVED with harmonics to {k} free, |F| {nF:.1e}", flush=True)
            return c, z, nF, False
        if partial:
            done = (c, z, nF, True)
        print(f"  harmonics to {k} free: Delta {z[0][-1]:.13f}, A {abs(c.amp(z)[1]):.7f}", flush=True)
    return c, z, nF, True


def finish(c, z, nF, meta, out, extra):
    from multidouble import dd_solve
    J = c.J(z)
    e = np.zeros(c.L)
    e[-1] = 1.0
    gain = float(np.abs(np.asarray(dd_solve(C(J[0].T), C(J[1].T), e, np.zeros(c.L))[0])).sum())
    a = c.amp(z)
    with mp.workdps(40):
        D_str = mp.nstr(mp.mpf(float(z[0][-1])) + mp.mpf(float(z[1][-1])), 30)
    rec = dict(D=c.D_str, M=c.M, kf=c.kw["kfreeze"], ks=c.kw["ks"], Delta=D_str, A=abs(a[1]), h={k: abs(v) for k, v in a.items()}, F=nF, gain=gain,
               utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), **extra)
    m = {k: meta[k] for k in ("M", "nodes", "kt", "kc", "form", "hmob") if k in meta}
    m.update(D=float(c.D), D_str=mp.nstr(c.D, 50), ks=c.kw["ks"], kfreeze=c.kw["kfreeze"], segs=c.segs, F=nF, solved=True, plan_tol=1e-31,
             parts=2, source="ladder_solve.py")
    save_o(out, [z[0], z[1]] + [np.zeros(c.L)] * 6, m)
    with open(out + ".jsonl", "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    print(f"  SOLVED D {c.D_str}: Delta {D_str}, A {rec['A']:.7f}, h3/h1 {rec['h'][3] / rec['h'][1]:.4f}, h13/h1 {rec['h'][13] / rec['h'][1]:.1e}, "
          f"|F| {nF:.1e}, Delta's error by the gain {gain * nF:.1e}", flush=True)
    return D_str


def solve(argv, o):
    z8, meta = load_o(argv[0])
    D = o.get("D", meta["D_str"])
    ks, thr, tol = int(o.get("ks", 260)), int(o.get("threads", 2)), float(o.get("tol", 1e-26))
    z = (np.array(z8[0]), np.array(z8[1]))
    if o.get("mutate") == "sign":
        th = np.pi * np.arange(int(meta["M"])) / int(meta["M"])
        z[0][:len(th)] -= 0.5 * 2 / len(th) * (z[0][:len(th)] @ np.cos(th)) * np.cos(th)
    c, z, nF, ok = staged(meta, D, z, int(o.get("kf", 13)), ks, thr, tol, int(o.get("first", 3)),
                          partial=bool(int(o.get("partial", 0))) and float(D) > 60)
    if not ok:
        return 1
    got = finish(c, z, nF, meta, argv[1], dict(start=os.path.basename(argv[0]), mutate=o.get("mutate", "none")))
    if "ref" in o:
        d = abs(mp.mpf(got) - mp.mpf(o["ref"]))
        ok = d <= mp.mpf(o.get("ref_tol", "1e-9"))
        print(f"  against {o['ref']}: off by {mp.nstr(d, 3)}: {'ok' if ok else 'FAIL'}", flush=True)
        return 0 if ok else 1
    return 0


def stored(D):
    """the known solution's Delta at D: the cubic through the four nearest rows of delta_all.csv"""
    import csv
    rows = [(float(r["D"]), float(r["Delta"])) for r in csv.DictReader(open(os.path.join(HERE, "data", "delta_all.csv"))) if r["Delta"]]
    rows = sorted(set(rows), key=lambda r: abs(r[0] - D))
    pts = {}
    for d, v in rows:
        if all(abs(d - q) > 1e-3 for q in pts):
            pts[d] = v
        if len(pts) == 4:
            break
    return sum(v * np.prod([(D - b) / (a - b) for b in pts if b != a]) for a, v in pts.items())


def walk(argv, o):
    from second_walk import plain
    os.makedirs(argv[0], exist_ok=True)
    sts = [load_o(p) for p in o["states"].split(",")]
    bad = 0
    for D in o["D"].split(","):
        n = float(D) - 2
        use = sorted(sts, key=lambda s: abs(1 / (float(s[1]["D"]) - 2) - 1 / n))[:int(o.get("deg", 3)) + 1]
        z8 = plain(use, D, int(use[0][1]["M"]), len(use[0][1]["nodes"]))
        z = (np.asarray(z8[0]).copy(), np.asarray(z8[1]).copy())
        meta = dict(use[0][1])
        print(f"D {D} from " + ", ".join(f"{float(m['D']):g}" for _, m in use) + f": start Delta {z[0][-1]:.10f}", flush=True)
        c, z, nF, ok = staged(meta, D, z, int(o.get("kf", 13)), int(o.get("ks", 260)), int(o.get("threads", 2)), float(o.get("tol", 1e-26)),
                              partial=bool(int(o.get("partial", 0))) and float(D) > 60)
        if not ok:
            print(f"STOP: D {D} not solved, |F| {nF:.1e}", flush=True)
            return 1
        out = os.path.join(argv[0], f"D{D}.npz")
        got = finish(c, z, nF, meta, out, dict(start="walk"))
        sts.append(load_o(out))
        if int(o.get("csv", 0)):
            d = float(got) - stored(float(D))
            bad += abs(d) > 1e-6
            print(f"  against delta_all.csv: {d:+.1e} {'ok' if abs(d) <= 1e-6 else 'FAIL'}", flush=True)
    return int(bad > 0)


if __name__ == "__main__":
    mp.mp.dps = 50
    pos = [a for a in sys.argv[2:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[2:] if a.startswith("--"))
    sys.exit(dict(solve=solve, walk=walk)[sys.argv[1]](pos, opt))
