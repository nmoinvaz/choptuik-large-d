#!/usr/bin/env python3
"""Delta(D) at complex D = D_re + i y by legs in y, against the cut formulas (#1236).

    python3 hp/complexd_delta.py solve  --Dre=4 --M=32 --state=NPZ --ys=0.0625,0.125 --out=DIR [--conj_at=0.0625]
    python3 hp/complexd_delta.py real   --Dre=4 --M=32 --state=NPZ --out=DIR          (real solves at D_re +- h)
    python3 hp/complexd_delta.py report --csv=A.csv,B.csv [--real=real.json] [--conj=conj.json] [--trunc=4:3.8e-5,5:1.7e-7] [--mutate=N]

solve: from the converged real state (zh, zl of D_re at M) each leg predicts the state by the series in Im D (8 terms)
and runs Newton with the double-double staircase solve (cd.newton_dd_c). A leg whose residual is not finite or above
1e-26 is halved. One CSV row per y, with the formulas at the same D. --conj_at solves that point again from the
conjugate of its prediction at -y.
real: the real solver's Delta at D_re -+ h, h = 1/128 and 1/64, and its central derivative (Richardson).
report: the table of misses (with --trunc, |Delta - f57| must be within 3 times the real solve's truncation at D_re), the Cauchy-Riemann slope, the conjugation check and the controls, which must fire:
mutate=1 conjugates the formula's D (the wrong side of the cut), 2 flips the sign of the slope, 3 compares the conjugate
solve with the unconjugated Delta. Exit 1 when a check fails.
"""
import csv
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("DSS_SOLVER_DIR", os.path.normpath(os.path.join(HERE, "..", "solver")))
import mpmath as mp  # noqa: E402
from hpkernel.driver import make_solver, newton_solve  # noqa: E402

import complexd as cd  # noqa: E402

mp.mp.dps = 50
NL = [0.02, 0.05, 0.1, 0.16, 0.23, 0.3, 0.4, 0.5, 0.6]
F_BAR = 1e-26
COLS = ["D_re", "D_im", "M", "Delta_re", "Delta_im", "F", "step", "formula57_re", "formula57_im", "readme_re", "readme_im",
        "ref57_re", "ref57_im", "newton_steps", "seconds"]


def _load(p):
    return json.load(open(os.path.join(HERE, p)))


F57 = _load("data/delta_formula.json")
REF = _load("data/formula_cut_refit_ns-18.2_K56_allrows.json")
RAT = _load("../solver/data/formula_coefficients.json")


def cheb(D, F):
    """the cut formula at complex D; sqrt(u - 1) sqrt(u + 1) is the root with |zeta| < 1, continued from real D > 3"""
    D = mp.mpmathify(D)
    ns = mp.mpf(F.get("n_s_exact", F["n_s"]))
    u = (2 * (D - 2) - (1 + ns)) / (1 - ns)
    x = 2 * (u - mp.sqrt(u - 1) * mp.sqrt(u + 1)) - 1
    b1 = b2 = mp.mpf(0)
    for c in reversed(F["c"][1:]):
        b1, b2 = 2 * x * b1 - b2 + mp.mpf(c), b1
    return mp.mpf(F["c"][0]) + x * b1 - b2


def rat(D):
    """the README's rational formula in 1/(D - 2)"""
    e = 1 / (mp.mpmathify(D) - 2)
    num = sum(mp.mpf(c) * e**k for k, c in enumerate(RAT["a"]))
    return num / (1 + sum(mp.mpf(c) * e ** (k + 1) for k, c in enumerate(RAT["b"])))


def f57(D):
    return cheb(D, F57)


def ref57(D):
    return cheb(D, REF)


def dd_val(h, lo):
    return mp.mpf(float(h)) + mp.mpf(float(lo))


def make(Dre, M, zh, zl):
    s = make_solver(Dre, M, nodes=NL, kt=36, kc=60, ks=100)
    s.set_segs(s.plan(zh, zl, 1e-32, 0.05))
    return s


def leg(s, ch, cl, e0, e1, nterms):
    """one leg e0 -> e1: (ch, cl, hist, F, prediction) or None when it fails"""
    cd.factor_dd(s, ch, cl, (e0, 0.0))
    Zh, Zl, _ = cd.coefficients_c(s, ch, cl, (e0, 0.0), nterms, 1)
    ph, pl = cd.predict(Zh, Zl, e1 - e0)
    if not np.all(np.isfinite(ph)):
        return None
    zh, zl, hist = cd.newton_dd_c(s, ph, pl, (e1, 0.0))
    fh, fl = s.residual_c(zh, zl, e1, 0.0)
    F = float(np.abs(np.asarray(fh) + np.asarray(fl)).max())
    if not np.isfinite(F) or F > F_BAR:
        return None
    return zh, zl, hist, F, (ph, pl)


def solve(opts):
    Dre, M = float(opts["Dre"]), int(opts.get("M", 32))
    ys = [float(y) for y in opts["ys"].split(",")]
    out = opts["out"]
    conj_at = float(opts["conj_at"]) if "conj_at" in opts else None
    nterms = int(opts.get("nterms", 8))
    d = np.load(opts["state"])
    s = make(Dre, M, d["zh"], d["zl"])
    ch, cl = cd.lift(s, d["zh"], d["zl"])
    _, tail = cd.blocks(s, M)
    path = os.path.join(out, f"cdelta_D{Dre:g}_M{M}.csv")
    fresh = not os.path.exists(path)
    w = open(path, "a", newline="")
    wr = csv.writer(w)
    if fresh:
        wr.writerow(COLS)
    e0, t00 = 0.0, time.time()
    conj_rec = None
    for y in ys:
        t0 = time.time()
        pending = [y]
        while pending:
            e1 = pending[-1]
            r = leg(s, ch, cl, e0, e1, nterms)
            if r is None:
                if e1 - e0 < 1e-3:
                    sys.exit(f"leg {e0} -> {e1} failed at the smallest step")
                pending.append(e0 + (e1 - e0) / 2)
                print(f"  leg {e0} -> {e1} failed, halved", flush=True)
                continue
            zh, zl, hist, F, pred = r
            print(f"  leg {e0:.6g} -> {e1:.6g}: {len(hist)} Newton steps, |F| {F:.2e}", flush=True)
            step, base = e1 - e0, e0
            ch, cl, e0 = zh, zl, e1
            pending.pop()
        re, im = dd_val(ch[tail], cl[tail]), dd_val(ch[tail + 1], cl[tail + 1])
        D = mp.mpc(Dre, y)
        a, b, c = f57(D), ref57(D), rat(D)
        wr.writerow([f"{Dre:g}", y, M, mp.nstr(re, 30), mp.nstr(im, 30), f"{F:.3e}", step, mp.nstr(a.real, 30),
                     mp.nstr(a.imag, 30), mp.nstr(c.real, 30), mp.nstr(c.imag, 30), mp.nstr(b.real, 30),
                     mp.nstr(b.imag, 30), len(hist), f"{time.time() - t0:.0f}"])
        w.flush()
        np.savez(os.path.join(out, f"cstate_D{Dre:g}_M{M}_y{y:g}.npz"), ch=ch, cl=cl)
        print(f"D {Dre:g} + {y:g} i: Delta {mp.nstr(re, 20)} {mp.nstr(im, 20)} i, miss from f57 "
              f"{float(re - a.real):.2e} {float(im - a.imag):.2e}", flush=True)
        if conj_at == y:
            conj_rec = dict(y=y, re=str(re), im=str(im), pred_base=base, step=step)
            ph, pl = cd.conj(s, *pred, M)
            zh2, zl2, hist2 = cd.newton_dd_c(s, ph, pl, (-y, 0.0))
            re2, im2 = dd_val(zh2[tail], zl2[tail]), dd_val(zh2[tail + 1], zl2[tail + 1])
            fh, fl = s.residual_c(zh2, zl2, -y, 0.0)
            conj_rec.update(re2=str(re2), im2=str(im2), steps=len(hist2),
                            F=float(np.abs(np.asarray(fh) + np.asarray(fl)).max()))
            json.dump(conj_rec, open(os.path.join(out, f"conj_D{Dre:g}_M{M}.json"), "w"), indent=1)
            print(f"  conjugate solve at -{y:g}: Delta {mp.nstr(re2, 20)} {mp.nstr(im2, 20)} i, |F| {conj_rec['F']:.2e}",
                  flush=True)
    print(f"done in {time.time() - t00:.0f} s", flush=True)


def real(opts):
    Dre, M = float(opts["Dre"]), int(opts.get("M", 32))
    d = np.load(opts["state"])
    vals = {}
    for h in (1 / 128, 1 / 64):
        for sg in (-1, 1):
            D = Dre + sg * h
            s = make(D, M, d["zh"], d["zl"])
            zh, zl, hist = newton_solve(s, d["zh"], d["zl"], tol=1e-29, it_max=20, verbose=False)
            vals[(h, sg)] = dd_val(zh[-1], zl[-1])
            print(f"real D {D}: {len(hist)} steps, |F| {hist[-1]['F']:.2e}, Delta {mp.nstr(vals[(h, sg)], 22)}", flush=True)
    c = {h: (vals[(h, 1)] - vals[(h, -1)]) / (2 * h) for h in (1 / 128, 1 / 64)}
    deriv = (4 * c[1 / 128] - c[1 / 64]) / 3
    json.dump(dict(Dre=Dre, M=M, central={str(h): str(v) for h, v in c.items()}, deriv=str(deriv)),
              open(os.path.join(opts["out"], f"real_deriv_D{Dre:g}_M{M}.json"), "w"), indent=1)
    print(f"dDelta/dD at D {Dre:g}, M {M}: {mp.nstr(deriv, 18)}", flush=True)


def report(opts):
    mut = int(opts.get("mutate", 0))
    rows = []
    for p in opts["csv"].split(","):
        rows += list(csv.DictReader(open(p)))
    ok = True
    trunc = {float(k): float(v) for k, v in (kv.split(":") for kv in opts.get("trunc", "").split(",") if kv)}
    print("D_re  D_im      M  |F|      step    Delta (re, im)                      miss f57 (re, im)     miss rat (re, im)")
    for r in rows:
        D = mp.mpc(float(r["D_re"]), float(r["D_im"]))
        z = mp.mpc(mp.mpf(r["Delta_re"]), mp.mpf(r["Delta_im"]))
        a = mp.mpc(mp.mpf(r["formula57_re"]), mp.mpf(r["formula57_im"]))
        if mut == 1:
            a = f57(mp.conj(D))
        c = mp.mpc(mp.mpf(r["readme_re"]), mp.mpf(r["readme_im"]))
        print(f"{r['D_re']:>4} {float(r['D_im']):<9.6g} {r['M']:>3} {r['F']:>9} {float(r['step']):<7.4g} "
              f"{mp.nstr(z.real, 14)} {mp.nstr(z.imag, 10):>14}  {float((z - a).real):+.2e} {float((z - a).imag):+.2e}  "
              f"{float((z - c).real):+.2e} {float((z - c).imag):+.2e}")
        ok = ok and float(r["F"]) <= F_BAR
        if trunc:
            ok = ok and abs(z - a) <= 3 * trunc[float(r["D_re"])]
    if "conj" in opts:
        c = json.load(open(opts["conj"]))
        dd = max(abs(mp.mpf(c["re2"]) - mp.mpf(c["re"])), abs(mp.mpf(c["im2"]) + mp.mpf(c["im"])))
        if mut == 3:
            dd = max(abs(mp.mpf(c["re2"]) - mp.mpf(c["re"])), abs(mp.mpf(c["im2"]) - mp.mpf(c["im"])))
        good = dd <= 1e-24 and c["F"] <= F_BAR
        print(f"conjugation at y = {c['y']}: |Delta(conj D) - conj Delta(D)| {float(dd):.2e} (bar 1e-24), |F| {c['F']:.1e}: "
              f"{'ok' if good else 'FAIL'}")
        ok = ok and good
    if "real" in opts:
        rd = json.load(open(opts["real"]))
        Dre = float(rd["Dre"])
        pts = sorted((float(r["D_im"]), mp.mpf(r["Delta_im"])) for r in rows if float(r["D_re"]) == Dre and float(r["D_im"]) <= 0.07)
        k = len(pts)
        A = mp.matrix(k, k)
        for i, (y, _) in enumerate(pts):
            for j in range(k):
                A[i, j] = mp.mpf(y) ** (2 * j + 1)
        coef = mp.lu_solve(A, mp.matrix([v for _, v in pts]))
        slope = coef[0] * (-1 if mut == 2 else 1)
        dreal = mp.mpf(rd["deriv"])
        dform = mp.diff(lambda x: mp.re(f57(x)), Dre)
        diff = abs(slope - dreal)
        good = diff <= 1e-8
        print(f"Cauchy-Riemann at D {Dre:g}, M {rd['M']}: Im Delta(D + iy) = y d1 + y^3 d3 + ..., fit of {k} points y <= {pts[-1][0]:g}: "
              f"d1 {mp.nstr(slope, 14)}; real solver's dDelta/dD {mp.nstr(dreal, 14)}: diff {float(diff):.2e} (bar 1e-8): "
              f"{'ok' if good else 'FAIL'}; formula d f57/dD {mp.nstr(dform, 14)}, solver minus formula {float(dreal - dform):.2e}")
        ok = ok and good
    sys.exit(0 if ok else 1)


def main():
    opts = dict(a[2:].split("=", 1) for a in sys.argv[2:] if a.startswith("--") and "=" in a)
    {"solve": solve, "real": real, "report": report}[sys.argv[1]](opts)


if __name__ == "__main__":
    main()
