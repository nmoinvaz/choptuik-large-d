#!/usr/bin/env python3
"""#1087's control: the held system with the chain's held values, continued in D toward the chain's wall (D* 265.0768
to 265.0787, #966). It must reproduce the chain's singular behavior there for the full solves' verdict to stand.

Held values: p1's harmonics 5-13 of the chain's state at its base D0 (ks_chain3b leg 15, 263.598712892, eight parts at
160 digits, pinning.band_coeffs) plus the fit's increment from D0 to D (pinning.HeldFit.increment on held_fit.json),
as anm_run.py --held_fit carries them ("relative to the base": v(D) = v(D0) + fit(D) - fit(D0)); harmonics 15 and up
at zero (form_s.HeldS on a kfreeze-3 solver). Form S, M 32, the chain's nodes, kt 36, kc 146.
Arms:
  M  the ladder's discretization: the Moebius horizon a = 8, ks = 1.5 n + 20, a plan made at each D (Solver.plan at
     1e-40, 0.05, as form_s.py jump); Newton as the jump's held solve (the double-double Jacobian, dd then qd residual)
  U  the chain's: the u horizon at ks 293, the chain state's plan (23 Taylor steps); Newton with the quad-double
     Jacobian and the octo-double residual (form_s.py jump's choice for u)
Continuation: D in --Ds, increasing; the first D starts from the chain's state (form A mapped to form S, a and a_h
dropped), each later one from the last two converged solutions' secant in the scaled variables (form_s.scale_s), or
the last one scaled. A D whose Newton does not converge is recorded and the next starts from the last converged ones.
At each converged D: Delta (40 digits), the octo-double residual, and from one octo-double LU of the held system's
Jacobian (Solver.newton_s; the held offset does not change J) Delta's gain sum |J^-T e_Delta|, the pivots and the
--w weakest singular values (form_s.weakest), each with its Delta share and its dominant p1 harmonic.

    cd hp && python3 i1087/held_control.py run OUTDIR --chain STATE.npz --arm M|U [--Ds D1,D2,...]
        [--held_fit data/held_fit.json] [--threads 2] [--sv 1] [--w 4] [--iters 12] [--delta_tol 1e-20] [--it_max 12]
        [--mutate none|held5]
    cd hp && python3 i1087/held_control.py foldfit CSV [--n 4] [--Dmax 265.075]
    cd hp && python3 i1087/held_control.py planted

run writes OUTDIR/control_<arm>.csv (one row per D), control_<arm>.jsonl (every Newton step) and each converged state
as held_<arm>_D<D>.npz. --mutate held5 adds 1e-10 to a_5 at every D (a check that the held values reach the solve:
Delta at D0 must move by more than 1e-15).
foldfit: for each arm, gain^-2 = c (D* - D) and sigma_Delta^2 = c (D* - D) by least squares on the last --n converged
D at or below --Dmax; prints D* and the fits' largest relative residual.
planted (criteria posted on #1087 before any real run; exit 1 when one fails): gain = A (D* - D)^-1/2 (1 + 0.05 (D -
263)) on the arms' D grid, D* 265.078: foldfit returns D* within 1e-3; with D* moved to 265.3 the returned D* follows,
moving by the planted 0.222 within 5% (the smooth factor biases a root 0.22 beyond the data by about (D* - D)^2 times
its slope, 6e-3 here, so 1e-3 is not met there; the wall's criterion is 0.01 at 0.003 beyond the data); control: with
the square root's exponent -1/4 in place of -1/2 the fit of gain^-2 must miss D* by more than 1e-3.
"""
import csv
import json
import os
import sys
import time

HP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HP)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

M, KS = 32, [5, 7, 9, 11, 13]
DS = "263.598712891785983761239187117553228745236992836,264.3,264.8,265.0,265.05,265.07,265.075,265.08,265.1,265.2"


def opts(argv, d):
    o, pos = dict(d), []
    i = 0
    while i < len(argv):
        if argv[i].startswith("--"):
            k = argv[i][2:]
            if "=" in k:
                k, v = k.split("=", 1)
            else:
                v = argv[i + 1]
                i += 1
            o[k] = v
        else:
            pos.append(argv[i])
        i += 1
    return pos, o


def fold_fit(Ds, ys):
    """least squares y = c (D* - D) (y = gain^-2 or sigma^2): (D*, c, largest |residual| / |y|)"""
    A = np.column_stack([np.ones(len(Ds)), np.asarray(Ds, dtype=float)])
    (b, a), *_ = np.linalg.lstsq(A, np.asarray(ys, dtype=float), rcond=None)
    Dstar = -b / a
    r = (A @ np.array([b, a]) - ys) / np.abs(ys)
    return float(Dstar), float(-a), float(np.abs(r).max())


def cmd_planted(argv):
    Dgrid = [float(x) for x in DS.split(",")]
    ok = True

    def gain(D, Ds, e):
        return (Ds - D) ** e * (1 + 0.05 * (D - 263))
    ref = None
    for Ds, e, want_hit in ((265.078, -0.5, True), (265.3, -0.5, True), (265.078, -0.25, False)):
        pts = [D for D in Dgrid if D < Ds - 1e-4 and D <= 265.075][-4:]
        y = [gain(D, Ds, e) ** -2 for D in pts]
        Dst, c, rmax = fold_fit(pts, y)
        if Ds == 265.3:
            # the moved D*: the fit must follow it, by the planted shift within 5%
            moved = Dst - ref
            hit = abs(moved - (265.3 - 265.078)) <= 0.05 * (265.3 - 265.078)
            what = f"moved by {moved:.4f} of the planted {265.3 - 265.078:.4f} ({abs(Dst - Ds):.1e} from it)"
        else:
            hit = abs(Dst - Ds) <= 1e-3
            what = f"{'within' if hit else 'not within'} 1e-3"
            if e == -0.5:
                ref = Dst
        good = hit == want_hit
        ok = ok and good
        print(f"planted D* {Ds}, exponent {e}: on D {', '.join(f'{d:g}' for d in pts)} the fit gives D* {Dst:.5f} "
              f"(max rel. residual {rmax:.1e}): {what}, {'as required' if good else 'WRONG'}", flush=True)
    print(f"planted: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def cmd_foldfit(argv):
    pos, o = opts(argv, dict(n="4", Dmax="265.075"))
    rows = [r for r in csv.DictReader(open(pos[0])) if r["converged"] == "1"]
    rows = [r for r in rows if float(r["D"]) <= float(o["Dmax"]) + 1e-12]
    rows = rows[-int(o["n"]):]
    Ds = [float(r["D"]) for r in rows]
    out = {}
    for key, f in (("gain", lambda r: float(r["gain"]) ** -2), ("sigma_Delta", lambda r: float(r["sigma_Delta"]) ** 2)):
        try:
            ys = [f(r) for r in rows]
        except (ValueError, KeyError):
            continue
        Dst, c, rmax = fold_fit(Ds, ys)
        out[key] = dict(Dstar=Dst, c=c, max_rel_resid=rmax)
        print(f"{os.path.basename(pos[0])}: {key} fold fit on D {', '.join(f'{d:g}' for d in Ds)}: D* {Dst:.5f}, "
              f"slope {c:.3e}, largest relative residual {rmax:.2e}", flush=True)
    print(json.dumps(out))
    return 0


def held_coeffs(z8):
    from pinning import band_coeffs
    return band_coeffs(np.asarray(z8[0])[:M], np.asarray(z8[1])[:M], M, KS, exact=True,
                       rest=[np.asarray(p)[:M] for p in z8[2:]])


def cmd_run(argv):
    from form_s import (HeldS, a_to_s, ks_mob, make_solver_s, newton_ladder, newton_o_s, s_to_a, scale_s, unscale_s,
                        weakest)
    from hpkernel.driver import make_solver
    from octo_corrector import delta_digits, load_o, o8, save_o
    from pinning import HeldFit, band_coeffs, band_field
    from raw_out import pop_allow, require_raw
    argv = list(argv)
    allow = pop_allow(argv)
    pos, o = opts(argv, dict(chain="", arm="M", Ds=DS, held_fit=os.path.join(HP, "data", "held_fit.json"),
                             threads="2", sv="1", w="4", iters="12", delta_tol="1e-20", it_max="12", mutate="none",
                             mob="8", kc="146"))
    outdir = pos[0]
    os.makedirs(outdir, exist_ok=True)
    arm = o["arm"]
    tag = arm + ("" if o["mutate"] == "none" else "_" + o["mutate"])
    csvp = os.path.join(outdir, f"control_{tag}.csv")
    log = os.path.join(outdir, f"control_{tag}.jsonl")
    require_raw(csvp, log, allow=allow)
    thr = int(o["threads"])
    zA8, mA = load_o(o["chain"])
    nodes = list(mA["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D0 = mp.mpf(mA["D_str"])
    base = held_coeffs(zA8)
    hfit = HeldFit(o["held_fit"])
    z8 = o8(a_to_s(list(zA8), M, K))
    print(f"chain state {os.path.basename(o['chain'])}: D {mp.nstr(D0, 15)}, ks {mA['ks']}, kc {mA['kc']}, kt {mA['kt']}, "
          f"{sum(len(g) - 1 for g in mA['segs'])} Taylor steps; Delta {delta_digits(zA8, 40)}; held a5 {mp.nstr(base[0][0], 20)}",
          flush=True)
    hist = []                                   # (D float, scaled float64 vector) of the converged points
    last8 = z8
    fields = ["arm", "D", "converged", "steps", "F_res", "F_od", "Delta", "gain", "pmin", "pmax", "ks", "taylor_steps"] + \
             [f"sigma{i + 1}" for i in range(int(o["w"]))] + [f"share{i + 1}" for i in range(int(o["w"]))] + \
             [f"harm{i + 1}" for i in range(int(o["w"]))] + ["sigma_Delta", "s", "utc", "mutate"]
    new = not os.path.exists(csvp)
    fh_csv = open(csvp, "a", newline="")
    wr = csv.DictWriter(fh_csv, fieldnames=fields)
    if new:
        wr.writeheader()
    for Dstr in o["Ds"].split(","):
        t0 = time.time()
        with mp.workdps(60):
            Dt = mp.mpf(Dstr)
        inc = hfit.increment(D0, Dt, KS)
        co = [(a + da, b + db) for (a, b), (da, db) in zip(base, inc)]
        if o["mutate"] == "held5":
            co[0] = (co[0][0] + mp.mpf("1e-10"), co[0][1])
        h8 = band_field(co, KS, M, parts=8)
        # the start
        if hist:
            if len(hist) >= 2:
                (Da, ya), (Db, yb) = hist[-2], hist[-1]
                y = yb + (yb - ya) * (float(Dt) - Db) / (Db - Da)
            else:
                y = hist[-1][1]
            zs = unscale_s(y, float(Dt), M, K)
            zst = [np.ascontiguousarray(zs)] + [np.zeros(len(zs)) for _ in range(7)]
            if abs(float(Dt) - hist[-1][0]) < 1e-12:
                zst = last8
        else:
            zst = z8
        zst = o8(zst)
        kw = dict(kt=int(mA["kt"]), kc=int(o["kc"]) if arm == "M" else int(mA["kc"]), threads=thr)
        if arm == "M":
            ks = ks_mob(float(Dt))
            zA = s_to_a(np.asarray(zst[0]) + np.asarray(zst[1]), float(Dt), M, K, nodes)
            sa = make_solver(Dt, M, nodes=nodes, ks=ks, **kw)
            segs = [list(map(float, g)) for g in sa.plan(np.ascontiguousarray(zA), np.zeros(len(zA)), 1e-40, 0.05)]
            s = make_solver_s(Dt, M, nodes, kfreeze=3, ks=ks, segs=segs, mob=float(o["mob"]), **kw)
        else:
            ks = int(mA["ks"])
            segs = [list(map(float, g)) for g in mA["segs"]]
            s = make_solver_s(Dt, M, nodes, kfreeze=3, ks=ks, segs=segs, mob=0.0, **kw)
        sh = HeldS(s, M, K, h8)
        print(f"D {mp.nstr(Dt, 15)} (arm {arm}): ks {ks}, {sum(len(g) - 1 for g in segs)} Taylor steps", flush=True)
        if arm == "M":
            zn, conv, recs = newton_ladder(sh, zst, 1e-300, ["dd", "qd"], int(o["it_max"]), 2, 8, log, jac="dd",
                                           delta_tol=float(o["delta_tol"]))
        else:
            zn, conv, recs = newton_o_s(sh, zst, 1e-300, int(o["it_max"]), 8, log, jac="qd", res="od",
                                        delta_tol=float(o["delta_tol"]))
        Fo = sh.residual_s([np.ascontiguousarray(p) for p in zn])
        F_od = float(np.abs(np.asarray(Fo[0]) + np.asarray(Fo[1])).max())
        row = dict(arm=arm, D=mp.nstr(Dt, 20), converged=int(bool(conv)), steps=len(recs),
                   F_res=recs[-1].get("F_new", recs[-1].get("F")) if recs else None, F_od=F_od,
                   Delta=delta_digits(zn, 40), ks=ks, taylor_steps=sum(len(g) - 1 for g in segs), mutate=o["mutate"])
        if conv:
            last8 = zn
            hist.append((float(Dt), scale_s(np.asarray(zn[0]) + np.asarray(zn[1]), float(Dt), M, K)))
            save_o(os.path.join(outdir, f"held_{tag}_D{float(Dt):.6f}.npz"), zn,
                   dict(D=float(Dt), D_str=mp.nstr(Dt, 50), M=M, nodes=nodes, kt=kw["kt"], kc=kw["kc"], ks=ks,
                        kfreeze=3, form="S", hmob=float(o["mob"]) if arm == "M" else 0.0, parts=8, segs=segs,
                        held=f"5-13 at the chain's held values (base {mp.nstr(D0, 15)} + held_fit increment)",
                        source="i1087/held_control.py"))
            if int(o["sv"]):
                L = s.size_s
                zero = np.zeros(L)
                _, _, pmin, pmax = s.newton_s([np.ascontiguousarray(p) for p in zn])

                def solve(v, tr):
                    return np.asarray(s.olu_solve([np.ascontiguousarray(v)] + [zero] * 7, tr)[0])
                eD = np.zeros(L)
                eD[-1] = 1.0
                g = solve(eD, True)
                ws = weakest(solve, L, int(o["w"]), int(o["iters"]), 0)
                row.update(gain=float(np.abs(g).sum()), pmin=float(pmin), pmax=float(pmax))
                best = None
                for i, (sg, x) in enumerate(ws[:int(o["w"])]):
                    cf = band_coeffs(x[:M], np.zeros(M), M, list(range(1, 32, 2)))
                    k = 2 * int(np.argmax([abs(a) + abs(b) for a, b in cf])) + 1
                    row.update({f"sigma{i + 1}": float(sg), f"share{i + 1}": float(abs(x[-1])), f"harm{i + 1}": k})
                    if best is None or abs(x[-1]) > best[1]:
                        best = (float(sg), abs(x[-1]))
                row["sigma_Delta"] = best[0] if best else None
        row.update(s=round(time.time() - t0, 1), utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
        wr.writerow(row)
        fh_csv.flush()
        print("  " + ", ".join(f"{k} {row[k]}" for k in ("converged", "steps", "F_od", "Delta", "gain") if k in row)
              + "; sigma " + " ".join(f"{row.get(f'sigma{i + 1}', float('nan')):.3e}/{row.get(f'share{i + 1}', 0):.2f}"
                                       f"/h{row.get(f'harm{i + 1}', '-')}" for i in range(int(o["w"])) if f"sigma{i + 1}" in row)
              + f" ({row['s']} s)", flush=True)
    fh_csv.close()
    return 0


if __name__ == "__main__":
    cmd = sys.argv[1]
    sys.exit({"run": cmd_run, "foldfit": cmd_foldfit, "planted": cmd_planted}[cmd](sys.argv[2:]))
