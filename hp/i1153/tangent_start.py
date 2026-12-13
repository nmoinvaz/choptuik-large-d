#!/usr/bin/env python3
"""The tangent predictor's start for the tilted walk: z(D1) = z + (D1 - D0) dz/dD at a converged state z of D0, with
dz/dD = -J^-1 dF/dD from Solver.tangent (driver.tangent's "rust" engine: dF/dD exact, from the residual's jet in D;
J^-1 the LU of one f64 Newton step at z on the state's own plan, refined by exact products J v). The copy start
(pilot.py --D) is off by O(h); the secant and parabola starts (pilot.py --prev, --prev2) mix states solved on different
plans; this start comes from one state on one plan and is off by O(h^2).

One Newton step serves every D of --D (a comma list). For each it writes the start as a state at that D on the state's
plan (pilot.py solves from it without --D) and prints its max |F| beside the copy's (Delta from --Delta0 where given,
as pilot.py --D --Delta0 starts). A --truth file whose D is one of them, a converged state there, gives each start's
distance from it: in centre f0, in centre f0's coefficients with k/M <= 0.8 and > 0.8, and in Delta. The start's Delta
is the tangent's.

    cd hp && python3 i1153/tangent_start.py STATE.npz OUT_DIR --D D1[,D2...] [--Delta0=S1[,S2...]] [--truth Z.npz ...]
        [--refine 2] [--fd H] [--threads 8] [--tag T] [--dry] [--allow_unraw]

The check, at every D: the tangent start's max |F| is at most a tenth of the copy's. Its control runs in the same call:
the start z - (D1 - D0) dz/dD, whose |F| must exceed a tenth of the copy's. Exit 1 when the check fails or the control
does not fire at any D. --dry stops before the Newton step: the chart at D0 and the copies' |F| only, no start written.
--fd H also forms dz/dD with dF/dD by central differences at D0 +- H (driver.tangent's "py" engine, the same LU), prints
the two tangents' largest difference per block, and writes and measures that start too (tag T + "fd"); the check stays
on the jet's tangent.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from hpkernel.driver import dd_add, load, newton_step, save, tangent  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402

import pilot  # noqa: E402
from nullvec import spectrum  # noqa: E402
import lowD_dd  # noqa: E402

RATIO = 0.1  # the tangent start's |F| at D1 against the copy's


def chart(zh, zl, meta, a, log):
    """pilot's chart of a state on its own plan, at meta's D"""
    zh, zl, meta, segs_t, iv = pilot.start_state(zh, zl, meta)
    return pilot.Chart(zh, zl, meta, a.threads, a.A, a.kappa, 0, a.tol_step, a.hmax, segs_t, iv, log)


def errors(z, t, M):
    """max |z - t| in centre f0, its coefficients' max |c_k| for k/M <= 0.8 and > 0.8, and Delta's difference"""
    e = z - t
    k, c = spectrum(e[:M], "odd")
    r = k / M
    return dict(f0=float(np.abs(e[:M]).max()), lo=float(c[r <= 0.8].max()), hi=float(c[r > 0.8].max()), Delta=float(e[-1]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("out_dir")
    ap.add_argument("--D", required=True, help="the D (a comma list) to predict the state at")
    ap.add_argument("--Delta0", help="the copies' Delta at each --D (decimal strings, a comma list; an empty item for none)")
    ap.add_argument("--truth", nargs="*", default=[], help="converged states at some of the --D, to measure the starts")
    ap.add_argument("--refine", type=int, default=2, help="Solver.tangent's refinement steps by exact products J v")
    ap.add_argument("--fd", type=float, default=0, help="also the tangent with dF/dD by central differences at D0 +- FD")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--tag", default="tan")
    ap.add_argument("--dry", action="store_true", help="stop before the Newton step")
    ap.add_argument("--A", type=float, default=1.45e-3)
    ap.add_argument("--kappa", type=float, default=5.5)
    ap.add_argument("--tol_step", type=float, default=1e-30)
    ap.add_argument("--hmax", type=float, default=0.05)
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    require_raw(os.path.join(a.out_dir, "x"), allow=a.allow_unraw)
    os.makedirs(a.out_dir, exist_ok=True)
    zh, zl, meta = load(a.state)
    zh, zl, meta = np.array(zh), np.array(zl), dict(meta)
    D0, M = float(meta["D"]), int(meta["M"])
    Ds = [float(x) for x in a.D.split(",")]
    d0s = [None if x in ("", "-") else x for x in a.Delta0.split(",")] if a.Delta0 else [None] * len(Ds)
    if len(d0s) != len(Ds):
        raise SystemExit("--Delta0 needs one value (or -) per --D")
    if "segs" not in meta or not ("iv" in meta or "h" in meta):
        raise SystemExit(f"{a.state} is not a tilted state")
    if D0 in Ds:
        raise SystemExit("--D holds the state's own D")
    truths = {}
    for p in a.truth:
        th_, tl_, tm = load(p)
        if float(tm["D"]) not in Ds or int(tm["M"]) != M:
            raise SystemExit(f"--truth {p} is at D {tm['D']}, M {tm['M']}, not one of the --D at M {M}")
        truths[float(tm["D"])] = np.asarray(th_) + np.asarray(tl_)
    logf = open(os.path.join(a.out_dir, f"{a.tag}_D{lowD_dd.dname(D0)}_M{M}_tan.log"), "a")

    def log(msg):
        line = f"{time.strftime('%H:%M:%S', time.gmtime())} {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    t0 = time.time()
    log(f"{a.tag}: {a.state} (D {D0}, M {M}) -> D {', '.join(map(repr, Ds))}, refine {a.refine}, threads {a.threads}, "
        f"hp rev {pilot.git_rev()}")
    ch0 = chart(zh, zl, meta, a, log)
    F0 = ch0.F(zh, zl)
    log(f"state at D {D0}: |F| {F0:.3e}, {len(ch0.segs[ch0.b]) - 1} tilted steps ({time.time() - t0:.0f} s)")
    copies = [pilot.start_state(zh, zl, meta, D1, d0)[:2] for D1, d0 in zip(Ds, d0s)]   # as pilot.py --D builds them
    if a.dry:
        for D1, (cph, cpl) in zip(Ds, copies):
            ch1 = chart(zh, zl, dict(meta, D=D1), a, log)
            log(f"dry: the copy at D {D1}: |F| {ch1.F(cph, cpl):.3e} ({time.time() - t0:.0f} s)")
        log("dry: no start written")
        return 0
    t1 = time.time()
    dh, dl, Fh, Fl, pmin, pmax, info = newton_step(ch0.s, zh, zl, "f64")
    log(f"Newton step at the state: max|dz| {np.abs(np.asarray(dh) + np.asarray(dl)).max():.3e}, pivots {pmin:.3e} to "
        f"{pmax:.3e} ({time.time() - t1:.0f} s); the LU is kept for the tangent")
    t1 = time.time()
    th, tl = ch0.s.tangent(zh, zl, a.refine, 0)
    th, tl = np.asarray(th), np.asarray(tl)
    log(f"tangent: max|dz/dD| {np.abs(th).max():.3e}, dDelta/dD {th[-1]:.12g} ({time.time() - t1:.0f} s)")
    tans = [("tangent", th, tl, a.tag)]
    if a.fd:
        t1 = time.time()
        tf = tangent(lambda Dx: chart(zh, zl, dict(meta, D=Dx), a, log).s, ch0.s, D0, zh, zl, h=a.fd, engine="py")
        d = np.abs(th + tl - tf)
        n, top = len(d), np.abs(tf).max()
        blocks = dict(centre_f0=d[:M], centre_f1=d[M:2 * M], nodes=d[2 * M:n - 2 * M - 1], end=d[n - 2 * M - 1:n - 1],
                      Delta=d[-1:])
        log(f"finite-difference tangent (h {a.fd:g}): max|dz/dD| {top:.3e}, dDelta/dD {tf[-1]:.12g}; max|jet - fd| "
            + ", ".join(f"{k} {v.max():.3e}" for k, v in blocks.items()) + f" ({d.max() / top:.2e} of max|dz/dD|; "
            f"{time.time() - t1:.0f} s)")
        tans.append(("fd tangent", tf, np.zeros_like(tf), a.tag + "fd"))
    ok_all = True
    for (lab_t, th, tl, tag), D1, d0, (cph, cpl) in ((t, *x) for t in tans for x in zip(Ds, d0s, copies)):
        h = D1 - D0
        sh, sl = (np.asarray(x) for x in dd_add(zh, zl, h * th, h * tl))
        mh, ml = (np.asarray(x) for x in dd_add(zh, zl, -h * th, -h * tl))
        m1 = dict(meta, D=D1)
        ch1 = chart(sh, sl, m1, a, log)
        F_tan, F_copy, F_ctl = ch1.F(sh, sl), ch1.F(cph, cpl), ch1.F(mh, ml)
        ok, fires = F_tan <= RATIO * F_copy, F_ctl > RATIO * F_copy
        rec = dict(state=os.path.basename(a.state), tangent=lab_t, fd=a.fd, D0=D0, D1=D1, h=h, M=M, refine=a.refine, F_state=F0, F_tan=F_tan,
                   F_copy=F_copy, F_control=F_ctl, ratio=F_tan / F_copy, control_ratio=F_ctl / F_copy, pass_=bool(ok),
                   control_fires=bool(fires), steps_tilted=len(ch1.segs[ch1.b]) - 1,
                   Delta_tan=repr(float(sh[-1]) + float(sl[-1])), dDelta_dD=float(th[-1]), pivots=[pmin, pmax],
                   rev=pilot.git_rev())
        log(f"D {D1} (h {h:+.6g}), {lab_t}: start |F| {F_tan:.3e}, copy |F| {F_copy:.3e} (ratio {F_tan / F_copy:.3e}, bar "
            f"{RATIO:g}), control z - h t |F| {F_ctl:.3e} (ratio {F_ctl / F_copy:.3e}); Delta {sh[-1]:.17g}")
        if d0 is not None:
            from decimal import Decimal
            rec["Delta_minus_Delta0"] = float((Decimal(float(sh[-1])) + Decimal(float(sl[-1]))) - Decimal(d0))
            log(f"D {D1}: {lab_t}'s Delta minus --Delta0 {rec['Delta_minus_Delta0']:+.3e}")
        if D1 in truths:
            for lab, z in ((lab_t, sh + sl), ("copy", cph + cpl), ("control", mh + ml)):
                e = errors(z, truths[D1], M)
                rec[f"err_{lab}"] = e
                log(f"D {D1}: {lab} against the truth: centre f0 {e['f0']:.2e}, k/M <= 0.8 {e['lo']:.2e}, "
                    f"k/M > 0.8 {e['hi']:.2e}, Delta {e['Delta']:+.2e}")
        base = f"{tag}_D{lowD_dd.dname(D1)}_M{M}"
        save(os.path.join(a.out_dir, base + ".npz"), sh, sl, dict(m1, tangent=rec))
        json.dump(rec, open(os.path.join(a.out_dir, base + "_tan.json"), "w"), indent=1)
        log(f"D {D1}: {'pass' if ok else 'FAIL'}, control {'fires' if fires else 'DOES NOT FIRE'}; start {base}.npz")
        if lab_t == "tangent":
            ok_all = ok_all and ok and fires
    log(f"{'pass' if ok_all else 'FAIL'} ({time.time() - t0:.0f} s)")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
