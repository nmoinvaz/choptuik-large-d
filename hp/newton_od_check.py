#!/usr/bin/env python3
"""octo_corrector.newton_od's plain path on multisolver's ladder (engine "rust": Solver.newton_ladder, one octo-double
stage with the trial's own correction rule on F - c) against its Python loop (engine "py"), on a planted pinned root.

    cd hp && python3 newton_od_check.py [--cases=plain,junk,fallback] [--state=STATE.npz] [--threads=4]
        [--mutate=offset|cap]

Planted root: z* is T81/conv_pin5_D73.0000_D73.000000.npz of the raw-data repository (--state; quad-double, D 73.0,
M 32, its four parts and four zero ones) on scan_qd.py's solver (kfreeze 13, the Taylor steps planned from z* at tol
1e-32, hmax 0.05), and the offset c is Solver.residual_o at z* in eight parts: PinnedO(s, c8=c) has the exact root z*,
since F(z*) - c is formed from the same residual. Both engines run newton_od with tol 1e-60 and it_max 12.
Cases:
  plain  start z* rounded to double-double (max |z0 - z*| about 6e-33). Pass: each run converges,
         and its end is within
             max |z - z*| <= 10 max(dz, 1e-100)
         of the planted root, dz the run's last correction (its error estimate).
  junk   junk_w 8 (delta_max 1e-2, tol_dz 1e-30): junk_subspace_o's directions V of the start's Jacobian removed from
         every correction, in octo-double by the ladder and in f64 by the Python loop. Start: plain's, with unknown 0
         moved by 1e-20 of itself, so that the steps have work outside V. tol_dz is above both engines' floor: V is
         good to its sines, about 1e-15 (subspace_check.py's od case), and plain's start error lies along V, so a
         removal in any precision leaves a part of it in each correction. Neither run can reach z* (its steps never
         move along V), so each is judged against the other and against the start: each converges, V has at least
         one direction, each end has moved along V by at most 1e-13 J0, and
             max |z_rust - z_py| <= 10 max(dz_rust, dz_py, 1e-100) + 1e-13 J0,
         J0 = max |V V^T dz0| the junk part of the start's first pinned correction: removing it in f64 leaves about
         3e-15 of it per step (#1239, PR 3's sel case), which moves the Python loop's end along V.
         Then the rust run again with it_max its own step count k: the ladder tests the correction before a step only,
         so the iterate after the last step is judged as the Python loop judges it. Pass: converged, end bit for bit
         the first rust run's.
  fallback  plain's start and bound, with the ladder (octo_corrector._newton_qd_ladder) replaced by one that raises
         ValueError, as multisolver's does on a trial's residual error. Pass: engine "auto" calls it once, falls back
         to the Python loop and converges within plain's bound, its records without the rust mark; engine "rust"
         raises the error.
Sized, not bits: PinnedO's step is the kernel's newton_o step plus J^-1 c by a second solve, and its residual F - c adds
the offset as double-double or octo-double; the ladder solves J dz = -(F - c) once. The rust run's records must carry
its mark, so that a fallback to the Python loop is not taken for a pass.
Controls: --mutate=offset (must make every case fail): the rust run's offset (fallback: the auto run's) has 1e-30
(plain, fallback) or 1e-26 (junk, whose bound is near 1e-30) added to its first entry, so its root is not z*.
--mutate=cap (must make junk fail): the second rust run's tol_dz is 100 times smaller, below its last correction.
"""
import argparse
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from hpkernel import driver as drv  # noqa: E402
from octo_corrector import PinnedO, newton_od, o8_of_q  # noqa: E402

STATE = os.path.join(HERE, "../../choptuik-large-d-raw/T81/conv_pin5_D73.0000_D73.000000.npz")


def max_err(z, zs):
    """max over the unknowns of |z - z*|, the parts' differences summed"""
    d = sum(np.asarray(a, dtype=float) - np.asarray(b, dtype=float) for a, b in zip(z, zs))
    return float(np.abs(d).max())


def last_dz(hist):
    for r in reversed(hist):
        for k in ("dz_new", "dz"):
            if k in r and np.isfinite(r.get(k, np.nan)):
                return float(r[k])
    return 0.0


def delta_diff(z, zs):
    """Delta(z) - Delta(zs), the last entries' parts' differences summed"""
    return float(sum(float(np.asarray(a)[-1]) - float(np.asarray(b)[-1]) for a, b in zip(z, zs)))


def along(V, z, z0):
    """max |V^T (z - z0)|, the move along V's directions, the parts' differences summed"""
    d = sum(np.asarray(a, dtype=float) - np.asarray(b, dtype=float) for a, b in zip(z, z0))
    return float(np.abs(V.T @ d).max()) if V.shape[1] else 0.0


def run_case(name, s, zs, c8, mutate):
    """the differences of one case (none: it passes) and its ends"""
    from octo_corrector import junk_subspace_o
    z0 = [zs[0].copy(), zs[1].copy()] + [np.zeros_like(zs[0]) for _ in range(6)]
    kw = {} if name == "plain" else dict(junk_w=8, delta_max=1e-2, tol_dz=1e-30)
    if name == "junk":
        z0[1][0] += 1e-20 * z0[0][0]
    V = J0 = None
    if name == "junk":
        d0 = PinnedO(s, c8[0], c8[1], c8=[p.copy() for p in c8]).newton_o(z0)[0]
        V, sk, sd = junk_subspace_o(s, 8, 1e-2)
        J0 = float(np.abs(V @ (V.T @ (np.asarray(d0[0]) + np.asarray(d0[1])))).max()) if V.shape[1] else 0.0
        lo, hi = (sk.min(), sk.max()) if len(sk) else (0, 0)
        print(f"  {name}: {V.shape[1]} junk directions (sigma {lo:.1e}..{hi:.1e}), {len(sd)} weak ones with Delta "
              f"content, J0 {J0:.2e}", flush=True)
    print(f"  {name}: start max |z0 - z*| {max_err(z0, zs):.2e}", flush=True)
    bad, ends, dzs, nsteps = [], {}, {}, {}
    if name == "junk" and not V.shape[1]:
        bad.append("junk: no junk direction, nothing tested")
    for engine in ("py", "rust"):
        c = [p.copy() for p in c8]
        if engine == "rust" and mutate == "offset":
            c[0][0] += 1e-30 if name == "plain" else 1e-26
        so = PinnedO(s, c[0], c[1], c8=c)
        t0 = time.time()
        z, hist, conv = newton_od(so, [p.copy() for p in z0], tol=1e-60, it_max=12, verbose=False, engine=engine, **kw)
        err, dz = max_err(z, zs), last_dz(hist)
        dzs[engine] = dz
        steps = sum(1 for r in hist if r.get("lam", 0) > 0)
        nsteps[engine] = steps
        lams = [r.get("lam") for r in hist if "lam" in r]
        F_last = hist[-1].get("F_new", hist[-1].get("F")) if hist else float("nan")
        line = (f"  {name} {engine:4}: {steps} steps, lam {lams}, converged {conv}, last max |F| {F_last:.2e}, "
                f"last dz {dz:.1e}, max |z - z*| {err:.1e}")
        if name == "plain":
            bound = 10 * max(dz, 1e-100)
            line += f" (bound {bound:.1e})"
            if not err <= bound:
                bad.append(f"{name} {engine}: max |z - z*| {err:.1e} above the bound {bound:.1e}")
        else:
            mv = along(V, z, z0)
            line += f", Delta - Delta* {delta_diff(z, zs):+.2e}, move along V {mv:.1e} (bound {1e-13 * J0:.1e})"
            if not mv <= 1e-13 * J0:
                bad.append(f"{name} {engine}: moved along V by {mv:.1e}, above 1e-13 J0 = {1e-13 * J0:.1e}")
        print(line + f" ({time.time() - t0:.0f} s)", flush=True)
        if not conv:
            bad.append(f"{name} {engine}: not converged")
        if engine == "rust" and not any(r.get("engine") == "rust" for r in hist):
            bad.append(f"{name}: the rust run's records carry no rust mark")
        ends[engine] = z
    gap = max_err(ends["rust"], ends["py"])
    line = f"  {name}: max |z_rust - z_py| {gap:.1e}, Delta_rust - Delta_py {delta_diff(ends['rust'], ends['py']):+.2e}"
    if name == "junk":
        bound = 10 * max(dzs["rust"], dzs["py"], 1e-100) + 1e-13 * J0
        line += f" (bound {bound:.1e})"
        if not gap <= bound:
            bad.append(f"{name}: max |z_rust - z_py| {gap:.1e} above the bound {bound:.1e}")
    print(line, flush=True)
    if name == "junk":
        k = nsteps["rust"]
        kc = dict(kw, tol_dz=kw["tol_dz"] / 100) if mutate == "cap" else kw
        so = PinnedO(s, c8[0], c8[1], c8=[p.copy() for p in c8])
        z, hist, conv = newton_od(so, [p.copy() for p in z0], tol=1e-60, it_max=k, verbose=False, engine="rust", **kc)
        same = max_err(z, ends["rust"])
        print(f"  {name} rust, it_max {k}: converged {conv}, max |z - z_rust| {same:.1e}", flush=True)
        if not conv:
            bad.append(f"{name} rust at it_max {k}: not converged")
        elif same != 0.0:
            bad.append(f"{name} rust at it_max {k}: end {same:.1e} from the first rust run's")
    return bad


def run_fallback(s, zs, c8, mutate):
    """the differences of the fallback case (none: it passes)"""
    import octo_corrector as oc
    z0 = [zs[0].copy(), zs[1].copy()] + [np.zeros_like(zs[0]) for _ in range(6)]
    real, calls, bad = oc._newton_qd_ladder, [], []

    def planted(*a, **k):
        calls.append(1)
        raise ValueError("planted ladder error")
    oc._newton_qd_ladder = planted
    try:
        c = [p.copy() for p in c8]
        if mutate == "offset":
            c[0][0] += 1e-30
        t0 = time.time()
        z, hist, conv = newton_od(PinnedO(s, c[0], c[1], c8=c), [p.copy() for p in z0], tol=1e-60, it_max=12,
                                  verbose=False, engine="auto")
        err, dz = max_err(z, zs), last_dz(hist)
        bound = 10 * max(dz, 1e-100)
        print(f"  fallback auto: ladder calls {len(calls)}, converged {conv}, max |z - z*| {err:.1e} (bound "
              f"{bound:.1e}) ({time.time() - t0:.0f} s)", flush=True)
        if len(calls) != 1:
            bad.append(f"fallback: auto called the ladder {len(calls)} times, not once")
        if not conv:
            bad.append("fallback auto: not converged")
        if not err <= bound:
            bad.append(f"fallback auto: max |z - z*| {err:.1e} above the bound {bound:.1e}")
        if any(r.get("engine") == "rust" for r in hist):
            bad.append("fallback auto: records carry the rust mark")
        try:
            newton_od(PinnedO(s, c8[0], c8[1], c8=[p.copy() for p in c8]), [p.copy() for p in z0], tol=1e-60,
                      it_max=12, verbose=False, engine="rust")
            bad.append("fallback rust: no error raised")
        except ValueError as e:
            print(f"  fallback rust: raised ({e})", flush=True)
            if "planted" not in str(e):
                bad.append(f"fallback rust: another error, {e}")
    finally:
        oc._newton_qd_ladder = real
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cases", default="plain,junk,fallback")
    ap.add_argument("--state", default=STATE)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mutate", default="", choices=["", "offset", "cap"])
    a = ap.parse_args()
    if not os.path.exists(a.state):
        sys.exit(f"newton_od_check: no state {a.state}; clone the raw-data repository beside this checkout")
    zq, meta = drv.load_q(a.state)
    s = drv.make_solver(meta["D"], meta["M"], nodes=list(meta["nodes"]), kt=meta.get("kt", 36), kc=meta.get("kc", 146),
                        ks=meta.get("ks", 130), threads=a.threads, kfreeze=13)
    if not drv._ladder_own(s, offset=True):
        sys.exit("newton_od_check: this hpkernel has no Solver.newton_ladder with an offset")
    s.set_segs(s.plan(zq[0], zq[1], 1e-32, 0.05))
    zs = [np.ascontiguousarray(np.asarray(p, dtype=float)) for p in o8_of_q(zq)]
    c8 = [np.ascontiguousarray(np.asarray(p, dtype=float)) for p in s.residual_o(zs)]
    print(f"planted root: D {meta['D']}, M {meta['M']}, L {len(zs[0])}, max |c| {np.abs(c8[0]).max():.2e}", flush=True)
    bad = []
    for name in a.cases.split(","):
        if name not in ("plain", "junk", "fallback"):
            sys.exit(f"newton_od_check: unknown case {name!r}")
        diff = run_fallback(s, zs, c8, a.mutate) if name == "fallback" else run_case(name, s, zs, c8, a.mutate)
        print(f"{name}: {'PASS' if not diff else 'FAIL'}", flush=True)
        bad += diff
    for x in bad:
        print("    " + x)
    if bad:
        print(f"FAIL: {len(bad)} difference(s)" + (f" (control {a.mutate}: fires)" if a.mutate else ""))
        sys.exit(1)
    print("PASS: both engines agree in every case" + (f" (control {a.mutate} did NOT fire)" if a.mutate else ""))
    sys.exit(0)


if __name__ == "__main__":
    main()
