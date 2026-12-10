#!/usr/bin/env python3
"""octo_corrector.newton_od's plain path on multisolver's ladder (engine "rust": Solver.newton_ladder, one octo-double
stage with the trial's own correction rule on F - c) against its Python loop (engine "py"), on a planted pinned root.

    cd hp && python3 newton_od_check.py [--state=STATE.npz] [--threads=4] [--mutate=offset]

Planted root: z* is T81/conv_pin5_D73.0000_D73.000000.npz of the raw-data repository (--state; quad-double, D 73.0,
M 32, its four parts and four zero ones) on scan_qd.py's solver (kfreeze 13, the Taylor steps planned from z* at tol
1e-32, hmax 0.05), and the offset c is Solver.residual_o at z* in eight parts: PinnedO(s, c8=c) has the exact root z*,
since F(z*) - c is formed from the same residual. Start: z* rounded to double-double, Delta's leading part moved by 1e-16
of itself. Both engines run newton_od with tol 1e-60 and it_max 12.
Sized, not bits: PinnedO's step is the kernel's newton_o step plus J^-1 c by a second solve, and its residual F - c adds
the offset as double-double or octo-double; the ladder solves J dz = -(F - c) once. Pass: each run converges, and its
end is within
    max |z - z*| <= 10 max(dz, 1e-100)
of the planted root, dz the run's last correction (its error estimate). The rust run's records must carry its mark.
Control (--mutate=offset, must make the check fail): the rust run's offset has 1e-30 added to its first entry, so its
root is not z*.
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


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--state", default=STATE)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mutate", default="", choices=["", "offset"])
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
    z0 = [zs[0].copy(), zs[1].copy()] + [np.zeros_like(zs[0]) for _ in range(6)]
    z0[0][-1] *= 1 + 1e-16
    print(f"planted root: D {meta['D']}, M {meta['M']}, L {len(zs[0])}, max |c| {np.abs(c8[0]).max():.2e}, start "
          f"max |z0 - z*| {max_err(z0, zs):.2e}", flush=True)
    bad, ends = [], {}
    for engine in ("py", "rust"):
        c = [p.copy() for p in c8]
        if engine == "rust" and a.mutate == "offset":
            c[0][0] += 1e-30
        so = PinnedO(s, c[0], c[1], c8=c)
        t0 = time.time()
        z, hist, conv = newton_od(so, [p.copy() for p in z0], tol=1e-60, it_max=12, verbose=False, engine=engine)
        err, dz = max_err(z, zs), last_dz(hist)
        bound = 10 * max(dz, 1e-100)
        steps = sum(1 for r in hist if r.get("lam", 0) > 0)
        print(f"{engine:4}: {steps} steps, lam {[r.get('lam') for r in hist if 'lam' in r]}, converged {conv}, last "
              f"max |F| {hist[-1].get('F_new', hist[-1].get('F')) if hist else float('nan'):.2e}, last dz {dz:.1e}, "
              f"max |z - z*| {err:.1e} (bound {bound:.1e}) ({time.time() - t0:.0f} s)", flush=True)
        if not conv:
            bad.append(f"{engine}: not converged")
        if not err <= bound:
            bad.append(f"{engine}: max |z - z*| {err:.1e} above the bound {bound:.1e}")
        if engine == "rust" and not any(r.get("engine") == "rust" for r in hist):
            bad.append("the rust run's records carry no rust mark")
        ends[engine] = z
    print(f"max |z_rust - z_py| {max_err(ends['rust'], ends['py']):.1e}")
    for x in bad:
        print("    " + x)
    if bad:
        print(f"FAIL: {len(bad)} difference(s)" + (f" (control {a.mutate}: fires)" if a.mutate else ""))
        sys.exit(1)
    print("PASS: both engines reach the planted root" + (f" (control {a.mutate} did NOT fire)" if a.mutate else ""))
    sys.exit(0)


if __name__ == "__main__":
    main()
