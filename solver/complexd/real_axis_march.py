"""
March a converged real dss.py state along the real D axis to a target D, then solve there once more with the RK counts of a
given reference Delta, so that the real point has the same discretization as a complex solve at that Re D (the offset
that march_table.py subtracts is the real-axis error of that discretization).

The march is dss.py's DSSMulti with frozen step counts (dss_frozen.py), Newton with the truncated pseudo-inverse and the
floor rule (dss_c.newton_floor), a secant predictor on the whole state, the step halved on a failed solve. The RK counts
follow round(Delta, 2) of the seed on the way, as the Re marches of march_imD.py do.

usage: python3 real_axis_march.py STATE.npz D_target OUTDIR [--dref X] [--step 0.5] [--cut 1e-9] [--tol 1e-7]
Writes OUTDIR/real_N<N>_D<D>.npz (z, D, N, Delta, delta_ref) and prints the Delta and the floor.
"""
import argparse, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
from dss_frozen import DSSMultiFrozen        # noqa: E402
from dss_c import newton_floor               # noqa: E402
from real_baseline import NODES, KW          # noqa: E402


def solve(z, D, N, dref, a):
    S = DSSMultiFrozen(NODES, dref, n=D - 2, N=N, **KW)
    zz, h, st = newton_floor(S, z, maxit=a.maxit, verbose=False, floor_from=1e-8, cut=a.cut)
    return zz, h, st, st == "floor" and h[-1][0] < a.tol


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("D", type=float)
    ap.add_argument("out")
    ap.add_argument("--dref", type=float, default=None, help="Delta_ref of the final solve at the target")
    ap.add_argument("--step", type=float, default=0.5)
    ap.add_argument("--hmin", type=float, default=0.01)
    ap.add_argument("--cut", type=float, default=1e-9)
    ap.add_argument("--tol", type=float, default=1e-7)
    ap.add_argument("--maxit", type=int, default=12)
    a = ap.parse_args()
    d = np.load(a.state)
    z, N, D = d["z"], int(d["N"]), float(str(d["D"]))
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()
    zprev, Dprev, h = None, None, a.step
    dref = float(z[-1])
    while abs(D - a.D) > 1e-12:
        sgn = 1.0 if a.D > D else -1.0
        Dn = D + sgn * min(h, abs(a.D - D))
        zn = z if zprev is None else z + (z - zprev) * ((Dn - D) / (D - Dprev))
        dr = round(float(zn[-1]), 2)
        zc, hist, st, ok = solve(zn, Dn, N, dr, a)
        print(f"D = {Dn:.6f} h = {h:.4f} Delta_ref {dr}  {'ok' if ok else 'FAIL'}  it {len(hist) - 1}  max|F| {hist[-1][0]:.3e}  "
              f"Delta = {zc[-1]!r}  ({time.time() - t0:.0f} s)", flush=True)
        if not ok:
            h /= 2
            if h < a.hmin:
                sys.exit("step below hmin")
            continue
        zprev, Dprev, D, z = z, D, Dn, zc
    dr = a.dref if a.dref is not None else round(float(z[-1]), 2)
    z, hist, st, ok = solve(z, D, N, dr, a)
    print(f"final D = {D:g} Delta_ref {dr}  {'ok' if ok else 'FAIL'}  {st}  it {len(hist) - 1}  max|F| {hist[-1][0]:.3e}  Delta = {z[-1]!r}",
          flush=True)
    f = os.path.join(a.out, f"real_N{N}_D{D:g}.npz")
    np.savez(f, z=z, D=repr(D), N=N, Delta=z[-1], delta_ref=dr, floor=hist[-1][0])
    print("saved", f)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
