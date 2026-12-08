"""
March of dss_c from a state at (RE, 1) to Re D = X1, X2, ... at Im D = 1, and at each X down the Im D legs to the cut's
side: Im D = 1/2, 1/4, 1/8, 1/16 (the extrapolation set of criteria.md, I1232-dh370). Im Delta at those points,
extrapolated to Im D -> 0+ (rho_extrap.py), is the jump rho(X) = Im Delta(X + i0) of the formula's cut.

Both N use the same rule, #1225's (march_imD.Marcher): Newton to the floor rule, tangent predictor, sub-steps that grow
by 1.5 after a solve of --grow_its iterations or fewer, halve on failure and stop below 1/32 of the first. The RK counts
follow Re Delta (rounded to 0.01) along the Re legs and are held at the (X, 1) value along the Im leg at X.

STATE is a march_*.npz or refine_c_*.npz (z, D_re, D_im, N, Delta_ref) at (RE, 1). One line per solve goes to
OUTDIR/march_<tag>.jsonl (Delta_f in it is the K 40 formula of formula_cont.py; the analysis re-evaluates K 48 and K 56
at the decimal D), the state of every (X, Im) point to OUTDIR/march_<tag>_D<X>_<+Im>.npz, and one line per finished X
to stdout and to the log: `REACHED X`. A march that stops leaves `STOPPED at D` and the exit status 2.

usage: python3 march_cut.py STATE.npz OUTDIR --tag T --xs 2.9,2.5 [--im_xs 2.9,2.5] [--im 0.5,0.25,0.125,0.0625] [--h_re 0.25] [--h_im 0.25]
"""
import argparse, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
from march_imD import Marcher                     # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("outdir")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--xs", default="2.9,2.5", help="the Re D targets, in order, at Im D = 1")
    ap.add_argument("--im_xs", default=None, help="the targets that get the Im legs (default: all of --xs)")
    ap.add_argument("--im", default="0.5,0.25,0.125,0.0625")
    ap.add_argument("--h_re", type=float, default=0.25)
    ap.add_argument("--h_im", type=float, default=0.25)
    ap.add_argument("--grow_its", type=int, default=5)
    ap.add_argument("--cut", type=float, default=1e-9)
    ap.add_argument("--maxit", type=int, default=12)
    ap.add_argument("--tol", type=float, default=1e-7)
    a = ap.parse_args()
    a.shifted, a.tol_shifted = 0, 1e-8                    # Marcher reads these
    d = np.load(a.state)
    z, N = d["z"].astype(complex), int(d["N"])
    D0 = complex(float(d["D_re"]), float(d["D_im"]))
    if D0.imag != 1.0:
        raise SystemExit(f"the state is at {D0}, not at Im D = 1")
    os.makedirs(a.outdir, exist_ok=True)
    M = Marcher(z, N, D0.real, float(d["Delta_ref"]), a, a.outdir, a.tag)
    cur, h_re = [(D0, z)], a.h_re
    im_xs = set((a.im_xs if a.im_xs is not None else a.xs).split(","))
    for xs in a.xs.split(","):
        x = float(xs)
        M.hmax = a.h_re
        pts, h_re = M.advance(cur, complex(x, 1.0), f"re{xs}", h_re, a.h_re / 32, track=True)
        if pts is None:
            print(f"STOPPED on the way to {x:g}+1i from D = {cur[-1][0]}; the converged sub-steps are in the jsonl, no state is saved", flush=True)
            sys.exit(2)
        M.Dl = M.dref                                      # the Im leg keeps the (x, 1) state's RK counts, saved with it
        M.save(*pts[-1])
        cur = [pts[-1]]
        print(f"REACHED {x:g}+1i  Delta = {pts[-1][1][-1]}", flush=True)
        if xs not in im_xs:
            continue
        im_pts, h = cur, a.h_im
        M.hmax = a.h_im
        for ys in a.im.split(","):
            im_pts, h = M.advance(im_pts, complex(x, float(ys)), f"im{xs}", h, a.h_im / 32)
            if im_pts is None:
                print(f"STOPPED at D = {x:g}+{ys}i, the Im leg at {x:g}", flush=True)
                sys.exit(2)
            M.save(*im_pts[-1])
            print(f"REACHED {x:g}+{ys}i  Delta = {im_pts[-1][1][-1]}", flush=True)
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
