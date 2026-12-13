"""
Resolution change of a marched state: resample a dss_c state to N2 and solve again at the same complex D (Newton with the
truncated pseudo-inverse and the floor rule, RK counts frozen at the state's Delta_ref). The change of Delta is an
estimator of the solve's error at the lower N, with the noise of a floor-limited solve in it (the floor of the new solve is
printed); it is not a bound.

STATE is a march_*.npz (z, D_re, D_im, N, Delta_ref) or a real base_N<N>_D<D>.npz (z, D, N). Appends one line to
OUTDIR/refine_c.jsonl and writes OUTDIR/refine_c_N<N2>_D<re>_<im>.npz.

--cut is relative to the largest singular value of the Jacobian (numpy's rcond). That value grows with N (134 at N 48,
1.6e5 at N 72), so a larger N takes a smaller cut to keep the same absolute threshold, here about 1.3e-7.

usage: python3 refine_c.py STATE.npz N2 OUTDIR [--cut 1e-9] [--maxit 12] [--dref X]
"""
import argparse, json, os, sys, time
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
from dss_c import DSSMultiC, newton_floor          # noqa: E402
from real_baseline import NODES, KW                # noqa: E402
from march_imD import resample_z                   # noqa: E402
from formula_cont import DPS, Formula              # noqa: E402


def main():
    mp.mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("N2", type=int)
    ap.add_argument("out")
    ap.add_argument("--real", type=int, default=0, help="project every Newton iterate onto the real states (real D only)")
    ap.add_argument("--cut", type=float, default=1e-9)
    ap.add_argument("--maxit", type=int, default=12)
    ap.add_argument("--dref", type=float, default=None,
                    help="Delta_ref of the re-solve instead of the state's (a state saved after a tracked Re leg holds the frozen one)")
    a = ap.parse_args()
    d = np.load(a.state)
    z, N = d["z"].astype(complex), int(d["N"])
    if "D_re" in d.files:
        re, im, dref = float(d["D_re"]), float(d["D_im"]), float(d["Delta_ref"])
    else:
        re, im, dref = float(str(d["D"])), 0.0, float(d["z"][-1])
    if a.dref is not None:
        dref = a.dref
    D = complex(re, im)
    z2 = resample_z(z, N, a.N2)
    S = DSSMultiC(NODES, D - 2, N=a.N2, Delta_ref=dref, **KW)
    t0 = time.time()
    z2, h, st = newton_floor(S, z2, maxit=a.maxit, verbose=True, floor_from=1e-8, cut=a.cut,
                              project=(lambda x: x.real.astype(complex)) if a.real else None)
    dt = time.time() - t0
    f = Formula()
    Df = f.value(f.D(repr(re), repr(im)))
    ch = z2[-1] - z[-1]
    rec = dict(state=os.path.basename(a.state), D_re=re, D_im=im, N=N, N2=a.N2, Delta_ref=dref, cut=a.cut, status=st, iters=len(h) - 1,
               maxF=h[-1][0], Delta_N_re=z[-1].real, Delta_N_im=z[-1].imag, Delta_N2_re=z2[-1].real, Delta_N2_im=z2[-1].imag,
               change_re=ch.real, change_im=ch.imag, Delta_f_re=mp.nstr(Df.real, 25), Delta_f_im=mp.nstr(Df.imag, 25),
               diff_N2_re=float(z2[-1].real - Df.real), diff_N2_im=float(z2[-1].imag - Df.imag), seconds=dt,
               hist=[[x[0], x[1].real, x[1].imag] for x in h])
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "refine_c.jsonl"), "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    np.savez(os.path.join(a.out, f"refine_c_N{a.N2}_D{re:g}_{im:+g}.npz"), z=z2, D_re=re, D_im=im, N=a.N2, Delta_ref=dref)
    print(f"D = {re:g}{im:+g}i  N {N} -> {a.N2}  {st}  it {len(h) - 1}  max|F| {h[-1][0]:.3e}  Delta_N = {z[-1].real:.12f}{z[-1].imag:+.12f}i  "
          f"Delta_N2 = {z2[-1].real:.12f}{z2[-1].imag:+.12f}i  change {ch.real:+.3e}{ch.imag:+.3e}i  {dt:.0f} s")


if __name__ == "__main__":
    main()
