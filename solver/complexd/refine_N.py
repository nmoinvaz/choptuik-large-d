"""
Resample a converged real dss.py state to another N and solve again (dss.py's DSSMulti with frozen step counts, Newton
with the truncated pseudo-inverse of dss_c.newton_floor). The new state's file is base_N<N2>_D<D>.npz beside the input.

usage: python3 refine_N.py STATE.npz N2 [--cut 1e-9] [--delta_ref X]
"""
import argparse, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from dss_frozen import DSSMultiFrozen          # noqa: E402
from dss_c import newton_floor                 # noqa: E402
from real_baseline import NODES, KW, resample  # noqa: E402


def parities(K):
    """Parity of each half-period block of the layout p1, c0, K x (p, m, a, c), mS, aS: 1 odd, 0 even."""
    return [1, 0] + [1, 1, 0, 0] * K + [1, 0]


def odd_even(h, par):
    return np.concatenate([h, -h if par else h])


def resample_z(z, N, N2):
    H, H2 = N // 2, N2 // 2
    K = len(NODES)
    pars = parities(K)
    out = []
    for i, par in enumerate(pars):
        full = odd_even(z[i * H:(i + 1) * H], par)
        out.append(resample(full, N2)[:H2])
    return np.concatenate(out + [[z[-1]]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("N2", type=int)
    ap.add_argument("--cut", type=float, default=1e-9)
    ap.add_argument("--delta_ref", type=float, default=None)
    a = ap.parse_args()
    d = np.load(a.state)
    z, N, D = d["z"], int(d["N"]), float(str(d["D"]))
    dref = a.delta_ref or float(z[-1])
    z2 = resample_z(z, N, a.N2)
    S = DSSMultiFrozen(NODES, dref, n=D - 2, N=a.N2, **KW)
    t0 = time.time()
    z2, hist, status = newton_floor(S, z2, maxit=14, cut=a.cut, floor_from=1e-8)
    print(f"N {N} -> {a.N2}  D = {D}  {status}  max|F| {hist[-1][0]:.3e}  Delta {z2[-1]!r}  "
          f"(change from N {N}: {z2[-1] - z[-1]:+.3e})  {time.time() - t0:.0f} s", flush=True)
    f = os.path.join(os.path.dirname(os.path.abspath(a.state)), f"base_N{a.N2}_D{D:g}.npz")
    np.savez(f, z=z2, D=repr(D), N=a.N2, nodes=NODES, Delta=z2[-1], delta_ref=dref, **KW)
    print("saved", f)


if __name__ == "__main__":
    main()
