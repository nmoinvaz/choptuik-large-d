"""
Near-null direction of the Jacobian of dss_c at converged states (#1232 criteria.md A12/A13): the singular values, the weakest right
singular vectors v, and their overlap with the gauge direction w = dz/dtau, the time shift of every stored series and node state
(each odd or even block differentiated with the unit-period FFT, its first H samples kept, Delta's entry 0).

For each of the weakest NV singular values: sigma, |v^H w|/|w|, Re(v^H w)/|w| and Re(v^H i w)/|w| (the real-linear parts: the real shift and the
imaginary shift), |v[Delta]|, and the share of |v|^2 in each block kind. Then |J w|/|w| and |J (i w)|/|w| against sigma_min and sigma_max.
The phase row's derivative along w is printed too: it is what pins the shift.

usage: python3 near_null.py STATE.npz [STATE.npz ...] [--nv 4] [--mutate_w]
--mutate_w replaces w by a random vector of the same norm and block profile (the overlap must fall to about 1/sqrt(L)).
"""
import argparse, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
from dss_c import DSSMultiC                       # noqa: E402
from real_baseline import NODES, KW               # noqa: E402


def shift_vector(S, z):
    """dz/dtau in the layout of z"""
    H, K, L = S.layout()
    odd, even = S.odd, S.even
    w = np.zeros(L, dtype=complex)
    kinds = ([odd] + [even] + [odd, odd, even, even] * K + [odd, even])
    for b, ext in enumerate(kinds):
        blk = z[b * H:(b + 1) * H]
        w[b * H:(b + 1) * H] = S._D_unit(ext(blk[None, :]))[0, :H]
    return w


def block_names(H, K):
    return ["p1", "c0"] + [f"{n}{i}" for i in range(K) for n in "pmac"] + ["mS", "aS"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("states", nargs="+")
    ap.add_argument("--nv", type=int, default=4)
    ap.add_argument("--mutate_w", action="store_true")
    a = ap.parse_args()
    for f in a.states:
        d = np.load(f)
        z, N = d["z"].astype(complex), int(d["N"])
        D = complex(float(d["D_re"]), float(d["D_im"])) if "D_re" in d else complex(float(str(d["D"])), 0.0)
        dref = float(d["Delta_ref"]) if "Delta_ref" in d else round(z[-1].real, 2)
        S = DSSMultiC(NODES, D - 2, N=N, Delta_ref=dref, **KW)
        S.jac_eps, S.jac_central = 1e-5, True
        H, K, L = S.layout()
        t = time.time()
        F, J = S.jacobian(z)
        U, s, Vh = np.linalg.svd(J)
        w = shift_vector(S, z)
        if a.mutate_w:
            rng = np.random.default_rng(7)
            w = (rng.standard_normal(L) + 1j * rng.standard_normal(L)) * np.abs(w)
        w[-1] = 0
        nw = np.linalg.norm(w)
        print(f"== {os.path.basename(f)}  D {D}  N {N}  Delta_ref {dref}  Delta {z[-1]:.10f}  max|F| {np.max(np.abs(F)):.2e}  "
              f"J {time.time() - t:.0f} s  |w| {nw:.3e}")
        print("sv max %.3e; weakest: " % s[0] + " ".join("%.2e" % x for x in s[-8:][::-1]))
        # phase row's derivative along w
        print("phase row . w = %.3e%+.3ei  (|row| |w| = %.3e)" % ((J[-1] @ w).real, (J[-1] @ w).imag, np.linalg.norm(J[-1]) * nw))
        names = block_names(H, K)
        for k in range(len(s) - 1, len(s) - 1 - a.nv, -1):
            v = Vh[k].conj()                           # right singular vector (J v = sigma u)
            ov = np.vdot(v, w) / nw
            share = {}
            for b, n in enumerate(names):
                share[n[0] if n[0] in "pmac" and n[1:].isdigit() else n] = share.get(n[0] if n[0] in "pmac" and n[1:].isdigit() else n, 0) + np.sum(np.abs(v[b * H:(b + 1) * H]) ** 2)
            top = sorted(share.items(), key=lambda x: -x[1])[:4]
            print("  sigma %.2e  |v.w|/|w| %.3f  Re %.3f  Re(v.iw) %.3f  |v[Delta]| %.2e  share %s" % (
                s[k], abs(ov), ov.real, (np.vdot(v, 1j * w) / nw).real, abs(v[-1]), " ".join(f"{n}:{x:.2f}" for n, x in top)))
        print("  |J w|/|w| %.3e   |J iw|/|w| %.3e   (sigma_min %.2e, sigma_max %.2e)" % (
            np.linalg.norm(J @ w) / nw, np.linalg.norm(J @ (1j * w)) / nw, s[-1], s[0]), flush=True)


if __name__ == "__main__":
    main()
