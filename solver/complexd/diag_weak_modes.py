"""
Nearly singular directions of the Jacobian at a converged real state: for the weakest singular values, the size of the
Newton step in that direction, the weight of Delta in the singular vector, and Delta's share of the step; then the one
Newton step and the Newton solve for several cut values of the pseudo-inverse.

usage: python3 diag_weak_modes.py STATE.npz
"""
import sys, time, numpy as np
import os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
from dss_c import DSSMultiC, newton_floor
from real_baseline import NODES, KW
d = np.load(sys.argv[1])
z, N, D = d["z"], int(d["N"]), float(str(d["D"]))
Sc = DSSMultiC(NODES, D - 2, N=N, Delta_ref=float(z[-1]), **KW)
Sc.jac_eps, Sc.jac_central = 1e-5, True
zc = z.astype(complex)
F, J = Sc.jacobian(zc)
print("base max|F| %.3e Delta %r" % (np.max(np.abs(F)), z[-1]), flush=True)
U, s, Vh = np.linalg.svd(J)
print("sv max %.3e min %.3e" % (s[0], s[-1]))
c = U.conj().T @ (-F)
dz_c = c / s
print("weak modes: sigma, |u.F|, |step|, |V[Delta]|, Delta contribution")
for k in range(len(s) - 1, len(s) - 14, -1):
    print("  %.2e  %.2e  %.2e  %.2e  %.2e" % (s[k], abs(c[k]), abs(dz_c[k]), abs(Vh[k, -1]), abs(dz_c[k] * Vh[k, -1])))
for cut in [1e-9, 1e-10, 1e-11, 1e-12, None]:
    dz = np.linalg.lstsq(J, -F, rcond=cut)[0]
    zt = zc + dz
    Ft = Sc.residual(zt[None, :])[0]
    print("cut %s: |dz| %.3e dDelta %.3e  max|F| after one step %.3e" % (cut, np.linalg.norm(dz), dz[-1].real, np.max(np.abs(Ft))), flush=True)
# Newton from this state with each cut
for cut in [1e-9, 1e-11]:
    zz, h, st = newton_floor(Sc, zc.copy(), maxit=8, verbose=False, floor_from=0.0, cut=cut)
    print("newton cut %s: %s %s Delta %r" % (cut, st, " ".join(f"{x[0]:.2e}" for x in h), zz[-1]), flush=True)
