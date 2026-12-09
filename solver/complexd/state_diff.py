"""
Two converged states of dss_c at the same D and Delta_ref (#1232 criteria.md A13): how the difference dz lies against the singular
bands of J at the first state. Prints |dz|, |J dz|/|dz|, max|F| at each state, and the share of |dz|^2 in the right singular vectors with
sigma in each decade band; Delta's difference.

usage: python3 state_diff.py A.npz B.npz      (J is built at B)
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
from dss_c import DSSMultiC                       # noqa: E402
from real_baseline import NODES, KW               # noqa: E402

da, db = np.load(sys.argv[1]), np.load(sys.argv[2])
za, zb = da["z"].astype(complex), db["z"].astype(complex)
N = int(db["N"])
D = complex(float(db["D_re"]), float(db["D_im"])) if "D_re" in db else complex(float(str(db["D"])), 0.0)
dref = float(db["Delta_ref"]) if "Delta_ref" in db else round(zb[-1].real, 2)
S = DSSMultiC(NODES, D - 2, N=N, Delta_ref=dref, **KW)
S.jac_eps, S.jac_central = 1e-5, True
Fa, Fb = S.residual(za[None, :])[0], S.residual(zb[None, :])[0]
F, J = S.jacobian(zb)
U, s, Vh = np.linalg.svd(J)
dz = za - zb
c = Vh.conj() @ dz                                  # components on the right singular vectors (rows of Vh are v^H)
print(f"D {D} dref {dref}  max|F| A {np.abs(Fa).max():.2e}  B {np.abs(Fb).max():.2e}  |dz| {np.linalg.norm(dz):.3e}  |z_B| {np.linalg.norm(zb):.3e}")
print(f"dDelta {dz[-1]:.3e}   |J dz|/|dz| {np.linalg.norm(J @ dz) / np.linalg.norm(dz):.3e}   (sigma_max {s[0]:.2e})")
edges = [1e1, 1e-2, 1e-4, 1e-5, 1e-6, 1e-7, 0]
for hi, lo in zip(edges[:-1], edges[1:]):
    m = (s <= hi) & (s > lo)
    print(f"  sigma in ({lo:.0e}, {hi:.0e}]: {m.sum():3d} vectors, share of |dz|^2 {np.sum(np.abs(c[m]) ** 2) / np.sum(np.abs(c) ** 2):.4f}")
