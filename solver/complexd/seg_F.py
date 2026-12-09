"""
max|F| of dss_c along the straight segment z(t) = (1 - t) z_A + t z_B between two converged states at the same D and Delta_ref
(#1232 criteria.md A15): |F| small all along is a flat valley, a hump between two small ends is a barrier. Delta's entry is interpolated
with the rest and the RK counts stay at Delta_ref.

usage: python3 seg_F.py A.npz B.npz [--n 9] [--dref 3.2]
"""
import argparse, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
from dss_c import DSSMultiC                       # noqa: E402
from real_baseline import NODES, KW               # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("a"); ap.add_argument("b")
ap.add_argument("--n", type=int, default=9)
ap.add_argument("--dref", type=float, default=3.2)
a = ap.parse_args()
da, db = np.load(a.a), np.load(a.b)
za, zb = da["z"].astype(complex), db["z"].astype(complex)


def D_of(d):
    return complex(float(d["D_re"]), float(d["D_im"])) if "D_re" in d else complex(float(str(d["D"])), 0.0)


assert D_of(da) == D_of(db) and int(da["N"]) == int(db["N"])
S = DSSMultiC(NODES, D_of(da) - 2, N=int(da["N"]), Delta_ref=a.dref, **KW)
ts = [0.0] + [(k + 1) / (a.n + 1) for k in range(a.n)] + [1.0]
Z = np.array([(1 - t) * za + t * zb for t in ts])
F = S.residual(Z)
print(f"D {D_of(da)} N {int(da['N'])} dref {a.dref}  |zA - zB| {np.linalg.norm(za - zb):.3e}")
for t, z, f in zip(ts, Z, F):
    print(f"t {t:.2f}  Delta {z[-1]:.6f}  max|F| {np.abs(f).max():.3e}  |F|_2 {np.linalg.norm(f):.3e}")
