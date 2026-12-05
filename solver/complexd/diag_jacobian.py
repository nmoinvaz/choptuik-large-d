"""
Finite-difference Jacobian schemes of dss_c at a converged real state: the columns' differences between schemes, and
Newton (truncated pseudo-inverse, floor rule) from the same perturbed start with each.

usage: python3 diag_jacobian.py STATE.npz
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
zc = z.astype(complex)
Js = {}
for name, eps, cen in [("f1e-7", 1e-7, False), ("f1e-6", 1e-6, False), ("c1e-5", 1e-5, True), ("c1e-4", 1e-4, True), ("c1e-3", 1e-3, True)]:
    t = time.time(); F, J = Sc.jacobian(zc, eps=eps, central=cen); Js[name] = J
    print(name, "J time %.1f s" % (time.time() - t), flush=True)
sc = np.max(np.abs(Js["c1e-5"]))
for a in Js:
    print(a, " ".join(f"{b}:{np.max(np.abs(Js[a] - Js[b])) / sc:.2e}" for b in Js), flush=True)
rng = np.random.default_rng(1)
z0 = z + 1e-5 * rng.standard_normal(len(z)) * np.maximum(np.abs(z), 1e-2); z0[-1] = z[-1] + 1e-5
for name, eps, cen in [("f1e-7", 1e-7, False), ("c1e-5", 1e-5, True), ("c1e-4", 1e-4, True)]:
    Sc.jac_eps, Sc.jac_central = eps, cen
    t = time.time()
    zz, h, st = newton_floor(Sc, z0.astype(complex), maxit=14, verbose=False, floor_from=1e-8, cut=1e-9)
    print(name, st, "iters", len(h) - 1, "max|F| history", " ".join(f"{x[0]:.2e}" for x in h), "Delta", repr(zz[-1]), "%.0f s" % (time.time() - t), flush=True)
