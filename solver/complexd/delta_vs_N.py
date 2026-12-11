"""Delta at real D of each stored converged state against the cut formula's value (decimal strings, mpmath).

usage: python3 delta_vs_N.py STATE.npz [STATE.npz ...]"""
import sys, numpy as np
import mpmath as mp
from formula_cont import DPS, Formula

mp.mp.dps = DPS
f = Formula()
print(f"{'state':>22} {'N':>4} {'D':>5} {'Delta (state)':>22} {'Delta_f':>22} {'Delta - Delta_f':>16}")
for p in sys.argv[1:]:
    d = np.load(p)
    D, N, z = str(d["D"]), int(d["N"]), d["z"]
    Df = f.value(f.D(D))
    print(f"{p.split('/')[-1]:>22} {N:>4} {D:>5} {float(z[-1])!r:>22} {mp.nstr(Df.real, 17):>22} {float(z[-1] - Df.real):>16.4e}")
