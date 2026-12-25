#!/usr/bin/env python3
"""off_center.py CENTER.json [...] [--roots=0.02,0.05,0.1,0.15] [--nu=9,13,17] [--w=OTHER]: late harmonics of phi off the center at D = infinity.

Forecast (no free number): phi_nu(u)/phi_nu(0) = ((1 + sqrt u)^(i nu omega) + (1 - sqrt u)^(i nu omega))/2, u = 2s/t^2, because the local solution
phi = ln((t - t*)^2 - 2s)/2 splits the center's point of strength 1 into two of strength 1/2. --w=OTHER is the control: the forecast with another omega."""
import sys

import numpy as np

from center import Center

if __name__ == "__main__":
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--")); xs = [float(a) for a in kw.get("roots", "0.02,0.05,0.1,0.15").split(",")]; nus = [int(a) for a in kw.get("nu", "9,13,17").split(",")]
    for path in [a for a in sys.argv[1:] if not a.startswith("--")]:
        c = Center(path, N=256); F = c.co(c.phi); w = float(kw.get("w", c.w)); print(f"{path.split('/')[-1]}  omega {c.w:.6f}  rho {c.rho:.4f}")
        for x in xs:
            if x * x > c.rho: continue
            f = np.polynomial.polynomial.polyval(x * x / c.rho, F); row = []
            for nu in nus:
                a = f[nu] / F[0, nu]; g = ((1 + x)**(1j * nu * w) + (1 - x)**(1j * nu * w)) / 2; b = min((g, g.conjugate()), key=lambda v: abs(v - a)); row.append(f"nu {nu:2d}: {a.real:+.4f}{a.imag:+.4f}i against {b.real:+.4f}{b.imag:+.4f}i off {abs(a - b):.3f}")
            print(f"  sqrt u {x:.3f}  " + "  |  ".join(row))
