#!/usr/bin/env python3
"""#1329 (leanhorizon2, row 114): the relations along an ingoing ray that `DSS/HorizonField.lean` starts from, derived with
sympy from the definitions of `solver/cauchy/equations.py` (metric -2 f du dv + r^2 dOmega, u = -exp(-tau), s = ln(r/(-u)),
K = r/(u r_u), m = r h_u/r_u with h the field, r_u = dr/du at fixed v).

    uv run --no-project --with sympy python3 review/derive_leanhorizon2.py          exit 0
    uv run --no-project --with sympy python3 review/derive_leanhorizon2.py --mutate=sign|speed|s

  sign   d ln r = +dtau/K in place of -dtau/K
  speed  K = r/(2 u r_u) in place of r/(u r_u)
  s      s = ln r - tau in place of ln r + tau

Along an ingoing ray (v fixed), u is the only variable: du = e^(-tau) dtau = -u dtau. With r_u, h_u the values of the
partial derivatives at the point, the chain rule gives d ln r/dtau = r_u (-u)/r and dh/dtau = h_u (-u).
"""
import sys

import sympy as sp

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
tau = sp.symbols("tau", real=True)
r, ru, hu = sp.symbols("r r_u h_u", positive=False)
u = -sp.exp(-tau)
du = sp.diff(u, tau)
fails = []


def check(name, ok):
    print(("ok   " if ok else "FAIL ") + name)
    if not ok:
        fails.append(name)


K = r / (u * ru) / (2 if MUT == "speed" else 1)
m = r * hu / ru
dlnr = ru / r * du                    # d ln r / d tau along v = const
dphi = hu * du                        # d phi / d tau
s_expr = sp.log(r) + tau * (-1 if MUT == "s" else 1)
ds = dlnr + sp.diff(s_expr, tau).subs(r, r) - sp.diff(sp.log(r), tau)  # d s/dtau = d ln r/dtau + d tau/dtau (+-1)
check("d ln r / dtau = -1/K", sp.simplify(dlnr - (1 if MUT == "sign" else -1) / K) == 0)
check("d phi / dtau = -m/K", sp.simplify(dphi + m / K) == 0)
check("d phi = m d ln r", sp.simplify(dphi - m * dlnr) == 0)
check("s = ln(r/(-u)) is ln r + tau", sp.simplify(sp.expand_log(sp.log(r / (-u)), force=True) - s_expr) == 0)
check("ds / dtau = 1 - 1/K", sp.simplify(ds - (1 - 1 / K)) == 0)
# the ingoing derivative d/d ln r of q(s, tau) is (1 - K) q_s - K q_tau (equations.py: inn)
qs, qt = sp.symbols("q_s q_tau")
d_tau = qt + qs * (1 - 1 / K)         # dq/dtau along the ray
d_lnr = d_tau / dlnr                  # dq/d ln r
check("d/d ln r = (1 - K) d/ds - K d/dtau", sp.simplify(d_lnr - ((1 - K) * qs - K * qt)) == 0)
print("exit", 1 if fails else 0)
sys.exit(1 if fails else 0)
