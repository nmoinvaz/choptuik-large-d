"""Symbolic check of the spherical scalar field equations in double null coordinates.

Metric ds^2 = -Om^2 du dv + r^2 dOmega_2, field equations R_ab = 2 d_a phi d_b phi (D = 4). Checks, with
sympy and nothing imported from cone_*.py, the equations that notes/SECOND_EXISTENCE_D4_review.md section 1
uses:
  E1  r f_uv + r_u f_v + r_v f_u = 0                        (wave equation)
  E2  r r_uv + r_u r_v + Om^2/4 = 0                         (R_thth = 0)
  E3  r_vv - 2 c_v r_v + r f_v^2 = 0,  c = ln Om            (R_vv = 2 f_v^2)
  E4  the same with u
  E5  c_uv = -r_uv / r - f_u f_v                            (R_uv = 2 f_u f_v)
  E6  m = (r/2)(1 + 4 r_u r_v / Om^2) has m_v = -2 r^2 r_u f_v^2 / Om^2 and r_uv = -m Om^2 / (2 r^2)
Exit 0 when all hold. --mutate=sign flips the sign of the scalar term in E3, --mutate=mass doubles the right
side of E6's m_v: each must exit 1.
"""
import argparse
import sys

import sympy as sp

ap = argparse.ArgumentParser()
ap.add_argument("--mutate", default="")
args = ap.parse_args()

u, v, th, ph = sp.symbols("u v theta phi_ang")
r = sp.Function("r")(u, v)
Om = sp.Function("Om")(u, v)
f = sp.Function("f")(u, v)
X = [u, v, th, ph]
g = sp.zeros(4)
g[0, 1] = g[1, 0] = -Om**2 / 2
g[2, 2] = r**2
g[3, 3] = r**2 * sp.sin(th) ** 2
gi = g.inv()
sq = sp.sqrt(-g.det())


def Gam(a, b, c):
    return sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(4)) / 2


G = [[[sp.simplify(Gam(a, b, c)) for c in range(4)] for b in range(4)] for a in range(4)]


def Ric(b, c):
    t = 0
    for a in range(4):
        t += sp.diff(G[a][b][c], X[a]) - sp.diff(G[a][b][a], X[c])
        for d in range(4):
            t += G[a][a][d] * G[d][b][c] - G[a][c][d] * G[d][b][a]
    return sp.simplify(t)


Ruu, Rvv, Ruv, Rthth = Ric(0, 0), Ric(1, 1), Ric(0, 1), Ric(2, 2)
fu, fv = sp.diff(f, u), sp.diff(f, v)
ru, rv = sp.diff(r, u), sp.diff(r, v)
c = sp.log(Om)
cu, cv = sp.diff(c, u), sp.diff(c, v)
sgn = -1 if args.mutate == "sign" else 1

box = sum(sp.diff(sq * gi[a, b] * sp.diff(f, X[b]), X[a]) for a in range(4) for b in range(4)) / sq
E1 = sp.simplify(box + 4 * (r * sp.diff(f, u, v) + ru * fv + rv * fu) / (Om**2 * r))
E2 = sp.simplify(Rthth - (Om**2 + 4 * r * sp.diff(r, u, v) + 4 * ru * rv) / Om**2)
E3 = sp.simplify(Rvv - 2 * fv**2 + (2 / r) * (sp.diff(r, v, 2) - 2 * cv * rv + sgn * r * fv**2))
E4 = sp.simplify(Ruu - 2 * fu**2 + (2 / r) * (sp.diff(r, u, 2) - 2 * cu * ru + r * fu**2))
E5 = sp.simplify(Ruv - 2 * fu * fv - (-2 * (sp.diff(c, u, v) + sp.diff(r, u, v) / r + fu * fv)))

m = r / 2 * (1 + 4 * ru * rv / Om**2)
rvv = 2 * cv * rv - r * fv**2
ruv = -(ru * rv + Om**2 / 4) / r
mv = sp.diff(m, v).subs(sp.Derivative(r, (v, 2)), rvv).subs(sp.Derivative(r, u, v), ruv)
mv = mv.subs(sp.Derivative(r, v, u), ruv)
E6a = sp.simplify(mv - (-2 * r**2 * ru * fv**2 / Om**2) * (2 if args.mutate == "mass" else 1))
E6b = sp.simplify(ruv - (-m * Om**2 / (2 * r**2)))

bad = []
for name, e in [("E1", E1), ("E2", E2), ("E3", E3), ("E4", E4), ("E5", E5), ("E6 m_v", E6a), ("E6 r_uv", E6b)]:
    ok = e == 0
    print(name, "ok" if ok else "FAILS: %s" % e)
    if not ok:
        bad.append(name)
sys.exit(1 if bad else 0)
