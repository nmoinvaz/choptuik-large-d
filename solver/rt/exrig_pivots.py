"""Step 1, the series at the center, order by order (notes/SECOND_EXISTENCE_PROOF_STEPS.md 3.4): the linear forms that the new
unknowns of stage j have in the equations E1, E2, E3, and the absence of every later unknown, for j = 0 to J.

    python3 exrig_pivots.py [--J 7] [--mutate=NAME]      exits 1 on a miss

With t = (u + v)/2, delta = (v - u)/2 and r = sum r_k delta^k (r_1 = e^(c_0)), phi = sum p_k delta^k, c = sum c_k delta^k, the
coefficient of delta^j in E1 (of delta^(j+1) in E2, of delta^j in E3) is, for generic functions r_k, p_k, c_k of t:
  E1_j : -(j + 1)(j + 2) e^(c_0)/4 * p_(j+1) + terms of p_m, m <= j, c_0 and r_k, k <= j + 1 only;
  (E2_(j+1), E3_j) : the matrix of (c_(j+1), r_(j+2)) is  [[e^(2 c_0)/2, -e^(c_0)(j + 2)(j + 3)/4], [-e^(c_0)(j + 1)/2,
      (j + 1)(j + 2)/4]], determinant -(j + 1)(j + 2)^2 e^(2 c_0)/8, and the rest has only p_m, m <= j + 1, c_m, m <= j, r_k, k <= j + 1.
The derivatives of the new unknowns do not occur. So each stage solves for its unknowns without a derivative and the pivots
never vanish: the formal series exists, is unique given phi_0(t) and c_0(t), and (by the symmetry of the equations) has the parity
of notes section 3.4 at every order. Each statement is checked by sympy for j <= J; the all-j proof is the order count in the note.

Mutations (each must exit 1): e3 (a sign in the c_v r_v term of E3), e2 (Omega^2/4 taken as Omega^2/2), e1 (a sign of r_u phi_v).
"""
import sys

import sympy as sp

MUT = None
J = 7
for a in sys.argv[1:]:
    if a.startswith("--mutate="):
        MUT = a.split("=", 1)[1]
    if a.startswith("--J"):
        J = int(a.split("=")[1]) if "=" in a else J
if "--J" in sys.argv:
    J = int(sys.argv[sys.argv.index("--J") + 1])

t, d = sp.symbols("t delta")
KS = J + 4
rc = [None] + [sp.Function(f"r{k}")(t) for k in range(1, KS + 1)]
pc = [sp.Function(f"p{k}")(t) for k in range(KS + 1)]
cf = [sp.Function(f"c{k}")(t) for k in range(KS + 1)]
e0 = sp.exp(cf[0])
rc[1] = e0
Rr = sum(rc[k] * d**k for k in range(1, KS + 1))
Pp = sum(pc[k] * d**k for k in range(KS + 1))
Cc = sum(cf[k] * d**k for k in range(KS + 1))
Du = lambda f: (sp.diff(f, t) - sp.diff(f, d)) / 2
Dv = lambda f: (sp.diff(f, t) + sp.diff(f, d)) / 2
s3 = -1 if MUT == "e3" else 1
s1 = -1 if MUT == "e1" else 1
om = 2 if MUT == "e2" else 1
O2 = e0**2 * sp.series(sp.exp(2 * (Cc - cf[0])), d, 0, KS + 1).removeO()
E1 = Rr * Dv(Du(Pp)) + s1 * Du(Rr) * Dv(Pp) + Dv(Rr) * Du(Pp)
E2 = Rr * Dv(Du(Rr)) + Du(Rr) * Dv(Rr) + om * O2 / 4
E3 = Dv(Dv(Rr)) - 2 * s3 * Dv(Cc) * Dv(Rr) + Rr * Dv(Pp) ** 2

bad = []


def check(name, ok, info=""):
    print(f"{'OK  ' if ok else 'FAIL'} {name} {info}")
    if not ok:
        bad.append(name)


def names(e):
    """Indices ('p', m), ('c', m), ('r', m) of the coefficient functions in e, and those that occur differentiated."""
    fs = {(f.func.__name__[0], int(f.func.__name__[1:])) for f in e.atoms(sp.core.function.AppliedUndef)}
    ds = {(dd.expr.func.__name__[0], int(dd.expr.func.__name__[1:])) for dd in e.atoms(sp.Derivative)}
    return fs, ds


def coef(E, k):
    return sp.expand(sp.expand(E).coeff(d, k))


for j in range(J + 1):
    e1 = coef(E1, j)
    a1 = sp.simplify(sp.diff(e1, pc[j + 1]) + (j + 1) * (j + 2) * e0 / 4)
    fs, ds = names(e1.subs(pc[j + 1], 0))
    later = [x for x in fs if (x[0] == "p" and x[1] >= j + 1) or (x[0] == "r" and x[1] >= j + 2) or x[0] == "c" and x[1] >= 1]
    der = names(e1)[1]
    check(f"E1 stage {j}: coefficient of p_{j + 1}", a1 == 0 and sp.diff(e1, pc[j + 1], 2) == 0, f"residual {a1}")
    check(f"E1 stage {j}: no later unknown, no derivative of p_{j + 1}", not later and ("p", j + 1) not in der, f"later {later}")
    e2, e3 = coef(E2, j + 1), coef(E3, j)
    cj, rj = cf[j + 1], rc[j + 2]
    M = sp.Matrix([[sp.diff(e2, cj), sp.diff(e2, rj)], [sp.diff(e3, cj), sp.diff(e3, rj)]])
    want = sp.Matrix([[e0**2 / 2, -e0 * (j + 2) * (j + 3) / 4], [-e0 * (j + 1) / 2, sp.Rational((j + 1) * (j + 2), 4)]])
    dm = sp.simplify((M - want).applyfunc(sp.simplify))
    det = sp.simplify(M.det() + (j + 1) * (j + 2) ** 2 * e0**2 / 8)
    check(f"E2, E3 stage {j}: matrix of (c_{j + 1}, r_{j + 2})", dm == sp.zeros(2, 2) and det == 0, f"difference {dm.tolist()}")
    for nm, e in (("E2", e2), ("E3", e3)):
        lin = sp.simplify(e - M[0 if nm == "E2" else 1, 0] * cj - M[0 if nm == "E2" else 1, 1] * rj)
        fs, ds = names(lin)
        later = [x for x in fs if (x[0] == "p" and x[1] >= j + 2) or (x[0] == "r" and x[1] >= j + 2) or (x[0] == "c" and x[1] >= j + 1)]
        check(f"{nm} stage {j}: no later unknown", not later, f"later {later}")
        check(f"{nm} stage {j}: new unknowns not differentiated", ("c", j + 1) not in ds and ("r", j + 2) not in ds)

print("PASS" if not bad else "FAIL: " + ", ".join(bad[:6]) + (" ..." if len(bad) > 6 else ""))
sys.exit(1 if bad else 0)
