"""#1305: sympy check of the closed forms behind the two controls of lean/DSS/Proposition3Bdd.lean.

Shares no code with the Lean proof. It reads only J0, J1 and the field order of FastJet from the Lean
sources, derives the linearization of eq:E3 and eq:E4 by differentiating the equations (not from `lin3`,
`lin4`), and checks, with the exact rational arithmetic of sympy:

  1. control_unbounded_if: for J0 with a1, b1 free and the tail Bb = n^2 = h^-4,
         h^2 * res3 = h^2 * T31 - 1 + h^2 (1 - a1) + 2 h^4 a1      (the closed form of the Lean file)
     and the limit of the right side at h = 0 is -1.
  2. control_unbounded_onlyif: for J1 with the tails a1x = 4n, b1x = 4n/3 and a1 = b1 = 0,
         res3 = res4 = 0 identically in h.
  3. J0 satisfies eq:transport and J1 does not.
  4. The order-n and order-1 parts T30, T31, T40, T41 of the Lean file equal the h^0 and h^2 coefficients
     of h^2 * res (Bb, Cb, tails as free symbols).

    python3 sympy_1305.py                 exit 0 when every check passes
    python3 sympy_1305.py --mutate=NAME   change one coefficient on purpose; must exit 1
"""
import re
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
LEAN = HERE.parent / "DSS" / "Proposition3.lean"
WIP = HERE.parent / "wip" / "Proposition3Bdd.lean"
BDD = HERE.parent / "DSS" / "Proposition3Bdd.lean"
BDD_FILE = BDD if BDD.exists() else WIP

MUTATIONS = ("closed_h4", "closed_const", "closed_h2", "j1_tail", "t31_sign", "j0_transport")
mutate = None
for a in sys.argv[1:]:
    if a.startswith("--mutate="):
        mutate = a.split("=", 1)[1]
        if mutate not in MUTATIONS:
            sys.exit(f"unknown mutation {mutate}; one of {MUTATIONS}")

failures = []


def check(name, ok):
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        failures.append(name)


# ---- read the jets from the Lean sources -------------------------------------------------------------------
src = LEAN.read_text()
m = re.search(r"structure FastJet where\n(.*?)\n\n", src, re.S)
FIELDS = re.findall(r"^  (\w+) : ℝ$", m.group(1), re.M)
assert len(FIELDS) == 32, FIELDS


def read_jet(text, name):
    m = re.search(r"def %s : FastJet :=\s*\n?\s*⟨(.*?)⟩" % name, text, re.S)
    vals = [sp.Rational(v.strip()) for v in m.group(1).replace("\n", " ").split(",")]
    assert len(vals) == 32, (name, len(vals))
    return dict(zip(FIELDS, vals))


J0 = read_jet(src, "J0")
J1 = read_jet(BDD_FILE.read_text(), "J1")

h, a1s, b1s = sp.symbols("h a1 b1")
n = 1 / h**2

# ---- eq:E3, eq:E4 and their linearization, derived here -----------------------------------------------------
P, Px, Pt, M, Mx, Mt, B, C = sp.symbols("p px pt m mx mt b c")
x, w = sp.symbols("x w")
E3 = x * (x - C) * Px + w * x * Pt - (n - 1) * C * (B - 1) * P + C * P - n / 2 * C * (P + M)
E4 = x * (x + C) * Mx + w * x * Mt + (n - 1) * C * (B - 1) * M - C * M + n / 2 * C * (P + M)
VARS = (P, Px, Pt, M, Mx, Mt, B, C)


def linearize(E, u, d):
    t = sp.Symbol("t")
    sub = {v: u[v] + t * d[v] for v in VARS}
    return sp.diff(E.subs(sub, simultaneous=True), t).subs(t, 0)


def point(J, tails=None):
    """u (background) and d (fast perturbation / e^(-n Phi)) for the jet J at h; tails override fields."""
    J = dict(J)
    J.update(tails or {})
    u = {P: h * J["Pb"], Px: h * J["Pbx"], Pt: h * J["Pbt"], M: h * J["Mb"], Mx: h * J["Mbx"], Mt: h * J["Mbt"],
         B: 1 + h**4 * J["Bb"], C: 1 - h**2 * J["G1"] + h**4 * J["Cb"]}
    pa = J["A"] + h**2 * J["a1"] + h**4 * J["a2"]
    pb = J["B"] + h**2 * J["b1"] + h**4 * J["b2"]
    d = {P: pa,
         Px: -n * J["dPhi"] * pa + J["Ax"] + h**2 * J["a1x"] + h**4 * J["a2x"],
         Pt: J["At"] + h**2 * J["a1t"] + h**4 * J["a2t"],
         M: pb,
         Mx: -n * J["dPhi"] * pb + J["Bx"] + h**2 * J["b1x"] + h**4 * J["b2x"],
         Mt: J["Bt"] + h**2 * J["b1t"] + h**4 * J["b2t"],
         B: h**3 * J["be"], C: h**3 * J["ga"]}
    return u, d, J


def res(E, J, tails=None):
    u, d, J = point(J, tails)
    return linearize(E, u, d).subs({x: J["x"], w: J["w"]})


# ---- 4. T30, T31, T40, T41 of the Lean file against the coefficients of h^2 * res -------------------------
syms = {f: sp.Symbol(f) for f in FIELDS}
Jsym = dict(syms)
r3 = sp.expand(h**2 * res(E3, Jsym).subs({x: syms["x"], w: syms["w"]}))
r4 = sp.expand(h**2 * res(E4, Jsym).subs({x: syms["x"], w: syms["w"]}))
S = syms
T30 = -S["x"] * (S["x"] - 1) * S["dPhi"] * S["A"] - (S["A"] + S["B"]) / 2
T40 = -S["x"] * (S["x"] + 1) * S["dPhi"] * S["B"] + (S["A"] + S["B"]) / 2
T31 = (-S["x"] * (S["x"] - 1) * S["dPhi"] * S["a1"] - (S["a1"] + S["b1"]) / 2 - S["x"] * S["G1"] * S["dPhi"] * S["A"]
       + S["x"] * (S["x"] - 1) * S["Ax"] + S["w"] * S["x"] * S["At"] + S["A"] + S["G1"] * (S["A"] + S["B"]) / 2)
T41 = (-S["x"] * (S["x"] + 1) * S["dPhi"] * S["b1"] + (S["a1"] + S["b1"]) / 2 + S["x"] * S["G1"] * S["dPhi"] * S["B"]
       + S["x"] * (S["x"] + 1) * S["Bx"] + S["w"] * S["x"] * S["Bt"] - S["B"] - S["G1"] * (S["A"] + S["B"]) / 2)
if mutate == "t31_sign":
    T31 = T31 + 2 * S["A"]
check("h^0 coefficient of h^2 res3 is T30", sp.expand(r3.coeff(h, 0) - T30) == 0)
check("h^2 coefficient of h^2 res3 is T31", sp.expand(r3.coeff(h, 2) - T31) == 0)
check("h^0 coefficient of h^2 res4 is T40", sp.expand(r4.coeff(h, 0) - T40) == 0)
check("h^2 coefficient of h^2 res4 is T41", sp.expand(r4.coeff(h, 2) - T41) == 0)
check("h^1 and h^3 coefficients of h^2 res3 and res4 vanish",
      all(sp.expand(r.coeff(h, k)) == 0 for r in (r3, r4) for k in (1, 3)))

# ---- 3. eq:transport ----------------------------------------------------------------------------------------
def transport_defect(J):
    return (J["x"] * (1 - J["x"] ** 2) * J["Ax"] - 2 * J["w"] * J["x"] ** 2 * J["At"]
            - (1 + J["x"] - 2 * J["x"] ** 2 * J["G1"] / (1 - J["x"] ** 2)) * J["A"])


J0t = dict(J0)
if mutate == "j0_transport":
    J0t["Ax"] += 1
check("J0 satisfies eq:transport", sp.simplify(transport_defect(J0t)) == 0)
check("J1 does not satisfy eq:transport", sp.simplify(transport_defect(J1)) != 0)

# ---- 1. control_unbounded_if --------------------------------------------------------------------------------
J0p = dict(J0)
J0p.update(a1=a1s, b1=b1s)
tail = {"Bb": h ** -4}                       # the tail Bb = n^2
lhs = sp.simplify(h**2 * res(E3, J0p, tail))
Jt = dict(J0p)
Jt.update(Bb=sp.Symbol("Bb"))                # T31 of J' does not see the tail
T31_J = sp.expand(sp.expand(h**2 * res(E3, Jt)).coeff(h, 2))
c4 = 2 if mutate != "closed_h4" else 3
c0 = -1 if mutate != "closed_const" else -2
c2 = (1 - a1s) if mutate != "closed_h2" else (1 + a1s)
closed = h**2 * T31_J + c0 + h**2 * c2 + c4 * h**4 * a1s
check("control_unbounded_if: h^2 res3 = h^2 T31 - 1 + h^2 (1 - a1) + 2 h^4 a1",
      sp.simplify(lhs - closed) == 0)
check("control_unbounded_if: T30 of J0 is 0", sp.expand(T30.subs({S[f]: J0p[f] for f in FIELDS})) == 0)
check("control_unbounded_if: the closed form tends to -1 as h -> 0", sp.limit(closed, h, 0) == -1)
print("     h^2 res3 =", sp.expand(lhs))
print("     T31(J') =", sp.expand(T31_J))

# ---- 2. control_unbounded_onlyif -----------------------------------------------------------------------------
tails1 = {"a1x": 4 * n, "b1x": sp.Rational(4, 3) * n}
if mutate == "j1_tail":
    tails1 = {"a1x": 4 * n, "b1x": sp.Rational(5, 3) * n}
J1z = dict(J1)
J1z.update(a1=0, b1=0)
check("control_unbounded_onlyif: res3 = 0 for every h", sp.simplify(res(E3, J1z, tails1)) == 0)
check("control_unbounded_onlyif: res4 = 0 for every h", sp.simplify(res(E4, J1z, tails1)) == 0)

if failures:
    print(f"{len(failures)} check(s) FAILED")
    sys.exit(1)
print("all checks passed")
