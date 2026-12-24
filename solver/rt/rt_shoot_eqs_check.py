"""The equations of the RT shooting solver (solver/rt/shoot/src/eqs.rs) derived from Omega_1..4 (rt_horizon.Omegas, EEG's
Eq. (5) as rt_eqs_check.py checks it against the covariant equations), with sympy.

    python3 solver/rt/rt_shoot_eqs_check.py [--mutate=t2|r1|r3|r4|cone]     (exit 1 when a remainder is not zero)

With omega_i^+(t, xi) and omega_i^-(t, xi) independent functions, Omega_i^+ gives D^+ omega_i^- and Omega_i^- gives
D^- omega_i^+, D^+- = +-d_t + mu (1 +- xi) d_xi. The check puts the solver's xi-derivatives into Omega_i^+- (i = 2, 3, 4) and
into the combination of Omega_1^+- without w_t, and asks for a remainder that vanishes identically. It does the same for
the constraint, for the root that gives omega_1 at xi = 1 and for the formula of Delta's zeroth order.
"""
import sys
import sympy as sp
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rt_horizon as rh

X, D, mu = rh.X, sp.Symbol("D"), rh.mu
mut = next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
f = {}
for nm in ("w", "s2", "d2", "s3", "d3", "s4", "d4"):
    f[nm], f[nm + "t"], f[nm + "x"] = sp.symbols(f"{nm} {nm}t {nm}x")
n2, n3 = D - 2, D - 3
w, s2, d2, s3, d3, s4, d4 = (f[k] for k in ("w", "s2", "d2", "s3", "d3", "s4", "d4"))
one = lambda k: sp.Rational(1001, 1000) if mut == k else 1
R1 = 2 * n3 * (w**2 + d2**2) - 4 * n2 * w * s2 * one("r1") + 4 * (s3 * w + d3 * d2) - 2 * (s4**2 + d4**2)
R2 = n3 * (w**2 - 2 * w * s2) - s2**2 + n2 * d2**2
R3 = n3 * (s2 * w - w**2 / 2 - d2**2 / 2) * one("r3") - (s4**2 - d4**2) / 2
R4 = s4 * s2 - d4 * d2 * one("r4")
T = {2: (2 * n3 * w + 2 * s2) * one("t2") + X * R2 / (2 * mu), 3: -n3 * n2 * w + n2 * X * R3 / (2 * mu),
     4: n2 * s4 - n2 * X * R4 / (2 * mu)}
der = {w: (-n2 * w - X * R1 / (8 * mu)) / X}
for i in (2, 3, 4):
    s, d = f[f"s{i}"], f[f"d{i}"]
    Ls, Ld = s + f[f"s{i}t"] / mu, d + f[f"d{i}t"] / mu
    der[s] = (X**2 * Ls + X * Ld - T[i]) / (X * (1 - X**2))
    der[d] = s + X * der[s] + f[f"s{i}t"] / mu
om = {(i, sg): (f[f"s{i}"] + sg * f[f"d{i}"]) / 2 for i in (2, 3, 4) for sg in (1, -1)}
wx = sp.Symbol("wx")


def Dop(sg, e):
    """sg d_t + mu (1 + sg xi) d_xi of an expression linear in the fields."""
    out = 0
    for nm in ("w", "s2", "d2", "s3", "d3", "s4", "d4"):
        c = sp.diff(e, f[nm])
        out += c * (sg * f[nm + "t"] + mu * (1 + sg * X) * (wx if nm == "w" else der[f[nm]]))
    return out


Om = {sg: rh.Omegas(sg, w, {1: om[2, 1], -1: om[2, -1]}, {1: om[3, 1], -1: om[3, -1]}, {1: om[4, 1], -1: om[4, -1]}, Dop, D)
      for sg in (1, -1)}
bad = 0


def report(name, e):
    global bad
    z = sp.simplify(sp.expand(sp.together(e)))
    bad += z != 0
    print(f"{'ok  ' if z == 0 else 'FAIL'} {name}" + ("" if z == 0 else f": remainder {str(z)[:120]}"), flush=True)


for i in (2, 3, 4):
    for sg in (1, -1):
        report(f"Omega_{i}^{'+' if sg > 0 else '-'}", Om[sg][i - 1])
diff = sp.expand(Om[1][0] + Om[-1][0]) if sp.expand(sp.diff(Om[1][0] + Om[-1][0], f["wt"])) == 0 else sp.expand(Om[1][0] - Om[-1][0])
rest = sp.expand(Om[1][0] - Om[-1][0]) if diff == sp.expand(Om[1][0] + Om[-1][0]) else sp.expand(Om[1][0] + Om[-1][0])
report("Omega_1 without w_t", diff.subs(wx, der[w]))
C = f["wt"] + (w - n2 * w) * mu - X * R1 / 8 + (d3 * w + s3 * d2 - w * d2 - s4 * d4) / 2
report("the constraint, Omega_1's other part", rest.subs(wx, der[w]) - 2 * X * C)
# order 0 at xi = 1 of omega_2^+: its xi-derivative drops out of Omega_2^-
p, m, pt = sp.symbols("p m pt")
at1 = {X: 1, s2: p + m, d2: p - m}
h = 2 * mu - (p + m) * one("cone")
c = (mu * m - pt) * 4 + n2 * (p - m) ** 2 - (p + m) ** 2
eq = -pt - mu * p + mu * (n3 * w + p + m) + R2.subs(at1) / 4
report("omega_1 at xi = 1: (w + h)^2 = h^2 - c / n3", eq * 4 / n3 - ((w + h) ** 2 - h**2 + c / n3))
sys.exit(1 if bad else 0)
