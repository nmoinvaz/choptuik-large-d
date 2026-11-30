"""Form S with the fast mode factored out (#1126, notes/FACTORED_FORM_S.md): the phase S from the leading large-n
balance and the exact equations for the factored amplitudes, checked with sympy against the unfactored equations.

Form S (hp/src/form_s.rs; n = D - 2, omega = 2 pi / Delta, theta periodic, B = 1/a^2 slaved):

  E1 = x c_x - G,                                   G = (n-1) c (1/B - 1)
  E3 = x (x - c) p_x + omega x p_th - G p + c p - (n/2) c (p + m)
  E4 = x (x + c) m_x + omega x m_th + G m - c m + (n/2) c (p + m)
  E5 = omega B_th - [(n-1) + q] B + (n-1),          q = ((x - c) p^2 + (x + c) m^2) / x

On the converged states G = O(1/n), c - 1 = O(1/n), p and m = O(n^-1/2) (#1126 scal.py), so the only O(n) terms
are n S_x and (n/2) c (p + m).

Checks, each printed with PASS/FAIL (exit status 1 on any FAIL):
  1. parity form of the slaving: q = (U^2 + z V^2)/2 - c U V (U = p + m, V = (p - m)/x, z = x^2); with X = B - 1,
     E5 = (omega d_th - (n-1) - q) X - q and G = -(n-1) c X / (1 + X)
  2. leading balance: with (p, m) = e^(n S) (P, M), the O(n) part of e^(-n S) (E3, E4) is N(S) (P, M),
       N = [[s_p - c/2, -c/2], [c/2, s_m + c/2]],  s_p = x (x - c) S_x + omega x S_th,  s_m = x (x + c) S_x + omega x S_th,
     with det N = (x^2 S_x + omega x S_th)^2 - x c S_x (x c S_x + c)
  3. S = S(x): det N = x S_x (x (x^2 - c^2) S_x - c^2), roots S_x = 0 (slow, M = -P: U = 0) and
     S_x = c^2 / (x (x^2 - c^2)) (fast, M/P = (c - x)/(c + x): U = c V); N annihilates each root's vector
  4. S0 at c = 1: S0 = -ln x + ln(1 - x^2)/2 = ln((1 - z)/z)/2, S0' = 1/(x (x^2 - 1)); in the Moebius variable
     z = (1 - t)/(1 + a t), E = e^(n S0) = ((1 + a) t/(1 - t))^(n/2), whose coefficient of t^(n/2 + j) is
     (1 + a)^(n/2) C(n/2 + j - 1, j) (n = 2..12 even); d ln E/dz = -(n/2)/(z (1 - z))
  5. form (i), one factor on every field: (p, m) = E (P, M) for any S(x) turns E3, E4 into E times
     x (x -+ c)(P_x + n S' P) + ... exactly, and q into E^2 q(P, M); c and B keep their equations
  6. form (i) at S = S0, c = 1: N(S0') annihilates the fast vector (1, (1 - x)/(1 + x)) and leaves the slow vector
     (1, -1) with n (1/(1 + x), 1/(1 - x)), so a slow component enters A as E^-1 Y; E^-1 = ((1 - w)/w)^(n/2),
     w = 1 - z, has a pole of order n/2 at the horizon (n = 8)
  7. form (ii), trans-series: every field F = F_0 + eps E F_1 + eps^2 E^2 F_2 (E = e^(n S(x)), any S): the eps^j
     part of E1, E3, E4, E5 is E^j times an expression free of E (j = 0, 1, 2), and the eps^1 part is the
     linearization about F_0 with d_x -> d_x + n S' (written out below, L1)
  8. the O(n) blocks of the hierarchy at S = S0, c_0 = 1: the (p_j, m_j) block is N(j S0'), with
     det N(j S0') = j (j - 1)/(x^2 - 1): singular only for j = 0 (slow) and j = 1 (fast, null vector the fast vector),
     so the amplitudes F_j, j >= 2, are slaved algebraically; the c_j row's O(n) coefficient is j n x S0' != 0

Controls: --mutate=N (N = 1..8) breaks check N on purpose; that check must FAIL. --mutate=sign takes S -> -S
wherever S0 is used (checks 3, 4, 6, 8 must FAIL: no fast mode has the opposite sign).

Usage: python3 derive_s.py [--mutate=N|sign]
"""
import sys

import sympy as sp

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
MUT = opts.get("mutate", "0")
SGN = -1 if MUT == "sign" else 1
MUTN = int(MUT) if MUT.isdigit() else 0
results = []


def report(k, name, ok):
    results.append(ok)
    print("%d. %-86s %s" % (k, name, "PASS" if ok else "FAIL"), flush=True)


def zero(e):
    return sp.simplify(sp.expand(e)) == 0


x, z, t, w, n, om, th, a_ = sp.symbols("x z t w n omega theta a", positive=True)
eps = sp.Symbol("epsilon")


def form_s(p, m, c, B, mut_flux=False, mut_half=False, G=None):
    G = (n - 1) * c * (1 / B - 1) if G is None else G
    q = (((x + c) if mut_flux else (x - c)) * p**2 + ((x - c) if mut_flux else (x + c)) * m**2) / x
    half = -n / 2 if mut_half else n / 2
    E1 = x * sp.diff(c, x) - G
    E3 = x * (x - c) * sp.diff(p, x) + om * x * sp.diff(p, th) - G * p + c * p - (n / 2) * c * (p + m)
    E4 = x * (x + c) * sp.diff(m, x) + om * x * sp.diff(m, th) + G * m - c * m + half * c * (p + m)
    E5 = om * sp.diff(B, th) - ((n - 1) + q) * B + (n - 1)
    return E1, E3, E4, E5, G, q


def freeze(e, names, xonly=("S",)):
    """Replace f(x, th), f_x and f_th by plain symbols f, f_x, f_t (first derivatives only); xonly are f(x)."""
    e = e.doit()
    rep = {}
    for nm in names:
        f = sp.Function(nm)
        args = (x,) if nm in xonly else (x, th)
        F = f(*args)
        rep[sp.Derivative(F, x)] = sp.Symbol(nm + "_x")
        if len(args) == 2:
            rep[sp.Derivative(F, th)] = sp.Symbol(nm + "_t")
    e = e.subs(rep)
    for nm in names:
        args = (x,) if nm in xonly else (x, th)
        e = e.subs(sp.Function(nm)(*args), sp.Symbol(nm))
    return e


# 1. parity form of q and the slaving of X = B - 1
pf, mf, cf, Bf = (sp.Function(s)(x, th) for s in ("p", "m", "c", "B"))
E1, E3, E4, E5, G, q = form_s(pf, mf, cf, Bf, mut_flux=(MUTN == 1))
U_, V_, c_, X_ = sp.symbols("U V c X")
q_par = q.subs({pf: (U_ + x * V_) / 2, mf: (U_ - x * V_) / 2, cf: c_})
Xf = sp.Function("X")(x, th)
E5X = E5.subs(Bf, 1 + Xf).doit()
GX = G.subs(Bf, 1 + Xf)
ok1 = zero(q_par - ((U_**2 + x**2 * V_**2) / 2 - c_ * U_ * V_))
ok1 &= zero(E5X - ((om * sp.diff(Xf, th) - (n - 1) * Xf - q * Xf) - q))
ok1 &= zero(GX + (n - 1) * cf * Xf / (1 + Xf))
report(1, "parity q = (U^2 + z V^2)/2 - c U V; (omega d_th - (n-1) - q) X = q; G = -(n-1) c X/(1+X)", ok1)

# 2. the leading large-n balance
Sf = sp.Function("S2")(x, th)  # S with theta dependence, for the general eikonal
Pf, Mf, Gf = (sp.Function(s)(x, th) for s in ("P", "M", "G"))
# G is O(1/n) on the states, so it enters as a given n-free coefficient
_, E3n, E4n, _, _, _ = form_s(sp.exp(n * Sf) * Pf, sp.exp(n * Sf) * Mf, cf, Bf, mut_half=(MUTN == 2), G=Gf)
rows = []
for E in (E3n, E4n):
    e = sp.expand(sp.powsimp(sp.expand(E.doit() * sp.exp(-n * Sf))))
    e = sp.expand(freeze(e, ["P", "M", "c", "S2", "G"]))
    rows.append(e)
P_, M_, Sx, St, c, G_ = sp.symbols("P M S2_x S2_t c G")
Nn = sp.Matrix([[sp.diff(r, s).coeff(n, 1) for s in (P_, M_)] for r in rows])
sp_ = x * (x - c) * Sx + om * x * St
sm_ = x * (x + c) * Sx + om * x * St
Nref = sp.Matrix([[sp_ - c / 2, -c / 2], [c / 2, sm_ + c / 2]])
ok2 = all(zero(v) for v in (Nn - Nref))
ok2 &= all(zero(r.coeff(n, k)) for r in rows for k in range(2, 4))  # nothing above O(n)
ok2 &= zero(Nn.det() - ((x**2 * Sx + om * x * St) ** 2 - x * c * Sx * (x * c * Sx + c)))
report(2, "O(n) part of e^(-nS)(E3, E4) is N(S)(P, M); det N = (x^2 S_x + om x S_th)^2 - x c S_x (x c S_x + c)", ok2)

# 3. the two roots for S = S(x) and their vectors
N0 = Nref.subs(St, 0)
fast = c**2 / (x * (x**2 - c**2))
if MUTN == 3:
    fast = c**2 / (x * (x**2 + c**2))
ok3 = zero(N0.det() - x * Sx * (x * (x**2 - c**2) * Sx - c**2))
ok3 &= all(zero(v) for v in N0.subs(Sx, 0) * sp.Matrix([1, -1]))
ok3 &= zero(N0.subs(Sx, SGN * fast).det())
ok3 &= all(zero(v) for v in N0.subs(Sx, SGN * fast) * sp.Matrix([1, (c - x) / (c + x)]))
report(3, "roots S_x = 0 (vector (1, -1), U = 0) and c^2/(x (x^2 - c^2)) (vector (1, (c-x)/(c+x)), U = c V)", ok3)

# 4. S0 at c = 1, in x, z and the Moebius t
S0x = SGN * (-sp.log(x) + sp.log(1 - x**2) / 2)
ok4 = zero(sp.diff(S0x, x) - 1 / (x * (x**2 - 1)))
S0z = SGN * sp.log((1 - z) / z) / 2
ok4 &= zero(sp.expand_log(S0x.subs(x, sp.sqrt(z)) - S0z, force=True))
ok4 &= zero(sp.diff(n * S0z, z) + (n / 2) / (z * (1 - z)))
zt = (1 - t) / (1 - a_ * t) if MUTN == 4 else (1 - t) / (1 + a_ * t)
ok4 &= zero((1 - zt) / zt - (1 + a_) * t / (1 - t))
for nv in range(2, 13, 2):
    Et = ((1 + a_) * t / (1 - t)) ** (nv // 2)
    ser = sp.series(Et, t, 0, nv // 2 + 8).removeO()
    for j in range(8):
        ok4 &= zero(ser.coeff(t, nv // 2 + j) - (1 + a_) ** (nv // 2) * sp.binomial(nv // 2 + j - 1, j))
report(4, "S0 = ln((1-z)/z)/2, S0' = 1/(x(x^2-1)); E = ((1+a)t/(1-t))^(n/2), [t^(n/2+j)] = (1+a)^(n/2) C(n/2+j-1, j)", ok4)

# 5. form (i): one factor e^(nS) on p and m, any S(x)
S1f = sp.Function("S")(x)
Ef = sp.exp(n * S1f)
_, E3i, E4i, E5i, _, qi = form_s(Ef * Pf, Ef * Mf, cf, Bf)
G0 = (n - 1) * cf * (1 / Bf - 1)
nsp = 0 if MUTN == 5 else n * sp.diff(S1f, x)
A3 = x * (x - cf) * (sp.diff(Pf, x) + nsp * Pf) + om * x * sp.diff(Pf, th) - G0 * Pf + cf * Pf - (n / 2) * cf * (Pf + Mf)
A4 = x * (x + cf) * (sp.diff(Mf, x) + nsp * Mf) + om * x * sp.diff(Mf, th) + G0 * Mf - cf * Mf + (n / 2) * cf * (Pf + Mf)
qA = ((x - cf) * Pf**2 + (x + cf) * Mf**2) / x
ok5 = zero(E3i - Ef * A3) and zero(E4i - Ef * A4) and zero(qi - Ef**2 * qA)
report(5, "form (i): E3, E4 = E (A3, A4) with d_x -> d_x + n S' on (P, M); q = E^2 q(P, M) (identity, any S)", ok5)

# 6. form (i) at S0: the slow component is not O(1) in A
N1 = N0.subs(c, 1)
S0p = SGN * 1 / (x * (x**2 - 1))
vf = sp.Matrix([1, (1 - x) / (1 + x)])
vs = sp.Matrix([1, -1])
ok6 = all(zero(v) for v in N1.subs(Sx, S0p) * vf)
rs = N1.subs(Sx, S0p) * vs
ok6 &= zero(rs[0] - 1 / (1 + x)) and zero(rs[1] - 1 / (1 - x))
nv = 8
Einv = ((1 - w) / w) ** (nv // 2) if MUTN != 6 else ((1 - w) / w) ** (nv // 2) * w ** (nv // 2)
lead = sp.series(Einv, w, 0, 1).removeO()
ok6 &= sp.expand(lead * w ** (nv // 2)).subs(w, 0) != 0
report(6, "form (i): N(S0') kills (1, (1-x)/(1+x)); (1, -1) keeps n (1/(1+x), 1/(1-x)); E^-1 ~ w^(-n/2) at w = 0", ok6)

# 7. form (ii): the trans-series F = F0 + eps E F1 + eps^2 E^2 F2
F = {}
for nm in ("p", "m", "c", "B"):
    F[nm] = sum(eps**j * Ef**j * sp.Function("%s%d" % (nm, j))(x, th) for j in range(3))
E1t, E3t, E4t, E5t, _, _ = form_s(F["p"], F["m"], F["c"], F["B"])
names = ["%s%d" % (nm, j) for nm in ("p", "m", "c", "B") for j in range(3)] + ["S"]
orders = {}
ok7 = True
for key, E in (("c", E1t), ("p", E3t), ("m", E4t), ("B", E5t)):
    for j in range(3):
        cj = sp.diff(E, eps, j).subs(eps, 0) / sp.factorial(j)
        cj = sp.expand(sp.powsimp(sp.expand(cj.doit() * sp.exp(-j * n * S1f))))
        ok7 &= not cj.has(sp.exp)
        orders[(key, j)] = sp.expand(freeze(cj, names))
# the explicit linearization L1 (rows c, p, m, B)
p0, m0, c0, B0, p1, m1, c1, B1 = sp.symbols("p0 m0 c0 B0 p1 m1 c1 B1")
p0x, m0x, p1x, m1x, c1x, p1t, m1t, B1t = sp.symbols("p0_x m0_x p1_x m1_x c1_x p1_t m1_t B1_t")
Sxs = sp.Symbol("S_x")
ns = -n * Sxs if MUTN == 7 else n * Sxs
G0s = (n - 1) * c0 * (1 / B0 - 1)
G1s = (n - 1) * (c1 * (1 / B0 - 1) - c0 * B1 / B0**2)
q0s = ((x - c0) * p0**2 + (x + c0) * m0**2) / x
q1s = (2 * (x - c0) * p0 * p1 + 2 * (x + c0) * m0 * m1 - c1 * (p0**2 - m0**2)) / x
L1 = {
    "c": x * (c1x + ns * c1) - G1s,
    "p": x * (x - c0) * (p1x + ns * p1) - x * c1 * p0x + om * x * p1t - G0s * p1 - G1s * p0 + c0 * p1 + c1 * p0
    - (n / 2) * (c0 * (p1 + m1) + c1 * (p0 + m0)),
    "m": x * (x + c0) * (m1x + ns * m1) + x * c1 * m0x + om * x * m1t + G0s * m1 + G1s * m0 - c0 * m1 - c1 * m0
    + (n / 2) * (c0 * (p1 + m1) + c1 * (p0 + m0)),
    "B": om * B1t - ((n - 1) + q0s) * B1 - q1s * B0,
}
for key in ("c", "p", "m", "B"):
    ok7 &= zero(orders[(key, 1)] - L1[key])
report(7, "form (ii): eps^j part = E^j x (E-free), j = 0, 1, 2; eps^1 part = L1, the linearization with d_x + n S'", ok7)

# 8. the O(n) blocks at S0 (c0 = 1, G0 = g0 independent of n)
g0 = sp.Symbol("g0")
Bsub = (n - 1) * c0 / ((n - 1) * c0 + g0)  # G0 = (n-1) c0 (1/B0 - 1) = g0
ok8 = True
S0v = SGN * 1 / (x * (x**2 - 1))
if MUTN == 8:
    S0v = 1 / (x * (x**2 + 1))
for j in (1, 2):
    pj, mj, cj = sp.symbols("p%d m%d c%d" % (j, j, j))
    rp = orders[("p", j)].subs({sp.Symbol("B0"): Bsub})
    rm = orders[("m", j)].subs({sp.Symbol("B0"): Bsub})
    rc = orders[("c", j)].subs({sp.Symbol("B0"): Bsub})
    blk = sp.Matrix([[sp.limit(sp.diff(r, v) / n, n, sp.oo) for v in (pj, mj)] for r in (rp, rm)])
    blk = blk.subs({sp.Symbol("S_x"): S0v, c0: 1})
    det = sp.simplify(blk.det())
    ok8 &= zero(det - sp.Rational(j * (j - 1)) / (x**2 - 1))
    if j == 1:
        ok8 &= all(zero(v) for v in blk * vf)
    ccoef = sp.limit(sp.diff(rc, cj) / n, n, sp.oo).subs(sp.Symbol("S_x"), S0v)
    ok8 &= zero(ccoef - j * x * S0v) and not zero(ccoef)
report(8, "O(n) blocks: det N(j S0') = j (j-1)/(x^2 - 1); j = 1 kills the fast vector; c_j row j n x S0' != 0", ok8)

print("all PASS" if all(results) else "FAIL", flush=True)
sys.exit(0 if all(results) else 1)
