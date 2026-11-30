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
  9. turning points (step 2): for the theta harmonic j (S_th = i kappa, kappa = j/n) the eikonal's discriminant in
     S_x is x^2 c^2 (c^2 - 4 omega kappa x^2 (omega kappa + i)): no real turning point for kappa != 0, none at all for
     kappa = 0; the fast root moves by kappa s1, s1 = -2 i omega x/(x^2 - c^2), so harmonic j of the fast amplitude
     carries (1 - x^2)^(-i omega j) at c = 1, the -i lambda (lambda = omega j) of the horizon exponent sigma
 10. validity at the regular singular points: S0''/S0'^2 = 1 - 3 x^2, so |S''|/(n S'^2) <= 2/n on [0, 1]; the exact
     exponents are 1 and 1 - n at the centre (the fast one with M = P, the fast vector at x = 0) and
     sigma = (n/2 - 1 + g - i lambda)/(1 - g) at the horizon (c = 1 - g u, G = g, u = 1 - x), against WKB's -n and n/2
 11. the anti-Stokes line: Re S0 = 0 is Re z = 1/2; on the real axis x* = 1/sqrt 2, S0'(x*) = -2 sqrt 2, and
     n S0(x* - d/n) -> 2 sqrt 2 d, so E = e^(2 sqrt 2 d) at a last node d/n inside x*
 12. the join: with E_N = ((1+a) t/(1-t))^N (N = n/2, or an integer next to it), a series Y in t has exactly one
     split Y = sum_j E_N^j A_j with deg A_j < N (the map from the A_j to Y's first J N coefficients is block
     triangular with blocks (1+a)^(j N) I); the horizon element's value at the last node is sum_j E_N(t_l)^j A_j(t_l)

 13. the interior equations (step 6): on [0, x_l] the eps^0 part of form (ii) is form S's own equations in F0, and
     with E = x^-n (1 - x^2)^(n/2) written out the eps^1 part, d/d eps of form S at F0 + eps E F1 divided by E, is
     the G-frame system with lambda = n/(x (x^2 - 1)):
       x (x -+ c)(P_x + lambda P) ..., x (C_x + lambda C) - dG, omega Bt_th - ((n-1) + q) Bt - dq B,
     whose only denominators are x, x^2 - 1 and B: F1's coefficients are singular at x = 0, +-1 and where
     x -+ c = 0 (the leading coefficients), and nowhere else on the real interval
 14. the centre (step 6): E x^n -> 1 as x -> 0 (E z^(n/2) -> 1 as z -> 0); in the G frame (F1 = Y/E) the
     indicial exponents are {1, 1 + n} for any c(0) = c0, with vectors (1, 1) (the fast mode, Y ~ x^(1-n)) and
     (1, -1) (Y ~ x, the slow regular mode); the order-k matrix is c0 [[1-k+n/2, -n/2], [n/2, k-1-n/2]], det
     -c0^2 (k-1)(k-1-n), singular only at k = 1 and k = n + 1. So the regular solution's condition on F1 is that
     its exponent-1 coefficient vanishes; what remains, x^(1+n) (1, -1), is E^-1 times a slow regular solution,
     which belongs to F0, so F1 = 0 on [0, x_l]

With --states=DIR, the stored states (npz with meta) are listed with the numbers of steps 1 and 2: omega j_max/n
(j_max = M - 1, the odd grid's top harmonic), the turning point |x_tp| of j_max, the last node's d = n (x* - x_l)
and ln E(x_l) = n S0(x_l), and the Moebius saddle orders k_j = (j n/2)/(1 - t_l) at which the coefficients of E^j
in t peak at the last node (t_l = (1 - z_l)/(1 + a z_l), a = hmob; a = 0 is w = 1 - z).

Controls: --mutate=N (N = 1..14) breaks check N on purpose; that check must FAIL. --mutate=sign takes S -> -S
wherever S0 is used (checks 3, 4, 6, 8, 11, 13, 14 must FAIL: no fast mode has the opposite sign).

Usage: python3 derive_s.py [--mutate=N|sign] [--states=DIR]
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

# 9. turning points for the harmonic j
kap, lam, g, u = sp.symbols("kappa lambda g u", positive=True)
c = sp.Symbol("c", positive=True)  # real c > 0, so that im() resolves
Sxk = sp.Symbol("S_x")
Fk = (x**2 * Sxk + sp.I * om * kap * x) ** 2 - x * c * Sxk * (x * c * Sxk + c)
qa, qb, qc = (sp.Poly(sp.expand(Fk), Sxk).coeff_monomial(Sxk**k) for k in (2, 1, 0))
disc = sp.expand(qb**2 - 4 * qa * qc)
ref9 = x**2 * c**2 * (c**2 - 4 * om * kap * x**2 * (om * kap + (-sp.I if MUTN == 9 else sp.I)))
ok9 = zero(disc - ref9)
xtp2 = c**2 / (4 * om * kap * (om * kap + sp.I))
ok9 &= zero(sp.im(sp.expand_complex(xtp2)) + c**2 / (4 * om * kap * (1 + om**2 * kap**2)))
ok9 &= zero(disc.subs(kap, 0) - x**2 * c**4)
s1 = -2 * sp.I * om * x / (x**2 - c**2)
Fs = sp.series(Fk.subs(Sxk, c**2 / (x * (x**2 - c**2)) + kap * s1), kap, 0, 2).removeO()
ok9 &= zero(Fs)
ok9 &= zero(n * (kap * s1).subs({c: 1, kap: lam / (om * n)}) - sp.diff(-sp.I * lam * sp.log(1 - x**2), x))
report(9, "harmonic j: disc = x^2 c^2 (c^2 - 4 om kap x^2 (om kap + i)), no real turning point; s1 -> w^(-i om j)", ok9)

# 10. validity at the centre and the horizon
S0 = -sp.log(x) + sp.log(1 - x**2) / 2
ok10 = zero(sp.diff(S0, x, 2) / sp.diff(S0, x) ** 2 - (1 - (2 if MUTN == 10 else 3) * x**2))
s_, P0, M0, M1 = sp.symbols("s P0 M0 M1")
pc, mc = x**s_ * P0, x**s_ * M0
e3 = sp.expand((x * (x - 1) * sp.diff(pc, x) + pc - (n / 2) * (pc + mc)) / x**s_)
e4 = sp.expand((x * (x + 1) * sp.diff(mc, x) - mc + (n / 2) * (pc + mc)) / x**s_)
Nc = sp.Matrix([[sp.diff(e.subs(x, 0), v) for v in (P0, M0)] for e in (e3, e4)])
roots = sp.solve(sp.factor(Nc.det()), s_)
ok10 &= set(sp.simplify(r) for r in roots) == {sp.Integer(1), 1 - n}
ok10 &= all(zero(v) for v in Nc.subs(s_, 1 - n) * sp.Matrix([1, 1]))
xh, ch = 1 - u, 1 - g * u
ph, mh = u**s_ * P0, u**(s_ + 1) * M1
dph = -sp.diff(ph, u)
e3h = xh * (xh - ch) * dph + sp.I * lam * xh * ph - g * ph + ch * ph - (n / 2) * ch * (ph + mh)
lead = sp.limit(sp.simplify(e3h / u**s_), u, 0)
sig = sp.solve(lead, s_)
ok10 &= len(sig) == 1 and zero(sig[0] - (n / 2 - 1 + g - sp.I * lam) / (1 - g))
report(10, "S0''/S0'^2 = 1 - 3x^2; centre exponents {1, 1-n} (fast: M = P); horizon sigma = (n/2-1+g-i lam)/(1-g)", ok10)

# 11. the anti-Stokes line and the last node
xi, eta, dd = sp.symbols("xi eta d", real=True)
zc = xi + sp.I * eta
ok11 = zero(sp.expand(abs(1 - zc) ** 2 - abs(zc) ** 2) - (1 - 2 * xi))
xs = 1 / sp.sqrt(2)
S0s = SGN * S0
ok11 &= zero(S0s.subs(x, xs)) and zero(sp.diff(S0s, x).subs(x, xs) + 2 * sp.sqrt(2))
lim = sp.limit(n * S0s.subs(x, xs - dd / n), n, sp.oo)
ok11 &= zero(lim - (2 * sp.sqrt(2) * dd if MUTN != 11 else sp.sqrt(2) * dd))
report(11, "anti-Stokes: Re S0 = 0 is Re z = 1/2; x* = 1/sqrt 2, S0'(x*) = -2 sqrt 2; n S0(x* - d/n) -> 2 sqrt 2 d", ok11)

# 12. the band split at the horizon element
Nb, Jb = 3, 3
Eb = ((1 + a_) * t / (1 - t)) ** Nb
db = Nb + 1 if MUTN == 12 else Nb
cof = [[sp.Symbol("A%d_%d" % (j, i)) for i in range(db)] for j in range(Jb)]
Yb = sum(Eb**j * sum(cof[j][i] * t**i for i in range(db)) for j in range(Jb))
ser = sp.series(Yb, t, 0, Jb * Nb).removeO()
unk = [v for row in cof for v in row]
Mb = sp.Matrix([[sp.diff(ser, v).coeff(t, k) for v in unk] for k in range(Jb * Nb)])
ok12 = Mb.shape[0] == Mb.shape[1] and Mb.rank() == len(unk)
ok12 &= ok12 and zero(Mb.det() - (1 + a_) ** (Nb * Nb * Jb * (Jb - 1) // 2))
report(12, "join: Y = sum_j E_N^j A_j, deg A_j < N, is unique (block triangular, det (1+a)^(N^2 J(J-1)/2))", ok12)

# 13. the interior equations of F0 and F1 with E written out
fn = {nm: sp.Function(nm)(x, th) for nm in ("p0", "m0", "c0", "B0", "p1", "m1", "c1", "B1")}
Ex = (x ** (-n) * (1 - x**2) ** (n / 2)) ** SGN
E0 = form_s(fn["p0"], fn["m0"], fn["c0"], fn["B0"])[:4]
Ee = form_s(*(fn[nm + "0"] + eps * Ex * fn[nm + "1"] for nm in ("p", "m", "c", "B")))[:4]
nm13 = ["p0", "m0", "c0", "B0", "p1", "m1", "c1", "B1"]
ok13 = True
for key, e0, ee in zip(("c", "p", "m", "B"), E0, Ee):
    # the eps^0 part is form S at F0
    ok13 &= zero(freeze(ee.subs(eps, 0), nm13, ()) - freeze(e0, nm13, ()))
g13 = {}
for key, ee in zip(("c", "p", "m", "B"), Ee):
    d1 = sp.diff(ee, eps).subs(eps, 0).doit() / Ex
    g13[key] = sp.expand(sp.powsimp(sp.expand(freeze(d1, nm13, ())), force=True))
lam13 = (-1 if MUTN == 13 else 1) * n / (x * (x**2 - 1))
(p0, m0, c0, B0, p1, m1, c1, B1, p0x, m0x, p1x, m1x, c1x, p1t, m1t, B1t) = sp.symbols(
    "p0 m0 c0 B0 p1 m1 c1 B1 p0_x m0_x p1_x m1_x c1_x p1_t m1_t B1_t")
G0s = (n - 1) * c0 * (1 / B0 - 1)
dG = (n - 1) * (c1 * (1 / B0 - 1) - c0 * B1 / B0**2)
q0s = p0**2 + m0**2 - c0 * (p0**2 - m0**2) / x
dq = 2 * p0 * p1 + 2 * m0 * m1 - c1 * (p0**2 - m0**2) / x - c0 * (2 * p0 * p1 - 2 * m0 * m1) / x
G13 = {
    "p": x * (x - c0) * (p1x + lam13 * p1) - x * c1 * p0x + om * x * p1t - dG * p0 - G0s * p1 + c1 * p0 + c0 * p1
    - (n / 2) * (c1 * (p0 + m0) + c0 * (p1 + m1)),
    "m": x * (x + c0) * (m1x + lam13 * m1) + x * c1 * m0x + om * x * m1t + dG * m0 + G0s * m1 - c1 * m0 - c0 * m1
    + (n / 2) * (c1 * (p0 + m0) + c0 * (p1 + m1)),
    "c": x * (c1x + lam13 * c1) - dG,
    "B": om * B1t - ((n - 1) + q0s) * B1 - dq * B0,
}
for key in ("c", "p", "m", "B"):
    ok13 &= zero(g13[key] - G13[key])
    allowed = {x, x - 1, x + 1, B0}
    ok13 &= all(f in allowed for f, _ in sp.factor_list(sp.denom(sp.together(G13[key])))[1])
report(13, "interior: eps^0 = form S at F0; eps^1 / E = the G frame, lambda = n/(x(x^2-1)); denominators x, x^2-1, B", ok13)

# 14. the centre in the G frame
s14, P0c, M0c, cz = sp.symbols("s P0c M0c c_z")
ok14 = zero(sp.limit((Ex * x ** (n if MUTN != 14 else n - 1)).subs(n, 8), x, 0) - 1)
ok14 &= zero(sp.limit(((((1 - z) / z) ** (n / 2)) ** SGN * z ** (n / 2)).subs(n, 8), z, 0) - 1)
# leading x^s parts of the G-frame p and m rows G13 (verified against form S above) at the centre: F0 = (p, m, c, B)
# = (pz x, -pz x, c_z, 1), so G = 0; F1 = x^s (P0c, M0c, C0c, Bt0c); theta derivatives enter one order higher
pz, C0c, Bt0c = sp.symbols("p_z C0c Bt0c")
xs_ = x ** s14
sub14 = {p0: pz * x, m0: -pz * x, c0: cz, B0: 1, p0x: pz, m0x: -pz, p1: xs_ * P0c, m1: xs_ * M0c, c1: xs_ * C0c,
         B1: xs_ * Bt0c, p1x: s14 * xs_ / x * P0c, m1x: s14 * xs_ / x * M0c, p1t: 0, m1t: 0}
if MUTN == 14:
    sub14[p1x] = (s14 + 1) * xs_ / x * P0c
e3c, e4c = (sp.limit(sp.expand(sp.powsimp(sp.expand(G13[k].subs(sub14) / xs_), force=True)), x, 0) for k in ("p", "m"))
ok14 &= not (e3c.has(C0c) or e3c.has(Bt0c) or e4c.has(C0c) or e4c.has(Bt0c))
Ngc = sp.Matrix([[sp.diff(e, v) for v in (P0c, M0c)] for e in (e3c, e4c)])
ok14 &= set(sp.simplify(r) for r in sp.solve(sp.factor(Ngc.det()), s14)) == {sp.Integer(1), 1 + n}
ok14 &= all(zero(v) for v in Ngc.subs(s14, 1) * sp.Matrix([1, 1]))
ok14 &= all(zero(v) for v in Ngc.subs(s14, 1 + n) * sp.Matrix([1, -1]))
kk = sp.Symbol("k")
mu = cz * sp.Matrix([[1 - kk + n / 2, -n / 2], [n / 2, kk - 1 - n / 2]])
ok14 &= all(zero(v) for v in (Ngc.subs(s14, kk) - mu)) and zero(mu.det() + cz**2 * (kk - 1) * (kk - 1 - n))
report(14, "centre: E x^n -> 1; G-frame exponents {1, 1+n}, (1,1) fast, (1,-1) slow; order-k det -c0^2 (k-1)(k-1-n)", ok14)

if "states" in opts:
    import glob
    import json
    import math

    import numpy as np

    print("\n%9s %4s %10s %8s %8s %9s %8s %8s %7s %7s %7s %6s" % ("D", "M", "Delta", "a", "om j/n", "|x_tp|", "x_l",
          "d", "lnE_l", "k_1", "k_2", "ks"))
    for f in sorted(glob.glob(opts["states"] + "/*.npz")):
        d = np.load(f, allow_pickle=True)
        if "meta" not in d.files:
            continue
        mt = json.loads(str(d["meta"]))
        Dv, M, nv = float(mt["D"]), int(mt["M"]), float(mt["D"]) - 2
        Dl = float(d["zh"][-1] + d["zl"][-1])
        omv = 2 * math.pi / Dl
        r = omv * (M - 1) / nv
        xtp = 1 / math.sqrt(4 * r * math.sqrt(1 + r * r))
        xl = float(mt["nodes"][-1])
        zl = xl * xl
        av = float(mt.get("hmob", 0.0))
        tl = (1 - zl) / (1 + av * zl)
        lnE = nv * (-math.log(xl) + 0.5 * math.log(1 - zl))
        k1, k2 = 0.5 * nv / (1 - tl), nv / (1 - tl)
        print("%9.0f %4d %10.6f %8.3f %8.4f %9.3f %8.5f %8.3f %7.2f %7.0f %7.0f %6d" % (Dv, M, Dl, av, r, xtp, xl,
              nv * (1 / math.sqrt(2) - xl), lnE, k1, k2, int(mt["ks"])))

print("all PASS" if all(results) else "FAIL", flush=True)
sys.exit(0 if all(results) else 1)
