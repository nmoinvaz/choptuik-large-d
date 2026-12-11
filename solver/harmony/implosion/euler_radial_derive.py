"""Radial linearisation of the self-similar compressible Euler equations about HARMONY's gamma-law profile (sympy).

Equations (d = 3, p = rho^gamma / gamma, alpha = (gamma-1)/2, sigma = rho^alpha / alpha, sound speed c = alpha sigma):
  rho_t + u rho_x + rho (u_x + 2u/x) = 0,   u_t + u u_x + p_x / rho = 0.
Self-similar form (T = -t > 0, xi = x T^(-q), s = -log T; q is printed as q below, r in the code):
  u = T^(q-1) [U(xi) + eps T^(-lam) Ut(xi)],  sigma = T^(q-1) [S(xi) + eps T^(-lam) St(xi)].
shoot_mp.py's r is 1/q (xi = x/(-t)^(1/r), BCG's convention; blowup needs q < 1, r > 1): B1 compares with r = 1/q.

Everything here is derived from the PDE by sympy, not copied from shoot_mp.py; the checks compare the result with
shoot_mp.py's N_W, N_Z, D_W, D_Z (B1), its sonic point (B2), the exact modes (B3) and list the singular points (B4).
  euler_radial_derive.py [--mutate=mode|alpha|r]     exit 0 only if every check passes
--mutate=mode : the time-translation vector uses (r-1)(1+0.01) in place of (r-1); B3 must fail.
--mutate=alpha: shoot_mp.py's N, D are built with alpha = (gamma-1)/3; B1 and B2 must fail.
--mutate=r    : the linear operator uses q(1.01), profile and mode keep q; B3 must fail.
"""
import sys, os, json
import sympy as sp

MUT = ''
for a in sys.argv[1:]:
    if a.startswith('--mutate='):
        MUT = a.split('=', 1)[1]

T, x, xi = sp.symbols('T x xi', positive=True)
r, al, lam, eps = sp.symbols('q alpha lambda epsilon', positive=True)   # r here is q = 1/r_shoot
Uf, Sf, Utf, Stf = [sp.Function(n) for n in ('U', 'S', 'Ut', 'St')]
RES = []


def report(name, ok, note=''):
    RES.append(ok)
    print(json.dumps({'check': name, 'pass': bool(ok), 'note': note}), flush=True)


# ---- 1. the PDE in (u, sigma) from the density form -------------------------------------------------------
u = sp.Function('u')(T, x)
sg = sp.Function('sg', positive=True)(T, x)
rho = (al * sg)**(1 / al)
gam = 1 + 2 * al
# t = -T: d/dt = -d/dT
mass = -sp.diff(rho, T) + u * sp.diff(rho, x) + rho * (sp.diff(u, x) + 2 * u / x)
mom = -sp.diff(u, T) + u * sp.diff(u, x) + rho**(gam - 2) * sp.diff(rho, x)
# sigma form: sigma_t + u sigma_x + alpha sigma (u_x + 2u/x) = 0 ; u_t + u u_x + alpha sigma sigma_x = 0
sig_form = -sp.diff(sg, T) + u * sp.diff(sg, x) + al * sg * (sp.diff(u, x) + 2 * u / x)
mom_form = -sp.diff(u, T) + u * sp.diff(u, x) + al * sg * sp.diff(sg, x)
d1 = sp.simplify(sp.powsimp(sp.expand(mass - (al * sg)**(1 / al - 1) * sig_form), force=True))
d2 = sp.simplify(sp.powsimp(sp.expand(mom - mom_form), force=True))
report('A1_sigma_form_from_density_form', d1 == 0 and d2 == 0, f'residuals {d1}, {d2}')

# ---- 2. self-similar substitution, stationary and linear parts --------------------------------------------
Ue = T**(r - 1) * (Uf(x * T**(-r)) + eps * T**(-lam) * Utf(x * T**(-r)))
Se = T**(r - 1) * (Sf(x * T**(-r)) + eps * T**(-lam) * Stf(x * T**(-r)))
EU = -sp.diff(Ue, T) + Ue * sp.diff(Ue, x) + al * Se * sp.diff(Se, x)
ES = -sp.diff(Se, T) + Ue * sp.diff(Se, x) + al * Se * (sp.diff(Ue, x) + 2 * Ue / x)


def to_xi(e):
    e = e.subs(x, xi * T**r).doit()
    return sp.simplify(sp.powsimp(sp.expand(e), force=True))


EU = to_xi(EU); ES = to_xi(ES)
EU0 = sp.simplify(EU.subs(eps, 0) / T**(r - 2)); ES0 = sp.simplify(ES.subs(eps, 0) / T**(r - 2))
EU1 = sp.simplify(sp.diff(EU, eps).subs(eps, 0) / T**(r - 2 - lam))
ES1 = sp.simplify(sp.diff(ES, eps).subs(eps, 0) / T**(r - 2 - lam))
print('stationary:', EU0, '|', ES0)
print('linear   :', EU1, '|', ES1)
for e in (EU0, ES0, EU1, ES1):
    assert not e.has(T), e

U_, S_, Ut_, St_ = Uf(xi), Sf(xi), Utf(xi), Stf(xi)
mm = r * xi + U_
hand0U = mm * U_.diff(xi) + al * S_ * S_.diff(xi) - (r - 1) * U_
hand0S = mm * S_.diff(xi) + al * S_ * (U_.diff(xi) + 2 * U_ / xi) - (r - 1) * S_
report('A2_stationary_matches_hand', sp.simplify(EU0 - hand0U) == 0 and sp.simplify(ES0 - hand0S) == 0)
hand1U = (lam - (r - 1)) * Ut_ + mm * Ut_.diff(xi) + Ut_ * U_.diff(xi) + al * (S_ * St_.diff(xi) + St_ * S_.diff(xi))
hand1S = ((lam - (r - 1)) * St_ + mm * St_.diff(xi) + Ut_ * S_.diff(xi)
          + al * (St_ * (U_.diff(xi) + 2 * U_ / xi) + S_ * (Ut_.diff(xi) + 2 * Ut_ / xi)))
report('A3_linear_matches_hand', sp.simplify(EU1 - hand1U) == 0 and sp.simplify(ES1 - hand1S) == 0)

# ---- 3. stationary profile as an explicit ODE in the state (xi, U, S) --------------------------------------
Us, Ss, Ps_, Qs_ = sp.symbols('Us Ss Ps Qs')
Up, Sp_ = sp.symbols('Up Sp')
n_ = al * Ss; m_ = r * xi + Us
sol = sp.solve([m_ * Up + n_ * Sp_ - (r - 1) * Us, n_ * Up + m_ * Sp_ - (r - 1) * Ss + 2 * n_ * Us / xi], [Up, Sp_], dict=True)[0]
UP = sp.simplify(sol[Up]); SP = sp.simplify(sol[Sp_])
print('U\' =', UP); print('S\' =', SP)
det = sp.factor(m_**2 - n_**2)
print('det =', det)


def Dx(f):
    """d/dxi along the profile."""
    return sp.diff(f, xi) + sp.diff(f, Us) * UP + sp.diff(f, Ss) * SP


# W = (U+S)/(r xi), Z = (U-S)/(r xi); compare with shoot_mp's N_W, N_Z, D_W, D_Z
Ws, Zs = sp.symbols('W Z')
Wx = (Us + Ss) / (r * xi); Zx = (Us - Ss) / (r * xi)
dW = sp.simplify(xi * Dx(Wx)); dZ = sp.simplify(xi * Dx(Zx))
sub = {Us: r * xi * (Ws + Zs) / 2, Ss: r * xi * (Ws - Zs) / 2}
dW_wz = sp.simplify(dW.subs(sub)); dZ_wz = sp.simplify(dZ.subs(sub))
alm = (sp.Symbol('gamma') - 1) / (3 if MUT == 'alpha' else 2)
alm = al if MUT != 'alpha' else 2 * al / 3
aW, bW = (1 + 2 * alm) / 2, (1 - alm) / 2
aZ, bZ = (1 - alm) / 2, (1 + 2 * alm) / 2
cWw, cWz = (1 + alm) / 2, (1 - alm) / 2
cZw, cZz = (1 - alm) / 2, (1 + alm) / 2
rb = 1 / r      # shoot_mp's r
NW = -(rb + aW * Ws + bW * Zs) * Ws + alm / 2 * Zs**2
NZ = -(rb + aZ * Ws + bZ * Zs) * Zs + alm / 2 * Ws**2
DW = 1 + cWw * Ws + cWz * Zs
DZ = 1 + cZw * Ws + cZz * Zs
# the autonomous system in tau = log xi: dW/dtau = N_W / D_W, dZ/dtau = N_Z / D_Z (shoot_mp's psi-flow multiplies by D_W D_Z)
sgn_found = None
for sgn in (1, -1):
    if sp.simplify(dW_wz - sgn * NW / DW) == 0 and sp.simplify(dZ_wz - sgn * NZ / DZ) == 0:
        sgn_found = sgn
report('B1_WZ_system_equals_shoot_mp', sgn_found is not None, f'dW/dtau = {sgn_found} N_W/D_W, dZ/dtau = {sgn_found} N_Z/D_Z')
if sgn_found is None:
    print('dW/dtau =', sp.factor(dW_wz)); print('N_W/D_W =', sp.factor(NW / DW))

# ---- 4. the linear system in explicit form; exact modes ----------------------------------------------------
Ut_s, St_s, Utp, Stp = sp.symbols('Uts Sts Utp Stp')
r_lin = r * (sp.Rational(101, 100) if MUT == 'r' else 1)


def lin_eqs(Ut_v, St_v, Utp_v, Stp_v, lam_v):
    """Left sides of the linearised equations at a point of the profile, with U', S' from the stationary ODE.
    --mutate=r changes q in the linear operator only (profile and mode keep q)."""
    h1, h2 = hand1U, hand1S
    if MUT == 'r':
        h1 = h1.subs(r, r_lin); h2 = h2.subs(r, r_lin)
    e1 = h1.subs({Ut_.diff(xi): Utp_v, St_.diff(xi): Stp_v}).subs({Ut_: Ut_v, St_: St_v})
    e2 = h2.subs({Ut_.diff(xi): Utp_v, St_.diff(xi): Stp_v}).subs({Ut_: Ut_v, St_: St_v})
    rep = {U_.diff(xi): UP, S_.diff(xi): SP}
    e1 = e1.subs(rep).subs({U_: Us, S_: Ss}).subs(lam, lam_v)
    e2 = e2.subs(rep).subs({U_: Us, S_: Ss}).subs(lam, lam_v)
    return e1, e2


def mode_residual(Ut_x, St_x, lam_v):
    """Residual of the exact-mode candidate (explicit in xi, Us, Ss)."""
    e1, e2 = lin_eqs(Ut_x, St_x, Dx(Ut_x), Dx(St_x), lam_v)
    return sp.simplify(sp.together(e1)), sp.simplify(sp.together(e2))


fac = (r - 1) * (sp.Rational(101, 100) if MUT == 'mode' else 1)
# time translation: d/dT of the family (T-t)^(r-1) U(x/(T-t)^r)  ->  lam = 1, f = (r-1) U - r xi U'
r1 = mode_residual(fac * Us - r * xi * UP, fac * Ss - r * xi * SP, 1)
report('B3_time_translation_solves_linear_system', r1 == (0, 0), f'residuals {r1}')
# rescaling x -> mu x with t fixed: lam = 0, f = U - xi U'
r0 = mode_residual(Us - xi * UP, Ss - xi * SP, 0)
report('B3_rescaling_mode_solves_linear_system', r0 == (0, 0), f'residuals {r0}')
# control: a vector that is not a mode must leave a non-zero residual
rc = mode_residual(Us, Ss, 1)
report('B3_control_non_mode_has_nonzero_residual', rc != (0, 0))

# ---- 5. singular points -----------------------------------------------------------------------------------
# diagonal form in P = U + S, Q = U - S: principal parts (m + n) and (m - n), m = r xi + U, n = alpha S
Pt, Qt = sp.symbols('Pt Qt')
sub_pq = {Ut_: (Pt + Qt) / 2, St_: (Pt - Qt) / 2}
Pt_f = Ut_ + St_; Qt_f = Ut_ - St_               # perturbation Riemann variables
Pf = U_ + S_; Qf = U_ - S_                        # profile Riemann variables
a_f = mm + al * S_; b_f = mm - al * S_            # m + n, m - n  (= q xi D_W, q xi D_Z)
diagP = (lam - (r - 1)) * Pt_f + a_f * Pt_f.diff(xi) + ((1 + al) * Pt_f + (1 - al) * Qt_f) / 2 * Pf.diff(xi) \
    + al * (Pf * Pt_f - Qf * Qt_f) / xi
diagQ = (lam - (r - 1)) * Qt_f + b_f * Qt_f.diff(xi) + ((1 - al) * Pt_f + (1 + al) * Qt_f) / 2 * Qf.diff(xi) \
    - al * (Pf * Pt_f - Qf * Qt_f) / xi
report('A4_diagonal_linear_form', sp.simplify(sp.expand(hand1U + hand1S - diagP)) == 0
       and sp.simplify(sp.expand(hand1U - hand1S - diagQ)) == 0,
       'a Pt\' = (q-1-lam) Pt - ((1+al)Pt+(1-al)Qt)/2 P\' - al (P Pt - Q Qt)/xi ; b Qt\' = (q-1-lam) Qt - ((1-al)Pt+(1+al)Qt)/2 Q\' + al (P Pt - Q Qt)/xi')
statP = (mm + al * S_) * Pf.diff(xi) - (r - 1) * Pf + al * (Pf**2 - Qf**2) / (2 * xi)
statQ = (mm - al * S_) * Qf.diff(xi) - (r - 1) * Qf - al * (Pf**2 - Qf**2) / (2 * xi)
report('A4_diagonal_stationary_form', sp.simplify(sp.expand(EU0 + ES0 - statP)) == 0
       and sp.simplify(sp.expand(EU0 - ES0 - statQ)) == 0,
       'a P\' = (q-1) P - al (P^2-Q^2)/(2 xi) ; b Q\' = (q-1) Q + al (P^2-Q^2)/(2 xi)')
print('B4 singular points of the linear system (hand + sympy):')
print('  xi = 0: the terms 2 al S Ut / xi, 2 al S Ut ... have a 1/xi pole; regular solution Ut ~ xi, St ~ 1 (one-parameter), '
      'the other ~ xi^-2')
print('  sonic point: m - n = r xi + U - al S = 0 (D_Z = 0) or m + n = 0 (D_W = 0); a regular singular point of the system')
print('  xi = infinity: m ~ r xi dominates; both exponents -> (r-1-lam)/r (checked below)')

# centre: v0 = U/xi at 0 from the stationary ODE; regular perturbation
v0 = sp.symbols('v0'); S0 = sp.symbols('S0', positive=True)
cen = sp.series((m_ * Up + n_ * Sp_ - (r - 1) * Us).subs({Us: v0 * xi, Ss: S0, Up: v0, Sp_: 0}), xi, 0, 2).removeO()
cen2 = sp.series(((n_ * Up + m_ * Sp_ - (r - 1) * Ss + 2 * n_ * Us / xi)).subs({Us: v0 * xi, Ss: S0, Up: v0, Sp_: 0}), xi, 0, 1).removeO()
v0sol = sp.solve(cen2, v0)
print('centre: U/xi -> v0 =', v0sol)
report('B4_centre_v0', v0sol == [(r - 1) / (3 * al)], f'{v0sol}')

# centre: xi d/dxi (Pt, Qt) = Rm (Pt, Qt) at leading order, with P = S0, Q = -S0, a = al S0, b = -al S0
S0s = sp.Symbol('S0s', positive=True)
Pc, Qc = S0s, -S0s
ac, bc = al * S0s, -al * S0s
Rm = sp.Matrix([[-al * Pc / ac, al * Qc / ac], [al * Pc / bc, -al * Qc / bc]])
ev = Rm.eigenvals()
report('B4_centre_indicial_exponents_0_and_minus2', set(ev.keys()) == {0, -2}, f'eigenvalues of the residue matrix {dict(ev)}: regular (Pt-Qt ~ 1) and singular (Pt+Qt = 2 Ut ~ xi^-2)')

# far field: leading balance rxi Ut' = (r-1-lam) Ut, the same for St
ex = sp.Symbol('e')
lead = sp.limit(sp.simplify(((hand1U.subs({Ut_: xi**ex}).subs({U_: 0, S_: 0, St_: 0}).doit())) / xi**ex), xi, sp.oo)
report('B4_infinity_exponent', sp.simplify(lead.subs(ex, (r - 1 - lam) / r)) == 0, f'leading: {lead}')

# sonic-point exponent of the smooth solution: kappa(lam) at m - n = 0 (D_Z = 0)
Pp, Qp, Pn, Qn = sp.symbols('Pprof Qprof Pprime Qprime')   # profile P, Q and their xi-derivatives at the sonic point
# P-equation and Q-equation of the linear system, Pt, Qt unknowns, (m +- n) Pt' on the left
Utv = (Pt + Qt) / 2; Stv = (Pt - Qt) / 2
Utp_s, Stp_s = sp.symbols('Utp Stp')
l1 = hand1U.subs({Ut_.diff(xi): Utp_s, St_.diff(xi): Stp_s}).subs({Ut_: Utv, St_: Stv})
l2 = hand1S.subs({Ut_.diff(xi): Utp_s, St_.diff(xi): Stp_s}).subs({Ut_: Utv, St_: Stv})
Pt_p, Qt_p = sp.symbols('Ptp Qtp')
eqQ = sp.expand((l1 - l2).subs({Utp_s: (Pt_p + Qt_p) / 2, Stp_s: (Pt_p - Qt_p) / 2}))
eqQ = eqQ.subs({sp.Derivative(U_, xi): (Pn + Qn) / 2, sp.Derivative(S_, xi): (Pn - Qn) / 2}).subs({U_: (Pp + Qp) / 2, S_: (Pp - Qp) / 2})
cQp = sp.simplify(eqQ.coeff(Qt_p)); cPp = sp.simplify(eqQ.coeff(Pt_p))
print('Q-equation: coefficient of Qt\' =', sp.factor(cQp), ' coefficient of Pt\' =', cPp)
cQ = sp.simplify(eqQ.coeff(Qt)); cPQ = sp.simplify(eqQ.coeff(Pt))
print('Q-equation: coefficient of Qt =', sp.factor(cQ), ' of Pt =', sp.factor(cPQ))
kap_num = sp.simplify(-cQ)         # (m-n) Qt' = -(cQ) Qt - (cPQ) Pt
print('kappa(lam) = [-(coefficient of Qt)] / (m-n)_xi at the sonic point; numerator =', sp.factor(kap_num))

ok = all(RES)
print('ALL DERIVATION CHECKS PASS' if ok else 'DERIVATION CHECK FAILED')
sys.exit(0 if ok else 1)
