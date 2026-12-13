"""Non-radial (l >= 1) linearisation of the self-similar compressible Euler equations about HARMONY's gamma-law profile (sympy).

Equations (d = 3, p = rho^gamma / gamma, alpha = (gamma-1)/2, sigma = rho^alpha / alpha, sound speed alpha sigma), covariant form:
  sigma_t + v.grad sigma + alpha sigma div v = 0,    v_t + (v.grad) v + alpha sigma grad sigma = 0.
Self-similar form (T = -t, xi = |x| T^(-q), s = -log T; q = 1/r_shoot, as in euler_radial_derive.py):
  v = T^(q-1) U(xi) rhat,  sigma = T^(q-1) S(xi);
  perturbation (axisymmetric, m = 0, wlog since the background is spherical), rate lam in e^(lam s) = T^(-lam):
  d sigma = T^(q-1-lam) St(xi) Y,
  d v     = T^(q-1-lam) [ A(xi) Y rhat + B(xi) gradS Y + C(xi) rhat x gradS Y ],     gradS Y = r grad Y,  Y = P_l(cos theta).

Result (L = l(l+1), m = q xi + U; each line = 0), derived in section 2 and checked in sections 1, 3 to 6:
  E_A  = (lam-(q-1)) A  + m A'  + A U' + al (S St' + St S')                                  radial momentum
  E_St = (lam-(q-1)) St + m St' + A S' + al St (U' + 2U/xi) + al S (A' + 2A/xi - L B/xi)      continuity
  E_B  = (lam-(q-1)) B  + m B'  + (U/xi) B + al S St/xi                                       polar (gradient) momentum
  E_C  = (lam-(q-1)) C  + m C'  + (U/xi) C                                                    axial (curl) momentum
The polar triple (A, B, St) is closed (no C); the axial C is closed (no A, B, St): the vorticity sector decouples exactly.

Checks (each printed as one JSON line; exit 0 only if all pass):
  D2 spherical vector calculus with symbolic l and Y'' = -cot Y' - L Y gives the four equations above (typed independently here)
  D1 Cartesian vector Euler, explicit Y = P_l(z/r) for l = 1..4, equals the system component by component (no spherical formulas)
  D3 l = 0 (Y = 1, B = C = 0) equals the radial system of euler_radial_derive.py (hand1U, hand1S), and its Riemann form
  D4 decoupling; the axial solution C = xi^-1 exp((2q-1-lam) int dxi/m)
  D5 exact modes: l = 1 translation (A,B,St) = -(U', U/xi, S'), lam = q; boost (1+U', 1+U/xi, S'), lam = q-1; l = 0 modes
  D6 indicial exponents at the centre; Riemann (diagonal) form used by euler_nonradial_E.py
  euler_nonradial_derive.py [--mutate=L|coupling|boost]     --mutate=L: L x 1.05 in the continuity equation;
  --mutate=coupling: the al S St/xi term of E_B x -1; --mutate=boost: the "1" of the boost's A and B -> 1.01. Each must exit 1.
"""
import sys, json
import sympy as sp

MUT = ''
for a_ in sys.argv[1:]:
    if a_.startswith('--mutate='):
        MUT = a_.split('=', 1)[1]

RES = []


def report(name, ok, note=''):
    RES.append(bool(ok))
    print(json.dumps({'check': name, 'pass': bool(ok), 'note': note}), flush=True)


T = sp.Symbol('T', positive=True)
xi = sp.Symbol('xi', positive=True)
q, al = sp.symbols('q alpha', positive=True)
lam, eps, L = sp.symbols('lambda epsilon L')
th = sp.Symbol('theta', positive=True)
Uf, Sf, Af, Bf, Cf, Stf = [sp.Function(n)(xi) for n in ('U', 'S', 'A', 'B', 'C', 'St')]
Yf = sp.Function('Y')(th)

# ---- the system, typed by hand (what the code of euler_nonradial_E.py uses) ----------------------------------
m_ = q * xi + Uf
LM = L * (sp.Rational(21, 20) if MUT == 'L' else 1)          # --mutate=L
CP = -1 if MUT == 'coupling' else 1                          # --mutate=coupling
sh = lam - (q - 1)
hand_A = sh * Af + m_ * Af.diff(xi) + Af * Uf.diff(xi) + al * (Sf * Stf.diff(xi) + Stf * Sf.diff(xi))
hand_St = (sh * Stf + m_ * Stf.diff(xi) + Af * Sf.diff(xi) + al * Stf * (Uf.diff(xi) + 2 * Uf / xi)
           + al * Sf * (Af.diff(xi) + 2 * Af / xi - LM * Bf / xi))
hand_B = sh * Bf + m_ * Bf.diff(xi) + (Uf / xi) * Bf + CP * al * Sf * Stf / xi
hand_C = sh * Cf + m_ * Cf.diff(xi) + (Uf / xi) * Cf

# ---- 2. spherical vector calculus, symbolic l -----------------------------------------------------------------
# fields are functions of (xi, T, theta); d/dr = T^-q d/dxi, d/dT at fixed r = d/dT|xi - (q xi / T) d/dxi, 1/r = T^-q / xi
def dr(f):
    return T**(-q) * sp.diff(f, xi)


def dT(f):
    return sp.diff(f, T) - q * xi / T * sp.diff(f, xi)


def dth(f):
    return sp.diff(f, th)


rinv = T**(-q) / xi
pw = T**(q - 1 - lam)
vr = T**(q - 1) * Uf + eps * pw * Af * Yf
vth = eps * pw * Bf * Yf.diff(th)
vph = eps * pw * Cf * Yf.diff(th)
sg = T**(q - 1) * Sf + eps * pw * Stf * Yf
# t = -T: d/dt = -d/dT
divv = dr(vr) + 2 * vr * rinv + rinv * (dth(sp.sin(th) * vth) / sp.sin(th))
F_s = -dT(sg) + vr * dr(sg) + vth * rinv * dth(sg) + al * sg * divv
F_r = -dT(vr) + vr * dr(vr) + vth * rinv * dth(vr) - (vth**2 + vph**2) * rinv + al * sg * dr(sg)
F_t = (-dT(vth) + vr * dr(vth) + vth * rinv * dth(vth) + vr * vth * rinv - vph**2 * sp.cot(th) * rinv
       + al * sg * rinv * dth(sg))
F_p = -dT(vph) + vr * dr(vph) + vth * rinv * dth(vph) + vph * vr * rinv + vph * vth * sp.cot(th) * rinv


def lin1(F):
    e = sp.diff(F, eps).subs(eps, 0)
    # Y'' = -cot Y' - L Y (and its theta-derivative never occurs: first order in the fields)
    e = e.subs(Yf.diff(th, 2), -sp.cot(th) * Yf.diff(th) - L * Yf)
    return sp.expand(e / pw * T)          # the common power: T^(q-2-lam)


def tidy(e):
    return sp.simplify(sp.powsimp(sp.expand(e), force=True))


Yp = sp.Symbol('Yp')
Ys = sp.Symbol('Ys')


def coeff_of(e, basis):
    """coefficient of Y (basis = 'Y') or of Y' (basis = 'Yp') in e; the other must be absent."""
    e = tidy(e.subs(Yf.diff(th), Yp).subs(Yf, Ys))
    e = sp.expand(e)
    cy, cyp = e.coeff(Ys), e.coeff(Yp)
    rest = sp.simplify(e - cy * Ys - cyp * Yp)
    return tidy(cy), tidy(cyp), rest


cy_s, cyp_s, rest_s = coeff_of(lin1(F_s), 'Y')
cy_r, cyp_r, rest_r = coeff_of(lin1(F_r), 'Y')
cy_t, cyp_t, rest_t = coeff_of(lin1(F_t), 'Yp')
cy_p, cyp_p, rest_p = coeff_of(lin1(F_p), 'Yp')
ok2 = (rest_s == 0 and rest_r == 0 and rest_t == 0 and rest_p == 0 and cyp_s == 0 and cyp_r == 0 and cy_t == 0 and cy_p == 0
       and not any(e.has(th) for e in (cy_s, cy_r, cyp_t, cyp_p)))
d_s = tidy(cy_s - hand_St); d_r = tidy(cy_r - hand_A); d_t = tidy(cyp_t - hand_B); d_p = tidy(cyp_p - hand_C)
report('D2_spherical_symbolic_l_equals_system', ok2 and d_s == 0 and d_r == 0 and d_t == 0 and d_p == 0,
       f'theta-free coefficients; residuals continuity {d_s}, radial {d_r}, polar {d_t}, axial {d_p}')
if not (d_s == 0 and d_r == 0 and d_t == 0 and d_p == 0):
    print('  derived continuity   :', cy_s); print('  derived radial       :', cy_r)
    print('  derived polar        :', cyp_t); print('  derived axial        :', cyp_p)

# ---- 1. Cartesian covariant vector form, explicit P_l ---------------------------------------------------------
x, y, z = sp.symbols('x y z', real=True)
rho_, c_ = sp.symbols('rho c', positive=True)       # rho = |x| at the evaluation point, c = cos theta
xi0 = sp.Symbol('xi0', positive=True)
U0, U1, S0_, S1, A0, A1, B0, B1, C0, C1, St0, St1 = sp.symbols('U0 U1 S0 S1 A0 A1 B0 B1 C0 C1 St0 St1')
Xv = sp.Matrix([x, y, z])
rr = sp.sqrt(x**2 + y**2 + z**2)
xi_e = rr / T**q


def lin_fn(c0, c1):
    """test function c0 + c1 (xi - xi0): a first-order system only sees the value and the slope"""
    return c0 + c1 * (xi_e - xi0)


def cartesian_residual(ell):
    Y = sp.legendre(ell, z / rr)
    rhat = Xv / rr
    gS = rr * sp.Matrix([sp.diff(Y, w) for w in (x, y, z)])
    ax = rhat.cross(gS)
    s0 = T**(q - 1) * lin_fn(S0_, S1)
    v0 = T**(q - 1) * lin_fn(U0, U1) * rhat
    ds = eps * T**(q - 1 - lam) * lin_fn(St0, St1) * Y
    dv = eps * T**(q - 1 - lam) * (lin_fn(A0, A1) * Y * rhat + lin_fn(B0, B1) * gS + lin_fn(C0, C1) * ax)
    sgm = s0 + ds; v = v0 + dv
    div = sum(sp.diff(v[i], Xv[i]) for i in range(3))
    Fs = -sp.diff(sgm, T) + sum(v[i] * sp.diff(sgm, Xv[i]) for i in range(3)) + al * sgm * div
    Fv = [-sp.diff(v[i], T) + sum(v[j] * sp.diff(v[i], Xv[j]) for j in range(3)) + al * sgm * sp.diff(sgm, Xv[i])
          for i in range(3)]
    pt = {x: rho_ * sp.sqrt(1 - c_**2), y: 0, z: rho_ * c_}
    out = []
    for F in [Fs] + Fv:
        e = sp.diff(F, eps).subs(eps, 0).subs(pt)
        out.append(e)
    # the same objects at the point, as vectors
    Yp_ = Y.subs(pt); rh = rhat.subs(pt); gSp = gS.subs(pt); axp = ax.subs(pt)
    return out, Yp_, sp.Matrix(rh), sp.Matrix(gSp), sp.Matrix(axp)


# the system with the test functions plugged in at the point xi = xi0
sub_fn = {Uf: U0, Sf: S0_, Af: A0, Bf: B0, Cf: C0, Stf: St0}
sub_d = {Uf.diff(xi): U1, Sf.diff(xi): S1, Af.diff(xi): A1, Bf.diff(xi): B1, Cf.diff(xi): C1, Stf.diff(xi): St1}


def at_point(e):
    e = e.subs(sub_d).subs(sub_fn).subs(xi, xi0)
    return e


Esys = [at_point(e) for e in (hand_St, hand_A, hand_B, hand_C)]
ok1 = True; notes = []
for ell in (1, 2, 3, 4):
    out, Yp_, rh, gSp, axp = cartesian_residual(ell)
    Lval = ell * (ell + 1)
    # the dependence on L is through the symbol L in Esys: set it to l(l+1) (the mutation, if any, is in LM)
    Es = [e.subs(L, Lval) for e in Esys]
    scal = out[0]
    vec = sp.Matrix(out[1:])
    pref = T**(q - 2 - lam)
    pt_rho = {rho_: xi0 * T**q}
    d_scal = sp.simplify(sp.powsimp(sp.expand((scal - pref * Es[0] * Yp_).subs(pt_rho)), force=True))
    d_vec = sp.simplify(sp.powsimp(sp.expand((vec - pref * (Es[1] * Yp_ * rh + Es[2] * gSp + Es[3] * axp)).subs(pt_rho)), force=True))
    good = (d_scal == 0) and (d_vec == sp.zeros(3, 1))
    ok1 &= good
    notes.append(f'l={ell}: scalar {d_scal}, vector {list(d_vec)}' if not good else f'l={ell} ok')
report('D1_cartesian_vector_euler_equals_system_l1to4', ok1, '; '.join(notes))

# ---- 3. l = 0: the radial system of euler_radial_derive.py -----------------------------------------------------
Ut_, St_ = Af, Stf
radial_U = (lam - (q - 1)) * Ut_ + m_ * Ut_.diff(xi) + Ut_ * Uf.diff(xi) + al * (Sf * St_.diff(xi) + St_ * Sf.diff(xi))
radial_S = ((lam - (q - 1)) * St_ + m_ * St_.diff(xi) + Ut_ * Sf.diff(xi)
            + al * (St_ * (Uf.diff(xi) + 2 * Uf / xi) + Sf * (Ut_.diff(xi) + 2 * Ut_ / xi)))      # hand1U, hand1S of step 1
d0U = sp.simplify(hand_A - radial_U); d0S = sp.simplify(hand_St.subs(L, 0) - radial_S)
# and l = 0 derived directly from the PDE (Y = 1: B and C do not exist), by the spherical code with Y -> 1
e0s = lin1(F_s).subs({Yf.diff(th): 0}).subs(Yf, 1); e0r = lin1(F_r).subs({Yf.diff(th): 0}).subs(Yf, 1)
d0s2 = tidy(e0s.subs(L, 0) - radial_S); d0r2 = tidy(e0r - radial_U)
report('D3_l0_equals_radial_system_of_step1', d0U == 0 and d0S == 0 and d0s2 == 0 and d0r2 == 0,
       f'hand forms: {d0U}, {d0S}; from the l=0 PDE: {d0s2}, {d0r2}')

Pt, Qt = sp.symbols('Pt Qt')
Pf = Uf + Sf; Qf = Uf - Sf
Ptf = Af + Stf; Qtf = Af - Stf
a_f = m_ + al * Sf; b_f = m_ - al * Sf
mS = lam - (q - 1)
rhsP = (-mS * Ptf - ((1 + al) * Ptf + (1 - al) * Qtf) / 2 * Pf.diff(xi) - al * (Pf * Ptf - Qf * Qtf) / xi
        + LM * al * Sf * Bf / xi)
rhsQ = (-mS * Qtf - ((1 - al) * Ptf + (1 + al) * Qtf) / 2 * Qf.diff(xi) + al * (Pf * Ptf - Qf * Qtf) / xi
        - LM * al * Sf * Bf / xi)
rhsB = -mS * Bf - (Uf / xi) * Bf - CP * al * Sf * (Ptf - Qtf) / (2 * xi)
eP = sp.simplify(sp.expand((hand_A + hand_St) - (a_f * Ptf.diff(xi) - rhsP)))
eQ = sp.simplify(sp.expand((hand_A - hand_St) - (b_f * Qtf.diff(xi) - rhsQ)))
eB = sp.simplify(sp.expand(hand_B - (m_ * Bf.diff(xi) - rhsB)))
report('D3_riemann_form_of_the_polar_system', eP == 0 and eQ == 0 and eB == 0,
       "a Pt' = (q-1-lam) Pt - ((1+al)Pt+(1-al)Qt)/2 P' - al (P Pt - Q Qt)/xi + L al S B/xi ; "
       "b Qt' = (q-1-lam) Qt - ((1-al)Pt+(1+al)Qt)/2 Q' + al (P Pt - Q Qt)/xi - L al S B/xi ; "
       "m B' = (q-1-lam) B - (U/xi) B - al S (Pt-Qt)/(2 xi); Pt = A+St, Qt = A-St, P = U+S, Q = U-S. residuals "
       f'{eP}, {eQ}, {eB}')

# ---- 4. decoupling and the axial solution ---------------------------------------------------------------------------
dec = (not any(hand_A.has(f) or hand_St.has(f) or hand_B.has(f) for f in (Cf, Cf.diff(xi)))
       and not any(hand_C.has(f) for f in (Af, Bf, Stf, Af.diff(xi), Bf.diff(xi), Stf.diff(xi))))
report('D4_axial_decouples_from_polar', dec, "polar (A,B,St) has no C; axial C has no A, B, St: E_C = (lam+1-q) C + m C' + (U/xi) C")
tau = sp.Function('tau')(xi)
Cexact = sp.exp((2 * q - 1 - lam) * tau) / xi
resC = hand_C.subs(Cf, Cexact).doit().subs(tau.diff(xi), 1 / m_)
report('D4_axial_solution_xi^-1_exp((2q-1-lam) int dxi/m)', sp.simplify(sp.powsimp(sp.expand(resC), force=True)) == 0,
       'C = xi^-1 exp((2q-1-lam) tau(xi)), tau\' = 1/m (the time a fluid element needs to reach xi); rC is constant along flow lines')

# ---- 5. exact modes ---------------------------------------------------------------------------------------------------
Us, Ss = sp.symbols('Us Ss')
Up, Sp_ = sp.symbols('Up Sp')
n_ = al * Ss; ms = q * xi + Us
sol = sp.solve([ms * Up + n_ * Sp_ - (q - 1) * Us, n_ * Up + ms * Sp_ - (q - 1) * Ss + 2 * n_ * Us / xi], [Up, Sp_], dict=True)[0]
UP = sp.simplify(sol[Up]); SP = sp.simplify(sol[Sp_])


def Dx(f):
    return sp.diff(f, xi) + sp.diff(f, Us) * UP + sp.diff(f, Ss) * SP


def on_profile(e):
    """replace U, S, U', S' of the system by the stationary profile, higher derivatives by Dx"""
    return e


def sys_residual(Aex, Bex, Stex, lam_v, ell):
    """E_A, E_St, E_B at a point of the profile for the vector (Aex, Bex, Stex)(xi, Us, Ss)."""
    rep = {Uf.diff(xi): UP, Sf.diff(xi): SP}
    outs = []
    for e in (hand_A, hand_St, hand_B):
        e = e.subs(L, ell * (ell + 1)).subs(lam, lam_v)
        e = e.subs({Af.diff(xi): Dx(Aex), Stf.diff(xi): Dx(Stex), Bf.diff(xi): Dx(Bex)})
        e = e.subs({Af: Aex, Stf: Stex, Bf: Bex}).subs(rep).subs({Uf: Us, Sf: Ss})
        outs.append(sp.simplify(sp.together(e)))
    return tuple(outs)


one = sp.Rational(101, 100) if MUT == 'boost' else 1
tr = sys_residual(-UP, -Us / xi, -SP, q, 1)
report('D5_translation_l1_lam_q_solves_polar_system', tr == (0, 0, 0), f'(A,B,St) = -(U\', U/xi, S\'); residuals {tr}')
bo = sys_residual(one + UP, one + Us / xi, SP, q - 1, 1)
report('D5_boost_l1_lam_qminus1_solves_polar_system', bo == (0, 0, 0), f'(A,B,St) = (1+U\', 1+U/xi, S\'); residuals {bo}')
nm = sys_residual(-UP, +Us / xi, -SP, q, 1)
report('D5_control_translation_with_B_sign_flipped_is_not_a_mode', nm != (0, 0, 0))
nm2 = sys_residual(-UP, -Us / xi, -SP, q - 1, 1)
report('D5_control_translation_at_the_boost_lam_is_not_a_mode', nm2 != (0, 0, 0))
nb = sys_residual(one + UP, one + Us / xi, SP, q, 1)
report('D5_control_boost_at_wrong_lam_is_not_a_mode', nb != (0, 0, 0))
nl = sys_residual(-UP, -Us / xi, -SP, q, 2)
report('D5_control_translation_vector_is_not_an_l2_mode', nl != (0, 0, 0))
# l = 0 modes of step 1 through this system (B = 0, L = 0)
t0 = sys_residual((q - 1) * Us - q * xi * UP, 0 * xi, (q - 1) * Ss - q * xi * SP, 1, 0)
r0 = sys_residual(Us - xi * UP, 0 * xi, Ss - xi * SP, 0, 0)
report('D5_l0_time_translation_and_rescaling', t0[0] == 0 and t0[1] == 0 and r0[0] == 0 and r0[1] == 0, f'lam=1 {t0[:2]}, lam=0 {r0[:2]}')
# the translation and the boost of l=1 are related to the l=0 time translation by nothing (different l): print the structure
print('  translation-of-the-blowup-point mode: lam = q (T^(q-1-lam) = T^-1); boost: lam = q-1 (T^0); both l = 1.')

# ---- 6. centre exponents ------------------------------------------------------------------------------------------------
s_, v0, Sc, aa, bb, cc = sp.symbols('s v0 S0c a b c')
m1 = q + v0
# U = v0 xi, S = S0 (S' = 0 at leading order); A = a xi^(s-1), B = b xi^(s-1), St = c xi^s
subs_c = {Uf: v0 * xi, Sf: Sc, Af: aa * xi**(s_ - 1), Bf: bb * xi**(s_ - 1), Stf: cc * xi**s_}
lead = []
for e, pw_ in ((hand_A, s_ - 1), (hand_St, s_ - 2), (hand_B, s_ - 1)):
    ee = e.subs(L, L).subs(subs_c).doit()
    ee = sp.simplify(ee / xi**pw_)
    lead.append(sp.expand(sp.limit(ee, xi, 0)) if ee.has(xi) else sp.expand(ee))
Mx = sp.Matrix([[lead[i].coeff(w) for w in (aa, bb, cc)] for i in range(3)])
det = sp.factor(Mx.det())
print('  centre: indicial determinant in (a, b, c):', det)
kap_s = lam - q + 1 + v0 + m1 * (s_ - 1)
fac_ok = sp.simplify(det / (al**2 * Sc**2 * kap_s * (s_ * (s_ + 1) - L))) in (1, -1)
roots_l = [sp.solve(det.subs(L, l_ * (l_ + 1)), s_) for l_ in (1, 2, 3)]
want = [[l_, -(l_ + 1), 1 - (lam + 1 - q + v0) / m1] for l_ in (1, 2, 3)]
ok_roots = all(set(sp.simplify(r) for r in roots_l[i]) == set(sp.simplify(w) for w in want[i]) for i in range(3))
report('D6_centre_exponents', fac_ok and ok_roots,
       'det = +-al^2 S0^2 kappa(s) (s(s+1) - L), kappa(s) = lam-q+1+v0+(q+v0)(s-1): St ~ xi^s with s = l (regular), -(l+1), '
       'and the vorticity family A,B ~ xi^e, e = s-1 = -(lam+1-q+v0)/(q+v0), v0 = U/xi at 0 = (q-1)/(3 al)')
# v0 from the stationary equations (as B4 of step 1)
cen = sp.series((n_ * Up + ms * Sp_ - (q - 1) * Ss + 2 * n_ * Us / xi).subs({Us: v0 * xi, Ss: Sc, Up: v0, Sp_: 0}), xi, 0, 1).removeO()
v0s = sp.solve(cen, v0)
report('D6_v0_equals_(q-1)/(3 al)', v0s == [(q - 1) / (3 * al)], f'{v0s}')

ok = all(RES)
print('ALL NONRADIAL DERIVATION CHECKS PASS' if ok else 'NONRADIAL DERIVATION CHECK FAILED')
sys.exit(0 if ok else 1)
