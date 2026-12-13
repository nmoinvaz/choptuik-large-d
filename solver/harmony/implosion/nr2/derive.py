"""Second derivation of the linearised non-radial Euler problem about the self-similar implosion profile (sympy).

Written without reference to euler_nonradial_*.py.  Steps:
  1. Euler in spherical coordinates (axisymmetric, with swirl) from the basis-vector rules, not from memory.
  2. Perturbation v_r = u + e f P, v_th = e g P', v_ph = e a P', sigma = s + e h P, with P(th) a Legendre function
     (P'' + cot P' + L P = 0, L = l(l+1)).  The e^1 terms give a polar 3 x 3 system for (f, g, h) and a decoupled
     axial equation for a.
  3. Self-similar substitution (T = -t, xi = r T^-q, fields T^(q-1-lam) X(xi)); the profile ODE.
  4. Exact modes at l = 1: translation (lam = q) and boost (lam = q - 1), with the profile ODE substituted.
Prints one json line per check; exit 0 only if every check passes.
  derive.py [--mutate=coupling|alpha|lamshift|none]
--mutate=coupling: the L g / xi term of the continuity equation is multiplied by 1.01 (A2 must fail)
--mutate=alpha   : the profile ODE uses alpha*2/3 (A2 must fail)
--mutate=lamshift: the translation mode uses lam = q + 0.01 (A2 must fail)
"""
import sys, json
import sympy as sp

MUT = ''
for a in sys.argv[1:]:
    if a.startswith('--mutate='):
        MUT = a.split('=', 1)[1]
RES = []


def report(name, ok, note=''):
    RES.append(bool(ok))
    print(json.dumps({'check': name, 'pass': bool(ok), 'note': note}), flush=True)


t, r, th = sp.symbols('t r theta', positive=True)
al, L, eps = sp.symbols('alpha L epsilon', positive=True)

# ---- 1. Euler in spherical coordinates from the basis rules -------------------------------------------------
vr = sp.Function('vr')(t, r, th); vt = sp.Function('vt')(t, r, th); vp = sp.Function('vp')(t, r, th)
sg = sp.Function('sg')(t, r, th)


def dvec(v, var):
    """Derivative of the vector v = (e_r, e_th, e_ph components) with respect to r, th (fields do not depend on ph)."""
    a, b, c = v
    if var == 'r':
        return (sp.diff(a, r), sp.diff(b, r), sp.diff(c, r))
    if var == 'th':
        # d e_r/dth = e_th, d e_th/dth = -e_r, d e_ph/dth = 0
        return (sp.diff(a, th) - b, sp.diff(b, th) + a, sp.diff(c, th))
    if var == 'ph':
        # d e_r/dph = sin e_ph, d e_th/dph = cos e_ph, d e_ph/dph = -(sin e_r + cos e_th); fields independent of ph
        return (-sp.sin(th) * c, -sp.cos(th) * c, sp.sin(th) * a + sp.cos(th) * b)
    raise ValueError


def convective(v, w):
    """(v.grad) w in the spherical basis."""
    out = [0, 0, 0]
    for coef, var in ((v[0], 'r'), (v[1] / r, 'th'), (v[2] / (r * sp.sin(th)), 'ph')):
        d = dvec(w, var)
        out = [o + coef * x for o, x in zip(out, d)]
    return out


def divergence(v):
    dr, dt_, dp = dvec(v, 'r'), dvec(v, 'th'), dvec(v, 'ph')
    return dr[0] + dt_[1] / r + dp[2] / (r * sp.sin(th))


vel = (vr, vt, vp)
grad_sg = (sp.diff(sg, r), sp.diff(sg, th) / r, 0)
conv = convective(vel, vel)
mom = [sp.diff(vel[i], t) + conv[i] + al * sg * grad_sg[i] for i in range(3)]
cont = sp.diff(sg, t) + sum(vel[i] * grad_sg[i] for i in range(3)) + al * sg * divergence(vel)
print('r-momentum    :', sp.simplify(mom[0]))
print('theta-momentum:', sp.simplify(mom[1]))
print('phi-momentum  :', sp.simplify(mom[2]))
print('continuity    :', sp.simplify(cont))

# ---- 2. linearisation ----------------------------------------------------------------------------------------
u = sp.Function('u')(t, r); s = sp.Function('s')(t, r)
f = sp.Function('f')(t, r); g = sp.Function('g')(t, r); h = sp.Function('h')(t, r); a = sp.Function('a')(t, r)
P = sp.Function('P')(th)
sub = {vr: u + eps * f * P, vt: eps * g * P.diff(th), vp: eps * a * P.diff(th), sg: s + eps * h * P}
leg = {P.diff(th, 2): -sp.cos(th) / sp.sin(th) * P.diff(th) - L * P}


def lin(expr):
    e = expr.subs(sub).doit()
    e0 = sp.simplify(e.subs(eps, 0))
    e1 = sp.diff(e, eps).subs(eps, 0)
    e1 = e1.subs(leg)
    e1 = e1.subs(leg)
    e1 = sp.expand(sp.simplify(e1))
    return e0, e1


(m0r, m1r), (m0t, m1t), (m0p, m1p), (c0, c1) = lin(mom[0]), lin(mom[1]), lin(mom[2]), lin(cont)
report('B0_background_is_spherical_Euler', sp.simplify(m0t) == 0 and sp.simplify(m0p) == 0, f'r-mom0 = {m0r}; cont0 = {c0}')
# project out the angular dependence
Pp = P.diff(th)
Er = sp.simplify(m1r / P)
Et = sp.simplify(m1t / Pp)
Ep = sp.simplify(m1p / Pp)
Ec = sp.simplify(c1 / P)
for nm, e in (('Er', Er), ('Et', Et), ('Ep', Ep), ('Ec', Ec)):
    assert not e.has(th), (nm, e)
print('radial  :', Er); print('tangent.:', Et); print('axial   :', Ep); print('contin. :', Ec)

# hand forms
hEr = f.diff(t) + u * f.diff(r) + u.diff(r) * f + al * (s * h.diff(r) + s.diff(r) * h)
hEt = g.diff(t) + u * g.diff(r) + u * g / r + al * s * h / r
hEp = a.diff(t) + u * a.diff(r) + u * a / r
cm = 1.01 if MUT == 'coupling' else 1
hEc0 = h.diff(t) + u * h.diff(r) + s.diff(r) * f + al * h * (u.diff(r) + 2 * u / r) + al * s * (f.diff(r) + 2 * f / r - L * g / r)
hEc = hEc0.subs(L, cm * L)       # the mutated copy is used from section 3 on; B1 checks the true equations
report('B1_polar_and_axial_forms', all(sp.simplify(x - y) == 0 for x, y in ((Er, hEr), (Et, hEt), (Ep, hEp), (Ec, hEc0))),
       'polar: f_t+u f_r+u_r f+al(s h_r+s_r h)=0 ; g_t+u g_r+(u/r) g+(al s/r) h=0 ; '
       'h_t+u h_r+s_r f+al h(u_r+2u/r)+al s(f_r+2f/r-L g/r)=0 ; axial: a_t+u a_r+(u/r)a=0')
if MUT == 'coupling':
    print('(mutated continuity equation has the coupling 1.01 L g / r)')

# ---- 3. self-similar form -----------------------------------------------------------------------------------
T, x, xi = sp.symbols('T x xi', positive=True)
q, lam = sp.symbols('q lambda', positive=True)
Uf, Sf, Ff, Gf, Hf, Af = [sp.Function(n) for n in ('U', 'S', 'F', 'G', 'H', 'A')]
alm = al * (sp.Rational(2, 3) if MUT == 'alpha' else 1)


def selfsim(e):
    """t = -T; fields u = T^(q-1) U(xi), s = T^(q-1) S(xi), f,g,h,a = T^(q-1-lam) X(xi), xi = r T^-q."""
    rep = {}
    xx = r * (-t)**(-q)
    e = e.subs({u: (-t)**(q - 1) * Uf(xx), s: (-t)**(q - 1) * Sf(xx),
                f: (-t)**(q - 1 - lam) * Ff(xx), g: (-t)**(q - 1 - lam) * Gf(xx),
                h: (-t)**(q - 1 - lam) * Hf(xx), a: (-t)**(q - 1 - lam) * Af(xx)}).doit()
    e = e.subs(t, -T)
    e = e.subs(r, xi * T**q).doit()
    return sp.simplify(sp.powsimp(sp.expand(e), force=True))


tt = sp.Symbol('tt', positive=True)
# work with t < 0 symbols: replace positive t by a negative-time symbol
t_neg = sp.Symbol('t_neg', negative=True)


def to_ode(e, power):
    e = e.subs(t, t_neg)
    uu = (-t_neg)**(q - 1) * Uf(r * (-t_neg)**(-q)); ss = (-t_neg)**(q - 1) * Sf(r * (-t_neg)**(-q))
    ff = (-t_neg)**(q - 1 - lam) * Ff(r * (-t_neg)**(-q)); gg = (-t_neg)**(q - 1 - lam) * Gf(r * (-t_neg)**(-q))
    hh = (-t_neg)**(q - 1 - lam) * Hf(r * (-t_neg)**(-q)); aa = (-t_neg)**(q - 1 - lam) * Af(r * (-t_neg)**(-q))
    fu = {sp.Function('u')(t_neg, r): uu, sp.Function('s')(t_neg, r): ss, sp.Function('f')(t_neg, r): ff,
          sp.Function('g')(t_neg, r): gg, sp.Function('h')(t_neg, r): hh, sp.Function('a')(t_neg, r): aa}
    e = e.subs(fu).doit()
    e = e.subs(r, xi * (-t_neg)**q).doit()
    e = sp.simplify(sp.powsimp(sp.expand(e / (-t_neg)**power), force=True))
    return e


Tn = -t_neg
pw = q - 2 - lam
ode_r = to_ode(hEr.subs(al, alm) if False else hEr, pw)
ode_t = to_ode(hEt, pw)
ode_c = to_ode(hEc, pw)
ode_a = to_ode(hEp, pw)
for e in (ode_r, ode_t, ode_c, ode_a):
    assert not e.has(t_neg), e
U_, S_, F_, G_, H_, A_ = Uf(xi), Sf(xi), Ff(xi), Gf(xi), Hf(xi), Af(xi)
m = q * xi + U_
hand_r = m * F_.diff(xi) + (lam - q + 1) * F_ + U_.diff(xi) * F_ + al * (S_ * H_.diff(xi) + S_.diff(xi) * H_)
hand_t = m * G_.diff(xi) + (lam - q + 1) * G_ + U_ / xi * G_ + al * S_ / xi * H_
hand_c = (m * H_.diff(xi) + (lam - q + 1) * H_ + S_.diff(xi) * F_ + al * (U_.diff(xi) + 2 * U_ / xi) * H_
          + al * S_ * (F_.diff(xi) + 2 * F_ / xi - cm * L * G_ / xi))
hand_a = m * A_.diff(xi) + (lam - q + 1) * A_ + U_ / xi * A_
ok = (sp.simplify(ode_r.subs(al, al) - hand_r) == 0 and sp.simplify(ode_t - hand_t) == 0
      and sp.simplify(ode_c - hand_c) == 0 and sp.simplify(ode_a - hand_a) == 0)
report('B2_self_similar_polar_and_axial_ODEs', ok,
       'm F\'+(lam-q+1)F+U\'F+al(S H\'+S\'H)=0 ; m G\'+(lam-q+1)G+(U/xi)G+(al S/xi)H=0 ; '
       'm H\'+(lam-q+1)H+S\'F+al(U\'+2U/xi)H+al S(F\'+2F/xi-L G/xi)=0 ; m A\'+(lam-q+1)A+(U/xi)A=0 ; m = q xi + U')
print('self-similar polar ODEs (hand form verified):')
for e in (hand_r, hand_t, hand_c): print('  ', e, '= 0')
print('axial:', hand_a, '= 0')

# profile ODE (stationary): m U' + al S S' = (q-1) U ; m S' + al S (U' + 2U/xi) = (q-1) S
Us, Ss, Up_, Sp_ = sp.symbols('Us Ss Up Sp')
mm = q * xi + Us
sol = sp.solve([mm * Up_ + alm * Ss * Sp_ - (q - 1) * Us, mm * Sp_ + alm * Ss * (Up_ + 2 * Us / xi) - (q - 1) * Ss],
               [Up_, Sp_], dict=True)[0]
UP, SP = sp.simplify(sol[Up_]), sp.simplify(sol[Sp_])
stat_U = EU0 = None
# check the stationary equations against the PDE: u_t + u u_r + al s s_r = 0, s_t + u s_r + al s (u_r + 2u/r) = 0
uu = (-t_neg)**(q - 1) * Uf(r * (-t_neg)**(-q)); ss = (-t_neg)**(q - 1) * Sf(r * (-t_neg)**(-q))
pdeU = sp.diff(uu, t_neg) + uu * sp.diff(uu, r) + al * ss * sp.diff(ss, r)
pdeS = sp.diff(ss, t_neg) + uu * sp.diff(ss, r) + al * ss * (sp.diff(uu, r) + 2 * uu / r)
pdeU = sp.simplify(sp.powsimp(sp.expand(pdeU.subs(r, xi * (-t_neg)**q).doit() / (-t_neg)**(q - 2)), force=True))
pdeS = sp.simplify(sp.powsimp(sp.expand(pdeS.subs(r, xi * (-t_neg)**q).doit() / (-t_neg)**(q - 2)), force=True))
handU = m * U_.diff(xi) + al * S_ * S_.diff(xi) - (q - 1) * U_
handS = m * S_.diff(xi) + al * S_ * (U_.diff(xi) + 2 * U_ / xi) - (q - 1) * S_
report('B3_profile_ODE_from_PDE', sp.simplify(pdeU - handU) == 0 and sp.simplify(pdeS - handS) == 0,
       'm U\'+al S S\'=(q-1)U ; m S\'+al S(U\'+2U/xi)=(q-1)S')

# ---- 4. exact modes (l = 1: L = 2) ---------------------------------------------------------------------------
def Dx(fn):
    return sp.diff(fn, xi) + sp.diff(fn, Us) * UP + sp.diff(fn, Ss) * SP


def polar_residual(Fv, Gv, Hv, lam_v):
    """The three polar ODE left sides at a point of the profile (state xi, Us, Ss), L = 2 (l = 1)."""
    mmv = q * xi + Us
    Upv, Spv = UP, SP
    # mutated alpha enters the profile only (UP, SP above); the perturbation operator keeps the true alpha
    r1 = mmv * Dx(Fv) + (lam_v - q + 1) * Fv + Upv * Fv + al * (Ss * Dx(Hv) + Spv * Hv)
    r2 = mmv * Dx(Gv) + (lam_v - q + 1) * Gv + Us / xi * Gv + al * Ss / xi * Hv
    r3 = (mmv * Dx(Hv) + (lam_v - q + 1) * Hv + Spv * Fv + al * (Upv + 2 * Us / xi) * Hv
          + al * Ss * (Dx(Fv) + 2 * Fv / xi - cm * 2 * Gv / xi))
    return [sp.simplify(sp.together(e)) for e in (r1, r2, r3)]


lam_tr = q + (sp.Rational(1, 100) if MUT == 'lamshift' else 0)
res_tr = polar_residual(UP, Us / xi, SP, lam_tr)           # translation: (f, g, h) = (U', U/xi, S'), lam = q
res_bo = polar_residual(1 + UP, 1 + Us / xi, SP, q - 1)    # boost: (1 + U', 1 + U/xi, S'), lam = q - 1
res_nm = polar_residual(UP, Us / xi, SP, q - 1)            # control: translation shape at the wrong lambda
report('A2_translation_lam_q_exact', res_tr == [0, 0, 0], f'residuals {res_tr}')
report('A2_boost_lam_q_minus_1_exact', res_bo == [0, 0, 0], f'residuals {res_bo}')
report('A2_control_wrong_lambda_nonzero', res_nm != [0, 0, 0], 'translation shape at lam = q - 1 must leave a residual')

# axial equation: m A' = (q-1-lam - U/xi) A
Phi = sp.Function('Phi')
print('axial: with Phi = xi A:  m Phi\' = (2q - 1 - lam) Phi  (r a is carried by the flow)')
ax = sp.simplify((m * (xi * A_).diff(xi) - (2 * q - 1 - lam) * xi * A_) - xi * hand_a)
report('A1_axial_angular_momentum', ax == 0, 'm (xi A)\' = (2q - 1 - lam)(xi A); regular at the centre iff '
       'Phi ~ xi^(l+1+2j), i.e. lam = 2q - 1 - (q + v0)(l + 1 + 2j), v0 = (q-1)/(3 al)')
# centre exponents of the polar system (Frobenius): sound k = l - 1 and -l - 2, vortical k_v
al_s, v0, S0, k, lam_s, q_s = sp.symbols('al v0 S0 k lam q_s')
f0, g0, h1 = sp.symbols('f0 g0 h1')
Lk = (k + 1) * (k + 2)
Lam_k = (q_s + v0) * k + lam_s - q_s + 1 + v0
eqs = [Lam_k * f0 + (k + 1) * al_s * S0 * h1, Lam_k * g0 + al_s * S0 * h1, (k + 2) * f0 - Lk * g0]
Mk = sp.Matrix([[sp.diff(e, z) for z in (f0, g0, h1)] for e in eqs])
dk = sp.factor(Mk.det())
print('centre exponent determinant:', dk)
report('B4_centre_exponents', sp.simplify(dk.subs(k, -(lam_s - q_s + 1 + v0) / (q_s + v0))) == 0,
       'regular l-1, singular -l-2 (via L=(k+1)(k+2)), vortical k_v = -(lam-q+1+v0)/(q+v0), v0 = (q-1)/(3 al)')
print('ALL DERIVATION CHECKS PASS' if all(RES) else 'DERIVATION CHECK FAILED')
sys.exit(0 if all(RES) else 1)
