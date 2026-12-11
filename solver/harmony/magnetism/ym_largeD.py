"""Large-d series of the explicit Yang-Mills light-cone values z_+-(d) = u_+-(1)^2, and our fit tools run blind on odd d.

Exact side (`exact`). With s = +-sqrt((d-4)/(3(d-2))) the profiles of Bizon-Glogic-Wasserman (arXiv:2602.00345 v3, eqs. 10, 21, 25)
have alpha = 2 + 2s, beta = (4s^2 + 2s)/(1 - 3s^2), so c = u(1) = 1 - alpha/(beta+1) = (3s-1)(2s+1)/(1+s), z = c^2, and
z_+ + z_- = 2 (d^3 - 16 d^2 + 89 d - 146)/((d-2)(d-1)^2),  z_+ z_- = ((d-5)(d-10)/((d-1)(d-2)))^2:
z_+- are the roots of the explicit quadratic q_d(z) = A z^2 - B z + C, A = (d-1)^2 (d-2)^2,
B = 2 (d-2)(d^3 - 16 d^2 + 89 d - 146), C = (d-5)^2 (d-10)^2 (d = 11: 36 (225 z^2 - 114 z + 1), d = 13: 4 (121 z^2 - 77 z + 4)
times a constant). q_d divides the recursion's P_m of ym_ss.py exactly for d = 9..45. The quantity
F_+-(u) = d (1 - z_+-), u = 1/d, is an algebraic function in Q(sqrt 3)[[u]]; F_-(u) is F_+(u) with sqrt 3 -> -sqrt 3:
F_+ = (12 - 4 sqrt 3) + (-36 + 24 sqrt 3) u + (-60 + 34 sqrt 3) u^2 - 36 u^3 + ...  Its nearest singularity is a square-root branch
point at u = 1/4 (d = 4), F = F(1/4) + A_sing (1 - 4u)^(1/2) + ..., so the coefficients grow like 4^k k^(-3/2); the next ones are
u = 1/2 and u = 1 (zeros of 1 - 2u and 1 - s^2).

Blind side (`blind`, `radius`). Values of F at odd d = 11 .. D_max only (60+ digits, then plus noise 0 or the noise of
hp/planted_dinf.py: 1e-16 up to D 60.1, 7e-16 above), fed to hp/dinf_budget.grid (the fits of dd_fits_mp.fit: Chebyshev least
squares in 1/D and in 1/(D-2), degrees 14..22, two lowest degrees at the noise floor are "used") and the same fits' Taylor
coefficients in t = 1/d. `radius` gives those coefficients to solver/harmony/brownian/sing.py da_singularity (first-order
differential approximants) with a search radius that does not contain the answer's value (rmax in units of 1/D_min).
Every quoted +- below is an estimator range over fit choices (not an enclosure), unless it says otherwise.

    python3 ym_largeD.py exact [K]
    python3 ym_largeD.py blind SIGN NOISE [--dmax=101,301,1001] [--mutate=coef|noise]       SIGN +/-; NOISE 0 or 1e-16
    python3 ym_largeD.py radius SIGN NOISE [--mutate=coef|rho] [--wide]     --wide: post-hoc sensitivity, degrees 70/80 at 250 digits
--mutate=coef: one coefficient of the explicit quadratic changed (the d^1 coefficient 89 of the cubic in B, by +1e-6): the data
come from a wrong polynomial while the claimed exact limit and series stay those of the right one; the checks must fail.
--mutate=noise: the noise is 1e-12 (not 1e-16). --mutate=rho (radius only): the exact coefficients are rescaled to move the
singularity to 0.325 while the claim stays 0.25.
"""
import os
import sys
import json
import time
import random
import importlib
from fractions import Fraction
import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, 'hp'))
sys.path.insert(0, os.path.join(REPO, 'solver', 'harmony', 'brownian'))
import ym_ss  # noqa: E402
import dd_fits_mp as FM  # noqa: E402
import dinf_budget as BUD  # noqa: E402
import sing  # noqa: E402

DPS = 100
mp.mp.dps = DPS     # the three imports above each set their own precision


# ---------------------------------------------------------------------------------------------------------------
# the quadratic
# ---------------------------------------------------------------------------------------------------------------
def quad(d, delta=0):
    """(A, B, C) of q_d; delta is added to the d^1 coefficient (89) of B's cubic under --mutate=coef."""
    d = mp.mpf(d)
    A = (d - 1)**2*(d - 2)**2
    B = 2*(d - 2)*(d**3 - 16*d**2 + (89 + delta)*d - 146)
    C = (d - 5)**2*(d - 10)**2
    return A, B, C


def z_pm(d, delta=0):
    A, B, C = quad(d, delta)
    disc = mp.sqrt(B*B - 4*A*C)
    return (B + disc)/(2*A), (B - disc)/(2*A)       # z_+, z_-


def F_exact(d, sg):
    zp, zm = z_pm(d)
    return d*(1 - (zp if sg > 0 else zm))


def L_exact(sg):
    return 12 - sg*4*mp.sqrt(3)


# ---------------------------------------------------------------------------------------------------------------
# exact series in Q(sqrt 3)[[u]]
# ---------------------------------------------------------------------------------------------------------------
class Q3:
    """a + b sqrt 3, a and b Fractions."""
    __slots__ = ('a', 'b')

    def __init__(self, a=0, b=0):
        self.a, self.b = Fraction(a), Fraction(b)

    def __add__(s, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(s.a + o.a, s.b + o.b)

    __radd__ = __add__

    def __sub__(s, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(s.a - o.a, s.b - o.b)

    def __mul__(s, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(s.a*o.a + 3*s.b*o.b, s.a*o.b + s.b*o.a)

    __rmul__ = __mul__

    def inv(s):
        n = s.a*s.a - 3*s.b*s.b
        return Q3(s.a/n, -s.b/n)

    def conj(s):
        return Q3(s.a, -s.b)

    def val(s):
        return mp.mpf(s.a.numerator)/s.a.denominator + mp.mpf(s.b.numerator)/s.b.denominator*mp.sqrt(3)

    def __repr__(s):
        return f'{s.a} + {s.b}*sqrt(3)'


def ser_mul(x, y, K):
    return [sum((x[i]*y[k - i] for i in range(k + 1)), Q3()) for k in range(K + 1)]


def ser_inv(x, K):
    out = [x[0].inv()]
    for k in range(1, K + 1):
        acc = sum((x[j]*out[k - j] for j in range(1, k + 1)), Q3())
        out.append((Q3(0) - acc)*out[0])
    return out


def binom_series(alpha, c, K):
    """(1 + c u)^alpha coefficients as Fractions."""
    out = [Fraction(1)]
    for k in range(1, K + 1):
        out.append(out[-1]*(Fraction(alpha) - (k - 1))/k*Fraction(c))
    return out


def exact_series(sg, K):
    """F_sg(u) = d (1 - z) in u = 1/d, coefficients a_0..a_K as Q3. s = sg/sqrt(3) sqrt((1-4u)/(1-2u)) = sg sqrt(3)/3 * S2(u)."""
    p1 = binom_series(Fraction(1, 2), -4, K)
    p2 = binom_series(Fraction(-1, 2), -2, K)
    S2 = [sum((p1[i]*p2[k - i] for i in range(k + 1)), Fraction(0)) for k in range(K + 1)]
    s = [Q3(0, Fraction(sg, 3)*S2[k]) for k in range(K + 1)]            # sqrt(3)/3 = 1/sqrt(3)
    onep = [Q3(1) + s[0]] + s[1:]                                       # 1 + s
    ip = ser_inv(onep, K)
    om2 = [Q3(1), Q3(-2)] + [Q3()]*(K - 1)                             # 1 - 2u
    iom2 = ser_inv(om2, K)
    g = ser_mul(iom2, ip, K)                                            # 1/((1-2u)(1+s))
    t1 = [Q3(4)*x for x in g]                                           # 4 g
    t2 = ser_mul([Q3(0)] + [Q3(4)*x for x in g[:-1]], g, K)             # 4 u g * g, as 4 u g^2 ... see below
    # F = 4 g (2 - 4 u g) = 8 g - 16 u g^2
    g2 = ser_mul(g, g, K)
    F = [Q3(8)*g[k] - (Q3(16)*g2[k - 1] if k >= 1 else Q3()) for k in range(K + 1)]
    return F


def a_sing(sg):
    """Amplitude of (1-4u)^(1/2) in F at u = 1/4: A_sing = sg sqrt(2/3) dF/ds at s = 0, u = 1/4 (sympy)."""
    s, u = sp.symbols('s u')
    F = 4/((1 - 2*u)*(1 + s))*(2 - 4*u/((1 - 2*u)*(1 + s)))
    dFds = sp.diff(F, s).subs({s: 0, u: sp.Rational(1, 4)})
    F0 = F.subs({s: 0, u: sp.Rational(1, 4)})
    return sp.nsimplify(F0), sp.nsimplify(dFds), sp.sqrt(sp.Rational(2, 3))*sg*dFds


def sympy_checks():
    """[(label, ok)] for the exact side."""
    out = []
    d, s, z = sp.symbols('d s z')
    cp = (3*s - 1)*(2*s + 1)/(1 + s)
    al, be = 2 + 2*s, (4*s**2 + 2*s)/(1 - 3*s**2)
    out.append(('c = 1 - alpha/(beta+1) = (3s-1)(2s+1)/(1+s), with beta = (4s^2+2s)/(1-3s^2)', sp.simplify(1 - al/(be + 1) - cp) == 0))
    # beta in the paper's form: 2(d-4)/3 + sqrt(3(d-2)(d-4))/3, with d-2 = 2/(1-3s^2), d-4 = 6s^2/(1-3s^2)
    dd = 2 + 2/(1 - 3*s**2)
    paper_beta = sp.Rational(2, 3)*(dd - 4) + sp.sqrt(sp.simplify(3*(dd - 2)*(dd - 4)))/3
    out.append(('beta(s) is the paper\'s beta_+ at s > 0 (value at s = 1/5)',
                sp.simplify((paper_beta - be).subs(s, sp.Rational(1, 5))) == 0))
    A = (d - 1)**2*(d - 2)**2
    B = 2*(d - 2)*(d**3 - 16*d**2 + 89*d - 146)
    C = (d - 5)**2*(d - 10)**2
    for dv, printed in ((9, (196, -77, 1)), (11, (225, -114, 1)), (13, (121, -77, 4)), (15, (8281, -6266, 625)),
                        (17, (400, -345, 49))):
        q = sp.Poly(A.subs(d, dv)*z**2 - B.subs(d, dv)*z + C.subs(d, dv), z)
        g = sp.igcd(sp.igcd(int(q.coeffs()[0]), int(q.coeffs()[1])), int(q.coeffs()[2]))
        q = sp.Poly(q.as_expr()/g, z)
        out.append((f'd = {dv}: q_d / gcd = {q.as_expr()}  vs {printed[0]}z^2{printed[1]:+d}z{printed[2]:+d}',
                    q.all_coeffs() == list(printed)))
    ok = True
    for dv in range(9, 46, 2):
        P = ym_ss.fuchsian_poly(dv)
        q = sp.Poly(A.subs(d, dv)*z**2 - B.subs(d, dv)*z + C.subs(d, dv), z, domain='QQ')
        r = sp.rem(sp.Poly(P.as_expr(), z, domain='QQ'), q)
        ok &= r.is_zero
    out.append(('q_d divides the recursion\'s P_m exactly (remainder 0) for every odd d = 9..45', ok))
    # symmetric functions
    s2 = (d - 4)/(3*(d - 2))
    cm = cp.subs(s, -s)
    sig = sp.simplify(sp.together(cp**2 + cm**2))
    sig = sp.simplify(sp.together(sp.rem(sp.Poly(sp.expand(sp.fraction(sp.together(sig))[0]), s),
                                          sp.Poly(3*(d - 2)*s**2 - (d - 4), s)).as_expr()/
                                  sp.rem(sp.Poly(sp.expand(sp.fraction(sp.together(sig))[1]), s),
                                         sp.Poly(3*(d - 2)*s**2 - (d - 4), s)).as_expr()))
    out.append(('z_+ + z_- = B/A (sympy, s^2 = (d-4)/(3(d-2)))', sp.simplify(sig - B/A) == 0))
    return out


def cmd_exact(K=60):
    mp.mp.dps = 60
    bad = 0
    for label, ok in sympy_checks():
        print(f"{'ok  ' if ok else 'FAIL'} {label}")
        bad += not ok
    # series
    ser = {sg: exact_series(sg, K) for sg in (1, -1)}
    for sg in (1, -1):
        print(f'F_{"+" if sg > 0 else "-"}(u) = ' + '; '.join(f'a_{k} = {ser[sg][k]}' for k in range(6)) + ' ...')
    ok = ser[1][0].a == 12 and ser[1][0].b == -4 and ser[1][1].a == -36 and ser[1][1].b == 24
    print(f"{'ok  ' if ok else 'FAIL'} a_0 = 12 - 4 sqrt3 and a_1 = -36 + 24 sqrt3 (F_+)")
    bad += not ok
    ok = all(ser[-1][k].conj().a == ser[1][k].a and ser[-1][k].conj().b == ser[1][k].b for k in range(K + 1))
    print(f"{'ok  ' if ok else 'FAIL'} F_- is F_+ with sqrt3 -> -sqrt3, to order {K}")
    bad += not ok
    # numerical check against the closed form
    for sg in (1, -1):
        for dv in (1000, 101):
            u = mp.mpf(1)/dv
            partial = sum(ser[sg][k].val()*u**k for k in range(K + 1))
            err = abs(partial - F_exact(dv, sg))
            tail = abs(ser[sg][K].val()*u**K)
            lim = mp.mpf(10)**-30 if dv == 1000 else 2*tail + mp.mpf(10)**-40
            ok = err < lim
            print(f"{'ok  ' if ok else 'FAIL'} d = {dv:4d} sign {sg:+d}: |sum_(k<={K}) a_k u^k - F| = {mp.nstr(err, 3)} (last term {mp.nstr(tail, 3)})")
            bad += not ok
    # radius: the amplitude of the square-root term and the growth rate of the coefficients
    F0, dFds, A1 = a_sing(1)
    print('at u = 1/4 (s = 0): F = ' + str(F0) + ', dF/ds = ' + str(dFds)
          + ', so F = F(1/4) + A_sing (1-4u)^(1/2) + ..., A_sing(+) = ' + str(sp.nsimplify(A1)) + ' = ' + str(sp.N(A1, 12)))

    def richardson(vals):
        """L from r_k = L + c1/k + c2/k^2 at the three k of vals = {k: r_k} (exact solve)."""
        ks = sorted(vals)
        M = mp.matrix([[1, mp.mpf(1)/k, mp.mpf(1)/k**2] for k in ks])
        return mp.lu_solve(M, mp.matrix([vals[k] for k in ks]))[0]
    for sg in (1, -1):
        A = mp.mpf(str(sp.N(a_sing(sg)[2], 40)))
        rats = {}
        for k in (20, 40, 60):
            if k <= K:
                pred = A*4**k*(-1/(2*mp.sqrt(mp.pi)))*mp.mpf(k)**(-mp.mpf(3)/2)
                rats[k] = ser[sg][k].val()/pred
        L = richardson(rats)
        ok = abs(L - 1) < mp.mpf('0.02')
        print(f"{'ok  ' if ok else 'FAIL'} sign {sg:+d}: a_k / (A_sing [u^k](1-4u)^(1/2)) at k = 20, 40, 60: "
              + ', '.join(mp.nstr(v, 6) for v in rats.values()) + f'; 3-point 1/k extrapolation {mp.nstr(L, 6)} (rule: within 2e-2 of 1)')
        bad += not ok
        # control: an amplitude 30% off must be rejected by the same rule
        L2 = richardson({k: v/mp.mpf('1.3') for k, v in rats.items()})
        ok = abs(L2 - 1) >= mp.mpf('0.02')
        print(f"{'ok  ' if ok else 'FAIL'}   control: amplitude 1.3 times too large gives {mp.nstr(L2, 5)} and is rejected")
        bad += not ok
        # ratio test: r_k = a_k/a_{k-1} -> 1/radius = 4
        rr = {k: ser[sg][k].val()/ser[sg][k - 1].val() for k in (40, 50, 60) if k <= K}
        R = richardson(rr)
        ok = abs(R - 4) < mp.mpf('4e-3')
        print(f"{'ok  ' if ok else 'FAIL'}   ratio a_k/a_(k-1) at k = 40, 50, 60: " + ', '.join(mp.nstr(v, 7) for v in rr.values())
              + f'; 3-point extrapolation to k -> inf: {mp.nstr(R, 7)} -> radius {mp.nstr(1/R, 6)} (exact 1/4; rule: within 1e-3 relative)')
        bad += not ok
        rr2 = {k: v for k, v in rr.items()}
        R2 = richardson({k: v*mp.mpf('1.3') for k, v in rr2.items()})
        ok = abs(R2 - 4) >= mp.mpf('4e-3')
        print(f"{'ok  ' if ok else 'FAIL'}   control: ratios scaled by 1.3 (radius 0.19) give {mp.nstr(R2, 5)} and are rejected")
        bad += not ok
    # the singular set
    u, s = sp.symbols('u s')
    s2 = (1 - 4*u)/(3*(1 - 2*u))
    den_u = sp.factor(sp.simplify(((1 - s**2)**2*(1 - 2*u)**2).subs(s, sp.sqrt(s2))))
    print('F = f0(u) + f1(u) s with s^2 = (1-4u)/(3(1-2u)); the denominator of f0, f1 after rationalizing 1/(1+s) is (1 - s^2)^2 (1-2u)^2 =', den_u)
    pts = sorted({sp.Rational(1, 4), sp.Rational(1, 2)} | set(sp.solve(sp.numer(sp.together(den_u)), u)), key=lambda x: abs(x))
    print('candidate singular points of F: u = 1/4 (s = 0, branch point, dF/ds != 0 so it is singular), u = 1/2 (pole of s^2), zeros of that '
          'denominator:', pts, '; nearest |u| = 1/4 -> radius 1/4 (d = 4), exponent +1/2')
    print('exact:', 'FAIL' if bad else 'pass')
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# blind data and fits
# ---------------------------------------------------------------------------------------------------------------
def data(sg, ds, sigma, delta=0, seed=1):
    rng = random.Random(seed)
    pts = {}
    for d in ds:
        zp, zm = z_pm(d, delta)
        v = d*(1 - (zp if sg > 0 else zm))
        if sigma:
            sig = sigma if d <= 60.1 else 7*sigma
            v += mp.mpf(rng.gauss(0, float(sig)))
        pts[d] = v
    return pts


def taylor_from_ev(ev, deg, tmin, tmax, K, dps=120):
    """Taylor coefficients at t = 0 of a fitted polynomial p(t) of degree deg (ev takes D = 1/t), by interpolation at deg+1
    Chebyshev nodes of [tmin, tmax] and a monomial solve."""
    with mp.workdps(dps):
        n = deg + 1
        ts = [(tmax + tmin)/2 + (tmax - tmin)/2*mp.cos(mp.pi*(2*j + 1)/(2*n)) for j in range(n)]
        V = mp.matrix(n, n)
        for i, t in enumerate(ts):
            for j in range(n):
                V[i, j] = t**j
        y = mp.matrix([ev(1/t) for t in ts])
        c = mp.lu_solve(V, y)
        return [c[k] for k in range(min(K + 1, n))]


def run_grid(pts, ds, dmaxes):
    return BUD.grid(pts, ds, verbose=False, dmaxes=dmaxes)


def group_rows(rows):
    g = {}
    for r in rows:
        g.setdefault((r[0], r[1], r[2], r[3]), {})[r[4]] = (r[5], r[6], r[7])
    return g


def parse_opts():
    opt = lambda name, dflt: next((x.split('=', 1)[1] for x in sys.argv if x.startswith('--%s=' % name)), dflt)  # noqa: E731
    return opt


def cmd_blind(sg, noise, mutate, dmaxes):
    t0 = time.time()
    mp.mp.dps = DPS
    exact = L_exact(sg)
    delta = mp.mpf('1e-6') if mutate == 'coef' else 0
    sigma = mp.mpf('1e-12') if mutate == 'noise' else mp.mpf(noise)
    Dtop = max(dmaxes)
    ds = list(range(11, Dtop + 1, 2))
    pts = data(sg, ds, sigma, delta)
    mp.mp.dps = 60                    # the fits' own precision (dd_fits_mp, dinf_budget)
    print(f'sign {sg:+d}  noise {mp.nstr(sigma, 2)}  mutate {mutate}  odd d = 11..{Dtop} ({len(ds)} values)  exact limit '
          f'12 {"-" if sg > 0 else "+"} 4 sqrt3 = {mp.nstr(exact, 25)}', flush=True)
    rows = run_grid(pts, ds, tuple(dmaxes))
    print(f'grid: {len(rows)} fits ({time.time() - t0:.0f} s)', flush=True)
    g = group_rows(rows)
    ok_all = True
    if sigma == 0:
        print('noise 0: per group, |L22 - L| <= |L22 - L20| ?  (groups with D_max >= 301)')
        worst = None
        for key in sorted(g):
            dmax, dmin, clean, model = key
            L22, L20 = g[key][22][0], g[key][20][0]
            e22, e20 = abs(L22 - exact), abs(L22 - L20)
            ok = e22 <= e20
            if dmax >= 301:
                ok_all &= ok
            print(f'  D {dmin:>2}..{dmax:<5} {"clean" if clean else "all  "} {model:3s}  L22 - L = {mp.nstr(L22 - exact, 3):>10s}  '
                  f'L22 - L20 = {mp.nstr(L22 - L20, 3):>10s}  res22 {mp.nstr(g[key][22][1], 2)}  '
                  f'{"ok" if ok else "FAIL"}{"" if dmax >= 301 else " (not graded)"}')
        lo, hi, n = BUD.quoted(rows)
        c = (lo + hi)/2
        ok_c = abs(c - exact) <= mp.mpf('1e-8')
        ok_all &= ok_c
        print(f'quoted selection ({n} used fits): range {mp.nstr(lo - exact, 3)} .. {mp.nstr(hi - exact, 3)} about the exact limit '
              f'(estimator range over fit choices); centre off by {mp.nstr(c - exact, 3)} (bar 1e-8): {"ok" if ok_c else "FAIL"}')
    else:
        lo, hi, n = BUD.quoted(rows)
        c = (lo + hi)/2
        inside = lo <= exact <= hi
        inbar = abs(c - exact) <= mp.mpf('1e-8')
        ok_all = inside and inbar
        print(f'noise {mp.nstr(sigma, 2)}: quoted selection ({n} used fits, any dmin/clean/model, D_max {dmaxes}): range '
              f'{mp.nstr(lo - exact, 3)} .. {mp.nstr(hi - exact, 3)} about the exact limit; centre off by {mp.nstr(c - exact, 3)}; '
              f'exact inside range: {inside}; centre within 1e-8: {inbar}')
        for dmax in dmaxes:
            L = [r[5] for r in rows if r[7] and r[0] == dmax]
            if L:
                print(f'   D_max {dmax:>5}: {len(L)} used fits, range {mp.nstr(min(L) - exact, 3)} .. {mp.nstr(max(L) - exact, 3)}')
    # coefficients c0..c4 of the top group: D 11..D_top, no cleaning, model 1/D
    print('Taylor coefficients in t = 1/d of the fit (D 11..%d, 1/D model) vs exact (Q(sqrt3) series):' % Dtop)
    ser = exact_series(sg, 6)
    coefs = {}
    for deg in (20, 22) if sigma == 0 else (14, 16, 18):
        Ds = [d for d in ds if d <= Dtop]
        mp.mp.dps = 60
        ev, res, _ = FM.fit(pts, Ds, '1/D', deg)
        coefs[deg] = taylor_from_ev(ev, deg, mp.mpf(1)/Dtop, mp.mpf(1)/11, 5)
        mp.mp.dps = 60
    for k in range(5):
        ex = ser[k].val()
        line = f'   c_{k}: exact {mp.nstr(ex, 18):>22s}'
        for deg in coefs:
            line += f'   deg {deg}: fit - exact = {mp.nstr(coefs[deg][k] - ex, 3):>10s}'
        if sigma == 0 and k <= 3:
            d22, d20 = abs(coefs[22][k] - ex), abs(coefs[22][k] - coefs[20][k])
            okc = d22 <= d20
            ok_all &= okc
            line += f'   |c22 - c| <= |c22 - c20|: {"ok" if okc else "FAIL"}'
        print(line)
    print(f'blind sign {sg:+d} noise {mp.nstr(sigma, 2)} mutate {mutate}:', 'pass' if ok_all else 'FAIL', f'({time.time() - t0:.0f} s)')
    return 0 if ok_all else 1


def cmd_radius(sg, noise, mutate, tol_rel='1e-6', kmax=18, wide=False):
    """Blind radius: Taylor coefficients of the fit(s) to odd-d data -> da_singularity. K_r (the number of orders handed over) is
    the largest K at which the two top-degree fits agree to tol_rel for every order up to K, a rule fixed before the radius runs."""
    t0 = time.time()
    mp.mp.dps = DPS
    delta = mp.mpf('1e-6') if mutate == 'coef' else 0
    sigma = mp.mpf(noise)
    Dtop, Dmin = 1001, 11
    ds = list(range(11, Dtop + 1, 2))
    if wide:
        # post-hoc sensitivity (not graded): 260 odd d log-spaced in 11..2001, 250 digits, degrees 70 and 80
        mp.mp.dps = 250
        Dtop = 2001
        ds = sorted({2*int(round((11*(mp.mpf(Dtop)/11)**(mp.mpf(j)/259) - 1)/2)) + 1 for j in range(260)})
        kmax = 36
    pts = data(sg, ds, sigma, delta)
    ser = exact_series(sg, kmax)
    exact_c = [x.val() for x in ser]
    if mutate == 'rho':
        exact_c = [c*mp.mpf('1.3')**-k for k, c in enumerate(exact_c)]
    scale = 1/mp.mpf(Dmin)           # the data's own scale: the largest 1/d
    kw = dict(Lmax=4, depth=3, rmax=8)    # search out to |u| < 8/11 = 0.73, which does not single out 1/4
    degs = (20, 22) if sigma == 0 else (14, 16)
    if wide:
        degs = (70, 80)
    mp.mp.dps = 250 if wide else 60
    cf = {}
    for deg in degs:
        ev, res, _ = FM.fit(pts, ds, '1/D', deg)
        cf[deg] = taylor_from_ev(ev, deg, mp.mpf(1)/Dtop, mp.mpf(1)/Dmin, kmax, dps=400 if wide else 120)
        if wide:
            print(f'  wide fit degree {deg} on {len(ds)} odd d in 11..{Dtop}: max residual {mp.nstr(res, 3)}', flush=True)
    lo, hi = cf[degs[0]], cf[degs[1]]
    nco = min(len(lo), len(hi))
    rel = [abs(hi[k] - lo[k])/abs(hi[k]) for k in range(nco)]
    Kr = -1
    for k in range(len(rel)):
        if rel[k] <= mp.mpf(tol_rel):
            Kr = k
        else:
            break
    print('relative disagreement of c_k between degrees %d and %d: ' % degs
          + ', '.join(f'{k}:{mp.nstr(r, 2)}' for k, r in enumerate(rel[:14])))
    print(f'K_r = {Kr} (largest K with every order <= K within {tol_rel})')
    ok_all = True
    if Kr < 6:
        print(f'too few accurate orders: {Kr + 1} coefficients; the differential approximants need about 10')
        print(f'radius sign {sg:+d} noise {noise} mutate {mutate}: FAIL ({time.time() - t0:.0f} s)')
        return 1
    claim_s, claim_e = mp.mpf(1)/4, mp.mpf(1)/2
    Kuse = min(Kr, 30) if wide else Kr
    cases = [('exact coeffs, K=%d' % kmax, exact_c[:kmax + 1], not wide), ('exact coeffs, K_r=%d' % Kuse, exact_c[:Kuse + 1], True),
             ('fit coeffs, K_r=%d' % Kuse, hi[:Kuse + 1], True)]
    for dk in (-2, 2):
        if 6 <= Kuse + dk <= kmax and Kuse + dk < nco:
            cases.append(('fit coeffs, K=%d (sensitivity)' % (Kuse + dk), hi[:Kuse + dk + 1], False))
    for name, c, graded in cases:
        mp.mp.dps = 90
        r = sing.da_singularity([mp.mpf(x) for x in c], scale, **kw)
        mp.mp.dps = 60
        if r is None:
            print(f'  {name:32s}: no cluster' + ('' if graded else ' (not graded)'))
            ok_all &= not graded
            continue
        e = mp.re(r['e'])
        ds_rel = abs(r['s'] - claim_s)/claim_s
        de = abs(e - claim_e)
        okr = ds_rel <= 0.01 and de <= 0.15
        if graded:
            ok_all &= okr
        print(f'  {name:32s}: s = {mp.nstr(mp.re(r["s"]), 6)} (|Im| {mp.nstr(abs(mp.im(r["s"])), 2)}), |s - 1/4|/(1/4) = {mp.nstr(ds_rel, 3)}; '
              f'e = {mp.nstr(e, 5)}; spread_s {mp.nstr(r["spread_s"], 2)}, spread_e {mp.nstr(r["spread_e"], 2)} '
              f'(10-90 percentile range of the approximants, not an error bar), support {r["support"]}/{r["napprox"]}  '
              + (('ok' if okr else 'FAIL') if graded else '(not graded)'))
    # second tool: ratio of successive coefficients of the fit (reported, not graded)
    k0 = Kr
    if k0 >= 4:
        def rich(vals):
            ks = sorted(vals)
            M = mp.matrix([[1, mp.mpf(1)/k, mp.mpf(1)/k**2] for k in ks])
            return mp.lu_solve(M, mp.matrix([vals[k] for k in ks]))[0]
        for label, c in (('exact', exact_c), ('fit', hi)):
            ks = [k0 - 2, k0 - 1, k0]
            rr = {k: c[k]/c[k - 1] for k in ks}
            print(f'  ratio a_k/a_(k-1), k = {ks}: ' + ', '.join(mp.nstr(v, 5) for v in rr.values())
                  + f'; 3-point extrapolation {mp.nstr(rich(rr), 5)} -> radius {mp.nstr(1/rich(rr), 4)}  ({label} coefficients; exact 4 -> 0.25)')
    print(f'radius sign {sg:+d} noise {noise} mutate {mutate}:', 'pass' if ok_all else 'FAIL', f'({time.time() - t0:.0f} s)')
    return 0 if ok_all else 1


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    opt = parse_opts()
    mutate = opt('mutate', None)
    if not args:
        print(__doc__)
        return 2
    if args[0] == 'exact':
        return cmd_exact(int(args[1]) if len(args) > 1 else 60)
    if args[0] in ('blind', 'radius'):
        sg = 1 if args[1] == '+' else -1
        noise = args[2]
        if args[0] == 'blind':
            dmaxes = [int(x) for x in opt('dmax', '101,301,1001').split(',')]
            return cmd_blind(sg, noise, mutate, dmaxes)
        return cmd_radius(sg, noise, mutate, wide='--wide' in sys.argv)
    print(__doc__)
    return 2


if __name__ == '__main__':
    sys.exit(main())
