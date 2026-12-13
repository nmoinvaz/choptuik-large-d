"""Self-similar profiles of equivariant Yang-Mills in odd d >= 5 to high precision (mpmath), and the polynomials P_m.

Equation. The SO(d) magnetic ansatz A^{ij}_a = (delta^i_a x^j - delta^j_a x^i) w(t,r), w = (1 - phi)/r^2, reduces
Yang-Mills in d + 1 dimensions to  phi_tt = phi_rr + (d-3)/r phi_r + (d-2)/r^2 phi (1 - phi^2)  [BGW26 eq. 4, read from the
PDF; the "w" of Bizon's convention in the task text is this phi; Bizon's earlier papers were not read]. The ansatz
phi = u(y), y = r/(T - t), gives
    y^2 (1-y^2) u'' + ((d-3) y - 2 y^3) u' + (d-2) u (1 - u^2) = 0                       [BGW26 eq. 9]
(derived here again with sympy, `sym_checks`). Regular at y = 0: u = 1 - a y^2 + ..., a free (u(0) = 1 by u -> -u).
At y = 1, with t = y - 1 and u = sum c_n t^n, c_0 = c = u(1): the coefficient of c_{k+1} in the order-k equation is
(k+1)(d-5-2k) (A_1 = -2, B_0 = d-5 below), which vanishes at k = m = (d-5)/2 for odd d = 2m+5. There c_{m+1} = e is free and
the order-m equation is a condition S(c) = 0 on c alone: S(c) = const c (1 - c^2) P_m(c^2) [BGW26 eq. 12, 13: the solution
is smooth at y = 1 iff z = c^2 is a zero of P_m].
Source of the claims: arXiv:2602.00345 v3 (2026-08-06), read from the PDF text (not a summary). `polys` derives P_m from the
recursion with exact rational arithmetic and compares with the printed P_1..P_5.

Shooting. Taylor series at the regular singular points y = 0 and y = 1, adaptive re-expansion from 0 to y_m = 0.7 (as
wavemap_ss.py), Newton on the unknowns (a, c, e) with the equations u_L = u_R, u_L' = u_R' at y_m and S(c) = 0. The unknown c
is NOT taken from any polynomial: S is the recursion's own condition. The starting guesses are (a) from a coarse scan of
a -> c(a) (monotone for d >= 10 [BGW26 Lemma 2]) at the exact roots of P_m, or (b) the closed form for u_+-.
Closed forms: u_+-(y) = 1 - alpha_+-y^2/(y^2 + beta_+-), alpha_+- = 2 +- 2 sqrt((d-4)/(3(d-2))),
beta_+- = 2(d-4)/3 +- sqrt(3(d-2)(d-4))/3 (so a = alpha/beta, c = 1 - alpha/(beta+1)); at d = 5, u_+ = 5 (1-y^2)/(5+3y^2),
a = 8/5, c = 0.

    python3 ym_ss.py control [--mutate=coef]        sympy checks + the d = 5 solve; exit 0 only if all pass
    python3 ym_ss.py roots-control                  ym_explicit_roots.py as is (exit 0) and with a constant mutated in memory (exit 1)
    python3 ym_ss.py polys [MMAX]                   P_m from the recursion vs the paper's P_1..P_5, and z+- | P_m
    python3 ym_ss.py compare D [D ...] [--out=FILE]   profiles at two precisions vs the closed forms, the repo script and P_m
    python3 ym_ss.py profiles DPS N D [D ...] [--mutate=coef] [--out=FILE]    all profiles at each odd d, as JSON lines
--mutate=coef replaces (d-2) by 1.01 (d-2) in the nonlinear term of the solver and of the symbolic ODE checks.
"""
import sys
import json
import time
import mpmath as mp
import sympy as sp

MUT = 1          # factor on the nonlinear term (d-2); 1.01 under --mutate=coef
DPS = 50
N = 120
SAFE = mp.mpf('0.3')
YM = mp.mpf('0.7')       # matching point: the series at y = 1 has radius 1, 0.3^120 ~ 1e-63


def configure(dps=50, n=120, mutate=False, ym='0.7'):
    global MUT, DPS, N, YM
    mp.mp.dps = DPS = int(dps)
    N = int(n)
    MUT = mp.mpf('1.01') if mutate else 1
    YM = mp.mpf(ym)


# ---------------------------------------------------------------------------------------------------------------
# sympy checks
# ---------------------------------------------------------------------------------------------------------------
def sym_checks(mutate=False):
    """[(label, ok)]. With mutate the nonlinear term carries 1.01 (d-2) in the ODE the profiles are substituted into,
    so the closed-form checks must fail."""
    out = []
    y, d, r, t, T, s = sp.symbols('y d r t T s', positive=True)
    mu = sp.Rational(101, 100) if mutate else 1
    U = sp.Function('U')

    # 1. the PDE reduces to the ODE: phi = U(r/(T-t))
    tau = T - t
    phi = U(r/tau)
    pde = sp.diff(phi, t, 2) - sp.diff(phi, r, 2) - (d - 3)/r*sp.diff(phi, r) - mu*(d - 2)/r**2*phi*(1 - phi**2)
    pde = pde.doit().subs(r, y*tau)
    pde = sp.simplify(pde.doit())
    Uy = U(y)
    ode = y**2*(1 - y**2)*sp.diff(Uy, y, 2) + ((d - 3)*y - 2*y**3)*sp.diff(Uy, y) + mu*(d - 2)*Uy*(1 - Uy**2)
    # PDE residual = -ode/(y^2 tau^2) (the PDE is ode / (y^2 tau^2) up to sign)
    ratio = sp.simplify(pde*y**2*tau**2 + ode)
    out.append(('PDE (4) with phi = U(r/(T-t)) gives (T-t)^2 y^2 * PDE = -(ODE (9)) identically (sympy)', ratio == 0))
    ode_bad = ode.subs(d - 3, d - 4)           # a wrong coefficient on the ODE side: the identity must fail
    ode_bad = (y**2*(1 - y**2)*sp.diff(Uy, y, 2) + ((d - 4)*y - 2*y**3)*sp.diff(Uy, y) + mu*(d - 2)*Uy*(1 - Uy**2))
    out.append(('control: with (d-3) -> (d-4) in the ODE the same identity fails (sympy)',
                sp.simplify(pde*y**2*tau**2 + ode_bad) != 0))

    # 2. u_+- solve (9) for all d: d - 2 = 2/(1-3 s^2), d - 4 = 6 s^2/(1-3 s^2), s = +- sqrt((d-4)/(3(d-2)))
    dd = 2/(1 - 3*s**2) + 2
    for sg in (+1, -1):
        al = 2 + 2*sg*s
        be = 2*s*(2*sg*s + 1)*sg*sg/(1 - 3*s**2) if sg == 1 else 2*s*(2*sg*s + 1)/(1 - 3*s**2)
        # beta_+- = 2(d-4)/3 +- sqrt(3(d-2)(d-4))/3 with sqrt = 6 s/(1-3s^2): (4 s^2 +- 2 s)/(1-3 s^2)
        be = (4*s**2 + sg*2*s)/(1 - 3*s**2)
        u = 1 - al*y**2/(y**2 + be)
        res = (y**2*(1 - y**2)*sp.diff(u, y, 2) + ((dd - 3)*y - 2*y**3)*sp.diff(u, y) + mu*(dd - 2)*u*(1 - u**2))
        z = sp.cancel(sp.together(res))
        out.append((f'u_{"+" if sg > 0 else "-"} solves (9) for every d (s-parametrization, symbolic residual {z if z != 0 else 0})',
                    z == 0))

    # 3. d = 5 profile
    u5 = 5*(1 - y**2)/(5 + 3*y**2)
    res5 = sp.cancel(sp.together(y**2*(1 - y**2)*sp.diff(u5, y, 2) + (2*y - 2*y**3)*sp.diff(u5, y)
                                 + mu*3*u5*(1 - u5**2)))
    out.append((f'd = 5: u = 5(1-y^2)/(5+3y^2) solves (9) (symbolic residual {res5 if res5 != 0 else 0})', res5 == 0))
    return out


# ---------------------------------------------------------------------------------------------------------------
# the recursion at y = 1, generic over numbers and sympy polynomials
# ---------------------------------------------------------------------------------------------------------------
def right_series(d, c, e, n, rnl, one):
    """u = sum c_k t^k, t = y - 1, odd integer d = 2m+5: c_0 = c, c_{m+1} = e, the rest from the recursion. Returns
    (coefficients, S) with S the order-m residual (the solvability condition). `one` is mpf(1) or sympy Rational(1)."""
    m = (d - 5)//2
    A = [0, -2, -5, -4, -1]            # y^2 (1 - y^2) = -(2t + 5t^2 + 4t^3 + t^4)(1) ... in t: A_i t^i
    B = [d - 5, d - 9, -6, -2]         # (d-3) y - 2 y^3 = (d-5) + (d-9) t - 6 t^2 - 2 t^3
    ck = [c]
    w = [c*c]
    p = [c*w[0]]
    S = None
    for k in range(0, n - 1):
        rest = 0
        for i in range(2, 5):
            j = k - i + 2
            if j >= 2:
                rest += A[i]*j*(j - 1)*ck[j]
        for i in range(1, 4):
            j = k - i + 1
            if j >= 1:
                rest += B[i]*j*ck[j]
        rest += rnl*(ck[k] - p[k])
        if k == m:
            S = rest
            ck.append(e)
        else:
            ck.append(rest*(-one/((k + 1)*(A[1]*k + B[0]))))
        kk = k + 1
        w.append(sum(ck[j]*ck[kk - j] for j in range(kk + 1)))
        p.append(sum(ck[j]*w[kk - j] for j in range(kk + 1)))
    return ck, S


def fuchsian_poly(d, mutate=False):
    """P_m(z), z = c^2, as a sympy Poly with integer coefficients (primitive, leading coefficient positive), from the
    recursion with exact rational arithmetic: S(c) = const c (1 - c^2) P_m(c^2)."""
    m = (d - 5)//2
    c = sp.Symbol('c')
    cp = sp.Poly(c, c, domain='QQ')
    rnl = sp.Rational(101, 100)*(d - 2) if mutate else sp.Integer(d - 2)
    _, S = right_series(d, cp, sp.Integer(0), m + 2, rnl, sp.Integer(1))
    S = sp.Poly(S, c, domain='QQ')
    q, rem = sp.div(S, sp.Poly(c*(1 - c**2), c, domain='QQ'))
    assert rem.is_zero, 'c(1-c^2) does not divide S'
    z = sp.Symbol('z')
    coeffs = q.all_coeffs()[::-1]                 # in c, ascending
    assert all(coeffs[i] == 0 for i in range(1, len(coeffs), 2)), 'S/(c(1-c^2)) is not even in c'
    pz = sp.Poly(sum(coeffs[2*i]*z**i for i in range((len(coeffs) + 1)//2)), z, domain='QQ')
    pz = sp.Poly(pz.as_expr(), z)
    cont, prim = pz.clear_denoms()
    prim = sp.Poly(prim, z, domain='ZZ')
    g = prim.content()
    prim = sp.Poly(prim.as_expr()/g, z, domain='ZZ')
    if prim.LC() < 0:
        prim = -prim
    return prim


PAPER_P = {  # BGW26 (13a)-(13e), printed
    1: lambda z: 5*z - 1,
    2: lambda z: 196*z**2 - 77*z + 1,
    3: lambda z: (225*z**2 - 114*z + 1)*(21*z - 1),
    4: lambda z: (121*z**2 - 77*z + 4)*(11*z - 1)*(77*z + 3),
    5: lambda z: (8281*z**2 - 6266*z + 625)*(285837*z**3 - 11661*z**2 - 1989*z - 187),
}


# The printed (13e) has 285837 z^3 in the cubic; the recursion gives 265837 z^3, and the shooting at d = 15 puts z* at the
# nearest root of the recursion's cubic (1.5e-41) and 4.9e-3 from the printed one (`compare 15`). One digit of the print.
PAPER_ERRATA = {5: lambda z: (8281*z**2 - 6266*z + 625)*(265837*z**3 - 11661*z**2 - 1989*z - 187)}


def zpm_formula(d):
    """z_+- = (1 - alpha/(beta+1))^2 of BGW26 (25), (10), (21), written here from the PDF."""
    d = mp.mpf(d)
    out = {}
    for sg, name in ((1, '+'), (-1, '-')):
        al = 2 + sg*2*mp.sqrt((d - 4)/(3*(d - 2)))
        be = mp.mpf(2)/3*(d - 4) + sg*mp.sqrt(3*(d - 2)*(d - 4))/3
        out[name] = (1 - al/(be + 1))**2
    return out


def cmd_polys(mmax=15):
    mp.mp.dps = 50
    ok = True
    z = sp.Symbol('z')
    for m in range(1, mmax + 1):
        d = 2*m + 5
        P = fuchsian_poly(d)
        line = f'd={d:2d} m={m:2d} P_m degree {P.degree()}'
        if m in PAPER_P:
            Q = sp.Poly(sp.expand(PAPER_P[m](z)), z, domain='ZZ')
            g = Q.content(); Q = sp.Poly(Q.as_expr()/g, z, domain='ZZ')
            if Q.LC() < 0:
                Q = -Q
            same = (Q == P)
            line += f'  equals the paper\'s (13{"abcde"[m-1]}) up to normalization: {same}'
            if not same and m in PAPER_ERRATA:
                Q2 = sp.Poly(sp.expand(PAPER_ERRATA[m](z)), z, domain='ZZ')
                g2 = Q2.content(); Q2 = sp.Poly(Q2.as_expr()/g2, z, domain='ZZ')
                if Q2.LC() < 0:
                    Q2 = -Q2
                same = (Q2 == P)
                line += f'; with the one-digit erratum (cubic 265837 for 285837): {same}'
            ok &= same
        if m >= 2:
            zz = zpm_formula(d)
            res = {k: P.eval(zz[k]) for k in zz}
            mx = max(abs(v) for v in res.values())/max(abs(c) for c in P.all_coeffs())
            # exact: the quadratic with rational coefficients having the roots z_+-
            zs, zp = zz['-'], zz['+']
            line += f'  |P_m(z_+-)| / max|coef| = {mp.nstr(mx, 3)}'
            ok &= mx < mp.mpf(10)**(-30)
        print(line)
    print('polys:', 'pass' if ok else 'FAIL')
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------
# series at y = 0 and at interior points (numeric)
# ---------------------------------------------------------------------------------------------------------------
def rnl_of(d):
    return (d - 2)*MUT


def center_series(d, a, n):
    """u = 1 - a y^2 + ..., even in y; the coefficient of y^k: (k^2+(d-4)k - 2 rnl) u_k = (k-1)(k-2) u_{k-2} + rnl p_k^low."""
    rnl = rnl_of(d)
    u = [mp.mpf(0)]*n
    u[0] = mp.mpf(1)
    u[2] = -a
    w = [mp.mpf(0)]*n
    p = [mp.mpf(0)]*n
    w[0] = p[0] = mp.mpf(1)
    w[2] = 2*u[0]*u[2]
    p[2] = 3*u[2]
    for k in range(3, n):
        if k % 2 == 1:
            continue
        # p_k^low and w_k^low use u_j, 0 < j < k
        wl = mp.fsum(u[j]*u[k - j] for j in range(2, k - 1, 2))
        pl = mp.fsum(u[j]*w[k - j] for j in range(2, k - 1, 2)) + u[0]*wl
        den = k*k + (d - 4)*k - 2*rnl
        u[k] = ((k - 1)*(k - 2)*u[k - 2] + rnl*pl)/den
        w[k] = 2*u[0]*u[k] + wl
        p[k] = 3*u[k] + pl
    return u


def local_series(d, y0, u0, up0, n):
    """Series of u about y0 in h = y - y0 from (u, u')."""
    rnl = rnl_of(d)
    # A(y) = y^2 - y^4, B(y) = (d-3) y - 2 y^3 shifted to h
    A = [y0**2 - y0**4, 2*y0 - 4*y0**3, 1 - 6*y0**2, -4*y0, mp.mpf(-1)]
    B = [(d - 3)*y0 - 2*y0**3, (d - 3) - 6*y0**2, -6*y0, mp.mpf(-2)]
    u = [mp.mpf(0)]*n
    u[0] = u0
    u[1] = up0
    w = [mp.mpf(0)]*n
    p = [mp.mpf(0)]*n
    w[0] = u0*u0
    p[0] = u0*w[0]
    w[1] = 2*u0*up0
    p[1] = u0*w[1] + u[1]*w[0]
    for k in range(0, n - 2):
        rest = mp.mpf(0)
        for i in range(1, 5):
            j = k - i + 2
            if j >= 2:
                rest += A[i]*j*(j - 1)*u[j]
        for i in range(0, 4):
            j = k - i + 1
            if j >= 1:
                rest += B[i]*j*u[j]
        rest += rnl*(u[k] - p[k])
        u[k + 2] = -rest/(A[0]*(k + 2)*(k + 1))
        kk = k + 2
        w[kk] = mp.fsum(u[j]*u[kk - j] for j in range(kk + 1))
        p[kk] = mp.fsum(u[j]*w[kk - j] for j in range(kk + 1))
    return u


def radius(cf):
    n = len(cf)
    vals = [abs(cf[k])**(-mp.mpf(1)/k) for k in range(n//2, n) if cf[k] != 0]
    return min(vals) if vals else mp.mpf(1)


def evalser(cf, h):
    v = dv = mp.mpf(0)
    for k in range(len(cf) - 1, -1, -1):
        v = v*h + cf[k]
    for k in range(len(cf) - 1, 0, -1):
        dv = dv*h + k*cf[k]
    return v, dv


def left_path(d, a, n, ym=None):
    """(u, u') at ym from the regular series at 0, by re-expansion."""
    ym = YM if ym is None else ym
    cf = center_series(d, a, n)
    r = min(SAFE*radius(cf), ym)
    f, fp = evalser(cf, r)
    while r < ym:
        cf = local_series(d, r, f, fp, n)
        step = min(SAFE*radius(cf), ym - r)
        f, fp = evalser(cf, step)
        r = r + step
    return f, fp


_CACHE = {}


def mismatch(d, a, c, e, n=None):
    n = n or N
    key = (d, a, n, YM, MUT, mp.mp.dps)
    if key not in _CACHE:
        if len(_CACHE) > 50:
            _CACHE.clear()
        _CACHE[key] = left_path(d, a, n)
    fL, fpL = _CACHE[key]
    ck, S = right_series(d, c, e, n, rnl_of(d), mp.mpf(1))
    fR, dR = evalser(ck, YM - 1)
    return [fL - fR, fpL - dR, S]


def solve_profile(d, a0, c0, e0=0, tol=None):
    """Newton on (a, c, e); returns (a, c, e, residual max norm)."""
    x0 = tuple(mp.mpf(x) for x in (a0, c0, e0))
    f = lambda *x: mismatch(d, *x)  # noqa: E731
    sol = mp.findroot(f, x0, tol=mp.mpf(10)**(-(DPS - 6)), verify=False, maxsteps=40)
    a, c, e = sol[0], sol[1], sol[2]
    res = max(abs(v) for v in mismatch(d, a, c, e))
    return a, c, e, res


def closed_form(d, sg):
    """(alpha, beta, a, c) of u_+- (sg = +1 / -1)."""
    d = mp.mpf(d)
    al = 2 + sg*2*mp.sqrt((d - 4)/(3*(d - 2)))
    be = mp.mpf(2)/3*(d - 4) + sg*mp.sqrt(3*(d - 2)*(d - 4))/3
    return al, be, al/be, 1 - al/(be + 1)


def c_of_a_coarse(d, a, delta=mp.mpf('0.02')):
    """Rough u(1) from the left solution at 1 - delta: u(1-delta) + delta u'(1-delta); low precision, only to seed Newton."""
    ym = 1 - delta
    f, fp = left_path(d, a, 40, ym=ym)
    return f + delta*fp


def seed_a_for_c(d, c_target):
    """Bisection of the monotone map a -> c(a) (d >= 10) for c_target, to ~1e-3; low precision."""
    with mp.workdps(20):
        lo, hi = mp.mpf('1e-3'), mp.mpf(1)
        while c_of_a_coarse(d, hi) > c_target:
            hi *= 2
            if hi > 1e6:
                raise ValueError('no a with c(a) = c_target')
        for _ in range(40):
            mid = (lo + hi)/2
            if c_of_a_coarse(d, mid) > c_target:
                lo = mid
            else:
                hi = mid
        return (lo + hi)/2


def profiles(d, verbose=True):
    """All smooth profiles at odd d >= 11: for each zero z in (0,1) of P_m, solve for (a, c, e). Returns a list of dicts."""
    P = fuchsian_poly(d)
    zsyms = sp.Symbol('z')
    zs = sorted(mp.mpf(str(r)) for r in sp.Poly(P.as_expr(), zsyms).nroots(n=DPS + 10, maxsteps=500)
                if abs(sp.im(r)) < 1e-30 and 0 < sp.re(r) < 1)
    out = []
    zf = zpm_formula(d)
    for z0 in zs:
        c0 = mp.sqrt(z0)
        a0 = seed_a_for_c(d, c0)
        t0 = time.time()
        a, c, e, res = solve_profile(d, a0, c0, 0)
        out.append({'d': d, 'z_root_of_P': mp.nstr(z0, 40), 'seed_a': mp.nstr(a0, 6), 'a': mp.nstr(a, DPS - 8),
                    'c': mp.nstr(c, DPS - 8), 'z': mp.nstr(c*c, DPS - 8), 'e': mp.nstr(e, 20),
                    'residual': mp.nstr(res, 3), 'seconds': round(time.time() - t0, 1)})
        if verbose:
            print(json.dumps(out[-1]), flush=True)
    return out, zf


def closed_taylor(d, sg, n):
    """Taylor coefficients of u_+-(1 + t) in t = y - 1, by series division (no numerical differentiation)."""
    al, be, _, _ = closed_form(d, sg)
    Nn = [al, 2*al, al] + [mp.mpf(0)]*(n - 2)
    Dd = [1 + be, mp.mpf(2), mp.mpf(1)] + [mp.mpf(0)]*(n - 2)
    q = []
    for k in range(n + 1):
        acc = Nn[k] - sum(Dd[j]*q[k - j] for j in range(1, min(k, 2) + 1))
        q.append(acc/Dd[0])
    return [1 - q[0]] + [-q[k] for k in range(1, n + 1)]


def repo_z():
    """z(d, sgn) of solver/harmony/magnetism/ym_explicit_roots.py, taken from its source (the script prints and exits at the
    end, so the source is run in a scratch namespace and the exit is caught)."""
    import os, io, contextlib
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ym_explicit_roots.py')
    ns = {'__name__': 'ym_explicit_roots_scratch'}
    keep = mp.mp.dps
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(open(path).read(), path, 'exec'), ns)
    except SystemExit:
        pass
    mp.mp.dps = keep
    return ns['z']


def cubic_variants(d):
    """For d = 15 the printed (13e) has 285837 z^3 where the recursion gives 265837 z^3: both cubics' roots in (0,1)."""
    z = sp.Symbol('z')
    mine = fuchsian_poly(d)
    out = {'recursion': mine}
    if (d - 5)//2 in PAPER_P:
        out['printed'] = sp.Poly(sp.expand(PAPER_P[(d - 5)//2](z)), z)
    return out


def cmd_compare(dsl, dps1=50, n1=120, dps2=70, n2=170, outf=None, mutate=False):
    """Profiles at each odd d in dsl at two precisions; classify against the closed forms; print the table."""
    rows = []
    allok = True
    for d in dsl:
        configure(dps1, n1, mutate)
        res, _ = profiles(d, verbose=False)
        configure(dps2, n2, mutate)
        with mp.workdps(40):
            zrepo = {'+': repo_z()(d, 1), '-': repo_z()(d, -1)}
        zf = zpm_formula(d)
        labelled = []
        for r in res:
            a1, c1, e1 = mp.mpf(r['a']), mp.mpf(r['c']), mp.mpf(r['e'])
            a2, c2, e2, res2 = solve_profile(d, a1, c1, e1)
            tag = '*'
            for nm, sg in (('+', 1), ('-', -1)):
                if abs(c2*c2 - zf[nm]) < mp.mpf(10)**-20:
                    tag = nm
            row = {'d': d, 'profile': tag, 'a': mp.nstr(a2, 40), 'z': mp.nstr(c2*c2, 40), 'u1': mp.nstr(c2, 40),
                   'e': mp.nstr(e2, 25), 'resid': mp.nstr(res2, 3),
                   'two_precisions_dz': mp.nstr(abs(c2*c2 - mp.mpf(r['z'])), 3),
                   'two_precisions_da': mp.nstr(abs(a2 - a1), 3)}
            if tag in ('+', '-'):
                sg = 1 if tag == '+' else -1
                al, be, ac, cc = closed_form(d, sg)
                m = (d - 5)//2
                ee = closed_taylor(d, sg, m + 2)[m + 1]
                row['dz_formula'] = mp.nstr(abs(c2*c2 - zf[tag]), 3)
                row['dz_repo_script'] = mp.nstr(abs(c2*c2 - zrepo[tag]), 3)
                row['da_closed'] = mp.nstr(abs(a2 - ac), 3)
                row['dc_closed'] = mp.nstr(abs(c2 - cc), 3)
                row['de_closed'] = mp.nstr(abs(e2 - ee), 3)
                ok = max(abs(c2*c2 - zf[tag]), abs(a2 - ac), abs(c2 - cc), abs(e2 - ee)) < mp.mpf(10)**-30
                ok = ok and abs(c2*c2 - zrepo[tag]) < mp.mpf(10)**-30
            else:
                ok = True
            ok = ok and abs(c2*c2 - mp.mpf(r['z'])) < mp.mpf(10)**-30 and abs(a2 - a1) < mp.mpf(10)**-30
            row['ok'] = bool(ok)
            allok &= ok
            labelled.append(row)
        # the third profile against the roots of the recursion's cubic and, where printed, the printed one
        for row in labelled:
            if row['profile'] == '*':
                z = sp.Symbol('z')
                for nm, Pq in cubic_variants(d).items():
                    rts = [mp.mpf(str(r_)) for r_ in Pq.nroots(n=60, maxsteps=500) if abs(sp.im(r_)) < 1e-40 and 0 < sp.re(r_) < 1]
                    dist = min(abs(mp.mpf(row['z']) - r_) for r_ in rts)
                    row['dist_to_root_of_' + nm + '_P'] = mp.nstr(dist, 3)
        order = sorted(labelled, key=lambda r_: mp.mpf(r_['z']))
        print(f"d = {d}: {len(labelled)} profiles; order of z: " + ' < '.join(r_['profile'] for r_ in order)
              + f"  [paper: z- < z* < z+ for d <= 17, z* < z- < z+ for d >= 19]", flush=True)
        for r_ in order:
            print('   ' + json.dumps(r_), flush=True)
        rows += labelled
    if outf:
        with open(outf, 'w') as fh:
            for r_ in rows:
                fh.write(json.dumps(r_) + '\n')
    print('compare:', 'pass' if allok else 'FAIL')
    return 0 if allok else 1


def cmd_roots_control():
    """Run the source of ym_explicit_roots.py (unchanged on disk) as is, then with one constant of its formula mutated in memory:
    the first must exit 0, the mutated ones must exit 1 (its own check - the d = 11, 13 quadratics - can fail)."""
    import os, io, contextlib
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ym_explicit_roots.py')
    src = open(path).read()
    keep = mp.mp.dps

    def run(text):
        ns = {'__name__': '__main__'}
        buf = io.StringIO()
        code = None
        try:
            with contextlib.redirect_stdout(buf):
                exec(compile(text, path, 'exec'), ns)
        except SystemExit as ex:
            code = ex.code
        mp.mp.dps = keep
        return code, buf.getvalue().strip().splitlines()[-1]

    bad = 0
    code, last = run(src)
    print(f'unmutated: exit {code}, last line "{last}"')
    bad += code != 0
    for old, new_ in (("mp.mpf(2)/3*(d-4)", "mp.mpf(2)/3*(d-4.001)"), ("2 + sgn*2*", "2 + sgn*2.001*"),
                      ("sgn*mp.sqrt(3*(d-2)*(d-4))/3", "sgn*mp.sqrt(3*(d-2)*(d-4))/3.001")):
        assert old in src, old
        code, last = run(src.replace(old, new_))
        ok = code == 1
        print(f"{'ok  ' if ok else 'FAIL'} mutated {old!r} -> {new_!r}: exit {code}, last line \"{last}\"")
        bad += not ok
    print('roots-control:', 'FAIL' if bad else 'pass')
    return 1 if bad else 0


def cmd_control(mutate):
    configure(50, 120, mutate)
    bad = 0
    for label, ok in sym_checks(mutate):
        # under --mutate the symbolic checks must fail, so "ok" is reported as what it is and not turned into a pass
        print(f"{'ok  ' if ok else 'FAIL'} {label}")
        bad += not ok
    d = 5
    a_ex = mp.mpf(8)/5
    try:
        a, c, e, res = solve_profile(d, mp.mpf('1.5'), mp.mpf('0.02'), mp.mpf(0))
        ca = abs(a - a_ex)
        print(f'd = 5 shoot: a = {mp.nstr(a, 40)}  (exact 8/5)  |a - 8/5| = {mp.nstr(ca, 3)}  c = {mp.nstr(c, 5)}  '
              f'residual {mp.nstr(res, 3)}')
        # compare the profile itself with the closed form at three points through the left solution
        errs = []
        for y0 in (mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.9')):
            f, _ = left_path(d, a, N, ym=y0)
            errs.append(abs(f - 5*(1 - y0**2)/(5 + 3*y0**2)))
        print('profile u(y) vs 5(1-y^2)/(5+3y^2) at y = 0.25, 0.5, 0.9: max error ' + mp.nstr(max(errs), 3))
        ok = ca < mp.mpf(10)**-30 and abs(c) < mp.mpf(10)**-30 and max(errs) < mp.mpf(10)**-30
    except (ValueError, ZeroDivisionError) as ex:
        print('d = 5 shoot: no solution (' + str(ex)[:80] + ')')
        ok = False
    print(f"{'ok  ' if ok else 'FAIL'} d = 5: the solver recovers a = 8/5, c = 0 and the closed-form profile to 1e-30")
    bad += not ok
    print('control:', 'FAIL' if bad else 'pass')
    return 1 if bad else 0


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    mutate = '--mutate=coef' in sys.argv
    if not args:
        print(__doc__)
        return 2
    if args[0] == 'control':
        return cmd_control(mutate)
    if args[0] == 'roots-control':
        return cmd_roots_control()
    if args[0] == 'polys':
        return cmd_polys(int(args[1]) if len(args) > 1 else 15)
    if args[0] == 'compare':
        outf = next((a[6:] for a in sys.argv[1:] if a.startswith('--out=')), None)
        return cmd_compare([int(x) for x in args[1:]], outf=outf, mutate=mutate)
    if args[0] == 'profiles':
        configure(args[1], args[2], mutate)
        outf = next((a[6:] for a in sys.argv[1:] if a.startswith('--out=')), None)
        rows = []
        for d in args[3:]:
            res, zf = profiles(int(d))
            rows += res
        if outf:
            with open(outf, 'w') as fh:
                for r in rows:
                    fh.write(json.dumps(r) + '\n')
        return 0
    print(__doc__)
    return 2


if __name__ == '__main__':
    sys.exit(main())
