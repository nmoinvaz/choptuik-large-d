"""Self-similar corotational wave maps R^{d+1} -> S^d to high precision (mpmath), and their growing modes.

Profile: (1-r^2) f'' + ((d-1)/r - 2r) f' - (d-1) sin(2f)/(2r^2) = 0 on 0 <= r <= 1, f(0) = 0, analytic at r = 1.
Modes u = f + (T-t)^(-lam) v(r):
(1-r^2) v'' + ((d-1)/r - 2(lam+1) r) v' - [(d-1) cos(2f)/r^2 + lam(lam+1)] v = 0, v ~ r at 0, analytic at 1.
d is a real number with 3 <= d < 7 (--d=VALUE, a decimal read exactly; default 3). d = 7 is the next resonance
(k = 2) and is not implemented: the f_1 branch ends there (lam_1 -> 2 = (d-3)/2 and f_1'(0) -> infinity).
Regularity at r = 1: the equation there gives (d-3) f'(1) = (d-1) sin(2 f(1))/2, so for d > 3 the data at 1 are
(f(1), f'(1)) on that curve and for d = 3 they are f(1) = pi/2 with f'(1) free. Both are covered by one parameter,
b = f'(1), with f(1) = pi/2 - asin(2(d-3) b/(d-1))/2 (the branch that holds f0 and f1 for 3 <= d < 7). At odd d = 5
(2k = d-3 with k = 1) the series in x = 1 - r is resonant at x^2: the coefficient g2 is free, f(1) must root the
solvability condition, and the unknowns are (f'(0), f(1), g2) with that condition as the third equation.
Method: Taylor series at the regular singular points r = 0 and r = 1, adaptive Taylor steps (re-expansion) from
r = 0 to the matching point, Newton on the unknowns; eigenvalues are zeros of the Wronskian mismatch.
Poles of the right series in lam sit at lam = (d-3)/2 - k, k = 0, 1, ... (the winding count multiplies them out).
Controls (planted truth): f_0 = 2 arctan(r/sqrt(d-2)) must come out with f'(0) = 2/sqrt(d-2) and
f'(1) = 2 sqrt(d-2)/(d-1) (d = 5: also f(1) = pi/3 and g2); lam = 1 (time translation, v = r f') is an exact
eigenvalue of every profile, checked on the left solution against r f'/f'(0) and, for d != 5, by W(1) = 0; the
winding count of zeros in Re lam > 0 must be 1 for f_0 (gauge only) and 2 for f_1 [BCT00, BBM17]. --mutate=coef
replaces (d-1)/2 by 1.01 (d-1)/2 in the profile, which must spoil the f_0 control.
Usage: wavemap_ss.py DPS N [--d=VALUE] [--mutate=coef] [--wind] [--rm=0.5] [--seed=a,b,lam | a,c,g2,lam at d = 5]
       [--only=f0|f1]
"""
import sys, json, time
from fractions import Fraction
from decimal import Decimal
import mpmath as mp

MUT = 1
D = None
R_NL = None
DPS = N = None
RM = None
SAFE = mp.mpf('0.35')    # step = SAFE * estimated radius

def parse_d(s):
    fr = Fraction(Decimal(str(s)))
    return mp.mpf(fr.numerator)/fr.denominator

def configure(d='3', dps=50, n=140, mutate=False, rm='0.5'):
    """Set the dimension, the precision, the series length, the profile mutation and the matching point."""
    global D, R_NL, DPS, N, RM, MUT, SAFE
    mp.mp.dps = DPS = int(dps)
    N = int(n)
    MUT = mp.mpf('1.01') if mutate else 1
    D = parse_d(d)
    R_NL = -(D-1)*MUT/mp.mpf(2)
    RM = mp.mpf(rm)
    SAFE = mp.mpf('0.35')

def resonance_index():
    """k >= 1 with 2k = d-3 exactly (the cone series is resonant at x^(k+1)), else None."""
    t = (D - 3)/2
    k = int(mp.nint(t))
    return k if (k >= 1 and t == k) else None

def sincos_series(h):
    n = len(h); s = [mp.mpf(0)]*n; c = [mp.mpf(0)]*n
    s[0] = mp.sin(h[0]); c[0] = mp.cos(h[0])
    for k in range(1, n):
        s[k] = mp.fsum(j*h[j]*c[k-j] for j in range(1, k+1))/k
        c[k] = -mp.fsum(j*h[j]*s[k-j] for j in range(1, k+1))/k
    return s, c

def shift_poly(coef, x0):
    # coefficients of p(x0 + h) in h, given p(x) = sum coef[i] x^i
    n = len(coef); out = [mp.mpf(0)]*n
    for i, ci in enumerate(coef):
        for j in range(i+1):
            out[j] += ci*mp.binomial(i, j)*x0**(i-j)
    return out

def center_series(a, n):
    f = [mp.mpf(0)]*n; f[1] = a
    h = [mp.mpf(0)]*n; h[1] = 2*a
    s = [mp.mpf(0)]*n; c = [mp.mpf(0)]*n; c[0] = mp.mpf(1); s[1] = 2*a; c[1] = 0
    for k in range(2, n):
        # S_k = 2 f_k + Rk ; Rk from lower terms
        Rk = mp.fsum(j*h[j]*c[k-j] for j in range(1, k))/k
        rhs = (k-2)*(k-1)*f[k-2] - R_NL*Rk
        # (k-1)(k+d-1) f_k with the sin coefficient (d-1)*MUT: k(k-1)+(d-1)k + 2 R_NL
        f[k] = rhs/(k*(k-1) + (D-1)*k + 2*R_NL)
        h[k] = 2*f[k]
        s[k] = mp.fsum(j*h[j]*c[k-j] for j in range(1, k+1))/k
        c[k] = -mp.fsum(j*h[j]*s[k-j] for j in range(1, k+1))/k
    return f

P_COEF = [0, 0, 1, 0, -1]            # r^2 - r^4
def Q_COEF(lam=0):
    return [0, D-1, 0, -2*(lam+1)]   # r((d-1) - 2(lam+1) r^2)

def local_series(r0, f0, fp0, n):
    P = shift_poly(P_COEF, r0); Q = shift_poly(Q_COEF(0), r0)
    cf = [mp.mpf(0)]*n; cf[0] = f0; cf[1] = fp0
    h = [2*x for x in cf]
    s = [mp.mpf(0)]*n; c = [mp.mpf(0)]*n
    s[0] = mp.sin(h[0]); c[0] = mp.cos(h[0])
    s[1] = h[1]*c[0]; c[1] = -h[1]*s[0]
    for k in range(0, n-2):
        acc = mp.mpf(0)
        for m in range(1, 5):
            j = k - m + 2
            if 0 <= j < n: acc += P[m]*j*(j-1)*cf[j] if j >= 2 else 0
        for m in range(0, 4):
            j = k - m + 1
            if 1 <= j < n: acc += Q[m]*j*cf[j]
        acc += R_NL*s[k]
        cf[k+2] = -acc/(P[0]*(k+2)*(k+1))
        h[k+2] = 2*cf[k+2]
        kk = k + 2
        s[kk] = mp.fsum(j*h[j]*c[kk-j] for j in range(1, kk+1))/kk
        c[kk] = -mp.fsum(j*h[j]*s[kk-j] for j in range(1, kk+1))/kk
    return cf

def radius(cf):
    n = len(cf); vals = []
    for k in range(n//2, n):
        if cf[k] != 0:
            vals.append(abs(cf[k])**(-mp.mpf(1)/k))
    return min(vals) if vals else mp.mpf(1)

def evalser(cf, h):
    v = mp.mpf(0); dv = mp.mpf(0)
    for k in range(len(cf)-1, -1, -1):
        v = v*h + cf[k]
    for k in range(len(cf)-1, 0, -1):
        dv = dv*h + k*cf[k]
    return v, dv

def left_path(a, n, rm=None):
    """Step from r = 0 to rm (default RM); return (f, f') there and the list of nodes (r0, local series)."""
    rm = RM if rm is None else rm
    cf = center_series(a, n)
    rad = radius(cf); r = min(SAFE*rad, rm)
    f, fp = evalser(cf, r)
    nodes = [(mp.mpf(0), cf, 'center')]
    while r < rm:
        cf = local_series(r, f, fp, n)
        nodes.append((r, cf, 'local'))
        step = min(SAFE*radius(cf), rm - r)
        f, fp = evalser(cf, step)
        r = r + step
    return f, fp, nodes

def cone_series(c, g1, n, free=None):
    """Series g(x) = f(1-x) in x = 1 - r, from g0 = c = f(1) and g1 = -f'(1).
    The k = 0 equation, (d-3) g1 = R_NL sin(2c), ties them (the caller supplies a consistent pair). At the resonance
    k = (d-3)/2 the coefficient g[k+1] is `free`; the equation there is the solvability condition, returned as the
    second value (None when d is not resonant)."""
    P = [0, 2, -5, 4, -1]; Q = [D-3, 7-D, -6, 2]
    kres = resonance_index()
    g = [mp.mpf(0)]*n; g[0] = c; g[1] = g1
    h = [2*x for x in g]
    s = [mp.mpf(0)]*n; cc = [mp.mpf(0)]*n
    s[0] = mp.sin(h[0]); cc[0] = mp.cos(h[0]); s[1] = h[1]*cc[0]; cc[1] = -h[1]*s[0]
    solv = None
    for k in range(1, n-1):
        acc = mp.mpf(0)
        # P f_xx: sum_m P_m (k-m+2)(k-m+1) g_{k-m+2}, m = 2..4 (m = 1 is the unknown)
        for m in range(2, 5):
            j = k - m + 2
            if j >= 2: acc += P[m]*j*(j-1)*g[j]
        for m in range(1, 4):
            j = k - m + 1
            if j >= 1: acc -= Q[m]*j*g[j]
        acc += R_NL*s[k]
        if k == kres:
            solv = acc
            g[k+1] = free
        else:
            g[k+1] = -acc/((k+1)*(2*k - Q[0]))
        h[k+1] = 2*g[k+1]; kk = k + 1
        s[kk] = mp.fsum(j*h[j]*cc[kk-j] for j in range(1, kk+1))/kk
        cc[kk] = -mp.fsum(j*h[j]*s[kk-j] for j in range(1, kk+1))/kk
    return g, solv

def b_to_c(b):
    """f(1) from b = f'(1) on the branch near pi/2: sin(2 f(1)) = 2 (d-3) b/((d-1) MUT)."""
    return mp.pi/2 - mp.asin(2*(D-3)*b/((D-1)*MUT))/2

def c_to_g1(c):
    """g1 = -f'(1) from the k = 0 equation, for d > 3."""
    return R_NL*mp.sin(2*c)/(D-3)

def cone_from_unknowns(u, n):
    """u = (b,) when d is not resonant; u = (c, g2) at the resonance. Returns (g, solv, c, b)."""
    if resonance_index() is None:
        b = u[0]; c = b_to_c(b)
        g, solv = cone_series(c, -b, n)
    else:
        c, g2 = u
        b = -c_to_g1(c)
        g, solv = cone_series(c, -b, n, free=g2)
    return g, solv, c, b

def right_at(u, n, r):
    g, solv, c, b = cone_from_unknowns(u, n)
    v, dvx = evalser(g, 1 - r)
    return v, -dvx, g

def mismatch(a, *u, n=None, rm=None):
    n = n or N
    rm = RM if rm is None else rm
    fL, fpL, _ = left_path(a, n, rm)
    fR, fpR, _ = right_at(u, n, rm)
    out = [fL - fR, fpL - fpR]
    if resonance_index() is not None:
        out.append(cone_from_unknowns(u, n)[1])
    return out

def solve_profile(a0, *u0):
    sol = mp.findroot(lambda *x: mismatch(*x), tuple(mp.mpf(x) for x in (a0,) + tuple(u0)))
    return [sol[i] for i in range(len(sol))]

# ---- linear problem ----
def lin_local(r0, fcf, lam, v0, vp0, n):
    """Local series of v at r0, with the background series fcf (in h = r - r0)."""
    P = shift_poly(P_COEF, r0); Q = shift_poly(Q_COEF(lam), r0)
    R2 = shift_poly([0, 0, 1], r0)  # r^2
    _, C = sincos_series([2*x for x in fcf[:n]])
    v = [mp.mpc(0)]*n; v[0] = v0; v[1] = vp0
    for k in range(0, n-2):
        acc = mp.mpc(0)
        for m in range(1, 5):
            j = k - m + 2
            if j >= 2: acc += P[m]*j*(j-1)*v[j]
        for m in range(0, 4):
            j = k - m + 1
            if j >= 1: acc += Q[m]*j*v[j]
        acc += -(D-1)*mp.fsum(C[i]*v[k-i] for i in range(0, k+1))
        acc += -lam*(lam+1)*mp.fsum(R2[i]*v[k-i] for i in range(0, min(2, k)+1))
        v[k+2] = -acc/(P[0]*(k+2)*(k+1))
    return v

def lin_center(fcf, lam, n):
    _, C = sincos_series([2*x for x in fcf[:n]])
    v = [mp.mpc(0)]*n; v[1] = 1
    for k in range(2, n):
        acc = (k-2+lam)*(k-1+lam)*v[k-2] + (D-1)*mp.fsum(C[j]*v[k-j] for j in range(1, k))
        v[k] = acc/((k-1)*(k+D-1))
    return v

def lin_cone(gcf, lam, n):
    P = [0, 2, -5, 4, -1]
    A0 = D - 3 - 2*lam
    Q = [A0, 4*lam + 4 - A0, -6*(lam+1), 2*(lam+1)]
    R2 = [1, -2, 1]   # r^2 in x
    _, C = sincos_series([2*x for x in gcf[:n]])
    v = [mp.mpc(0)]*n; v[0] = 1
    for k in range(0, n-1):
        acc = mp.mpc(0)
        for m in range(2, 5):
            j = k - m + 2
            if j >= 2: acc += P[m]*j*(j-1)*v[j]
        for m in range(1, 4):
            j = k - m + 1
            if j >= 1: acc -= Q[m]*j*v[j]
        acc += -(D-1)*mp.fsum(C[i]*v[k-i] for i in range(0, k+1))
        acc += -lam*(lam+1)*mp.fsum(R2[i]*v[k-i] for i in range(0, min(2, k)+1))
        den = (k+1)*(2*k - Q[0])
        if den == 0:
            raise ZeroDivisionError('lam = %s is a pole of the cone series (d-3-2 lam = 2k, k = %d)' % (lam, k))
        v[k+1] = -acc/den
    return v

def pole_factor(lam):
    """prod_k (2k - (d-3-2 lam)) over the poles lam_k = (d-3)/2 - k > 0 of the cone series: W times this is entire."""
    out = mp.mpf(1)
    k = 0
    while (D - 3)/2 - k > mp.mpf('0.01'):
        out *= (2*k - (D - 3 - 2*lam))
        k += 1
    return out

def left_mode(nodes, lam, n=None, rm=None):
    """The solution v ~ r of the mode equation, carried from r = 0 to rm: returns (v, v')."""
    n = n or N
    rm = RM if rm is None else rm
    vL = vpL = None
    for idx, (r0, cf, kind) in enumerate(nodes):
        r_next = nodes[idx+1][0] if idx + 1 < len(nodes) else rm
        if kind == 'center':
            vs = lin_center(cf, lam, n)
        else:
            vs = lin_local(r0, cf, lam, vL, vpL, n)
        vL, vpL = evalser(vs, r_next - r0)
    return vL, vpL

def wronskian(nodes, g, lam, n=None, rm=None, poles_out=False):
    n = n or N
    rm = RM if rm is None else rm
    vL, vpL = left_mode(nodes, lam, n, rm)
    vr = lin_cone(g, lam, n)
    vR, dvx = evalser(vr, 1 - rm); vpR = -dvx
    w = (vL*vpR - vpL*vR)/(abs(vL*vpR) + abs(vpL*vR))
    return w*pole_factor(lam) if poles_out else w

def find_lambda(nodes, g, lam0, step='0.05'):
    """Real root of the matching function near lam0: secant from lam0 when that works (a good start), else bracket
    a sign change by widening steps around lam0 and use Illinois. W times the pole factor is used, which does not
    change sign at a pole, so a pole is never taken for a root."""
    f = lambda z: mp.re(wronskian(nodes, g, z, poles_out=True))   # no sign change at a pole of the cone series
    lam0 = mp.mpf(lam0)
    try:
        lam = mp.findroot(f, lam0, tol=mp.mpf(10)**(-(DPS-3)), verify=False)
        if abs(f(lam)) < mp.mpf(10)**(-(DPS*2)//3) and abs(lam - lam0) < mp.mpf('0.3'):
            return lam
    except (ValueError, ZeroDivisionError):
        pass
    f0 = f(lam0); st = mp.mpf(step)
    for j in range(1, 80):
        for x in (lam0 - j*st, lam0 + j*st):
            fx = f(x)
            if fx*f0 <= 0:
                lam = mp.findroot(f, (lam0, x), solver='illinois', tol=mp.mpf(10)**(-(DPS-3)), verify=False)
                if abs(f(lam)) < mp.mpf(10)**(-(DPS*2)//3):
                    return lam
                raise ValueError('sign change near lam = %s is a pole, not a root' % mp.nstr(lam, 8))
    raise ValueError('no sign change within %s of %s' % (mp.nstr(80*st, 4), mp.nstr(lam0, 8)))

def eval3(cf, h):
    """Value, first and second derivative of the series sum cf[k] h^k."""
    v = d1 = d2 = mp.mpf(0)
    for k in range(len(cf)-1, -1, -1):
        v = v*h + cf[k]
    for k in range(len(cf)-1, 0, -1):
        d1 = d1*h + k*cf[k]
    for k in range(len(cf)-1, 1, -1):
        d2 = d2*h + k*(k-1)*cf[k]
    return v, d1, d2

def gauge_left(nodes, a, rm=None):
    """Relative distance of the left solution at lam = 1 from r f'(r)/f'(0) at rm (value and slope)."""
    rm = RM if rm is None else rm
    vL, vpL = left_mode(nodes, mp.mpf(1), N, rm)
    r0, cf, kind = nodes[-1]
    f, fp, fpp = eval3(cf, rm - r0)
    vg = rm*fp/a; vpg = (fp + rm*fpp)/a
    return max(abs(vL - vg)/abs(vg), abs(vpL - vpg)/abs(vpg))

def winding(nodes, g, re0, re1, im1, m, n):
    pts = []
    for i in range(m): pts.append(mp.mpc(re0 + (re1-re0)*i/m, -im1))
    for i in range(m): pts.append(mp.mpc(re1, -im1 + 2*im1*i/m))
    for i in range(m): pts.append(mp.mpc(re1 - (re1-re0)*i/m, im1))
    for i in range(m): pts.append(mp.mpc(re0, im1 - 2*im1*i/m))
    vals = [wronskian(nodes, g, z, n, poles_out=True) for z in pts]
    tot = mp.mpf(0)
    for i in range(len(vals)):
        dphi = mp.arg(vals[(i+1) % len(vals)]/vals[i])
        tot += dphi
    return tot/(2*mp.pi), max(abs(mp.arg(vals[(i+1) % len(vals)]/vals[i])) for i in range(len(vals)))

# ---- explicit solution and published seeds ----
def f0_exact():
    """f_0 = 2 arctan(r/sqrt(d-2)): f'(0), f'(1), f(1), g2 = f''(1)/2."""
    s = mp.sqrt(D - 2)
    return {'a': 2/s, 'b': 2*s/(D - 1), 'c': 2*mp.atan(1/s), 'g2': -2*s/(s*s + 1)**2}

# f_1 data of [BBM17] Tables 1-2 as quoted in matter/SIGMA.md section 4 (D = d + 1): d -> (f'(0), f'(1), lam_1)
PUBLISHED = {3: ('21.757413', '-0.305664', '6.333625'), 4: ('10.9953', '-0.10654', '3.99883'),
             5: ('7.82119', '0', '3'), 6: ('6.71508', '0.059052', '2.42624')}

def seed_f1(d):
    """Rough (a, b, lam) for f_1 at real d in [3, 6] by cubic interpolation through the published rows."""
    xs = [mp.mpf(k) for k in sorted(PUBLISHED)]
    out = []
    for col in range(3):
        ys = [mp.mpf(PUBLISHED[k][col]) for k in sorted(PUBLISHED)]
        out.append(mp.polyval(lagrange(xs, ys), d))
    return out

def lagrange(xs, ys):
    # coefficients (highest first) of the interpolating polynomial, for mp.polyval
    n = len(xs); coef = [mp.mpf(0)]*n
    for i in range(n):
        num = [mp.mpf(1)]; den = mp.mpf(1)
        for j in range(n):
            if j == i: continue
            num = [a - xs[j]*b for a, b in zip(num + [0], [0] + num)]
            den *= xs[i] - xs[j]
        for k in range(n): coef[k] += ys[i]*num[k]/den
    return coef

def solve_unknowns(a0, *u0):
    """Newton for (a, b) (d not resonant) or (a, c, g2) (resonant); returns dict with a, b, c, g2."""
    if resonance_index() is None:
        a, b = solve_profile(a0, *u0)
        c = b_to_c(b)
        g, _ = cone_series(c, -b, N)
        return {'a': a, 'b': b, 'c': c, 'g2': g[2], 'u': (b,)}
    a, c, g2 = solve_profile(a0, *u0)
    return {'a': a, 'b': -c_to_g1(c), 'c': c, 'g2': g2, 'u': (c, g2)}

def run(label, start, lam0=None):
    t0 = time.time()
    sol = solve_unknowns(*start)
    a, u = sol['a'], sol['u']
    fL, fpL, nodes = left_path(a, N)
    g, solv, c, b = cone_from_unknowns(u, N)
    res = {'label': label, 'd': mp.nstr(D, 8), 'dps': DPS, 'N': N, 'rm': mp.nstr(RM, 5),
           'a': mp.nstr(a, DPS-5), 'b': mp.nstr(sol['b'], DPS-5), 'c': mp.nstr(sol['c'], DPS-5),
           'g2': mp.nstr(sol['g2'], DPS-5), 'nodes': len(nodes)}
    # the profile at a second matching point
    rm2 = mp.mpf('0.6')
    m2 = mismatch(a, *u, rm=rm2)
    res['mismatch_rm0.6'] = mp.nstr(max(abs(x) for x in m2), 3)
    if solv is not None: res['solvability'] = mp.nstr(abs(solv), 3)
    res['gauge_left'] = mp.nstr(gauge_left(nodes, a), 3)
    if resonance_index() is None:
        res['W(1)'] = mp.nstr(abs(wronskian(nodes, g, mp.mpf(1))), 5)
    if lam0 is not None:
        lam = find_lambda(nodes, g, lam0)
        res['lambda1'] = mp.nstr(mp.re(lam), DPS-5)
        res['lambda1_im'] = mp.nstr(mp.im(lam), 3)
    res['seconds'] = round(time.time() - t0, 1)
    return res, nodes, g

def f0_start():
    e = f0_exact()
    if resonance_index() is None:
        return (e['a']*mp.mpf('1.0001'), e['b']*mp.mpf('0.9999'))
    return (e['a']*mp.mpf('1.0001'), e['c']*mp.mpf('0.9999'), e['g2']*mp.mpf('1.01'))

def f1_start(seed=None):
    """Start for f_1 and lam_1 guess; seed = (a, b, lam) or, at the resonance, (a, c, g2, lam)."""
    global D, R_NL
    if seed is not None:
        return tuple(seed[:-1]), seed[-1]
    if resonance_index() is None:
        a, b, lam = seed_f1(D)
        return (a, b), lam
    # resonant: solve at d + 1e-4 (not resonant) and take (a, pi/2, g2) from it
    d_save = D
    D = d_save + mp.mpf('1e-4'); R_NL = -(D-1)*MUT/mp.mpf(2)
    a, b, lam = seed_f1(D)
    sol = solve_unknowns(a, b)
    lam = find_lambda(left_path(sol['a'], N)[2], cone_series(sol['c'], -sol['b'], N)[0], lam)
    D = d_save; R_NL = -(D-1)*MUT/mp.mpf(2)
    return (sol['a'], mp.pi/2, sol['g2']), mp.re(lam)

def check_d(d, dps, n, mutate=False, rm='0.5', seed=None, only=None, wind=False):
    """Solve f_0 (planted control) and f_1 with its lam_1 at dimension d. Returns (records, ok)."""
    configure(d, dps, n, mutate=mutate, rm=rm)
    recs = []
    ok = True
    tol = mp.mpf(10)**(-(DPS//2))
    n0 = g0 = n1 = g1 = None
    if only in (None, 'f0'):
        e = f0_exact()
        r0, n0, g0 = run('f0', f0_start())
        keys = ['a', 'b'] + (['c', 'g2'] if resonance_index() is not None else [])
        for k in keys:
            r0['|%s-exact|' % k] = mp.nstr(abs(mp.mpf(r0[k]) - e[k]), 3)
        good = all(abs(mp.mpf(r0[k]) - e[k]) < tol for k in keys)
        good &= mp.mpf(r0['gauge_left']) < tol
        if resonance_index() is None: good &= mp.mpf(r0['W(1)']) < tol
        r0['control_f0'] = bool(good); ok &= r0['control_f0']
        recs.append(r0)
        if not r0['control_f0']:
            return recs, False
    if only in (None, 'f1'):
        start, lam0 = f1_start(seed)
        r1, n1, g1 = run('f1', start, lam0)
        r1['control_gauge'] = bool(mp.mpf(r1['gauge_left']) < tol and
                                   (resonance_index() is not None or mp.mpf(r1['W(1)']) < tol))
        ok &= r1['control_gauge']
        recs.append(r1)
    if wind:
        for lab, nd, gg, expect in (('f0', n0, g0, 1), ('f1', n1, g1, 2)):
            if nd is None: continue
            w, mx = winding(nd, gg, mp.mpf('0.25'), mp.mpf(14), mp.mpf(7), 60, min(N, 90))
            rec = {'label': lab, 'd': mp.nstr(D, 8), 'winding_box_Re[0.25,14]_Im[-7,7]': mp.nstr(w, 6),
                   'max_dphase': mp.nstr(mx, 3), 'expected': expect}
            rec['control_count'] = bool(abs(w - expect) < mp.mpf('0.01') and mx < 1)
            ok &= rec['control_count']
            recs.append(rec)
    return recs, ok

def main(argv):
    opts = {k[2:].split('=')[0]: (k.split('=', 1)[1] if '=' in k else True) for k in argv if k.startswith('--')}
    args = [a for a in argv if not a.startswith('--')]
    dps = int(args[0]) if args else 50
    n = int(args[1]) if len(args) > 1 else 140
    seed = [mp.mpf(x) for x in opts['seed'].split(',')] if 'seed' in opts else None
    recs, ok = check_d(opts.get('d', '3'), dps, n, mutate=(opts.get('mutate') == 'coef'), rm=opts.get('rm', '0.5'),
                       seed=seed, only=opts.get('only'), wind='wind' in opts)
    for r in recs: print(json.dumps(r), flush=True)
    if not ok: print('a control FAILED (planted solution, gauge lam = 1 or mode count not recovered)')
    sys.exit(0 if ok else 1)

if __name__ == '__main__':
    main(sys.argv[1:])
