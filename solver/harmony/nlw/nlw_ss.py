"""Unstable modes of the explicit self-similar blowup of the focusing cubic wave equation u_tt - Lap u = u^3 in
d >= 5 space dimensions, by the winding number of a Frobenius connection function (mpmath).

Background [GS21]: u = (T-t)^(-1) U(rho), rho = |x|/(T-t), U = 2 sqrt(2 (d-1)(d-4)) / (d-4 + 3 rho^2).
Perturbation psi = U + e^(lam tau) f(rho) Y_l, tau = -log(T-t), gives the radial equation ([GS21] (4.1), general d)
  (1-rho^2) f'' + ((d-1)/rho - 2 (lam+2) rho) f' - ((lam+1)(lam+2) + l(l+d-2)/rho^2 - kappa*3U^2) f = 0,
with kappa = 1. An eigenvalue is a lam with Re lam >= 0 for which the solution f ~ rho^l at 0 is smooth at rho = 1.
The change of variable rho^2 = c x/(a-x), c = (d-4)/3, a = (d-1)/3, f = x^(l/2) (a-x)^((lam+1)/2) y(x) gives a Heun
equation with finite singular points 0, 1, a (the paper's (4.11) at d = 7, checked to the symbol by sympy):
  y'' + q1 y' + q0 y = 0,  q1 = (d+2l)/(2x) + (2 lam+5-d)/(2(x-1)) + 1/(2(x-a)),
  q0 = (N1 x + N0) / (12 x (x-1)(x-a)) + 6 (kappa-1) / (x (1-x)),   N1 = 3 (l+lam+7)(l+lam-3),
  N0 = -d((l+lam)^2 + 6(l+lam) - 19) - 2l^2 + 2 l lam + 6l + 4 lam^2 + 12 lam - 16.
The potential adds 6 kappa/(x(1-x)) to q0 for every d. polys() returns P = x(x-1)(x-a), P q1 and P q0.
The exponents at x = 1 are 0 and s = (d-3)/2 - lam. E(lam) = W(y_0, y_1) at x_m, where y_0 is the Frobenius solution at
x = 0 (y_0(0) = 1) and y_1 the exponent-0 solution at x = 1 divided by Gamma(1-s), which is entire in lam: its zeros are
the eigenvalues, with no resonance trouble. At a resonant lam (s = 1, 2, ...; lam = (d-3)/2 - m) the exponent-0 series
has a log term unless its numerator yh_s vanishes. With a log, y_1 tends to a multiple of the exponent-s solution and
E = 0 exactly when f_0 is proportional to it. Without a log every solution is smooth, y_1 tends to 0 and E = 0 whatever
f_0 is. Both are eigenvalues. count(l, box) is the winding of E on the box boundary; resonances are only classified.

Controls (planted truth, exact in every d, checked here at a given d): l = 0, lam = 1 with f = (rho U)' (time
translation); l = 1, lam = 1 with f = U' (space translation); l = 1, lam = 0 with f = (1-rho^2) U' - rho U (Lorentz
boost); at d = 7 also l = 0, lam = 3 with f = U^2 [GS21, Props. 4.1 and 4.2]. --mutate=coef sets kappa = 1.01 and
--mutate=sign sets kappa = -1; each must break the controls and change the count.

[GS21] I. Glogic, B. Schorkhuber, Co-dimension one stable blowup for the supercritical cubic wave equation,
       Adv. Math. 390 (2021) 107930, arXiv:1810.07681.
Usage: nlw_ss.py CMD ...; see --help.
"""
import sys, json, time, argparse
import mpmath as mp


def polys(d, ell, lam, kappa=1):
    """Coefficients (low to high) of P, P*Q, P*R of the Heun form in x."""
    a = (d - 1) / mp.mpf(3)
    s = ell + lam
    N1 = 3 * (s + 7) * (s - 3)
    N0 = -d * (s * s + 6 * s - 19) - 2 * ell**2 + 2 * ell * lam + 6 * ell + 4 * lam**2 + 12 * lam - 16
    e1 = (d + 2 * ell) / mp.mpf(2); e2 = (2 * lam + 5 - d) / mp.mpf(2); e3 = mp.mpf(1) / 2
    P = [mp.mpf(0), a, -(1 + a), mp.mpf(1)]
    Q = [e1 * a, -e1 * (1 + a) - e2 * a - e3, e1 + e2 + e3, 0]
    # kappa scales the potential 3U^2; it adds (kappa-1)*6/(x(1-x)) to R, i.e. -6(kappa-1)(x-a) to P*R
    R = [N0 / 12 + 6 * (kappa - 1) * a, N1 / 12 - 6 * (kappa - 1), 0, 0]
    return P, Q, R


def local(poly, x0, sign):
    """q(t) with q(t) = poly(x0 + sign*t)."""
    out = [mp.mpf(0)] * len(poly)
    for i, ci in enumerate(poly):
        for j in range(i + 1):
            out[j] += ci * mp.binomial(i, j) * mp.mpf(x0)**(i - j) * sign**j
    return out


def frob(Pl, Ql, Rl, N, unit):
    """Exponent-0 series at a regular singular point t = 0 of Pl y'' + Ql y' + Rl y = 0 (Pl[0] = 0).
    Division free: yh_{k+1} = -A_k yh_k - B_k k P1 (k-s) yh_{k-1}, y_n = yh_n / (n! P1^n (1-s)_n).
    unit: y_0 = 1; otherwise y is divided by Gamma(1-s) (entire in s). Returns (y list, yh list, s)."""
    P1, P2, P3 = Pl[1], Pl[2], Pl[3]
    Q0, Q1, Q2 = Ql[0], Ql[1], Ql[2]
    R0, R1 = Rl[0], Rl[1]
    s = 1 - Q0 / P1
    yh = [mp.mpc(1)] + [mp.mpc(0)] * (N - 1)
    for k in range(N - 1):
        A = P2 * k * (k - 1) + Q1 * k + R0
        v = -A * yh[k]
        if k >= 1:
            B = P3 * (k - 1) * (k - 2) + Q2 * (k - 1) + R1
            v -= B * k * P1 * (k - s) * yh[k - 1]
        yh[k + 1] = v
    y = []
    fac = mp.mpf(1)                      # n! P1^n
    scale = mp.gamma(1 - s) if unit else 1
    for n in range(N):
        if n > 0:
            fac *= n * P1
        y.append(yh[n] * mp.rgamma(n + 1 - s) * scale / fac)
    return y, yh, s


def horner(c, h):
    v = mp.mpc(0); dv = mp.mpc(0)
    for k in range(len(c) - 1, -1, -1):
        v = v * h + c[k]
    for k in range(len(c) - 1, 0, -1):
        dv = dv * h + k * c[k]
    return v, dv


class Prob:
    def __init__(self, d, ell, kappa=1, N=260, xm=None):
        self.d = mp.mpf(d); self.ell = ell; self.kappa = mp.mpf(kappa); self.N = N
        a = (self.d - 1) / 3
        r1 = min(mp.mpf(1), a - 1)       # radius of the series at x = 1
        self.xm = mp.mpf(xm) if xm is not None else 1 / (1 + r1)   # equal convergence ratios of the two series

    def parts(self, lam):
        d, ell = self.d, self.ell
        P, Q, R = polys(d, ell, lam, self.kappa)
        y0, _, _ = frob(local(P, 0, 1), local(Q, 0, 1), local(R, 0, 1), self.N, True)
        P1 = local(P, 1, -1); Q1 = [-q for q in local(Q, 1, -1)]; R1 = local(R, 1, -1)
        P1[0] = mp.mpf(0)
        y1, yh1, s = frob(P1, Q1, R1, self.N, False)
        return y0, y1, yh1, s

    def E(self, lam, detail=False):
        lam = mp.mpmathify(lam)
        y0, y1, yh1, s = self.parts(lam)
        v0, dv0 = horner(y0, self.xm)
        v1, dv1 = horner(y1, 1 - self.xm); dv1 = -dv1
        e = v0 * dv1 - dv0 * v1
        if detail:
            return e, abs(v0 * dv1) + abs(dv0 * v1), yh1, s
        return e

    def lognum(self, lam):
        """Numerator yh_s of the log term at the resonant lam = (d-3)/2 - s (s integer >= 1), with its scale."""
        y0, y1, yh1, s = self.parts(lam)
        si = int(mp.nint(mp.re(s)))
        if si < 1 or si >= self.N - 1:
            return None
        P, Q, R = polys(self.d, self.ell, lam, self.kappa)
        P1 = local(P, 1, -1); Q1 = [-q for q in local(Q, 1, -1)]; R1 = local(R, 1, -1)
        k = si - 1
        A = P1[2] * k * (k - 1) + Q1[1] * k + R1[0]
        B = P1[3] * (k - 1) * (k - 2) + Q1[2] * (k - 1) + R1[1]
        t1 = abs(A * yh1[k])
        t2 = abs(B * k * P1[1] * (k - s) * yh1[k - 1]) if k >= 1 else mp.mpf(0)
        return abs(yh1[si]), t1 + t2, si


def resonances(d, re0, re1):
    """Resonant lam = (d-3)/2 - m, m = 1, 2, ..., with re0 < lam < re1."""
    out = []; m = 1
    while True:
        lam = (mp.mpf(d) - 3) / 2 - m
        if lam <= re0:
            break
        if lam < re1:
            out.append((m, lam))
        m += 1
    return out


def winding(f, h, re0, re1, im0, im1, maxdepth=14, tol=mp.mpf('0.6'), real_coeff=True):
    """Winding number of f on the rectangle [re0, re1] x [im0, im1], counterclockwise. Each side is sampled with
    spacing h (E turns by up to 2.5 rad per unit of Im lam, so h = 0.2 keeps true steps below 1 rad); a step above
    tol is bisected. real_coeff: f(conj z) = conj f(z), so lower-half-plane values are mirrored.
    Returns (winding, largest phase step, evaluations)."""
    corners = [mp.mpc(re0, im0), mp.mpc(re1, im0), mp.mpc(re1, im1), mp.mpc(re0, im1)]
    cache = {}; calls = [0]

    def val(z):
        if real_coeff and z.imag < 0:
            return mp.conj(val(mp.conj(z)))
        key = (mp.nstr(z.real, 25), mp.nstr(z.imag, 25))
        if key not in cache:
            cache[key] = f(z); calls[0] += 1
        return cache[key]

    tot = [mp.mpf(0)]; mx = [mp.mpf(0)]

    def seg(z0, z1, v0, v1, depth):
        dphi = mp.arg(v1 / v0)
        if abs(dphi) > tol and depth < maxdepth:
            zm = (z0 + z1) / 2; vm = val(zm)
            seg(z0, zm, v0, vm, depth + 1); seg(zm, z1, vm, v1, depth + 1)
        else:
            tot[0] += dphi; mx[0] = max(mx[0], abs(dphi))
            if abs(dphi) > tol:
                mx[0] = mp.inf

    for i in range(4):
        za, zb = corners[i], corners[(i + 1) % 4]
        n = max(4, int(mp.ceil(abs(zb - za) / h)))
        for j in range(n):
            z0 = za + (zb - za) * j / n
            z1 = za + (zb - za) * (j + 1) / n
            seg(z0, z1, val(z0), val(z1), 0)
    return tot[0] / (2 * mp.pi), mx[0], calls[0]


def zero_test(pr, lam, h='0.05'):
    """|E(lam)| over the larger of |E(lam +- h)|: about 1e-dps at a zero, order 1 elsewhere."""
    h = mp.mpf(h)
    return abs(pr.E(lam)) / max(abs(pr.E(lam + h)), abs(pr.E(lam - h)))


def count(pr, re0, re1, im1, h='0.2'):
    """Number of eigenvalues of Prob pr (l fixed) in re0 < Re lam < re1, |Im lam| < im1, with multiplicity.
    The winding is computed at spacing h and at 0.7 h; they must agree (sampling control)."""
    h = mp.mpf(h)
    w, mx, calls = winding(lambda z: pr.E(z), h, re0, re1, -im1, im1)
    w2, mx2, calls2 = winding(lambda z: pr.E(z), h * mp.mpf('0.7'), re0, re1, -im1, im1)
    wi = int(mp.nint(w)); wi2 = int(mp.nint(w2))
    res = {'winding': mp.nstr(w, 8), 'winding_fine': mp.nstr(w2, 8), 'count': wi, 'h': mp.nstr(h, 3),
           'max_phase_step': mp.nstr(max(mx, mx2), 3), 'evals': calls + calls2, 'resonances': []}
    for m, lam in resonances(pr.d, re0, re1):
        ln = pr.lognum(lam)
        if ln is None:
            continue
        num, scale, si = ln
        res['resonances'].append({'lam': mp.nstr(lam, 6), 's': si,
                                  'no_log_term': bool(num <= scale * mp.mpf(10)**(-(mp.mp.dps - 10))),
                                  'E_zero': bool(zero_test(pr, lam) < mp.mpf(10)**(-(mp.mp.dps - 12)))})
    res['ok'] = bool(abs(w - wi) < mp.mpf('1e-6') and abs(w2 - wi2) < mp.mpf('1e-6') and wi == wi2
                     and max(mx, mx2) < 1)
    return res


# ---- exact modes (planted truth) ----
def U_of(d, rho):
    return 2 * mp.sqrt(2 * (d - 1) * (d - 4)) / (d - 4 + 3 * rho**2)


def exact_mode(d, ell, lam):
    """Closed-form eigenfunction f(rho) for the symmetry modes (and U^2 at d = 7, lam = 3), else None."""
    d = mp.mpf(d)
    if ell == 0 and lam == 1:
        return lambda r: mp.diff(lambda q: q * U_of(d, q), r)
    if ell == 1 and lam == 1:
        return lambda r: mp.diff(lambda q: U_of(d, q), r)
    if ell == 1 and lam == 0:
        return lambda r: (1 - r**2) * mp.diff(lambda q: U_of(d, q), r) - r * U_of(d, r)
    if ell == 0 and lam == 3 and d == 7:
        return lambda r: U_of(d, r)**2
    return None


def eigenfunction_mismatch(pr, lam, rhos=('0.2', '0.5', '0.8', '0.95')):
    """Relative max difference of f_0(rho) (Frobenius, normalised at rho = 0.5) and the closed form."""
    fx = exact_mode(pr.d, pr.ell, lam)
    if fx is None:
        return None
    d, ell = pr.d, pr.ell
    y0, _, _, _ = pr.parts(mp.mpmathify(lam))
    a = (d - 1) / 3; c = (d - 4) / 3

    def f0(r):
        x = a * r**2 / (c + r**2)           # inverse of rho^2 = c x/(a-x)
        v, _ = horner(y0, x)
        return x**(mp.mpf(ell) / 2) * (a - x)**((lam + 1) / mp.mpf(2)) * v
    r0 = mp.mpf('0.5'); k = fx(r0) / f0(r0)
    return max(abs(f0(mp.mpf(r)) * k / fx(mp.mpf(r)) - 1) for r in rhos)


def newton_real(pr, lam0, digits=None):
    """Real root of E near lam0 by the secant method on E / S0, S0 = |v0 dv1| + |dv0 v1| at lam0 (a constant: the
    ratio E / S(lam) saturates at +-1 away from the root). Accepts when E / S(root) is below 10^-digits
    (default dps - 20)."""
    digits = digits or (mp.mp.dps - 20)
    x0 = mp.mpf(lam0)
    S0 = pr.E(x0, detail=True)[1]
    if S0 == 0:
        S0 = mp.mpf(1)
    r = mp.findroot(lambda z: mp.re(pr.E(z)) / S0, (x0, x0 + mp.mpf('1e-4')), solver='secant',
                    tol=mp.mpf(10)**(-2 * (digits + 5)), maxsteps=200, verify=False)
    r = mp.re(r)
    e, sc, _, _ = pr.E(r, detail=True)
    if sc != 0 and abs(e) / sc > mp.mpf(10)**(-digits):
        raise RuntimeError('root not converged: E/S = %s' % mp.nstr(abs(e) / sc, 3))
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('cmd', choices=['count', 'root', 'modes', 'scan'])
    ap.add_argument('--d', default='7'); ap.add_argument('--ell', type=int, default=0)
    ap.add_argument('--dps', type=int, default=40); ap.add_argument('--N', type=int, default=260)
    ap.add_argument('--re0', default='0.02'); ap.add_argument('--re1', default='20'); ap.add_argument('--im', default='20')
    ap.add_argument('--h', default='0.2')
    ap.add_argument('--guess', default='3'); ap.add_argument('--lam', default='1')
    ap.add_argument('--mutate', default='', help='coef: potential x 1.01; sign: potential x -1')
    a = ap.parse_args()
    mp.mp.dps = a.dps
    kappa = {'': 1, 'coef': mp.mpf('1.01'), 'sign': -1}[a.mutate.replace('--mutate=', '')]
    pr = Prob(mp.mpf(a.d), a.ell, kappa, a.N)
    t0 = time.time()
    if a.cmd == 'count':
        r = count(pr, mp.mpf(a.re0), mp.mpf(a.re1), mp.mpf(a.im), a.h)
        r.update(d=a.d, ell=a.ell, re0=a.re0, re1=a.re1, im=a.im, dps=a.dps, N=a.N, mutate=a.mutate)
    elif a.cmd == 'root':
        lam = newton_real(pr, a.guess)
        r = {'d': a.d, 'ell': a.ell, 'lam': mp.nstr(lam, a.dps - 6), 'dps': a.dps, 'N': a.N, 'mutate': a.mutate}
    elif a.cmd == 'modes':
        lam = mp.mpf(a.lam)
        r = {'d': a.d, 'ell': a.ell, 'lam': a.lam, 'E_zero_test': mp.nstr(zero_test(pr, lam), 4)}
        mm = eigenfunction_mismatch(pr, lam)
        r['eigfun_mismatch'] = None if mm is None else mp.nstr(mm, 4)
        tol = mp.mpf(10)**(-(a.dps - 10))
        r['pass'] = bool(zero_test(pr, lam) < tol and (mm is None or mm < tol))
    r['seconds'] = round(time.time() - t0, 1)
    print(json.dumps(r))
    if a.cmd == 'modes' and not r['pass']:
        sys.exit(1)


if __name__ == '__main__':
    main()
