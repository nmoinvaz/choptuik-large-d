#!/usr/bin/env python3
"""review_shifts.py: an independent test of the shift action and of the dilation on F_k (#361, proof/A_all_modes_shifts_review.md).

Shares no code with shift_action.py. Exact Fractions, mpmath and numpy; float64 only, no np.longdouble.
Checks, each able to fail (exit 1):
  1 cover   the operator 2u d_u + w + d_tau is covariant under (S_{b,s} f)(u, tau) = p^w f(p^2 u, tau + s + ln p), p = 1/(1 + b e^tau):
            (2u d_u + w + d_tau) S f = p^(w+1) [(2u d_u + w + d_tau) f] at the shifted point; the derivatives of S f are taken from S f itself
            (mpmath diff), at 30 digits, for a test function f that solves nothing
  2 deriv   d/db S f and d/ds S f at 0 are -e^tau (2u f_u + w f + f_tau) and f_tau (central differences, 30 digits)
  3 norm    ||P_i Lambda_p y||^2 on [0, X'] = p^(2i + 1 - n) ||P_i y||^2 on [0, pX'] for (Lambda_p y)(x) = p y(px), exactly in Fractions, for
            Pi even (type S, first factor d) and Psi odd (type V, first factor d*), n = 5, 6, 7, i <= 4, p = 3/4, 5/4, 9/10
  4 jump    y with Pi = (x - x0)_+^m, Psi = 0: the F_k difference quotient ||(Lambda_p y - y)/(p - 1)||_(k) as p -> 1 grows like |p - 1|^(-1/2)
            when P_k y jumps (m = k) and stays bounded when m = k + 1: the fitted slopes of log quotient against log |p - 1| are -1/2 and 0
  5 domain  model of the outer boundary: the slowest outgoing characteristic dx/dtau = x - c(x), c = 1.0084 (the value of shift_action.py at D = 2002, a
            constant model), from X = 1.6. For p > 1 and s = 0 the point pX needs the data at tau0 + ln p beyond the determinacy boundary: the
            margin pX - X_det(ln p) is positive; the least s that makes it zero is printed
    review_shifts.py [--mutate=weight|bsign|exp|smooth|lnp|speed]
weight: Z of weight 1 in the covariance test; bsign: the b derivative with the wrong sign; exp: exponent 2i - n in the norm identity;
smooth: the "jump" case uses m = k + 1 (no loss, so the slope test must fail); lnp: time argument tau + s - ln p; speed: the boundary moves with speed x (pure transport), so the margin is 0 and the test must fail."""
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
mut = kw.get("mutate")
assert mut in (None, "weight", "bsign", "exp", "smooth", "lnp", "speed")
bad = 0


def report(name, ok, detail):
    global bad
    bad += not ok
    print(f"  [{'ok' if ok else 'FAIL'}] {name}: {detail}", flush=True)


mp.mp.dps = 30


def f_test(u, tau):
    return u**2 * mp.sin(tau) + mp.exp(u / 3) * mp.cos(2 * tau) + u * tau**2


def shifted(f, w, b, s, sgn_ln=1):
    def g(u, tau):
        p = 1 / (1 + b * mp.exp(tau))
        return p**w * f(p**2 * u, tau + s + sgn_ln * mp.log(p))
    return g


def op(g, w, u, tau):
    gu = mp.diff(g, (u, tau), (1, 0))
    gt = mp.diff(g, (u, tau), (0, 1))
    return 2 * u * gu + w * g(u, tau) + gt


def check_cover():
    w = 1
    wop = 2 if mut == "weight" else w
    b, s = mp.mpf("0.07"), mp.mpf("0.4")
    worst = mp.mpf(0)
    for (u, tau) in [(mp.mpf("0.3"), mp.mpf("-0.5")), (mp.mpf("0.9"), mp.mpf("0.2")), (mp.mpf("0.05"), mp.mpf("0.8"))]:
        g = shifted(f_test, w, b, s, -1 if mut == "lnp" else 1)
        p = 1 / (1 + b * mp.exp(tau))
        u1, t1 = p**2 * u, tau + s + mp.log(p)
        lhs = op(g, wop, u, tau)
        rhs = p ** (wop + 1) * op(f_test, w, u1, t1)
        worst = max(worst, abs(lhs - rhs))
    report("cover", worst < mp.mpf(10) ** -20, f"max |lhs - rhs| = {mp.nstr(worst, 3)} (< 1e-20)")


def check_deriv():
    w = 2
    u, tau = mp.mpf("0.4"), mp.mpf("0.3")
    h = mp.mpf(10) ** -10
    sg = -1 if mut == "bsign" else 1
    db = (shifted(f_test, w, h, 0)(u, tau) - shifted(f_test, w, -h, 0)(u, tau)) / (2 * h)
    ds = (shifted(f_test, w, 0, h)(u, tau) - shifted(f_test, w, 0, -h)(u, tau)) / (2 * h)
    fu = mp.diff(f_test, (u, tau), (1, 0))
    ft = mp.diff(f_test, (u, tau), (0, 1))
    db_f = -sg * mp.exp(tau) * (2 * u * fu + w * f_test(u, tau) + ft)
    err = max(abs(db - db_f), abs(ds - ft))
    report("deriv", err < mp.mpf(10) ** -15, f"max error {mp.nstr(err, 3)} (< 1e-15)")


def padd(a, b):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + v
    return {k: v for k, v in r.items() if v != 0}


def d_op(a):
    return {k - 1: k * v for k, v in a.items() if k != 0}


def dstar_op(a, n):
    return {k - 1: -(k + n) * v for k, v in a.items() if k + n != 0}


def level(a, i, n, typ):
    first_d = typ == "S"
    for j in range(i):
        use_d = first_d if j % 2 == 0 else not first_d
        a = d_op(a) if use_d else dstar_op(a, n)
    return a


def norm2(a, R, n):
    tot = Fr(0)
    for i, ci in a.items():
        for j, cj in a.items():
            e = i + j + n + 1
            tot += ci * cj * R**e / e
    return tot


def dilate(a, p):
    return {k: v * p ** (1 + k) for k, v in a.items()}


def check_norm():
    rng = np.random.default_rng(1)
    worst = Fr(0)
    for n in (5, 6, 7):
        for typ, ex in (("S", [0, 2, 4, 6, 8]), ("V", [1, 3, 5, 7, 9])):
            a = {e: Fr(int(rng.integers(-9, 10)), int(rng.integers(1, 6))) for e in ex}
            for i in range(5):
                for p in (Fr(3, 4), Fr(5, 4), Fr(9, 10)):
                    Xp = Fr(7, 10)
                    lhs = norm2(level(dilate(a, p), i, n, typ), Xp, n)
                    ex_p = 2 * i - n if mut == "exp" else 2 * i + 1 - n
                    rhs = p**ex_p * norm2(level(a, i, n, typ), p * Xp, n)
                    if rhs != 0:
                        worst = max(worst, abs(lhs - rhs) / abs(rhs))
    report("norm", worst == 0, f"max relative difference {float(worst):.2e} (exact, must be 0)")


def jump_slope(k, m, n=5, x0=0.6, X=1.6):
    """slope of log of the level-k part of ||(Lambda_p y - y)/(p-1)||_(k) (lower levels are bounded either way) against log |1-p| for Pi = (x - x0)_+^m, Psi = 0, p = 1 - 2^-j"""
    xs, ws = np.polynomial.legendre.leggauss(60)

    def levels(c, a, x):
        out = [c * (x - a) ** m]
        d1 = c * m * (x - a) ** (m - 1)
        out.append(d1)
        if k >= 2:
            d2 = c * m * (m - 1) * (x - a) ** (m - 2) if m >= 2 else 0 * x
            out.append(-(d2 + n / x * d1))
        return out

    ls, qs = [], []
    for j in range(22, 31):
        p = 1 - 2.0**-j
        a1 = x0 / p
        total = 0.0
        for lo, hi in ((x0, a1), (a1, X)):
            x = 0.5 * (hi - lo) * xs + 0.5 * (hi + lo)
            w = 0.5 * (hi - lo) * ws * x**n
            Lp = levels(1.0, x0, x)
            if lo >= a1:
                Lq = levels(p ** (m + 1), a1, x)
            else:
                Lq = [0 * x for _ in range(k + 1)]
            for i in (k,):
                total += float(np.sum(w * ((Lq[i] - Lp[i]) / (p - 1)) ** 2))
        ls.append(np.log(1 - p))
        qs.append(0.5 * np.log(total))
    return np.polyfit(ls, qs, 1)[0]


def check_jump():
    for k in (1, 2):
        m_jump = k + 1 if mut == "smooth" else k
        s_jump = jump_slope(k, m_jump)
        s_smooth = jump_slope(k, k + 1)
        ok = abs(s_jump + 0.5) < 0.08 and abs(s_smooth) < 0.08
        report(f"jump k={k}", ok, f"slope with P_k jumping (m={m_jump}) {s_jump:.3f} (want -0.5), with m={k + 1} {s_smooth:.3f} (want 0)")


def xdet(X, dt, c=1.0084, steps=2000):
    x, h = X, dt / steps
    sp = (lambda x: x) if mut == "speed" else (lambda x: x - c)
    for _ in range(steps):
        k1 = sp(x); k2 = sp(x + h / 2 * k1); k3 = sp(x + h / 2 * k2); k4 = sp(x + h * k3)
        x += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return x


def check_domain():
    X = 1.6
    ok, txt = True, []
    for p in (1.01, 1.03):
        margin = p * X - xdet(X, np.log(p))
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            if p * X - xdet(X, mid + np.log(p)) > 0: lo = mid
            else: hi = mid
        ok &= margin > 1e-6
        txt.append(f"p={p}: margin at s=0 {margin:.3e}, least s {hi:.4f}")
    report("domain", ok, "; ".join(txt))


print(f"review_shifts.py mutate={mut}")
check_cover()
check_deriv()
check_norm()
check_jump()
check_domain()
print("FAIL" if bad else "ok")
sys.exit(1 if bad else 0)
