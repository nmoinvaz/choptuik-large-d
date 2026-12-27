#!/usr/bin/env python3
"""winding_equations.py [--D=10] [--J=8] [--mutate=kappa|wave|compat|tau|eta]: the equations of the echoing solutions with phi = kappa tau + (a part
periodic in tau), checked against the echo-free ones (notes/WINDING_MODES.md section 1).

Fields p, m, c, eta of (tau, x), tau = -ln(-t), x = r/(-t), phi_hat = phi / sqrt(2n), n = D - 2, p = (x/c)(phi_tau + (x+c) phi_x), m = -(x/c)(phi_tau + (x-c) phi_x),
eta = (n-1)(a^2 - 1):
    x(x-c) p_x + x p_tau = c(eta p - p + (n/2)(p+m)),  x(x+c) m_x + x m_tau = c(m - eta m - (n/2)(p+m)),  x c_x = c eta,  x eta_x = (n-1+eta)(p^2+m^2-eta).
Symbolic (sympy): S1 the wave equation and d_x phi_tau = d_tau phi_x give the first two; S2 they are the equations of proof/A_all.md 1
(xi L y and xi L sigma, L = x d_x + d_tau, y = p - m, sigma = sqrt(n)(p+m)); S3 with p_tau = m_tau = 0 and eta = q they are `no_echo.rhs`; S4 d_x phi_tau = 0 there.
Series (floats, harmonics e^(i mu theta), d_tau = i mu omega): a forward solve from the center's data D_0(theta) and omega, with phi_hat_tau's mean over theta read at every order.
  N1 omega = 0 and D_(0,0) = sqrt(2) r_1 at D = 10 reproduces `no_echo.center` (c, E, O), and the mean of phi_hat_tau is r_1/sqrt(2n) at every order.
  N2 the first solution's center data with omega: odd harmonics of y and sigma and even ones of c and eta stay so; adding D_(0,0) = d gives all harmonics, and the mean of phi_hat_tau is d/(2 sqrt(n)).
  N3 a stored echoing state at D = 1000 (solver/inner_conv/conv.py, solved here in about a second) solves the two series equations of S2 at every order and harmonic it keeps.
Controls, exit 1: kappa (a constant kappa in phi_t of the wave equation), wave (drops the -(n-1) g term), compat (flips the sign of the mixed derivative), tau (the sign of
i mu omega in the series), eta (n in place of n-1 in the radial equation of eta). Needs numpy, sympy and python-flint; no long double."""
import math
import os
import sys

import numpy as np
import sympy as sp
from flint import arb

HERE = os.path.dirname(os.path.abspath(__file__)); kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); mut = kw.get("mutate")
ARGS = sys.argv[:]; sys.argv = ARGS[:1]; sys.path[:0] = [HERE, os.path.join(HERE, "..", "inner_conv")]
import no_echo as ne   # noqa: E402
import conv            # noqa: E402

sys.argv = ARGS; bad = 0


def check(name, ok, note=""):
    global bad
    bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} {name}{(': ' + note) if note else ''}", flush=True)


def zero(e): return sp.simplify(sp.together(sp.expand(e))) == 0


def symbolic():
    tau, x, n, kap = sp.symbols("tau x n kappa", positive=True); p, m, c, eta = (sp.Function(s)(tau, x) for s in "pmce")
    P, M, C, E = sp.symbols("p m c eta")
    phix = (p + m) / (2 * x); phit = (c * (p - m) / x - (p + m)) / 2
    inv_p = x / c * (phit + (x + c) * phix); inv_m = -x / c * (phit + (x - c) * phix)
    check("S0 p and m invert phi_tau and phi_x", zero(inv_p - p) and zero(inv_m - m))
    k = kap if mut == "kappa" else 0
    g = x**(n - 1) * (p - m) / 2 + k * x**n / c; h = x**(n - 1) * c * (p + m) / 2
    wave = sp.diff(g, tau) + x * sp.diff(g, x) - (0 if mut == "wave" else (n - 1) * g) - sp.diff(h, x)
    compat = sp.diff(phit, x) - sp.diff(phix, tau) if mut != "compat" else sp.diff(phit, x) + sp.diff(phix, tau)
    # claimed first-order system, written for the functions of (tau, x)
    cx = c * eta / x; claim_px = (c * (eta * p - p + n / 2 * (p + m)) - x * sp.diff(p, tau)) / (x * (x - c)); claim_mx = (c * (m - eta * m - n / 2 * (p + m)) - x * sp.diff(m, tau)) / (x * (x + c))
    sub = lambda e: e.subs({sp.Derivative(c, x): cx, sp.Derivative(p, x): claim_px, sp.Derivative(m, x): claim_mx}).doit()
    check("S1 wave equation holds on the system", zero(sub(wave) / x**(n - 2)))
    check("S1 d_x phi_tau = d_tau phi_x holds on the system", zero(sub(compat)))
    # S2 the divergence form of proof/A_all.md 1 and notes/CONVERGENT_SERIES.md: xi L y and xi L sigma
    sq = sp.sqrt(n); yy = p - m; sg = sq * (p + m)
    L = lambda f: sp.diff(f, tau) + x * sub(sp.diff(f, x))
    xi = x / sq
    ra = sp.simplify(sub(xi * L(yy) - (c * sg + c / n * (x * sub(sp.diff(sg, x)) + (eta - 1) * sg))))
    rb = sp.simplify(sub(xi * L(sg) - c * (x * sub(sp.diff(yy, x)) + (eta - 1) * yy)))
    check("S2 xi L y = c sigma + (c/n)(xi sigma_xi + (eta-1) sigma)", ra == 0); check("S2 xi L sigma = c(xi y_xi + (eta-1) y)", rb == 0)
    # S3 the static case: no tau dependence, eta = q
    q = ((x - C) * P**2 + (x + C) * M**2) / x; static = [e.subs(E, q) for e in (C * E / x, C * (E * P - P + n / 2 * (P + M)) / (x * (x - C)), C * (M - E * M - n / 2 * (P + M)) / (x * (x + C)))]
    rhs = ne.rhs(x, [C, P, M], n); check("S3 static, eta = q: the equations of no_echo.rhs", all(zero(a - b) for a, b in zip(static, [rhs[0], rhs[1], rhs[2]])))
    dq = sum(sp.diff(q, v) * d for v, d in ((C, static[0]), (P, static[1]), (M, static[2]))) + sp.diff(q, x)
    radial = (n - (0 if mut == "eta" else 1) + q) * (P**2 + M**2 - q) - x * dq
    check("S3 static: x q_x = (n-1+q)(p^2+m^2-q), the radial equation of eta", zero(radial))
    ft = (C * (P - M) / x - (P + M)) / 2
    check("S4 static: d_x phi_tau = 0 (phi_tau is the constant kappa)", zero(sum(sp.diff(ft, v) * d for v, d in ((C, static[0]), (P, static[1]), (M, static[2]))) + sp.diff(ft, x)))


def conv2(A, B):
    """theta-convolution of two harmonic vectors of the same odd length 2L + 1, cut back"""
    L = (len(A) - 1) // 2; return np.convolve(A, B)[L:3 * L + 1]


def coef(A, B, k, lo=0, hi=None):
    """order k of the product of two series in u whose entries are harmonic vectors: sum over l of A_l * B_(k-l)"""
    return sum((conv2(A[l], B[k - l]) for l in range(lo, (k if hi is None else hi) + 1)), np.zeros(A.shape[1], complex))


def radial(D, S, c, et, cet, m_, n, e):
    """eta_m, c_m and (c eta)_m from y and sigma: 2 u eta_u = (n-1+eta)(P-eta), 2 u c_u = c eta, with P = (y^2 + sigma^2/n)/2"""
    nn = n - (0 if mut == "eta" else 1); P = lambda l: 0.5 * (coef(D, D, l - 1) + (e * coef(S, S, l - 2) if l >= 2 else 0))
    PP = np.zeros_like(D)
    for l in range(1, m_): PP[l] = P(l) - et[l]
    et[m_] = (nn * P(m_) + coef(et, PP, m_, 1, m_ - 1)) / (2 * m_ + nn); c[m_] = coef(et, c, m_, 1, m_) / (2 * m_); cet[m_] = 2 * m_ * c[m_]


def forward(n, D0, omega, J, L):
    """the formal series y = xi sum D_j u^j, sigma = xi^2 sum S_j u^j, c, eta in u = xi^2 from D_0 (a harmonic vector, index L + mu) and omega, by equations A and B of
    the note: (2k+1+i mu omega) D_k = (c S)_k + (1/n)((c ((2j+1) S_j))_k + (c eta S)_k) and (2k+2+i mu omega) S_k = (c (2j D_j))_(k+1) + (c eta D)_(k+1)"""
    e = 1 / n; Z = lambda: np.zeros((J + 2, 2 * L + 1), complex); D, S, c, et, cet = Z(), Z(), Z(), Z(), Z(); D[0] = D0; c[0, L] = 1
    w = (-1 if mut == "tau" else 1) * 1j * np.arange(-L, L + 1) * omega
    for k in range(J + 1):
        rest = coef(c, S, k, 1, k) + e * (sum((conv2(c[l], (2 * (k - l) + 1) * S[k - l]) for l in range(1, k + 1)), 0) + sum((conv2(cet[l], S[k - l]) for l in range(1, k + 1)), 0))
        S[k] = ((2 * k + 1 + w) * D[k] - rest) / (1 + e * (2 * k + 1))
        if k < J:
            radial(D, S, c, et, cet, k + 1, n, e); rb = sum((conv2(c[l], 2 * (k + 1 - l) * D[k + 1 - l]) for l in range(1, k + 1)), 0) + sum((conv2(cet[l], D[k + 1 - l]) for l in range(1, k + 2)), 0)
            D[k + 1] = ((2 * k + 2 + w) * S[k] - rb) / (2 * (k + 1))
    return D[:J + 1], S[:J + 1], c[:J + 1], et[:J + 1]


def phit_mean(D, S, c, n, L):
    """mu = 0 part of 2 sqrt(n) phi_hat_tau = c Y - u S~ at every order j, with Y = sum D_j u^j and sigma = u sum S_j u^j; and, for each order, the size of the terms it adds up"""
    J = len(D) - 1; out, size = [], []
    for j in range(J + 1):
        v = coef(c, D, j) - (S[j - 1] if j else 0); out.append(v[L]); size.append(max(np.abs(coef(c, D, j)).max(), np.abs(S[j - 1]).max() if j else 0))
    return np.array(out) / (2 * math.sqrt(n)), np.array(size) / (2 * math.sqrt(n))


def series_checks(Dn, J, L):
    n = Dn - 2; r = ne.roots(n, 60, 2)[1]; rf = float(r); odd0 = np.zeros(2 * L + 1, complex); odd0[L] = math.sqrt(2) * rf
    D, S, c, et = forward(n, odd0, 0.0, J, L); cc, E, O = ne.center(n, arb(rf), J + 2)
    gc = np.array([float(cc[j]) * n**j for j in range(J + 1)]); gE = np.array([float(E[j + 1]) * 2 * math.sqrt(n) * n**(j + 1) for j in range(J)]); gO = np.array([float(O[j]) * 2 * n**(j + .5) for j in range(J + 1)])
    d1 = max(np.abs(c[:, L].real - gc).max() / np.abs(gc).max(), np.abs(S[:J, L].real - gE).max() / np.abs(gE).max(), np.abs(D[:, L].real - gO).max() / np.abs(gO).max())
    check(f"N1 omega = 0, D_00 = sqrt2 r_1 at D {Dn}: c, E, O agree with no_echo.center", d1 < 1e-9, f"r_1 = {rf:.12f}, largest relative difference {d1:.1e}")
    km, sz = phit_mean(D, S, c, n, L); rel = (np.abs(km[1:]) / sz[1:]).max(); check("N1 the mean of phi_hat_tau is r_1/sqrt(2n) at every order", abs(km[0] - rf / math.sqrt(2 * n)) < 1e-12 and rel < 1e-12, f"order 0 {km[0].real:.12f} against {rf / math.sqrt(2 * n):.12f}, higher orders over the size of their terms {rel:.1e}")
    # the echoing center's data (first solution: conv.ZEROS) with and without a zero harmonic
    M0, A, w0, H = conv.ZEROS["first"]; D0 = np.zeros(2 * L + 1, complex); D0[L + 1], D0[L - 1] = -1j * A, 1j * A
    for i, (b, cc_) in enumerate(H): mu = 2 * i + 3; D0[L + mu], D0[L - mu] = cc_ - 1j * b, cc_ + 1j * b
    om = w0 * conv.W0; D, S, c, et = forward(n, D0, om, J, L); par = lambda X, k: np.abs(X[:, (np.arange(2 * L + 1) - L) % 2 == k]).max()
    check("N2 kappa = 0: y and sigma keep odd harmonics, c and eta even ones", max(par(D, 0), par(S, 0), par(c, 1), par(et, 1)) < 1e-12 * max(par(D, 1), 1), f"wrong-parity part {max(par(D, 0), par(S, 0), par(c, 1), par(et, 1)):.1e}, right-parity {par(D, 1):.1e}")
    check("N2 kappa = 0: the mean of phi_hat_tau is 0 at every order", (lambda v: np.abs(v[0]).max() < 1e-12 * np.abs(v[1]).max())(phit_mean(D, S, c, n, L)))
    dl = 0.05; D1 = D0.copy(); D1[L] = dl; D, S, c, et = forward(n, D1, om, J, L); km, sz = phit_mean(D, S, c, n, L); rel = (np.abs(km[1:]) / sz[1:]).max()
    check("N2 D_00 = d: the mean of phi_hat_tau is d/(2 sqrt n) at every order", abs(km[0] - dl / (2 * math.sqrt(n))) < 1e-14 and rel < 1e-12, f"order 0 {km[0].real:.12f} against {dl / (2 * math.sqrt(n)):.12f}, higher orders over the size of their terms {rel:.1e}")
    mu = np.arange(-L, L + 1); ev, od = (mu % 2 == 0) & (mu != 0), mu % 2 != 0; o1 = (np.abs(D[1][ev]).max(), np.abs(c[1][od]).max(), np.abs(et[1][od]).max())
    print(f"     with d = {dl}: the wrong-parity parts are y_even {par(D, 0):.1e}, c_odd {par(c, 1):.1e}, eta_odd {par(et, 1):.1e}; at order 1 in u: y_even (mu != 0) {o1[0]:.1e}, c_odd {o1[1]:.1e}, eta_odd {o1[2]:.1e}", flush=True)
    check("N2 d != 0 needs the even harmonics of y and the odd ones of c, from the first order in u on", min(o1) > 1e-3)


def stored_state():
    s = conv.Conv(3, 30, 0.06); M, A, w, H = conv.ZEROS["first"]; x = s.newton(s.forward(A, w * conv.W0, H))[0]
    for M, J, e in ((7, 32, 0.0), (9, 34, 1 / 998)): t = conv.Conv(M, J, 0.05, e); x, r, st = t.newton(t.lift(s, x)); s = t
    return s, x, r


def stored_checks():
    s, x, r = stored_state(); D, w = s.unpack(x); s.res(x); S = s.S; J, L, n = s.J, s.L, round(1 / s.e); n = int(round(1 / s.e)); e = s.e
    sc = (s.rho ** np.arange(J + 1))[:, None]; D = D[:J + 1, :2 * L + 1] / sc; S = S[:J + 1, :2 * L + 1] / sc; mu = np.arange(-L, L + 1); wv = (-1 if mut == "tau" else 1) * 1j * mu * w
    # the state stores the coefficients times rho^j; c and eta come from y and sigma by the radial equations
    et = np.zeros_like(D); c = np.zeros_like(D); c[0, L] = 1; cet = np.zeros_like(D)
    for m_ in range(1, J + 1): radial(D, S, c, et, cet, m_, n, e)
    worst_a = worst_b = 0.0; keep = np.abs(mu) <= s.M - 2; scale = max(np.abs(D).max(), np.abs(S).max())
    for k in range(0, J - 1):
        a = (2 * k + 1 + wv) * D[k] - (coef(c, S, k) + e * (sum(conv2(c[l], (2 * (k - l) + 1) * S[k - l]) for l in range(0, k + 1)) + sum(conv2(cet[l], S[k - l]) for l in range(1, k + 1))))
        b = (2 * k + 2 + wv) * S[k] - (sum(conv2(c[l], 2 * (k + 1 - l) * D[k + 1 - l]) for l in range(0, k + 2)) + sum(conv2(cet[l], D[k + 1 - l]) for l in range(1, k + 2)))
        worst_a = max(worst_a, np.abs(a[keep]).max() / (np.abs(D[k]).max() + 1e-300)); worst_b = max(worst_b, np.abs(b[keep]).max() / (np.abs(S[k]).max() + 1e-300))
    check("N3 stored echoing state at D 1000 (M 9, J 34): equation A at every order", worst_a < 1e-8, f"largest residual over the size of the term {worst_a:.1e}; its own |R| {r:.0e}")
    check("N3 equation B (the one the center's Newton step closes)", worst_b < 1e-8, f"largest residual over the size of the term {worst_b:.1e}")
    mean, sz = phit_mean(D, S, c, n, L); rel = (np.abs(mean) / sz).max(); check("N3 kappa = 0: the mean of phi_hat_tau vanishes at every order", rel < 1e-10, f"largest over the size of its terms {rel:.1e}")


if __name__ == "__main__":
    Dn, J = int(kw.get("D", 10)), int(kw.get("J", 8)); symbolic(); series_checks(Dn, J, 8); stored_checks()
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
