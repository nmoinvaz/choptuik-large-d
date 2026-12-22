#!/usr/bin/env python3
"""Does Lemma B2's computation use the harmonic truncation? (P6_scope.md 9.3, item 2; #365)

Three parts.

  A. Pointwise in theta, no projection. The order-n part of the self-similar system has no theta-derivative, so at
     fixed theta it is the 4 x 4 system in (p, m, b, c) of solver/proof/fast_eigenvalues.py with c a free symbol.
     Checks: the n -> infinity limit of J/n on the slow manifold (b = 1, m = -p) has the eigenvalues
     c^2/(x (x^2 - c^2)), -1/x, 0, 0 for every value of c, complex or not, and does not depend on omega or on the
     theta-derivative symbols p_th, m_th.

  B. The M = 3 Galerkin model (odd harmonics |mu| <= 3 in p and m, even |nu| <= 4 in b and c, every binary product
     projected, as in C_selection.md section 1). The order-n Jacobian on the slow manifold is built from the model and
     its eigenvalues are compared with the lists of Lemma B2(M): lambda_u(gamma_i) for the 4 eigenvalues gamma_i of
     the Toeplitz matrix of c, -1/x five times, 0 nine times.

  C. What changes untruncated. Multiplication by c on the weighted space X_sigma has spectrum c(closed strip
     |Im theta| <= sigma), not [min c, max c]. For c - 1 = 0.1 cos 2 theta the spectral radius of c - 1 on X_sigma is
     0.1 cosh 2 sigma, from ||(c-1)^k||_sigma^(1/k).

   python3 b2_untruncated.py                    exit 0 when every check holds
   python3 b2_untruncated.py --mutate=theta_n   theta-derivative terms scaled by n (part A must fail)
   python3 b2_untruncated.py --mutate=sign      A = x^2 + x C in the p equation (part B must fail)
   python3 b2_untruncated.py --mutate=realline  claims the spectral radius is the real-line sup (part C must fail)
"""
import argparse
import sys

import numpy as np
import sympy as sp

ok = True


def check(name, cond, detail=""):
    global ok
    print(("ok   " if cond else "FAIL ") + name + (("  " + detail) if detail else ""))
    ok = ok and bool(cond)


def part_a(mutate):
    x, n, w = sp.symbols("x n omega", positive=True)
    p, m, b, c, pt, mt = sp.symbols("p m b c p_th m_th")
    G = (n - 1) * c * (b - 1)
    scale = n if mutate == "theta_n" else 1
    rhs = sp.Matrix([(-scale * w * x * pt + G * p - c * p + n * c * (p + m) / 2) / (x * (x - c)),
                     (-scale * w * x * mt - G * m + c * m - n * c * (p + m) / 2) / (x * (x + c)),
                     (b * (p**2 + m**2) - (n - 1) * b * (b - 1)) / x,
                     ((n - 1) * c * (b - 1)) / x])
    J = rhs.jacobian(sp.Matrix([p, m, b, c]))
    Jn = (J / n).subs({b: 1, m: -p}).applyfunc(lambda e: sp.limit(sp.simplify(e), n, sp.oo))
    lam_u = c**2 / (x * (x**2 - c**2))
    t = sp.symbols("t")
    cp = sp.factor(Jn.charpoly(t).as_expr())
    want = sp.factor(t * t * (t - lam_u) * (t + 1 / x))
    check("A: char poly of J/n = t^2 (t - c^2/(x(x^2-c^2))) (t + 1/x), c symbolic", sp.simplify(cp - want) == 0)
    check("A: limit independent of omega", all(sp.diff(e, w) == 0 for e in Jn))
    check("A: limit independent of p_th, m_th", all(sp.diff(e, s) == 0 for e in Jn for s in (pt, mt)))
    for cv in (sp.Rational(11, 10), sp.Rational(9, 10) + sp.I / 7, 1 + sp.I):
        e = {k: v for k, v in Jn.subs({c: cv, x: sp.Rational(3, 10), p: sp.Rational(2, 7)}).eigenvals().items()}
        lam = sp.simplify(lam_u.subs({c: cv, x: sp.Rational(3, 10)}))
        check(f"A: eigenvalues at c = {cv}", any(sp.simplify(k - lam) == 0 for k in e) and len(e) == 3)


def conv(a, bb, M):
    """Product of two Fourier vectors a, b indexed by harmonics -M..M (full convolution, no projection)."""
    return np.convolve(a, bb)


def part_b(mutate):
    M, xv = 3, 0.3
    odd = list(range(-M, M + 1, 2))
    even = list(range(-(M + 1), M + 2, 2))
    rng = np.random.default_rng(7)
    cf = {0: 1.0}
    for nu in (2, 4):
        z = 0.03 * (rng.normal() + 1j * rng.normal())
        cf[nu], cf[-nu] = z, np.conj(z)
    b0 = {0: 1.0}

    def vec(f, idx):
        return np.array([f.get(i, 0) for i in idx], dtype=complex)

    def prod(u, iu, v, iv, idx_out):
        out = np.zeros(len(idx_out), dtype=complex)
        for a, ia in zip(u, iu):
            for bb, ib in zip(v, iv):
                if ia + ib in idx_out:
                    out[idx_out.index(ia + ib)] += a * bb
        return out

    def toep(cvec, idx_c, idx_f):
        T = np.zeros((len(idx_f), len(idx_f)), dtype=complex)
        for j, mu in enumerate(idx_f):
            for k, nu in enumerate(idx_f):
                if mu - nu in idx_c:
                    T[j, k] = cvec[idx_c.index(mu - nu)]
        return T

    C0 = vec(cf, even)
    CT = toep(C0, even, odd)
    gam = np.linalg.eigvalsh((CT + CT.conj().T) / 2)
    nO, nE = len(odd), len(even)

    def F1(Y):
        """Order-n right-hand sides (the coefficient of n) of the M = 3 model, on the odd/even harmonic vectors."""
        p, mm, b, c = Y[:nO], Y[nO:2 * nO], Y[2 * nO:2 * nO + nE], Y[2 * nO + nE:]
        bm1 = b - vec(b0, even)
        cb = prod(c, even, bm1, even, even)
        Gp = prod(cb, even, p, odd, odd)
        Gm = prod(cb, even, mm, odd, odd)
        cpm = prod(c, even, p + mm, odd, odd)
        bb = prod(b, even, bm1, even, even)
        return np.concatenate([Gp + 0.5 * cpm, -Gm - 0.5 * cpm, -bb, cb])

    Cm = CT
    sgn = -1 if mutate == "sign" else 1
    A = xv**2 * np.eye(nO) - sgn * xv * Cm
    B = xv**2 * np.eye(nO) + xv * Cm
    Lx = np.zeros((2 * nO + 2 * nE,) * 2, dtype=complex)
    Lx[:nO, :nO], Lx[nO:2 * nO, nO:2 * nO] = np.linalg.inv(A), np.linalg.inv(B)
    Lx[2 * nO:2 * nO + nE, 2 * nO:2 * nO + nE] = np.eye(nE) / xv
    Lx[2 * nO + nE:, 2 * nO + nE:] = np.eye(nE) / xv
    # slow manifold: b = 1, m = -p, c given, p generic
    p0 = vec({1: 0.7 + 0.2j, -1: -0.7 + 0.2j, 3: 0.04, -3: -0.04}, odd)
    Y0 = np.concatenate([p0, -p0, vec(b0, even), C0])
    d = len(Y0)
    J = np.zeros((d, d), dtype=complex)
    for j in range(d):          # the map is quadratic, so a central difference with step 1 is exact
        e = np.zeros(d, dtype=complex)
        e[j] = 1
        J[:, j] = (F1(Y0 + e) - F1(Y0 - e)) / 2
    ev = np.linalg.eigvals(Lx @ J)
    lam_u = gam**2 / (xv * (xv**2 - gam**2))
    want = np.concatenate([lam_u, np.full(5, -1 / xv), np.zeros(9)])
    check("B: dimension 18 = 4 + 5 + 9", d == 18 and len(want) == 18)
    srt = lambda z: sorted(z, key=lambda t: (round(t.real, 6), round(t.imag, 6)))
    dev = max(abs(a - bq) for a, bq in zip(srt(ev), srt(want.astype(complex))))
    check("B: spectrum of the M = 3 order-n Jacobian = {lambda_u(gamma_i)} + {-1/x}^5 + {0}^9", dev < 1e-9, f"max dev {dev:.2e}")
    th = np.linspace(0, 2 * np.pi, 4001)
    cth = np.real(sum(C0[i] * np.exp(1j * nu * th) for i, nu in enumerate(even)))
    check("B: gamma_i lie in [min c, max c] (Toeplitz compression)", gam.min() >= cth.min() - 1e-12 and gam.max() <= cth.max() + 1e-12,
          f"gamma in [{gam.min():.5f}, {gam.max():.5f}], c in [{cth.min():.5f}, {cth.max():.5f}]")


def part_c(mutate):
    sig = 1.0
    a = 0.1
    k_max = 60
    poly = np.array([1.0])
    rad = []
    for k in range(1, k_max + 1):
        poly = np.convolve(poly, np.array([a / 2, 0, a / 2]), mode="full")
        nu = np.arange(len(poly)) * 2 - 2 * k          # harmonics of (a cos 2 th)^k
        norm = np.sum(np.abs(poly) * np.exp(sig * np.abs(nu)))
        rad.append(norm ** (1.0 / k))
    r = rad[-1]
    want_strip = a * np.cosh(2 * sig)
    want_real = a
    target = want_real if mutate == "realline" else want_strip
    check("C: spectral radius of 0.1 cos 2 theta on X_1 = 0.1 cosh 2", abs(r - target) < 0.02 * target,
          f"||(c-1)^k||^(1/k) at k = {k_max}: {r:.5f}; cosh formula {want_strip:.5f}; real-line sup {want_real:.5f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutate", default="")
    a = ap.parse_args()
    part_a(a.mutate)
    part_b(a.mutate)
    part_c(a.mutate)
    print("all checks hold" if ok else "SOME CHECK FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
