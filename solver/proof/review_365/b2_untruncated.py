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

import mpmath as mp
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


def part_b(mutate):
    mp.mp.dps = 30
    M, xv = 3, mp.mpf(3) / 10
    odd = list(range(-M, M + 1, 2))
    even = list(range(-(M + 1), M + 2, 2))
    # c = 1 + 0.03 (z2 w^2 + conj(z2) w^-2 + z4 w^4 + conj(z4) w^-4): fixed pseudo-random z2, z4
    z = {2: mp.mpc("0.021", "-0.012"), 4: mp.mpc("-0.007", "0.018")}
    cf = {0: mp.mpf(1)}
    for nu, v in z.items():
        cf[nu], cf[-nu] = v, mp.conj(v)

    def vec(f, idx):
        return [f.get(i, mp.mpf(0)) for i in idx]

    def prod(u, iu, v, iv, idx_out):
        out = [mp.mpc(0)] * len(idx_out)
        for a, ia in zip(u, iu):
            for bb, ib in zip(v, iv):
                if ia + ib in idx_out:
                    out[idx_out.index(ia + ib)] += a * bb
        return out

    def toep(cvec, idx_c, idx_f):
        T = mp.zeros(len(idx_f), len(idx_f))
        for j, mu in enumerate(idx_f):
            for k, nu in enumerate(idx_f):
                if mu - nu in idx_c:
                    T[j, k] = cvec[idx_c.index(mu - nu)]
        return T

    C0 = vec(cf, even)
    CT = toep(C0, even, odd)
    gam = sorted(mp.eigh((CT + CT.H) / 2, eigvals_only=True))
    nO, nE = len(odd), len(even)
    add = lambda u, v: [a + b for a, b in zip(u, v)]
    sub = lambda u, v: [a - b for a, b in zip(u, v)]

    def F1(Y):
        """Order-n right-hand sides (the coefficient of n) of the M = 3 model, on the odd/even harmonic vectors."""
        p, mm, b, c = Y[:nO], Y[nO:2 * nO], Y[2 * nO:2 * nO + nE], Y[2 * nO + nE:]
        bm1 = sub(b, vec({0: 1}, even))
        cb = prod(c, even, bm1, even, even)
        Gp = prod(cb, even, p, odd, odd)
        Gm = prod(cb, even, mm, odd, odd)
        cpm = prod(c, even, add(p, mm), odd, odd)
        bb = prod(b, even, bm1, even, even)
        return ([a + cc / 2 for a, cc in zip(Gp, cpm)] + [-a - cc / 2 for a, cc in zip(Gm, cpm)]
                + [-t for t in bb] + cb)

    sgn = -1 if mutate == "sign" else 1
    A = xv**2 * mp.eye(nO) - sgn * xv * CT
    B = xv**2 * mp.eye(nO) + xv * CT
    d = 2 * nO + 2 * nE
    Lx = mp.zeros(d, d)
    Ai, Bi = A**-1, B**-1
    for i in range(nO):
        for j in range(nO):
            Lx[i, j], Lx[nO + i, nO + j] = Ai[i, j], Bi[i, j]
    for i in range(2 * nE):
        Lx[2 * nO + i, 2 * nO + i] = 1 / xv
    # slow manifold: b = 1, m = -p, c given, p generic
    p0 = vec({1: mp.mpc("0.7", "0.2"), -1: mp.mpc("-0.7", "0.2"), 3: mp.mpf("0.04"), -3: mp.mpf("-0.04")}, odd)
    Y0 = p0 + [-t for t in p0] + vec({0: 1}, even) + C0
    J = mp.zeros(d, d)
    for j in range(d):          # the map is quadratic, so a central difference with step 1 is exact
        e = [mp.mpf(0)] * d
        e[j] = mp.mpf(1)
        fp, fm = F1(add(Y0, e)), F1(sub(Y0, e))
        for i in range(d):
            J[i, j] = (fp[i] - fm[i]) / 2
    ev = mp.eig(Lx * J, left=False, right=False)
    lam_u = [g**2 / (xv * (xv**2 - g**2)) for g in gam]
    want = lam_u + [-1 / xv] * 5 + [mp.mpf(0)] * 9
    check("B: dimension 18 = 4 + 5 + 9", d == 18 and len(want) == 18)
    srt = lambda zs: sorted(zs, key=lambda t: (round(float(mp.re(t)), 6), round(float(mp.im(t)), 6)))
    dev = max(abs(a - bq) for a, bq in zip(srt(ev), srt(want)))
    check("B: spectrum of the M = 3 order-n Jacobian = {lambda_u(gamma_i)} + {-1/x}^5 + {0}^9", dev < mp.mpf(10) ** -15,
          f"max dev {mp.nstr(dev, 3)}")
    cth = []
    for t in range(4001):
        th = 2 * mp.pi * t / 4000
        cth.append(mp.re(sum(C0[i] * mp.exp(1j * nu * th) for i, nu in enumerate(even))))
    check("B: gamma_i lie in [min c, max c] (Toeplitz compression)", gam[0] >= min(cth) - mp.mpf(10) ** -12 and gam[-1] <= max(cth) + mp.mpf(10) ** -12,
          f"gamma in [{mp.nstr(gam[0], 6)}, {mp.nstr(gam[-1], 6)}], c in [{mp.nstr(min(cth), 6)}, {mp.nstr(max(cth), 6)}]")


def part_c(mutate):
    sig = mp.mpf(1)
    a = mp.mpf(1) / 10
    k_max = 60
    poly = [mp.mpf(1)]
    r = None
    for k in range(1, k_max + 1):
        new = [mp.mpf(0)] * (len(poly) + 2)         # multiply by (a/2)(v + 1/v), v = w^2
        for i, cf in enumerate(poly):
            new[i] += cf * a / 2
            new[i + 2] += cf * a / 2
        poly = new
        norm = sum(abs(cf) * mp.exp(sig * abs(2 * i - 2 * k)) for i, cf in enumerate(poly))
        r = mp.root(norm, k)
    want_strip = a * mp.cosh(2 * sig)
    target = a if mutate == "realline" else want_strip
    check("C: spectral radius of 0.1 cos 2 theta on X_1 = 0.1 cosh 2", abs(r - target) < mp.mpf("0.02") * target,
          f"||(c-1)^k||^(1/k) at k = {k_max}: {mp.nstr(r, 5)}; cosh formula {mp.nstr(want_strip, 5)}; real-line sup {mp.nstr(a, 5)}")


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
