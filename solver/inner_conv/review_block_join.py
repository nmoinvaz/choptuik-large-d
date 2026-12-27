#!/usr/bin/env python3
"""review_block_join.py: independent review of the closing test of far_weighted_block_join.py and the defect of far_weighted_defect.py (#89,
proof/A_far_weighted_join_review.md). Own code: no import of far_weighted_block_join.py or far_weighted_defect.py.

The test (own derivation, proof/A_far_weighted_join_review.md section 1). Lemma 2 of proof/A_all.md in |x|_L = max(|x_B|, lam ||x_F||_w), |x_B|^2 = ||Y_B||_w^2 + omega^2:
    Z = max(a + b/lam, lam c + d),   R = max(|X'PF|, lam ||(1-P)F||_w),   C = a_dag KZ2 G(lam)^2,
    closes when 2 R C < (1 - Z)^2 (then the zero is within 2R/(1 - Z)), lam chosen by the whole inequality.
    G(lam) = max over |x|_L <= 1 of ||Y||_w + |omega|  (Y_B, Y_F are disjoint coefficients of one l2 norm).

    review_block_join.py closing [--sets=300 --seed=1]       G against brute force, the forecast rows, random sets of constants against the worst map (seconds)
    review_block_join.py defect --center=C.npz --out=F.npz [--J=90 --Lh=200 --N=...]   F of a center by marching in exact integers (own code), norms of (1-P)F (minutes)
    review_block_join.py xf --center=C.npz --f=F.npz [--J0=90]  |X'PF| of the block: the section from far_weighted_block.py (nk_point), the solve is own (LU + refinement)
    review_block_join.py check [--mutate=NAME]               every control of this file, exit 1 on a FAIL; NAME in nogdag, norest, lamafter, g1, goneside, smallball, noinner
No 80-bit type is used. Run from solver/inner_conv with ~/venv/bin/python."""
import os
import sys
import time

import numpy as np

KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate", "")


# ----------------------------------------------------------------------------------------------------------------------------- the test
def g2_formula(lam):
    """G^2: (1 + 1/lam)^2 for lam <= 1, 2 (1 + 1/lam^2) above (maximum of sqrt(y^2 + t^2) + sqrt(1 - y^2), t = 1/lam, over 0 <= y <= 1)"""
    lam = np.asarray(lam, float)
    if MUTATE == "g1": return 1 + 1 / lam ** 2
    if MUTATE == "goneside": return (1 + 1 / lam) ** 2
    return np.where(lam <= 1, (1 + 1 / lam) ** 2, 2 * (1 + 1 / lam ** 2))


def g2_brute(lam, n=400001):
    """the same maximum by a fine grid in y, then refined: ||Y||_w = sqrt(yB^2 + yF^2), |omega| = sqrt(1 - yB^2), ||Y_F|| = 1/lam"""
    y = np.linspace(0, 1, n); v = np.sqrt(y * y + 1 / lam ** 2) + np.sqrt(1 - y * y); i = int(v.argmax()); lo, hi = y[max(i - 1, 0)], y[min(i + 1, n - 1)]
    y = np.linspace(lo, hi, 20001); v = np.sqrt(y * y + 1 / lam ** 2) + np.sqrt(1 - y * y); return float(v.max()) ** 2


def margin_at(lam, a, b, c, d, xf, rest, adag, kz):
    """(1 - Z)^2 / (2 R a_dag KZ2 G^2) at lam (0 when Z >= 1); R = max(|X'PF|, lam ||(1-P)F||)"""
    lam = np.asarray(lam, float); Z = np.maximum(a + b / lam, lam * c + d)
    R = np.maximum(xf, lam * rest) if MUTATE != "norest" else xf + 0 * lam
    den = 2 * R * (adag if MUTATE != "nogdag" else 1.0) * kz * g2_formula(lam)
    return np.where(Z < 1, (1 - np.minimum(Z, 1)) ** 2 / np.maximum(den, 1e-300), 0.0), Z, R


def my_test(a, b, c, d, xf, rest, adag, kz, lams=None):
    """the margin of the test at the best lam: the factor on both defects up to which the inequality holds, with Z, lam, radius 2R/(1 - Z)"""
    lams = np.geomspace(1e-3, 1e3, 40001) if lams is None else lams
    if MUTATE == "lamafter":
        Z = np.maximum(a + b / lams, lams * c + d); lam = lams[int(np.argmin(Z))]; m, Zl, Rl = margin_at(lam, a, b, c, d, xf, rest, adag, kz)
    else:
        m, Z, R = margin_at(lams, a, b, c, d, xf, rest, adag, kz); i = int(np.argmax(m)); lam = lams[i]; m, Zl, Rl = m[i], Z[i], R[i]
    if not np.all(np.isfinite(m)) or not Zl < 1: return dict(margin=0.0, Z=float(Zl), lam=float(lam), R=float(Rl), radius=float("nan"))
    return dict(margin=float(m), Z=float(Zl), lam=float(lam), R=float(Rl), radius=float(2 * Rl / (1 - Zl)))


# ----------------------------------------------------------------------------------------------------------------------------- the worst map
def worst_factor(a, b, c, d, xf, rest, adag, kz, n=61):
    """the largest t such that every map of the family below with the defects t (xf, rest) keeps a fixed point, the smallest over the family.
    The family is in R^3, x = (yB, omega, yF): |x|_L = max(|(yB, omega)|, lam |yF|), N_Q = sqrt(yB^2 + yF^2) + |omega|, and
        G(v) = -t (xf n, rest) + [[a n n', b n], [c n', d]] v + 1/2 adag kz l(v)^2 (n, 0),  n = (cos phi, sin phi),  l(v) = omega + cos(psi) yB + sin(psi) yF,
    which has |T|_L-constants a, b, c, d, |l| <= N_Q, and |X'F''(v, v)| = adag kz l(v)^2 <= adag kz N_Q(v)^2. With v = (B n, F), B, F >= 0 the map is monotone, and it has a
    fixed point iff the quadratic in B below has a real root. Returns (t_worst, phi, psi)"""
    ph, ps = np.meshgrid(np.linspace(0, np.pi / 2, n), np.linspace(0, np.pi / 2, n), indexing="ij"); lB = np.sin(ph) + np.cos(ps) * np.cos(ph); lF = np.sin(ps); kap = adag * kz
    if not (d < 1 and a + b * c / (1 - d) < 1): return 0.0, 0.0, 0.0
    s = 1 - a - b * c / (1 - d); x1 = xf + b * rest / (1 - d); l1 = lB + lF * c / (1 - d); l0 = lF * rest / (1 - d)

    def ok(t):
        al = 0.5 * kap * l1 ** 2; be = kap * l1 * l0 * t - s; ga = t * x1 + 0.5 * kap * l0 ** 2 * t * t
        return (be < 0) & (be * be >= 4 * al * ga)
    lo = np.zeros_like(ph); hi = np.full_like(ph, 1.0)
    while ok(hi).any() and hi.max() < 1e30: hi = np.where(ok(hi), hi * 2, hi)
    for _ in range(90):
        mid = (lo + hi) / 2; k = ok(mid); lo = np.where(k, mid, lo); hi = np.where(k, hi, mid)
    i = np.unravel_index(int(np.argmin(lo)), lo.shape); return float(lo[i]), float(ph[i]), float(ps[i])


def fixed_point_in_ball(a, b, c, d, xf, rest, adag, kz, t, lam, phi, psi, r):
    """the least fixed point of the map of `worst_factor` at the defect factor t by iteration from 0: returns (found, |v|_L, iterations); the ball radius is r"""
    n = np.array([np.cos(phi), np.sin(phi)]); lB = np.sin(phi) + np.cos(psi) * np.cos(phi); lF = np.sin(psi); B = F = 0.0
    for it in range(200000):
        l = lB * B + lF * F; B1 = t * xf + a * B + b * F + 0.5 * adag * kz * l * l; F1 = t * rest + c * B + d * F
        if B1 > 1e6 * max(r, 1e-300) * 1e3: return False, float("inf"), it
        if abs(B1 - B) <= 1e-15 * B1 and abs(F1 - F) <= 1e-15 * max(F1, 1e-300): B, F = B1, F1; break
        B, F = B1, F1
    return True, max(B, lam * F), it


# rows: (label, a, b_N, bQ, c, d_N, D2, dH, |X'PF|, rest); a_dag 8.90e7, KZ2 6901 (proof/A_far_weighted_block.md section 5). The first two are the author's rows of far_weighted_block_join.py `check`
# (M2 160 and 168 with the float64 D2 and dH), the next two the forecast of section 7 with the refined center's own D2 beyond harmonic 169 (0.0752) and dH 0.60157
FORECAST = (("M2 160, section 5 terms", 0.02, 0.5745, 0.158, 0.1176, 0.3993, 0.1619, 0.6114, 1.8e-16, 3.4e-16), ("M2 168, section 5 terms", 0.02, 0.5795, 0.0345, 0.0831, 0.3648, 0.1619, 0.6114, 1.8e-16, 3.4e-16),
            ("M2 160, refined D2 dH", 0.02, 0.5745, 0.158, 0.1176, 0.3993, 0.0752, 0.60157, 1.9e-16, 3.4e-16), ("M2 167, refined D2 dH", 0.02, 0.5795, 0.0345, 0.0831, 0.3648, 0.0752, 0.60157, 1.9e-16, 3.4e-16))
ADAG, KZ2 = 8.90e7, 6901.0


def consts(row):
    lab, a, bN, bQ, c, dN, D2, dH, xf, rest = row; return lab, a, float(np.hypot(bN, bQ)), c, float(np.sqrt(dN ** 2 + D2 ** 2 + dH ** 2)), xf, rest


def cmd_closing():
    print("G^2 (formula against brute force):")
    for lam in (0.05, 0.3, 0.7, 1.0, 1.4, 3.0, 20.0):
        f, g = float(g2_formula(lam)), g2_brute(lam); print(f"  lam {lam:6.2f}: {f:.10g} {g:.10g}  diff {abs(f - g) / g:.1e}")
    print("forecast rows (a_dag 8.90e7, KZ2 6901):")
    for row in FORECAST:
        lab, a, b, c, d, xf, rest = consts(row); t = my_test(a, b, c, d, xf, rest, ADAG, KZ2); w = worst_factor(a, b, c, d, xf, rest, ADAG, KZ2)
        print(f"  {lab:26s} b {b:.4f} d {d:.4f}: Z {t['Z']:.4f} lam {t['lam']:.3f} G^2 {float(g2_formula(t['lam'])):.3f} margin {t['margin']:.2f}, worst map {w[0]:.2f} (phi {w[1]:.2f}, psi {w[2]:.2f}), radius {t['radius']:.2e}")
    return 0


# ----------------------------------------------------------------------------------------------------------------------------- random sets
def random_sets(n, seed):
    """n sets (a, b, c, d, xf, rest, a_dag, kz) spread over the ranges of the block's constants; every second set is made to close at a margin near 1"""
    rng = np.random.default_rng(seed); out = []
    while len(out) < n:
        a = 10 ** rng.uniform(-8, -0.5); b = 10 ** rng.uniform(-3, 0.6); c = 10 ** rng.uniform(-3, 0.3); d = rng.uniform(0.05, 1.05); adag = 10 ** rng.uniform(3, 9); kz = 10 ** rng.uniform(3, 5)
        xf = 10 ** rng.uniform(-18, -13); rest = 10 ** rng.uniform(-18, -13)
        if not (d < 1 and a + b * c / (1 - d) < 1): continue
        if len(out) % 2:
            m = my_test(a, b, c, d, xf, rest, adag, kz)["margin"]
            if m <= 0: continue
            f = m * 10 ** rng.uniform(-0.5, 0.5); xf, rest = xf * f, rest * f
        out.append((a, b, c, d, xf, rest, adag, kz))
    return out


def cmd_sets(n, seed, show=True):
    """the margin of the test against the worst map for n random sets: returns (largest margin / worst factor, count of sets that close, count where a map loses its fixed point)"""
    worst, nclose, nbad = 0.0, 0, 0; t0 = time.time(); rows = []
    for s in random_sets(n, seed):
        a, b, c, d, xf, rest, adag, kz = s; t = my_test(a, b, c, d, xf, rest, adag, kz); w = worst_factor(a, b, c, d, xf, rest, adag, kz)[0]; r = t["margin"] / w if w > 0 else (float("inf") if t["margin"] > 0 else 0.0)
        worst = max(worst, r); nclose += t["margin"] > 1
        if t["margin"] > w * (1 + 1e-6): nbad += 1
        rows.append((t["margin"], w))
    if show: print(f"{n} sets, {nclose} close; largest margin / worst-map factor {worst:.4f} ({nbad} sets with the margin above the worst map), {time.time() - t0:.0f} s")
    return worst, nclose, nbad, rows


def cmd_check():
    bad = []

    def ok(name, cond, val): print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}", flush=True); (None if cond else bad.append(name))
    for lam in (0.05, 0.3, 0.7, 1.0, 1.4, 3.0, 20.0):
        f, g = float(g2_formula(lam)), g2_brute(lam); ok(f"G^2 at lam {lam} equals the brute-force maximum", abs(f - g) <= 1e-8 * g, (f, g))
    worst, nclose, nbad, _ = cmd_sets(int(KW.get("sets", 300)), int(KW.get("seed", 1)))
    check_march(ok); check_lines(ok)
    ok("random sets: the margin is never above the worst map's factor", nbad == 0 and worst <= 1 + 1e-6, (worst, nbad))
    ok("random sets: at least 60 of them close", nclose >= 60, nclose)
    # the aligned map reaches the margin where only the norm and the quadratic term count: no b, c, a, d, R = |X'PF| only
    a, b, c, d, xf, rest = 0.0, 0.0, 0.0, 0.0, 1e-15, 0.0; t = my_test(a, b, c, d, xf, rest, 1e8, 7000.0); w = worst_factor(a, b, c, d, xf, rest, 1e8, 7000.0)[0]
    ok("a = b = c = d = 0, no outside defect: the margin is within a factor 2.5 of the worst map", 0.4 * w <= t["margin"] <= w * (1 + 1e-9), (t["margin"], w))
    # the worst map at the margin keeps its fixed point, inside the radius of the test
    badfp = 0; nfp = 0; rng = np.random.default_rng(5)
    for a, b, c, d, xf, rest, adag, kz in random_sets(80, 11):
        t = my_test(a, b, c, d, xf, rest, adag, kz)
        if t["margin"] <= 1.0: continue
        w, ph, ps = worst_factor(a, b, c, d, xf, rest, adag, kz); tt = 0.999 * t["margin"]
        for phi, psi in ((ph, ps), *rng.uniform(0, np.pi / 2, (3, 2))):
            f, nv, it = fixed_point_in_ball(a, b, c, d, xf, rest, adag, kz, tt, t["lam"], phi, psi, tt * t["radius"]); nfp += 1; badfp += not (f and nv <= tt * t["radius"] * (1 + 1e-9))
    ok("maps of the family with the defects scaled to 0.999 of the margin keep a fixed point inside the radius 2R/(1 - Z) (R scaled too)", badfp == 0 and nfp > 40, (badfp, nfp))
    f, nv, it = fixed_point_in_ball(0.02, 0.5, 0.1, 0.4, 1e-15, 1e-16, 1e8, 7000.0, 1.0, 1.0, 0.5, 0.5, 1e-6); f2, nv2, it2 = fixed_point_in_ball(0.02, 0.5, 0.1, 0.4, 1e-15, 1e-16, 1e8, 7000.0, 1e3, 1.0, 0.5, 0.5, 1e-6)
    ok("the iteration finds a fixed point at a small defect and none at a huge one", f and not f2, (f, f2))
    print("exit", 1 if bad else 0); return 1 if bad else 0


# ----------------------------------------------------------------------------------------------------------------------------- F of a center by marching, own code
PB = 192


class Rows:
    """complex rows (index mu + L) of fixed-point integers (units 2^-PB) as numpy object arrays, with fmpz_poly forms for the convolutions"""
    def __init__(s, L): s.L = L; s.re = {}; s.im = {}; s.pr = {}; s.pi = {}; s.ps = {}

    def put(s, p, re, im):
        from flint import fmpz_poly
        s.re[p], s.im[p] = re, im; s.pr[p], s.pi[p] = fmpz_poly([int(v) for v in re]), fmpz_poly([int(v) for v in im]); s.ps[p] = s.pr[p] + s.pi[p]


def conv_acc(acc, A, p, B, q):
    """acc += A[p] * B[q], unshifted, for the complex rows (Kronecker products of the real and imaginary parts, 3 multiplications)"""
    x = A.pr[p] * B.pr[q]; y = A.pi[p] * B.pi[q]; z = A.ps[p] * B.ps[q] - x - y; acc[0] += x - y; acc[1] += z


def finish(acc, L):
    """the window mu in [-L, L] of an unshifted product sum (index mu + 2L), shifted by PB bits"""
    out = []
    for pl in acc:
        c = [int(v) for v in pl.coeffs()]; c += [0] * (4 * L + 1 - len(c)); out.append(np.array([v >> PB for v in c[L:3 * L + 1]], dtype=object))
    return out


def zero_acc():
    from flint import fmpz_poly
    return [fmpz_poly([0]), fmpz_poly([0])]


def fx(q):
    """floor(q 2^PB) of a Fraction"""
    return (q * (1 << PB)).__floor__()


def scal(row, q):
    """(re, im) times the rational q (a Fraction)"""
    k = fx(q); return [(row[0] * k) >> PB, (row[1] * k) >> PB]


def diag(row, kr, ki):
    """(re, im) times the complex factors kr + i ki (integer arrays, units 2^-PB)"""
    return [(row[0] * kr - row[1] * ki) >> PB, (row[0] * ki + row[1] * kr) >> PB]


def load_center(path, L, r=None):
    """the center file's Y rows at r = 1/25 as exact fixed-point rows [p] -> [re, im] (index mu + L), omega, e, J, M, rho0: coefficient (p, mu) times (r/rho0)^p, conjugate for -mu"""
    from fractions import Fraction
    z = np.load(path); M, J = int(z["M"]), int(z["J"]); x = z["x"]; K = (M + 1) // 2; n = 2 * K * (J + 1); assert len(x) == n + 1
    rho0 = Fraction(float(z["rho"])); f = (Fraction(1, 25) if r is None else r) / rho0; zz = x[:n].reshape(J + 1, K, 2); rows = []
    for p in range(J + 1):
        re = [0] * (2 * L + 1); im = [0] * (2 * L + 1); fp = f ** p
        for i in range(K):
            m = 2 * i + 1; a = fx(Fraction(float(zz[p, i, 0])) * fp); b = fx(Fraction(float(zz[p, i, 1])) * fp); re[L + m] = a; im[L + m] = b; re[L - m] = a; im[L - m] = -b
        rows.append([np.array(re, dtype=object), np.array(im, dtype=object)])
    return rows, float(x[n]), J, M, float(z["rho"])


def factors(Nmax, L, omega, e, r, kind):
    """integer arrays (units 2^-PB) of the real and imaginary parts of 2 (p + 1)/(r (2 p + 2 + i mu omega)) (kind B) or (1 + e (2 p + 1))/(2 p + 1 + i mu omega) (kind A), rows p = 0..Nmax"""
    from fractions import Fraction
    w = Fraction(float(omega)); out = []
    for p in range(Nmax + 1):
        kr = []; ki = []
        for m in range(-L, L + 1):
            if kind == "B": num = Fraction(2 * (p + 1)) / r; xr = Fraction(2 * p + 2)
            else: num = 1 + e * (2 * p + 1); xr = Fraction(2 * p + 1)
            y = m * w; d = xr * xr + y * y; kr.append(fx(num * xr / d)); ki.append(fx(-num * y / d))
        out.append((np.array(kr, dtype=object), np.array(ki, dtype=object)))
    return out


def march(Y, omega, Nmax, L, D=100, mutate=None):
    """the fields of the finite-D system from the rows Y (list of [re, im] fixed-point rows at r = 1/25), by the recurrences row by row:
        h_k = r E_{k-1}/2, p c_p = sum_{k=1}^p h_k c_{p-k} (c = exp(I E), I f_p = r f_{p-1}/(2p));  W = cY;  Z_{p-1} = 2 p W_p/(r (2p + i mu omega));
        P_p = (Y^2_p + e r (Z^2)_{p-1})/2;  E_p = (P_p + e1 r sum_k E_k (P - E)_{p-1-k})/(1 + e1 (2p + 2)),  e = 1/(D-2), e1 = e/(1 - e).
    Row p of Z needs W_{p+1}, so Z_Nmax stays unknown; every other row up to Nmax is exact (up to the 2^-PB rounding and the harmonics beyond L).
    Returns F = A_e(c Z) - Y as a complex float array for the rows p < Nmax, and the Rows"""
    from fractions import Fraction
    r = Fraction(1, 25); e = Fraction(1, D - 2); e1 = e / (1 - e); J = len(Y) - 1; zr = np.array([0] * (2 * L + 1), dtype=object)
    Yr, c, h, Z, E, P, PmE, W = (Rows(L) for _ in range(8)); Bf = factors(Nmax, L, omega, e, r, "B"); Af = factors(Nmax, L, omega, e, r, "A"); t0 = time.time()
    for p in range(J + 1): Yr.put(p, *Y[p])
    one = np.array([0] * (2 * L + 1), dtype=object); one[L] = 1 << PB; c.put(0, one, zr)
    for p in range(Nmax + 1):
        if p >= 1:
            h.put(p, *scal([E.re[p - 1], E.im[p - 1]], r / 2)); acc = zero_acc()
            for k in range(1, p + 1): conv_acc(acc, h, k, c, p - k)
            c.put(p, *scal(finish(acc, L), Fraction(1, p)))
        acc = zero_acc()
        for k in range(max(0, p - J), p + 1): conv_acc(acc, c, k, Yr, p - k)
        W.put(p, *finish(acc, L))
        if p >= 1: Z.put(p - 1, *diag([W.re[p], W.im[p]], *Bf[p - 1]))
        acc = zero_acc()
        for k in range(max(0, p - J), min(p, J) + 1): conv_acc(acc, Yr, k, Yr, p - k)
        Y2 = finish(acc, L)
        if p >= 1:
            acc = zero_acc()
            for k in range(p): conv_acc(acc, Z, k, Z, p - 1 - k)
            Z2 = finish(acc, L); a = scal(Z2, e * r); Y2 = [Y2[0] + a[0], Y2[1] + a[1]]
        Pp = [v >> 1 for v in Y2]; P.put(p, *Pp)
        inner = Pp
        if p >= 1 and mutate != "noinner":
            acc = zero_acc()
            for k in range(p): conv_acc(acc, E, k, PmE, p - 1 - k)
            q = scal(finish(acc, L), e1 * r); inner = [Pp[0] + q[0], Pp[1] + q[1]]
        Ep = scal(inner, 1 / (1 + e1 * (2 * p + 2))); E.put(p, *Ep); PmE.put(p, Pp[0] - Ep[0], Pp[1] - Ep[1])
        if p % 20 == 0 and "verbose" in KW: print(f"  march row {p}: {time.time() - t0:.0f} s", flush=True)
    F = np.zeros((Nmax, 2 * L + 1), complex)
    for p in range(Nmax):
        acc = zero_acc()
        for k in range(p + 1): conv_acc(acc, c, k, Z, p - k)
        g = finish(acc, L); v = diag(g, *Af[p])
        if p <= J: v = [v[0] - Yr.re[p], v[1] - Yr.im[p]]
        F[p] = np.array([float(a) for a in v[0]]) * 2.0 ** -PB + 1j * np.array([float(b) for b in v[1]]) * 2.0 ** -PB
    return F, dict(c=c, Z=Z, E=E, P=P, W=W, Y=Yr)


def wl2(F, J0, J=None, M=None, s=2):
    """the l2 norm of F with the weights (1 + (p + |mu|)/J0)^s over all (p, mu), or outside the block (p <= J, |mu| <= M) when J, M are given"""
    N, n = F.shape; L = (n - 1) // 2; p = np.arange(N)[:, None]; mu = np.abs(np.arange(-L, L + 1))[None, :]; w = (1 + (p + mu) / J0) ** s
    m = np.ones(F.shape, bool) if J is None else ~((p <= J) & (mu <= M)); return float(np.sqrt(((np.abs(F) * w) ** 2 * m).sum()))


def cmd_defect():
    L, Nmax = int(KW.get("Lh", 200)), int(KW.get("N", 0)); J, M = int(KW.get("J", 90)), int(KW.get("M", 33)); t0 = time.time()
    Y, omega, Jc, Mc, rho0 = load_center(KW["center"], L); Nmax = Nmax or Jc + 1
    print(f"center J {Jc} M {Mc} omega {omega!r} rho0 {rho0}: marching to power {Nmax} with harmonics to {L}", flush=True)
    F, rows = march(Y, omega, Nmax, L, mutate=MUTATE or None); print(f"  {time.time() - t0:.0f} s")
    pin = float(abs(float(Y[0][0][L + 1]) + float(Y[0][0][L - 1])) * 2.0 ** -PB); print(f"  pin row: Y(0,1) + Y(0,-1) = {pin:.3e}")
    for J0 in (90.0, 45.0):
        print(f"  J0 {J0:g}: ||F||_w {wl2(F, J0):.4e} (rows < {Nmax}), ||(1 - P)F||_w {wl2(F, J0, J, M):.4e}; rows p <= J only: {wl2(F[:J + 1], J0, J, M):.4e}; rows > J: {wl2(F[J + 1:], J0) if Nmax > J + 1 else 0:.4e}")
    if "out" in KW: np.savez(KW["out"], F=F, omega=omega, J=Jc, M=Mc, L=L, N=Nmax)
    return 0


# ----------------------------------------------------------------------------------------------------------------------------- the block and |X'PF|
HERE = os.path.dirname(os.path.abspath(__file__))


def block_matrix(fields, J, M, Lm, J0):
    """Mx = the block of 1 - d Phi with the omega column and the pin row on the unknowns (p <= J, odd |mu| <= M, both signs; omega), and the weights (1 + (p + |mu|)/J0)^2, omega 1.
    The section d Phi (nk_point's columns on the enclosed fields of far_weighted_cert.py) comes from far_weighted_block.section; the assembly is own code: the column of (q, -nu)
    is the column of (q, nu) with the rows reflected and conjugated"""
    sys.path.insert(0, HERE); argv = sys.argv; sys.argv = sys.argv[:1]
    import far_weighted_block as fb
    import far_weighted_whole as fwh
    sys.argv = argv
    fl = fb.load_fields(fields); mt = fb.section(fl, J, M, M + 2, Lm, J + 2); W = fwh.Whole(mt, J, M, fwh.wfun("H", 2.0, float(J0))); rb = W.rb; n = len(rb); jr, mr = mt.jr[rb], mt.mr[rb]
    cid = {(int(q), int(v)): i for i, (q, v) in enumerate(zip(*mt.cols))}; Mx = np.zeros((n + 1, n + 1), complex); Mx[:n, :n] = np.eye(n)
    for k in range(n):
        col = cid[(int(jr[k]), abs(int(mr[k])))]; Mx[:n, k] -= mt.V[rb, col] if mr[k] > 0 else mt.V[W.flip[rb], col].conj()
    Mx[:n, n] = -mt.V[rb, -1]; Mx[n, np.nonzero((jr == 0) & (np.abs(mr) == 1))[0]] = 1
    return Mx, jr, mr, fl


def weights(jr, mr, J0): return np.append((1 + (jr + np.abs(mr)) / J0) ** 2, 1.0)


def solve_weighted(Mx, w, rhs):
    """x = Mx^-1 rhs through the weighted matrix W Mx W^-1 (LU) with two steps of refinement on the float residual; returns x"""
    Mw = Mx * w[:, None] / w[None, :]; import scipy.linalg as sl
    lu = sl.lu_factor(Mw); b = rhs * w; y = sl.lu_solve(lu, b)
    for _ in range(2): y = y + sl.lu_solve(lu, b - Mw @ y)
    return y / w


def cmd_xf():
    J, M, Lm = int(KW.get("J", 90)), int(KW.get("M", 33)), int(KW.get("Lm", 90)); J0s = [float(v) for v in KW.get("J0", "90,45").split(",")]; t0 = time.time()
    z = np.load(KW["f"]); F = z["F"]; L = int(z["L"]); assert F.shape[0] > J, "F needs rows up to J"
    Mx, jr, mr, fl = block_matrix(KW["fields"], J, M, Lm, J0s[0]); n = len(jr); print(f"block {n} unknowns + omega, section {time.time() - t0:.0f} s", flush=True)
    pinres = float(abs(F[0, L + 1] * 0 + 0))
    for J0 in J0s:
        w = weights(jr, mr, J0); rhs = np.append(F[jr, L + mr], 0.0); x = solve_weighted(Mx, w, rhs); y = np.linalg.norm(x[:n] * w[:n]); om = abs(x[n]) * w[n]
        print(f"  J0 {J0:g}: |X'PF| = {np.hypot(y, om):.4e} (Y part {y:.4e}, omega part {om:.4e}); rows of F {F.shape[0]}, harmonics to {L}", flush=True)
        if "pin" in KW: e = np.zeros(n + 1, complex); e[n] = 1.0; xe = solve_weighted(Mx, w, e); print(f"  response of X' to a unit pin residual: {np.linalg.norm(xe * w):.3e}")
    if "sv" in KW:
        w = weights(jr, mr, J0s[0]); sv = np.linalg.svd(Mx * w[:, None] / w[None, :], compute_uv=False); print(f"  weighted block: sigma_min {sv[-1]:.4e} (a_dag = {1 / sv[-1]:.5e}), sigma_max {sv[0]:.4e}")
    return 0


def move(Y, jr, mr, v, omega, L):
    """the rows Y with v (complex, one per block unknown, conjugate on the -mu partner, so only mu > 0 entries are read) added to the coefficients at r = 1/25, and omega + v[-1]"""
    from fractions import Fraction
    Y2 = [[a.copy(), b.copy()] for a, b in Y]
    for k in np.nonzero(mr > 0)[0]:
        p, m = int(jr[k]), int(mr[k]); a, b = fx(Fraction(float(v[k].real))), fx(Fraction(float(v[k].imag))); Y2[p][0][L + m] += a; Y2[p][1][L + m] += b; Y2[p][0][L - m] += a; Y2[p][1][L - m] -= b
    return Y2, float(omega + v[-1].real)


def cmd_newton():
    """the planted step: X'(F(x0 + d) - F(x0)) = -d for a small d in the block's coordinates (own F by marching, the section's block, own solve). --mutate=plain|sign|omega"""
    L = int(KW.get("Lh", 120)); J, M, Lm = int(KW.get("J", 90)), int(KW.get("M", 33)), int(KW.get("Lm", 90)); amp = float(KW.get("amp", 1e-14)); t0 = time.time()
    Y, omega, Jc, Mc, rho0 = load_center(KW["center"], L); N = Jc + 1
    Mx, jr, mr, fl = block_matrix(KW["fields"], J, M, Lm, 90.0); n = len(jr); rng = np.random.default_rng(3); v = np.zeros(n + 1, complex)
    for k in np.nonzero(mr > 0)[0]:
        a = complex(*rng.standard_normal(2)) * amp * 0.5 ** jr[k] * 0.7 ** mr[k]; a = 1j * a.imag if jr[k] == 0 and mr[k] == 1 else a; v[k] = a; v[np.nonzero((jr == jr[k]) & (mr == -mr[k]))[0][0]] = a.conjugate()
    v[n] = amp * 0.5
    Y1, om1 = move(Y, jr, mr, v, omega, L); v[n] = om1 - omega
    F0, _ = march(Y, omega, N, L); F1, _ = march(Y1, om1, N, L); dF = F1 - F0; w = weights(jr, mr, 90.0)
    rhs = np.append(dF[jr, L + mr], 0.0)
    if MUTATE == "plain": got = -rhs
    else:
        got = -solve_weighted(Mx, w, rhs) * (-1.0 if MUTATE == "sign" else 1.0)
    if MUTATE == "omega": got[n] = 0.0
    rel = np.linalg.norm((got - v) * w) / np.linalg.norm(v * w); print(f"X'(F(x0 + d) - F(x0)) = -d: relative error {rel:.2e} (|d| {np.linalg.norm(v * w):.3e}, omega part {abs(v[n]):.2e}), {time.time() - t0:.0f} s")
    ok = rel < 1e-3; print("ok" if ok else "FAIL"); return 0 if ok else 1


def rows_float(R, p, L):
    return np.array([float(a) for a in R.re[p]]) * 2.0 ** -PB + 1j * np.array([float(b) for b in R.im[p]]) * 2.0 ** -PB


def cmd_fields():
    """the arrays of the enclosure (far_weighted_cert.py fields pickle, read with far_weighted_block.load_fields) against the fields of own marching, row by row"""
    L = int(KW.get("Lh", 160)); Y, omega, Jc, Mc, rho0 = load_center(KW["center"], L); N = int(KW.get("N", Jc + 1)); F, R = march(Y, omega, N, L)
    sys.path.insert(0, HERE); argv = sys.argv; sys.argv = sys.argv[:1]
    import far_weighted_block as fb
    sys.argv = argv
    fl = fb.load_fields(KW["fields"]); worst = {}
    for k, rows, top in (("c", R["c"], N), ("Z", R["Z"], N - 1), ("E", R["E"], N), ("P", R["P"], N)):
        arr = fl.arr[k]; Lf = fl.L; Lc = min(L, Lf); d = 0.0
        for p in range(top + 1):
            mine = rows_float(rows, p, L); other = arr[p]; sl = slice(L - Lc, L + Lc + 1), slice(Lf - Lc, Lf + Lc + 1); d = max(d, float(np.abs(mine[sl[0]] - other[sl[1]]).max()))
        worst[k] = d; print(f"  {k}: largest difference over rows 0..{top} and harmonics to {Lc}: {d:.3e} (largest entry {np.abs(arr[:top + 1]).max():.3e})")
    ok = max(worst.values()) < 1e-14; print("ok" if ok else "FAIL"); return 0 if ok else 1


def check_march(ok):
    """the marching on the refined center cut to 30 powers (needs --center=C.npz, else skipped): F small, rows independent of the harmonic cut, a planted wrong equation (--mutate=noinner) large;
    and the weighted solve against a planted system of condition 1e9"""
    rng = np.random.default_rng(2); n = 60; U, _ = np.linalg.qr(rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))); V, _ = np.linalg.qr(rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n)))
    A = U @ np.diag(np.geomspace(1, 1e-9, n)) @ V.conj().T; x = rng.standard_normal(n) + 1j * rng.standard_normal(n); w = np.geomspace(1, 50, n); xs = solve_weighted(A, w, A @ x)
    ok("weighted solve of a planted system (cond 1e9) to 1e-5", np.linalg.norm((xs - x) * w) <= 1e-5 * np.linalg.norm(x * w), np.linalg.norm((xs - x) * w) / np.linalg.norm(x * w))
    if "center" not in KW: print("skip: marching controls need --center=C.npz"); return
    out = []
    for L in (90, 130):
        Y, omega, Jc, Mc, rho0 = load_center(KW["center"], L); F, _ = march(Y, omega, 30, L, mutate=MUTATE or None); out.append(F)
    n0 = wl2(out[1], 90.0); d = float(np.abs(out[0] - out[1][:, 130 - 90:130 + 91]).max())
    ok("marching: ||F||_w over 30 powers is below 2e-15 (a solution of the equations)", n0 < 2e-15, n0)
    ok("marching: harmonics to 90 or 130 give the same rows to 1e-17", d < 1e-17, d)


def check_lines(ok):
    """two lines of the argument on random data: the Cauchy constant (k (k - 1) t^(k-2) (1 - t)^2 <= 2 for 0 <= t < 1, k >= 2) and
    |X'v| <= (1 + a)/(1 - a'') |X''v| for |1 - X'A| <= a, |1 - X''A| <= a'' (--mutate=cwrong takes (1 - a)/(1 + a''))"""
    t = np.linspace(0, 1, 100001)[:-1]; top = max(float((k * (k - 1) * t ** (k - 2) * (1 - t) ** 2).max()) for k in list(range(2, 60)) + [100, 300, 1000])
    ok("Cauchy constant: k (k - 1) t^(k-2) (1 - t)^2 <= 2 for k up to 1000", top <= 2.0 + 1e-12, top)
    rng = np.random.default_rng(4); n = 30; A = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n)) + 4 * np.eye(n); Ai = np.linalg.inv(A); worst = 0.0
    for a, a2 in ((0.1, 0.05), (0.5, 0.3), (0.02, 0.9)):
        for _ in range(200):
            E1 = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n)); E1 *= a / np.linalg.norm(E1, 2); E2 = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n)); E2 *= a2 / np.linalg.norm(E2, 2)
            X1 = (np.eye(n) - E1) @ Ai; X2 = (np.eye(n) - E2) @ Ai; v = rng.standard_normal(n) + 1j * rng.standard_normal(n); r = np.linalg.norm(X1 @ v) / np.linalg.norm(X2 @ v)
            worst = max(worst, r / ((1 + a) / (1 - a2) if MUTATE != "cwrong" else (1 - a) / (1 + a2)))
    ok("|X'v| <= (1 + a)/(1 - a'') |X''v| on 600 random pairs", worst <= 1.0, worst)


def cmd_search():
    """hill climb over the constants (log scale) for the largest ratio margin / worst-map factor; a ratio above 1 would be a set where the test closes and a map of the family loses its fixed point"""
    rng = np.random.default_rng(int(KW.get("seed", 7))); iters = int(KW.get("iters", 3000)); lams = np.geomspace(1e-3, 1e3, 6001); best = (0.0, None); t0 = time.time()

    def ratio(v):
        a, b, c, d, xf, rest, adag, kz = v
        if not (0 < d < 1 and a + b * c / (1 - d) < 1 and a > 0): return 0.0
        m = my_test(a, b, c, d, xf, rest, adag, kz, lams)["margin"]; w = worst_factor(a, b, c, d, xf, rest, adag, kz, n=41)[0]
        return m / w if w > 0 else 0.0
    for start in range(int(KW.get("starts", 8))):
        v = np.array([10 ** rng.uniform(-6, -1), 10 ** rng.uniform(-2, 0.3), 10 ** rng.uniform(-2, 0.3), rng.uniform(0.1, 0.9), 10 ** rng.uniform(-17, -14), 10 ** rng.uniform(-17, -14), 10 ** rng.uniform(5, 9), 10 ** rng.uniform(3, 5)])
        r = ratio(v); step = 0.5
        for it in range(iters // int(KW.get("starts", 8))):
            u = v.copy(); k = rng.integers(0, 8); u[k] = u[k] * np.exp(rng.normal(0, step)) if k != 3 else np.clip(u[k] + rng.normal(0, 0.05 * step), 0.01, 0.99); q = ratio(u)
            if q >= r: v, r = u, q
            else: step = max(0.02, step * 0.995)
        print(f"  start {start}: ratio {r:.4f} at a {v[0]:.2e} b {v[1]:.3f} c {v[2]:.3f} d {v[3]:.3f} xf {v[4]:.1e} rest {v[5]:.1e} adag {v[6]:.1e} kz {v[7]:.1e}", flush=True)
        if r > best[0]: best = (r, v)
    print(f"largest ratio margin / worst-map factor found: {best[0]:.4f} ({time.time() - t0:.0f} s)"); return 0 if best[0] <= 1 + 1e-6 else 1


def cmd_kap():
    """the weight factor kappa that far_weighted_defect.py bound applies to the remainder of c Z (Om norm of the enclosure made with X 1.0, SG 0.02), as the program computes it
    (fc.Wt as left by far_weighted_block.load_fields: the pickle's X and SG) and as it must be (the remainder's own X and SG). Needs --fields=F.pkl; prints both"""
    sys.path.insert(0, HERE); argv = sys.argv; sys.argv = sys.argv[:1]
    import far_weighted_block as fb
    import far_weighted_cert as fc
    sys.argv = argv
    J, M, J0 = int(KW.get("J", 90)), int(KW.get("M", 33)), float(KW.get("J0", 90.0)); fc.setup(J + 2, 220, 1.0, 0.02); own = (fc.Wt.X, fc.Wt.SG); fl = fb.load_fields(KW["fields"]); state = (fc.Wt.X, fc.Wt.SG)
    kap = lambda X, SG: max((1 + (p + m) / J0) ** 2 * X ** -p * np.exp(-SG * m) for p in range(J + 1) for m in range(1, M + 1))
    print(f"fc.Wt after rows_in_balls' setup {own}, after load_fields {state}"); print(f"kappa as computed (X, SG) = {state}: {kap(*state):.4f}; with the remainder's own {own}: {kap(*own):.4f}; ratio {kap(*own) / kap(*state):.3f}")
    ok = abs(kap(*own) - kap(*state)) <= 1e-12; print("ok" if ok else "FAIL: the two differ"); return 0 if ok else 1


if __name__ == "__main__":
    cmd = POS[0] if POS else "check"
    sys.exit({"closing": lambda: (cmd_closing() or cmd_sets(int(KW.get("sets", 300)), int(KW.get("seed", 1))) and 0), "check": cmd_check, "defect": cmd_defect, "xf": cmd_xf, "newton": cmd_newton, "fields": cmd_fields, "search": cmd_search, "kap": cmd_kap}.get(cmd, lambda: print(__doc__) or 2)())
