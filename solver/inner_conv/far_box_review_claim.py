#!/usr/bin/env python3
"""far_box_review_claim.py: an independent check of the Claim of proof/A_far_box_plan.md section 4 and of the ellipse tail (#89, proof/A_far_box_review.md section 2).

    far_box_review_claim.py run [--out=OUT.json] [--mutate=nofactor|halfdegree|noeps|interpB|noG]    exit 1 when a check fails

Shares no code with far_box_plan.py or nk_box.py (numpy, scipy.optimize.linprog only).
Claim: P(s) = sum_{k<=d} A_k T_k(s) with complex matrices, s_i the N zeros of T_N, d < N: max_{|s|<=1} |P(s)|_2 <= max_i |P(s_i)|_2 / cos(pi d / (2 N)).
Proof used here: for unit u, v, phi = u* P v, theta real, t(s) = Re(e^(i theta) phi(s)) is a real polynomial of degree <= d, and t(cos x) is a real even trigonometric polynomial of degree d with
|t| <= M = max|t|. The nodes are x_i = (2 i + 1) pi / (2 N): with their reflections 2 N equally spaced points of the circle, spacing pi / N, so every x is within pi/(2N) of one. A trigonometric
polynomial of degree d with max |t| = t(x0) = M obeys t(x0 + y) >= M cos(d y) for |y| <= pi / d (Bernstein; Zygmund, Trigonometric Series, vol. II, Ch. X, or Rahman and Schmeisser, Analytic
Theory of Polynomials, 14.1), so some node has t >= M cos(d pi/(2 N)) > 0 (d < N). Choose theta with e^(i theta) phi(x0) = |phi(x0)| and use |t(s_i)| <= |phi(s_i)| <= |P(s_i)|_2.
The scalar inequality is checked below by linear programmes: the real polynomial of degree d with |p(s_i)| <= 1 and the largest p(s0), over a grid of s0.
Tail: f analytic with |f| <= B in the ellipse of sum of half axes rho: |f_k| <= 2 B rho^-k (Cauchy, Banach values), the partial sum p_d has |f - p_d| <= eps = 2 B rho^-d/(rho - 1) on [-1, 1]."""
import json
import sys

import numpy as np
from scipy.optimize import linprog

KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
T = np.polynomial.chebyshev.chebval


def nodes(N, grid=None):
    s = np.cos((2 * np.arange(N) + 1) * np.pi / (2 * N))
    return s if grid is None else np.round(s * 2 ** grid) / 2 ** grid


def factor(d, N, shift=0.0):
    """the factor the Claim states; mutations: nofactor (1), halfdegree (cos(pi d/(4 N)))"""
    if MUT == "nofactor": return 1.0
    if MUT == "halfdegree": return 1 / np.cos(np.pi * d / (4 * N))
    return 1 / (np.cos(np.pi * d / (2 * N)) - shift)


def worst_poly(d, N, s0s, s=None):
    """max over a grid s0 of the maximum of p(s0) for real polynomials of degree d with |p| <= 1 on the nodes (LP in the Chebyshev basis); returns (ratio, s0)"""
    s = nodes(N) if s is None else s; Vn = np.polynomial.chebyshev.chebvander(s, d); best = (0.0, None)
    for s0 in s0s:
        c = -np.polynomial.chebyshev.chebvander(np.array([s0]), d)[0]
        r = linprog(c, A_ub=np.vstack([Vn, -Vn]), b_ub=np.ones(2 * N), bounds=[(None, None)] * (d + 1), method="highs")
        if r.status == 0 and -r.fun > best[0]: best = (-r.fun, float(s0))
    return best


def run():
    bad = []; res = []
    def check(name, ok, val):
        print(f"{'ok  ' if ok else 'FAIL'} {name}: {val}", flush=True); res.append(dict(name=name, ok=bool(ok), value=str(val)))
        if not ok: bad.append(name)
    fine = np.linspace(-1, 1, 40001)
    # 1. the scalar inequality by linear programmes, on exact nodes and on nodes rounded to 2^-30 as nk_box.py does
    rows = []
    for d, N in ((5, 9), (11, 41), (14, 40), (20, 41), (30, 41), (40, 41), (11, 16), (60, 61)):
        s0s = np.concatenate([np.linspace(0.0, 1.0, 301), nodes(N)[: N // 2] * 0 + np.linspace(0.97, 1.0, N // 2)])
        w, at = worst_poly(d, N, s0s); f = factor(d, N); rows.append((d, N, w, f)); ok = w <= f * (1 + 1e-9)
        check(f"LP worst real polynomial, d {d}, N {N}: sup/node max {w:.5f} at s {at:.4f} <= factor {f:.5f}", ok, f"tightness {w / f:.4f}")
    w, at = worst_poly(20, 41, np.linspace(0.9, 1.0, 101), nodes(41, 30)); f = factor(20, 41, 20 * 41 * 2.0 ** -30)
    check(f"LP worst real polynomial on nodes rounded to 2^-30, d 20, N 41: {w:.6f} <= factor with the rounding allowance {f:.6f}", w <= f, "")
    # 2. matrix polynomials: random complex 4 x 3, and the planted one with a known maximum
    rng = np.random.default_rng(2); worst = 0.0
    for d, N in ((5, 9), (11, 41), (20, 41), (40, 41)):
        for _ in range(60):
            A = rng.standard_normal((d + 1, 4, 3)) + 1j * rng.standard_normal((d + 1, 4, 3)); A = A * (0.7 ** np.arange(d + 1)[:, None, None] if _ % 2 else 1)
            P = lambda s: np.tensordot(np.polynomial.chebyshev.chebvander(np.atleast_1d(s), d), A, 1); sup = max(np.linalg.norm(m, 2) for m in P(fine[::40])); nm = max(np.linalg.norm(m, 2) for m in P(nodes(N)))
            worst = max(worst, sup / nm / factor(d, N))
    check("240 random complex 4x3 matrix polynomials: sup / (node max x factor)", worst <= 1.0, f"largest {worst:.4f}")
    for d, N in ((11, 41), (20, 41), (40, 41), (5, 9)):
        xm = nodes(N).max(); p = lambda s: T(np.asarray(s) / xm, [0] * d + [1]); q = lambda s: 0.5 * T(np.asarray(s) / xm, [0] * (d - 1) + [1])
        Q = np.linalg.qr(rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3)))[0]; Wm = np.linalg.qr(rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3)))[0]
        M = lambda s: Q @ np.diag([np.exp(0.7j) * p(s), q(s), 0.1]) @ Wm.conj().T
        sup = max(np.linalg.norm(M(s), 2) for s in np.concatenate([fine[::20], [1.0]])); nm = max(np.linalg.norm(M(s), 2) for s in nodes(N)); true = float(T(1 / xm, [0] * d + [1]))
        ok = abs(sup - true) < 1e-6 * true and nm <= 1 + 1e-12 and sup <= nm * factor(d, N) * (1 + 1e-9)
        check(f"planted M(s) = Q diag(e^(0.7i) T_d(s/xm), T_(d-1)(s/xm)/2, 0.1) W*, d {d}, N {N}: true max {true:.6f} (T_d(1/xm)), node max {nm:.6f}, factor {factor(d, N):.6f}", ok, f"true/(nodes x factor) {sup / nm / factor(d, N):.5f}")
    # 3. the ellipse tail: f(s) = Q diag(1/(s0 - s), 1/(s1 - s), 0.3) Q*, true max 1/(s0 - 1); B on the ellipse rho is 1/(s0 - (rho + 1/rho)/2) exactly (nearest point of the ellipse to the pole)
    for rho0, rho1, N in ((12.0, 30.0, 41), (6.0, 9.0, 21), (1.3, 3.0, 9)):
        s0 = (rho0 + 1 / rho0) / 2; s1 = (rho1 + 1 / rho1) / 2; Q = np.linalg.qr(rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3)))[0]
        f = lambda s: Q @ np.diag([1 / (s0 - s), 1 / (s1 - s), 0.3]) @ Q.conj().T
        true = 1 / (s0 - 1); nm = max(np.linalg.norm(f(s), 2) for s in nodes(N)); best = (np.inf,); viol = 0; tight = 0.0
        for rho in np.linspace(1.2, rho0 * 0.95, 12):
            B = 1 / (s0 - (rho + 1 / rho) / 2)
            for d in range(1, N):
                eps = 2 * B * rho ** -float(d) / (rho - 1) * (0.0 if MUT == "noeps" else 1.0); val = (nm + eps) * factor(d, N) + eps; viol += val < true * (1 - 1e-12); best = min(best, (val, rho, d))
        check(f"analytic planted f (pole at s0 {s0:.4f}, N {N}): every (rho, d) gives a bound >= the true max {true:.6f}; best {best[0]:.6f} at rho {best[1]:.2f}, d {best[2]}", viol == 0, f"{viol} violations")
        # Chebyshev coefficient bound |f_k| <= 2 B rho^-k by quadrature
        th = (np.arange(4000) + 0.5) * np.pi / 4000; vals = np.array([f(np.cos(t)) for t in th]); okc = True; rho = rho0 * 0.8; B = 1 / (s0 - (rho + 1 / rho) / 2)
        for k in range(1, 30): fk = 2 / 4000 * np.tensordot(np.cos(k * th), vals, 1); okc &= np.linalg.norm(fk, 2) <= 2 * B * rho ** -k * (1 + 1e-9) + 1e-13
        check(f"Chebyshev coefficients of the operator-valued f obey |f_k| <= 2 B rho^-k (rho {rho:.2f}, k < 30, to 1e-13 absolute)", okc, "")
    # 4. B must bound f on the ellipse; the coefficient norms of the N-node interpolant do not (aliasing). f = exp(-((s - s*)/w)^2), s* halfway between two nodes, w below the node spacing
    for N, w in ((13, 0.02), (41, 0.005)):
        s = nodes(N); ss = (s[N // 2] + s[N // 2 + 1]) / 2; f = lambda x: np.exp(-((x - ss) / w) ** 2); V = np.polynomial.chebyshev.chebvander(s, N - 1); c = 2.0 / N * (V.T @ f(s)); c[0] /= 2
        true = np.abs(f(fine)).max(); most = np.abs(f(s)).max(); th = np.linspace(0, 2 * np.pi, 4001); safe = unsafe = np.inf
        for rho in np.geomspace(1.05, 40, 60):
            Btrue = np.abs(f((rho * np.exp(1j * th) + np.exp(-1j * th) / rho) / 2)).max(); Bint = sum(abs(ck) * (rho ** k + rho ** -k) / 2 for k, ck in enumerate(c))
            for d in range(1, N):
                mk = lambda B: ((most + 2 * B * rho ** -float(d) / (rho - 1)) * factor(d, N) + 2 * B * rho ** -float(d) / (rho - 1))
                safe = min(safe, mk(Btrue)); unsafe = min(unsafe, mk(Bint))
        used = unsafe if MUT == "interpB" else safe
        check(f"planted bump, N {N}, width {w}: true max {true:.3f}, node max {most:.2g}; the bound with B from the ellipse is {safe:.3g} (>= true), the bound with B from the interpolant's coefficients is {unsafe:.3g}", used >= true and unsafe < true, "the interpolant version is below the true maximum")
    # 5. the closing test: G^2, the factor between ||Y||_w + |omega| and |x|_* = max(|x_B|, lam ||x_F||_w), and Lemma 2 at r = 2R/(1 - Z)
    worstG = 0.0
    for lam in np.geomspace(0.05, 20, 60):
        y = np.linspace(0, 1, 200001); G2 = np.max((np.sqrt(y * y + 1 / lam ** 2) + np.sqrt(1 - y * y)) ** 2); form = (1 + 1 / lam) ** 2 if lam <= 1 else 2 * (1 + 1 / lam ** 2)
        if MUT == "noG": form = 1 + 1 / lam ** 2
        worstG = max(worstG, G2 / form)
    check("G^2 = max over y of (sqrt(y^2 + 1/lam^2) + sqrt(1 - y^2))^2 equals (1 + 1/lam)^2 (lam <= 1) and 2 (1 + 1/lam^2) (lam > 1), 60 values of lam", worstG <= 1 + 1e-9, f"largest brute force / formula {worstG:.9f}")
    okl = True; rr = np.random.default_rng(4)
    for _ in range(2000):
        Z = rr.uniform(0, 0.99); C = 10 ** rr.uniform(-3, 12); Rmax = (1 - Z) ** 2 / (2 * C); R = Rmax * rr.uniform(0.01, 0.999); r = 2 * R / (1 - Z)
        okl &= (R + (Z - 1) * r + C * r * r / 2 < 0) and (Z + C * r < 1)
        R = Rmax * 1.001; r = 2 * R / (1 - Z); okl &= not ((R + (Z - 1) * r + C * r * r / 2 < 0) and (Z + C * r < 1))
    check("Lemma 2's two inequalities at r = 2R/(1 - Z) hold exactly when R < (1 - Z)^2/(2 C) (2000 random cases, and fail 0.1% above)", okl, "")
    # 6. the largest ellipse of the box e in [1/173, 1/98]: nk_box.ellipse() refuses one with 1 + low (2 N1 + 1) <= 0.05 (the poles of H at -1/(2j + 2), j <= N1)
    a, b = 1 / 173, 1 / 98; h, ec = (b - a) / 2, (a + b) / 2
    for N1 in (140, 110):
        low = -0.95 / (2 * N1 + 1); al = (ec - low) / h; rmax = al + np.sqrt(al * al - 1); Bg = 1e9
        dmin = next(d for d in range(1, 41) if 2 * Bg * rmax ** -float(d) / (rmax - 1) < 1e-3)
        print(f"box [1/173, 1/98] (D 100 to 175), N1 {N1}: h {h:.3e}, e_c {ec:.5f}; the ellipse may reach e = {low:.5f}, so rho <= {rmax:.2f}; with B = 1e9 on it eps < 1e-3 from d = {dmin} (factor {factor(dmin, 41):.4f} at N 41)")
        res.append(dict(N1=N1, rho_max=float(rmax), d_for_B1e9=dmin))
    if "out" in KW: json.dump(res, open(KW["out"], "w"), indent=1)
    print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(run() if (POS[:1] or ["run"])[0] == "run" else (print(__doc__) or 2))
