#!/usr/bin/env python3
"""far_box_close.py: the closing test of the box certificate, in balls, in the weighted norm (#89, proof/A_far_box.md section 4).

    far_box_close.py check [--mutate=norm|nob|nod|noc|nofactor|nofz|own]  planted checks of the test, of the box lemma and of the defect lemma; exit 1 when one fails
    far_box_close.py box --ea= --eb= --N= --Ks=4,5,6 --J= --M= --Jc= --Mc= --M2q= --cap= --d2= --start=S --tmp=DIR [--out=JSONL] [--Bg=1e9 --rhog=R --Nsim=41] [--defects=JSON, {"node": [R_NODE_i], "rest": [R_REST_i]} from the nodes' 200-bit `far_weighted_defect.py bound`] [--mutate=inverse0|center]
                                                                          the whole test on one piece in float64 (acceptance); exit 1 when no K closes

The test is Lemma 2 of proof/A_all.md in |x|_* = max(|x_B|, lambda ||x_F||_w), |x_B|^2 = ||Y_B||_w^2 + omega^2 (block unknowns), ||x_F||_w the weighted l2 norm of the other coordinates:
  Z(lambda) = max(a + b/lambda, lambda c + d),  b = hypot(b_N, b_Q),  d = sqrt(d_N^2 + D2^2 + dH^2),
  C(lambda) = max(a_dag, lambda) K Z2 G(lambda)^2,  G^2 = (1 + 1/lambda)^2 for lambda <= 1 and 2 (1 + 1/lambda^2) above,
  closes when Z < 1 and 2 C R < (1 - Z)^2, R the sup over the box of |X' F(x0(e); e)|_*.
The sup R comes from the values of g(e) = X'(e) F(x0(e); e) at the N nodes by the box lemma (far_box_plan.box_from_nodes), with g's value at a node bounded by
R0 + (1 + Z + C tau) tau, R0 = |X' F(x_i)|_* of the node's refined centre and tau = sum of the |.|_* norms of the centre's Chebyshev terms the cut x0 drops (k from Kc to N - 1).
Hypotheses (named, not proved here): H_g, |g| <= B_g on the ellipse, B_g from the same terms continued to every k; K Z2 at the box's sup; R0 at every node. The arithmetic of the test
(Z, C, R, the margin) is in arb at 200 bits with every input rounded up; the inputs of `box` are float64 numbers, so the acceptance run is *numerical evidence*. Run from solver/inner_conv."""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
BG = float(KW["Bg"]) if "Bg" in KW and MUTATE != "interpB" else None
RHOG = float(KW.get("rhog", 7.0))
NSIM = int(KW["Nsim"]) if "Nsim" in KW else None
_argv = sys.argv; sys.argv = sys.argv[:1]
import far_box_plan as bp  # noqa: E402
sys.argv = _argv
from flint import arb, ctx  # noqa: E402

ctx.prec = 200
up = lambda x: arb(arb(x).upper())  # noqa: E731
ok_all = [True]
KMAX = 200


def ell_g(most, cn, N):
    """(v, d, rho, B, eps; cn may be None with --Bg) of nk_box.py's inequality. With --Bg=: B = Bg most on the ellipse rho = --rhog, the hypothesis H_g (not proved: proof/A_far_box.md section 5.2); else B from the interpolant's coefficients (the review's flaw)"""
    if BG is None: return bp.ell_bound(most, cn)
    N = NSIM or N; best = (np.inf, None, None, None, None); B = BG * most
    for d in range(1, N):
        v = bp.box_from_nodes(most, 0.0, d, N, B, RHOG)
        if v < best[0]: best = (v, d, RHOG, B, 2 * B * RHOG ** (-float(d)) / (RHOG - 1))
    return best


def say(good, msg):
    print(("ok   " if good else "FAIL ") + msg, flush=True)
    if not good: ok_all[0] = False


def G2(lam):
    if MUTATE == "norm": return 1 + 1 / lam ** 2
    return (1 + 1 / lam) ** 2 if lam <= 1 else 2 * (1 + 1 / lam ** 2)


def test_at(q, lam, Rof):
    """Lemma 2 at one lambda in balls. q: a, adag, bN, bQ, c, dN, d2, dH, kz2 (numbers); Rof(lam, Z, C) the box's R as an arb rounded up. None when Z >= 1"""
    lam = arb(lam); A = {k: arb(v) for k, v in q.items()}; zero = arb(0)
    b = up((A["bN"] ** 2 + (zero if MUTATE == "nob" else A["bQ"] ** 2)).sqrt()); d = up((A["dN"] ** 2 + (zero if MUTATE == "nod" else A["d2"] ** 2 + A["dH"] ** 2)).sqrt())
    c = zero if MUTATE == "noc" else A["c"]; z1, z2 = up(A["a"] + b / lam), up(lam * c + d); Z = z1 if z1 > z2 else z2
    if not Z < 1: return None
    big = A["adag"] if A["adag"] > lam else lam; C = up(big * A["kz2"] * up(G2(lam))); R = Rof(lam, Z, C)
    if R is None: return None
    m = ((1 - Z) ** 2 / (2 * C * R)).lower()
    return dict(lam=float(lam), Z=float(Z), C=float(C), R=float(R), radius=float(up(2 * R / (1 - Z))), margin=float(m), ok=bool(m > 1), arb=dict(Z=Z, C=C, R=R, margin=m))


def closing(q, Rof, lams=None):
    """the best lambda of a grid (then a fine grid around it); the dict of test_at, or None when Z >= 1 everywhere"""
    best = None
    for grid in (np.geomspace(0.05, 20, 241) if lams is None else lams, None):
        if grid is None:
            if best is None: break
            grid = best["lam"] * np.geomspace(0.93, 1.07, 29)
        for l in grid:
            t = test_at(q, float(l), Rof)
            if t is not None and (best is None or t["margin"] > best["margin"]): best = t
    return best


class BoxR:
    """the box's R(lam, Z, C): nB[k], nF[k] the |.|_* pieces of the centre's Chebyshev terms (k to KMAX), Kc terms kept, N nodes, R0b and R0f the node defects of X'F in the two parts, a for (1 + a)"""
    def __init__(s, nB, nF, Kc, N, R0b, R0f, a):
        s.nB, s.nF, s.Kc, s.N, s.R0b, s.R0f, s.a = np.asarray(nB, float), np.asarray(nF, float), Kc, N, R0b, R0f, a; s.info = None

    def __call__(s, lam, Z, C):
        lf = float(lam); N, Kc = s.N, s.Kc; Ns = (NSIM or N) if BG is not None else N; nk = np.maximum(s.nB, lf * s.nF); R0 = max((1 + s.a) * s.R0b, lf * s.R0f); tau = float(nk[Kc:N].sum()); Zf, Cf = float(Z), float(C)
        r_node = 2 * R0 / (1 - Zf); m = nk.copy(); m[:Kc] = 2 * r_node; fac = (1.0 if MUTATE == "nofz" else 1 + Zf) + Cf * tau; k = np.arange(len(m)); Mf = R0 + fac * tau
        best = None
        for rho in (np.geomspace(1.05, 80.0, 60) if BG is None else [RHOG]):
            with np.errstate(over="ignore", invalid="ignore"): Bf = fac * float(np.sum(m * (rho ** k + rho ** -k.astype(float)) / 2)) if BG is None else BG * Mf
            if not np.isfinite(Bf): continue
            for d in range(1, Ns):
                cs = np.cos(np.pi * d / (2 * Ns)) - d * Ns * 2.0 ** -30
                if MUTATE == "nofactor": cs = 1.0
                if cs <= 0: continue
                eps = 2 * Bf * rho ** (-float(d)) / (rho - 1); v = (Mf + eps) / cs + eps
                if best is None or v < best[0]: best = (v, d, rho)
        if best is None: return None
        _, d, rho = best; rho = arb(float(rho)); one = arb(1); fac_a = up((1 if MUTATE == "nofz" else 1 + Z) + C * up(sum((arb(float(x)) for x in nk[Kc:N]), arb(0))))
        tau_a = up(sum((arb(float(x)) for x in nk[Kc:N]), arb(0))); R0_a = up(max(float(1 + s.a) * s.R0b, lf * s.R0f) * (1 + 1e-12)); M_a = up(R0_a + fac_a * tau_a)
        mm = [arb(2 * float(r_node))] * Kc + [arb(float(x)) for x in nk[Kc:]]; B_a = up(fac_a * sum((mm[kk] * (rho ** kk + rho ** (-kk)) / 2 for kk in range(len(mm))), arb(0))) if BG is None else up(arb(BG) * M_a)
        cs = (arb.pi() * d / (2 * Ns)).cos() - d * Ns * arb(2) ** -30
        if MUTATE == "nofactor": cs = one
        if not cs > 0: return None
        eps = up(2 * B_a * rho ** (-d) / (rho - 1)); cs = arb(cs.lower()); R = up((M_a + eps) / cs + eps); s.info = dict(d=d, rho=float(rho), tau=float(tau_a), R0=float(R0_a), M=float(M_a), eps=float(eps), cs=float(cs), B=float(B_a))
        return R


# ---------------------------------------------------------------- planted checks

# ---------------------------------------------------------------- the interpolated centre
def bar_vectors(xs, Kc):
    """xs[i]: the centre's vector at node i (ascending in e). The centre x(e) the constants are taken at: the Kc-term Chebyshev series of the nodes' own solves, evaluated at each node.
    Returns (bars, tails): the series' values at the nodes and the norms of every coefficient from Kc on (the dropped terms bound |bar_i - x_i|)."""
    N = len(xs); C = bp.cheb_coeffs([np.asarray(x) for x in xs[::-1]], N); T = np.polynomial.chebyshev.chebvander(bp.nodes(N), N - 1)
    if MUTATE == "own": return [np.asarray(x) for x in xs], C
    return [sum(T[N - 1 - i, k] * C[k] for k in range(Kc)) for i in range(N)], C


def make_bars(files, Kc, tmp):
    """the states at the interpolated centre, one npz per node (the layout of the node's own file, x replaced)"""
    import conv
    st = [conv.load(f) for f in files]; bars, _ = bar_vectors([x for _, x in st], Kc); out = []
    for i, (t, _) in enumerate(st):
        f = os.path.join(tmp, f"bar{i}_{t.e:.12f}.npz"); conv.save(f, t, bars[i]); out.append(f)
    return out


def check_bars():
    """planted: x*(s) a polynomial of degree 12 in s, nodes carry its exact values; a constant that depends on the centre, a(x) = |w . x|, is taken at the Kc-term series, which must be the
    constant of the polynomial cut after Kc terms (computed by chebval, not by the code under test), and must differ from the constant at the nodes' own values by about the dropped terms"""
    N, Kc, n = 13, 4, 6; rng = np.random.default_rng(5); coef = [rng.normal(size=n) * 10.0 ** -(1 + k) for k in range(N)]; w = rng.normal(size=n)
    xs_f = lambda t: sum(coef[k] * np.polynomial.chebyshev.chebval(t, [0] * k + [1]) for k in range(N)); cut = lambda t: sum(coef[k] * np.polynomial.chebyshev.chebval(t, [0] * k + [1]) for k in range(Kc))
    s = bp.nodes(N); own = [xs_f(s[N - 1 - i]) for i in range(N)]; truth = [cut(s[N - 1 - i]) for i in range(N)]; bars, C = bar_vectors(own, Kc)
    a = lambda x: abs(float(w @ x)); err = max(abs(a(b) - a(t)) for b, t in zip(bars, truth)); gap = max(abs(a(b) - a(o)) for b, o in zip(bars, own)); tau = max(np.linalg.norm(b - o) for b, o in zip(bars, own))
    drop = sum(float(np.linalg.norm(c)) for c in C[Kc:])
    say(err < 1e-12 * max(a(t) for t in truth), f"planted centre: the constant at the series' value of the code equals the one at chebval of the cut polynomial (difference {err:.1e})")
    say(gap > 1e-3 * err or gap > 1e-6, f"planted centre: the constant at the interpolated centre differs from the one at the node's own solve by {gap:.2e} (control: they must not coincide)")
    say(tau <= drop * (1 + 1e-12), f"planted centre: |bar_i - x_i| {tau:.3e} <= the norms of the dropped terms {drop:.3e}")

def maj_converges(a, adag, b, c, d, xf, rest, k, t):
    """the worst map the constants allow, in |Y_B|-with-omega = B and ||Y_F||_w = F: B' = t xf + a B + b F + adag k s^2/2, F' = t rest + c B + d F + k s^2/2, s the largest
    ||Y||_w + |omega| over the sphere (sqrt(2 (B^2 + F^2)) when F <= B, else B + F). Is there a fixed point? (iterate from 0: monotone, bounded or not)"""
    B = F = 0.0
    for _ in range(100000):
        s = np.sqrt(2 * (B * B + F * F)) if F <= B else B + F; B1, F1 = t * xf + a * B + b * F + adag * k * s * s / 2, t * rest + c * B + d * F + k * s * s / 2
        if not B1 < 1e-3: return False
        if abs(B1 - B) <= 1e-12 * B1 and abs(F1 - F) <= 1e-12 * F1: return True
        B, F = B1, F1
    return False


# (a, b_N, bQ, c, d_N, D2, dH, |X'PF|, rest): as far_weighted_block_join.PLANTED: the D 100 constants, then cases in which only one of the terms decides
PLANTED = ((0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1e-15, 0.0), (0.02, 0.0, 2.0, 0.4, 0.1, 0.0, 0.0, 1e-16, 1e-17), (0.02, 0.8, 0.0, 0.1, 0.0, 0.9, 0.0, 1e-16, 1e-17),
           (0.02, 0.5745, 0.158, 0.1176, 0.3993, 0.1619, 0.6114, 1.8e-16, 3.4e-16), (0.02, 0.5795, 0.0345, 0.0831, 0.3648, 0.1619, 0.6114, 1.8e-16, 3.4e-16),
           (0.02, 0.58, 0.03, 0.08, 0.36, 0.16, 0.61, 1e-17, 2e-15), (0.1, 0.3, 0.1, 0.4, 0.2, 0.1, 0.3, 1e-15, 1e-17))


def check_planted():
    dag, k0 = 8.9e7, 7000.0
    for a, bN, bQ, c, dN, D2, dH, xf, rest in PLANTED:
        b, d = float(np.hypot(bN, bQ)), float(np.sqrt(dN ** 2 + D2 ** 2 + dH ** 2)); lo, hi = 0.0, 1e4
        while hi - lo > 1e-3 * hi: mid = (lo + hi) / 2; lo, hi = (mid, hi) if maj_converges(a, dag, b, c, d, xf, rest, k0, mid) else (lo, mid)
        q = dict(a=a, adag=dag, bN=bN, bQ=bQ, c=c, dN=dN, d2=D2, dH=dH, kz2=k0); t = closing(q, lambda lam, Z, C: up(max(xf, float(lam) * rest)))
        m = 0.0 if t is None else t["margin"]; tight = 0.99 * lo if b == c == 0 else 0.0; good = tight < m <= lo * (1 + 1e-3)
        say(good, f"b {b:.3f} c {c} d {d:.3f}: Z {0 if t is None else t['Z']:.4f} at lambda {0 if t is None else t['lam']:.3f}, margin {m:.2f}; the worst map keeps its fixed point to {lo:.2f} times the defects")


def check_g2():
    y = np.linspace(0, 1, 200001); worst = 0.0
    for lam in (0.05, 0.3, 0.8, 1.0, 1.5, 4.0, 20.0):
        g2 = float((np.sqrt(y * y + 1 / lam ** 2) + np.sqrt(1 - y * y)).max() ** 2); worst = max(worst, abs(float(G2(arb(lam))) / g2 - 1))
    say(worst < 1e-6, f"G^2 of the code against the maximum over y of (sqrt(y^2 + 1/lambda^2) + sqrt(1 - y^2))^2 at 7 values of lambda: worst relative difference {worst:.2e}")


def join100():
    """the constants of the D 100 certificate (data/far_weighted_join.csv, certified by far_weighted_block_join.py): this test must reproduce its margin, lambda and Z"""
    import csv
    v = {r["quantity"]: r["value"] for r in csv.DictReader(open(os.path.join(HERE, "data", "far_weighted_join.csv")))}; f = lambda k: float(v[k])  # noqa: E731
    q = dict(a=f("a"), adag=f("a_dag"), bN=f("b_N"), bQ=f("bQ"), c=f("c"), dN=f("tau_N"), d2=f("D2"), dH=f("dH"), kz2=f("KZ2")); t = closing(q, lambda lam, Z, C: up(max(f("xf"), float(lam) * f("rest"))))
    good = t is not None and abs(t["margin"] / f("margin") - 1) < 0.01 and abs(t["Z"] - f("Z")) < 2e-3 and abs(t["lam"] / f("lam") - 1) < 0.05
    say(good, f"the D 100 constants: margin {t['margin']:.3f} (the certificate's {f('margin'):.3f}), Z {t['Z']:.5f} ({f('Z'):.5f}), lambda {t['lam']:.4f} ({f('lam'):.4f})")


def check_lemma():
    """the box lemma on planted polynomials: the extremal one (largest at 1 for given node values) and an analytic function with a pole"""
    N, d = 13, 11; s = bp.nodes(N); x0 = float(s.max()); p = lambda t: np.polynomial.chebyshev.chebval(np.asarray(t, float) / x0, [0] * d + [1]); fine = np.linspace(-1, 1, 20001)
    most = float(np.abs(p(s)).max()); true = float(np.abs(p(fine)).max()); fac = 1.0 if MUTATE == "nofactor" else bp.ez_factor(d, N)
    say(true <= most * fac * (1 + 1e-12), f"degree {d} at {N} nodes, the extremal polynomial T_{d}(s/x0): sup {true:.4f} <= node maximum {most:.4f} x {fac:.4f}")
    q, rho, dd = 1.6, 2.2, 8; f = lambda t: 1.0 / (q - np.asarray(t, float)); th = np.linspace(0, 2 * np.pi, 4001); ell = (rho * np.exp(1j * th) + np.exp(-1j * th) / rho) / 2; B = float((1 / np.abs(q - ell)).max())
    lim = bp.box_from_nodes(float(np.abs(f(s)).max()), 0.0, dd, N, B, rho) if MUTATE != "nofactor" else (float(np.abs(f(s)).max()) + 2 * B * rho ** (-dd) / (rho - 1)) + 2 * B * rho ** (-dd) / (rho - 1)
    say(float(np.abs(f(fine)).max()) <= lim, f"1/(1.6 - s), N 13, d {dd}, ellipse {rho}: sup {float(np.abs(f(fine)).max()):.5f} <= {lim:.5f}")
    A = np.random.default_rng(3); worst = 0.0
    for _ in range(40):
        C_ = A.normal(size=(9, 5, 4)) + 1j * A.normal(size=(9, 5, 4)); C_ *= np.exp(-0.3 * np.arange(9))[:, None, None]; sup = bp.op2(bp.eval_matpoly(C_, fine)).max(); nodev = bp.op2(bp.eval_matpoly(C_, s)).max()
        worst = max(worst, sup / (nodev * (1.0 if MUTATE == "nofactor" else bp.ez_factor(8, N))))
    say(worst <= 1 + 1e-12, f"random complex matrix polynomials of degree 8 at 13 nodes: worst sup / (node maximum x factor) {worst:.4f}")


def check_defect():
    """the defect lemma on a planted problem: F(x; s) = A(s)(x - x*(s)), X' = (1 + Zp) A(s)^-1 (so |1 - X'F'|_* = Zp exactly), x*(s) a polynomial of degree 12, nodes carry errors, the
    centre keeps Kc terms; the bound of BoxR must be at least the true sup over s of |X'F(x0(s); s)|_*, which is (1 + Zp) |x0 - x*|_*"""
    N, Kc, Zp, lam = 13, 4, 0.8, 1.0; rng = np.random.default_rng(11); nB_, nF_ = 3, 5; n = nB_ + nF_; s = bp.nodes(N); T = np.polynomial.chebyshev.chebvander(s, N - 1)
    coef = [rng.normal(size=n) * 10.0 ** -(3 + k) for k in range(N)]; v = np.ones(n) / np.sqrt(n)
    for k in range(Kc, N): coef[k] = v * 1e-14 * 0.5 ** (k - Kc)
    xs = lambda t: sum(coef[k] * np.polynomial.chebyshev.chebval(t, [0] * k + [1]) for k in range(N)); err = rng.normal(size=(N, n)) * 1e-17; data = np.array([xs(t) for t in s]) + err
    Cd = np.array([sum(2.0 / N * T[i, k] * data[i] for i in range(N)) for k in range(N)]); Cd[0] /= 2; nB = [float(np.linalg.norm(c[:nB_])) for c in Cd]; nF = [float(np.linalg.norm(c[nB_:])) for c in Cd]
    ext = lambda a: np.concatenate([a, a[-1] * 0.3 ** np.arange(1, KMAX - N + 1)]); tt = np.linspace(-1, 1, 4001)
    x0 = lambda t: sum(Cd[k] * np.polynomial.chebyshev.chebval(t, [0] * k + [1]) for k in range(Kc))
    sup = max(max(np.linalg.norm((x0(t) - xs(t))[:nB_]), lam * np.linalg.norm((x0(t) - xs(t))[nB_:])) for t in tt) * (1 + Zp)
    R0 = (1 + Zp) * max(max(np.linalg.norm(e[:nB_]), lam * np.linalg.norm(e[nB_:])) for e in err); br = BoxR(ext(nB), ext(nF), Kc, N, R0, R0, 0.0)
    R = float(br(arb(lam), arb(Zp), arb(1e3))); say(R >= sup * (1 - 1e-12), f"planted defect: sup_s |X' F(x0(s); s)|_* = {sup:.4e} <= the box's R {R:.4e} (d {br.info['d']}, rho {br.info['rho']:.2f}, tau {br.info['tau']:.3e}, eps {br.info['eps']:.2e})")
    gn = max(max(np.linalg.norm((x0(t) - xs(t))[:nB_]), lam * np.linalg.norm((x0(t) - xs(t))[nB_:])) for t in s) * (1 + Zp)
    say(br.info["M"] >= gn * (1 - 1e-12), f"planted defect: the node bound R0 + (1 + Z + C tau) tau = {br.info['M']:.4e} >= the largest |X' F(x0(s_i); s_i)|_* at the nodes {gn:.4e}")
    say(R <= 40 * sup, f"planted defect: and the bound is not loose by more than 40: ratio {R / sup:.2f}")


def check_bump():
    """a planted bump between nodes: the Chebyshev coefficients of the nodes' interpolant give a B below the true sup (the review's flaw); the bound on the ellipse that stops at the bump's poles does not"""
    N = 13; s = bp.nodes(N); s0 = float((s[5] + s[6]) / 2); dl = 0.01; f = lambda t: 1 / (1 + ((t - s0) / dl) ** 2)  # noqa: E731
    fine = np.linspace(-1, 1, 200001); true = float(f(fine).max()); vals = [float(f(x)) for x in s]; most = max(vals)
    v_coef = bp.ell_bound(most, bp.cheb_coeff_norms(vals, abs))[0]
    z = s0 + 1j * dl; rp = float(abs(z + np.sqrt(z * z - 1))); re = 1 + (rp - 1) / 2; th = np.linspace(0, 2 * np.pi, 200001); ell = (re * np.exp(1j * th) + np.exp(-1j * th) / re) / 2
    Be = float(np.abs(f(ell)).max()); v_ell = min(bp.box_from_nodes(most, 0.0, d, N, Be, re) for d in range(1, N))
    say(v_coef < true, f"planted bump: sup {true:.4f}, the node maximum {most:.4f}, the coefficient-based bound {v_coef:.4f} lies below the sup (the flaw is planted)")
    used = v_coef if MUTATE == "interpB" else v_ell
    say(used >= true, f"planted bump: the bound from B = {Be:.4g} on the ellipse {re:.4f} (poles at {rp:.4f}) is {v_ell:.4f}, at least the sup {true:.4f}" + (" (the coefficient bound used: interpB)" if MUTATE == "interpB" else ""))


def ellipse_geometry(ea, eb, rho):
    """the ellipse in e of the box's sum of half axes rho: the least real part and the least distance to the poles -1/(2p + 1) of the factor H, p <= 140"""
    ec, h = (ea + eb) / 2, (eb - ea) / 2; th = np.linspace(0, 2 * np.pi, 20001); e = ec + h * (rho * np.exp(1j * th) + np.exp(-1j * th) / rho) / 2
    poles = -1.0 / (2 * np.arange(0, 141) + 1.0); return float(e.real.min()), float(np.abs(e[:, None] - poles[None, :]).min()), float(np.abs(1 + 2 * 0 + e).min())


def check_ellipse():
    ea, eb = 1 / 173, 1 / 98; rr = []
    for rho in (RHOG, 7.3):
        mr, dp, _ = ellipse_geometry(ea, eb, rho); rr.append(mr); print(f"     the ellipse rho {rho}: least Re e' {mr:.5f}, least distance to a pole of H {dp:.5f}")
    say(rr[0] > 0 and rr[1] < 0, f"the ellipse rho {RHOG} stays in Re e' > 0 and rho 7.3 does not (control)")


def check():
    check_g2(); check_planted(); join100(); check_lemma(); check_defect(); check_bars(); check_bump(); check_ellipse()
    print("exit", 0 if ok_all[0] else 1); return 0 if ok_all[0] else 1


# ---------------------------------------------------------------- the acceptance run on one piece
def box():
    """--ea= --eb= --N= --Ks= --J= --M= --Jc= --Mc= --M2q= --cap= --d2= --start= --tmp= [--out=]: as far_box_plan.box_run, with the centre's whole weighted vector (block and the rows outside it), the test above"""
    ea, eb, N = float(KW["ea"]), float(KW["eb"]), int(KW["N"]); global RHOG
    if "rhog" not in KW: t_ = (ea + eb) / (eb - ea); RHOG = min(10.0, 0.97 * (t_ + math.sqrt(t_ * t_ - 4)) / 2)
    J, M = int(KW.get("J", 60)), int(KW.get("M", 21)); Jc, Mc = int(KW.get("Jc", J)), int(KW.get("Mc", M + 4)); Ks = [int(v) for v in str(KW.get("Ks", "4,5,6")).split(",")]
    Kx = int(KW["Kx"]) if "Kx" in KW else None
    check_lemma(); check_defect()
    if not ok_all[0]: print("the planted checks of the lemmas failed: exit 1"); return 1
    if MUTATE == "inverse0": Ks = [1]
    if MUTATE == "center": Kx = 1
    M2q, cap, d2 = int(KW.get("M2q", 160)), float(KW.get("cap", 0.19)), float(KW.get("d2", 0.08)); os.makedirs(KW["tmp"], exist_ok=True); dims = dict(M2=M + 8, Lm=M + 8, N1=J + 6); NB = [0]
    def vec_full(P):
        W = P.W; rb, rf = W.rb, W.rf; L = (P.fl.Y.shape[1] - 1) // 2; y = lambda r: W.wr[r] * P.fl.Y[W.mt.jr[r], L + W.mt.mr[r]]  # noqa: E731
        B = np.append(y(rb), P.fl.w); NB[0] = len(B); return np.concatenate([B, y(rf)])
    bp.vec_of = vec_full; pc = bp.Piece(ea, eb, N, J, M, Jc, Mc, KW["start"], KW["tmp"], ()); nf = {}
    def sink(kind, i, f, e, r, dt): print(f"{kind} {i} e {e:.9f} D {2 + 1 / e:.4f} |R| {r:.1e} {dt:.0f} s", flush=True); nf[i] = (f, e)
    pc.run(sink); nodes_ = []; CX = []; Tk_ = np.polynomial.chebyshev.chebvander(bp.nodes(N), N - 1); Kb = Kx if Kx is not None else max(Ks)
    own_xv = [vec_full(bp.Pt(nf[i][0], J, M, **dims)) for i in range(N)]; bars = make_bars([nf[i][0] for i in range(N)], Kb, KW["tmp"])
    for i in range(N):
        b = bp.BoxData(bars[i], J, M, dims); nodes_.append(b); j = N - 1 - i
        for k in range(max(Ks)): CX[k:k + 1] = [(CX[k] if k < len(CX) else 0) + 2.0 / N * Tk_[j, k] * b.X]
        b.X = None
    CX[0] = CX[0] / 2; n = nodes_[0].Mw.shape[0] - 1; wB = nodes_[0].wB; desc = lambda L: L[::-1]; Cx = bp.cheb_coeffs(desc(own_xv)); nb = NB[0]
    nB0 = np.array([np.linalg.norm(c[:nb]) for c in Cx]); nF0 = np.array([np.linalg.norm(c[nb:]) for c in Cx]); xn = np.hypot(nB0, nF0); floor = float(np.median(xn[len(xn) // 2:]))
    clean = [k for k in range(len(xn)) if xn[k] > 5 * floor]; ks = max(clean) if clean else 0; rat = [xn[k + 1] / xn[k] for k in range(1, ks)] or [0.1]; q = float(np.exp(np.mean(np.log(rat[-3:]))))
    def model(a_):
        """the coefficient norms to KMAX: measured to the last one above the float64 noise floor of x, then the geometric continuation (*extrapolated*)"""
        out = list(a_[:ks + 1]); out += [out[-1] * q ** j for j in range(1, KMAX - ks)]; return np.array(out)
    nB, nF = model(nB0), model(nF0); out = dict(ea=ea, eb=eb, N=N, J=J, M=M, Jc=Jc, Mc=Mc, M2q=M2q, cap=cap, q_fit=q, x_floor=floor, ks=ks, nB=list(nB0), nF=list(nF0), K=[])
    dv = [b.xv - o for b, o in zip(nodes_, own_xv)]; tm = max(max(np.linalg.norm(d[:nb]), np.linalg.norm(d[nb:])) for d in dv); tsum = float(np.maximum(nB0, nF0)[Kb:N].sum())
    say(tm <= tsum * (1 + 1e-9) + 1e-300, f"the interpolated centre ({Kb} terms) is {tm:.2e} from the nodes' own solves at lambda 1; the norms of the dropped terms sum to {tsum:.2e}"); out.update(Kb=Kb, tau_meas=tm, tau_sum=tsum)
    cd_info = {}
    for key, att, nm in (("c", "Dc", "cN"), ("dN", "Dd", "dNn")):
        most_ = max(getattr(b, nm) for b in nodes_); cn = bp.cheb_coeff_norms(desc([getattr(b, att) for b in nodes_]), bp.opn); v, d, rho, B, eps = ell_g(most_, cn, N); cd_info[key] = v
    for b in nodes_: b.Dc = b.Dd = None
    T = lambda s_, K: np.polynomial.chebyshev.chebvander(np.array([s_]), K - 1)[0]; sh = lambda e: 2 * (e - ea) / (eb - ea) - 1
    if "defects" in KW:
        dd = json.load(open(KW["defects"])); rnode, rrest = max(dd["node"]), max(dd["rest"]); rsrc = f"{KW['defects']}: max over {len(dd['node'])} nodes"
        if len(dd["node"]) != N: print(f"FAIL --defects has {len(dd['node'])} nodes, the piece {N}"); return 1
    else: rnode, rrest, rsrc = bp.R_NODE, bp.R_REST, "D 100 values of far_box_plan (not measured for this box)"
    out.update(Bg=BG, rhog=RHOG, B_source="H_g: B = Bg x the node maximum on the ellipse rhog (hypothesis)" if BG is not None else "the interpolant's coefficients (not rigorous: the review's flaw)")
    print(f"B on the ellipse: {out['B_source']}" + (f", Bg {BG:.3g}, rhog {RHOG}" if BG is not None else ""), flush=True)
    print(f"R_NODE {rnode:.3e} R_REST {rrest:.3e}: {rsrc}", flush=True); out.update(R_NODE=rnode, R_REST=rrest, R_source=rsrc)
    variants = [(K, Kb, "base") for K in Ks]
    if KW.get("controls") == "1": variants += [(1, 1, "inverse0")] + [(K, 1, "center") for K in Ks]
    for K, Kc, label in variants:
        XK = lambda e: sum(T(sh(e), K)[k] * CX[k] for k in range(K)); per = []; fa, fb = [], []
        for bd in nodes_:
            v, Xw, G = bp.eval_K(bd, XK(bd.e), wB, n); per.append(v); fa.append(np.eye(n + 1) - Xw @ bd.Mw); fb.append(G)
        most = {k: max(p[k] for p in per) for k in per[0]}; sup = {}
        for key, f in (("a", fa), ("bN", fb)):
            cn = bp.cheb_coeff_norms(desc(f), bp.opn); sup[key] = ell_g(most[key], cn, N)[0]
        del fa, fb
        adag = most["a_dag"] * bp.ez_factor(K - 1, NSIM or N) if K - 1 < (NSIM or N) else np.inf; kz2 = max(b.kz2 for b in nodes_); dH = max(b.dH for b in nodes_)
        if BG is not None: kz2, dH = ell_g(kz2, None, N)[0], ell_g(dH, None, N)[0]
        bq = [per[i]["a_dag"] * np.sqrt(2) * min(op * np.exp(-g * (M2q + 1 - M)) for op, g in zip(bd.ops, bp.SIGS) if g <= cap + 1e-12) for i, bd in enumerate(nodes_)]; bQ = max(bq) * bp.ez_factor(K - 1, NSIM or N)
        if BG is not None: bQ = ell_g(bQ, None, N)[0]
        a = sup["a"] + adag * 4.06e-10; bN = sup["bN"] + adag * 3.93e-10; c = cd_info["c"] + bp.LOSS["c_add"]; dN = cd_info["dN"] + bp.LOSS["d_add"]
        qd = dict(a=a, adag=adag, bN=bN, bQ=bQ, c=c, dN=dN, d2=d2, dH=dH, kz2=kz2); br = BoxR(nB, nF, Kc, N, rnode, rrest, a); t = closing(qd, br)
        rec = dict(variant=label, K=K, Kc=Kc, R_NODE=rnode, R_REST=rrest, R_source=rsrc, R_allowed=None if t is None else t["R"] * t["margin"], **qd, closes=bool(t is not None and t["ok"]), test=None if t is None else {k: v for k, v in t.items() if k != "arb"}, defect=br.info)
        out["K"].append(rec); print(json.dumps(rec, default=float), flush=True)
    if "out" in KW:
        with open(KW["out"], "a") as fh: fh.write(json.dumps(out, default=float) + "\n")
    good = any(r["closes"] for r in out["K"] if r["variant"] == "base"); ctl = [r for r in out["K"] if r["variant"] != "base"]
    for r in ctl: say(not r["closes"], f"control {r['variant']} K {r['K']} Kc {r['Kc']}: does not close")
    print("closes for K =", [r["K"] for r in out["K"] if r["closes"] and r["variant"] == "base"], "exit", 0 if good and ok_all[0] else 1); return 0 if good and ok_all[0] else 1


if __name__ == "__main__":
    sys.exit(check() if POS and POS[0] == "check" else box() if POS and POS[0] == "box" else print(__doc__) or 2)
