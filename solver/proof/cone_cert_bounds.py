#!/usr/bin/env python3
"""Float64 sample tests of the bounds that proof/EXISTENCE_CONE.md (#1335) lists (stage 2). Numerical evidence only:
every quantity is a sample of a supremum, taken on the boundary of an ellipse (the maximum principle), and a bound that
passes here is not thereby certified.

    python3 cone_cert_bounds.py a_norm|profile|divs|ell1|volterra|riccati|ident|all [--eta=0.215] [--seed=1]
                                [--json=PATH] [--mutate=NAME]

Each mode exits 0 when every sample lies within its bound and 1 with a FAIL line otherwise.

  a_norm    B1   sup|A_p f| <= sup|f| / (p + 1) on E_eta, p in {0, 1, 2, k - 2, k/2 - 1, k - 1, k} for several real k
  profile   B5   shell profiles: p_{A_p f}(xi) <= xi^-(p+1) int_0^xi t^p p_f(t) dt
  divs      B6   f(0) = 0: p_{f/s}(xi) <= p_f(xi) / (xi m), m = min over the boundary of E of |s|
  ell1      B3   |f_m| <= 2 exp(-m eta') sup_{E_eta'}|f| and the l1 constant C*_a
  volterra  B4c  Lemma 18(c) at real j, l, planted: y = A_j[g - l c y] with a known y
  riccati   B4b  Lemma 18(b), planted: a known solution of the Riccati equation
  ident     S2   the hat identities of section 2 and the linearization of section 5.1 against finite differences of
                 cone_core.Cone.N at real k

--mutate=NAME: div10 (every bound divided by 10), norm (1/(p+1) replaced by 1/(p+2) in a_norm and profile),
nosign (ident: the (k/2 - 1) division term of N_q dropped from the linearization), cterm (ident: one coefficient of the
linearization changed by 1e-6 relative). Each must make its mode exit 1; a mode a mutation does not touch exits as usual.
Needs numpy and scipy; the ident mode imports solver/rt/cone_core.py."""
import json
import os
import sys

import numpy as np
from numpy.polynomial import chebyshev as ch
from scipy.special import roots_jacobi

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "rt"))

SC, H = 0.4, 0.65
KS = (2.0, 1.8, 1.46, 1.2, 1.05)
MUT = None
FAILS = []
RESULTS = {}


def arg(name, default):
    for a in sys.argv[1:]:
        if a.startswith("--" + name + "="):
            return type(default)(a.split("=", 1)[1])
    return default


def boundary(eta, xi=1.0, n=1500):
    th = np.linspace(0, np.pi, n)
    return xi * (SC + H * np.cosh(eta + 1j * th))


def cheb_eval(c, s):
    return ch.chebval((s - SC) / H, c)


def rand_f(rng, rate):
    """Chebyshev coefficients with random signs, decaying like exp(-rate m); analytic on E_rate and no larger."""
    m = np.arange(60)
    return rng.standard_normal(60) * np.exp(-rate * m) * rng.uniform(0.3, 1.0, 60)


def Ap(c, s, p):
    """A_p f(s) = int_0^1 th^p f(th s) dth, by Gauss-Jacobi (exact for the polynomial f); s an array."""
    N = len(c) // 2 + 4
    x, w = roots_jacobi(N, 0.0, p)
    th = (1 + x) / 2
    out = np.zeros(len(s), dtype=complex)
    for t, wt in zip(th, w):
        out += wt * cheb_eval(c, t * s)
    return out / 2 ** (p + 1)


def fail(label, msg):
    FAILS.append(label)
    print(f"FAIL {label}: {msg}")


def check(label, worst, what):
    """worst = max over samples of (sample / bound); must be <= 1 + 1e-9."""
    ok = worst <= 1 + 1e-9
    RESULTS[label] = {"max_ratio": float(worst), "what": what}
    print(f"{'ok  ' if ok else 'FAIL'} {label}: largest sample/bound {worst:.6f} ({what})")
    if not ok:
        FAILS.append(label)


def scale():
    return 0.1 if MUT == "div10" else 1.0


def ps_for(k):
    return [0.0, 1.0, 2.0, k - 2, k / 2 - 1, k - 1, k]


def a_norm(eta, rng):
    worst = 0.0
    sb = boundary(eta)
    for k in KS:
        for p in ps_for(k):
            wp = 0.0
            for rate in (0.25, 0.3, 0.5, 1.0, 2.0):
                for _ in range(8):
                    c = rand_f(rng, rate)
                    c[0] = rng.standard_normal()
                    fs = np.abs(cheb_eval(c, sb)).max()
                    a = np.abs(Ap(c, sb, p)).max()
                    bound = scale() * fs / (p + (2.0 if MUT == "norm" else 1.0))
                    wp = max(wp, a / bound)
            const = np.zeros(2)
            const[0] = 1.0
            a = np.abs(Ap(const, sb, p)).max()
            wp = max(wp, a / (scale() / (p + (2.0 if MUT == "norm" else 1.0))))
            worst = max(worst, wp)
    check("B1_a_norm", worst, "sup|A_p f| / (sup|f|/(p+1)), 5 k, 7 exponents, 41 functions each; f = 1 gives 1")


def shell_profile(c, eta, xis, nq=900):
    out = []
    for xi in xis:
        out.append(np.abs(cheb_eval(c, boundary(eta, xi, nq))).max())
    return np.maximum.accumulate(np.array(out))


def profile(eta, rng):
    worst = 0.0
    xis = np.linspace(0.0, 1.0, 241)[1:]
    for k in (2.0, 1.46, 1.05):
        for p in (0.0, 1.0, k - 2, k / 2 - 1, k):
            for rate in (0.3, 0.6):
                for _ in range(4):
                    c = rand_f(rng, rate)
                    pf = shell_profile(c, eta, xis)
                    # sup over the filled shell: the maximum over all smaller shells (maximum principle)
                    cA = None
                    sA = np.array([np.abs(Ap(c, boundary(eta, xi, 600), p)).max() for xi in xis])
                    pA = np.maximum.accumulate(sA)
                    dx = xis[1] - xis[0]
                    edges = np.r_[0.0, xis]
                    # upper Riemann sum of int t^p p_f (p_f is nondecreasing): value at the right end of each cell
                    cell = pf * (edges[1:] ** (p + 1) - edges[:-1] ** (p + 1)) / (p + 1)
                    up = np.cumsum(cell) / xis ** (p + 1)
                    q = 2.0 if MUT == "norm" else 1.0
                    up = up * (p + 1) / (p + q)
                    worst = max(worst, (pA / (scale() * up)).max())
    check("B5_profile_A", worst, "p_{A_p f}(xi) / (xi^-(p+1) int_0^xi t^p p_f), 241 shells")


def divs(eta, rng):
    th = np.linspace(0, np.pi, 200001)
    m = np.abs(SC + H * np.cosh(eta + 1j * th)).min()
    RESULTS["B6_m"] = {"m": float(m), "one_over_m": float(1 / m), "what": "min over the boundary of E of |s|"}
    print(f"     B6 m = {m:.6f}, 1/m = {1 / m:.4f}")
    worst = 0.0
    xis = np.linspace(0.05, 1.0, 20)
    for rate in (0.3, 0.6, 1.0):
        for _ in range(20):
            c = rand_f(rng, rate)
            f0 = cheb_eval(c, np.array([0.0]))[0]
            c = c.copy()
            c[0] -= f0
            pf = shell_profile(c, eta, xis)
            for xi, p in zip(xis, pf):
                q = np.abs(cheb_eval(c, boundary(eta, xi, 1500)) / boundary(eta, xi, 1500)).max()
                worst = max(worst, q / (scale() * p / (xi * m)))
    check("B6_divs", worst, "sup_{xi dE}|f/s| / (p_f(xi)/(xi m)), f(0) = 0")


def ell1(eta, rng):
    ea = 0.22
    worst, worstc = 0.0, 0.0
    sb = boundary(ea)
    Ca = 1 + 2 * sum(np.exp(-m * ea) * np.cosh(m * eta) for m in range(1, 1200))
    Cb = 2 / (1 - np.exp(-(ea - eta)))
    for rate in (ea + 1e-3, 0.3, 0.6):
        for _ in range(30):
            c = rand_f(rng, rate)
            sup = np.abs(cheb_eval(c, sb)).max()
            m = np.arange(1, len(c))
            worst = max(worst, (np.abs(c[1:]) / (scale() * 2 * np.exp(-m * ea) * sup)).max())
            l1 = np.abs(c) @ np.cosh(np.arange(len(c)) * eta)
            worstc = max(worstc, l1 / (scale() * Ca * sup))
    RESULTS["B3_constants"] = {"C_a_series": float(Ca), "C_a_closed_form": float(Cb)}
    check("B3_coeff", worst, "|f_m| / (2 exp(-m eta_a) sup_{E_a}|f|)")
    check("B3_l1", worstc, "||f||_{l1,eta*} / (C*_a sup_{E_a}|f|), C*_a = %.4f (closed-form bound %.4f)" % (Ca, Cb))
    if Ca > Cb:
        fail("B3_constants", "series above its closed form")


def vol_norm(f, s):
    return np.abs(f(s)).max()


def volterra(eta, rng):
    """Lemma 18(c), real (j, l): y = A_j[g - l c y], c = s chat. y_true and chat polynomials; g follows from them."""
    sb = boundary(eta)
    worst = 0.0
    rows = []
    for k in (2.0, 1.46, 1.2):
        for j, l in ((k - 2, k), (k / 2 - 1, k / 2), (k, k - 1)):
            for gam in (0.5, 2.0):
                chat = rng.standard_normal(4) * 0.3
                chat[0] = gam
                ytrue = rng.standard_normal(5) * 0.5
                dlt = rng.standard_normal(5) * np.exp(-0.5 * np.arange(5))
                # a = exp int chat on E, G_a = ||a|| ||1/a||, ||c|| = sup |s chat|
                ci = ch.Chebyshev(chat, domain=[SC - H, SC + H])
                # chat as a function of s on E; int_0^s chat via cheb integration of the polynomial
                ic = ci.integ(lbnd=0.0)
                a = np.exp(ic(sb))
                Ga = np.abs(a).max() * np.abs(1 / a).max()
                cn = np.abs(sb * ci(sb)).max()
                # g = (s d/ds + j + 1) ytrue + l c ytrue, evaluated pointwise (exact, not polynomial in Chebyshev basis)
                yt = ch.Chebyshev(ytrue, domain=[SC - H, SC + H])
                dyt = yt.deriv()

                def g(s, yt=yt, dyt=dyt, ci=ci, j=j, l=l):
                    return s * dyt(s) + (j + 1) * yt(s) + l * s * ci(s) * yt(s)

                # residual of ytilde = ytrue + dlt:  A_j[g - l c ytilde] - ytilde
                yd = ch.Chebyshev(ytrue + dlt, domain=[SC - H, SC + H])
                N = 40
                x, w = roots_jacobi(N, 0.0, j)
                th = (1 + x) / 2
                res = np.zeros(len(sb), dtype=complex)
                for t, wt in zip(th, w):
                    s2 = t * sb
                    res += wt * (g(s2) - l * s2 * ci(s2) * yd(s2))
                res = res / 2 ** (j + 1) - yd(sb)
                resn = np.abs(res).max()
                err = np.abs(ch.Chebyshev(dlt, domain=[SC - H, SC + H])(sb)).max()
                bound = scale() * resn * (1 + l * cn * Ga ** l / (j + 1))
                rows.append((k, j, l, gam, err, resn, bound))
                worst = max(worst, err / bound)
    RESULTS["B4c_rows"] = [dict(zip(("k", "j", "l", "gamma", "true_error", "residual", "bound"), map(float, r))) for r in rows]
    tight = max(r[4] / (r[5] * (1 + r[2] * 0)) for r in rows)
    check("B4c_volterra", worst, "||y - y~|| / (||res|| (1 + l||c|| G_a^l/(j+1))), 18 planted cases; "
          "largest ||y-y~||/||res|| = %.3f" % tight)


def riccati(eta, rng):
    """Lemma 18(b), planted: choose chat, Psi and set W so that chat solves chat = A1[W(1+c) - (2/k) s Psi^2 - s chat^2]."""
    sb = boundary(eta)
    dom = [SC - H, SC + H]
    worst = 0.0
    rows = []
    for k in (2.0, 1.46):
        for amp in (0.05, 0.3):
            ch_t = ch.Chebyshev(rng.standard_normal(5) * amp * np.exp(-0.4 * np.arange(5)), dom)
            Ps = ch.Chebyshev(rng.standard_normal(5) * amp * np.exp(-0.4 * np.arange(5)), dom)
            dch = ch_t.deriv()
            # (s d/ds + 2) chat = W (1 + s chat) - (2/k) s Psi^2 - s chat^2
            def W(s):
                return (s * dch(s) + 2 * ch_t(s) + (2 / k) * s * Ps(s) ** 2 + s * ch_t(s) ** 2) / (1 + s * ch_t(s))

            pert = ch.Chebyshev(rng.standard_normal(5) * 1e-3 * np.exp(-0.4 * np.arange(5)), dom)
            y = ch_t + pert
            x, w = roots_jacobi(60, 0.0, 1.0)
            th = (1 + x) / 2

            def A1(fun, s):
                out = np.zeros(len(s), dtype=complex)
                for t, wt in zip(th, w):
                    out += wt * fun(t * s)
                return out / 4

            def F(s):
                return W(s) + s * (W(s) * y(s) - (2 / k) * Ps(s) ** 2 - y(s) ** 2)

            d = A1(F, sb) - y(sb)
            dn = np.abs(d).max()
            kap = lambda s: W(s) - 2 * y(s)
            # Gamma = exp int_0^s kappa, int by Gauss-Legendre along the segment
            xl, wl = np.polynomial.legendre.leggauss(60)
            tl = (1 + xl) / 2
            ik = np.zeros(len(sb), dtype=complex)
            for t, wt in zip(tl, wl):
                ik += wt * kap(t * sb)
            ik = ik * sb / 2
            Gam = np.exp(ik)
            G = np.abs(Gam).max() * np.abs(1 / Gam).max()
            kn = np.abs(kap(sb)).max()
            sbar = np.abs(sb).max()
            A = dn * (1 + sbar * kn * G / 3)
            B = sbar * G / 3
            err = np.abs(pert(sb)).max()
            cond = 4 * A * B
            rows.append((k, amp, err, 2 * A, cond))
            if cond >= 1:
                fail("B4b_cond", f"4AB = {cond:.3g} not below 1 (k {k}, amp {amp})")
            worst = max(worst, err / (scale() * 2 * A))
    RESULTS["B4b_rows"] = [dict(zip(("k", "amp", "true_error", "two_A", "four_AB"), map(float, r))) for r in rows]
    check("B4b_riccati", worst, "||chat - y|| / (2A), 4 planted cases, all 4AB < 1: " + ", ".join("%.2g" % r[4] for r in rows))


# --------------------------------------------------------------------------------------------- ident
def ident(eta, rng):
    import cone_core as cc

    worst_h, worst_l, worst_fd = 0.0, 0.0, 0.0
    for D in (4.0, 3.46, 3.2):
        n = 36
        C = cc.Cone(D, n)
        k, s = C.k, C.s
        q = 0.3 * np.sin(2 * s) + 0.1 + 0.2 * s ** 2
        W = 0.5 * np.cos(s) - 0.2 + 0.3 * s
        f = C.cone_funcs(q, W)
        g = lambda name: f[name].v
        Psi, chat, c, chi, beta, Z, Mh = g("Psi"), g("chat"), g("c"), g("chi"), g("beta"), g("Z"), g("M")
        kap = W - 2 * chat
        c1 = 1 + c
        A0, A1, Dm = C.A0, C.A1, C.Dm
        Ak1 = C.A(k - 1.0)
        chihat = A0 @ (kap * chi)
        bh = Ak1 @ ((k - 1) * chihat - k * chat * beta)
        G = beta * Psi - c1 * Z
        hats = [np.abs(chihat - (chi - 1) / s).max(), np.abs(bh - (beta - 1) / s).max(),
                np.abs(Dm @ Z - (k / 2) * G / s).max(), np.abs(Dm @ Psi - (q - 2 * Psi) / s).max()]
        bp = (k - 1) * (chihat - bh) - k * chat * beta
        cp = W * c1 - (2 / k) * s * Psi ** 2 - chat * c1
        Nq, NW = C.N(q, W)
        Nq2 = (k / 2) * (bp * Psi + bh * (q - 2 * Psi) - cp * Z - (k / 2) * chat * G) + (k / 2 - 1) * ((q - 2 * Psi) / s - (k / 2) * G / s)
        hats += [np.abs(Dm @ beta - bp).max(), np.abs(Nq.v - Nq2).max()]
        worst_h = max(worst_h, max(hats) / 1e-10)
        # linearization of section 5.1 against central differences of N
        dq = np.cos(3 * s) * 0.4 + 0.2
        dW = np.sin(s) * 0.3 - 0.1 * s
        hh = 1e-5
        Np, Wp = C.N(q + hh * dq, W + hh * dW)
        Nm, Wm = C.N(q - hh * dq, W - hh * dW)
        fdq, fdW = (Np.v - Nm.v) / (2 * hh), (Wp.v - Wm.v) / (2 * hh)
        # section 5.1
        dPsi = A1 @ dq
        L_c = np.eye(C.n1) - A1 @ np.diag(s * kap)
        dchat = np.linalg.solve(L_c, A1 @ (c1 * dW - (4 / k) * s * Psi * dPsi))
        S0 = C.SA0
        dchi = chi * (S0 @ (dW - 2 * dchat))
        Ak2 = C.Ak2
        Lb = np.eye(C.n1) + k * Ak2 @ np.diag(c)
        dbeta = np.linalg.solve(Lb, Ak2 @ ((k - 1) * dchi - k * beta * s * dchat))
        Ah = C.Akh
        y = Psi * dbeta + beta * dPsi - Z * s * dchat
        Lz = np.eye(C.n1) + (k / 2) * Ah @ np.diag(c)
        dZ = np.linalg.solve(Lz, (k / 2) * Ah @ y)
        dF = (2 * Psi * beta / chi) * dPsi + (Psi ** 2 / chi) * dbeta - (Psi ** 2 * beta / chi ** 2) * dchi
        Lm = np.eye(C.n1) + (k - 1) * C.Akk @ np.diag(c)
        dM = np.linalg.solve(Lm, C.Akk @ ((2 / k) * dF - (k - 1) * Mh * s * dchat))
        dchihat = A0 @ (kap * dchi + chi * (dW - 2 * dchat))
        dbh = Ak1 @ ((k - 1) * dchihat - k * chat * dbeta - k * beta * dchat)
        dbp = (k - 1) * (dchihat - dbh) - k * chat * dbeta - k * beta * dchat
        dcp = c1 * (dW - dchat) + (W - chat) * s * dchat - (4 / k) * s * Psi * dPsi
        dG = y - c1 * dZ
        coef = (1 + 1e-6) if MUT == "cterm" else 1.0
        dNq = (k / 2) * (Psi * dbp + bp * dPsi + (q - 2 * Psi) * dbh + bh * (dq - 2 * dPsi) - Z * dcp - cp * dZ
                         - (k / 2) * (chat * dG + G * dchat) * coef)
        if MUT != "nosign":
            dNq = dNq + (k / 2 - 1) * ((dq - 2 * dPsi) / s - (k / 2) * dG / s)
        dNW = -2 * Psi * dZ - 2 * Z * dPsi + k * (k - 1) * (Mh * dchi + chi * dM)
        Nq_j, NW_j = C.N(q, W, True)
        dv = np.r_[dq, dW]
        jq, jW = Nq_j.j @ dv, NW_j.j @ dv
        el = max(np.abs(dNq - jq).max() / np.abs(jq).max(), np.abs(dNW - jW).max() / np.abs(jW).max())
        efd = max(np.abs(jq - fdq).max() / np.abs(fdq).max(), np.abs(jW - fdW).max() / np.abs(fdW).max())
        RESULTS[f"ident_D{D}"] = {"hat_max": float(max(hats)), "lin_vs_exact_jacobian_rel": float(el),
                                  "exact_jacobian_vs_central_diff_rel": float(efd)}
        print(f"     D {D}: hat identities max {max(hats):.2e}; section 5.1 vs exact Jacobian rel {el:.2e}; "
              f"exact Jacobian vs central differences (h 1e-5) rel {efd:.2e}")
        worst_l = max(worst_l, el / 1e-9)
        worst_fd = max(worst_fd, efd / 1e-6)
    check("S2_hat_identities", worst_h, "max over D 4, 3.46, 3.2 of the 6 residuals / 1e-10")
    check("S51_linearization", worst_l, "section 5.1 against cone_core's exact Jacobian, relative difference / 1e-9")
    check("S51_jacobian_fd", worst_fd, "cone_core's exact Jacobian against central differences, relative difference / 1e-6")


MODES = {"a_norm": a_norm, "profile": profile, "divs": divs, "ell1": ell1, "volterra": volterra, "riccati": riccati,
         "ident": ident}


def main():
    global MUT
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    for a in sys.argv[1:]:
        if a.startswith("--mutate="):
            MUT = a.split("=", 1)[1]
    if not args or args[0] not in list(MODES) + ["all"]:
        print(__doc__)
        sys.exit(2)
    eta, seed = arg("eta", 0.215), arg("seed", 1)
    rng = np.random.default_rng(seed)
    for name in (list(MODES) if args[0] == "all" else [args[0]]):
        MODES[name](eta, rng)
    js = arg("json", "")
    if js:
        import flint

        RESULTS["_meta"] = {"eta": eta, "seed": seed, "mutate": MUT, "python_flint": flint.__version__ if hasattr(flint, "__version__") else "",
                            "numpy": np.__version__}
        with open(js, "w") as fh:
            json.dump(RESULTS, fh, indent=1, sort_keys=True)
    if FAILS:
        print("FAIL:", ", ".join(FAILS))
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
