"""Fits of the accumulation laws of the eps_n computed by embedded_eps_n.py, through solver/proof/la.py (double-double
least squares, rounded once to float64; the 50-digit data are rounded once to float64 as well).

  BGP's equation (arXiv:2412.01563, Theorem 1.1): eps_n = alpha/(n pi) [1 + o(1)], alpha = arccosh(1/sqrt(1+9 gamma)).
    theta_n = alpha/eps_n = n pi + phase(n); the prefactor of the 1/n law is P = lim n eps_n, which the theorem puts at alpha/pi.
  chi(2) normal form (Malomed-Wagenknecht-Champneys-Pearce, arXiv:nlin/0505012): eps_n = C n^(-6/5) (Bohr-Sommerfeld C = 3.27, Eq. 37;
    regression 6e-5 + 2.8247 n^(-6/5) on 50 <= n <= 140, Eq. 38).

  python3 fit_eps_laws.py selftest                      planted fits with their controls (exit 1 on failure)
  python3 fit_eps_laws.py bgp bgp_roots.json
  python3 fit_eps_laws.py normal roots_a.json [roots_b.json ...]
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "proof"))
import la  # noqa: E402     double-double least squares (multidouble, requirements-dd.txt)
import mpmath as mp  # noqa: E402

mp.mp.dps = 60


def lsq(X, y):
    """least squares through la.lstsq on column-normalised X; returns (coefficients, relative residual max, cond)"""
    s = np.abs(X).max(0)
    r = la.lstsq(X / s, y, cov=False)
    c = r.x / s
    return c, float(np.max(np.abs(r.resid) / np.abs(y))), r.cond


def fit_series(n, y, qs):
    """y_n = c_0 + sum_j c_j n^(-q_j): coefficients, max relative residual, cond"""
    X = np.column_stack([np.ones_like(n)] + [n ** (-q) for q in qs])
    return lsq(X, y)


def fit_power(n, eps, p, qs):
    """eps_n n^p = C (1 + sum a_j n^(-q_j)): the linear coefficients (C, C a_1, ...) of fit_series"""
    return fit_series(n, eps * n ** p, qs)


# ---------------------------------------------------------------- planted tests
def planted_bgp(gamma="-1/18"):
    from fractions import Fraction
    g = float(Fraction(gamma))
    alpha = mp.acosh(1 / mp.sqrt(1 + 9 * mp.mpf(Fraction(gamma).numerator) / Fraction(gamma).denominator))
    P = alpha / mp.pi
    n = np.arange(5, 40, dtype=float)
    # synthetic eps_n from a known prefactor and phase law theta_n = n pi + 1.19/n - 0.4/n^3 (exact in mpmath)
    eps = [alpha / (mp.pi * int(k) + mp.mpf("1.19") / int(k) - mp.mpf("0.4") / int(k) ** 3) for k in n]
    y = np.array([float(k * e) for k, e in zip(n, eps)])
    c, res, cond = fit_series(n, y, [2, 4, 6, 8, 10])
    return float(P), c[0], res, cond


def planted_normal(C=3.1234, exps=(0.4, 0.8), coeffs=(0.31, -0.12), p=1.2):
    n = np.arange(5, 61, dtype=float)
    eps = np.array([float(mp.mpf(C) * mp.mpf(int(k)) ** (-mp.mpf(p)) * (1 + sum(mp.mpf(a) * mp.mpf(int(k)) ** (-mp.mpf(q)) for a, q in zip(coeffs, exps))))
                    for k in n])
    return n, eps


def selftest():
    ok = True

    def check(name, cond, detail=""):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'ok  ' if cond else 'FAIL'} {name} {detail}")

    P, Pfit, res, cond = planted_bgp()
    check("planted BGP law: prefactor recovered to 1e-12 (n eps_n -> alpha/pi, corrections n^-2 .. n^-10)",
          abs(Pfit - P) < 1e-12 * P, f"planted {P:.15f} fit {Pfit:.15f} resid {res:.1e} cond {cond:.1e}")
    n, eps = planted_normal()
    c, res, cond = fit_power(n, eps, 1.2, [0.4, 0.8])
    check("planted normal-form law, right family: C recovered to 1e-10", abs(c[0] - 3.1234) < 1e-10 * 3.1234,
          f"fit {c[0]:.12f} resid {res:.1e} cond {cond:.1e}")
    c2, res2, _ = fit_power(n, eps, 1.2, [1.0, 2.0])
    check("control: the wrong correction family leaves a residual above 1e-7 (the fit does not pretend)", res2 > 1e-7, f"resid {res2:.1e}, C = {c2[0]:.6f}")
    n, eps11 = planted_normal(p=1.1, coeffs=(0.31, -0.12))
    c3, res3, _ = fit_power(n, eps11, 1.2, [0.4, 0.8])
    check("control: planted exponent -1.1 under a -6/5 fit leaves a residual above 1e-5", res3 > 1e-5, f"resid {res3:.1e}")
    # calibration of the quoted spread: planted truth from one family, fitted with the others (the spread is what a reader may expect)
    kk = np.arange(20, 146, dtype=float)
    ee = np.array([float(mp.mpf("2.74") * mp.mpf(int(x)) ** -1.2 * (1 + mp.mpf("-0.23") * mp.mpf(int(x)) ** -0.8 + mp.mpf("1.04") * mp.mpf(int(x)) ** -1
                                                                      + mp.mpf("0.77") * mp.mpf(int(x)) ** -2)) for x in kk])
    got = {}
    for name, qs in FAMILIES.items():
        c, res, cond = try_fit(kk, ee, 1.2, qs)
        got[name] = c[0] if c is not None else None
    ok_planted = [abs(v - 2.74) for v in got.values() if v is not None]
    check("planted truth C = 2.74 (corrections n^-0.8, n^-1, n^-2): its own family recovers it to 1e-9, every family within 5e-3",
          abs(got["n^-0.8,1,2"] - 2.74) < 1e-9 and max(ok_planted) < 5e-3,
          "(" + ", ".join(f"{k}: {v:.6f}" for k, v in got.items() if v is not None) + ")")
    # free exponent: the scan over p recovers 1.2 on the planted data
    ps = np.linspace(1.0, 1.4, 81)
    best = min(ps, key=lambda p: fit_power(n, planted_normal()[1], p, [0.4, 0.8])[1])
    check("planted free exponent recovered by the scan over p", abs(best - 1.2) < 0.006, f"best p = {best:.3f}")
    return ok


# ---------------------------------------------------------------- real data
def load_bgp(path):
    d = json.load(open(path))
    alpha = mp.mpf(d["alpha"])
    n = np.array([r["n"] for r in d["roots"]], dtype=float)
    eps = [mp.mpf(r["B"]["eps"]) for r in d["roots"]]
    return d, alpha, n, eps


def report_bgp(path):
    d, alpha_f, n, eps = load_bgp(path)
    from fractions import Fraction
    fr = Fraction(d["gamma"])
    alpha = mp.acosh(1 / mp.sqrt(1 + 9 * mp.mpf(fr.numerator) / fr.denominator))
    P = alpha / mp.pi
    theta = [alpha / e for e in eps]
    ph = np.array([float(t - mp.pi * int(k)) for t, k in zip(theta, n)])        # theta_n - n pi
    ny = np.array([float(int(k) * e) for k, e in zip(n, eps)])
    print(f"gamma = {d['gamma']}, alpha = {mp.nstr(alpha, 20)}, alpha/pi = {mp.nstr(P, 20)}")
    out = {}
    for nmin in (6, 10, 15):
        m = n >= nmin
        for qs in ([2, 4], [2, 4, 6], [1, 2, 3]):
            c, res, cond = fit_series(n[m], ny[m], qs)
            out[(nmin, tuple(qs))] = c[0]
            print(f"  n >= {nmin:2d} corrections n^-{qs}: n eps_n -> {c[0]:.15f}  (alpha/pi = {float(P):.15f}, diff {c[0] - float(P):+.1e}; resid {res:.1e}, cond {cond:.1e})")
    for nmin in (6, 10, 15):
        m = n >= nmin
        for qs in ([1, 3], [1, 3, 5], [1, 2, 3]):
            c, res, cond = fit_series(n[m], ph[m], qs)
            print(f"  n >= {nmin:2d} theta_n - n pi = c0 + sum c_j n^-{qs}: c0 = {c[0]:+.3e}, c = {['%.5f' % x for x in c[1:]]} (resid {res:.1e})")
    return P, out, n, eps, ph


def normal_series(paths):
    rs = {}
    for path in paths:
        for r in json.load(open(path))["roots"]:
            rs[r["k"]] = r
    ks = sorted(rs)
    n = np.array(ks, dtype=float)
    eps = np.array([float(mp.mpf(rs[k]["B"]["eps"])) for k in ks])
    return n, eps


FAMILIES = {"n^-1,2,3": [1, 2, 3], "n^-1,2,3,4": [1, 2, 3, 4], "n^-0.8,1,2": [0.8, 1, 2], "n^-1,1.5,2": [1, 1.5, 2],
            "n^-0.8,1,1.2,1.4": [0.8, 1, 1.2, 1.4], "n^-1,2": [1, 2]}


def try_fit(n, eps, p, qs):
    try:
        c, res, cond = fit_power(n, eps, p, qs)
        return c, res, cond
    except la.IllConditioned as e:
        return None, None, str(e)[:60]


def report_normal(paths, rows_out=None):
    n_k, eps_k = normal_series(paths)
    print(f"{len(n_k)} roots, k = {int(n_k.min())}..{int(n_k.max())}")
    summary = {}
    for shift in (0, -1):
        n = n_k + shift
        print(f"--- n = k{shift:+d}: eps_n n^1.2 = C (1 + a1 n^-q1 + ...), C and its spread over families, fit windows")
        Cs = []
        for kmin in (20, 40, 60):
            m = n_k >= kmin
            for name, qs in FAMILIES.items():
                if m.sum() < len(qs) + 4:
                    continue
                c, res, cond = try_fit(n[m], eps_k[m], 1.2, qs)
                if c is None:
                    print(f"  k >= {kmin:3d} {name:18s}: refused ({cond})")
                    continue
                Cs.append((res, c[0], kmin, name))
                print(f"  k >= {kmin:3d} {name:18s}: C = {c[0]:.6f}  (max rel resid {res:.1e}, cond {cond:.0e})")
        best = min(Cs)
        good = [x for x in Cs if x[0] <= 30 * best[0]]
        lo, hi = min(x[1] for x in good), max(x[1] for x in good)
        print(f"  best residual {best[0]:.1e}: C = {best[1]:.6f} ({best[3]}, k >= {best[2]}); fits within 30x of it: C in [{lo:.6f}, {hi:.6f}]")
        summary[shift] = (best[1], lo, hi, len(good))
    # their regression: eps = c0 + C n^(-6/5), 50 <= n <= 140 and 80 <= n <= 140, n = k and k - 1
    print("--- their form, eps_n = c0 + C n^(-6/5) by least squares (their Eq. 38: c0 = 6e-5, C = 2.8247 on 50 <= n <= 140)")
    reg = {}
    for shift in (0, -1):
        n = n_k + shift
        for lo_, hi_ in ((50, 140), (80, 140)):
            m = (n >= lo_) & (n <= hi_)
            if m.sum() < 5:
                continue
            X = np.column_stack([np.ones(m.sum()), n[m] ** -1.2])
            c, res, cond = lsq(X, eps_k[m])
            reg[(shift, lo_)] = (c[0], c[1])
            print(f"  n = k{shift:+d}, {lo_} <= n <= {hi_}: c0 = {c[0]:.3e}, C = {c[1]:.4f} (max rel resid {res:.1e}); proportional fit eps = C n^-1.2: "
                  f"C = {lsq(((n[m] ** -1.2)[:, None]), eps_k[m])[0][0]:.4f}")
    # the exponent: residual of the same family for p = 1.1, 1.2, 1.3 (control: only 6/5 fits)
    print("--- control: the same fit (k >= 40, n = k, n^-1,2,3) with other exponents; residual shows what selects 6/5")
    m = n_k >= 40
    for pp in (1.1, 1.15, 1.2, 1.25, 1.3):
        c, res, cond = try_fit(n_k[m], eps_k[m], pp, [1, 2, 3])
        print(f"  p = {pp}: max rel resid {res:.1e}" if c is not None else f"  p = {pp}: refused ({cond})")
    ps = np.linspace(1.15, 1.25, 101)
    rr = [try_fit(n_k[m], eps_k[m], pp, [1, 2, 3])[1] for pp in ps]
    print(f"  best p on a grid (resolution 0.001): {ps[int(np.argmin(rr))]:.3f}")
    return summary, reg


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "selftest":
        sys.exit(0 if selftest() else 1)
    elif len(sys.argv) > 2 and sys.argv[1] == "bgp":
        report_bgp(sys.argv[2])
    elif len(sys.argv) > 2 and sys.argv[1] == "normal":
        report_normal([a for a in sys.argv[2:] if not a.startswith("--")])
    else:
        print(__doc__)
