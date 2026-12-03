"""One formula for all D >= 4: rational functions of x = 1/n = 1/(D - 2), fitted on every computed point 4 <= D <= 30.2
(data_all.load_all: kc 39 + Richardson below D = 8, step-converged above), checked on the held-out points D = 34-40.

    Delta(D) = P8(x) / Q2(x),          11 coefficients
    gamma(D) = P7(x) / Q2(x), P7(0) = 1/2,  9 coefficients

rational_fit.compact / compact_gamma find the smallest forms within the point precision (Delta: P7/Q2, 10 numbers, to
~2e-7); one more numerator term makes Delta ten times tighter (<= 2e-8 on 4-30), so that is the one used.

The coefficients are stored in data/formula_coefficients.json (the fit of 2026-10-19, as the README and the paper
tabulate them) and delta(), gamma() evaluate them. The least-squares valley is flat and ill-conditioned: the stored
fit stops 12 % (Delta) and 1.3 % (gamma) above the minimum of the weighted sum of squares, and a double-precision
refit (refit_delta(), refit_gamma(): a start from np.linalg.lstsq, then Levenberg-Marquardt) stops elsewhere on the
valley, at a point that depends on the BLAS library, so it moves the values by 2e-9 to 1e-8 on the fitted range and
1e-8 to 3e-7 at D = 80 from machine to machine. exact_refit() minimizes the same sum in mpmath (no BLAS, 100 digits),
which gives the same fit on every machine: the minimizer is 9.8e-9 (Delta) and 2.5e-8 (gamma) from the stored
formula on the fitted range and 3.4e-7 from it at D = 80. check_numbers.py pins these numbers.

    python3 ../formula_all.py [--refit | --exact | --planted [--mutate]]  (from solver/data)
        --refit   the double-precision refit and its distance from the stored formula (machine dependent)
        --exact   the exact refit: weighted sums of squares of the stored formula and of the minimizer, distances;
                  --mutate moves one datum of Delta by 1e-9, which moves every number check_numbers.py pins
        --planted a synthetic exact rational fit through the same code must be recovered to 1e-15; --mutate (must
                  fail) moves one datum by 1e-9
    from formula_all import delta, gamma
"""
import json
import os
import sys

import numpy as np

from rational_fit import data, fit_rational, fit_rational_p0, gamma_data, rat

FIT_MIN, FIT_MAX = 4.0, 30.2
COEF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "formula_coefficients.json")


def coefficients():
    """{a, b, e, f} as floats (b, f without their leading 1) and the file's record"""
    C = json.load(open(COEF))
    return {k: np.array([float(v) for v in C[k]]) for k in ("a", "b", "e", "f")}, C


def refit_delta():
    D, y, s, _ = data()
    m = (D >= FIT_MIN) & (D <= FIT_MAX)
    p, q, chi = fit_rational(1 / (D[m] - 2), y[m], 1 / np.maximum(s[m], 1e-7), 8, 2)   # P7/Q2: 2e-7, P8/Q2: 2e-8
    return p, q


def refit_gamma():
    D, g, s = gamma_data()
    m = (D >= FIT_MIN) & (D <= FIT_MAX)
    p, q, chi = fit_rational_p0(1 / (D[m] - 2), g[m], 1 / np.maximum(s[m], 1e-8), 7, 2, 0.5)
    return p, q


fit_delta, fit_gamma = refit_delta, refit_gamma       # the former names
_C = None


def delta(D):
    """the stored formula"""
    global _C
    if _C is None:
        _C = coefficients()[0]
    return rat(_C["a"], _C["b"], 1 / (np.asarray(D, float) - 2))


def gamma(D):
    global _C
    if _C is None:
        _C = coefficients()[0]
    return rat(_C["e"], _C["f"], 1 / (np.asarray(D, float) - 2))


def refit_distance():
    """max |refit - stored| of Delta and gamma on the fitted range, and of Delta at D = 61 and 80"""
    pd, qd = refit_delta()
    pg, qg = refit_gamma()
    Dx = np.linspace(FIT_MIN, FIT_MAX, 2000)
    d = lambda D: rat(pd, qd, 1 / (np.asarray(D, float) - 2))  # noqa: E731
    g = lambda D: rat(pg, qg, 1 / (np.asarray(D, float) - 2))  # noqa: E731
    return dict(delta_fit_range=float(np.max(np.abs(d(Dx) - delta(Dx)))), gamma_fit_range=float(np.max(np.abs(g(Dx) - gamma(Dx)))),
                delta_61=float(d(61.0) - delta(61.0)), delta_80=float(d(80.0) - delta(80.0)), p=pd, q=qd, pg=pg, qg=qg)


def _rat_mp(P, Q, t):
    """P(t) / (1 + sum_j Q_j t^(j+1)) at an mpf t"""
    import mpmath as mp
    num = mp.polyval(list(reversed(P)), t)
    den = mp.polyval(list(reversed([1] + list(Q))), t)
    return num / den


def _exact_fit(x, y, w, m, k, p0=None, c_start=None, dps=100):
    """The weighted least-squares fit of P_m / Q_k (Q(0) = 1, P(0) = p0 if given) of fit_rational and fit_rational_p0
    (same objective sum_i (w_i (P(t_i)/Q(t_i) - y_i))^2, same variable t = x / max x), in mpmath at dps digits: the
    linearised fit by normal equations, then Levenberg-Marquardt (Marquardt, 1963) until the relative step is below
    1e-40. No BLAS and no double-precision conditioning, so the minimizer is the same on every machine. c_start (the
    coefficients in t, numerator without P(0) if p0 is given, then the denominator) replaces the linearised start.
    x, y, w: sequences of numbers. Returns (p, q, S): the coefficients in x as mpf lists and the sum of squares."""
    import mpmath as mp
    with mp.workdps(dps):
        sc = max(mp.mpf(v) for v in x)
        t = [mp.mpf(v) / sc for v in x]
        yy, ww = [mp.mpf(v) for v in y], [mp.mpf(v) for v in w]
        n = len(t)
        mm = m if p0 is not None else m + 1                  # free numerator coefficients
        npar = mm + k
        lo = 1 if p0 is not None else 0

        def split(c):
            return ([mp.mpf(p0)] + list(c[:m]) if p0 is not None else list(c[:m + 1])), list(c[mm:])

        def sumsq(c):
            P, Q = split(c)
            return sum((ww[i] * (_rat_mp(P, Q, t[i]) - yy[i])) ** 2 for i in range(n))

        def normal(rows, rhs):
            A = mp.matrix(npar, npar)
            g = mp.matrix(npar, 1)
            for a in range(npar):
                g[a] = sum(rows[i][a] * rhs[i] for i in range(n))
                for b in range(a, npar):
                    A[a, b] = A[b, a] = sum(rows[i][a] * rows[i][b] for i in range(n))
            return A, g

        if c_start is None:
            rows = [[ww[i] * t[i] ** j for j in range(lo, m + 1)] + [-ww[i] * yy[i] * t[i] ** j for j in range(1, k + 1)]
                    for i in range(n)]
            A, g = normal(rows, [ww[i] * (yy[i] - (mp.mpf(p0) if p0 is not None else 0)) for i in range(n)])
            c = list(mp.lu_solve(A, g))
        else:
            c = [mp.mpf(v) for v in c_start]
        S, lam = sumsq(c), mp.mpf("1e-3")
        for _ in range(500):
            P, Q = split(c)
            rows, res = [], []
            for i in range(n):
                qv = 1 + sum(Q[j] * t[i] ** (j + 1) for j in range(k))
                pv = sum(P[j] * t[i] ** j for j in range(m + 1))
                rows.append([ww[i] * t[i] ** j / qv for j in range(lo, m + 1)] +
                            [-ww[i] * pv / qv ** 2 * t[i] ** (j + 1) for j in range(k)])
                res.append(ww[i] * (pv / qv - yy[i]))
            A, g = normal(rows, res)
            for _try in range(60):
                Ad = A.copy()
                for a in range(npar):
                    Ad[a, a] = A[a, a] * (1 + lam)
                dc = mp.lu_solve(Ad, -g)
                cn = [c[a] + dc[a] for a in range(npar)]
                Sn = sumsq(cn)
                if Sn < S:
                    lam = max(lam / 10, mp.mpf("1e-60"))
                    break
                lam *= 10
            else:
                raise RuntimeError("exact fit: no descent step")
            step = max(abs(dc[a]) / (abs(cn[a]) + mp.mpf("1e-300")) for a in range(npar))
            c, S = cn, Sn
            if step < mp.mpf("1e-40"):
                break
        else:
            raise RuntimeError("exact fit: no convergence")
        P, Q = split(c)
        p = [P[j] / sc ** j for j in range(m + 1)]
        q = [Q[j] / sc ** (j + 1) for j in range(k)]
        return p, q, S


def exact_refit(mutate=False, dps=100):
    """The exact refits of Delta (P8/Q2) and gamma (P7/Q2, P(0) = 1/2) on FIT_MIN-FIT_MAX: the data, weights and
    forms of refit_delta and refit_gamma, minimized in mpmath. Returns the weighted sums of squares of the stored
    formula ('S_*_stored') and of the minimizer ('S_*_exact') and the largest distance of the two formulas on 2000
    points of the fitted range and their distance at D = 61, 80 (Delta). mutate: one datum of Delta moved by 1e-9."""
    import mpmath as mp
    D, y, s, _ = data()
    m = (D >= FIT_MIN) & (D <= FIT_MAX)
    xd, yd, wd = 1 / (D[m] - 2), y[m].copy(), 1 / np.maximum(s[m], 1e-7)
    if mutate:
        yd[len(yd) // 2] += 1e-9
    Dg, g, sg = gamma_data()
    mg = (Dg >= FIT_MIN) & (Dg <= FIT_MAX)
    xg, yg, wg = 1 / (Dg[mg] - 2), g[mg], 1 / np.maximum(sg[mg], 1e-8)
    c, _ = coefficients()
    pd, qd, Sd = _exact_fit(xd, yd, wd, 8, 2, dps=dps)
    pg, qg, Sg = _exact_fit(xg, yg, wg, 7, 2, 0.5, dps=dps)
    with mp.workdps(dps):
        st = {k: [mp.mpf(float(v)) for v in c[k]] for k in c}
        # the sum of squares in t = x / max x of the fit, which is the same function of x
        S = lambda P, Q, x, yv, wv: sum((mp.mpf(float(wi)) * (_rat_mp(P, Q, mp.mpf(float(xi))) - mp.mpf(float(yi)))) ** 2
                                        for xi, yi, wi in zip(x, yv, wv))
        out = dict(S_delta_stored=float(S(st["a"], st["b"], xd, yd, wd)), S_delta_exact=float(Sd),
                   S_gamma_stored=float(S(st["e"], st["f"], xg, yg, wg)), S_gamma_exact=float(Sg))
        Dx = np.linspace(FIT_MIN, FIT_MAX, 2000)
        X = [1 / (mp.mpf(float(d)) - 2) for d in Dx]
        out["delta_fit_range"] = float(max(abs(_rat_mp(pd, qd, xv) - _rat_mp(st["a"], st["b"], xv)) for xv in X))
        out["gamma_fit_range"] = float(max(abs(_rat_mp(pg, qg, xv) - _rat_mp(st["e"], st["f"], xv)) for xv in X))
        for d in (61, 80):
            xv = mp.mpf(1) / (d - 2)
            out[f"delta_{d}"] = float(_rat_mp(pd, qd, xv) - _rat_mp(st["a"], st["b"], xv))
    out.update(p=[float(v) for v in pd], q=[float(v) for v in qd], pg=[float(v) for v in pg], qg=[float(v) for v in qg])
    return out


def exact_restart_spread(dps=100):
    """the largest relative difference of the Delta coefficients between the exact refit from its linearised start and
    from a start moved by up to 5 % (a fixed pattern): the minimizer is one point, whatever the start"""
    import mpmath as mp
    D, y, s, _ = data()
    m = (D >= FIT_MIN) & (D <= FIT_MAX)
    x, yv, w = 1 / (D[m] - 2), y[m], 1 / np.maximum(s[m], 1e-7)
    p, q, _ = _exact_fit(x, yv, w, 8, 2, dps=dps)
    sc = float(max(x))
    c0 = [float(p[j]) * sc ** j * (1 + 0.05 * (-1) ** j) for j in range(9)] + \
         [float(q[j]) * sc ** (j + 1) * (1 - 0.05 * (-1) ** j) for j in range(2)]
    p2, q2, _ = _exact_fit(x, yv, w, 8, 2, c_start=c0, dps=dps)
    with mp.workdps(dps):
        return float(max(abs(a - b) / abs(a) for a, b in zip(list(p) + list(q), list(p2) + list(q2))))


def planted_exact(mutate=False, dps=100):
    """planted truth for _exact_fit: y = P/Q exactly (rational coefficients) at the fitted range's points, any
    weights, through the same code (Delta's form P8/Q2 and gamma's P7/Q2 with P(0) = 1/2), from the linearised start
    and from a start moved by 5 %. The coefficients must come back to 1e-15 relative (they do to 1e-90). mutate: one
    datum moved by 1e-9, which must not come back. Returns the largest relative error."""
    import mpmath as mp
    from fractions import Fraction
    D, _, _, _ = data()
    D = D[(D >= FIT_MIN) & (D <= FIT_MAX)]
    worst = 0.0
    with mp.workdps(dps):
        for P, Q, p0 in (([Fraction(33, 20), Fraction(81, 2), Fraction(250), Fraction(205), Fraction(-355), Fraction(313),
                           Fraction(-419), Fraction(327), Fraction(-160)], [Fraction(18), Fraction(68)], None),
                         ([Fraction(1, 2), Fraction(18), Fraction(152), Fraction(-120), Fraction(90), Fraction(-70),
                           Fraction(40), Fraction(-9)], [Fraction(17), Fraction(60)], Fraction(1, 2))):
            Pm, Qm = [mp.mpf(f.numerator) / f.denominator for f in P], [mp.mpf(f.numerator) / f.denominator for f in Q]
            x = [mp.mpf(1) / (mp.mpf(float(d)) - 2) for d in D]
            y = [_rat_mp(Pm, Qm, xi) for xi in x]
            if mutate:
                y[len(y) // 2] += mp.mpf("1e-9")
            w = [1 + (i % 7) for i in range(len(x))]
            sc = max(x)
            m = len(P) - 1
            lo = 1 if p0 is not None else 0
            c_true = [Pm[j] * sc ** j for j in range(lo, m + 1)] + [Qm[j] * sc ** (j + 1) for j in range(len(Q))]
            for c_start in (None, [v * (1 + mp.mpf("0.05") * (-1) ** i) for i, v in enumerate(c_true)]):
                p, q, _ = _exact_fit(x, y, w, m, len(Q), None if p0 is None else mp.mpf(p0.numerator) / p0.denominator, c_start, dps=dps)
                worst = max(worst, float(max(abs(a - b) / abs(b) for a, b in zip(list(p) + list(q), Pm + Qm))))
    return worst


def main():
    if "--exact" in sys.argv:
        r = exact_refit(mutate="--mutate" in sys.argv)
        print("weighted sum of squares of the stored formula / of the exact minimizer: Delta "
              f"{r['S_delta_stored']:.10f} / {r['S_delta_exact']:.10f}, gamma {r['S_gamma_stored']:.8f} / "
              f"{r['S_gamma_exact']:.8f}")
        print(f"exact - stored: Delta {r['delta_fit_range']:.2e} on {FIT_MIN}-{FIT_MAX}, {r['delta_61']:+.2e} at D 61, "
              f"{r['delta_80']:+.2e} at D 80; gamma {r['gamma_fit_range']:.2e} on {FIT_MIN}-{FIT_MAX}")
        print(f"exact fit from a start moved by 5 %: largest relative difference of the Delta coefficients "
              f"{exact_restart_spread():.1e}")
        return
    if "--planted" in sys.argv:
        mut = "--mutate" in sys.argv
        e = planted_exact(mutate=mut)
        ok = e <= 1e-15
        print(f"planted exact rational fits (Delta's and gamma's forms, two starts each){' [mutated]' if mut else ''}: "
              f"largest relative error of the recovered coefficients {e:.1e}: {'PASS' if ok else 'FAIL'}")
        sys.exit(0 if ok else 1)
    c, rec = coefficients()
    pd, qd, pg, qg = c["a"], c["b"], c["e"], c["f"]
    print("stored (data/formula_coefficients.json, %s):" % rec["produced"].split(",")[0])
    print("Delta: p =", " ".join(f"{v:+.10e}" for v in c["a"]))
    print("       q = 1", " ".join(f"{v:+.10e}" for v in c["b"]))
    print("gamma: p =", " ".join(f"{v:+.10e}" for v in c["e"]))
    print("       q = 1", " ".join(f"{v:+.10e}" for v in c["f"]))
    print("poles (D):", [round(2 + 1 / r.real, 3) for r in np.roots(np.r_[1, c["b"]][::-1])],
          [round(2 + 1 / r.real, 3) for r in np.roots(np.r_[1, c["f"]][::-1])])
    if "--refit" in sys.argv:
        r = refit_distance()
        print("refit here: Delta p =", " ".join(f"{v:+.10e}" for v in r["p"]), " q = 1", " ".join(f"{v:+.10e}" for v in r["q"]))
        print("            gamma p =", " ".join(f"{v:+.10e}" for v in r["pg"]), " q = 1", " ".join(f"{v:+.10e}" for v in r["qg"]))
        print(f"refit - stored: Delta {r['delta_fit_range']:.1e}, gamma {r['gamma_fit_range']:.1e} on {FIT_MIN}-{FIT_MAX}; "
              f"Delta {r['delta_61']:+.1e} at D 61, {r['delta_80']:+.1e} at D 80")
    D, y, s, _ = data()
    Dg, g, sg = gamma_data()
    print("\n| D range | Delta: max |formula - computed| | precision | gamma: max |formula - computed| | precision |")
    for lo, hi in ((4, 4.3), (4.3, 5), (5, 10), (10, 20), (20, 30.25), (30.25, 36), (36, 41)):
        m, mg = (D >= lo) & (D < hi), (Dg >= lo) & (Dg < hi)
        ed = np.abs(rat(pd, qd, 1 / (D[m] - 2)) - y[m]).max()
        eg = np.abs(rat(pg, qg, 1 / (Dg[mg] - 2)) - g[mg]).max() if mg.any() else np.nan
        print(f"| {lo}-{hi} | {ed:.1e} | {s[m].max():.0e} | {eg:.1e} | {sg[mg].max() if mg.any() else np.nan:.0e} |")
    print("\nvalues:")
    for d in (4, 5, 6, 7, 8, 10, 12, 15, 20, 30, 40, 50, 100, 1000):
        print(f"| {d} | {rat(pd, qd, 1 / (d - 2)):.8f} | {rat(pg, qg, 1 / (d - 2)):.8f} |")
    print(f"| inf | {pd[0]:.6f} | 0.5 |")


if __name__ == "__main__":
    main()


def _tex(v):
    if v == 0.5:
        return "$+0.5$ (fixed)"
    e = int(np.floor(np.log10(abs(v))))
    if e in (0,):
        return f"${v:+.10f}$"
    return f"${v / 10 ** e:+.10f} \\times 10^{{{e}}}$"


def readme_tables():
    """The README coefficient table and values table for the current fit (markdown)."""
    pd, qd = fit_delta()
    pg, qg = fit_gamma()
    rows = ["| $k$ | $a_k$ ($\\Delta$, numerator) | $b_k$ ($\\Delta$, denominator) | $e_k$ ($\\gamma$, numerator) | "
            "$f_k$ ($\\gamma$, denominator) |", "|---|---|---|---|---|"]
    for k in range(max(len(pd), len(pg))):
        a = _tex(pd[k]) if k < len(pd) else ""
        b = "$1$" if k == 0 else (_tex(qd[k - 1]) if k - 1 < len(qd) else "")
        e = _tex(pg[k]) if k < len(pg) else ""
        f = "$1$" if k == 0 else (_tex(qg[k - 1]) if k - 1 < len(qg) else "")
        rows.append(f"| {k} | {a} | {b} | {e} | {f} |")
    print("\n".join(rows))
    print()
    vals = ["| $D$ | $\\Delta$ | $\\gamma$ |", "|---|---|---|"]
    for d, nd in ((4, 7), (5, 7), (6, 7), (7, 7), (8, 7), (10, 7), (12, 7), (15, 7), (20, 7), (30, 7), (40, 6), (50, 5),
                  (100, 5), (1000, 4)):
        vals.append(f"| {d} | {rat(pd, qd, 1 / (d - 2)):.{nd}f} | {rat(pg, qg, 1 / (d - 2)):.{nd}f} |")
    vals.append("| $\\infty$ | $1.64395 \\pm 0.00008$ | $1/2$ |")
    print("\n".join(vals))
    print("\nlimit a0 =", f"{pd[0]:.6f}", " poles:", [round(2 + 1 / r.real, 2) for r in np.roots(np.r_[1, qd][::-1])],
          [round(2 + 1 / r.real, 2) for r in np.roots(np.r_[1, qg][::-1])],
          " leading: Delta", f"{pd[1] - pd[0] * qd[0]:.3f}/n, gamma", f"{pg[1] - qg[0] / 2:.4f}/n")
