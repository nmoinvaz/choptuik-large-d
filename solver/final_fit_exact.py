"""The README's f64 range of Delta_inf (solver/final_fit.py --range) against the exact least-squares fits (#1180).

Each of the 24 fit choices of limit_range is solved three ways:
  f64    np.linalg.lstsq on the float64 weighted design (A w, y w), the route of the float64 audit's finding (#1175)
  la     la.lstsq on the same float64 matrix (double-double QR, rounded once): the solver's error removed
  exact  the weighted normal equations in rational arithmetic on the float64 inputs (x / max(x), y, 1 / sigma, as stored):
         the fit of the problem as stated, without the rounding of the design either
and the production route (final_fit.weighted_series) is compared with f64 and la bit for bit.

    cd solver/data && python3 ../final_fit_exact.py [--mutate=c0|planted]       exit 0 iff every criterion below holds
    cd solver/data && python3 ../final_fit_exact.py --formula                    the same three routes for formula.py's degree 10 fit
                                                                                 of Delta in 1/D on 10 <= D <= 30.2: the relative
                                                                                 difference of each coefficient from the exact one

Criteria (fixed before the first run). Pass when
  1. the planted problem (a cubic through exact dyadic points, an exact zero residual) returns its coefficients exactly in the
     exact route (rational equality), and la and f64 return them to 1e-12;
  2. the kept fits (chi2/dof <= 1) are the same 19 in every route;
  3. in every route the range rounds to the quoted digits: ends 1.643882 and 1.644027 at 1e-6, centre 1.64395 at 1e-5,
     half-width rounded up 0.00008 at 1e-5 (the check f64_dinf_range of check_numbers.py);
  4. the margin (quoted last-digit unit / |end of a route's range - end of the exact range|) of each end is at least 10
     (the bar of solver/proof/float64_audit.py: OK from 10, WATCH from 1, BAD below 1);
  5. the production route equals the f64 route or the la route in every c0, bit for bit.
Controls: --mutate=c0 adds 3e-6 to every c0 of the f64 route (criteria 3 and 4 must fail); --mutate=planted moves one planted
value by 1e-9 (criterion 1 must fail). Each exits 1."""
import math
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "proof"))
import final_fit as ff  # noqa: E402
import la  # noqa: E402     the double-double least squares (multidouble, requirements-dd.txt)

QUOTED = dict(lo=(1.643882, 1e-6), hi=(1.644027, 1e-6), centre=(1.64395, 1e-5), half=(0.00008, 1e-5))
BAR_OK = 10.0
MUTATE = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)


def f64_route(t, y, w, m):
    """c (of t = x / max(x)) and chi2/dof of np.linalg.lstsq on the float64 weighted design"""
    A = np.vander(t, m + 1, increasing=True)
    c, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)
    return c, np.sum(((A @ c - y) * w) ** 2) / (len(y) - m - 1)


def la_route(t, y, w, m):
    """the same float64 design through la.lstsq; also its condition number"""
    A = np.vander(t, m + 1, increasing=True)
    f = la.lstsq(A * w[:, None], y * w, cov=False)
    return f.x, np.sum(((A @ f.x - y) * w) ** 2) / (len(y) - m - 1), f.cond


def exact_route(t, y, w, m):
    """the minimiser of sum (w (sum_j c_j t^j - y))^2 over the float64 inputs, in Fractions: (c, chi2/dof), both exact"""
    T = [Fraction(float(v)) for v in t]
    Y = [Fraction(float(v)) for v in y]
    W2 = [Fraction(float(v)) ** 2 for v in w]
    n = m + 1
    pw = [[v ** p for p in range(2 * n - 1)] for v in T]
    S = [[sum(W2[i] * pw[i][j + k] for i in range(len(T))) for k in range(n)] for j in range(n)]
    r = [sum(W2[i] * Y[i] * pw[i][j] for i in range(len(T))) for j in range(n)]
    for j in range(n):                                       # Gauss-Jordan, rational: no rounding anywhere
        p = next(i for i in range(j, n) if S[i][j] != 0)
        S[j], S[p], r[j], r[p] = S[p], S[j], r[p], r[j]
        for i in range(n):
            if i != j and S[i][j] != 0:
                f = S[i][j] / S[j][j]
                S[i] = [a - f * b for a, b in zip(S[i], S[j])]
                r[i] -= f * r[j]
    c = [r[j] / S[j][j] for j in range(n)]
    res = sum(W2[i] * (sum(c[j] * pw[i][j] for j in range(n)) - Y[i]) ** 2 for i in range(len(T)))
    return c, res / (len(T) - m - 1)


def planted():
    """a cubic through exact dyadic points: the exact minimiser is the planted coefficients and the residual is exactly 0"""
    t = np.arange(1, 41) / 64.0
    w = 1.0 + (np.arange(40) % 3) / 2.0
    c0 = [3, -5, 7, -2]
    y = sum(float(cj) * t ** j for j, cj in enumerate(c0))
    if MUTATE == "planted":
        y = y.copy()
        y[7] += 1e-9
    ce, _ = exact_route(t, y, w, 3)
    cl = la_route(t, y, w, 3)[0]
    cf = f64_route(t, y, w, 3)[0]
    ok_e = [Fraction(v) for v in c0] == ce
    d_l, d_f = float(np.max(np.abs(cl - c0))), float(np.max(np.abs(cf - c0)))
    print(f"planted cubic (c = 3, -5, 7, -2 on 40 dyadic points): exact route returns it {'exactly' if ok_e else 'NOT exactly'}; "
          f"la off by {d_l:.1e}, f64 off by {d_f:.1e}")
    return ok_e and d_l < 1e-12 and d_f < 1e-12


def rounds_to(v, quoted, unit):
    return abs(round(v / unit) * unit - quoted) < unit * 1e-3


def summarize(name, c0s, chis):
    ok = [c for c, ch in zip(c0s, chis) if ch <= ff.RANGE_CHI]
    lo, hi = min(ok), max(ok)
    half_up = math.ceil(round((hi - lo) / 2 / 1e-5, 6)) * 1e-5
    q = QUOTED
    good = (rounds_to(lo, *q["lo"]) and rounds_to(hi, *q["hi"]) and rounds_to((lo + hi) / 2, *q["centre"]) and abs(half_up - q["half"][0]) < 1e-9)
    print(f"{name:6s}: {len(ok)} of {len(c0s)} fits chi2/dof <= 1, c0 {lo:.9f} .. {hi:.9f}, centre {(lo + hi) / 2:.9f}, half-width {(hi - lo) / 2:.3e}, "
          f"rounded up {half_up:.5f}  {'quoted digits hold' if good else 'QUOTED DIGITS DIFFER'}")
    return len(ok), lo, hi, good


def formula():
    """formula.py's Delta fit (degree 10 in 1/D, 10 <= D <= 30.2): c_k of the f64 and la routes against the exact fit, relative"""
    D, y, s, _ = ff.step_converged()
    mk = (D >= 10) & (D <= 30.2)
    x = 1 / D[mk]
    sc = x.max()
    t, w = x / sc, 1 / s[mk]
    ce, _ = exact_route(t, y[mk], w, 10)
    cf, _ = f64_route(t, y[mk], w, 10)
    cl, _, cond = la_route(t, y[mk], w, 10)
    print(f"formula.py's Delta fit, degree 10 in 1/D on 10 <= D <= 30.2 ({int(mk.sum())} points, cond(R) {cond:.2e}): c_k relative to the exact fit")
    print("k   c_k exact           f64         la")
    for k in range(11):
        e = float(ce[k]) / sc ** k
        print(f"{k:<2d}  {e:+.10e}  {abs(float(cf[k]) / sc ** k - e) / abs(e):.1e}     {abs(float(cl[k]) / sc ** k - e) / abs(e):.1e}")
    return 0


def fits(mutate=None):
    """the 24 fits of limit_range, three ways: rows (lo, variable, degree, c0 f64, c0 la, c0 exact, chi2/dof f64, chi2/dof exact, cond(R), c0 of
    final_fit.weighted_series); mutate == "c0" adds 3e-6 to the f64 c0"""
    D, y, s, _ = ff.step_converged()
    rows = []
    for lo in ff.RANGE_LOS:
        mk = (D >= lo) & (D <= ff.RANGE_DMAX)
        for name, f in ff.RANGE_VARS:
            for m in ff.RANGE_DEGREES:
                x = f(D[mk])
                t, w = x / x.max(), 1 / s[mk]
                cf, chf = f64_route(t, y[mk], w, m)
                cl, chl, cond = la_route(t, y[mk], w, m)
                ce, che = exact_route(t, y[mk], w, m)
                cp, _ = ff.weighted_series(x, y[mk], w, m)              # production, in x: c0 is its first component
                rows.append((lo, name, m, float(cf[0]) + (3e-6 if mutate == "c0" else 0.0), float(cl[0]), float(ce[0]), float(chf), float(che), cond,
                             float(cp[0]), float(cf[0])))
    return rows


def main():
    if "--formula" in sys.argv:
        return formula()
    rows = fits(MUTATE)
    prod_f64 = all(r[9] == r[10] for r in rows)
    prod_la = all(r[9] == r[4] for r in rows)
    cmax = max(r[8] for r in rows)
    print("lo  variable  m   c0 f64          c0 la           c0 exact        f64-exact   la-exact   chi2/dof f64  exact   cond(R)")
    for lo, name, m, c0f, c0l, c0e, chf, che, cond, _, _ in rows:
        print(f"{lo:<3d} {name:8s} {m:2d}  {c0f:.12f}  {c0l:.12f}  {c0e:.12f}  {c0f - c0e:+.2e}  {c0l - c0e:+.2e}  {chf:9.3f} {che:9.3f}  {cond:.2e}")
    print(f"\nla.lstsq's condition guard (cond * 2^-106 against rtol {la.RTOL:g}): largest cond(R) {cmax:.2e}, {cmax * 2.0 ** -106:.1e}: no refusal")
    keep_same = all((r[6] <= ff.RANGE_CHI) == (r[7] <= ff.RANGE_CHI) for r in rows)
    print(f"the same fits are kept by chi2/dof <= 1 in f64 and exact: {keep_same}; the nearest chi2/dof to 1 among all 24 is "
          f"{min((abs(r[7] - 1.0), r[7]) for r in rows)[1]:.3f} (exact)")
    out = {}
    for k, nm in ((3, "f64"), (4, "la"), (5, "exact")):
        out[nm] = summarize(nm, [r[k] for r in rows], [r[7] if nm == "exact" else r[6] for r in rows])
    ex_lo, ex_hi = out["exact"][1], out["exact"][2]
    mg = {}
    for nm in ("f64", "la"):
        for end, ref, quoted in (("lo", ex_lo, "lo"), ("hi", ex_hi, "hi")):
            d = abs(out[nm][1 if end == "lo" else 2] - ref)
            mg[(nm, end)] = QUOTED[quoted][1] / d if d else math.inf
    worst = {nm: max(abs(r[k] - r[5]) for r in rows) for nm, k in (("f64", 3), ("la", 4))}
    print(f"largest |c0 - c0 exact| over the 24 fits: f64 {worst['f64']:.2e}, la {worst['la']:.2e}; "
          f"margins of the range's ends (1e-6 / |end - exact end|): f64 {mg[('f64', 'lo')]:.3g}, {mg[('f64', 'hi')]:.3g}; la {mg[('la', 'lo')]:.3g}, {mg[('la', 'hi')]:.3g}")
    ok_pl = planted()
    crit = {
        "1 planted": ok_pl,
        "2 same 19 fits kept": keep_same and out["f64"][0] == out["la"][0] == out["exact"][0] == 19,
        "3 quoted digits in every route": all(v[3] for v in out.values()),
        "4 margins of the ends >= 10": all(v >= BAR_OK for v in mg.values()),
        "5 production = f64 or la bit for bit": prod_f64 or prod_la,
    }
    print(f"production route: equals the f64 route {prod_f64}, equals the la route {prod_la}")
    for k, v in crit.items():
        print(f"  criterion {k}: {'PASS' if v else 'FAIL'}")
    good = all(crit.values())
    print("PASS: every criterion holds" if good else "FAIL: a criterion does not hold")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
