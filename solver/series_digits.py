"""The coefficient table of notes/FORMULA_FORMS.md: printed values that evaluate the series, and the spread of each coefficient (#1180).

The degree 10 weighted fit of Delta in 1/D (formula.py) has cond(R) 3.4e10 and strongly correlated coefficients. Each c_k is determined
to far fewer digits than a reader needs to evaluate the series, because the errors of the c_k cancel in the sum. The table therefore
carries two things, separately.

  value     the exact minimizer of the weighted least squares on the float64 inputs (Fractions: no rounding anywhere, the design's included;
            final_fit_exact.exact_route) in the variable 1/D, each c_k rounded to a unit 10^p_k. The units make the rounding of the whole
            printed series BOUNDED, by the triangle inequality for 0 < x = 1/D <= XMAX = 1/10 (D >= 10):
                |sum_k (printed_k - c_k) x^k| <= sum_k (10^p_k / 2) XMAX^k <= tol / 10,
            tol the fit's own error: max |series - data| of the exact minimizer over the fit points. Rule: tol / 10 is split in equal
            shares over the free terms (c_0 of gamma is fixed and exact); each unit is the largest power of ten whose half-unit term stays
            within its share; the budget that the powers of ten leave unspent then coarsens the terms from the highest k down, a decade at
            a time, while the bound holds (so no single digit can be dropped without breaking it).
  spread    an ESTIMATOR, not a bound, of how well one coefficient alone is determined: every entry of the float64 route's weighted design
            (A w, y w) is moved by one ulp of its own size with a random sign (numpy default_rng(seed), seed = 0 .. SEEDS - 1; --no-rhs
            moves A w only), each of the SEEDS = 20 designs is solved exactly, and spread_k = max - min of the 20 values of c_k, printed to
            two significant digits. The real rounding of the float64 design is a few ulp at most per entry (--rounding prints it).

    cd solver/data && python3 ../formula.py               prints the table, the bound and the measured error of the printed series
    cd solver/data && python3 ../series_digits.py        prints the table alone (--seeds=N, --no-rhs: other draws of the estimator, for study)
    cd solver/data && python3 ../series_digits.py --check ../../notes/FORMULA_FORMS.md [--mutate=digit|unit|spread]
                                                          checks (a)-(d) below on the note's table (the default path); exit 1 if any fails
    cd solver/data && python3 ../series_digits.py --rounding       the float64 route's own rounding of (A w, y w), in ulps of each entry
    cd solver/data && python3 ../series_digits.py --selftest [--mutate=planted|sign|budget]    exit 0 iff every criterion holds

--check, per series (Delta: 11 values, gamma: 10 and the fixed 1/2):
  (a) every printed value is the exact minimizer rounded (half to even) to the unit of its own last digit, in exact arithmetic;
  (b) the bound of the printed units, sum_k (u_k / 2) XMAX^k, is at most tol / 10 (a bound: exact arithmetic on the triangle inequality);
  (c) the measured rounding error, max |sum_k (printed_k - c_k) / D^k| over the fit points and a grid of 203 points on 10 .. 30.2
      (exact arithmetic), is below tol / 10 (a cross-check of (b), not a second bound: it samples D);
  (d) every spread cell equals the recomputed spread to its two significant digits.
Controls on the note's own table (each exits 1): --mutate=digit prints c_10 of Delta one digit fewer (b and c must fail), --mutate=unit
moves one printed value by one unit (a must fail), --mutate=spread scales one spread by 2 (d must fail).

Criteria of --selftest (fixed before the first run). Pass when
  1. the planted cubic (64 dyadic points, exact zero residual) comes back from exact_lstsq as the planted coefficients, by rational equality;
  2. on that problem the exact solves of the 20 perturbed designs differ from the planted coefficients by what first-order theory gives,
     dc = -(A'A)^-1 A' dA c (numpy float64: shares the draws and nothing else), to 1e-5 of the largest |dc|;
  3. the unit rule, sig2 and the cell format give the planted answers. Units p_k: 11 terms k = 0..10 with tol/10 = 1.6e-9 -> p_k = k - 10 for
     k <= 8, p_9 = 0, p_10 = 1; with 1.44e-9 -> p_9 = -1 as well; with 1.45e-9 -> as for 1.6e-9; 10 terms k = 1..10 with 2.3e-10 ->
     p_k = k - 11 for k <= 6 and k - 10 for k >= 7. sig2: 7.041e-10 -> 7.0e-10, 0.996 -> 1.0, 12.5 -> 12, 13.5 -> 14, 5 -> 5.0. Cells:
     (16438931360, -10) <-> "+1.6438931360", (-15266346, 0) <-> "−1.5266346 × 10⁷", spread 7.0e-10 <-> "7.0 × 10⁻¹⁰";
  4. the table the rule prints passes (a)-(d);
  5. the controls fail exactly the checks they target (digit: b and c; unit: a; spread: d, the others pass), and one digit fewer on any
     single free coefficient fails (b), 21 of 21.
Controls: --mutate=planted moves one planted value by 1e-9 (criterion 1 must fail); --mutate=sign flips the first-order prediction's
sign (criterion 2 must fail); --mutate=budget gives the unit rule ten times the budget (criteria 3 and 4 must fail, and 5, whose controls then run on a table that
already fails (b) and (c)). Each exits 1."""
import math
import os
import re
import sys
from fractions import Fraction

import numpy as np

SEEDS = 20
XMAX = Fraction(1, 10)        # x = 1/D on D >= 10
SHARE = Fraction(1, 10)       # the rounding may use this fraction of tol
GRID = 203                    # points on 10 .. 30.2 beside the fit points
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
UNSUP = str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "-0123456789")
HEADER = ["| k | $`c_k`$ (for Δ) | spread | $`g_k`$ (for γ) | spread |", "|---|---|---|---|---|"]
NAMES = ("Delta", "gamma")


def exact_lstsq(B, r):
    """the minimiser of |B c - r|^2 for B (rows of Fractions) and r (Fractions): the normal equations, solved in rational arithmetic"""
    n = len(B[0])
    S = [[sum(row[j] * row[k] for row in B) for k in range(n)] for j in range(n)]
    g = [sum(row[j] * ri for row, ri in zip(B, r)) for j in range(n)]
    for j in range(n):
        p = next(i for i in range(j, n) if S[i][j] != 0)
        S[j], S[p], g[j], g[p] = S[p], S[j], g[p], g[j]
        for i in range(n):
            if i != j and S[i][j] != 0:
                f = S[i][j] / S[j][j]
                S[i] = [a - f * b for a, b in zip(S[i], S[j])]
                g[i] -= f * g[j]
    return [g[j] / S[j][j] for j in range(n)]


def ulp(v):
    """one unit in the last place of the float64 nearest to the Fraction v"""
    return Fraction(float(np.spacing(abs(float(v)))))


def design(x, y, w, m, c0=None):
    """(B, r, S, j0): the weighted design of final_fit.weighted_series in exact arithmetic on its float64 inputs. B_ij = t_i^j w_i for
    j = j0 .. m (t = x / S, S = max x; j0 = 1 when c0 is fixed, which moves to the right-hand side), r_i = (y_i - c0) w_i"""
    sc = float(np.max(x))
    t = x / sc
    j0, off = (0, Fraction(0)) if c0 is None else (1, Fraction(float(c0)))
    T, W, Y = ([Fraction(float(v)) for v in a] for a in (t, w, y))
    B = [[T[i] ** j * W[i] for j in range(j0, m + 1)] for i in range(len(T))]
    r = [(Y[i] - off) * W[i] for i in range(len(T))]
    return B, r, Fraction(sc), j0


def series_coefficients(c, S, j0, c0):
    """c_k of the variable x from the fit's c in t = x / S: c_k = c~_k / S^k, with the fixed c0 in front when there is one"""
    return ([Fraction(float(c0))] if j0 else []) + [v / S ** (k + j0) for k, v in enumerate(c)]


def perturbed(B, r, seed, rhs=True):
    """B and r with every entry moved by one ulp of its own size, sign random (default_rng(seed)); r unchanged when rhs is False"""
    rng = np.random.default_rng(seed)
    sB = rng.integers(0, 2, size=(len(B), len(B[0]))) * 2 - 1
    sr = rng.integers(0, 2, size=len(r)) * 2 - 1
    Bp = [[b + int(sB[i, j]) * ulp(b) for j, b in enumerate(row)] for i, row in enumerate(B)]
    rp = [v + int(sr[i]) * ulp(v) for i, v in enumerate(r)] if rhs else r
    return Bp, rp


def rounding_ulps(x, y, w, m, c0=None):
    """the float64 route's own rounding of its weighted design (final_fit.weighted_series), in ulps of each exact entry: {name: (entries,
    exactly representable, rms, max |.|)} for A w and for y w, rms over all entries"""
    B, r, _, j0 = design(x, y, w, m, c0)
    A = np.vander(x / float(np.max(x)), m + 1, increasing=True)[:, j0:] * w[:, None]
    rhs = (y - (0.0 if c0 is None else float(c0))) * w
    out = {}
    for name, got, want in (("A w", A, [v for row in B for v in row]), ("y w", rhs, r)):
        d = [float((Fraction(float(g)) - q) / ulp(q)) for g, q in zip(np.ravel(got), want)]
        out[name] = (len(d), sum(v == 0 for v in d), float(np.sqrt(np.mean(np.square(d)))), float(np.max(np.abs(d))))
    return out


def analyse(x, y, w, m, c0=None, seeds=SEEDS, rhs=True):
    """dict: c (exact c_k, Fractions), spread (max - min over the seeds, Fractions), runs (the seeds' c_k), free (the k whose c_k is fitted),
    tol (max |series - data| of the exact c over the fit points), pts ((x, y) of the fit points, Fractions)"""
    B, r, S, j0 = design(x, y, w, m, c0)
    c = series_coefficients(exact_lstsq(B, r), S, j0, c0)
    runs = []
    for seed in range(seeds):
        Bp, rp = perturbed(B, r, seed, rhs)
        runs.append(series_coefficients(exact_lstsq(Bp, rp), S, j0, c0))
    spread = [max(run[k] for run in runs) - min(run[k] for run in runs) for k in range(m + 1)]
    pts = [(Fraction(float(xi)), Fraction(float(yi))) for xi, yi in zip(x, y)]
    return dict(c=c, spread=spread, runs=runs, free=list(range(j0, m + 1)), pts=pts, tol=max(abs(series(c, xi) - yi) for xi, yi in pts))


def series(c, x):
    """sum_k c_k x^k by Horner, in exact arithmetic"""
    s = Fraction(0)
    for ck in reversed(c):
        s = s * x + ck
    return s


def pow10(p):
    return Fraction(10) ** p


def round_unit(v, p):
    """the integer N with N 10^p the multiple of 10^p nearest to the Fraction v (ties to even)"""
    return round(Fraction(v) / pow10(p))


def term_bound(k, p):
    """sup over 0 < x <= XMAX of |c_k rounded to the unit 10^p - c_k| x^k: (10^p / 2) XMAX^k"""
    return pow10(p) / 2 * XMAX ** k


def series_bound(ps):
    """the bound of the whole rounding for the units {k: p}"""
    return sum(term_bound(k, p) for k, p in ps.items())


def unit_exponents(ks, budget):
    """{k: p}, the unit 10^p of the last printed digit of c_k for the free terms ks, with series_bound <= budget: equal shares, each the
    largest power of ten whose half-unit term fits its share; then the budget left over coarsens the terms from the highest k down, a
    decade at a time, while the bound holds"""
    share = budget / len(ks)
    ps = {}
    for k in ks:
        p = math.floor(math.log10(float(2 * share * pow10(k))))
        while term_bound(k, p + 1) <= share:
            p += 1
        while term_bound(k, p) > share:
            p -= 1
        ps[k] = p
    for k in sorted(ks, reverse=True):
        while series_bound({**ps, k: ps[k] + 1}) <= budget:
            ps[k] += 1
    return ps


def sig2(s):
    """(N, p) with N in 10..99 and N 10^p the Fraction s > 0 rounded to two significant digits (ties to even)"""
    s = Fraction(s)
    if s <= 0:
        raise ValueError("a spread of 0 has no digits")
    e = math.floor(math.log10(float(s)))
    while pow10(e) > s:
        e -= 1
    while pow10(e + 1) <= s:
        e += 1
    n = round(s / pow10(e - 1))
    return (10, e) if n == 100 else (n, e - 1)


def fmt(v, p, signed=True):
    """the Fraction v = N 10^p in the note's cell form: +1.6438931360, −1.5266346 × 10⁷; the digits of N all stand, so the last one is at 10^p"""
    n = v / pow10(p)
    if n.denominator != 1 or n == 0:
        raise ValueError(f"{v} is not a nonzero multiple of 10^{p}")
    digits = str(abs(int(n)))
    e = len(digits) - 1 + p
    mant = digits[0] + ("." + digits[1:] if len(digits) > 1 else "")
    return (("+" if n > 0 else "−") if signed else "") + mant + (f" × 10{str(e).translate(SUP)}" if e else "")


CELL = re.compile(r"^([+−-]?)(\d+)(?:\.(\d+))?(?: × 10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+))?$")


def parse_cell(cell, signed=True):
    """(printed Fraction, p) of a table cell, p the exponent of its last digit"""
    m = CELL.match(cell.strip())
    if not m or bool(m.group(1)) != signed:
        raise ValueError(f"cannot read the table cell {cell!r}")
    sign, whole, frac, ex = m.groups()
    e = int((ex or "").translate(UNSUP) or 0)
    frac = frac or ""
    v = Fraction(int(whole + frac), 10 ** len(frac)) * pow10(e)
    return (-v if sign in ("−", "-") else v), e - len(frac)


def build_cells(res, scale=1):
    """{k: None (a fixed coefficient) or (printed value, p, spread, q)}: c_k rounded to the unit 10^p of the rule, and its spread to two
    significant digits N 10^q; scale multiplies the rule's budget (1 except in the control --mutate=budget)"""
    ps = unit_exponents(res["free"], res["tol"] * SHARE * scale)
    cells = {}
    for k, c in enumerate(res["c"]):
        if k not in ps:
            cells[k] = None
            continue
        n, q = sig2(res["spread"][k])
        cells[k] = (Fraction(round_unit(c, ps[k])) * pow10(ps[k]), ps[k], Fraction(n) * pow10(q), q)
    return cells


def table_lines(cells):
    """the note's table, from {name: build_cells(...)}"""
    out = list(HEADER)
    for k in range(len(cells["Delta"])):
        row = []
        for name in NAMES:
            cell = cells[name][k]
            row += ["+0.5 (fixed)", "–"] if cell is None else [fmt(cell[0], cell[1]), fmt(cell[2], cell[3], signed=False)]
        out.append(f"| {k} | " + " | ".join(row) + " |")
    return out


def read_cells(lines):
    """{name: {k: cell}} of the table that follows the HEADER line in lines (as build_cells makes it)"""
    start = next((i for i, line in enumerate(lines) if line.strip() == HEADER[0]), None)
    if start is None:
        raise ValueError("the note has no table with the header " + HEADER[0])
    cells = {name: {} for name in NAMES}
    for line in lines[start + 2:]:
        if not line.startswith("|"):
            break
        f = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(f) != 5:
            raise ValueError(f"the table row {line!r} has {len(f)} columns, not 5")
        for name, (vc, sc) in zip(NAMES, ((f[1], f[2]), (f[3], f[4]))):
            cells[name][int(f[0])] = None if vc.endswith("(fixed)") else parse_cell(vc) + parse_cell(sc, signed=False)
    return cells


def mutate_cells(cells, res, kind):
    """a copy of cells with one control applied (the module docstring's Controls)"""
    cells = {name: dict(c) for name, c in cells.items()}
    d = cells["Delta"]
    if kind == "digit":                    # c_10 one digit fewer: the unit ten times coarser, the value rounded to it
        v, p, s, q = d[10]
        d[10] = (Fraction(round_unit(res["Delta"]["c"][10], p + 1)) * pow10(p + 1), p + 1, s, q)
    elif kind == "unit":                   # one printed value one unit off
        v, p, s, q = d[5]
        d[5] = (v + pow10(p), p, s, q)
    elif kind == "spread":                 # one spread twice as large
        v, p, s, q = d[4]
        n, q2 = sig2(2 * s)
        d[4] = (v, p, Fraction(n) * pow10(q2), q2)
    else:
        raise ValueError(f"no control {kind!r}")
    return cells


def check_cells(cells, res, D):
    """the checks (a)-(d) of the module docstring: {"a": problems, "b": ..., "c": ..., "d": ..., "stats": {name: numbers}}; D the points of (c)"""
    out = {"a": [], "b": [], "c": [], "d": [], "stats": {}}
    Dx = [1 / Fraction(float(d)) for d in D]
    for name in NAMES:
        r, cs = res[name], cells[name]
        printed, bound, budget = [], Fraction(0), r["tol"] * SHARE
        for k, c in enumerate(r["c"]):
            if k not in cs:
                out["a"].append(f"{name} c_{k}: no row")
                printed.append(c)
            elif (cs[k] is None) != (k not in r["free"]):
                out["a"].append(f"{name} c_{k}: " + ("a value where the fit fixes c_0" if cs[k] else f"fixed, but the fit has c_{k} free"))
                printed.append(c if cs[k] is None else cs[k][0])
            elif cs[k] is None:
                printed.append(c)
            else:
                v, p, s, q = cs[k]
                printed.append(v)
                bound += term_bound(k, p)
                if v != Fraction(round_unit(c, p)) * pow10(p):
                    out["a"].append(f"{name} c_{k}: printed {float(v):.12g}, the exact {float(c):.12g} rounded to 1e{p} is "
                                    f"{float(Fraction(round_unit(c, p)) * pow10(p)):.12g}")
                n, q2 = sig2(r["spread"][k])
                if (s, q) != (Fraction(n) * pow10(q2), q2):
                    out["d"].append(f"{name} c_{k}: printed spread {float(s):.1e}, recomputed {float(Fraction(n) * pow10(q2)):.1e}")
        e = [pk - ck for pk, ck in zip(printed, r["c"])]
        err = [(abs(series(e, x)), d) for x, d in zip(Dx, D)]
        measured, at = max(err)
        vs_data = max(abs(series(printed, x) - y) for x, y in r["pts"])
        out["stats"][name] = dict(tol=r["tol"], budget=budget, bound=bound, measured=measured, at=float(at), vs_data=vs_data)
        if bound > budget:
            out["b"].append(f"{name}: bound {float(bound):.3e} exceeds tol/10 = {float(budget):.3e}")
        if measured >= budget:
            out["c"].append(f"{name}: measured error {float(measured):.3e} at D = {float(at):.2f} reaches tol/10 = {float(budget):.3e}")
    return out


def summary_lines(out):
    """one line per series: tol, the bound, the measured error and the printed series against the data"""
    lines = []
    for name in NAMES:
        s = out["stats"][name]
        lines.append(f"{name}: tol {float(s['tol']):.2e} (exact minimizer, max |series - data| on the fit points), tol/10 {float(s['budget']):.2e}; "
                     f"rounding bound {float(s['bound']):.2e}, measured {float(s['measured']):.2e} (D = {s['at']:.2f}); "
                     f"printed series against the data {float(s['vs_data']):.2e}")
    return lines


def analyse_formula(inp=None, seeds=SEEDS, rhs=True):
    """({name: analyse(...)}, D) of formula.py's two fits; inp is formula.table_inputs() (read from formula.py when None), D the points of (c)"""
    if inp is None:
        import formula
        inp = formula.table_inputs()
    (x, y, w, m, c0), (xg, yg, wg, mg, cg), D = inp
    return {"Delta": analyse(x, y, w, m, c0, seeds, rhs), "gamma": analyse(xg, yg, wg, mg, cg, seeds, rhs)}, D


def planted(mutate=None):
    """a cubic through exact dyadic points (exact zero residual): (B, r, c, t, y, w), B the weighted design, c the planted coefficients"""
    t = np.arange(1, 65) / 64.0                        # max t = 1: the design's scale S is 1, so the planted c is in t as well
    w = 1.0 + (np.arange(64) % 3) / 2.0
    c = [3, -5, 7, -2]
    y = sum(float(cj) * t ** j for j, cj in enumerate(c))
    if mutate == "planted":
        y[7] += 1e-9
    B, r, _, _ = design(t, y, w, 3)
    return B, r, c, t, y, w


def selftest(mutate=None):
    ok = {}
    B, r, c, t, y, w = planted(mutate)
    S = Fraction(float(t.max()))
    ce = series_coefficients(exact_lstsq(B, r), S, 0, None)
    ok["1 planted cubic exact"] = ce == [Fraction(v) for v in c]
    # first-order theory in float64 on the same draws
    Bf, rf = np.array([[float(v) for v in row] for row in B]), np.array([float(v) for v in r])
    cs = np.array([float(v) for v in exact_lstsq(B, r)])
    err, scale = 0.0, 0.0
    for seed in range(SEEDS):
        Bp, rp = perturbed(B, r, seed)
        dB = np.array([[float(a - b) for a, b in zip(rowp, row)] for rowp, row in zip(Bp, B)])
        dr = np.array([float(a - b) for a, b in zip(rp, r)])
        pred = np.linalg.solve(Bf.T @ Bf, Bf.T @ (dr - dB @ cs)) * (-1.0 if mutate == "sign" else 1.0)
        got = np.array([float(a - b) for a, b in zip(exact_lstsq(Bp, rp), exact_lstsq(B, r))])
        err, scale = max(err, np.abs(got - pred).max()), max(scale, np.abs(got).max())
    ok["2 first-order theory"] = err <= 1e-5 * scale
    print(f"planted cubic: perturbed exact solves vs first-order theory, largest difference {err:.1e} of largest dc {scale:.1e}")
    # the rule and the format on planted cases
    f = Fraction(10 if mutate == "budget" else 1)
    top = {k: k - 10 for k in range(9)}
    units = [(range(0, 11), Fraction(16, 10 ** 10), {**top, 9: 0, 10: 1}),
             (range(0, 11), Fraction(144, 10 ** 11), {**top, 9: -1, 10: 1}),
             (range(0, 11), Fraction(145, 10 ** 11), {**top, 9: 0, 10: 1}),
             (range(1, 11), Fraction(23, 10 ** 11), {**{k: k - 11 for k in range(1, 7)}, **{k: k - 10 for k in range(7, 11)}})]
    ok_units = [unit_exponents(list(ks), b * f) == want for ks, b, want in units]
    ok_sig = [sig2(Fraction(7041, 10 ** 13)) == (70, -11), sig2(Fraction(996, 1000)) == (10, -1), sig2(Fraction(25, 2)) == (12, 0),
              sig2(Fraction(27, 2)) == (14, 0), sig2(Fraction(5)) == (50, -1)]
    cases = [(Fraction(16438931360, 10 ** 10), -10, "+1.6438931360"), (Fraction(-15266346), 0, "−1.5266346 × 10⁷"),
             (Fraction(70, 10 ** 11), -11, "7.0 × 10⁻¹⁰")]
    ok_fmt = [fmt(v, p, signed=s[0] in "+−") == s and parse_cell(s, signed=s[0] in "+−") == (v, p) for v, p, s in cases]
    ok["3 unit rule, sig2, cell format"] = all(ok_units) and all(ok_sig) and all(ok_fmt)
    print(f"planted cases: unit rule {sum(ok_units)} of {len(ok_units)}, sig2 {sum(ok_sig)} of {len(ok_sig)}, cell format {sum(ok_fmt)} of {len(ok_fmt)}")
    # the table's own checks, on the real fit
    res, D = analyse_formula()
    cells = {name: build_cells(res[name], f) for name in NAMES}
    out = check_cells(cells, res, D)
    failed = lambda o: "".join(k for k in "abcd" if o[k])
    ok["4 the printed table passes (a)-(d)"] = not failed(out)
    print(f"the printed table: checks failing: {failed(out) or 'none'}")
    for line in summary_lines(out):
        print("  " + line)
    want = {"digit": "bc", "unit": "a", "spread": "d"}
    got = {}
    for kind in want:
        got[kind] = failed(check_cells(mutate_cells(cells, res, kind), res, D))
        print(f"control '{kind}': checks failing: {got[kind] or 'none'} (must be {want[kind]})")
    one = 0
    for name in NAMES:
        for k in res[name]["free"]:
            ps = {j: cells[name][j][1] for j in res[name]["free"]}
            ps[k] += 1
            one += series_bound(ps) > res[name]["tol"] * SHARE
    print(f"one digit fewer on a single coefficient breaks (b): {one} of 21")
    ok["5 controls fail the checks they target"] = got == want and one == 21
    for k, v in ok.items():
        print(f"  criterion {k}: {'PASS' if v else 'FAIL'}")
    good_all = all(ok.values())
    print("PASS: every criterion holds" if good_all else "FAIL: a criterion does not hold")
    return 0 if good_all else 1


def main():
    a = sys.argv[1:]
    mutate = next((v.split("=", 1)[1] for v in a if v.startswith("--mutate=")), None)
    seeds = int(next((v.split("=", 1)[1] for v in a if v.startswith("--seeds=")), SEEDS))
    if "--selftest" in a:
        return selftest(mutate)
    if "--rounding" in a:
        import formula
        for name, f in zip(NAMES, formula.table_inputs()[:2]):
            for q, (n, ex, rms, mx) in rounding_ulps(*f).items():
                print(f"{name} {q}: {n} entries, {ex} exact, rms {rms:.2f} ulp, max {mx:.2f} ulp")
        return 0
    res, D = analyse_formula(None, seeds, "--no-rhs" not in a)
    if "--check" in a:
        path = next((v for v in a[a.index("--check") + 1:] if not v.startswith("--")),
                    os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "notes", "FORMULA_FORMS.md"))
        cells = read_cells(open(path, encoding="utf-8").read().split("\n"))
        if mutate:
            cells = mutate_cells(cells, res, mutate)
        out = check_cells(cells, res, D)
        what = {"a": "every printed value is the exact minimizer rounded to its unit",
                "b": "the bound of the printed units is at most tol/10",
                "c": "the measured rounding error is below tol/10",
                "d": "every spread equals the recomputed one to two digits"}
        n = sum(1 for name in NAMES for c in cells[name].values() if c is not None)
        print(f"{path}: {n} coefficients read" + (f" (control --mutate={mutate})" if mutate else ""))
        for k in "abcd":
            print(f"  ({k}) {what[k]}: {'FAIL' if out[k] else 'pass'}")
            for p in out[k]:
                print("      " + p)
        for line in summary_lines(out):
            print("  " + line)
        return 1 if any(out[k] for k in "abcd") or n != 21 else 0
    cells = {name: build_cells(res[name]) for name in NAMES}
    print("\n".join(table_lines(cells)))
    return 0


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    sys.exit(main())
