"""Test a' = lambda a + c a^3 for the size a of the l = 2 distortion against the published curves of size_curves.py.

    python3 cubic_amplitude_test.py                      # writes amplitude_fits.csv, amplitude_checks.csv, amplitude_plant.csv
                                                   # and amplitude_threshold.csv
    python3 cubic_amplitude_test.py --plant              # the planted test only
    python3 cubic_amplitude_test.py --plant --mutate=sign   # plants c = -8 under the same rules; must exit 1

a is the geometric mean, over half a period, of the largest pole-equator difference of the field (for Gundlach et al.'s
curves 3/2 max|psi_2|). lambda is this repository's l = 2 rate at D = 4 (cone_match_rates.csv). Each curve gives c from
a least squares fit of ln a - lambda tau = k + c integral(a^2) over several windows; the quoted range is the spread over
those windows, not a statistical error. Gundlach et al.'s curves are used as ratios to their eps^2 = 1e-4 curve, which
removes the mode's own oscillation.

The planted test recovers c = +8 from synthetic curves carrying the papers' own scatter. Exit 1 unless it does so at the
size of the eps^2 = 0.75 curve; its other rows show the sizes and ratios from which c cannot be recovered.
"""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
import la                                                                       # noqa: E402

DELTA = 3.445452402
HALF = DELTA / 4                                        # half width of the running mean
KAPPA_GBH = -0.03                                       # divided out of Gundlach et al.'s Figures 14 and 15
STEP = 0.05
PLANT_C, TRIALS = 8.0, 200
# window starts and ends in tau, per data set
WINDOWS = {"small": ((1, 2, 3), (6, 7.1)), "large": ((1, 1.5, 2), (4, 4.4)), "gbh": ((-0.6, 1, 2), (8, 9, 10.5))}
END_PERTURBATIVE = 5.25                                 # the eps^2 = 0.75 curve of Figure 12 is cut here
# Delta by three methods, Baumgarte Table I; delta ln Delta, Gundlach et al. section on the threshold
DELTA_B18 = {0.0: (3.47, 3.46, 3.46), 0.01: (3.47, 3.47, 3.45), 0.5: (3.39, 3.37, 3.35), 0.75: (2.87, 2.80, 2.75)}
DLNDELTA_GBH = {0.5: -8e-4, 0.75: -64e-4}


def rate_d4():
    for r in csv.DictReader(open(os.path.join(HERE, "cone_match_rates.csv"))):
        if float(r["D"]) == 4 and r["rank"] == "2" and r["case"] == "base":
            return float(r["re"])
    sys.exit("cone_match_rates.csv has no base row at D 4")


def read_b18():
    """{eps2: (tau, ln size)} on the STEP grid"""
    raw = {}
    for r in csv.DictReader(open(os.path.join(HERE, "size_curves.csv"))):
        e = float(r["eps2"])
        raw.setdefault(e, []).append((float(r["T0"]), math.log(e * float(r["dphi_over_eps2"]))))
    out = {}
    for e, points in raw.items():
        t, v = np.array(points).T
        grid = np.arange(0, (END_PERTURBATIVE if e == 0.75 else t[-1]) + 1e-9, STEP)
        out[e] = (grid, np.interp(grid, t, v))
    return out


def read_gbh():
    """{(figure, eps2): (tau, width, largest)} of the curves as drawn"""
    raw = {}
    for r in csv.DictReader(open(os.path.join(HERE, "size_curves_gbh.csv"))):
        lo, hi = float(r["min"]), float(r["max"])
        raw.setdefault((int(r["figure"]), float(r["eps2"])), []).append((float(r["tau"]), hi - lo, max(-lo, hi)))
    return {k: tuple(np.array(v).T) for k, v in raw.items()}


def running(t, ln):
    """the running geometric mean over half a period"""
    n = int(round(HALF / STEP))
    mean = np.convolve(ln, np.ones(2 * n + 1) / (2 * n + 1), mode="valid")
    return t[n:n + len(mean)], np.exp(mean)


def integral(t, f):
    return np.concatenate([[0], np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(t))])


def fit(t, y, i, window):
    """(k, c) of y = k + c i over the windows' points"""
    pick = (t >= window[0] - 1e-9) & (t <= window[1] + 1e-9)
    return la.lstsq(np.column_stack([np.ones(pick.sum()), i[pick] - i[pick][0]]), y[pick], cov=False).x


def windows(t, key):
    starts, ends = WINDOWS[key]
    return [(max(a, t[0]), min(b, t[-1])) for a in starts for b in ends if min(b, t[-1]) - max(a, t[0]) >= 2]


def cubic(t, a, lam, key):
    """c from each window"""
    return [fit(t, np.log(a) - lam * t, integral(t, a * a), w)[1] for w in windows(t, key)]


def slope(t, a, window):
    pick = (t >= window[0]) & (t <= window[1])
    return la.lstsq(np.column_stack([np.ones(pick.sum()), t[pick]]), np.log(a[pick]), cov=False).x[1]


def exact(t, a0, lam, c):
    """a(t) of a' = lambda a + c a^3 with a(t[0]) = a0"""
    u = -c / lam + (1 / a0 ** 2 + c / lam) * np.exp(-2 * lam * (t - t[0]))
    return np.where(u > 0, 1 / np.sqrt(np.where(u > 0, u, 1)), np.nan)


def gbh_level(gbh, eps2):
    t, _, peak = gbh[(14, eps2)]
    return running(t, np.log(1.5 * eps2 * np.exp(KAPPA_GBH * t) * peak))


def gbh_ratio(gbh, figure, eps2):
    """(tau, running mean of the width over that of eps^2 = 1e-4)"""
    t, width, _ = gbh[(figure, eps2)]
    t0, width0, _ = gbh[(figure, 1e-4)]
    common = np.intersect1d(np.round(t, 2), np.round(t0, 2))
    pick = np.isin(np.round(t, 2), common)
    pick0 = np.isin(np.round(t0, 2), common)
    return running(t[pick], np.log(width[pick] / width0[pick0]))


def gbh_fits(gbh, figure, eps2):
    """[(c, extra rate)] from each window: ln ratio = k + c integral(a^2), a the family's own level"""
    t, ratio = gbh_ratio(gbh, figure, eps2)
    ta, a = gbh_level(gbh, eps2)
    a = np.interp(t, ta, a)
    out = []
    for w in windows(t, "gbh"):
        out.append((fit(t, np.log(ratio), integral(t, a * a), w)[1], slope(t, ratio, w)))
    return out, float(np.exp(np.mean(np.log(a[(t >= 1) & (t <= 9)]))))


def peak_over_mean(t, ln, level):
    """the largest ratio of the curve to its running mean, from tau = 1 on"""
    tr, a = level
    pick = (t >= 1) & (t <= tr[-1])
    return float(np.exp((ln[pick] - np.log(np.interp(t[pick], tr, a))).max()))


def threshold(c, spread):
    """rows of A* = sqrt(-lambda / c), c taken as the same at every D"""
    rates = {float(r["D"]): float(r["re"]) for r in csv.DictReader(open(os.path.join(HERE, "cone_match_rates.csv")))
             if r["rank"] == "2" and r["case"] == "base"}
    zero = 3.95 + 0.05 * rates[3.95] / (rates[3.95] - rates[4.0])             # linear between the two rates
    rows = []
    for D, lam in sorted(list(rates.items()) + [(zero, 0.0)]):
        size = [f"{math.sqrt(max(-lam, 0) / k) + 0.0:.4g}" if lam <= 0 else "" for k in (c, spread[1], spread[0])]
        rows.append([f"{D:.4g}", f"{lam:.6f}", f"{c:.3g}"] + size)
    return rows


def plant(lam, b18, gbh, mutate):
    """recover a planted c from synthetic curves with the papers' own noise; returns (rows, all passed)"""
    true = -PLANT_C if mutate == "sign" else PLANT_C
    rng = np.random.default_rng(1335)
    noises = {}
    for e in (0.01, 0.5):
        t, ln = b18[e]
        noises[f"B18 eps2={e:g}"] = ln - ln.mean() - lam * (t - t.mean())
    rows = []
    for e, key in ((0.5, "small"), (0.75, "large")):
        t = b18[e][0]
        a_real = running(*b18[e])
        a0 = float(np.interp(1, *a_real))
        clean = exact(np.concatenate([[1.0], t]), a0, lam, true)[1:]          # a(1) as measured
        for name, noise in noises.items():
            found = []
            for _ in range(TRIALS):
                ln = np.log(clean) + np.roll(np.resize(noise, len(t)), rng.integers(len(t)))
                found.append(np.median(cubic(*running(t, ln), lam, key)))
            rows.append((f"size of eps2={e:g}", name, true, found))
    ta, ratio_f2 = gbh_ratio(gbh, 15, 0.75)
    _, ratio_psi = gbh_ratio(gbh, 14, 0.75)
    noise = np.log(ratio_psi) - np.log(ratio_f2)
    noise = noise - noise.mean()
    t_level, a = gbh_level(gbh, 0.75)
    a = np.interp(ta, t_level, a)
    found = []
    for _ in range(TRIALS):
        y = math.log(1.5) + true * integral(ta, a * a) + np.roll(noise, rng.integers(len(noise)))
        found.append(np.median([fit(ta, y, integral(ta, a * a), w)[1] for w in windows(ta, "gbh")]))
    rows.append(("Gundlach et al. ratio, eps2=0.75", "psi2 minus f2", true, found))
    out = []
    for case, name, c, found in rows:
        found = np.array(found)
        recovered = float(np.mean(np.sign(found) == np.sign(PLANT_C)))
        median = float(np.median(found))
        passed = recovered >= 0.9 and abs(median - PLANT_C) <= 0.3 * PLANT_C
        out.append((case, name, c, len(found), f"{recovered:.3f}", f"{median:.3f}", f"{np.percentile(found, 16):.3f}",
                    f"{np.percentile(found, 84):.3f}", int(passed)))
    return out, all(r[-1] for r in out if r[0] == "size of eps2=0.75")


def write(name, head, rows):
    with open(os.path.join(HERE, name), "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def main(argv):
    mutate = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), None)
    lam = rate_d4()
    b18, gbh = read_b18(), read_gbh()
    planted, ok = plant(lam, b18, gbh, mutate)
    head = ["case", "noise", "planted_c", "trials", "sign_recovered", "median_c", "p16", "p84", "passed"]
    for row in planted:
        print(dict(zip(head, row)))
    if "--plant" in argv:
        print("PASS" if ok else "FAIL: the planted term is not recovered")
        return 0 if ok else 1
    if mutate:
        sys.exit("--mutate goes with --plant")
    write("amplitude_plant.csv", head, planted)

    fits = []
    for e in (0.01, 0.5, 0.75):
        t, a = running(*b18[e])
        key = "large" if e == 0.75 else "small"
        rates = [slope(t, a, w) for w in windows(t, key)]
        c = cubic(t, a, lam, key) if e > 0.01 else [math.nan]           # at 1e-2 the cube is far below the noise
        level = float(np.exp(np.mean(np.log(a[t >= 1]))))
        peak = peak_over_mean(b18[e][0], b18[e][1], running(*b18[e]))
        fits.append(("Baumgarte Fig. 12", e, level, np.median(rates), min(rates), max(rates), np.median(c), min(c), max(c),
                     peak))
    for figure, what in ((14, "psi2"), (15, "f2")):
        for e in (0.1, 0.5, 0.75):
            out, level = gbh_fits(gbh, figure, e)
            t, _, largest = gbh[(14, e)]
            peak = peak_over_mean(t, np.log(1.5 * e * np.exp(KAPPA_GBH * t) * largest), gbh_level(gbh, e))
            c, extra = [o[0] for o in out], [o[1] for o in out]
            fits.append((f"GBH Fig. {figure} ({what})", e, level, lam + np.median(extra), lam + min(extra), lam + max(extra),
                         np.median(c), min(c), max(c), peak))
    tested = {("Baumgarte Fig. 12", 0.5): "size of eps2=0.5", ("Baumgarte Fig. 12", 0.75): "size of eps2=0.75",
              ("GBH Fig. 14 (psi2)", 0.75): "Gundlach et al. ratio, eps2=0.75"}
    verdict = lambda case: "pass" if all(p[-1] for p in planted if p[0] == case) else "fail"
    write("amplitude_fits.csv",
          ["curve", "eps2", "level_a", "rate", "rate_min", "rate_max", "c", "c_min", "c_max", "peak_over_mean", "planted"],
          [[r[0], f"{r[1]:g}"] + [f"{float(v):.6g}" for v in r[2:]]
           + [verdict(tested[r[0], r[1]]) if (r[0], r[1]) in tested else ""] for r in fits])
    used = next(r for r in fits if r[0].startswith("Baum") and r[1] == 0.75)
    write("amplitude_threshold.csv", ["D", "lambda", "c", "A_star", "A_star_low", "A_star_high"],
          threshold(float(used[6]), (float(used[7]), float(used[8]))))
    for r in fits:
        print(r[0], r[1], " ".join(f"{float(v):.4g}" for v in r[2:]))

    # checks against numbers the fit did not use
    checks = []
    c_half = next(float(r[6]) for r in fits if r[0].startswith("Baum") and r[1] == 0.5)
    t, a = running(*b18[0.75])
    start = float(np.interp(1, t, a))
    later = t >= 1 - 1e-9
    for c, label in ((c_half, "c from the eps2=0.5 curve"), (0.0, "c = 0")):
        predicted = exact(t[later], start, lam, c)
        for tau in (2, 3, 4):
            checks.append((f"Fig. 12 eps2=0.75 size at T0={tau}, {label}", float(np.interp(tau, t[later], predicted)),
                           float(np.interp(tau, t, a))))
    for e in (0.5, 0.75):
        tr, ratio = gbh_ratio(gbh, 14, e)
        tl, level = gbh_level(gbh, e)
        level = np.interp(tr, tl, level)
        span = (tr >= 1 - 1e-9) & (tr <= 9 + 1e-9)
        gain = math.exp(c_half * integral(tr[span], level[span] ** 2)[-1])
        checks.append((f"GBH psi2 eps2={e:g} ratio at tau 9 over tau 1, c from Fig. 12 eps2=0.5", gain,
                       float(np.interp(9, tr, ratio) / np.interp(1, tr, ratio))))
    zero = np.mean(DELTA_B18[0.0])
    for e in (0.5, 0.75):
        a2 = next(float(r[2]) for r in fits if r[0].startswith("Baum") and r[1] == e) ** 2
        checks.append((f"Baumgarte (Delta shift)/a^2, eps2={e:g}", None, (np.mean(DELTA_B18[e]) - zero) / a2))
        a2 = gbh_fits(gbh, 14, e)[1] ** 2
        checks.append((f"Gundlach et al. (Delta shift)/a^2, eps2={e:g}", None, DLNDELTA_GBH[e] * DELTA / a2))
    write("amplitude_checks.csv", ["quantity", "predicted", "read"], [(q, "" if p is None else f"{p:.4g}", f"{m:.4g}") for q, p, m in checks])
    for q, p, m in checks:
        print(q, "predicted", p, "read", round(float(m), 4))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
