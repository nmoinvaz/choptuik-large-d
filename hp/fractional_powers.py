#!/usr/bin/env python3
"""Turning-point powers n^(-1/3) and n^(-2/3), n = D - 2, in the 1/D fits of Delta(D) (issue #430).

README, "Is the period analytic in 1/D?": the held-out test (dd_fits_mp.py 10 45 --clean --dmax=60.1) fits a degree-d
polynomial in 1/D to the cleaned points on 10 <= D <= 45 and measures the worst error on 45 < D <= 60.1. Here one extra
column c n^-q (q = 1/3 or 2/3) is added to that fit, one at a time. Every fit is dd_fits_mp.fit (60 digits, its `extra`
argument), unedited. The coefficient's standard error comes from the same fitter applied to the column alone
(Frisch-Waugh-Lovell): with r = column - its fit on the polynomial basis, c = sum r y / sum r^2 and
SE_sigma = sqrt(sum r^2 sigma^2) / sum r^2. That is the error from the data's error bars through the unweighted fit
(a fit standard error, neither a bound nor a spread over fit choices); the check X ties it to the joint fit's c.

    planted-delta   synthetic Delta with a planted c0 n^-q on the real D grid, the data's error bars as noise.
                    Truth = the degree-d 1/D fit to the real cleaned points (in the fitted class). Criteria and
                    controls were posted on the issue before the run (comments 7372916851 and 7372994777).
    real-delta      the same fits on the real points: c, SE_sigma, SE_res, held-out with and without the term,
                    the single-fit change of the limit, and the verdict rule of planted-verdict.
    planted-verdict calibration of that verdict rule on synthetic Delta (truth of degree 18, noise at the data's bars
                    and at the real scatter): false-positive rate at c0 = 0, detection at c0 > 0. Criteria and
                    controls of both were posted on the issue before the run (comment 7374475728).
    grid-validate   the column-adding fitter of the 48-fit grid against dd_fits_mp.fit(extra=...) on real points.
    grid-planted    dinf_budget.grid itself with its fitter swapped for that one, on planted_dinf's synthetic Delta
                    with a planted c0 n^-q: the without-term grid, the with-term grid, and the existing criteria.
                    Criteria and controls were posted on the issue before the run (comment 7376567693).
    t1-check        the without-term grid on seed 1 against the stored planted_dinf.json T1, with the D set
                    optionally cut to the stored run's size.
    grid-real       dinf_budget.grid on the real points: unchanged, then with n^-1/3, then with n^-2/3 added.
    grid-null-with  the with-term grid on null planted data, seeds 4 to 10, both q: the estimator's noise.
    grade-real      the verdict on the real grids against README, the ten null seeds and the planted cells.
                    Criteria and controls were posted on the issue before the run (comment 7378556261).
    graph-real      real_grid.svg: the three real grids' ranges and centres against README's bar.
    gamma-validate  gamma_compare.fit_lam(extra=...) against a 60-digit normal-equations solve (lambda = 1/gamma).
    gamma-planted   synthetic lambda with a planted c0 n^-q at the real D, noise 1e-12: recovery and detection in
                    the cells of gamma_compare.main(), after a rule that picks the cells where noise, not
                    truncation, sets the coefficient.
    gamma-real      the same fits on the real lambda: lambda_inf - 2, the coefficient and the change of gamma(D).
                    Criteria and controls were posted on the issue before the run (comment 7376980089).

    python3 hp/fractional_powers.py planted-delta --out ../choptuik-large-d-raw/I430-dh170/s1 [--mutate=sign|se|noterm|proj]

Exit 1 when a graded criterion fails; a --mutate run must exit 1 (the control fires).
"""
import argparse
import json
import os
import random
import sys
import time

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import dd_fits_mp as F  # noqa: E402
import dinf_budget as B  # noqa: E402
import gamma_compare as GC  # noqa: E402
import planted_dinf as PD  # noqa: E402
from data_graphs import (INK, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, host_specs,  # noqa: E402
                         legend, marker)
from data_stamp import data_stamp  # noqa: E402
from raw_out import FLAG, data_folder, require_raw  # noqa: E402

mp.mp.dps = 60
DMIN, DMAX, DFIT = 10, 60.1, 45
QS = {"1/3": mp.mpf(1) / 3, "2/3": mp.mpf(2) / 3}
C0S = ("0", "1e-5", "1e-4", "1e-3", "1e-2", "1e-1")
Z_MAX, RMS_MAX, MEAN_MAX, X_TOL, RATIO_MIN, CHI_SEEDS = 3.5, 1.6, 1.0, 1e-6, 20.0, 0.9
NULL_DRAWS, NULL_SEED, NULL_Q = 4000, 12345, 0.99
BAR, GRID_LIM_TOL, GRID_C_TOL, GRID_R_TOL, GRID_MAX_S, EXP_SHIFT = 1.5e-8, 1e-20, 1e-15, 1e-13, 900, mp.mpf("0.1")
# BAR is the bar of the 48 fits on D <= 60.1 and 61.03 (dinf_budget.py --dsnap=61.03), the window of every grid here


def load_err():
    """{D: Delta_err} of the continuation rows of delta_dd.csv, keyed as dd_fits_mp.load_points keys them."""
    err = {}
    for line in list(open(os.path.join(HERE, "data", "delta_dd.csv")))[1:]:
        c = line.strip().split(",")
        if not c[6].startswith("lowD"):
            err[round(float(c[0]), 6)] = float(c[7])
    return err


def setup():
    pts, _ = F.load_points()
    base = F.clean(pts, sorted(d for d in pts if DMIN <= d <= DMAX), verbose=False)
    return pts, load_err(), base, [d for d in base if d <= DFIT], [d for d in base if d > DFIT]


def column(q):
    return lambda D: (mp.mpf(D) - 2) ** -q


def fwl(fitD, q, deg):
    """residual of the column n^-q after its degree-deg fit in 1/D on fitD, through the production fitter"""
    col = column(q)
    e = {D: col(D) for D in fitD}
    ev, _, _ = F.fit(e, fitD, "1/D", deg)
    return [e[D] - ev(D) for D in fitD]


def coef_se(r, y, sig):
    s2 = mp.fsum(v * v for v in r)
    return mp.fsum(a * b for a, b in zip(r, y)) / s2, mp.sqrt(mp.fsum((a * s) ** 2 for a, s in zip(r, sig))) / s2


def projector(fitD, deg):
    t = np.array([1 / d for d in fitD])
    u = (2 * t - (t.min() + t.max())) / (t.max() - t.min())
    Q, _ = np.linalg.qr(np.polynomial.chebyshev.chebvander(u, deg))
    return np.eye(len(u)) - Q @ Q.T


def null_chi2(fitD, sig, deg):
    """simulated null law of sum (residual / sigma)^2 of the unweighted degree-deg fit under noise sigma"""
    M = projector(fitD, deg)
    rng = np.random.default_rng(NULL_SEED)
    s = np.array(sig)
    e = rng.normal(size=(NULL_DRAWS, len(s))) * s
    return np.sum((e @ M.T / s) ** 2, axis=1)


def check_projector(fitD, sig, deg, mut):
    """P: the numpy projector behind the null law equals dd_fits_mp.fit's residual map (to 1e-9 of the noise)"""
    rng = random.Random(7)
    eps = [rng.gauss(0, 1) * s for s in sig]
    ev, _, _ = F.fit({D: mp.mpf(v) for D, v in zip(fitD, eps)}, fitD, "1/D", deg)
    r = np.array([float(mp.mpf(v) - ev(D)) for D, v in zip(fitD, eps)])
    dev = np.max(np.abs(r - projector(fitD, deg + 1 if mut == "proj" else deg) @ np.array(eps))) / max(map(abs, eps))
    return dev, dev <= 1e-9


def planted(truth, base, err, z, c0, q, sign):
    col = column(q)
    return {D: truth[D] + sign * c0 * col(D) + mp.mpf(err[D]) * mp.mpf(z[D]) for D in base}


def run_one(y, fitD, hold, err, q, deg, mut, term_only=False):
    ev1, res, c = F.fit(y, fitD, "1/D", deg, column(q))
    row = {"c": float(c), "res": float(res)}
    if term_only:
        return row, c
    ev0 = ev1 if mut == "noterm" else F.fit(y, fitD, "1/D", deg)[0]
    row["held0"] = float(max(abs(ev0(D) - y[D]) for D in hold))
    row["held1"] = float(max(abs(ev1(D) - y[D]) for D in hold))
    row["chi0"] = float(mp.fsum(((y[D] - ev0(D)) / err[D]) ** 2 for D in fitD))
    return row, c


def planted_delta(a):
    T0 = time.time()
    qs = a.qs.split(",")
    degs = [int(v) for v in a.degs.split(",")]
    c0s = a.c0s.split(",")
    mut = a.mutate
    pts, err, base, fitD, hold = setup()
    sig = [err[D] for D in fitD]
    print(f"{len(base)} cleaned points {base[0]:.2f}..{base[-1]:.2f}; fit {len(fitD)} on D <= {DFIT}, "
          f"{len(hold)} held out; bars {min(sig):.1e}..{max(sig):.1e}; mutate {mut or 'none'}", flush=True)
    for d in degs:
        dev, ok = check_projector(fitD, sig, d, mut)
        print(f"P deg {d}: projector vs fit residual {dev:.2e} -> {'ok' if ok else 'FAIL'}", flush=True)
        if not ok:
            sys.exit(1)
    tag = f"planted_delta{'_mutate-' + mut if mut else ''}"
    path = os.path.join(a.out, tag + ".jsonl")
    require_raw(path, allow=a.allow_unraw)
    rows = {}
    if os.path.exists(path):
        for line in open(path):
            r = json.loads(line)
            rows[r["key"]] = r
    fh = open(path, "a")

    def keep(key, r):
        r["key"] = key
        rows[key] = r
        fh.write(json.dumps(r) + "\n")
        fh.flush()

    z = {}
    for s in range(1, a.seeds + 1):
        rng = random.Random(s)
        z[s] = {D: rng.gauss(0, 1) for D in base}
    truth, se, nul = {}, {}, {}
    for d in set(degs) | {d + 2 for d in degs}:
        ev, _, _ = F.fit(pts, base, "1/D", d)
        truth[d] = {D: ev(D) for D in base}
    for d in degs:
        nul[d] = np.quantile(null_chi2(fitD, sig, d), NULL_Q)
    print(f"truth fits and null laws done ({time.time() - T0:.0f} s); chi2 0.99 quantiles of the null law "
          + ", ".join(f"deg {d}: {nul[d]:.1f}" for d in degs), flush=True)
    sgn = -1 if mut == "sign" else 1
    for q in qs:
        for d in degs:
            r = fwl(fitD, QS[q], d)
            se[q, d] = coef_se(r, [mp.mpf(0)] * len(fitD), sig)[1]
            print(f"q {q} deg {d}: |r_e| rms {mp.nstr(mp.sqrt(mp.fsum(v * v for v in r) / len(r)), 3)}, "
                  f"SE_sigma(c) {mp.nstr(se[q, d], 4)}  ({time.time() - T0:.0f} s)", flush=True)
            for c0 in c0s:
                for s in range(1, a.seeds + 1):
                    key = f"{q}|{d}|{c0}|{s}"
                    if key in rows:
                        continue
                    y = planted(truth[d], base, err, z[s], mp.mpf(c0), QS[q], sgn)
                    row, c = run_one(y, fitD, hold, err, QS[q], d, mut)
                    cf = coef_se(r, [y[D] for D in fitD], sig)[0]
                    row["x"] = float(abs(c - cf) / se[q, d])
                    keep(key, row)
                print(f"  c0 {c0:>5s}: done ({time.time() - T0:.0f} s)", flush=True)
            for s in range(1, a.seeds + 1):       # beyond class: truth of degree d + 2, no planted term
                key = f"bc|{q}|{d}|{s}"
                if key in rows:
                    continue
                y = planted(truth[d + 2], base, err, z[s], mp.mpf(0), QS[q], 1)
                row, _ = run_one(y, fitD, hold, err, QS[q], d, mut, term_only=True)
                keep(key, row)
            print(f"  beyond class (truth degree {d + 2}): done ({time.time() - T0:.0f} s)", flush=True)
    fh.close()
    return grade(rows, qs, degs, c0s, se, nul, a, mut, tag)


def grade(rows, qs, degs, c0s, se, nul, a, mut, tag):
    S = range(1, a.seeds + 1)
    out, bad, table = {}, [], []
    for q in qs:
        for d in degs:
            sE = float(se[q, d]) / (10 if mut == "se" else 1)
            res = {"se": float(se[q, d])}
            get = lambda c0, f: [rows[f"{q}|{d}|{c0}|{s}"][f] for s in S]  # noqa: E731
            R1 = R2 = R3 = X = True
            c0_star = None
            for c0 in c0s:
                c = np.array(get(c0, "c"))
                pull = (c - float(c0)) / sE
                r1, r2, r3 = np.max(np.abs(pull)) <= Z_MAX, abs(np.mean(c) - float(c0)) <= MEAN_MAX * sE, \
                    np.sqrt(np.mean(pull ** 2)) <= RMS_MAX
                R1, R2, R3 = R1 and r1, R2 and r2, R3 and r3
                X = X and max(get(c0, "x")) <= X_TOL
                ratio = np.array(get(c0, "held0")) / np.array(get("0", "held0"))
                chi = np.array(get(c0, "chi0"))
                if c0_star is None and np.min(ratio) >= RATIO_MIN:
                    c0_star = c0
                res[c0] = {"mean_pull": float(np.mean(pull)), "rms_pull": float(np.sqrt(np.mean(pull ** 2))),
                           "max_abs_pull": float(np.max(np.abs(pull))), "mean_c": float(np.mean(c)),
                           "min_ratio": float(np.min(ratio)), "max_x": float(max(get(c0, "x"))),
                           "chi0_over_q99": float(np.median(chi) / nul[d]), "frac_chi_above_q99": float(np.mean(chi > nul[d])),
                           "frac_held1_over_held0": float(np.median(np.array(get(c0, "held1")) / np.array(get(c0, "held0"))))}
                table.append((q, d, c0, res[c0]))
            c = np.array(get("0", "c")) / sE
            C1, C2, C3 = np.max(np.abs(c)) <= Z_MAX, np.sqrt(np.mean(c ** 2)) <= RMS_MAX, abs(np.mean(c)) <= MEAN_MAX
            chi0 = np.array(get("0", "chi0"))
            C4 = np.mean(chi0 <= nul[d]) >= CHI_SEEDS
            ctrl = bool(np.all(np.array(get(c0s[-1], "chi0")) > nul[d]))
            R4 = c0_star is not None and float(c0_star) <= 0.1
            bc = np.array([rows[f"bc|{q}|{d}|{s}"]["c"] for s in S]) / sE
            res.update({"R1": bool(R1), "R2": bool(R2), "R3": bool(R3), "R4": bool(R4), "c0_star": c0_star,
                        "X": bool(X), "C1": bool(C1), "C2": bool(C2), "C3": bool(C3), "C4": bool(C4),
                        "C4_control_fires": ctrl,
                        "beyond_class": {"mean_pull": float(np.mean(bc)), "rms_pull": float(np.sqrt(np.mean(bc ** 2))),
                                         "max_abs_pull": float(np.max(np.abs(bc)))}})
            names = [n for n in ("R1", "R2", "R3", "R4", "X", "C1", "C2", "C3", "C4") if not res[n]]
            if not ctrl:
                names.append("C4_control")
            res["failed"] = names
            bad += [f"{q}/{d}:{n}" for n in names]
            out[f"{q}|{d}"] = res
    print(f"\n{'q':>3s} {'deg':>3s} {'c0':>6s} {'mean pull':>10s} {'rms pull':>9s} {'max|pull|':>9s} {'min ratio':>10s} "
          f"{'chi0/q99':>9s} {'max x':>8s}")
    for q, d, c0, r in table:
        print(f"{q:>3s} {d:>3d} {c0:>6s} {r['mean_pull']:10.2f} {r['rms_pull']:9.2f} {r['max_abs_pull']:9.2f} "
              f"{r['min_ratio']:10.3g} {r['chi0_over_q99']:9.3g} {r['max_x']:8.1e}")
    for k, v in out.items():
        print(f"q|deg {k}: SE_sigma {v['se']:.3e}  failed {v['failed'] or 'none'}  c0* {v['c0_star']}  "
              f"beyond class mean pull {v['beyond_class']['mean_pull']:+.2f} rms {v['beyond_class']['rms_pull']:.2f}")
    json.dump({"criteria_failed": bad, "mutate": mut, "results": out},
              open(os.path.join(a.out, tag + ".json"), "w"), indent=1)
    print(f"{'FAIL' if bad else 'PASS'}: {bad or 'every graded criterion holds'}", flush=True)
    return 1 if bad else 0


FITS = [(dfit, d) for dfit in (37.5, 45) for d in (16, 18)]
INFO_FITS = [(dfit, d) for dfit in (37.5, 45) for d in (14, 20)]
V2_Z, V3_RATIO, V4_RATIO = 5.0, 3.0, 3.0
E_LO, E_HI = 0.5, 2.0
CAL_FP, CAL_DET, CAL_C0 = 1, 9, "1e-2"
LEVELS = {"bars": lambda D: 1.0, "real": lambda D: 4.9 if D < 35 else 0.57}
_FWL = {}


def fit_rows(pts, err, base, q, fits, sig_used=None):
    """one row per (fit end, degree): the fit of pts on D <= fit end with the column n^-q, and without it"""
    out = {}
    for dfit, d in fits:
        fitD = [D for D in base if D <= dfit]
        hold = [D for D in base if D > dfit]
        sig = [err[D] for D in fitD]
        if (q, dfit, d) not in _FWL:
            _FWL[q, dfit, d] = fwl(fitD, QS[q], d)
        r = _FWL[q, dfit, d]
        ev1, res1, c = F.fit(pts, fitD, "1/D", d, column(QS[q]))
        ev0, res0, _ = F.fit(pts, fitD, "1/D", d)
        cf, se = coef_se(r, [pts[D] for D in fitD], sig)
        s2 = mp.fsum(v * v for v in r)
        e = [pts[D] - ev1(D) for D in fitD]
        row = {"c": float(c), "se_sigma": float(se), "x": float(abs(c - cf) / se),
               "se_res": float(mp.sqrt(mp.fsum((a * b) ** 2 for a, b in zip(r, e))) / s2),
               "res0": float(res0), "res1": float(res1),
               "held0": float(max(abs(ev0(D) - pts[D]) for D in hold)),
               "held1": float(max(abs(ev1(D) - pts[D]) for D in hold)),
               "lim0": float(F.limit(ev0)), "lim1": float(F.limit(ev1)), "dlim": float(F.limit(ev1) - F.limit(ev0))}
        if sig_used:
            row["se_used"] = float(coef_se(r, [pts[D] for D in fitD], [sig_used[D] for D in fitD])[1])
        out[f"{dfit}|{d}"] = row
    return out


def verdict(rows, mut=None):
    """the rule: V1 one sign of c in all four fits, V2 |c| >= 5 SE_res in all, V3 max |c| <= 3 min |c|, V4 at fit
    end 45 the held-out max with the term is <= 1/3 of that without, at both degrees"""
    k = [f"{dfit}|{d}" for dfit, d in FITS]
    cs = [rows[i]["c"] for i in k]
    se = 3 if mut == "se" else 1
    v = {"V1": all(c > 0 for c in cs) or all(c < 0 for c in cs),
         "V2": all(abs(rows[i]["c"]) >= V2_Z * se * rows[i]["se_res"] for i in k),
         "V3": max(map(abs, cs)) <= V3_RATIO * min(map(abs, cs)),
         "V4": all(rows[f"45|{d}"]["held1"] * V4_RATIO <= rows[f"45|{d}"]["held0"] for d in (16, 18))}
    v["supported"] = all(v.values())
    if mut in ("always", "never"):
        v["supported"] = mut == "always"
    return v


def real_delta(a):
    T0 = time.time()
    pts, err, base, _, _ = setup()
    path = os.path.join(a.out, "real_delta.json")
    require_raw(path, allow=a.allow_unraw)
    out = {}
    for q in a.qs.split(","):
        rows = fit_rows(pts, err, base, q, FITS + INFO_FITS)
        out[q] = {"rows": rows, "verdict": verdict(rows)}
        print(f"\nq = {q}  ({time.time() - T0:.0f} s)   graded fits first, then info fits (degree 14, 20)")
        print(f"{'fit end':>7s} {'deg':>3s} {'c':>11s} {'SE_sigma':>9s} {'SE_res':>9s} {'c/SE_s':>8s} {'c/SE_r':>8s} "
              f"{'held0':>8s} {'held1':>8s} {'dlim':>9s}  x")
        for (dfit, d) in FITS + INFO_FITS:
            r = rows[f"{dfit}|{d}"]
            print(f"{dfit:7.1f} {d:3d} {r['c']:11.3e} {r['se_sigma']:9.2e} {r['se_res']:9.2e} "
                  f"{r['c'] / r['se_sigma']:8.1f} {r['c'] / r['se_res']:8.1f} {r['held0']:8.1e} {r['held1']:8.1e} "
                  f"{r['dlim']:9.1e}  {r['x']:.0e}" + ("" if (dfit, d) in FITS else "   (info)"))
        print("verdict:", out[q]["verdict"], flush=True)
    json.dump(out, open(path, "w"), indent=1)
    bad = [f"{q}|{k}" for q in out for k, r in out[q]["rows"].items() if r["x"] > X_TOL]
    print(f"X (column-only c equals joint c to {X_TOL} SE): {'FAIL ' + str(bad) if bad else 'pass'}")
    return 1 if bad else 0


def planted_verdict(a):
    T0 = time.time()
    pts, err, base, fitD, hold = setup()
    mut = a.mutate
    tag = "planted_verdict"
    path = os.path.join(a.out, tag + ".jsonl")
    require_raw(path, allow=a.allow_unraw)
    rows = {}
    if os.path.exists(path):
        for line in open(path):
            r = json.loads(line)
            rows[r["key"]] = r
    qs, levels, c0s = a.qs.split(","), a.levels.split(","), a.c0s.split(",")
    if not mut:
        fh = open(path, "a")
        ev, _, _ = F.fit(pts, base, "1/D", 18)
        truth = {D: ev(D) for D in base}
        print(f"truth fit done ({time.time() - T0:.0f} s)", flush=True)
        for lv in levels:
            sig_used = {D: err[D] * LEVELS[lv](D) for D in base}
            for q in qs:
                for c0 in c0s:
                    for s in range(1, a.seeds + 1):
                        key = f"{lv}|{q}|{c0}|{s}"
                        if key in rows:
                            continue
                        rng = random.Random(s)
                        z = {D: rng.gauss(0, 1) for D in base}
                        y = {D: truth[D] + mp.mpf(c0) * column(QS[q])(D) + mp.mpf(sig_used[D]) * mp.mpf(z[D])
                             for D in base}
                        r = {"key": key, "fits": fit_rows(y, err, base, q, FITS, sig_used)}
                        rows[key] = r
                        fh.write(json.dumps(r) + "\n")
                        fh.flush()
                    print(f"  {lv} q {q} c0 {c0:>5s}: done ({time.time() - T0:.0f} s)", flush=True)
        fh.close()
    out, bad = {}, []
    for lv in levels:
        for q in qs:
            res = {}
            for c0 in c0s:
                v = [verdict(rows[f"{lv}|{q}|{c0}|{s}"]["fits"], mut) for s in range(1, a.seeds + 1)]
                res[c0] = {"supported": int(sum(x["supported"] for x in v)),
                           **{n: int(sum(x[n] for x in v)) for n in ("V1", "V2", "V3", "V4")}}
                res[c0]["max_x"] = max(f["x"] for s in range(1, a.seeds + 1)
                                       for f in rows[f"{lv}|{q}|{c0}|{s}"]["fits"].values())
            ratio = {k: float(np.mean([rows[f"{lv}|{q}|0|{s}"]["fits"][k]["se_res"] * (3 if mut == "se" else 1)
                                       / rows[f"{lv}|{q}|0|{s}"]["fits"][k]["se_used"]
                                       for s in range(1, a.seeds + 1)])) for k in rows[f"{lv}|{q}|0|1"]["fits"]}
            fp = res["0"]["supported"] <= CAL_FP
            det = res[CAL_C0]["supported"] >= CAL_DET
            xok = all(r["max_x"] <= X_TOL for r in res.values())
            eok = all(E_LO <= v <= E_HI for v in ratio.values())
            det_lim = next((c for c in c0s if res[c]["supported"] >= CAL_DET), None)
            out[f"{lv}|{q}"] = {"by_c0": res, "se_res_over_se_used": ratio, "CAL1": fp, "CAL2": det, "X": xok, "E": eok,
                                "detection_limit": det_lim}
            bad += [f"{lv}/{q}:{n}" for n, ok in (("CAL1", fp), ("CAL2", det), ("X", xok), ("E", eok)) if not ok]
            print(f"noise {lv:4s} q {q}: supported out of {a.seeds} by c0: "
                  + ", ".join(f"{c} {res[c]['supported']}" for c in c0s)
                  + f"; SE_res/SE_used {min(ratio.values()):.2f}..{max(ratio.values()):.2f}; detection limit {det_lim}; "
                  f"CAL1 {fp} CAL2 {det} X {xok} E {eok}")
    json.dump({"criteria_failed": bad, "mutate": mut, "results": out},
              open(os.path.join(a.out, tag + (f"_mutate-{mut}" if mut else "") + ".json"), "w"), indent=1)
    print(f"{'FAIL' if bad else 'PASS'}: {bad or 'every graded criterion holds'}", flush=True)
    return 1 if bad else 0


def term_fitter(qq, store):
    """dinf_budget.fits_all_degrees with the column n^-qq added to the Chebyshev design: the same Gram-matrix route,
    one solve per degree on that degree's leading columns plus the column. The limit is the polynomial part at
    1/D = 0, where n^-qq vanishes; the column's coefficient goes into `store`, one {deg: c} per call."""
    def fits(pts, Ds, model):
        X, a, b = B.design(Ds, model)
        N, K = len(Ds), B.DMAX + 1
        y = [pts[d] for d in Ds]
        e = [(mp.mpf(d) - 2) ** -qq for d in Ds]
        sc = max(abs(v) for v in e)
        cols = [[X[i, j] for i in range(N)] for j in range(K)] + [[v / sc for v in e]]
        G = [[mp.mpf(0)] * (K + 1) for _ in range(K + 1)]
        for j in range(K + 1):
            for k in range(j, K + 1):
                G[j][k] = G[k][j] = mp.fsum(u * v for u, v in zip(cols[j], cols[k]))
        r = [mp.fsum(u * v for u, v in zip(cols[j], y)) for j in range(K + 1)]
        t0 = F.cheb_rows([mp.mpf(0)], a, b, B.DMAX)
        out, cs = {}, {}
        for deg in B.DEGS:
            idx = list(range(deg + 1)) + [K]
            sol = mp.lu_solve(mp.matrix([[G[i][j] for j in idx] for i in idx]), mp.matrix([r[i] for i in idx]))
            res = max(abs(mp.fsum(cols[j][i] * sol[n] for n, j in enumerate(idx)) - y[i]) for i in range(N))
            out[deg] = (mp.fsum(t0[0, j] * sol[j] for j in range(deg + 1)), res)
            cs[deg] = sol[deg + 1] / sc
        store.append(cs)
        return out
    return fits


def grid_with(pts, allD, qq):
    """dinf_budget.grid on pts with its fitter swapped for term_fitter(qq); qq None runs it unchanged. Returns its
    rows and, aligned with them, the column's coefficient."""
    store, orig = [], B.fits_all_degrees
    if qq is not None:
        B.fits_all_degrees = term_fitter(qq, store)
    try:
        rows = B.grid(pts, allD, verbose=False, dmaxes=(60.1, 61.03))
    finally:
        B.fits_all_degrees = orig
    return rows, [None if qq is None else store[i // len(B.DEGS)][r[4]] for i, r in enumerate(rows)]


def grid_validate(a):
    pts, _ = F.load_points()
    allD = sorted(pts)
    path = os.path.join(a.out, "grid_validate" + (f"_mutate-{a.mutate}" if a.mutate else "") + ".json")
    require_raw(path, allow=a.allow_unraw)
    shift = EXP_SHIFT if a.mutate == "exponent" else 0
    out, bad = [], 0
    for dmax, dmin, clean, model in ((60.1, 10, True, "1/D"), (60.1, 10, True, "1/n"), (61.03, 15, False, "1/D")):
        base = [d for d in allD if dmin <= d <= dmax]
        Ds = F.clean(pts, base, verbose=False) if clean else base
        for q in a.qs.split(","):
            store = []
            fits = term_fitter(QS[q] + shift, store)(pts, Ds, model)
            for deg in (14, 18):
                ev, _, c = F.fit(pts, Ds, model, deg, column(QS[q]))
                dl, dc = abs(fits[deg][0] - F.limit(ev)), abs(store[0][deg] - c) / abs(c)
                ok = bool(dl <= GRID_LIM_TOL and dc <= GRID_C_TOL)
                bad += not ok
                out.append({"dmax": dmax, "dmin": dmin, "clean": clean, "model": model, "q": q, "deg": deg,
                            "dlimit": float(dl), "dc_rel": float(dc), "ok": ok})
                print(f"D {dmin}..{dmax} {'clean' if clean else 'all'} {model} q {q} deg {deg}: limit differs "
                      f"{mp.nstr(dl, 2)}, c relatively {mp.nstr(dc, 2)}  {'ok' if ok else 'FAIL'}", flush=True)
    json.dump({"mutate": a.mutate, "rows": out}, open(path, "w"), indent=1)
    print(f"{'FAIL' if bad else 'PASS'}: {bad} of {len(out)} rows out of tolerance "
          f"(limit {GRID_LIM_TOL}, c {GRID_C_TOL} relative)", flush=True)
    return 1 if bad else 0


def grid_cells():
    """(term, q, c0, seed) in run order; term no = grid unchanged, with = n^-q added, exp = n^-(q + 0.1) added."""
    cells = []
    for s, c0 in ((1, "0"), (None, "1e-3"), (None, "exp"), (None, "1e-4"), (2, "0"), (3, "0")):
        if c0 == "0":
            cells += [("no", None, "0", s)] + [("with", q, "0", s) for q in QS]
        elif c0 == "exp":
            cells.append(("exp", "1/3", "1e-3", 1))
        else:
            for q in QS:
                cells += [("no", q, c0, 1), ("with", q, c0, 1)]
    return cells


def grid_key(term, q, c0, s):
    return f"{term}|{q or '-'}|{c0}|{s}"


def grid_planted(a):
    T0 = time.time()
    path = os.path.join(a.out, "grid_planted.jsonl")
    require_raw(path, allow=a.allow_unraw)
    rows = {}
    if os.path.exists(path):
        for line in open(path):
            r = json.loads(line)
            rows[r["key"]] = r
    if not a.mutate:
        real, _ = F.load_points()
        allD = sorted(real)
        base = F.clean(real, [d for d in allD if 10 <= d <= 61.03], verbose=False)
        ev, _, _ = F.fit(real, base, "1/D", 18)
        L = F.limit(ev)
        print(f"planted limit P(0) = {mp.nstr(L, 15)}  ({time.time() - T0:.0f} s)", flush=True)
        fh = open(path, "a")
        for term, q, c0, s in grid_cells():
            key = grid_key(term, q, c0, s)
            if key in rows:
                continue
            t1 = time.time()
            pts, _ = PD.make(allD, ev, None, None, seed=s)
            if c0 != "0":
                pts = {d: v + mp.mpf(c0) * (mp.mpf(d) - 2) ** -QS[q] for d, v in pts.items()}
            qq = None if term == "no" else QS[q] + (EXP_SHIFT if term == "exp" else 0)
            g, cs = grid_with(pts, allD, qq)
            lo, hi, n = B.quoted(g)
            used = [c for r, c in zip(g, cs) if r[7] and r[0] > 50 and c is not None]
            r = {"key": key, "term": term, "q": q, "c0": c0, "seed": s, "n": n, "lo": float(lo - L),
                 "hi": float(hi - L), "centre": float((lo + hi) / 2 - L), "seconds": time.time() - t1,
                 "cmin": float(min(used)) if used else None, "cmax": float(max(used)) if used else None,
                 "rows": [{"dmax": x[0], "dmin": x[1], "clean": x[2], "model": x[3], "deg": x[4],
                           "dl": float(x[5] - L), "res": float(x[6]), "used": x[7],
                           "c": None if c is None else float(c)} for x, c in zip(g, cs)]}
            rows[key] = r
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            print(f"  {key}: {n} fits, range {r['lo']:.3e} .. {r['hi']:.3e}, centre {r['centre']:.3e}  "
                  f"({r['seconds']:.0f} s, total {time.time() - T0:.0f} s)", flush=True)
            if r["seconds"] > a.max_grid_s:
                print(f"STOP: a grid took {r['seconds']:.0f} s, over the {a.max_grid_s} s limit", flush=True)
                return 3
        fh.close()
    return grade_grid(rows, a)


def grade_grid(rows, a):
    mut = a.mutate
    t1 = json.load(open(os.path.join(HERE, "data", "planted_dinf.json")))["T1"]
    rr = rows[grid_key("no", None, "0", 2 if mut == "seed2" else 1)]
    dev = max(abs(rr[k] - t1[n]) for k, n in (("lo", "lo_minus_L"), ("hi", "hi_minus_L"), ("centre", "centre_minus_L")))
    R = dev <= GRID_R_TOL

    def inside(r):
        return r["lo"] <= 0 <= r["hi"]

    def old_test(r):
        return inside(r) and abs(r["centre"]) <= BAR

    nul = [rows[grid_key("no", None, "0", s)] for s in (1, 2, 3)]
    pl_no = [rows[grid_key("no", q, c0, 1)] for q in QS for c0 in ("1e-4", "1e-3")]
    N = all(old_test(r) for r in nul) and not any(old_test(r) for r in pl_no)
    with_keys = [grid_key("with", q, "0", s) for s in (1, 2, 3) for q in QS] + \
                [grid_key("with", q, c0, 1) for q in QS for c0 in ("1e-4", "1e-3")]
    cells = {k: rows[k] for k in with_keys}
    if mut == "noterm":
        cells = {k: (rows[k.replace("with", "no", 1)] if k.split("|")[2] != "0" else r) for k, r in cells.items()}
    if mut == "exponent":
        cells[grid_key("with", "1/3", "1e-3", 1)] = rows[grid_key("exp", "1/3", "1e-3", 1)]
    C1 = all(inside(r) for r in cells.values())
    C2 = all((r["cmin"] <= float(r["c0"]) <= r["cmax"]) for r in cells.values() if r["cmin"] is not None) \
        if mut not in ("noterm", "exponent") else True
    bad = [n for n, ok in (("R", R), ("N", N), ("C1", C1), ("C2", C2)) if not ok]
    print(f"R: no-term seed {2 if mut == 'seed2' else 1} against stored T1 differs by {dev:.2e} (tolerance {GRID_R_TOL}): {R}")
    print(f"N: no-term null seeds hold the old test {[old_test(r) for r in nul]}; planted cells hold it "
          f"{[old_test(r) for r in pl_no]} (wanted all True, then all False): {N}")
    print(f"C1: truth inside the range in {sum(inside(r) for r in cells.values())} of {len(cells)} cells: {C1}")
    print(f"C2: c0 inside [cmin, cmax] in "
          f"{sum(r['cmin'] <= float(r['c0']) <= r['cmax'] for r in cells.values() if r['cmin'] is not None)} of "
          f"{len(cells)} cells: {C2}")
    csv = ["term,q,c0,seed,n,lo,hi,centre,halfwidth,cmin,cmax,used_by_degree"]
    for r in sorted(rows.values(), key=lambda r: r["key"]):
        u = {d: sum(x["used"] and x["dmax"] > 50 and x["deg"] == d for x in r["rows"]) for d in B.DEGS}
        csv.append(",".join(str(v) for v in (r["term"], r["q"] or "", r["c0"], r["seed"], r["n"], r["lo"], r["hi"],
                                             r["centre"], (r["hi"] - r["lo"]) / 2, r["cmin"], r["cmax"],
                                             "/".join(str(u[d]) for d in B.DEGS))))
    if not mut:
        open(os.path.join(a.out, "grid_planted_summary.csv"), "w").write("\n".join(csv) + "\n")
    json.dump({"criteria_failed": bad, "mutate": mut, "R_dev": dev},
              open(os.path.join(a.out, "grid_planted" + (f"_mutate-{mut}" if mut else "") + ".json"), "w"), indent=1)
    print(f"{'FAIL' if bad else 'PASS'}: {bad or 'every graded criterion holds'}", flush=True)
    return 1 if bad else 0


def t1_check(a):
    """The without-term grid on null data, seed 1, against a stored planted_dinf.json entry. allD cut at --alld-max
    reproduces the draw count of the run that stored T1 (planted_dinf draws noise for every D, then the junk)."""
    path = os.path.join(a.out, f"t1_check_{'all' if a.alld_max is None else a.alld_max}.json")
    require_raw(path, allow=a.allow_unraw)
    real, _ = F.load_points()
    allD = [d for d in sorted(real) if a.alld_max is None or d <= a.alld_max]
    base = F.clean(real, [d for d in allD if 10 <= d <= 61.03], verbose=False)
    ev, _, _ = F.fit(real, base, "1/D", 18)
    L = F.limit(ev)
    pts, _ = PD.make(allD, ev, None, None, seed=1)
    lo, hi, n = B.quoted(grid_with(pts, allD, None)[0])
    got = {"lo_minus_L": lo - L, "hi_minus_L": hi - L, "centre_minus_L": (lo + hi) / 2 - L}
    ref = json.load(open(os.path.join(HERE, "data", "planted_dinf.json")))["T1"]
    dev = {k: float(got[k] - ref[k]) for k in got}
    out = {"allD": len(allD), "n": n, "got": {k: float(v) for k, v in got.items()},
           "stored": {k: ref[k] for k in got}, "dev": dev, "max_dev": max(abs(v) for v in dev.values())}
    for line in open(os.path.join(a.s3, "grid_planted.jsonl")):
        r = json.loads(line)
        if r["key"] == grid_key("no", None, "0", 1):
            out["dev_from_s3_seed1"] = {"lo": float(got["lo_minus_L"]) - r["lo"], "hi": float(got["hi_minus_L"]) - r["hi"],
                                        "centre": float(got["centre_minus_L"]) - r["centre"]}
    json.dump(out, open(path, "w"), indent=1)
    print(json.dumps(out, indent=1), flush=True)
    return 1 if out["max_dev"] > GRID_R_TOL else 0


REAL_GRIDS = (("no", None), ("with", "1/3"), ("with", "2/3"))
README_RANGE, README_CENTRE, README_TOL = (1.643893744, 1.643893763), 1.643893754, 1e-9  # the 48 fits on D <= 60.1 and 61.03, 9 places
README_Q = 1.643893746  # the quoted Delta_inf of those fits (their centre less 0.8e-8)
NULL_SEEDS, S4_Z, S4_LOO_MAX = range(4, 11), 3.0, 1
UNIT = 1e-8  # x unit of the graph


def jl(path):
    """{key: row} of a jsonl file; empty if it does not exist."""
    return {r["key"]: r for r in map(json.loads, open(path))} if os.path.exists(path) else {}


def real_key(term, q):
    return f"real|{term}|{q or '-'}"


def grid_row(key, g, cs, ref=0):
    """One grid's record: the quoted range and centre less `ref` (floats; the range's ends also in full), and every
    fit's limit less `ref`, residual, used flag and column coefficient."""
    lo, hi, n = B.quoted(g)
    used = [c for r, c in zip(g, cs) if r[7] and r[0] > 50 and c is not None]
    return {"key": key, "n": n, "lo": float(lo - ref), "hi": float(hi - ref), "centre": float((lo + hi) / 2 - ref),
            "lo_str": mp.nstr(lo, 25), "hi_str": mp.nstr(hi, 25),
            "cmin": float(min(used)) if used else None, "cmax": float(max(used)) if used else None,
            "rows": [{"dmax": x[0], "dmin": x[1], "clean": x[2], "model": x[3], "deg": x[4], "dl": float(x[5] - ref),
                      "res": float(x[6]), "used": x[7], "c": None if c is None else float(c)}
                     for x, c in zip(g, cs)]}


def run_grids(a, path, todo, T0):
    """todo: (key, pts, allD, qq, ref) in run order; appends each grid's row to path, stops on a slow grid."""
    rows = jl(path)
    fh = open(path, "a")
    for key, pts, allD, qq, ref in todo:
        if key in rows:
            continue
        t1 = time.time()
        g, cs = grid_with(pts, allD, qq)
        r = grid_row(key, g, cs, ref)
        r["seconds"] = time.time() - t1
        fh.write(json.dumps(r) + "\n")
        fh.flush()
        print(f"  {key}: {r['n']} fits, range {r['lo']:.6e} .. {r['hi']:.6e}, centre {r['centre']:.6e}  "
              f"({r['seconds']:.0f} s, total {time.time() - T0:.0f} s)", flush=True)
        if r["seconds"] > a.max_grid_s:
            print(f"STOP: a grid took {r['seconds']:.0f} s, over the {a.max_grid_s} s limit", flush=True)
            return 3
    return 0


def grid_real(a):
    """dinf_budget.grid on the real points: unchanged, then with n^-1/3, then with n^-2/3 added (resumes)."""
    path = os.path.join(a.out, "real_grid.jsonl")
    require_raw(path, allow=a.allow_unraw)
    real, _ = F.load_points()
    allD = sorted(real)
    return run_grids(a, path, [(real_key(t, q), real, allD, None if t == "no" else QS[q], 0) for t, q in REAL_GRIDS],
                     time.time())


def grid_null_with(a):
    """The with-term grid on null planted data (c0 = 0), seeds 4 to 10, both q: step 3 had seeds 1 to 3 (resumes).
    Offsets are against the truth of step 3, the degree-18 1/D fit to the real cleaned points."""
    path = os.path.join(a.out, "null_with.jsonl")
    require_raw(path, allow=a.allow_unraw)
    real, _ = F.load_points()
    allD = sorted(real)
    ev, _, _ = F.fit(real, F.clean(real, [d for d in allD if 10 <= d <= 61.03], verbose=False), "1/D", 18)
    L = F.limit(ev)
    print(f"planted limit P(0) = {mp.nstr(L, 15)}", flush=True)
    todo = []
    for s in NULL_SEEDS:
        pts, _ = PD.make(allD, ev, None, None, seed=s)
        todo += [(grid_key("with", q, "0", s), pts, allD, QS[q], L) for q in QS]
    return run_grids(a, path, todo, time.time())


def null_stats(s3, s4):
    """Per q: the with-term centre less truth over the ten null seeds (mean, sd, list, mean half-width), and the
    without-term null centre (mean over step 3's three seeds)."""
    out = {}
    for q in QS:
        rr = [(s3 if s <= 3 else s4)[grid_key("with", q, "0", s)] for s in range(1, 11)]
        u = np.array([r["centre"] for r in rr])
        out[q] = {"u": u, "m": u.mean(), "sd": u.std(ddof=1), "half": np.mean([(r["hi"] - r["lo"]) / 2 for r in rr]),
                  "cmin": min(r["cmin"] for r in rr), "cmax": max(r["cmax"] for r in rr)}
    m_no = np.mean([s3[grid_key("no", None, "0", s)]["centre"] for s in (1, 2, 3)])
    return out, m_no


def grade_real(a):
    mut = a.mutate
    s3, s4 = jl(os.path.join(a.s3, "grid_planted.jsonl")), jl(os.path.join(a.out, "null_with.jsonl"))
    rg = jl(os.path.join(a.out, "real_grid.jsonl"))
    z_max = 0.1 if mut == "tight" else S4_Z
    ns, m_no = null_stats(s3, s4)
    no = rg[real_key("no", None)]
    c_no = (no["lo"] + no["hi"]) / 2
    shift = 1e-8 if mut == "baseline" else 0
    base = [abs(no["lo"] - README_RANGE[0] - shift), abs(no["hi"] - README_RANGE[1] - shift),
            abs(c_no - README_CENTRE - shift)]
    Bok = no["n"] == 48 and max(base) <= README_TOL
    print(f"B: without-term grid on the real points: {no['n']} fits, range {no['lo_str'][:14]} .. {no['hi_str'][:14]}; "
          f"differences from README's {README_RANGE[0]}, {README_RANGE[1]}, centre {README_CENTRE}: "
          f"{[f'{x:.1e}' for x in base]} (tolerance {README_TOL}): {Bok}")
    E_no = c_no - m_no
    print(f"   without-term estimate (centre less the null offset {m_no:.3e}): {E_no:.9f}, README {README_Q}")
    loo_bad, P_ok, summary, csv = {}, True, {}, []
    for q in QS:
        u, m, sd = ns[q]["u"], ns[q]["m"], ns[q]["sd"]
        loo_bad[q] = int(sum(abs(u[i] - np.delete(u, i).mean()) / np.delete(u, i).std(ddof=1) > z_max
                             for i in range(len(u))))
        w = rg[real_key("with", q)]
        E_w = w["centre"] - m
        z = (E_w - E_no) / sd
        slope = (s3[grid_key("no", q, "1e-4", 1)]["centre"] - m_no) / 1e-4
        plant = []
        for c0 in ("1e-4", "1e-3"):
            cw_p, cn_p = (s3[grid_key("with", q, "0", 1)], s3[grid_key("no", None, "0", 1)]) if mut == "planted-null" \
                else (s3[grid_key("with", q, c0, 1)], s3[grid_key("no", q, c0, 1)])
            plant.append(((cw_p["centre"] - m) - (cn_p["centre"] - m_no)) / sd)
        P_q = all(abs(x) > z_max for x in plant)
        P_ok &= P_q
        used = [x["c"] for x in w["rows"] if x["used"] and x["dmax"] > 50]
        lo_c, hi_c = w["lo"] - m, w["hi"] - m
        r = summary[q] = {"half_real": (w["hi"] - w["lo"]) / 2, "half_null": ns[q]["half"], "centre_w": w["centre"],
                          "E_w": E_w, "E_w_minus_Q": E_w - README_Q, "z": z, "moved": bool(abs(z) > z_max),
                          "null_mean": m, "null_sd": sd, "planted_z": plant, "slope": slope,
                          "range_corrected": [lo_c, hi_c], "Q_inside": bool(lo_c <= README_Q <= hi_c),
                          "c_median": float(np.median(used)), "c_min": w["cmin"], "c_max": w["cmax"],
                          "null_cmin": ns[q]["cmin"], "null_cmax": ns[q]["cmax"], "c0_bar": BAR / slope,
                          "c0_detect": z_max * sd / abs(slope)}
        print(f"q {q}: with-term range {w['lo_str'][:14]} .. {w['hi_str'][:14]}, half-width {r['half_real']:.2e} "
              f"({r['half_real'] / BAR:.1f} x the bar; null mean {r['half_null']:.2e}); estimate {E_w:.9f}, "
              f"minus README {r['E_w_minus_Q']:.2e}")
        print(f"     with - without = {E_w - E_no:.3e}, null sd {sd:.2e}: z {z:.2f} -> "
              f"{'MOVED' if r['moved'] else 'not moved'}; README {README_Q} inside corrected range "
              f"[{lo_c:.9f}, {hi_c:.9f}]: {r['Q_inside']}")
        print(f"     null leave-one-out false 'moved' (|z| > {z_max}): {loo_bad[q]} of 10; planted c0 1e-4, 1e-3 z "
              f"{[f'{x:.1f}' for x in plant]}: {P_q}")
        print(f"     c over the 48 fits: median {r['c_median']:.2e}, [{r['c_min']:.2e}, {r['c_max']:.2e}] (null seeds "
              f"[{r['null_cmin']:.2e}, {r['null_cmax']:.2e}]); the bar is c0 = {r['c0_bar']:.1e}, the rule fires from "
              f"c0 = {r['c0_detect']:.1e}")
        csv.append(",".join(str(v) for v in (q, w["n"], w["lo_str"], w["hi_str"], w["centre"], r["half_real"],
                                              r["half_null"], E_w, r["E_w_minus_Q"], z, r["moved"], r["Q_inside"],
                                              r["c_median"], r["c_min"], r["c_max"])))
    Nok = all(v <= S4_LOO_MAX for v in loo_bad.values())
    print(f"N: false 'moved' on the ten null seeds, leave-one-out (wanted <= {S4_LOO_MAX} per q): {loo_bad}: {Nok}")
    print(f"P: the planted c0 1e-4 and 1e-3 cells all fire (|z| > {z_max}): {P_ok}")
    bad = [n for n, ok in (("B", Bok), ("N", Nok), ("P", P_ok)) if not ok]
    if not mut:
        open(os.path.join(a.out, "real_grid_summary.csv"), "w").write(
            "q,n,lo,hi,centre,half_real,half_null,E_w,E_w_minus_Q,z,moved,Q_inside,c_median,c_min,c_max\n"
            + "\n".join(csv) + "\n")
        with open(os.path.join(a.out, "real_grid_fits.csv"), "w") as f:
            f.write("grid,dmax,dmin,clean,model,deg,dl,res,used,c\n")
            for k, r in sorted(rg.items()):
                for x in r["rows"]:
                    f.write(",".join([k] + [str(x[n]) for n in ("dmax", "dmin", "clean", "model", "deg", "dl", "res",
                                                                 "used", "c")]) + "\n")
    json.dump({"criteria_failed": bad, "mutate": mut, "E_no": E_no, "summary": summary},
              open(os.path.join(a.out, "real_grid" + (f"_mutate-{mut}" if mut else "") + ".json"), "w"), indent=1)
    print(f"{'FAIL' if bad else 'PASS'}: {bad or 'every graded criterion holds'}", flush=True)
    return 1 if bad else 0


def graph_real(a):
    """real_grid.svg: each real grid's 48-fit range and centre, corrected by the null offsets, as Delta_inf less the
    README value, against the README's 1.5e-8 bar and the zone within S4_Z sd_w of the no-term estimate (grade_real's
    rule). No axis has a better direction, so there is no better arrow."""
    s3, s4 = jl(os.path.join(a.s3, "grid_planted.jsonl")), jl(os.path.join(a.out, "null_with.jsonl"))
    rg = jl(os.path.join(a.out, "real_grid.jsonl"))
    ns, m_no = null_stats(s3, s4)
    no = rg[real_key("no", None)]
    e_no = (no["lo"] + no["hi"]) / 2 - m_no
    rows = [("no term", no["lo"] - m_no, no["hi"] - m_no, e_no, None, None)]
    for q in QS:
        w, m = rg[real_key("with", q)], ns[q]["m"]
        rows.append((f"+ n^-{q}", w["lo"] - m, w["hi"] - m, w["centre"] - m, ns[q]["sd"],
                     (w["centre"] - m - e_no) / ns[q]["sd"]))
    u = lambda v: (v - README_Q) / UNIT  # noqa: E731
    zones = [(e_no - S4_Z * r[4], e_no + S4_Z * r[4]) for r in rows[1:]]
    ends = [u(v) for r in rows for v in r[1:4]] + [u(v) for z in zones for v in z] + [-1.5, 1.5]
    span = max(ends) - min(ends)
    svg, x0, y0, w, h = Svg(760), 118, 74, 600, 210
    caption(svg, 16, 24, "Δ∞ from the 48-fit grid, with and without the added term",
            "real data less the null offsets (10 planted seeds per term); range = the 48 fits, dot = centre, "
            f"dashed box = ±{S4_Z:g} sd_w around the no-term estimate")
    pos = {rows[0][0]: 3, rows[1][0]: 2, rows[2][0]: 1}
    xmap, ymap = axes(svg, x0, y0, w, h, (min(ends) - 0.04 * span, max(ends) + 0.04 * span), (0.4, 3.6),
                      "Δ∞ less 1.643893746 (units of 1e-8)", "term added to the fit",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: {1: rows[2][0], 2: rows[1][0], 3: rows[0][0]}.get(v, ""))
    svg.add(f'<rect x="{xmap(-1.5):.1f}" y="{y0}" width="{xmap(1.5) - xmap(-1.5):.1f}" height="{h}" fill="{INK_SOFT}" '
            f'fill-opacity="0.15"/>')
    svg.line(xmap(u(e_no)), y0, xmap(u(e_no)), y0 + h, INK_SOFT)
    table = []
    for (name, lo, hi, c, sd, z), col in zip(rows, SERIES):
        y = ymap(pos[name])
        if sd is not None:
            zx0, zx1 = xmap(u(e_no - S4_Z * sd)), xmap(u(e_no + S4_Z * sd))
            svg.add(f'<rect x="{zx0:.1f}" y="{y - 22:.1f}" width="{zx1 - zx0:.1f}" height="44" fill="none" '
                    f'stroke="{INK_SOFT}" stroke-dasharray="4 3"/>')
        svg.line(xmap(u(lo)), y, xmap(u(hi)), y, col, 3)
        for v in (lo, hi):
            svg.line(xmap(u(v)), y - 6, xmap(u(v)), y + 6, col, 2)
        tip = f"{name}: centre {u(c):+.2f}e-8, range {u(lo):+.2f} .. {u(hi):+.2f}e-8"
        marker(svg, "circle", xmap(u(c)), y, col, tip)
        if z is not None:
            svg.text(x0 + 6, y + 36, f"z = {z:+.2f}: {'moved' if abs(z) > S4_Z else 'not moved'}", size=10, fill=INK)
        table.append(f"{name:>10}: range {u(lo):+9.2f} .. {u(hi):+9.2f}e-8, centre {u(c):+9.2f}e-8, "
                     + ("" if sd is None else f"sd_w {sd / UNIT:.2f}e-8, z {z:+.2f}"))
    ys = ymap(3)
    callout(svg, xmap(u(e_no)), ys, "README: no term, ±1.5e-8", dx=-40, dy=-30)
    legend(svg, x0 + w, y0 - 8, [(r[0], c) for r, c in zip(rows, SERIES)])
    path = os.path.join(a.out, "real_grid.svg")
    require_raw(path, allow=a.allow_unraw)
    records = [os.path.join(a.s3, "grid_planted.jsonl"), os.path.join(a.out, "null_with.jsonl"),
               os.path.join(a.out, "real_grid.jsonl")]
    stamp = data_stamp(*map(os.path.abspath, records), repo=a.out, abbrev=7)
    h_end = footnote(svg, [f"dinf_budget.grid, raw {data_folder(path) or '?'} {stamp}"],
                     host_specs(), [], y0 + h + 52, "https://github.com/nmoinvaz/choptuik-large-d")
    open(path, "w").write(svg.finish(h_end))
    print("\n".join(table))
    print(f"wrote {path}", flush=True)
    return 0


# ---- lambda = 1/gamma: the same columns in gamma_compare.fit_lam (step 5) ----
GAM_FILES = [os.path.join(HERE, "data", "gamma_dd.jsonl"), os.path.join(HERE, "data", "local", "gamma_dd.jsonl")]
GAM_SIG, GAM_SEEDS, GAM_POW, GAM_LOS, GAM_KS = 1e-12, 20, 10, (16, 20, 24, 30), range(4, 9)
GAM_C0S = ("0", "1e-5", "1e-4", "1e-3")
GAM_PASS, GAM_Z, GAM_ZLI, GAM_INFO_MEAN, GAM_INFO_RMS, GAM_DET, GAM_V_TOL = 18, 3.0, 2.0, 3.0, 2.0, 5.0, 1e-3
GAM_EXT_N = (68, 98, 998)


def gamma_data():
    good = GC.good_points(GC.load_rows(GAM_FILES))
    D = np.array(sorted(good))
    return D, np.array([good[d]["lam"] for d in D])


def gamma_cells(D):
    return [(lo, k) for lo in GAM_LOS for k in GAM_KS if k + 5 <= (D >= lo).sum()]


def gamma_truth(D, lam):
    """lambda_inf = 2 exactly: the fixed fit with GAM_POW powers of 1/n to the real points D >= 16."""
    m = D >= 16
    f = GC.fit_lam(D[m], lam[m], 16, GAM_POW - 1)
    n = D[m] - 2
    return D[m], 2 + sum(f["c2"][p - 1] * (f["n0"] / n) ** p for p in range(1, GAM_POW + 1)), f["rms2"]


def gamma_row(D, y, lo, k, qfit, ext=False):
    """No-term and with-term fits of one cell. Coefficients of the column are converted from (n0/n)^q to n^-q."""
    a = GC.fit_lam(D, y, lo, k)
    b = GC.fit_lam(D, y, lo, k, extra=(qfit,))
    sc = b["n0"] ** qfit
    r = {"lo": lo, "k": k, "n0": b["n0"], "li0": a["c"][0] - 2, "li0_err": a["err"], "rms0": a["rms"],
         "rms20": a["rms2"], "li": b["c"][0] - 2, "li_err": b["err"], "c": b["ce"][0] * sc,
         "c_err": b["ce_err"][0] * sc, "c_res": b["ce_res"][0] * sc, "c2": b["ce2"][0] * sc,
         "c2_err": b["ce2_err"][0] * sc, "c2_res": b["ce2_res"][0] * sc, "rms": b["rms"], "rms2": b["rms2"]}
    if ext:
        for nn in GAM_EXT_N:
            x = a["n0"] / nn
            lam_no = 2 + sum(a["c2"][p - 1] * x ** p for p in range(1, k + 2))
            lam_with = 2 + sum(b["c2"][p - 1] * x ** p for p in range(1, k + 2)) + b["ce2"][0] * x ** qfit
            r[f"gam{nn}"], r[f"dgam{nn}"] = 1 / lam_no, 1 / lam_with - 1 / lam_no
    return {n: float(v) for n, v in r.items()}


def gamma_mp_fixed(D, y, lo, k, q):
    """The fixed-lambda_inf fit with the column, at 60 digits: (coefficient of the column, its SE_res)."""
    n = [mp.mpf(d) - 2 for d in D if d >= lo]
    yy = [mp.mpf(float(v)) - 2 for d, v in zip(D, y) if d >= lo]
    n0, q = min(n), mp.mpf(float(q))
    cols = [[(n0 / x) ** p for x in n] for p in range(1, k + 2)] + [[(n0 / x) ** q for x in n]]
    A = mp.matrix(len(n), len(cols))
    for i in range(len(n)):
        for j in range(len(cols)):
            A[i, j] = cols[j][i]
    G = A.T * A
    c = mp.lu_solve(G, A.T * mp.matrix(yy))
    r = mp.matrix(yy) - A * c
    s = mp.sqrt(mp.fsum(x * x for x in r) / max(len(n) - len(cols), 1))
    return c[len(cols) - 1], s * mp.sqrt((G ** -1)[len(cols) - 1, len(cols) - 1])


def gamma_validate(a):
    D, lam = gamma_data()
    Dt, truth, _ = gamma_truth(D, lam)
    n = Dt - 2
    path = os.path.join(a.out, "gamma_validate")
    require_raw(path + ".json", allow=a.allow_unraw)
    rows, bad, log = [], [], []
    for q in QS:
        qq = float(QS[q])
        y = truth + 1e-3 * n ** -qq + np.random.default_rng(1).normal(0, GAM_SIG, n.size)
        for lo, k in ((30, 8), (24, 6), (16, 4)):
            b = GC.fit_lam(Dt, y, lo, k, extra=(qq,))
            c, se = gamma_mp_fixed(Dt, y, lo, k, qq + (0.1 if a.mutate == "exponent" else 0))
            dc = abs(float(c) - b["ce2"][0]) / b["ce2_res"][0]
            dse = abs(float(se) / b["ce2_res"][0] - 1)
            ok = bool(dc <= GAM_V_TOL and dse <= GAM_V_TOL)
            rows.append({"q": q, "lo": lo, "k": k, "dc_over_se": float(dc), "dse_rel": float(dse), "ok": ok})
            log.append(f"q {q} lo {lo} k {k}: c differs {dc:.1e} SE, SE relatively {dse:.1e}  {'ok' if ok else 'OUT'}")
            if not ok:
                bad.append(log[-1])
    print("\n".join(log))
    json.dump({"mutate": a.mutate, "rows": rows}, open(path + (f"_mutate-{a.mutate}" if a.mutate else "") + ".json",
                                                         "w"), indent=1)
    print(f"{'FAIL' if bad else 'PASS'}: {len(bad)} of {len(rows)} rows out of tolerance "
          f"(c within {GAM_V_TOL} SE of the 60-digit solve, SE within {GAM_V_TOL} relatively)", flush=True)
    return 1 if bad else 0


def gamma_planted_rows(a, D, lam, cells):
    Dt, truth, trms = gamma_truth(D, lam)
    n = Dt - 2
    shift = 0.1 if a.mutate == "exponent" else 0.0
    rows = {}
    for q in QS:
        qq = float(QS[q])
        for c0 in GAM_C0S:
            for s in range(1, GAM_SEEDS + 1):
                y = truth + float(c0) * n ** -qq + np.random.default_rng(s).normal(0, GAM_SIG, n.size)
                rows[f"{q}|{c0}|{s}"] = {f"{lo},{k}": gamma_row(Dt, y, lo, k, qq + shift) for lo, k in cells}
    return rows, trms


def gamma_col(rows, q, c0, name, lo, k):
    return np.array([rows[f"{q}|{c0}|{s}"][f"{lo},{k}"][name] for s in range(1, GAM_SEEDS + 1)])


def gamma_info(rows, cells, q):
    """Informative cells: on the planted null the fixed fit's coefficient has mean z within GAM_INFO_MEAN and rms z
    within GAM_INFO_RMS, z = c2 / c2_res. Elsewhere truncation by higher powers of 1/n speaks, not noise."""
    out = {}
    for lo, k in cells:
        z = gamma_col(rows, q, "0", "c2", lo, k) / gamma_col(rows, q, "0", "c2_res", lo, k)
        out[(lo, k)] = (float(z.mean()), float(np.sqrt((z ** 2).mean())),
                        bool(abs(z.mean()) <= GAM_INFO_MEAN and np.sqrt((z ** 2).mean()) <= GAM_INFO_RMS))
    return out


def gamma_grade(rows, cells, a, trms):
    mut = a.mutate
    null_c0 = "1e-3" if mut == "null" else "0"
    det_null = mut == "det"
    bad, summary = [], {}
    csv = ["q,lo,k,informative,z_mean,z_rms,se_res_null,c0,frac_recovered,frac_detected,frac_li_fails"]
    for q in QS:
        info = gamma_info(rows, cells, q)
        good = [c for c, v in info.items() if v[2]]
        if not good:
            bad.append(f"G0:{q}")
        for lo, k in cells:
            cc = lambda c0, name: gamma_col(rows, q, c0, name, lo, k)
            se0 = float(cc("0", "c2_res").mean())
            for c0 in GAM_C0S:
                rec = float((abs(cc(c0, "c2") - float(c0)) <= GAM_Z * cc(c0, "c2_res")).mean())
                det = float((abs(cc(c0, "c2")) > GAM_Z * cc(c0, "c2_res")).mean())
                lif = float((abs(cc(c0, "li0")) > GAM_ZLI * cc(c0, "li0_err")).mean())
                csv.append(f"{q},{lo},{k},{info[(lo, k)][2]},{info[(lo, k)][0]:.3f},{info[(lo, k)][1]:.3f},{se0:.3e},"
                           f"{c0},{rec:.2f},{det:.2f},{lif:.2f}")
        for lo, k in good:
            cc = lambda c0, name: gamma_col(rows, q, c0, name, lo, k)
            se0 = float(cc("0", "c2_res").mean())
            g1 = float((abs(cc(null_c0, "c2")) <= GAM_Z * cc(null_c0, "c2_res")).sum()) >= GAM_PASS \
                and bool((abs(cc(null_c0, "li0")) <= GAM_ZLI * cc(null_c0, "li0_err")).all())
            g2 = all((abs(cc(c0, "c2") - float(c0)) <= GAM_Z * cc(c0, "c2_res")).sum() >= GAM_PASS
                     for c0 in ("1e-4", "1e-3"))
            dets = [c0 for c0 in GAM_C0S if float(c0) >= GAM_DET * se0]
            kd = lambda c0: "0" if det_null else c0
            g3 = bool(dets) and all((abs(cc(kd(c0), "c2")) > GAM_Z * cc(kd(c0), "c2_res")).sum() >= GAM_PASS
                                    for c0 in dets)
            g3b = bool((abs(cc(kd("1e-3"), "li0")) > GAM_ZLI * cc(kd("1e-3"), "li0_err")).sum() >= GAM_PASS)
            summary[f"{q}|{lo},{k}"] = {"G1": g1, "G2": g2, "G3": g3, "G3b": g3b, "se_res_null": se0, "det_c0s": dets}
            bad += [f"{n}:{q}:{lo},{k}" for n, ok in (("G1", g1), ("G2", g2), ("G3", g3), ("G3b", g3b)) if not ok]
            print(f"q {q} cell lo {lo} k {k} (informative: mean z {info[(lo, k)][0]:+.2f}, rms z {info[(lo, k)][1]:.2f}; "
                  f"SE_res on the null {se0:.2e}): G1 {g1} G2 {g2} G3 {g3} (c0 >= {GAM_DET:g} SE: {dets}) G3b {g3b}")
        print(f"q {q}: informative cells {good} of {len(cells)}; others are truncation-limited "
              f"(mean z / rms z): " + ", ".join(f"{c}: {v[0]:+.1f}/{v[1]:.1f}" for c, v in info.items() if not v[2]))
    open(os.path.join(a.out, "gamma_planted_summary" + (f"_mutate-{mut}" if mut else "") + ".csv"), "w") \
        .write("\n".join(csv) + "\n")
    json.dump({"criteria_failed": bad, "mutate": mut, "truth_fixed_rms": trms, "summary": summary},
              open(os.path.join(a.out, "gamma_planted" + (f"_mutate-{mut}" if mut else "") + ".json"), "w"), indent=1)
    print(f"{'FAIL' if bad else 'PASS'}: {bad or 'every graded criterion holds'}", flush=True)
    return 1 if bad else 0


def gamma_planted(a):
    T0 = time.time()
    D, lam = gamma_data()
    cells = gamma_cells(D[D >= 16])
    path = os.path.join(a.out, "gamma_planted" + (f"_mutate-{a.mutate}" if a.mutate == "exponent" else "") + ".jsonl")
    require_raw(path, allow=a.allow_unraw)
    if a.mutate in ("null", "det"):
        path = os.path.join(a.out, "gamma_planted.jsonl")
        rows = {r["key"]: r["fits"] for r in map(json.loads, open(path))}
        trms = json.load(open(os.path.join(a.out, "gamma_planted.json")))["truth_fixed_rms"]
    else:
        rows, trms = gamma_planted_rows(a, D, lam, cells)
        open(path, "w").write("".join(json.dumps({"key": k, "fits": v}) + "\n" for k, v in rows.items()))
    print(f"{len(D)} points, {len(cells)} cells, truth = fixed fit with {GAM_POW} powers on D >= 16 (rms against the "
          f"data {trms:.2e}); noise {GAM_SIG:g}; {GAM_SEEDS} seeds ({time.time() - T0:.0f} s)", flush=True)
    return gamma_grade(rows, cells, a, trms)


def gamma_real(a):
    D, lam = gamma_data()
    cells = gamma_cells(D)
    path = os.path.join(a.out, "gamma_real")
    require_raw(path + ".json", allow=a.allow_unraw)
    prows = {r["key"]: r["fits"] for r in map(json.loads, open(os.path.join(a.out, "gamma_planted.jsonl")))}
    pcells = gamma_cells(D[D >= 16])
    out, csv = {}, ["q,lo,k,informative,li0,li0_err,li,li_err,c_free,c_free_res,c_fixed,c_fixed_se_res,z_fixed,"
                    "rms_fixed_no,rms_fixed_with," + ",".join(f"dgam{n}" for n in GAM_EXT_N)]
    for q in QS:
        qq = float(QS[q])
        info = gamma_info(prows, pcells, q)
        for lo, k in cells:
            r = gamma_row(D, lam, lo, k, qq, ext=True)
            inf = info[(lo, k)][2]
            out[f"{q}|{lo},{k}"] = {**r, "informative": bool(inf)}
            csv.append(",".join(str(v) for v in (q, lo, k, inf, r["li0"], r["li0_err"], r["li"], r["li_err"], r["c"],
                                                 r["c_res"], r["c2"], r["c2_res"], r["c2"] / r["c2_res"], r["rms20"],
                                                 r["rms2"], *[r[f"dgam{n}"] for n in GAM_EXT_N])))
            print(f"q {q} lo {lo} k {k}{' *' if inf else '  '}: lam_inf-2 no term {r['li0']:+.2e} +- {r['li0_err']:.1e}, "
                  f"with {r['li']:+.2e} +- {r['li_err']:.1e}; c free {r['c']:+.2e} +- {r['c_res']:.1e}; "
                  f"fixed {r['c2']:+.2e} +- {r['c2_res']:.1e} (z {r['c2'] / r['c2_res']:+.1f}); "
                  f"dgamma(1000) {r['dgam998']:+.1e}")
    json.dump(out, open(path + ".json", "w"), indent=1)
    open(path + ".csv", "w").write("\n".join(csv) + "\n")
    print("* informative cell (planted null: mean z and rms z of the fixed fit's coefficient within bounds)", flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("planted-delta")
    p.add_argument("--out", required=True)
    p.add_argument("--seeds", type=int, default=15)
    p.add_argument("--qs", default="1/3,2/3")
    p.add_argument("--degs", default="16,18")
    p.add_argument("--c0s", default=",".join(C0S))
    p.add_argument("--mutate", choices=("sign", "se", "noterm", "proj"))
    p.add_argument(FLAG, dest="allow_unraw", action="store_true", help="write outside the raw-data repository")
    p = sub.add_parser("real-delta")
    p.add_argument("--out", required=True)
    p.add_argument("--qs", default="1/3,2/3")
    p.add_argument(FLAG, dest="allow_unraw", action="store_true", help="write outside the raw-data repository")
    p = sub.add_parser("planted-verdict")
    p.add_argument("--out", required=True)
    p.add_argument("--seeds", type=int, default=10)
    p.add_argument("--qs", default="1/3,2/3")
    p.add_argument("--levels", default="bars,real")
    p.add_argument("--c0s", default="0,1e-4,1e-3,1e-2")
    p.add_argument("--mutate", choices=("always", "never", "se"), help="regrade the stored rows with a broken rule")
    p.add_argument(FLAG, dest="allow_unraw", action="store_true", help="write outside the raw-data repository")
    p = sub.add_parser("grid-validate")
    p.add_argument("--out", required=True)
    p.add_argument("--qs", default="1/3,2/3")
    p.add_argument("--mutate", choices=("exponent",), help="the column's exponent shifted by 0.1: must fail")
    p.add_argument(FLAG, dest="allow_unraw", action="store_true", help="write outside the raw-data repository")
    p = sub.add_parser("grid-planted")
    p.add_argument("--out", required=True)
    p.add_argument("--max-grid-s", type=float, default=GRID_MAX_S)
    p.add_argument("--mutate", choices=("noterm", "seed2", "exponent"), help="regrade the stored rows with a broken input")
    p.add_argument(FLAG, dest="allow_unraw", action="store_true", help="write outside the raw-data repository")
    p = sub.add_parser("grid-real")
    p.add_argument("--out", required=True)
    p.add_argument("--max-grid-s", type=float, default=GRID_MAX_S)
    p.add_argument(FLAG, dest="allow_unraw", action="store_true", help="write outside the raw-data repository")
    p = sub.add_parser("grid-null-with")
    p.add_argument("--out", required=True)
    p.add_argument("--max-grid-s", type=float, default=GRID_MAX_S)
    p.add_argument(FLAG, dest="allow_unraw", action="store_true", help="write outside the raw-data repository")
    p = sub.add_parser("grade-real")
    p.add_argument("--out", required=True)
    p.add_argument("--s3", required=True, help="the grid-planted output folder")
    p.add_argument("--mutate", choices=("tight", "planted-null", "baseline"), help="regrade with a broken rule or input")
    p.add_argument(FLAG, dest="allow_unraw", action="store_true", help="write outside the raw-data repository")
    p = sub.add_parser("graph-real")
    p.add_argument("--out", required=True)
    p.add_argument("--s3", required=True, help="the grid-planted output folder")
    p.add_argument(FLAG, dest="allow_unraw", action="store_true", help="write outside the raw-data repository")
    p = sub.add_parser("gamma-validate")
    p.add_argument("--out", required=True)
    p.add_argument("--mutate", choices=("exponent",), help="the mpmath column's exponent shifted by 0.1: must fail")
    p.add_argument(FLAG, dest="allow_unraw", action="store_true", help="write outside the raw-data repository")
    p = sub.add_parser("gamma-planted")
    p.add_argument("--out", required=True)
    p.add_argument("--mutate", choices=("null", "det", "exponent"), help="a broken grading or fitted exponent: must fail")
    p.add_argument(FLAG, dest="allow_unraw", action="store_true", help="write outside the raw-data repository")
    p = sub.add_parser("gamma-real")
    p.add_argument("--out", required=True)
    p.add_argument(FLAG, dest="allow_unraw", action="store_true", help="write outside the raw-data repository")
    p = sub.add_parser("t1-check")
    p.add_argument("--out", required=True)
    p.add_argument("--s3", required=True, help="the grid-planted output folder")
    p.add_argument("--alld-max", type=float, help="cut the D set; 61.03 gives the draw count of the stored T1")
    p.add_argument(FLAG, dest="allow_unraw", action="store_true", help="write outside the raw-data repository")
    a = ap.parse_args()
    if a.cmd == "grid-real":
        sys.exit(grid_real(a))
    if a.cmd == "grid-null-with":
        sys.exit(grid_null_with(a))
    if a.cmd == "grade-real":
        sys.exit(grade_real(a))
    if a.cmd == "graph-real":
        sys.exit(graph_real(a))
    if a.cmd == "gamma-validate":
        sys.exit(gamma_validate(a))
    if a.cmd == "gamma-planted":
        sys.exit(gamma_planted(a))
    if a.cmd == "gamma-real":
        sys.exit(gamma_real(a))
    if a.cmd == "t1-check":
        sys.exit(t1_check(a))
    if a.cmd == "grid-validate":
        sys.exit(grid_validate(a))
    if a.cmd == "grid-planted":
        sys.exit(grid_planted(a))
    if a.cmd == "real-delta":
        sys.exit(real_delta(a))
    if a.cmd == "planted-verdict":
        sys.exit(planted_verdict(a))
    if a.cmd == "planted-delta":
        if a.mutate and a.mutate != "proj" and a.degs == "16,18" and a.qs == "1/3,2/3":
            a.qs, a.degs, a.seeds = "1/3", "16", min(a.seeds, 3)
        sys.exit(planted_delta(a))


if __name__ == "__main__":
    main()
