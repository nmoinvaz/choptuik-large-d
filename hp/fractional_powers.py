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
from raw_out import FLAG, require_raw  # noqa: E402

mp.mp.dps = 60
DMIN, DMAX, DFIT = 10, 60.1, 45
QS = {"1/3": mp.mpf(1) / 3, "2/3": mp.mpf(2) / 3}
C0S = ("0", "1e-5", "1e-4", "1e-3", "1e-2", "1e-1")
Z_MAX, RMS_MAX, MEAN_MAX, X_TOL, RATIO_MIN, CHI_SEEDS = 3.5, 1.6, 1.0, 1e-6, 20.0, 0.9
NULL_DRAWS, NULL_SEED, NULL_Q = 4000, 12345, 0.99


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
    a = ap.parse_args()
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
