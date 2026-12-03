#!/usr/bin/env python3
"""Scatter of the quad-double and continuation double-double rows of Delta about smooth fits, the checks for what
could cause it, and the file the err rules read (#1106, notes/ERR_SCATTER.md; the bars there were fixed before the
first run of this script).

    cd hp && python3 err_scatter.py planted [--seeds=200] [--mutate=deg2|sign|dround]
    cd hp && python3 err_scatter.py table [--out=data/err_scatter.csv]
    cd hp && python3 err_scatter.py up6 [--mutate=sign|err]
    cd hp && python3 err_scatter.py causes RAW [--mutate=err|dround|M|F|tail|pin|kt]
    cd hp && python3 err_scatter.py premise [--mutate=decimal|old]

Estimator: rows by D, fitted by a polynomial of degree p in e = 1/(D - 2) (Chebyshev basis over the rows' e, least
squares by normal equations in arb at 256 bits), at the f64 value of D, which is what the solver was given.
sigma(p) = sqrt(sum r^2 / (n - p - 1)). The headline is sigma(p*) at the smallest even p >= 6 with sigma(p)/sigma(p+2)
and sigma(p+2)/sigma(p+4) both below 1.15 (a plateau); no plateau, no value. It is the rows' scatter, an estimate of
their noise about a smooth curve (anything the polynomial cannot follow counts in it), not a bound.

planted   E1-E4 on synthetic rows at the real D (truth 1.6439 + 0.9 e / (1 + 18 e), noise N(0, s0)), no real data.
table     the scatter of every sample with a plateau (the qd rows, each continuation dd run alone, up6 with its
          dDelta_est added) written to data/err_scatter.csv, which hp/err_rules.py reads.
up6       U1-U4: up6's scatter without and with its own Newton correction dDelta_est, its offset from up7, and the new
          dd err rule against the rows' departures.
causes    R1-R7: candidate causes of the qd rows' scatter against stored data (RAW is a clone of the raw-data
          repository, read only).

premise   P1-P4, written after the first real-data runs (notes/ERR_SCATTER.md, "After the first run"): the 3e-17 of the
          issue is the rms difference between each stored part's decimal text and the f64 it names (a part read with
          mp.mpf(text) instead of mp.mpf(float(text))); a planted exact curve reproduces it, and the rows' real scatter
          read as f64 is 4.8e-24. P4 checks the proposed dd rule on up6 against a reference curve fitted to the rows
          corrected by +dDelta_est.

Each check prints PASS or FAIL; the exit code is 1 if any fails. --mutate changes one input so that a check must
fail: deg2 fits degree 2 (E1), sign flips the correction's sign (E3, U1), dround swaps the abscissas (E4, R2), err
puts the stated err at 3e-17 (R1) or applies the old dd rule (U3), M puts a 1e-15 row in the stored M differences
(R3), F a record's F of 1e-20 (R4), tail a tail of 1e-34 (R5), pin an offset of 1e-16 on the pin 7 rows (R6), kt a
1e-15 move of a kt variant (R7).
"""
import csv
import json
import math
import os
import sys

import numpy as np
from flint import arb, arb_mat, ctx

import err_rules

ctx.prec = 256
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
args = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), "1") for a in sys.argv[2:] if a.startswith("--"))
POS = [a for a in sys.argv[2:] if not a.startswith("--")]
MUT = args.get("mutate", "")
FAILS = []


def check(ident, ok, text):
    print(f"{'PASS' if ok else 'FAIL'} {ident}: {text}", flush=True)
    if not ok:
        FAILS.append(ident)


# ---- the estimator -------------------------------------------------------------------------------------------------

def e_of(D):
    """e = 1/(D - 2) as an arb ball, D a float (exact) or a decimal string"""
    return arb(1) / (arb(D) - 2)


def cheb_rows(es, p):
    a, b = min(es, key=float), max(es, key=float)
    rows = []
    for e in es:
        u = (2 * e - (a + b)) / (b - a)
        t = [arb(1), u]
        for _ in range(p - 1):
            t.append(2 * u * t[-1] - t[-2])
        rows.append(t[:p + 1])
    return rows


def lsq(es, ys, p, extra=None):
    """least squares of ys on a degree p polynomial in e (and one extra column): (coefficients, residuals as floats,
    the normal matrix's inverse, or None)"""
    X = cheb_rows(es, p)
    if extra is not None:
        X = [r + [x] for r, x in zip(X, extra)]
    A = arb_mat(X)
    N = A.transpose() * A
    y = arb_mat([[v] for v in ys])
    c = N.solve(A.transpose() * y)
    fit = A * c
    res = [float(ys[i] - fit[i, 0]) for i in range(len(ys))]
    return c, res, N


def sigma_at(es, ys, p, extra=None):
    res = lsq(es, ys, p, extra)[1]
    return math.sqrt(sum(r * r for r in res) / (len(res) - p - 1 - (extra is not None)))


def plateau(es, ys, extra=None):
    """(p*, sigma(p*), {p: sigma}): the smallest even p >= 6 whose sigma is within 15% of the next two degrees'"""
    n = len(ys)
    ps = list(range(6, min(24, n - 16) + 1, 2))
    s = {p: sigma_at(es, ys, p, extra) for p in ps}
    for i in range(len(ps) - 2):
        if s[ps[i]] / s[ps[i + 1]] < 1.15 and s[ps[i + 1]] / s[ps[i + 2]] < 1.15:
            return ps[i], s[ps[i]], s
    return None, None, s


# ---- rows ----------------------------------------------------------------------------------------------------------

def qd_rows():
    """the 53 quad-double rows of data/delta_qd.csv: (D label, D as float, Delta as arb, the csv row)"""
    out = []
    for r in csv.DictReader(open(os.path.join(DATA, "delta_qd.csv"))):
        y = sum((arb(float(r[f"Delta_q{i}"])) for i in range(4) if r[f"Delta_q{i}"] != ""), arb(0))
        out.append((r["D"], float(r["D"]), y, r))
    return out


def dd_rows(run):
    out = []
    for r in csv.DictReader(open(os.path.join(DATA, "delta_dd.csv"))):
        if r["run"] == run:
            y = arb(float(r["Delta_hi"])) + arb(float(r["Delta_lo"]))
            out.append((r["D"], float(r["D"]), y, r))
    return out


def est_of(r):
    return float(r["dDelta_est"]) if r["dDelta_est"] else 0.0


def truth(e):
    return arb("1.6439") + arb("0.9") * e / (1 + 18 * e)


# ---- planted -------------------------------------------------------------------------------------------------------

def planted():
    seeds = int(args.get("seeds", 200))
    sets = {"qd": ([x[1] for x in qd_rows()], 3e-17), "up6": ([x[1] for x in dd_rows("up6")], 4e-17)}
    for name, (Ds, s0) in sets.items():
        es = [e_of(D) for D in Ds]
        T = [truth(e) for e in es]
        ratios = []
        for sd in range(seeds):
            noise = np.random.default_rng(1106 + sd).normal(0, s0, len(Ds))
            ys = [t + arb(float(v)) for t, v in zip(T, noise)]
            if MUT == "deg2":
                ratios.append(sigma_at(es, ys, 2) / s0)
            else:
                p, s, _ = plateau(es, ys)
                ratios.append(s / s0 if s else float("inf"))
        r = np.array(ratios)
        lo, hi = np.percentile(r, [2.5, 97.5])
        med = float(np.median(r))
        check("E1", 0.93 <= med <= 1.07 and lo >= 0.75 and hi <= 1.30,
              f"{name} n {len(Ds)}, s0 {s0:.0e}, {seeds} seeds: sigma/s0 median {med:.3f}, 2.5-97.5% {lo:.3f}-{hi:.3f}")
        s24 = sigma_at(es, T, 24)
        check("E2", s24 <= 1e-30, f"{name} s0 = 0: sigma(24) {s24:.1e}")
    # E3: the unconverged error -est_i planted into up6's rows, est_i the real rows' dDelta_est
    rows = dd_rows("up6")
    Ds, est = [x[1] for x in rows], [est_of(x[3]) for x in rows]
    es = [e_of(D) for D in Ds]
    T = [truth(e) for e in es]
    s0 = 4e-17
    a, b, slopes = [], [], []
    for sd in range(20):
        noise = np.random.default_rng(5106 + sd).normal(0, s0, len(Ds))
        ys = [t + arb(float(v)) - arb(m) for t, v, m in zip(T, noise, est)]
        sign = -1 if MUT == "sign" else 1
        yc = [y + sign * arb(m) for y, m in zip(ys, est)]
        a.append(sigma_at(es, yc, 12) / s0)
        b.append(sigma_at(es, ys, 12) / s0)
        res = lsq(es, ys, 12)[1]
        slopes.append(np.polyfit(est, res, 1)[0])
    check("E3", np.median(a) <= 1.3 and np.median(b) >= 10 and -1.1 <= np.median(slopes) <= -0.8,
          f"up6 planted -est: sigma/s0 with +est median {np.median(a):.2f}, without {np.median(b):.1f}, slope of the "
          f"residual on est {np.median(slopes):.3f}")
    # E4: truth evaluated at the f64 D (the solver's), the abscissa the f64 or the decimal D
    q = qd_rows()
    ys = [truth(e_of(D)) for _, D, _, _ in q]
    f64 = [e_of(D) for _, D, _, _ in q]
    dec = [e_of(lab) for lab, _, _, _ in q]
    swap = MUT == "dround"
    sf = sigma_at(dec if swap else f64, ys, 12)
    sd_ = sigma_at(f64 if swap else dec, ys, 12)
    check("E4", sf <= 0.2 * sd_, f"planted rounding of D: sigma with the f64 abscissa {sf:.1e}, with the decimal "
                                  f"{sd_:.1e}, ratio {sf / sd_:.2g}")


# ---- table ---------------------------------------------------------------------------------------------------------

def dec_reading(rows, cols, extra=None):
    """the rows' Delta as the parts' decimal text reads (arb(text)), not as the f64 each names: the reading that adds a
    rounding of up to half an ulp of the first part to every row"""
    return [sum((arb(r[c]) for c in cols if r[c] != ""), arb(0)) + (arb(extra(r)) if extra else 0) for r in rows]


def table():
    out = os.path.abspath(args.get("out", os.path.join(DATA, "err_scatter.csv")))
    rows = []
    qd = qd_rows()
    p, s, _ = plateau([e_of(D) for _, D, _, _ in qd], [y for _, _, y, _ in qd])
    pd, sd, _ = plateau([e_of(D) for _, D, _, _ in qd], dec_reading([x[3] for x in qd], [f"Delta_q{i}" for i in range(4)]))
    rows.append(("qd", len(qd), qd[0][1], qd[-1][1], p, s, sd, qd[0][3]["err"], "kernel gap, delta_qd.csv"))
    runs = {}
    for r in csv.DictReader(open(os.path.join(DATA, "delta_dd.csv"))):
        if not r["run"].startswith("lowD-"):
            runs.setdefault(r["run"], []).append(r)
    for run, rs in runs.items():
        if len(rs) < 30:
            continue
        x = dd_rows(run)
        es = [e_of(D) for _, D, _, _ in x]
        ys = [y for _, _, y, _ in x]
        stated = sorted({r["Delta_err"] for r in rs})
        p, s, _ = plateau(es, ys)
        _, sd, _ = plateau(es, dec_reading([r for _, _, _, r in x], ["Delta_hi", "Delta_lo"]))
        rows.append((run, len(x), x[0][1], x[-1][1], p, s, sd, "/".join(stated), "check, delta_dd.csv"))
        if any(est_of(r) for r in rs):
            yc = [y + arb(est_of(r)) for (_, _, y, r) in x]
            p, s, _ = plateau(es, yc)
            _, sd, _ = plateau(es, dec_reading([r for _, _, _, r in x], ["Delta_hi", "Delta_lo"], lambda r: est_of(r)))
            rows.append((run + "+est", len(x), x[0][1], x[-1][1], p, s, sd, "/".join(stated), "with dDelta_est added"))
    f = lambda v: "" if v is None else format(v, ".3e")  # noqa: E731
    with open(out, "w") as fh:
        fh.write("sample,n,D_lo,D_hi,p,sigma,sigma_decimal_reading,stated_err,note\n")
        for name, n, lo, hi, p, s, sd, st, note in rows:
            fh.write(f"{name},{n},{lo!r},{hi!r},{'' if p is None else p},{f(s)},{f(sd)},{st},"
                     f"{note if s is not None else 'no plateau'}\n")
            print(f"{name:14s} n {n:4d} D {lo:7.3f}-{hi:7.3f}  p* {p!s:>4}  sigma "
                  f"{'no plateau' if s is None else format(s, '.2e')}  read as decimal text {f(sd) or 'no plateau':>10}  stated {st}")
    print(f"-> {out}")


# ---- up6 -----------------------------------------------------------------------------------------------------------

def up6():
    rows = dd_rows("up6")
    Ds, est = [x[1] for x in rows], [est_of(x[3]) for x in rows]
    es = [e_of(D) for D in Ds]
    ys = [x[2] for x in rows]
    sg = -1 if MUT == "sign" else 1
    ok = True
    line = []
    Fs = [float(x[3]["F"]) for x in rows]
    F7 = [float(x[3]["F"]) for x in dd_rows("up7")]
    ae = [abs(m) for m in est]
    print(f"     INFO up6: {len(rows)} rows, |dDelta_est| above 1e-16 {sum(a > 1e-16 for a in ae)}, above 1e-15 "
          f"{sum(a > 1e-15 for a in ae)}, max {max(ae):.1e}; final |F| median {float(np.median(Fs)):.1e}, max {max(Fs):.1e}; "
          f"up7's median {float(np.median(F7)):.1e}")
    for p in (10, 12, 14, 16):
        s0 = sigma_at(es, ys, p)
        sp = sigma_at(es, [y + sg * arb(m) for y, m in zip(ys, est)], p)
        sm = sigma_at(es, [y - sg * arb(m) for y, m in zip(ys, est)], p)
        ok &= sp <= 0.1 * s0 and sm >= 1.5 * s0
        line.append(f"p {p}: {s0:.2e} -> +est {sp:.2e}, -est {sm:.2e}")
    res = lsq(es, ys, 12)[1]
    slope = np.polyfit(est, res, 1)[0]
    corr = np.corrcoef(est, res)[0, 1]
    check("U1", ok and -1.1 <= slope <= -0.8, "; ".join(line) + f"; residual on est: slope {slope:.3f}, r {corr:.3f}")
    pc, sc, _ = plateau(es, [y + arb(m) for y, m in zip(ys, est)])
    check("U2", sc is not None and 2e-17 <= sc <= 6e-17, f"up6 corrected: p* {pc}, sigma {sc if sc is None else format(sc, '.2e')}")
    # U3: the new rule against every continuation dd row
    changed, cover, n6 = {}, 0, 0
    pc0, s0, _ = plateau(es, ys)
    res0 = lsq(es, ys, pc0 or 12)[1]
    for r in csv.DictReader(open(os.path.join(DATA, "delta_dd.csv"))):
        if r["run"].startswith("lowD-"):
            continue
        D = float(r["D"])
        err, kind = err_rules.dd_err_max(D, r["dDelta_est"])
        if (err, kind) != (r["Delta_err"], r["err_kind"]):
            changed.setdefault(r["run"], []).append(r["D"])
    for r, e in zip(rows, res0):
        err = float(r[3]["Delta_err"]) if MUT == "err" else float(err_rules.dd_err_max(float(r[0]), r[3]["dDelta_est"])[0])
        cover += abs(e) <= err
        n6 += 1
    outside = {k: v for k, v in changed.items() if k != "up6"}
    check("U3", not outside and cover >= 0.95 * n6,
          f"rows the rule changes: {', '.join(f'{k} {len(v)}' for k, v in changed.items()) or 'none'}; outside up6 "
          f"{sum(len(v) for v in outside.values())}; up6 rows with |residual| <= err: {cover} of {n6}")
    # U4: the offset of up6 from up7 in a joint fit with a step for up6, rows corrected by +est
    x7 = dd_rows("up7")
    for lab, corrected in (("uncorrected", False), ("with +est", True)):
        both = [(x, 1) for x in rows] + [(x, 0) for x in x7]
        e2 = [e_of(x[1]) for x, _ in both]
        y2 = [x[2] + (arb(est_of(x[3])) if corrected else 0) for x, _ in both]
        step = [arb(s) for _, s in both]
        c, res, N = lsq(e2, y2, 14, extra=step)
        s2 = math.sqrt(sum(r * r for r in res) / (len(res) - 16))
        off = float(c[15, 0])
        se = s2 * math.sqrt(float(N.inv()[15, 15]))
        print(f"     U4 {lab}: up6 offset from up7 {off:.2e} +- {se:.1e} (joint rms {s2:.2e})")
        if corrected:
            check("U4", abs(off) < 2 * se, f"corrected offset {off:.2e}, 2 se {2 * se:.1e}")


# ---- causes --------------------------------------------------------------------------------------------------------

def parts_sum(rec_parts):
    return sum((arb(float(p)) for p in rec_parts), arb(0))


def causes():
    if not POS:
        sys.exit("causes: RAW (a clone of the raw-data repository) is required")
    RAW = POS[0]
    q = qd_rows()
    es = [e_of(D) for _, D, _, _ in q]
    ys = [y for _, _, y, _ in q]
    p, sig, tab = plateau(es, ys)
    stated = float(q[0][3]["err"])
    if MUT == "err":
        stated = 3e-17
    check("R1", sig is not None and 2.5e-17 <= sig <= 3.8e-17 and stated <= sig / 1e5,
          f"qd rows: plateau p* {p}, sigma {sig:.2e} (sigma(p): "
          + ", ".join(f"{k} {v:.2e}" for k, v in tab.items()) + f"); stated err {stated:.1e}, ratio {sig / stated:.1e}")
    dec = [e_of(lab) for lab, _, _, _ in q]
    f64 = es
    sf, sd_ = sigma_at(f64, ys, p), sigma_at(dec, ys, p)
    if MUT == "dround":
        sf, sd_ = sd_ * 0.1, sd_
    check("R2", sf >= 0.8 * sd_, f"D rounding: sigma with the f64 abscissa {sf:.2e}, decimal {sd_:.2e}, ratio {sf / sd_:.3f}")
    # R3: the stored M 48 - M 32 differences of the chain (kfreeze 3), converged rows
    rows = [r for r in csv.DictReader(l for l in open(os.path.join(DATA, "chain_dM.csv")) if not l.startswith("#"))
            if r["rule"] == "polish" and r["conv48"] == "1" and r["mutate"] == ""]
    dm = {float(r["D"]): abs(float(r["dDelta"])) for r in rows}
    if MUT == "M":
        dm[100.0] = 1e-15
    hi = {d: v for d, v in dm.items() if d >= 60}
    d0, v0 = min(dm.items())
    d1 = min(hi)
    interp = {D: v0 * (hi[d1] / v0) ** ((D - d0) / (d1 - d0)) for D in (68.0, 73.0)}
    check("R3", bool(hi) and max(hi.values()) < 1e-20 and max(interp.values()) < sig / 1e3,
          f"stored M 48 - M 32 (kfreeze 3 chain): D {d0:.2f} {v0:.1e}; converged rows at D >= 60 "
          + ", ".join(f"{d:g} {v:.1e}" for d, v in sorted(hi.items())) + f"; log-linear at D 68 {interp[68.0]:.1e}, 73 {interp[73.0]:.1e}")
    # R4: the records the rows came from
    recs, F = {}, []
    for ln in open(os.path.join(RAW, "I940-dh610", "qd_window.jsonl")):
        r = json.loads(ln)
        if r["mode"] == "full" and r["plan_tol"] == 1e-32:
            recs[r["state"]] = r
    miss = 0
    for lab, D, y, r in q:
        f, _, start = r["source"].partition(":")
        rec = None
        if start:
            rec = recs.get(start) if f.endswith("qd_window.jsonl") else next(
                (json.loads(x) for x in open(os.path.join(RAW, f)) if json.loads(x).get("state") == start), None)
        else:
            rec = json.loads(open(os.path.join(RAW, f)).readline())
        fv = None if rec is None else rec.get("F_new", rec.get("F"))
        if fv is None:
            miss += 1
        else:
            F.append(fv)
    if MUT == "F":
        F.append(1e-20)
    sp = max(float(r["spread"]) for *_, r in q if r["spread"])
    pl = max(float(r["plan"]) for *_, r in q if r["plan"])
    check("R4", len(F) >= 50 and max(F) < 1e-45 and sp < 1e-26 and pl < 1e-26,
          f"{len(F)} of {len(q)} records with a final F ({miss} without): max {max(F):.1e}; starts spread max {sp:.1e}, "
          f"plan change max {pl:.1e}")
    # R5: the stored series tails of the dd run T48-up70 at ks 130, kc <= 220, D >= 67.43
    t = [json.loads(x) for x in open(os.path.join(DATA, "large_d", "up70.jsonl")) if x.strip().startswith("{")]
    t = [r for r in t if r["ks"] == 130 and r["D"] >= 67.43]
    th = max(r["tail_h"] * r["sens"][-1] for r in t) + (1e-34 * 1e15 if MUT == "tail" else 0)
    tc = max(r["tail_c"] * r["sens"][-1] for r in t)
    check("R5", th < 1e-20 and tc < 1e-20, f"{len(t)} records at ks 130 (D {min(r['D'] for r in t):.2f}-"
                                           f"{max(r['D'] for r in t):.2f}): tail_h * sens max {th:.1e}, tail_c * sens max {tc:.1e}")
    # R6: structure of the residuals in D order
    res = lsq(es, ys, p)[1]
    n = len(res)
    bound = 2 / math.sqrt(n)
    r1 = float(np.corrcoef(res[:-1], res[1:])[0, 1])
    pin = np.array([5 if "pin5" in r["source"] else 7 for *_, r in q])
    res = np.array(res)
    if MUT == "pin":
        res = res + 1e-16 * (pin == 7)
    a, b = res[pin == 5], res[pin == 7]
    tw = (a.mean() - b.mean()) / math.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
    cor = {}
    for key in ("plan_steps", "steps", "seconds"):
        xs, rs = [], []
        for (lab, D, y, r), e in zip(q, res):
            f, _, start = r["source"].partition(":")
            rec = recs.get(start) if f.endswith("qd_window.jsonl") else None
            if rec:
                xs.append(rec[key])
                rs.append(e)
        cor[key] = float(np.corrcoef(xs, rs)[0, 1]) if len(xs) > 10 else float("nan")
    check("R6", abs(r1) < bound and abs(tw) < 2 and all(abs(c) < bound for c in cor.values()),
          f"lag-1 autocorrelation {r1:.3f}; pin 5 ({len(a)}) against pin 7 ({len(b)}): t {tw:.2f}; correlation with "
          + ", ".join(f"{k} {v:.3f}" for k, v in cor.items()) + f" (bound {bound:.2f})")
    # R7: the stored Taylor-order controls of #940 (pin 5, pinned system)
    base = {"d68.5": "pilot3b/d68.5_base", "d71.0": "pilot3b/d71.0_base"}
    var = {"d68.5": ["pilot4/d68.5_kt"], "d71.0": ["pilot4/d71.0_kt", "pilot4/d71.0_kt2", "pilot4/d71.0_kt8", "pilot4/d71.0_kt12"]}

    def delta(f):
        return parts_sum(json.loads(open(os.path.join(RAW, "I940-dh610", f + ".jsonl")).readline())["Delta_q"])
    worst = 0.0
    for k, vs in var.items():
        b0 = delta(base[k])
        for v in vs:
            d = abs(float(delta(v) - b0)) + (1e-15 if MUT == "kt" else 0)
            worst = max(worst, d)
            print(f"     R7 {v}: |Delta - base| {d:.2e}")
    check("R7", worst < 1e-20, f"kt variants against base: max {worst:.1e}")


def premise():
    q = qd_rows()
    Ds = [x[1] for x in q]
    es = [e_of(D) for D in Ds]
    # P1: an exact smooth curve stored as two f64 parts and read back from the parts' text
    T = [truth(e) for e in es]
    hi = [float(t) for t in T]
    lo = [float(t - arb(h)) for t, h in zip(T, hi)]
    by_f64 = [arb(h) + arb(low) for h, low in zip(hi, lo)]
    by_text = [arb(repr(h)) + arb(repr(low)) for h, low in zip(hi, lo)]
    _, s_f, _ = plateau(es, by_f64)
    _, s_t, _ = plateau(es, by_text)
    sf = sigma_at(es, by_f64, 12)
    check("P1", sf <= 1e-30 and 1.5e-17 <= s_t <= 5e-17,
          f"planted exact curve in two parts at the qd D: read as f64 sigma(12) {sf:.1e}; read as the parts' text "
          f"sigma {s_t:.2e}")
    # P2: the qd rows
    parts = [f"Delta_q{i}" for i in range(4)]
    f64 = [y for _, _, y, _ in q]
    text = dec_reading([r for *_, r in q], parts)
    al = {r["D"]: r for r in csv.DictReader(open(os.path.join(DATA, "delta_all.csv"))) if r["kind"] == "qd"}
    col = [arb(al[lab]["Delta"]) for lab, _, _, _ in q]
    stated = float(q[0][3]["err"])
    d0 = [float(arb(r["Delta_q0"]) - arb(float(r["Delta_q0"]))) for *_, r in q]
    print(f"     INFO the first part's decimal text minus the f64 it names, 53 qd rows: rms "
          f"{math.sqrt(sum(v * v for v in d0) / len(d0)):.2e}, max {max(abs(v) for v in d0):.2e}")
    _, s64, _ = plateau(es, f64)
    _, st, _ = plateau(es, text)
    _, sc, _ = plateau(es, col)
    use = st if MUT == "decimal" else s64
    check("P2", use <= 10 * stated and 2.5e-17 <= st <= 3.8e-17 and abs(sc / s64 - 1) < 0.01,
          f"qd rows: sigma read as f64 {s64:.2e}, as the parts' text {st:.2e} (the issue's 3.0e-17), from delta_all.csv's "
          f"Delta column {sc:.2e}; stated err {stated:.1e}, sigma/err {use / stated:.2g} (bar 10)")
    # P3: the continuation dd runs above D 36, whose "scatter" the issue puts at 3.5e-17 to 5.4e-17
    ok, line = True, []
    for run in ("up7", "up8", "up9", "up10", "up12"):
        x = dd_rows(run)
        e2 = [e_of(D) for _, D, _, _ in x]
        _, a, _ = plateau(e2, [y for _, _, y, _ in x])
        _, b, _ = plateau(e2, dec_reading([r for *_, r in x], ["Delta_hi", "Delta_lo"]))
        ok &= a is not None and b is not None and a < 5e-18 and b > 2e-17
        line.append(f"{run} {a:.1e} (text {b:.1e})")
    check("P3", ok, "dd runs, sigma as f64 (as text): " + "; ".join(line))
    # P4: the proposed dd rule on up6, against a reference curve fitted to the rows corrected by +dDelta_est
    rows = dd_rows("up6")
    e6 = [e_of(x[1]) for x in rows]
    est = [est_of(x[3]) for x in rows]
    yc = [x[2] + arb(m) for x, m in zip(rows, est)]
    c, _, _ = lsq(e6, yc, 10)
    X = cheb_rows(e6, 10)
    ref = [sum((X[i][j] * c[j, 0] for j in range(11)), arb(0)) for i in range(len(rows))]
    dev = [abs(float(x[2] - r)) for x, r in zip(rows, ref)]
    cov = {}
    for name, fn in (("old (check only)", lambda D, m: err_rules.check_size(D)),
                     ("max(check, |est|)", lambda D, m: float(err_rules.dd_err_max(D, format(m, ".2e"))[0])),
                     ("proposed: check + |est| where unconverged", lambda D, m: float(err_rules.dd_err(D, format(m, ".2e"))[0]))):
        cov[name] = sum(d <= fn(x[1], m) for d, x, m in zip(dev, rows, est)) / len(rows)
    old = cov["old (check only)"]
    new = cov["proposed: check + |est| where unconverged"] if MUT != "old" else old
    check("P4", new >= 0.95, "up6 rows within their err of the reference curve: "
          + ", ".join(f"{k} {v:.2f}" for k, v in cov.items()) + f"; rms departure {math.sqrt(sum(d * d for d in dev) / len(dev)):.2e}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    {"planted": planted, "table": table, "up6": up6, "causes": causes, "premise": premise}.get(cmd, lambda: sys.exit(__doc__))()
    print("FAILED: " + " ".join(FAILS) if FAILS else "all checks passed")
    sys.exit(1 if FAILS else 0)
