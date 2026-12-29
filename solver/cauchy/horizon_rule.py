#!/usr/bin/env python3
"""A rule for the wave left at the inner horizon (notes/HORIZON_RULE.md, #1332).

The wave on the Cauchy horizon is p1 = A + B (notes/HORIZON_WAVE.md 4): A from the first harmonic of m on the past light cone, B from the
others. Rule R, for D >= 20, from omega, n = D - 2 and the cone's m1, m3 (chi = arg(m3 conj(m1)^3), which does not depend on the origin of tau):

    |A| = |m1| (exp(-pi (omega + d)) + k)        |B| = |m3| exp(-pi q3)        arg(B / A) = chi + f0        p1 = |A + B|

with the constants d, k, q3, f0 fitted on solutions 1, 3, 5 (`fit`) and tested on the rest (`test`, `dips`). It has no derivation: the
constants are fits, and the notes say which of its parts follow from the equations.

usage: horizon_rule.py cone                        data/horizon_rule_cone.csv: the cone's features for every set of data/cone_data.csv
       horizon_rule.py replay SOL:D:M ...  [--csv=FILE] [--hi]   the A/B replays of horizon_wave.py (run ... --groups=split --mb=M) with the options of
                                                   data/cauchy_horizon.csv's row of that case (the same M, else the fewest bits, with --hi the most), one after the other; about 10 to 15 min a case
       horizon_rule.py rows FILE ...               puts the --csv files of `replay` together as data/horizon_rule_rows.csv
       horizon_rule.py table                       data/horizon_rule_ab.csv: A, B and the cone's features for every case of horizon_wave.csv
                                                   and horizon_rule_rows.csv that has both
       horizon_rule.py fit                         data/horizon_rule_fit.csv: the constants, from solutions 1, 3, 5 at D >= 20
       horizon_rule.py fit2, test2, dips2          the same for R2 (data/horizon_rule_fit2.csv, ..._test2.csv, ..._p12.csv, ..._dips2.csv)
       horizon_rule.py test                        data/horizon_rule_test.csv and data/horizon_rule_p1.csv: the bars of notes/HORIZON_RULE.md
       horizon_rule.py dips                        data/horizon_rule_dips.csv: the minimum of p1 near D 20 to 40, observed and by the rule
       horizon_rule.py parts                       data/horizon_rule_parts.csv: B by cone harmonic and the cuts of g's harmonics, from the stored rows
       horizon_rule.py free                        data/horizon_rule_free.csv: |A| / |m1| against the free wave of the same n and omega
       horizon_rule.py check [--mutate=NAME]       planted constants recovered, the stored fits and bars reproduced, the feature extrapolation
Mutations (each must exit 1): swap, the roles of A and B exchanged in the prediction; phase, f0 turned by 180 degrees; plant, a planted
constant moved by 5% after the fit; dropB, B left out of the prediction; stale, one stored A scaled by 2; extrap, the extrapolated |m3| doubled.
check exits 0 when the tables reproduce, whether or not the bars pass; `test` exits 1 when a bar fails.
Needs numpy, python-flint-free; the fits go through solver/proof/la.py (multidouble's double-double); no 80-bit np.longdouble."""
import csv
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
DATA = os.path.join(HERE, "data")
CONE = os.path.join(DATA, "cone_data.csv")
TABLE = os.path.join(DATA, "horizon_wave.csv")
ROWS = os.path.join(DATA, "horizon_rule_rows.csv")
FIT_SOLS = (1, 3, 5)
DMIN = 20.0
CONSISTENT = 1e-3
BARS = dict(ab_factor=1.5, ab_share=0.75, p1_median=0.30, p1_factor=2.0, p1_share=0.80, dip_window=3.0, no_dip=0.6)


def derivs(M, w):
    N = 2 * M
    c = np.zeros(N)
    for k in range(1, N):
        c[k] = w / 2 * (-1) ** k / math.tan(math.pi * k / N)
    full = np.array([[c[(i - j) % N] for j in range(N)] for i in range(M)])
    return full[:, :M] - full[:, M:], full[:, :M] + full[:, M:]


def harm(f, k):
    M = len(f)
    return (f * np.exp(-1j * math.pi * k * np.arange(M) / M)).sum() * 2 / M


def cone_features():
    """one dict per (solution, D, M) of cone_data.csv. g on the cone from b0 = 1 / B, (P - diag(2 m^2 + n - 1)) B = -(n - 1);
    p on the cone from (A + diag((1 - g0) - n/2)) p = (n/2) m; x_p = 2 <p^2>; both solves refuse (la.IllConditioned) what double-double cannot keep"""
    import la
    sets = {}
    for r in csv.DictReader(open(CONE)):
        sets.setdefault((int(r["solution"]), r["D"], int(r["M"])), []).append((float(r["Delta"]), float(r["m"])))
    out = []
    for (sol, D, M), v in sets.items():
        Delta, m = v[0][0], np.array([x[1] for x in v])
        n, w = float(D) - 2, 2 * math.pi / Delta
        A, P = derivs(M, w)
        B = la.solve(P - np.diag(2 * m * m + n - 1), -(n - 1) * np.ones(M))
        g0 = (n - 1) * (1 / B - 1)
        p0 = la.solve(A + np.diag((1 - g0) - n / 2), n / 2 * m)
        m1, m3, m5 = harm(m, 1), harm(m, 3), harm(m, 5)
        out.append(dict(solution=sol, D=D, M=M, Delta=repr(Delta), omega=w, n=n, abs_m1=abs(m1), abs_m3=abs(m3), abs_m5=abs(m5),
                        chi=math.degrees(math.atan2((m3 * m1.conjugate() ** 3).imag, (m3 * m1.conjugate() ** 3).real)),
                        gbar=g0.mean(), xp=2 * (p0 * p0).mean()))
    return out


CONE_COLS = ["solution", "D", "M", "Delta", "omega", "n", "abs_m1", "abs_m3", "abs_m5", "chi", "gbar", "xp"]


def write_csv(path, cols, rows, fmt="{:.12g}"):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([fmt.format(r[c]) if isinstance(r[c], float) else r[c] for c in cols])
    print(path, len(rows), "rows")


def cone_table():
    out = sorted(cone_features(), key=lambda o: (o["solution"], float(o["D"]), o["M"]))
    write_csv(os.path.join(DATA, "horizon_rule_cone.csv"), CONE_COLS, out)
    return 0


def cone_rows():
    return list(csv.DictReader(open(os.path.join(DATA, "horizon_rule_cone.csv"))))


def replay(argv):
    out = next((a.split("=", 1)[1] for a in argv if a.startswith("--csv=")), "new_rows.csv")
    rows = list(csv.DictReader(open(os.path.join(DATA, "cauchy_horizon.csv"))))
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    for case in [a for a in argv if not a.startswith("--")]:
        sol, D, M = case.split(":")
        same = [x for x in rows if x["solution"] == sol and float(x["D"]) == float(D)]
        pick = max if "--hi" in argv else min
        r = next((x for x in same if x["M"] == M), None) or (pick(same, key=lambda x: int(x["bits"])) if same else None)
        if r is None:
            print("no row", case, flush=True)
            continue
        opt = [f"--bits={r['bits']}", f"--J={r['J']}", f"--Jc={r['Jc']}", f"--s0={r['s0']}", f"--send={r['send']}", f"--tol={r['tol']}", f"--mb={M}",
               "--groups=split", f"--csv={out}"]
        p = subprocess.run(["nice", "-n", "10", sys.executable, os.path.join(HERE, "horizon_wave.py"), "run", f"{D}:{M}:{sol}"] + opt, cwd=HERE, env=env,
                           capture_output=True, text=True)
        print(case, "exit", p.returncode, (p.stdout + p.stderr).strip().splitlines()[-1][:200], flush=True)
    return 0


def put_rows(paths):
    import horizon_wave as hw
    rows = [r for p in paths for r in csv.DictReader(open(p))]
    rows.sort(key=lambda r: (int(r["solution"]), float(r["D"]), int(r["Mb"])))
    with open(ROWS, "w", newline="") as f:
        w = csv.DictWriter(f, hw.COLS, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows({**{k: "" for k in hw.COLS}, **r} for r in rows)
    print(ROWS, len(rows), "rows")
    return 0


AB_COLS = ["solution", "D", "M", "n", "omega", "abs_m1", "abs_m3", "chi", "gbar", "xp", "A_re", "A_im", "B_re", "B_im", "abs_A", "abs_B", "arg_A", "arg_B", "qA", "q3", "f"]


def deg(z):
    return math.degrees(math.atan2(z.imag, z.real))


def wrap(a):
    return (a + 180) % 360 - 180


def ab_table():
    """A and B in the frame where m1 is real (horizon_wave.py's), so arg A is the angle from the cone's wave"""
    import horizon_wave as hw
    rows = [r for p in (TABLE, ROWS) if os.path.exists(p) for r in csv.DictReader(open(p))]
    cones = {(int(c["solution"]), float(c["D"]), int(c["M"])): c for c in cone_rows()}
    out = []
    for (sol, D), c in sorted(hw.merged(rows).items()):
        if "m1" not in c:
            continue
        r = c["row"]
        k = cones.get((sol, D, int(r["M"])))
        if k is None:
            print("no cone data:", sol, D, r["M"])
            continue
        A, run = c["m1"][0], hw.cplx(r, "run")
        if "mr" in c and abs(A + c["mr"][0] - run) > CONSISTENT * abs(run):
            print("A + B differs from the run, row dropped:", sol, D, r["Mb"])
            continue
        B = c["mr"][0] if "mr" in c else run - A
        m1, m3, chi = float(k["abs_m1"]), float(k["abs_m3"]), float(k["chi"])
        out.append(dict(solution=sol, D=f"{D:g}", M=int(r["M"]), n=D - 2, omega=float(k["omega"]), abs_m1=m1, abs_m3=m3, chi=chi, gbar=float(k["gbar"]), xp=float(k["xp"]),
                        A_re=A.real, A_im=A.imag, B_re=B.real, B_im=B.imag, abs_A=abs(A), abs_B=abs(B), arg_A=deg(A), arg_B=deg(B),
                        qA=-math.log(abs(A) / m1) / math.pi, q3=-math.log(abs(B) / m3) / math.pi, f=wrap(deg(B / A) - chi)))
    write_csv(os.path.join(DATA, "horizon_rule_ab.csv"), AB_COLS, out)
    return 0


def ab_rows():
    return [{k: (float(v) if k not in ("solution", "D", "M") else v) for k, v in r.items()} for r in csv.DictReader(open(os.path.join(DATA, "horizon_rule_ab.csv")))]


def fit_a(rows):
    """d and k of |A| / |m1| = exp(-pi (omega + d)) + k, least squares of ln(|A| / |m1|) on a grid in d and log k, refined by halving the steps"""
    y = np.array([math.log(r["abs_A"] / r["abs_m1"]) for r in rows])
    w = np.array([r["omega"] for r in rows])

    def sse(d, lk):
        return float(((np.log(np.exp(-math.pi * (w + d)) + math.exp(lk)) - y) ** 2).sum())
    best = min(((sse(d, lk), d, lk) for d in np.linspace(-0.5, 1.0, 61) for lk in np.linspace(-16, -6, 101)))
    s, d, lk = best
    sd, sk = 0.025, 0.1
    for _ in range(60):
        for dd, dk in ((sd, 0), (-sd, 0), (0, sk), (0, -sk)):
            t = sse(d + dd, lk + dk)
            if t < s:
                s, d, lk = t, d + dd, lk + dk
                break
        else:
            sd, sk = sd / 2, sk / 2
    return d, math.exp(lk), math.sqrt(s / len(rows))


def fit_mean(x):
    """the mean as a least-squares fit of a constant, through la.lstsq; the standard deviation of the values is the spread"""
    import la
    r = la.lstsq(np.ones((len(x), 1)), np.array(x), cov=True)
    return float(r.x[0]), float(np.std(x))


def fit(rows):
    use = [r for r in rows if int(r["solution"]) in FIT_SOLS and float(r["D"]) >= DMIN]
    d, k, rmsA = fit_a(use)
    q3, sq3 = fit_mean([r["q3"] for r in use])
    f0, sf = fit_mean([r["f"] for r in use])
    return dict(d=d, k=k, q3=q3, f0=f0, n=len(use), rms_lnA=rmsA, spread_q3=sq3, spread_f0=sf)


def f_of(c, w):
    """arg(B / A) - chi in degrees: the constant f0 of R, or the ramp of R2 from f_lo to f_hi over omega_c +- width"""
    if "f_hi" not in c:
        return c["f0"]
    t = min(1.0, max(0.0, (w - c["w_c"] + c["w_w"]) / (2 * c["w_w"])))
    return c["f_lo"] + (c["f_hi"] - c["f_lo"]) * t


def predict(c, r, mutate=None):
    """(|A|, |B|, p1) from the constants c and a case's features"""
    s = math.exp(-math.pi * (r["omega"] + c["d"]))
    a = r["abs_m1"] * (math.hypot(s, c["k"]) if "f_hi" in c else s + c["k"])
    b = r["abs_m3"] * math.exp(-math.pi * c["q3"])
    f0 = f_of(c, r["omega"]) + (180.0 if mutate == "phase" else 0.0)
    if mutate == "swap":
        a, b = b, a
    z = a + (0 if mutate == "dropB" else b * np.exp(1j * math.radians(r["chi"] + f0)))
    return a, b, abs(z)


def fit_a2(rows):
    """d and k of |A| / |m1| = sqrt(exp(-2 pi (omega + d)) + k^2): the pieces added in quadrature, the same search as fit_a"""
    y = np.array([math.log(r["abs_A"] / r["abs_m1"]) for r in rows])
    w = np.array([r["omega"] for r in rows])

    def sse(d, lk):
        return float(((0.5 * np.log(np.exp(-2 * math.pi * (w + d)) + math.exp(2 * lk)) - y) ** 2).sum())
    s, d, lk = min(((sse(d, lk), d, lk) for d in np.linspace(-0.5, 1.0, 61) for lk in np.linspace(-16, -6, 101)))
    sd, sk = 0.025, 0.1
    for _ in range(60):
        for dd, dk in ((sd, 0), (-sd, 0), (0, sk), (0, -sk)):
            t = sse(d + dd, lk + dk)
            if t < s:
                s, d, lk = t, d + dd, lk + dk
                break
        else:
            sd, sk = sd / 2, sk / 2
    return d, math.exp(lk), math.sqrt(s / len(rows))


W_C, W_W = 2.95, 0.10
ANGLE_TOL = 3.5


def fit2(rows):
    """R2, exploratory (fitted after the test cases were seen under R, so not a blind test): A in quadrature, and f a ramp between the
    medians of f at omega below and above W_C, with the ramp's centre and half width fixed at W_C and W_W"""
    use = [r for r in rows if int(r["solution"]) in FIT_SOLS and float(r["D"]) >= DMIN]
    d, k, rmsA = fit_a2(use)
    q3, sq3 = fit_mean([r["q3"] for r in use])
    lo = [r["f"] for r in use if r["omega"] < W_C]
    hi = [r["f"] for r in use if r["omega"] >= W_C]
    return dict(d=d, k=k, q3=q3, f_lo=float(np.median(lo)), f_hi=float(np.median(hi)), w_c=W_C, w_w=W_W, n=len(use), n_lo=len(lo), n_hi=len(hi),
                rms_lnA=rmsA, spread_q3=sq3, spread_f_lo=float(np.std(lo)), spread_f_hi=float(np.std(hi)))


FIT_WHAT = dict(d="shift of omega in exp(-pi (omega + d)), fit", k="level of the saturated part of |A| / |m1|, fit",
                q3="|B| = |m3| exp(-pi q3), mean", f0="arg(B / A) - chi in degrees, mean", f_lo="R2: arg(B / A) - chi in degrees below w_c, median",
                f_hi="R2: the same above w_c, median", w_c="R2: centre of the ramp in omega, chosen", w_w="R2: half width of the ramp, chosen",
                n="cases fitted", n_lo="R2: cases below w_c", n_hi="R2: cases above w_c", rms_lnA="rms of ln|A| over the fitted cases",
                spread_q3="standard deviation of the cases' q3 (a spread over cases, not an error of the mean)",
                spread_f0="standard deviation of the cases' f in degrees (a spread over cases)",
                spread_f_lo="R2: standard deviation of the f below w_c (a spread over cases)", spread_f_hi="R2: the same above w_c")


def fit_table(model=1):
    c = fit(ab_rows()) if model == 1 else fit2(ab_rows())
    with open(fit_path(model), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["name", "value", "what"])
        for k in c:
            w.writerow([k, f"{c[k]:.8g}", FIT_WHAT[k]])
    print(c)
    return 0


def fit_path(model):
    return os.path.join(DATA, "horizon_rule_fit.csv" if model == 1 else "horizon_rule_fit2.csv")


def read_fit(model=1):
    return {r["name"]: float(r["value"]) for r in csv.DictReader(open(fit_path(model)))}


def features_at(sol, D, cone, exact):
    """|m1|, |m3|, chi at (sol, D): the cone set of that D (largest M) or a linear interpolation in D within the solution, None outside it"""
    got = exact.get((sol, D))
    if got:
        return got
    v = sorted(((float(c["D"]), c) for c in cone if int(c["solution"]) == sol and abs(float(c["D"]) - D) > 1e-9), key=lambda t: t[0])
    return None if not v or D < v[0][0] or D > v[-1][0] else v


def feature_table(cone):
    """per solution, per D: the features of the set with the largest M"""
    best = {}
    for c in cone:
        k = (int(c["solution"]), float(c["D"]))
        if k not in best or int(c["M"]) > int(best[k]["M"]):
            best[k] = c
    return best


def interp(sol, D, best, extrap=False):
    pts = sorted((d, c) for (s, d), c in best.items() if s == sol)
    ds = [d for d, _ in pts]
    if D in dict(pts):
        c = dict(pts)[D]
        return dict(omega=float(c["omega"]), abs_m1=float(c["abs_m1"]), abs_m3=float(c["abs_m3"]), chi=float(c["chi"]), exact=True)
    if not pts or D < ds[0] or (D > ds[-1] and not extrap):
        return None
    j = max(i for i, d in enumerate(ds) if d < D) if D <= ds[-1] else len(ds) - 2
    (d0, c0), (d1, c1) = pts[j], pts[j + 1]
    t = (D - d0) / (d1 - d0)
    ch0, ch1 = float(c0["chi"]), float(c1["chi"])
    ch1 = ch0 + wrap(ch1 - ch0)
    lin = lambda a, b: a + t * (b - a)
    return dict(omega=lin(float(c0["omega"]), float(c1["omega"])), abs_m1=math.exp(lin(math.log(float(c0["abs_m1"])), math.log(float(c1["abs_m1"])))),
                abs_m3=math.exp(lin(math.log(float(c0["abs_m3"])), math.log(float(c1["abs_m3"])))), chi=lin(ch0, ch1), exact=2 if D > ds[-1] else False)


def horizon_p1():
    """(solution, D) -> (p1, Delta) of the row of data/cauchy_horizon.csv with the largest M"""
    best = {}
    for r in csv.DictReader(open(os.path.join(DATA, "cauchy_horizon.csv"))):
        k = (int(r["solution"]), float(r["D"]))
        if k not in best or int(r["M"]) > int(best[k]["M"]):
            best[k] = r
    return {k: (float(r["p1"]), float(r["Delta"])) for k, r in best.items()}


def p1_predictions(c, mutate=None, extrap=False):
    """a row per (solution, D) of data/cauchy_horizon.csv with features: exact is 1 for the set of that D, 0 interpolated within the
    solution's cone sets, 2 extrapolated linearly beyond its last set (only with extrap, for the dip of solution 2)"""
    best = feature_table(cone_rows())
    out = []
    for (sol, D), (p1, Delta) in sorted(horizon_p1().items()):
        f = interp(sol, D, best, extrap)
        if f is None:
            continue
        f = {**f, "omega": 2 * math.pi / Delta}
        a, b, p = predict(c, f, mutate)
        out.append(dict(solution=sol, D=f"{D:g}", omega=f["omega"], p1=p1, pred=p, ratio=p / p1, abs_A=a, abs_B=b, exact=int(f["exact"])))
    return out


def dip_of(pairs, lo=DMIN, hi=40.0):
    """the D of the smallest value among the (D, value) pairs between lo and hi, with the number of pairs"""
    v = [(x, y) for x, y in pairs if lo <= x <= hi]
    return (min(v, key=lambda t: t[1])[0], len(v)) if v else (None, 0)


def test_bars(c, mutate=None, verbose=True):
    """the bars of notes/HORIZON_RULE.md: returns {name: (value, bar, passed)}"""
    res = {}
    ab = [r for r in ab_rows() if int(r["solution"]) not in FIT_SOLS and float(r["D"]) >= DMIN]
    lnr = []
    for r in ab:
        a, b, _ = predict(c, r, mutate)
        lnr += [math.log(a / r["abs_A"]), math.log(b / r["abs_B"])]
    inside = np.mean([abs(x) <= math.log(BARS["ab_factor"]) for x in lnr]) if lnr else float("nan")
    res["ab_share"] = (float(inside), BARS["ab_share"], bool(inside >= BARS["ab_share"]), f"{len(lnr)} values of {len(ab)} cases")
    pr = [r for r in p1_predictions(c, mutate) if r["solution"] not in FIT_SOLS and float(r["D"]) >= DMIN]
    e = np.array([abs(math.log(r["ratio"])) for r in pr])
    med = float(np.median(e)) if len(e) else float("nan")
    share = float(np.mean(e <= math.log(BARS["p1_factor"]))) if len(e) else float("nan")
    res["p1_median"] = (med, BARS["p1_median"], bool(med <= BARS["p1_median"]), f"{len(pr)} rows")
    res["p1_share"] = (share, BARS["p1_share"], bool(share >= BARS["p1_share"]), f"{len(pr)} rows")
    obs = horizon_p1()
    dd = {}
    for sol in (2, 3, 4, 5):
        seen = dip_of([(D, p[0]) for (s, D), p in obs.items() if s == sol])[0]
        got = dip_of([(float(r["D"]), r["pred"]) for r in p1_predictions(c, mutate, True) if r["solution"] == sol])[0]
        dd[sol] = (seen, got)
    miss = {s: (None if v[0] is None or v[1] is None else abs(v[0] - v[1])) for s, v in dd.items()}
    okd = all(m is not None and m <= BARS["dip_window"] for m in miss.values())
    res["dips"] = (max((m for m in miss.values() if m is not None), default=float("nan")), BARS["dip_window"], bool(okd), f"observed, predicted: {dd}")
    return res


def test(model=1):
    c = read_fit(model)
    sfx = "" if model == 1 else "2"
    pr = p1_predictions(c)
    write_csv(os.path.join(DATA, f"horizon_rule_p1{sfx}.csv"), ["solution", "D", "omega", "p1", "pred", "ratio", "abs_A", "abs_B", "exact"], pr)
    res = test_bars(c)
    rows = [dict(bar=k, value=v[0], limit=v[1], passed=int(v[2]), note=v[3]) for k, v in res.items()]
    write_csv(os.path.join(DATA, "horizon_rule_test.csv" if model == 1 else "horizon_rule_test2.csv"), ["bar", "value", "limit", "passed", "note"], rows)
    for r in rows:
        print(r)
    return 0 if all(r["passed"] for r in rows) else 1


def dips(model=1):
    """the D of the smallest p1 in D 20 to 40 for every solution, solved and by the rule (solution 2's features extrapolated, exact 2); `dip` is 1
    when the smallest p1 over D 15 to 80 is inside that range and at most 0.8 of both neighbors' (the depth is the smallest p1 over the smaller neighbor; solution 1's p1 falls to a floor within 1%)"""
    c = read_fit(model)
    obs = horizon_p1()
    pred = p1_predictions(c, None, True)
    out = []

    def interior(pairs):
        v = sorted((D, y) for D, y in pairs if 15.0 <= D <= 80.0)
        if len(v) < 3:
            return 0, ""
        i = min(range(len(v)), key=lambda k: v[k][1])
        if not 0 < i < len(v) - 1:
            return 0, ""
        depth = v[i][1] / min(v[i - 1][1], v[i + 1][1])
        return int(depth <= 0.8), depth
    for sol in range(1, 12):
        po = [(D, p[0]) for (s, D), p in obs.items() if s == sol]
        pp = [(float(r["D"]), r["pred"]) for r in pred if r["solution"] == sol]
        o, no = dip_of(po)
        g, ng = dip_of(pp)
        lows = sorted(v for D, v in pp if DMIN <= D <= 40.0)
        (dob, depo), (dpr, depp) = interior(po), interior(pp)
        out.append(dict(solution=sol, D_observed=o if o is not None else "", n_observed=no, D_predicted=g if g is not None else "", n_predicted=ng,
                        min_pred=lows[0] if lows else "", dip_observed=dob, depth_observed=depo, dip_predicted=dpr, depth_predicted=depp))
    write_csv(os.path.join(DATA, "horizon_rule_dips.csv" if model == 1 else "horizon_rule_dips2.csv"),
              ["solution", "D_observed", "n_observed", "D_predicted", "n_predicted", "min_pred", "dip_observed", "depth_observed", "dip_predicted", "depth_predicted"], out)
    return 0


def planted(model=1):
    """cases from the stored cone features with A and B made by the rule with known constants and 2% noise (2 degrees on f): the fit must give them back, the angles within ANGLE_TOL (3 standard errors of a median of 5 values), the rest within 5%"""
    rng = np.random.default_rng(1332)
    truth = dict(d=0.17, k=6e-5, q3=2.45, f0=33.0) if model == 1 else dict(d=0.17, k=6e-5, q3=2.45, f_lo=20.0, f_hi=50.0)
    rows = []
    for r in ab_rows():
        a, b, _ = predict({**truth, "w_c": W_C, "w_w": W_W} if model == 2 else truth, r)
        r = dict(r)
        r["abs_A"], r["abs_B"] = a * math.exp(0.02 * rng.standard_normal()), b * math.exp(0.02 * rng.standard_normal())
        r["q3"] = -math.log(r["abs_B"] / r["abs_m3"]) / math.pi
        r["f"] = (truth["f0"] if model == 1 else f_of({**truth, "w_c": W_C, "w_w": W_W}, r["omega"])) + 2.0 * rng.standard_normal()
        rows.append(r)
    got = fit(rows) if model == 1 else fit2(rows)
    err = {k: abs(got[k] - truth[k]) / max(abs(truth[k]), 1e-30) for k in truth}
    return truth, got, err


def extrap_errors(mutate=None):
    """features of solutions 3, 4, 5 at their sets beyond D 21, extrapolated from the sets at D <= 21 (the way solution 2 is carried to D 26):
    the errors of ln|m1|, ln|m3| and chi in degrees"""
    best = feature_table(cone_rows())
    out = []
    for sol in (3, 4, 5):
        near = {k: v for k, v in best.items() if k[0] == sol and k[1] <= 21.0}
        for (s_, D), c in sorted(best.items()):
            if s_ != sol or D <= 24.0 or D > 40.0:
                continue
            f = interp(sol, D, near, True)
            m3 = f["abs_m3"] * (2.0 if mutate == "extrap" else 1.0)
            out.append((sol, D, math.log(m3 / float(c["abs_m3"])), math.log(f["abs_m1"] / float(c["abs_m1"])), f["chi"] - float(c["chi"])))
    return out


def check(argv):
    mutate = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), None)
    ok = True
    for model in (1, 2):
        truth, got, err = planted(model)
        if mutate == "plant":
            got = {**got, "q3": got["q3"] * 1.06}
        for k in truth:
            if k.startswith("f"):
                good = abs(got[k] - truth[k]) < ANGLE_TOL
                print(f"R{model} planted {k}: truth {truth[k]:g}, fit {got[k]:.5g}, error {abs(got[k] - truth[k]):.2g} deg {'ok' if good else 'FAIL'}")
            else:
                e = abs(got[k] - truth[k]) / truth[k]
                good = e < 0.05
                print(f"R{model} planted {k}: truth {truth[k]:g}, fit {got[k]:.5g}, relative error {e:.2g} {'ok' if good else 'FAIL'}")
            ok &= good
    rows = ab_rows()
    if mutate == "stale":
        next(r for r in rows if int(r["solution"]) in FIT_SOLS and float(r["D"]) >= DMIN)["abs_A"] *= 2
    for model, fitter in ((1, fit), (2, fit2)):
        stored = read_fit(model)
        refit = fitter(rows)
        for k in refit:
            good = abs(refit[k] - stored[k]) <= 1e-6 * max(1.0, abs(stored[k]))
            ok &= good
            print(f"R{model} stored {k} {stored[k]:.8g}, refit {refit[k]:.8g} {'ok' if good else 'FAIL'}")
        res = test_bars(stored, mutate if mutate in ("swap", "phase", "dropB") else None)
        saved = {r["bar"]: float(r["value"]) for r in csv.DictReader(open(os.path.join(DATA, f"horizon_rule_test{'' if model == 1 else '2'}.csv")))}
        for k, v in res.items():
            good = abs(v[0] - saved[k]) <= 1e-9 * max(1.0, abs(saved[k]))
            ok &= good
            print(f"R{model} bar {k}: {v[0]:.4g} against the stored {saved[k]:.4g} ({'passes' if v[2] else 'fails'} its limit {v[1]:g}) {'ok' if good else 'FAIL'}")
    ex = extrap_errors(mutate)
    worst = (max(abs(e[2]) for e in ex), max(abs(e[3]) for e in ex), max(abs(e[4]) for e in ex))
    good = worst[0] < 0.35 and worst[1] < 0.1 and worst[2] < 10.0
    ok &= good
    print(f"extrapolated features of solutions 3, 4, 5 from D <= 21 ({len(ex)} sets): worst |ln m3| {worst[0]:.2g}, |ln m1| {worst[1]:.2g}, |chi| {worst[2]:.2g} deg "
          f"{'ok' if good else 'FAIL'}")
    print("check", "passed" if ok else "FAILED")
    return 0 if ok else 1


FREE_COLS = ["solution", "D", "n", "omega", "abs_A_over_m1", "free", "free_large_omega", "A_over_free", "A_exp_pi_omega", "abs_sin"]


def free_wave(n, w):
    """|P| / |m1| of the flat problem (g = 0): |sin(pi n / 2)| / sqrt(sin^2(pi n / 2) + sinh^2(pi omega)), notes/HORIZON_WAVE.md 2"""
    sn = abs(math.sin(math.pi * n / 2))
    return sn / math.hypot(sn, math.sinh(math.pi * w)), 2 * sn * math.exp(-math.pi * w), sn


def free_table():
    """A / m1 of each case of data/horizon_rule_ab.csv with the free wave of the same (n, omega): their ratio, and A e^(pi omega) / m1 against 2 |sin(pi n / 2)|"""
    out = []
    for r in ab_rows():
        fr, flo, sn = free_wave(r["n"], r["omega"])
        a = r["abs_A"] / r["abs_m1"]
        out.append(dict(solution=r["solution"], D=r["D"], n=r["n"], omega=r["omega"], abs_A_over_m1=a, free=fr, free_large_omega=flo, A_over_free=a / fr if fr > 0 else float("nan"),
                        A_exp_pi_omega=a * math.exp(math.pi * r["omega"]), abs_sin=sn))
    write_csv(os.path.join(DATA, "horizon_rule_free.csv"), FREE_COLS, out)
    lo = [o["A_exp_pi_omega"] for o in out if o["omega"] < 2.9]
    near = [o["A_exp_pi_omega"] for o in out if o["abs_sin"] < 0.3 and o["omega"] < 2.9]
    far = [o["A_exp_pi_omega"] for o in out if o["abs_sin"] > 0.7 and o["omega"] < 2.9]
    summ = [dict(what="A e^(pi omega) / |m1|, omega < 2.9, all cases", n=len(lo), mean=np.mean(lo), spread=np.std(lo), minimum=min(lo), maximum=max(lo)),
            dict(what="the same, |sin(pi n / 2)| < 0.3", n=len(near), mean=np.mean(near) if near else "", spread=np.std(near) if near else "", minimum=min(near, default=""), maximum=max(near, default="")),
            dict(what="the same, |sin(pi n / 2)| > 0.7", n=len(far), mean=np.mean(far) if far else "", spread=np.std(far) if far else "", minimum=min(far, default=""), maximum=max(far, default=""))]
    write_csv(os.path.join(DATA, "horizon_rule_free_summary.csv"), ["what", "n", "mean", "spread", "minimum", "maximum"], summ)
    return 0


PART_COLS = ["solution", "D", "what", "part", "abs_part", "abs_B", "share", "abs_B_without", "ratio_without"]


def parts():
    """what B is made of, from the stored rows that have the single-harmonic responses k1..kr (cone harmonics 1, 3, 5, 7, 9, rest, with
    g of the full run) and the cuts h1..h5 (g kept to its harmonic J of 2 omega, all of the cone's data): for each case |k_j| / |B| and
    |B - k_j| / |B| (B without that cone harmonic), and |h_J - run| / |run|. Linear in the cone data, so B = sum of the k_j up to the rounding"""
    import horizon_wave as hw
    rows = [r for p in (TABLE, ROWS) if os.path.exists(p) for r in csv.DictReader(open(p))]
    out = []
    for (sol, D), c in sorted(hw.merged(rows).items()):
        if "k3" not in c or "mr" not in c:
            continue
        B, run = c["mr"][0], c["run"][0]
        kk = {k: c[k][0] for k in ("k3", "k5", "k7", "k9", "kr") if k in c}
        for k, z in kk.items():
            out.append(dict(solution=sol, D=f"{D:g}", what="cone harmonic", part=k, abs_part=abs(z), abs_B=abs(B), share=abs(z) / abs(B),
                            abs_B_without=abs(B - z), ratio_without=abs(B - z) / abs(B)))
        out.append(dict(solution=sol, D=f"{D:g}", what="cone harmonic", part="sum k", abs_part=abs(sum(kk.values())), abs_B=abs(B), share=abs(sum(kk.values())) / abs(B),
                        abs_B_without=abs(B - sum(kk.values())), ratio_without=abs(B - sum(kk.values())) / abs(B)))
        for j in range(1, 6):
            if f"h{j}" in c:
                z = c[f"h{j}"][0]
                out.append(dict(solution=sol, D=f"{D:g}", what="g harmonic cut", part=f"h{j}", abs_part=abs(z), abs_B=abs(run), share=abs(z) / abs(run),
                                abs_B_without=abs(z - run), ratio_without=abs(z - run) / abs(run)))
    write_csv(os.path.join(DATA, "horizon_rule_parts.csv"), PART_COLS, out)
    return 0


def main(argv):
    cmd = argv[1] if len(argv) > 1 else ""
    if cmd == "cone":
        return cone_table()
    if cmd == "replay":
        return replay(argv[2:])
    if cmd == "rows":
        return put_rows(argv[2:])
    if cmd == "table":
        return ab_table()
    if cmd in ("fit", "fit2"):
        return fit_table(1 if cmd == "fit" else 2)
    if cmd in ("test", "test2"):
        return test(1 if cmd == "test" else 2)
    if cmd in ("dips", "dips2"):
        return dips(1 if cmd == "dips" else 2)
    if cmd == "free":
        return free_table()
    if cmd == "parts":
        return parts()
    if cmd == "check":
        return check(argv[2:])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
