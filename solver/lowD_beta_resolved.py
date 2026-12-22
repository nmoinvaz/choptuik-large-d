#!/usr/bin/env python3
"""beta toward D = 3 on rows whose M error is measured (notes/LOW_D.md section 21, #1273): the walk on the stretched
theta grid (#1302), the uniform rows, and seven forms scored by a second rule, registered before any walk row was read
(raw I1273-mac-close/criteria.md).

    python3 solver/lowD_beta_resolved.py mcheck RAW [--out=hp/data/beta_mcheck_lowD.csv]
    python3 solver/lowD_beta_resolved.py table RAW STATES.csv [--out=hp/data/f1_beta_resolved_lowD.csv]
        [--mutate=unconverged|nomap]
    python3 solver/lowD_beta_resolved.py planted [--seeds=20] [--cases=tol,real] [--mutate=swap|design|sigma|truncated]
    python3 solver/lowD_beta_resolved.py score [CSV] [--out=hp/data/beta_forms_resolved_lowD.csv]
    python3 solver/lowD_beta_resolved.py peak [CSV] [--mutate=peak]

RAW is a checkout or an extract of the raw-data repository. y = beta / sqrt(e), e = float(D) - 3, beta the decay rate of
the centre slope's harmonics over k 21-63 (lowD_spectrum.py; its theta_harmonics takes a stretched state's map out).

mcheck: y, |F_1| and Delta at two M of one D, as differences from the finer solve (PAIRS).
table: one row per D. The walk's stretched state where there is one, else f1_beta_lowD.csv's row, else the uniform state
the Delta tables cite (STATES.csv: grid, path, record; every record must say converged). y_err estimates the row's M
error in y, by y_err_how:
    stretched   the largest |y(320) - y(384)| of the checks at W56, W66, W102 (both node sets), W126 and W150
    M 512       the largest |y(384) - y(512)| on D 3.04315-3.0475
    M 384       e^(-64 beta) times E(D), with E the envelope toward low D of |y(320) - y(384)|, linear in ln E between
                the measured D. Where a finer solve gives the M 384 error itself the ratio of the two is in mcheck's CSV
    M 320       (1 + e^(-64 beta)) E(D)
Below D 3.0145 a uniform row has no such pair and gets no y_err. usable: y_err <= 1.713e-5, the first rule's sigma.
planted, score: criteria.md's rule. A row's unit is sqrt(sigma^2 + y_err^2). The controls of planted must exit 1: swap
(expects S1B for planted PW1 and PW1 for S1B), design (fits S1 with e for sqrt(e)), sigma (a tenth of the unit),
truncated (reads the uniform M 320 rows below D 3.0193 too, which carry their measured M error in the planted data).
"""
import csv
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "proof"))
import la  # noqa: E402
import lowD_beta_forms as B  # noqa: E402
import lowD_spectrum as S  # noqa: E402
from lowD_endgame import d_key, d_text, record_says  # noqa: E402

DATA = os.path.join(ROOT, "hp", "data")
OLD = os.path.join(DATA, "f1_beta_lowD.csv")
TABLE = os.path.join(DATA, "f1_beta_resolved_lowD.csv")
MCHECK = os.path.join(DATA, "beta_mcheck_lowD.csv")
OUT = os.path.join(DATA, "beta_forms_resolved_lowD.csv")
FROZEN = os.path.join(DATA, "beta_forms_lowD.csv")
KFIT = (21, 63)
SIGMA = 1.713e-5                                  # the first rule's sigma (raw I1273-mac-beta/criteria.md), kept
FORMS = ("S1", "S2", "LG", "PW", "PW1", "LS", "S1B")
NESTS = {"S2": ("S1",), "PW1": ("S1", "PW"), "S1B": ("S1",)}
WINDOWS = (0.03, 0.05, 0.1)
CUTS = (0.0135, 0.025, 0.035)
WMAX = 0.1                                        # a row's largest weight in ln e, the runs test's bin
ANCHORS = ((0.00915625, 0.165082), (0.05, 0.162372), (0.1, 0.159066))
TOL = B.TOL

# case, D, M, state, finer state: the uniform pairs, the ladders to M 512, and the stretched grid's checks
_W = "I1302-dh610/"
PAIRS = [
    ("uniform", 320, "I1153-dh610/nh/D3.0145h/nh3145hr_D3.0145_M320.npz",
     "I1153-dh610/nh/h22/D3.0145f/cj30145fh22_D3.0145_M384_state5.npz"),
    ("uniform", 320, "I1153-dh610/nh/D3.015/nh3150r_D3.0150_M320.npz",
     "I1153-dh610/nh/h22/D3.0150/cj30150h22_D3.0150_M384_fail.npz"),
    ("uniform", 320, "I1153-dh610/nh/nh_D3.0155_M320.npz", "I1153-dh610/nh/cont384j/D3.0155/cj30155_D3.0155_M384.npz"),
    ("uniform", 320, "I1153-mm5/frontier/h22/C/nh3160h22_D3.0160_M320.npz",
     "I1153-dh610/nh/cont384j/D3.0160/cj30160_D3.0160_M384.npz"),
    ("uniform", 320, "I1153-dh610/nh/nh_D3.0170_M320.npz", "I1153-dh610/nh/cont384j/D3.0170/cj30170_D3.0170_M384.npz"),
    ("uniform", 320, "I1153-dh610/march/mq_D3.0220_M320.npz", "I1153-dh610/rn384/rn384_D3.0220_M384.npz"),
    ("uniform", 320, "I1153-dh610/march/mqr_D3.0240_M320.npz", "I1153-macm3/rn/rn384_D3.0240_M384.npz"),
    ("uniform", 320, "I1153-dh610/march/mq_D3.0260_M320.npz", "I1153-dh610/rn384/rn384_D3.0260_M384.npz"),
    ("uniform", 320, "I1153-dh610/march/mq_D3.0280_M320.npz", "I1153-macm3/rn/rn384_D3.0280_M384.npz"),
    ("uniform", 320, "I1153-dh610/pilot/pilot_D3.0425_M320.npz", "I1153-dh610/pilot/pilot_D3.0425_M384.npz")]
for _D, _a, _b in (("3.043150", "I945-win2/leg/states/lowD343_D3.043150_M{}.npz", "I1231-mm5e/out/pilot_D3.043150_M512.npz"),
                   ("3.045", "T82-win/states/lowDhm_x0.000157-0.975_D3.0450_M{}.npz",
                    "I1231-mm5b/states/lift1231_D3.0450_M512.npz"),
                   ("3.0475", "T82-win/states/lowDhm_x0.000157-0.975_D3.0475_M{}.npz",
                    "I1231-macm3/states/lift1231_D3.0475_M512.npz")):
    PAIRS += [("uniform", 320, _a.format(320), _a.format(384)), ("uniform", 384, _a.format(384), _b)]
_S56 = "I1302-mm5/w56r384/r384w56_D3.009156_M384.npz"
_S66 = _W + "stage3/seed/a384w66_D3.008844_M384.npz"
PAIRS += [
    ("uniform, walk chart, against stretched", 320, "I1153-mm5/frontier/h22/W56/nh30915625h22w_D3.009156_M320.npz", _S56),
    ("uniform, smooth chart, against stretched", 320, _W + "stage2/u320w56_D3.009156_M320.npz", _S56),
    ("uniform, smooth chart, against stretched", 384, _W + "diag_c/u384w56_D3.009156_M384.npz", _S56),
    ("uniform, smooth chart", 320, _W + "stage2/u320w56_D3.009156_M320.npz", _W + "diag_c/u384w56_D3.009156_M384.npz"),
    ("uniform, walk chart, against stretched", 320, "I1153-mm5/frontier/h22/W66_r5/nh30884375h22wr_D3.008844_M320.npz", _S66),
    ("stretched", 256, _W + "stage2/a256w56_D3.009156_M256.npz", _S56),
    ("stretched", 320, _W + "stage2/a320w56_D3.009156_M320.npz", _S56),
    ("stretched", 256, _W + "stage3/seed/a256w66_D3.008844_M256.npz", _S66),
    ("stretched", 320, _W + "stage3/seed/a320w66_D3.008844_M320.npz", _S66),
    ("stretched, stage 3 nodes", 256, _W + "stage3/mcheck/m256w102_D3.007719_M256.npz",
     _W + "stage3/mcheck/m384w102_D3.007719_M384.npz"),
    ("stretched, stage 3 nodes", 320, _W + "stage3/walk/w102s3_D3.007719_M320.npz",
     _W + "stage3/mcheck/m384w102_D3.007719_M384.npz"),
    ("stretched, stage 4 nodes", 256, "I1302-mm5/s4mcheck/m256s4_D3.007719_M256.npz",
     "I1302-mm5/s4mcheck/m384s4_D3.007719_M384.npz"),
    ("stretched, stage 4 nodes", 320, _W + "stage4/seed/w102s4_D3.007719_M320.npz",
     "I1302-mm5/s4mcheck/m384s4_D3.007719_M384.npz"),
    ("stretched, stage 3 against stage 4 nodes", 384, _W + "stage3/mcheck/m384w102_D3.007719_M384.npz",
     "I1302-mm5/s4mcheck/m384s4_D3.007719_M384.npz"),
    ("stretched, stage 4 nodes", 256, _W + "stage4/mcheck126/m256s4_D3.006969_M256.npz",
     _W + "stage4/mcheck126/m384s4_D3.006969_M384.npz"),
    ("stretched, stage 4 nodes", 320, _W + "stage4/walk/w126s4_D3.006969_M320.npz",
     _W + "stage4/mcheck126/m384s4_D3.006969_M384.npz"),
    ("stretched, stage 5 nodes", 256, _W + "stage5/mcheck150/m256s5_D3.006219_M256.npz",
     _W + "stage5/mcheck150/m384s5_D3.006219_M384.npz"),
    ("stretched, stage 5 nodes", 320, _W + "stage5/walk/w150s5_D3.006219_M320.npz",
     _W + "stage5/mcheck150/m384s5_D3.006219_M384.npz")]


def read(path, mutate=None):
    D, M, Delta, fields, floor = S.dd_fields(path, mutate)
    F = math.sqrt(D - 2) * fields[0][1]
    beta = S.decay(F, floor, *KFIT)[0]
    return dict(D=D, M=M, Delta=Delta, F1=float(F[1]), F3_F1=float(F[3] / F[1]), beta=beta, y=beta / math.sqrt(D - 3))


# ---------------------------------------------------------------- the M checks

def mcheck(raw, out):
    rows = []
    for case, M, a, b in PAIRS:
        ra, rb = read(os.path.join(raw, a)), read(os.path.join(raw, b))
        if ra["D"] != rb["D"] or ra["M"] != M:
            sys.exit(f"{a}: D {ra['D']!r}, M {ra['M']} against D {rb['D']!r}, M {M}")
        rows.append(dict(D=repr(ra["D"]), case=case, M=M, M_ref=rb["M"], dy=f"{ra['y'] - rb['y']:.3e}",
                         dF1_rel=f"{ra['F1'] / rb['F1'] - 1:.3e}", dDelta=f"{ra['Delta'] - rb['Delta']:.3e}",
                         beta_ref=f"{rb['beta']:.6f}", state=a, ref_state=b))
    rows.sort(key=lambda r: (float(r["D"]), r["case"], r["M"]))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out}: {len(rows)} pairs")
    law = mcheck_law(rows)
    print("M 384 error against e^(-64 beta) |y(320) - y(384)|, where a finer solve gives it:")
    for D, r in law["ratio"]:
        print(f"  D {D}: {r:.2f}")


def mcheck_law(rows=None):
    """what the M checks say: E, the measured |y(320) - y(384)| as (D, ln of its envelope toward low D); the largest
    stretched and M 512 differences; and the M 384 error over its estimate where both are known"""
    if rows is None:
        with open(MCHECK, newline="") as f:
            rows = list(csv.DictReader(f))
    for r in rows:
        r["D"], r["dy"], r["M"], r["M_ref"] = float(r["D"]), float(r["dy"]), int(r["M"]), int(r["M_ref"])
    pair = {r["D"]: abs(r["dy"]) for r in rows if r["case"] == "uniform" and (r["M"], r["M_ref"]) == (320, 384)}
    env, top = [], 0.0
    for D in sorted(pair, reverse=True):
        top = max(top, pair[D])
        env.append((D, top))
    env.reverse()
    ratio = []
    for r in rows:
        if r["M"] == 384 and r["case"].startswith("uniform"):
            d = pair.get(r["D"]) or next(abs(q["dy"]) for q in rows if q["D"] == r["D"] and q["M_ref"] == 384
                                         and q["case"] == "uniform, smooth chart")
            ratio.append((r["D"], abs(r["dy"]) / (math.exp(-64 * float(r["beta_ref"])) * d)))
    return dict(E=env, ratio=ratio,
                stretched=max(abs(r["dy"]) for r in rows if r["case"].startswith("stretched") and r["M"] == 320),
                m512=max(abs(r["dy"]) for r in rows if r["M_ref"] == 512))


def y_err(D, M, grid, beta, law):
    """the estimate of the row's M error in y and how it was made; None where no pair measures it"""
    if D > 3.1 + TOL:
        return None, "not estimated (D > 3.1)"
    if grid == "stretched":
        return law["stretched"], "the largest |y(320) - y(384)| of the stretched grid's checks"
    if M >= 512:
        return law["m512"], "the largest |y(384) - y(512)|, D 3.04315-3.0475"
    E = law["E"]
    if D < E[0][0] - TOL:
        return None, "no pair of M below D 3.0145"
    if D >= E[-1][0]:
        v = E[-1][1]
    else:
        i = max(k for k in range(len(E)) if E[k][0] <= D + TOL)
        a, b = E[i], E[min(i + 1, len(E) - 1)]
        t = 0.0 if a[0] == b[0] else (D - a[0]) / (b[0] - a[0])
        v = math.exp((1 - t) * math.log(a[1]) + t * math.log(b[1]))
    r = math.exp(-64 * beta)
    if M == 384:
        return r * v, "e^(-64 beta) |y(320) - y(384)|"
    if M == 320:
        return (1 + r) * v, "(1 + e^(-64 beta)) |y(320) - y(384)|"
    return None, f"no rule for M {M}"


# ---------------------------------------------------------------- the table

def table(raw, states, out, mutate=None):
    law = mcheck_law()
    rows, bad = {}, []
    with open(OLD, newline="") as f:
        for r in csv.DictReader(f):
            rows[float(r["D"])] = dict(D=r["D"], grid="uniform", M=int(r["M"]), Delta=r["Delta"], F1=r["F1"],
                                       F3_F1=r["F3_F1"], beta=r["beta"], y=r["beta_over_sqrt_e"], source=r["source"])
    n_old, over = len(rows), []
    for i, s in enumerate(sorted(csv.DictReader(open(states, newline="")), key=lambda s: s["grid"] != "uniform")):
        r = read(os.path.join(raw, s["path"]), "nomap" if mutate == "nomap" else None)
        why = record_says(dict(file=s["path"], D=r["D"], res=r["M"], Delta=r["Delta"]), s["record"], raw,
                          "unconverged" if mutate == "unconverged" and i == 0 else None)
        if why:
            bad.append(f"{s['path']}: {why}")
        key = d_key(r["D"])
        if s["grid"] == "stretched" and key in rows:
            over.append((key, float(rows[key]["F1"]) / r["F1"] - 1))
        rows[r["D"]] = dict(D=d_text(key), grid=s["grid"], M=r["M"], Delta=repr(r["Delta"]), F1=repr(r["F1"]),
                            F3_F1=f"{r['F3_F1']:.6f}", beta=f"{r['beta']:.9f}", y=f"{r['y']:.8f}", source="raw " + s["path"])
    # one field, one |F_1|: where a uniform state stood at the walk's D, |F_1| must agree to its truncation, 1e-4
    bad += [f"D {k!r}: |F_1| of the two grids differ by {v:.1e}" for k, v in over if abs(v) > 1e-4]
    bad += [f"D {r['D']} does not read back as {k!r}" for k, r in rows.items() if float(r["D"]) != k]
    if bad:
        sys.exit(f"{len(bad)} rows refused:\n  " + "\n  ".join(bad))
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["D", "grid", "M", "Delta", "F1", "F3_F1", "beta", "beta_over_sqrt_e", "y_err", "usable", "y_err_how",
                    "source"])
        for k in sorted(rows):
            r = rows[k]
            err, how = y_err(k, r["M"], r["grid"], float(r["beta"]), law)
            r["usable"] = int(err is not None and err <= SIGMA)
            w.writerow([r["D"], r["grid"], r["M"], r["Delta"], r["F1"], r["F3_F1"], r["beta"], r["y"],
                        "" if err is None else f"{err:.2e}", r["usable"], how, r["source"]])
    n = [k for k in rows if rows[k]["usable"]]
    print(f"wrote {out}: {len(rows)} rows ({n_old} of the old table), {len(n)} usable for beta: "
          f"{sum(rows[k]['grid'] == 'stretched' for k in n)} stretched, {sum(rows[k]['grid'] == 'uniform' for k in n)} "
          f"uniform from D {min(k for k in n if rows[k]['grid'] == 'uniform')}")


# ---------------------------------------------------------------- the rule

def load(path=TABLE, keep_all=False):
    """the usable rows with D <= 3.1 (keep_all: the truncated uniform M 320 rows too), as lowD_beta_forms.Data with the
    rows' M errors and grids"""
    with open(path, newline="") as f:
        rows = [r for r in csv.DictReader(f) if float(r["D"]) <= 3.1 + TOL]
    law = mcheck_law()
    if keep_all:
        for r in rows:
            if not r["y_err"]:
                r["y_err"] = f"{law['stretched']:.2e}"
    else:
        rows = [r for r in rows if r["usable"] == "1"]
    e = np.array([float(r["D"]) - 3 for r in rows])
    d = B.Data(e, np.array([float(r["beta_over_sqrt_e"]) for r in rows]), [int(r["M"]) for r in rows])
    o = np.argsort(e)
    d.err = np.array([float(r["y_err"]) for r in rows])[o]
    d.stretched = np.array([r["grid"] == "stretched" for r in rows])[o]
    d.used = np.array([r["usable"] == "1" for r in rows])[o]
    return d


def score(d, sigma=SIGMA, mutate=None):
    d.unit = np.hypot(sigma, d.err * (mutate != "sigma"))
    w = np.minimum(B.weights(d.x), WMAX)
    allr = np.arange(len(d.e))
    out = {}
    for form in FORMS:
        fw = {m: B.fit(d, form, allr[d.e <= m + TOL], w, mutate) for m in WINDOWS}
        f1 = fw[0.1]
        hs, pr = [], []
        for cut in CUTS:
            ft = B.fit(d, form, allr[d.e > cut + TOL], w, mutate)
            ho = allr[d.e <= cut + TOL]
            r = (B.predict(ft, d.e[ho]) - d.y[ho]) / np.hypot(d.unit[ho], B.pred_std(ft, d.e[ho]))
            hs.append(math.sqrt(float(np.sum(w[ho] * r ** 2) / np.sum(w[ho]))))
            pr.append(ft)
        y5 = [float(B.predict(fw[m], 0.005)[0]) for m in WINDOWS]
        q = {m: math.sqrt(float(np.sum(w[f["idx"]] * (f["res"] / d.unit[f["idx"]]) ** 2) / np.sum(w[f["idx"]])))
             for m, f in fw.items()}
        Z = B.runs_z(d, f1, w)
        edge = any(f["edge"] for f in fw.values())
        out[form] = dict(fits=fw, Q=q[0.1], q=q, Z=Z, H=math.sqrt(float(np.mean(np.square(hs)))), h=hs,
                         S=(max(y5) - min(y5)) / float(B.pred_std(fw[0.03], 0.005)[0]), y5=y5, edge=edge, held=pr[0],
                         ok=not edge and (q[0.1] <= 1 or (q[0.1] <= 2 and Z >= -2)))
    return out


def rule(sc):
    ok = [f for f in FORMS if sc[f]["ok"]]
    if not ok or min(sc[f]["H"] for f in ok) > 3:
        return "none", []
    best = min(sc[f]["H"] for f in ok)
    T = [f for f in ok if sc[f]["H"] <= 1.5 * best]
    T += [g for g in ok if g not in T and sc[g]["H"] <= 2 and any(g in NESTS.get(f, ()) for f in T)]
    T = [f for f in T if not any(g in T for g in NESTS.get(f, ()))]
    if len(T) == 1:
        return ("pick" if sc[T[0]]["S"] <= 3 else "unstable"), T
    return "tie", T


# ---------------------------------------------------------------- planted truth

def plant_params(form):
    keep = B.ANCHORS
    B.ANCHORS = ANCHORS
    try:
        return B.plant_params(form)
    finally:
        B.ANCHORS = keep


def planted(seeds=20, cases=("tol", "real"), mutate=None):
    real = load(keep_all=mutate == "truncated")
    print(f"{len(real.e)} rows, D {3 + real.e.min():.8f}-{3 + real.e.max():g}; unit sigma {SIGMA:.3e}")
    # the M 320 error on the uniform rows the usable cut drops: measured -9.6e-4 at W56 and +1.1e-4 at D 3.017, taken
    # linear in D between them
    bias = np.zeros_like(real.e)
    drop = ~real.used
    bias[drop] = np.interp(real.e[drop], [0.00915625, 0.017], [-9.6e-4, 1.1e-4])
    ok = True
    expect = {f: f for f in FORMS}
    if mutate == "swap":
        expect.update(PW1="S1B", S1B="PW1")
    for form in FORMS:
        x, p = plant_params(form)
        truth = B.pred_basis(form, real.e, p) @ x
        line = f"plant {form:3s}:"
        for case in cases:
            tally = {}
            for seed in range(1, seeds + 1):
                rng = np.random.default_rng(2000 + seed)
                sd = SIGMA if case == "tol" else real.err
                y = truth + bias + sd * rng.standard_normal(len(truth))
                y[real.stretched] += real.err[real.stretched].max() * rng.standard_normal()
                d = B.Data(real.e, y, real.M)
                d.err, d.stretched = real.err, real.stretched
                k = B.describe(rule(score(d, SIGMA / 10 if mutate == "sigma" else SIGMA, mutate)))
                tally[k] = tally.get(k, 0) + 1
            want = f"pick {expect[form]}"
            wrong = max([v for k, v in tally.items() if k.startswith("pick ") and k != want] + [0])
            good = tally.get(want, 0) >= 0.9 * seeds and wrong <= 0.05 * seeds
            ok &= good
            line += f"  {case}: " + ", ".join(f"{k} {v}" for k, v in sorted(tally.items(), key=lambda t: -t[1])) + \
                f" [{'ok' if good else 'FAIL'}]"
        print(line, flush=True)
    print("planted: " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


# ---------------------------------------------------------------- the real rows

def frozen(d):
    """the forms fitted on the table of 2026-12-17 (its rows of M >= 384, D <= 3.1: the reading that named S1B), as
    predictions of the walk below W66: P is the weighted rms miss in sqrt(sigma^2 + the prediction's noise std^2)"""
    o = B.load(OLD)
    rows = o.reading("m384")
    w = np.zeros_like(o.e)
    w[rows] = B.weights(o.x[rows])
    o.unit = np.full_like(o.e, B.sigma_est(o))
    with open(FROZEN, newline="") as f:
        old = {r["form"]: r for r in csv.DictReader(f) if r["reading"] == "m384"}
    ho = np.flatnonzero(d.stretched & (d.e < 0.00884375 - TOL))
    wh = B.weights(d.x[ho])
    out = {}
    for form in FORMS:
        f = B.fit(o, form, rows[o.e[rows] <= 0.1 + TOL], w)
        if abs(float(B.predict(f, 0.005)[0]) - float(old[form]["y_3.005"])) > 1e-6:
            sys.exit(f"{form}: the refit does not give {os.path.basename(FROZEN)}'s y(3.005)")
        miss = B.predict(f, d.e[ho]) - d.y[ho]
        u = np.hypot(SIGMA, B.pred_std(f, d.e[ho]))
        out[form] = dict(P=math.sqrt(float(np.sum(wh * (miss / u) ** 2) / np.sum(wh))), miss_lo=float(miss[0]),
                         miss_hi=float(miss[-1]), std_lo=float(B.pred_std(f, d.e[ho[0]])[0]))
    return out, len(ho), 3 + d.e[ho[0]], 3 + d.e[ho[-1]]


def real_score(path, out):
    d = load(path)
    print(f"{len(d.e)} usable rows on D {3 + d.e.min():.8f}-{3 + d.e.max():g}: {int(d.stretched.sum())} stretched, "
          f"{int((~d.stretched).sum())} uniform")
    fz, n, a, b = frozen(d)
    print(f"\nfrozen predictions (fits of 2026-12-17, M >= 384) of the {n} walk rows D {a:.8f}-{b:.8f}; miss = prediction - row")
    for form in FORMS:
        v = fz[form]
        print(f"  {form:3s} P {v['P']:7.2f}  miss {v['miss_lo']:+.2e} at the lowest D, {v['miss_hi']:+.2e} at the highest "
              f"(its noise std {v['std_lo']:.1e})")
    sc = score(d)
    r = rule(sc)
    print(f"\nrule on the usable rows: {B.describe(r)}")
    print("  form  Q      Q(.05) Q(.03) Z      H       h per cut                S        y(3.005) over windows      c, a, b, p")
    rows = []
    for form in FORMS:
        v = sc[form]
        c, aa, bb, p = B.coeffs(v["fits"][0.1])
        b0 = float(v["fits"][0.1]["x"][0]) if form == "S1B" else float("nan")
        held = B.predict(v["held"], d.e[0])[0] - d.y[0]
        print(f"  {form:4s} {v['Q']:6.2f} {v['q'][0.05]:6.2f} {v['q'][0.03]:6.2f} {v['Z']:6.2f} {v['H']:7.2f}  "
              + " ".join(f"{h:7.2f}" for h in v["h"]) + f"  {v['S']:7.2f}  " + " ".join(f"{q:.6f}" for q in v["y5"])
              + f"  {c:.5f} {aa:.4f} {bb:.4f} {p:.5f}" + (f" beta0 {b0:.3e}" if form == "S1B" else "")
              + ("" if v["ok"] else "  inadmissible") + ("  " + r[0] if form in r[1] else ""))
        num = lambda t, k: "" if math.isnan(t) else f"{t:.{k}f}"  # noqa: E731
        rows.append(dict(form=form, n_rows=len(d.e), sigma=f"{SIGMA:.3e}", c=num(c, 6), a=num(aa, 6), b=num(bb, 6),
                         p=num(p, 6), beta0="" if math.isnan(b0) else f"{b0:.6e}", Q=f"{v['Q']:.3f}",
                         Q_e005=f"{v['q'][0.05]:.3f}", Q_e003=f"{v['q'][0.03]:.3f}", Z=f"{v['Z']:.3f}", H=f"{v['H']:.3f}",
                         h_cuts=" ".join(f"{h:.3f}" for h in v["h"]), S=f"{v['S']:.3f}",
                         held_miss_lowest_D=f"{held:.3e}", y_3005_windows=" ".join(f"{q:.6f}" for q in v["y5"]),
                         frozen_P=f"{fz[form]['P']:.3f}", frozen_miss_lowest_D=f"{fz[form]['miss_lo']:.3e}",
                         admissible=int(v["ok"]), role=r[0] if form in r[1] else "", verdict=B.describe(r)))
    if out:
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print("wrote", out)
    return 0


def peak(path, mutate=None):
    """beta/sqrt(e) across the gap D 3.0092-3.0193 from the usable rows alone, by polynomials in sqrt(e) (criteria.md,
    "The peak at D 3.0135"): where each curve has its maximum, and the dropped uniform rows' misses from the curves.
    --mutate=peak puts a parabola in sqrt(e) with its maximum at D 3.0135 in place of the rows, and must read REAL"""
    d = load(path)
    with open(path, newline="") as f:
        rest = [(float(r["D"]), int(r["M"]), float(r["beta_over_sqrt_e"])) for r in csv.DictReader(f)
                if r["usable"] == "0" and 3.0092 < float(r["D"]) < 3.0193]
    y = 0.1651 - 0.5 * (d.s - math.sqrt(0.0135)) ** 2 if mutate == "peak" else d.y
    w = np.minimum(B.weights(d.x), WMAX)
    grid = np.linspace(d.e.min(), 0.03, 4001)
    curves, inside = [], []
    for emax in (0.03, 0.04):
        m = d.e <= emax + TOL
        for deg in (2, 3, 4):
            cols = lambda e, n=deg: np.c_[tuple(np.sqrt(e) ** k for k in range(n + 1))]  # noqa: E731
            rw = np.sqrt(w[m])
            x = la.lstsq(cols(d.e[m]) * rw[:, None], y[m] * rw, cov=False).x
            rms = math.sqrt(float(np.sum(w[m] * (y[m] - cols(d.e[m]) @ x) ** 2) / np.sum(w[m])))
            v = cols(grid) @ x
            i = int(np.argmax(v))
            interior = 0 < i < len(grid) - 1
            use = rms <= SIGMA
            print(f"degree {deg}, D <= {3 + emax:g} ({int(m.sum())} rows, rms {rms:.1e}{'' if use else ', not used'}): "
                  f"maximum {v[i]:.6f} at D {3 + grid[i]:.5f}" + ("" if interior else ", the end of the range"))
            if use:
                curves.append((cols, x))
                inside.append(interior and 0.0125 <= grid[i] <= 0.0145)
    if not curves:
        print("reading: none (no curve holds its rows to sigma)")
        return 1
    print("reading: " + ("REAL" if all(inside) else "TRUNCATION" if not any(inside) else "BETWEEN")
          + " (a maximum within D 3.0125-3.0145 in all, none or some of the curves used)")
    print("uniform rows dropped by the usable cut, row minus curve (range over the curves used):")
    for D, M, v in rest:
        c = [float((cols(np.array([D - 3])) @ x)[0]) for cols, x in curves]
        print(f"  D {D:<11.9g} M {M}: {v:.6f}, {v - max(c):+.2e} to {v - min(c):+.2e}")
    return 0


def main():
    a = [s for s in sys.argv[1:] if not s.startswith("--")]
    o = dict(s[2:].split("=", 1) for s in sys.argv[1:] if s.startswith("--") and "=" in s)
    if a[:1] == ["mcheck"] and len(a) == 2:
        mcheck(a[1], o.get("out", MCHECK))
    elif a[:1] == ["table"] and len(a) == 3:
        table(a[1], a[2], o.get("out", TABLE), o.get("mutate"))
    elif a[:1] == ["planted"]:
        sys.exit(planted(int(o.get("seeds", 20)), tuple(o.get("cases", "tol,real").split(",")), o.get("mutate")))
    elif a[:1] == ["peak"]:
        sys.exit(peak(a[1] if len(a) > 1 else TABLE, o.get("mutate")))
    elif a[:1] == ["score"]:
        sys.exit(real_score(a[1] if len(a) > 1 else TABLE, o.get("out", OUT)))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
