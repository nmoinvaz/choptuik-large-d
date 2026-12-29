#!/usr/bin/env python3
"""chain_finite.py: the growing rates of echoing solutions 2 to 5 at finite D, as one chain (#1326; notes/CHAIN_FINITE_D.md).

    python3 solver/newmath/chain_finite.py table RAWDIR        writes chain_finite_rates.csv from RAWDIR/sol*/*.json (RAWDIR = I1326-finite-modes of
                                                               choptuik-large-d-raw2: git clone git@github.com:nmoinvaz/choptuik-large-d-raw2, then
                                                               git archive origin/main I1326-finite-modes | tar -x -C SOMEWHERE), solver/inner_conv/data/
                                                               mode_finite.csv (rates) and mode_field.csv (D = infinity)
    python3 solver/newmath/chain_finite.py compare            round 1 of the rule written before any comparison: models 0 to 5, splits A and B (chain_finite_compare.csv)
    python3 solver/newmath/chain_finite.py compare2           round 2, written after round 1 (post hoc): models 6, 7, 9, 10 (chain_finite_compare2.csv)
    python3 solver/newmath/chain_finite.py plant              planted truth for every model; --mutate=labels must make it exit 1
    python3 solver/newmath/chain_finite.py powers             the power of 1/n of each rate between its two largest n (chain_finite_powers.csv)
    python3 solver/newmath/chain_finite.py check              planted power recovery and the residual bar on the real rates; --mutate=swap must exit 1
    python3 solver/newmath/chain_finite.py forecast 3:44 ...  forecast of solution:D from the models fitted on every row (chain_finite_forecast.csv)
    python3 solver/newmath/chain_finite.py show RAWDIR         the growing modes, known-mode offsets, winding and A against B of each spectrum JSON
    python3 solver/inner_conv/mode_finite.py table RAWDIR --csv=solver/newmath/chain_finite_modes_new.csv --counts=solver/newmath/chain_finite_counts_new.csv
                                                               the modes and the counts of the new runs (RAWDIR = I1326-chaind-dh370, its sol3/ and sol4/ folders)
    python3 solver/newmath/chain_finite.py scorenew RAWDIR CSV  the dots of the new runs (mode_finite.py table output CSV) against the forecast; --mutate=shift must move the miss
    python3 solver/newmath/chain_finite.py pairs RAWDIR       the first pair of each spectrum as mean and sq = -((L1 - L2)/2)^2 (chain_finite_pairs.csv); --mutate=sign must exit 1
    python3 solver/newmath/chain_finite.py meetings           where sq of the first pair crosses zero, from every fit of sq against D - 2 and ln(D - 2) (chain_finite_meetings.csv); --mutate=shift must exit 1
    python3 solver/newmath/chain_finite.py plot               chain_finite.svg and its numbers on stdout

The script needs only float64 and solver/proof/la.py (no 80-bit longdouble).
A rate L is one mode of the list of mode_finite.py, with L and 2 i omega + conj(L) one rate (the mirror Im L = omega).  Each solution at each D gives the
real rate (m = 0) and k - 1 dots (m = 1 to k - 1) in the order of Im L, folded to Im L in [0, omega].  change is the largest difference of the dot between
blocks A and B (mode_finite.csv), or the column `change` of mode_field.csv at D = infinity: the size of the error, as the task says; it is no bound.
A rate whose change exceeds 1e-3 is flagged keep = 0.  --mutate=swap exchanges two dots of one row's order and must make `check` exit 1.
"""
import csv
import glob
import json
import math
import os
import sys
from collections import defaultdict

import numpy as np

OPT = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPT.get("mutate", "")
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "inner_conv", "data")
RATES = os.path.join(HERE, "chain_finite_rates.csv")
HEAD = ["solution", "D", "n", "omega", "m", "Re", "Im", "Im_over_omega", "change", "keep", "source"]
BAR = 1e-3


def fold(im, w):
    y = abs(im) % (2 * w)
    return min(y, 2 * w - y)


def omegas(raw):
    """(solution, D string as in mode_finite.csv) -> omega, from the JSON of block A"""
    out = {}
    for f in sorted(glob.glob(os.path.join(raw, "sol*", "*.json"))):
        d = json.load(open(f))
        if d.get("mutate") or d["tag"] != "A":
            continue
        D = "inf" if d["D"] is None else d["D"]
        out[(int(d["solution"]), D)] = d["omega"]
    return out


def finite_rows(raw, csvfile):
    om = omegas(raw)
    blocks = defaultdict(lambda: defaultdict(list))
    for r in csv.DictReader(open(csvfile)):
        if r["role"] != "growing" or r["block"] not in ("A", "B") or r["D"] == "inf":
            continue
        blocks[(int(r["solution"]), r["D"])][r["block"]].append((float(r["rate_re"]), float(r["rate_im"])))
    out = []
    for (k, Ds), bl in blocks.items():
        D = float(Ds); w = om[(k, D if D != math.inf else "inf")] if (k, D) in om else om[(k, float(Ds))]
        lists = {b: sorted(([(a, fold(i, w)) for a, i in v]), key=lambda t: (t[1] > 1e-3, t[1])) for b, v in bl.items()}
        A, B = lists["A"], lists["B"]
        if not len(A) == len(B) == k:
            print(f"skipped solution {k} D {Ds}: blocks list {len(A)} and {len(B)} rates, not {k} (not counted)")
            continue
        for m, (a, b) in enumerate(zip(A, B)):
            ch = max(abs(a[0] - b[0]), abs(a[1] - b[1]))
            out.append([k, Ds, D - 2, w, m, a[0], a[1], a[1] / w, ch, int(ch <= BAR), os.path.basename(csvfile)])
    return out


def table(raw):
    out = finite_rows(raw, os.path.join(DATA, "mode_finite.csv"))
    for k in range(2, 6):
        rows = [r for r in csv.DictReader(open(os.path.join(DATA, "mode_field.csv"))) if r["solution"] == str(k)]
        w = [float(r["rate_im"]) for r in rows if r["role"] == "test_only"][0]
        w = abs(w)
        sph = [(float(r["rate_re"]), float(r["rate_im"]), float(r["change"])) for r in rows if r["role"] == "spherical" and float(r["rate_im"]) >= -1e-9]
        sph = [s for s in sph if s[0] > 1.5 or s[1] > 1e-3]
        sph = sorted(sph, key=lambda t: (t[1] > 1e-3, t[1]))
        assert len(sph) == k, (k, sph)
        for m, (a, i, ch) in enumerate(sph):
            out.append([k, "inf", math.inf, w, m, a, fold(i, w), fold(i, w) / w, ch, int(ch <= BAR), "mode_field.csv"])
    out.sort(key=lambda r: (r[0], r[2], r[4]))
    with open(RATES, "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(HEAD)
        for r in out:
            wr.writerow([r[0], r[1], r[2] if r[2] != math.inf else "inf", f"{r[3]:.10f}", r[4], f"{r[5]:.9f}", f"{r[6]:.9f}", f"{r[7]:.9f}", f"{r[8]:.2e}", r[9], r[10]])
    print(f"wrote {len(out)} rates of {len({(r[0], r[1]) for r in out})} cases to {RATES}; flagged keep = 0: {sum(1 - r[9] for r in out)}")
    return 0


def load():
    rows = []
    for r in csv.DictReader(open(RATES)):
        rows.append(dict(solution=int(r["solution"]), D=r["D"], n=float(r["n"]), omega=float(r["omega"]), m=int(r["m"]), Re=float(r["Re"]), Im=float(r["Im"]),
                         change=float(r["change"]), keep=int(r["keep"])))
    return rows



# ---- item 2: which unit puts the finite-D chain on the infinite-D one ------------------------------------------------------------------------
# THE RULE, fixed before any candidate was scored (committed ahead of `compare`):
#   Data: the dots of chain_finite_rates.csv (solutions 2 to 5; D = infinity included as a row with x = 0, 1/n = 0).  Each dot is one number m of one solution k.
#   A model gives L_m(k, D) = (Re, Im) for one dot number m from variables of the case, one linear least-squares fit per m and per component (la.lstsq, equal
#   weights, at least as many training rows as parameters, else the dot is not scored).  Candidates, with parameters per m and component:
#     M0 null      L = L_inf(k, m), the same solution's D = infinity dot                                           0
#     M1 omega     1, omega, omega^2                                                                                 3
#     M2 omega,x   1, omega, x      (x = J/(J + n/2), the cone average, from cone_law_J.csv: see jx())              3
#     M3 N         1, 1/N           (N = n/(2 (1 - x)) = J + n/2, the exponent's denominator at fixed lambda: z = (n/2 - lambda)/(1 - x))   2
#     M4 1/n       L_inf(k, m) + c_m/n                                                                               1
#     M5 k/n       L_inf(k, m) + c_m k/n      (added after the table of item 1 showed (Re L - 2) n of the real rate growing with k)   1
#   z itself holds the dot's own lambda, so it is not a variable one can predict with: N is its lambda-free part.
#   Splits: A fits solutions 2 to 4 (all D, and D = infinity) and scores solution 5 at D below infinity, dots m = 0 to 3 (m = 4 has no training dot);
#           B fits D above 300 (and infinity), all four solutions, and scores D = 300 and below.
#   Score: miss = |L_model - L_solved| in percent of one step S = 1.18 (|0.538 + 1.051i|, the step of the stored chains at D = infinity); the worst over the
#   scored dots of a split.  A candidate HOLDS when its worst is at most 5% in both splits.  The best is the lowest of the larger of the two worst misses; a tie
#   (within 10% of it) goes to the one with fewer parameters.  Planted truth: `plant` builds data from each candidate with known coefficients on the real design
#   (same k, D, omega, x) and noise 1e-4; `compare` is run on it and must name the planted candidate and hold; --mutate=labels shuffles the dot numbers.
#   A design that la.lstsq refuses as ill-conditioned (the training rows of one dot all of one k, so k/n repeats 1/n) leaves that dot unscored.
#   Added before `plant` was first run: worst misses below 0.2% count as equal in the tie rule (the noise floor of the planted data), so a null planted truth is
#   not lost to a model with parameters that fits it as well.
STEP = 1.18
BARPCT = 5.0
FLOORPCT = 0.2
NAMES = ["M0 null", "M1 omega", "M2 omega,x", "M3 N", "M4 1/n", "M5 k/n",
         "M6 1/n,k/n", "M7 +1/n^2", "M8 +k/n^2", "M9 1/N,k/N", "M10 +ln"]
NPAR = [0, 3, 3, 2, 1, 1, 2, 3, 4, 2, 3]
ROUND1 = range(6)
ROUND2 = [6, 7, 9, 10]    # M8 dropped: its own planted truth misses 7.8% in split B (4 parameters on 2 to 6 rows of a dot are not identifiable)
# Round 2 (written after the round 1 table was seen: the choice of these forms is post hoc, so the real data cannot confirm it; item 3's runs do).  Each is
# L = L_inf(k, m) + sum_j c_j g_j with c_j fitted per m and component on the finite-D training rows, as M4 and M5:
#   M6 g = 1/n, k/n    M7 g = 1/n, k/n, 1/n^2    M8 g = 1/n, k/n, 1/n^2, k/n^2    M9 g = 1/N, k/N    M10 g = 1/n, k/n, ln(n)/n^2
def gfun(mod, c):
    e, k = c["e"], c["k"]
    if mod == 4: return [e]
    if mod == 5: return [k * e]
    if mod == 6: return [e, k * e]
    if mod == 7: return [e, k * e, e * e]
    if mod == 8: return [e, k * e, e * e, k * e * e]
    if mod == 9: return [0.0 if c["N"] == math.inf else 1 / c["N"], k * (0.0 if c["N"] == math.inf else 1 / c["N"])]
    if mod == 10: return [e, k * e, -e * e * math.log(e) if e > 0 else 0.0]


def jx():
    """J(1/n) of solution k from cone_law_J.csv: J = J_inf + a e + b e ln e + c e^2 (e = 1/n), fitted by la.lstsq to the eight rows of smallest e, J_inf the
    D = infinity row.  The first try, a plain cubic in e through all rows with n above 4, missed J_inf by 0.14 to 0.34 and was dropped before any model was
    scored with it a second time.  Returns {k: (J_inf, [a, b, c], worst residual)}"""
    import la
    out = {}
    rows = list(csv.DictReader(open(os.path.join(HERE, "cone_law_J.csv"))))
    for k in range(2, 6):
        e, J, Jinf = [], [], None
        for r in rows:
            if int(r["solution"]) == k:
                if r["D"] == "inf": Jinf = float(r["J"])
                else: e.append(1 / (float(r["D"]) - 2)); J.append(float(r["J"]))
        o = np.argsort(e)[:8]; e = np.array(e)[o]; y = np.array(J)[o] - Jinf
        A = np.array([e, e * np.log(e), e * e]).T
        c = la.lstsq(A, y, cov=False).x
        out[k] = (Jinf, c, float(np.abs(A @ c - y).max()))
    return out


def jval(jf, k, e):
    Jinf, c, _ = jf[k]
    return Jinf if e == 0 else Jinf + c[0] * e + c[1] * e * math.log(e) + c[2] * e * e


def cases(rows=None):
    """one dict per (solution, D): n, omega, x, N, and the dots as arrays Re[m], Im[m]; inf holds the D = infinity dots"""
    import la
    rows = rows or load(); jf = jx(); out = {}
    for r in rows:
        key = (r["solution"], r["D"])
        c = out.setdefault(key, dict(k=r["solution"], D=r["D"], n=r["n"], omega=r["omega"], Re={}, Im={}))
        c["Re"][r["m"]] = r["Re"]; c["Im"][r["m"]] = r["Im"]
    for c in out.values():
        if c["D"] == "inf":
            c["J"] = jf[c["k"]][0]; c["x"] = 0.0; c["N"] = math.inf; c["e"] = 0.0
        else:
            c["e"] = 1 / c["n"]; c["J"] = jval(jf, c["k"], c["e"]); c["x"] = c["J"] / (c["J"] + c["n"] / 2); c["N"] = c["J"] + c["n"] / 2
    return out


def features(model, c, linf):
    """the regressors of model 1 to 3 for a case; linf is the D = infinity dot (Re, Im) of the same solution and m"""
    w, x = c["omega"], c["x"]
    if model == 1: return [1.0, w, w * w]
    if model == 2: return [1.0, w, x]
    if model == 3: return [1.0, 0.0 if c["N"] == math.inf else 1 / c["N"]]


def predict_all(cs, train, test, rowsm=None):
    """for each test case and dot m, the model's (Re, Im) for the six candidates (None where m has too few training rows); train and test are lists of case keys"""
    import la
    res = {}
    ms = sorted({m for k in train for m in cs[k]["Re"]})
    for m in ms:
        tr = [k for k in train if m in cs[k]["Re"]]
        for mod in range(len(NAMES)):
            fits = None
            if mod in (1, 2, 3):
                A = np.array([features(mod, cs[k], None) for k in tr])
                if len(tr) < NPAR[mod]: continue
                fits = [la.lstsq(A, np.array([cs[k][comp][m] for k in tr]), cov=False).x for comp in ("Re", "Im")]
            elif mod >= 4:
                tr2 = [k for k in tr if cs[k]["D"] != "inf"]
                if len(tr2) < NPAR[mod]: continue
                a = np.array([gfun(mod, cs[k]) for k in tr2])
                fits = []
                for comp in ("Re", "Im"):
                    base = np.array([cs[(cs[k]["k"], "inf")][comp][m] for k in tr2])
                    y = np.array([cs[k][comp][m] for k in tr2]) - base
                    try: fits.append(la.lstsq(a, y, cov=False).x)
                    except la.IllConditioned: fits = None; break
                if fits is None: continue
            for t in test:
                c = cs[t]
                if m not in c["Re"]: continue
                inf = cs[(c["k"], "inf")]
                if mod == 0: pred = (inf["Re"][m], inf["Im"][m])
                elif mod in (1, 2, 3): pred = tuple(float(np.dot(fits[i], features(mod, c, None))) for i in (0, 1))
                else:
                    g = np.array(gfun(mod, c))
                    pred = (inf["Re"][m] + float(fits[0] @ g), inf["Im"][m] + float(fits[1] @ g))
                res[(t, m, mod)] = pred
    return res


def splits(cs):
    fin = [k for k in cs if k[1] != "inf"]
    A = dict(train=[k for k in cs if k[0] <= 4], test=[k for k in fin if k[0] == 5], mmax=3)
    B = dict(train=[k for k in cs if k[1] == "inf" or float(k[1]) > 300], test=[k for k in fin if float(k[1]) <= 300], mmax=9)
    return dict(A=A, B=B)


def score(cs, mutate=""):
    out = []
    for name, sp in splits(cs).items():
        pr = predict_all(cs, sp["train"], sp["test"])
        for mod in range(len(NAMES)):
            miss = []
            for (t, m, md), (re, im) in pr.items():
                if md != mod or m > sp["mmax"]: continue
                c = cs[t]
                mm = m if mutate != "labels" else (m + 1) % len(c["Re"])
                miss.append((100 * math.hypot(re - c["Re"][mm], im - c["Im"][mm]) / STEP, t, m))
            if miss:
                out.append(dict(split=name, model=mod, worst=max(miss)[0], where=max(miss)[1:], rms=float(np.sqrt(np.mean([a[0] ** 2 for a in miss]))), count=len(miss)))
    return out


def verdict(sc, models=ROUND1):
    bym = {}
    for r in sc: bym.setdefault(r["model"], {})[r["split"]] = r
    rows = []
    for mod, d in bym.items():
        if len(d) < 2 or mod not in models: continue
        w = max(d["A"]["worst"], d["B"]["worst"])
        rows.append((w, NPAR[mod], mod, d))
    rows.sort()
    best = rows[0][0]
    pick = min([r for r in rows if r[0] <= max(1.1 * best, FLOORPCT)], key=lambda r: (r[1], r[0]))
    return rows, pick


def compare(csvfile=None, planted=None, models=ROUND1):
    cs = cases(planted)
    sc = score(cs, MUT)
    rows, pick = verdict(sc, models)
    for w, npar, mod, d in rows:
        print(f"{NAMES[mod]:11s} params {npar}  split A worst {d['A']['worst']:7.2f}% ({d['A']['count']} dots) rms {d['A']['rms']:6.2f}   split B worst {d['B']['worst']:7.2f}% ({d['B']['count']}) rms {d['B']['rms']:6.2f}   holds {w <= BARPCT}")
    print(f"best: {NAMES[pick[2]]} (larger worst {pick[0]:.2f}%)")
    if csvfile:
        with open(csvfile, "w", newline="") as f:
            wr = csv.writer(f); wr.writerow(["split", "model", "params", "worst_percent_of_step", "worst_solution", "worst_D", "worst_m", "rms_percent", "dots", "holds"])
            for r in sc:
                wr.writerow([r["split"], NAMES[r["model"]], NPAR[r["model"]], f"{r['worst']:.3f}", r["where"][0][0], r["where"][0][1], r["where"][1], f"{r['rms']:.3f}", r["count"], int(r["worst"] <= BARPCT)])
    return rows, pick

def planted_rows(mod, seed=20261229, noise=1e-4):
    """rows of load() with Re, Im of every dot replaced by candidate mod with known coefficients: per m and component a base value (the mean D = infinity dot
    of that m) and coefficients that move the finite-D dots by a few tenths over the design"""
    rng = np.random.default_rng(seed)
    rows = [dict(r) for r in load()]
    cs = cases(rows)
    coef = {}
    for r in rows:
        k, m, key = r["solution"], r["m"], (r["solution"], r["D"])
        c = cs[key]
        inf = cs[(k, "inf")]
        for comp in ("Re", "Im"):
            if (m, comp) not in coef:
                base = float(np.mean([cs[(kk, "inf")][comp][m] for kk in range(2, 6) if m in cs[(kk, "inf")][comp]]))
                coef[(m, comp)] = (base, rng.normal(size=4))
            base, g = coef[(m, comp)]
            if mod == 0: v = inf[comp][m]
            elif mod >= 4:
                gf = gfun(mod, c)
                v = inf[comp][m] + 3.0 * sum(g[j] * 10.0 ** (j if mod != 5 else 0) * x for j, x in enumerate(gf))
            else:
                f = np.array(features(mod, c, None)); f0 = np.array(features(mod, cs[(2, "inf")], None))
                v = base + 0.3 * float(np.dot(g[:len(f)], f - f0)) / (1 + abs(f0).max())
            r[comp] = v + (0 if mod in (0, 4, 5) and c["D"] == "inf" else rng.normal() * noise)
    return rows


def plant(models=ROUND1):
    bad = 0
    for mod in models:
        rows = planted_rows(mod)
        cs = cases(rows)
        rws, pick = verdict(score(cs, MUT), models)
        ok = pick[2] == mod and pick[0] <= BARPCT
        bad += not ok
        print(f"planted {NAMES[mod]:11s} -> named {NAMES[pick[2]]:11s} larger worst {pick[0]:7.3f}%   {'ok' if ok else 'FAIL'}")
    return int(bad > 0)


# ---- item 1: does each rate end at its D = infinity value with one power of 1/n? ---------------------------------------------------------------
POWERS = os.path.join(HERE, "chain_finite_powers.csv")
RESBAR = 1e-4


def series_fit(e, y, P):
    import la
    A = np.array([[x ** p for p in range(1, P + 1)] for x in e])
    c = la.lstsq(A, y, cov=False).x
    return c, float(np.abs(A @ c - y).max())


def powers(rows):
    """per dot (and omega) the finite-D points r(e) - r_inf, e = 1/n: a_1 from fits of 3 and of 4 terms (e, e^2, ...), their spread as the quoted size of a_1 (a
    spread over two fit orders: no bound), the residual of the 4-term fit, the largest n, n (r - r_inf) there, and the local power between the two largest n"""
    out = []
    keys = sorted({(r["solution"], r["m"]) for r in rows})
    for k, m in keys:
        pts = [r for r in rows if r["solution"] == k and r["m"] == m]
        inf = [r for r in pts if r["D"] == "inf"][0]
        fin = sorted([r for r in pts if r["D"] != "inf"], key=lambda r: -r["n"])
        e = np.array([1 / r["n"] for r in fin])
        for comp in ("Re", "Im", "omega"):
            if (m == 0 and comp == "Im") or (m > 0 and comp == "omega"): continue
            y = np.array([r[comp] - inf[comp] for r in fin])
            c4, res4 = series_fit(e, y, 4); c3, res3 = series_fit(e, y, 3)
            p = math.log(abs(y[0] / y[1])) / math.log(e[0] / e[1])
            out.append(dict(solution=k, m=m, comp=comp, points=len(fin), n_max=fin[0]["n"], n_dr=fin[0]["n"] * y[0], p_local=p, a1_4=c4[0], a1_3=c3[0],
                            a1_spread=abs(c4[0] - c3[0]), a2_4=c4[1], resid4=res4))
    return out


def check():
    rows = [dict(r) for r in load()]
    if MUT == "swap":
        i = [j for j, r in enumerate(rows) if r["solution"] == 5 and r["D"] == "256.97"]
        a, b = [j for j in i if rows[j]["m"] in (2, 3)]
        for f in ("Re", "Im"): rows[a][f], rows[b][f] = rows[b][f], rows[a][f]
    bad = 0
    # planted: r - r_inf = 2.5 e - 300 e^2 + 4000 e^3 on the real design, must give a_1 = 2.5 to 1e-2 and a local power near 1
    plant = []
    for r in load():
        r = dict(r)
        e = 0.0 if r["D"] == "inf" else 1 / r["n"]
        for f in ("Re", "Im", "omega"): r[f] = 7.0 + (2.5 * e - 300 * e * e + 4000 * e ** 3 if r["D"] != "inf" else 0.0)
        plant.append(r)
    for d in powers(plant):
        if abs(d["a1_4"] - 2.5) > 1e-2 or abs(d["p_local"] - 1) > 0.3:
            bad += 1; print("planted power lost", d["solution"], d["m"], d["comp"], d["a1_4"], d["p_local"])
    ps = powers(rows)
    worst = max(ps, key=lambda d: d["resid4"])
    print(f"planted power series recovered: {'no' if bad else 'yes'}; real data {len(ps)} series, worst 4-term residual {worst['resid4']:.2e} (k {worst['solution']}, m {worst['m']}, {worst['comp']}), bar {RESBAR:.0e}")
    if worst["resid4"] > RESBAR: bad += 1
    return int(bad > 0)


def write_powers():
    ps = powers(load())
    with open(POWERS, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["solution", "m", "component", "points", "n_max", "n_times_dr_at_n_max", "local_power", "a1_4terms", "a1_3terms", "a1_spread", "a2_4terms", "resid_4terms"])
        for d in ps:
            w.writerow([d["solution"], d["m"], d["comp"], d["points"], f"{d['n_max']:.1f}", f"{d['n_dr']:.4f}", f"{d['p_local']:.3f}", f"{d['a1_4']:.4f}", f"{d['a1_3']:.4f}",
                        f"{d['a1_spread']:.4f}", f"{d['a2_4']:.1f}", f"{d['resid4']:.2e}"])
    print("wrote", POWERS, len(ps), "series")


FORECAST = os.path.join(HERE, "chain_finite_forecast.csv")
FMODELS = [3, 6, 7, 9, 10]


def show(rawdir):
    """each spectrum JSON of RAWDIR/sol*: the growing modes (conjugate pairs counted once, a real rate once each), the known modes' offsets, the winding, and block A against B"""
    out = defaultdict(dict)
    for f in sorted(glob.glob(os.path.join(rawdir, "sol*", "*.json"))):
        d = json.load(open(f))
        if d.get("mutate"): continue
        w = d["omega"]
        modes = [(a, b) for a, b in d["list"] if min(abs(complex(a, b)), abs(complex(a - 1, b))) > 0.05 and a > 0]
        gm = len(modes)
        dots = sorted([(a, fold(b, w)) for a, b in modes], key=lambda t: (t[1] > 1e-3, t[1], -t[0]))
        single = [t for t in dots if t[1] <= 1e-3]; pairs = [t for t in dots if t[1] > 1e-3][::2]
        dots = single + pairs
        out[(d["solution"], d["D"])][d["tag"]] = (dots, gm, d["known"], d["winding"], w, d["n"], d["M"], d["J"])
    print("solution  D      block  M   J   growing  winding(0.25)  known off  dots (Re, folded Im, Im/omega)")
    for key in sorted(out):
        for tag in sorted(out[key]):
            dots, gm, kn, wd, w, n, M, J = out[key][tag]
            print(f"{key[0]:8d} {key[1]:6g} {tag:5s} {M:3d} {J:3d} {gm:7d} {wd['0.25'][0]:13.6f} {max(kn.values()):10.1e}  " + "  ".join(f"({a:.6f}, {b:.6f}, {b / w:.6f})" for a, b in dots))
        if "A" in out[key] and "B" in out[key] and len(out[key]["A"][0]) == len(out[key]["B"][0]):
            ch = max(max(abs(a[0] - b[0]), abs(a[1] - b[1])) for a, b in zip(out[key]["A"][0], out[key]["B"][0]))
            print(f"{key[0]:8d} {key[1]:6g} A against B: largest change {ch:.2e}")
    return 0


def scorenew(raw, newcsv):
    """the new runs against chain_finite_forecast.csv: miss of each dot in % of STEP, per model"""
    rows = finite_rows(raw, newcsv)
    fc = {}
    for r in csv.DictReader(open(FORECAST)):
        fc[(int(r["solution"]), r["D"], r["model"], int(r["m"]))] = (float(r["Re"]), float(r["Im"]))
    out = []
    for r in rows:
        for mod in FMODELS:
            f = fc.get((r[0], r[1], NAMES[mod], r[4]))
            if f is None: continue
            re, im = f
            if MUT == "shift": re += STEP * 0.1
            out.append([r[0], r[1], NAMES[mod], r[4], r[5], r[6], re, im, math.hypot(r[5] - re, r[6] - im) / STEP * 100, r[8]])
    path = os.path.join(HERE, "chain_finite_new.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["solution", "D", "model", "m", "Re", "Im", "forecast_Re", "forecast_Im", "miss_pct_of_step", "change"])
        for o in out: w.writerow([o[0], o[1], o[2], o[3], f"{o[4]:.9f}", f"{o[5]:.9f}", f"{o[6]:.9f}", f"{o[7]:.9f}", f"{o[8]:.3f}", f"{o[9]:.2e}"])
    print(f"wrote {len(out)} scored dots to {path}")
    print("model              solution D        dots  worst miss  mean miss  (% of a step of 1.18)")
    for mod in FMODELS:
        for key in sorted({(o[0], o[1]) for o in out}):
            ms = [o[8] for o in out if o[2] == NAMES[mod] and (o[0], o[1]) == key]
            if ms: print(f"{NAMES[mod]:18s} {key[0]:8d} {key[1]:8s} {len(ms):4d} {max(ms):10.2f} {sum(ms) / len(ms):10.2f}")
    return 0


def forecast(targets, out=FORECAST):
    """the dots of solution k at D from the models fitted on every row of chain_finite_rates.csv (omega is not an input, so M1 and M2 are not forecast); targets is
    a list of (k, D string)"""
    cs = cases(); jf = jx(); tr = list(cs)
    for k, D in targets:
        n = float(D) - 2; e = 1 / n; J = jval(jf, k, e)
        cs[(k, D)] = dict(k=k, D=D, n=n, omega=float("nan"), e=e, J=J, x=J / (J + n / 2), N=J + n / 2, Re={m: 0.0 for m in range(k)}, Im={m: 0.0 for m in range(k)})
    pr = predict_all(cs, tr, [(k, D) for k, D in targets])
    with open(out, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["solution", "D", "model", "m", "Re", "Im"])
        for (t, m, mod), (re, im) in sorted(pr.items(), key=lambda a: (a[0][0][0], float(a[0][0][1]), a[0][2], a[0][1])):
            if mod in FMODELS: w.writerow([t[0], t[1], NAMES[mod], m, f"{re:.6f}", f"{im:.6f}"])
    print("wrote", out)


def first_pair(modes, w):
    """modes: the growing rates (Re, Im) of one spectrum, conjugates and mirror images included.  The first pair is the conjugate pair of smallest folded Im when
    only one rate is real, else the two real rates above the front (the smallest real rate).  Returns (kind, front, mean, sq, L1, L2) with
    sq = -((L1 - L2) / 2)^2: b^2 for a pair a +- i b, minus the squared half gap for two real rates, one real function across the meeting"""
    dots = sorted([(a, fold(b, w)) for a, b in modes], key=lambda t: (t[1] > 1e-3, t[1], t[0]))
    reals = sorted(a for a, b in dots if b <= 1e-3); cx = [(a, b) for a, b in dots if b > 1e-3]
    if len(reals) == 1:
        a, b = cx[0]; L1, L2 = complex(a, b), complex(a, -b); kind = "pair"
    elif len(reals) >= 3:
        L1, L2 = complex(reals[1], 0), complex(reals[2], 0); kind = "real"
    else:
        raise ValueError(f"{len(reals)} real rates")
    sq = -(((L1 - L2) / 2) ** 2).real * (-1 if MUT == "sign" else 1)
    return kind, reals[0], ((L1 + L2) / 2).real, sq, L1, L2


def plant_pairs():
    w = 3.0; bad = 0
    for b in (0.3, 0.1):
        r = first_pair([(1.5, 0.0), (2.1, b), (2.1, -b), (2.7, 1.0), (2.7, -1.0)], w); bad += not (r[0] == "pair" and abs(r[3] - b * b) < 1e-12 and abs(r[2] - 2.1) < 1e-12)
    r = first_pair([(1.4, 0.0), (2.05, 0.0), (2.29, 0.0), (2.7, 0.9), (2.7, -0.9)], w)
    bad += not (r[0] == "real" and abs(r[3] + 0.12 ** 2) < 1e-12 and abs(r[2] - 2.17) < 1e-12 and r[1] == 1.4)
    return bad


def pairs(rawdir):
    """chain_finite_pairs.csv: the first pair of every spectrum JSON of RAWDIR/sol*, as mean and sq = -((L1 - L2)/2)^2, so a reader can follow it across the meeting"""
    if plant_pairs(): print("planted pairs FAILED"); return 1
    path = os.path.join(HERE, "chain_finite_pairs.csv"); out = []
    for f in sorted(glob.glob(os.path.join(rawdir, "sol*", "*.json"))):
        d = json.load(open(f))
        if d.get("mutate") or d.get("dDelta") is None or d["dDelta"] > 1e-6 or max(d["known"].values()) > 5e-2: continue
        modes = [(a, b) for a, b in d["list"] if min(abs(complex(a, b)), abs(complex(a - 1, b))) > 0.05 and a > 0]
        kind, front, mean, sq, L1, L2 = first_pair(modes, d["omega"]); k = d["solution"]; n = d["D"] - 2
        out.append([k, d["D"], d["tag"], d["M"], d["J"], kind, f"{front:.9f}", f"{mean:.9f}", f"{sq:.9f}", f"{L1.real:.9f}", f"{L1.imag:.9f}", f"{L2.real:.9f}", f"{L2.imag:.9f}", f"{k / n:.6f}", f"{max(d['known'].values()):.1e}"])
    out.sort(key=lambda r: (r[0], -r[1], r[2]))
    with open(path, "w", newline="") as h:
        wr = csv.writer(h); wr.writerow(["solution", "D", "block", "M", "J", "kind", "front_Re", "mean_Re", "sq", "L1_Re", "L1_Im", "L2_Re", "L2_Im", "k_over_n", "known_modes_off_by"]); wr.writerows(out)
    for r in out: print(*r[:9])
    print("wrote", path); return 0


def meeting_roots(ds, sq):
    """every fit of sq against x = D - 2 or ln(D - 2), degree 1 or 2, through the p (3 to 5, at most the rows there are) rows of smallest |sq|: the root D nearest
    the row of smallest |sq|.  Returns [(variable, degree, p, D of the meeting)]"""
    import la
    ds, sq = np.array(ds, dtype=float), np.array(sq, dtype=float)
    o = np.argsort(np.abs(sq)); out = []
    for var in ("n", "ln n"):
        for deg in (1, 2):
            for p in (3, 4, 5):
                if p > len(ds) or p <= deg: continue
                idx = o[:p]; x = ds[idx] - 2 if var == "n" else np.log(ds[idx] - 2)
                c = la.polyfit(x, sq[idx], deg)
                rts = [r.real for r in np.roots(c) if abs(r.imag) < 1e-9]
                if not rts: continue
                x0 = (ds[o[0]] - 2) if var == "n" else math.log(ds[o[0]] - 2)
                r = min(rts, key=lambda t: abs(t - x0))
                out.append((var, deg, p, (r if var == "n" else math.exp(r)) + 2))
    return out


def plant_meetings():
    """planted sq = 0.03 (ln n - ln n0) - 0.004 (ln n - ln n0)^2 at the D of solution 3 rows, n0 = 23.69; the fits of the truth's own form (ln n, degree 2) must give n0 + 2 to 1e-6 and every other fit within 0.2 (the spread over forms)"""
    ds = [39.11, 32.5204, 27.8642, 24.4812]; n0 = 23.69; bad = 0
    sq = [0.03 * (math.log(d - 2) - math.log(n0)) - 0.004 * (math.log(d - 2) - math.log(n0)) ** 2 for d in ds]
    if MUT == "shift": ds = [d + 0.5 for d in ds]
    for v, g, p, D in meeting_roots(ds, sq): bad += abs(D - (n0 + 2)) > (1e-6 if (v, g) == ("ln n", 2) else 0.2)
    return bad


def meetings():
    """chain_finite_meetings.csv: where sq of the first pair crosses zero, per solution, from every fit of meeting_roots on the rows of chain_finite_pairs.csv, at each D the
    block whose known modes 0 and 1 are the nearest (the column pair_rows_D says which D)"""
    if plant_meetings(): print("planted meetings FAILED"); return 1
    best = {}
    for r in csv.DictReader(open(os.path.join(HERE, "chain_finite_pairs.csv"))):
        key = r["solution"], r["D"]
        if key not in best or float(r["known_modes_off_by"]) < float(best[key]["known_modes_off_by"]): best[key] = r
    rows = list(best.values())
    out = []
    for k in sorted({int(r["solution"]) for r in rows}):
        rk = [r for r in rows if int(r["solution"]) == k]
        ds = [float(r["D"]) for r in rk]; sq = [float(r["sq"]) for r in rk]
        if min(sq) > 0 or max(sq) < 0: print(f"solution {k}: sq does not change sign over D {min(ds)} to {max(ds)}; no meeting"); continue
        fits = meeting_roots(ds, sq)
        for v, g, p, D in fits: out.append([k, v, g, p, f"{D:.4f}", " ".join(f"{d:g}" for d in sorted(ds))])
        Dm = [f[3] for f in fits]
        print(f"solution {k}: {len(fits)} fits, meeting at D {min(Dm):.3f} to {max(Dm):.3f}, median {float(np.median(Dm)):.3f}; rows D {' '.join(f'{d:g}' for d in sorted(ds))}")
    with open(os.path.join(HERE, "chain_finite_meetings.csv"), "w", newline="") as h:
        wr = csv.writer(h); wr.writerow(["solution", "variable", "degree", "rows", "meeting_D", "pair_rows_D"]); wr.writerows(out)
    return 0


SVG = os.path.join(HERE, "chain_finite.svg")
REPO_URL = "https://github.com/nmoinvaz/choptuik-large-d"


def chains(rows):
    """{(k, D string): [(m, Re, Im / omega)] in the order of m}"""
    out = defaultdict(list)
    for r in rows: out[(r["solution"], r["D"])].append((r["m"], r["Re"], r["Im"] / r["omega"]))
    return {key: sorted(v) for key, v in out.items()}


def plot():
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp")); sys.path.insert(0, HERE)
    import data_graphs as G
    import plot_period_all as PP
    rows = load(); ch = chains(rows)
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "The growing rates of one solution at several D", "Each dot is one rate of solution 5, plotted as its real part against its imaginary part in units of the echo frequency. A line joins the dots of one D. Black is D = infinity.")
    k5 = sorted([key for key in ch if key[0] == 5], key=lambda t: -(math.inf if t[1] == "inf" else float(t[1])))
    col = PP.ramp([float(i) for i in range(len(k5))])
    X, Y = G.axes(svg, 70, y + 8, 860, 300, (1.85, 3.95), (-0.03, 0.92), "real part of the rate L (the growth rate)", "imaginary part of L / echo frequency")
    for i, key in enumerate(k5):
        c = G.INK if key[1] == "inf" else col[float(i)]
        pts = ch[key]
        svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="1.4" stroke-opacity="0.6" points="' + " ".join(f"{X(a):.1f},{Y(b):.1f}" for _, a, b in pts) + '"/>')
        for m, a, b in pts:
            svg.add(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="6.5" fill="{c}" stroke="{G.SURFACE}" stroke-width="1.5"><title>solution 5, D {key[1]}, dot {m}: L = {a:.5f} + {b:.5f} omega i</title></circle>')
        svg.text(X(pts[0][1]) - 10, Y(pts[0][2]) - 10 - 0 * i, "D " + ("infinity" if key[1] == "inf" else f"{float(key[1]):g}"), size=11, fill=c, anchor="end") if False else None
    for i, key in enumerate(k5):
        c = G.INK if key[1] == "inf" else col[float(i)]
        lx, ly = 90 + 118 * i, y + 374
        svg.add(f'<circle cx="{lx}" cy="{ly - 4}" r="6" fill="{c}"/>'); svg.text(lx + 12, ly, "D " + ("infinity" if key[1] == "inf" else f"{float(key[1]):g}"), size=12, fill=G.INK)
    y2 = G.caption(svg, 16, y + 410, "The growing rates of solutions 2 to 5 at about one D", "Colored dots: D between 234 and 371 (D 371, 234, 334, 300 for solutions 2 to 5). Black dots: the same solutions at D = infinity.")
    sol = {2: "371.121", 3: "234.315", 4: "333.878", 5: "300.0"}
    cs = PP.ramp([2.0, 3.0, 4.0, 5.0])
    X2, Y2 = G.axes(svg, 70, y2 + 8, 860, 300, (1.85, 3.95), (-0.03, 0.92), "real part of the rate L (the growth rate)", "imaginary part of L / echo frequency")
    for k in sorted(sol):
        for D, c, r, op in (("inf", G.INK, 4.0, 0.9), (sol[k], cs[float(k)], 6.5, 1.0)):
            pts = ch[(k, D)]
            svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="1.4" stroke-opacity="0.5" points="' + " ".join(f"{X2(a):.1f},{Y2(b):.1f}" for _, a, b in pts) + '"/>')
            for m, a, b in pts:
                svg.add(f'<circle cx="{X2(a):.1f}" cy="{Y2(b):.1f}" r="{r}" fill="{c}" stroke="{G.SURFACE}" stroke-width="1.5"><title>solution {k}, D {D}, dot {m}: L = {a:.5f} + {b:.5f} omega i</title></circle>')
        lx, ly = 90 + 150 * (k - 2), y2 + 374
        svg.add(f'<circle cx="{lx}" cy="{ly - 4}" r="6" fill="{cs[float(k)]}"/>'); svg.text(lx + 12, ly, f"solution {k}", size=12, fill=G.INK)
    y3 = G.caption(svg, 16, y2 + 410, "How far each rate is from its D = infinity value, times n = D - 2", "Circles: solution 3. Squares: solution 5. One color per dot, counted from the real rate (dot 0). A flat line is a rate that moves as 1/n.")
    X3, Y3 = G.axes(svg, 70, y3 + 8, 860, 300, (40, 3500, "log"), (0, 140), "number of dimensions D", "n times the distance of the rate from D = infinity", xfmt=lambda v: f"{v:g}")
    dcol = [G.SERIES[i] for i in range(5)]
    for k, shape in ((3, "circle"), (5, "square")):
        for m in range(k):
            pts = []
            for r in rows:
                if r["solution"] == k and r["m"] == m and r["D"] != "inf":
                    inf = [q for q in rows if q["solution"] == k and q["m"] == m and q["D"] == "inf"][0]
                    pts.append((float(r["D"]), r["n"] * math.hypot(r["Re"] - inf["Re"], r["Im"] - inf["Im"]), r["D"]))
            pts.sort()
            svg.add(f'<polyline fill="none" stroke="{dcol[m]}" stroke-width="1.4" stroke-opacity="0.55" points="' + " ".join(f"{X3(a):.1f},{Y3(b):.1f}" for a, b, _ in pts) + '"/>')
            for a, b, D in pts: G.marker(svg, shape, X3(a), Y3(b), dcol[m], f"solution {k}, dot {m}, D {D}: n |L - L_inf| = {b:.3f}")
    for m in range(5):
        lx, ly = 90 + 120 * m, y3 + 374
        svg.add(f'<circle cx="{lx}" cy="{ly - 4}" r="6" fill="{dcol[m]}"/>'); svg.text(lx + 12, ly, f"dot {m}", size=12, fill=G.INK)
    h = G.footnote(svg, ["chain_finite.py, chain_finite_rates.csv (mode_finite.csv rates, folded by the mirror)"], None, [], y3 + 410, REPO_URL)
    open(SVG, "w").write(svg.finish(h)); print("wrote", SVG)
    for key in k5: print("solution 5 D", key[1], " ".join(f"({a:.4f}, {b:.4f})" for _, a, b in ch[key]))


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else ""
    sys.path.insert(0, os.path.join(HERE, "..", "proof"))
    if cmd == "compare":
        compare(os.path.join(HERE, "chain_finite_compare.csv") if not MUT else None); sys.exit(0)
    if cmd == "plot":
        plot(); sys.exit(0)
    if cmd == "show":
        sys.exit(show(ARGS[1]))
    if cmd == "pairs":
        sys.exit(pairs(ARGS[1]))
    if cmd == "meetings":
        sys.exit(meetings())
    if cmd == "scorenew":
        sys.exit(scorenew(ARGS[1], ARGS[2]))
    if cmd == "forecast":
        forecast([(int(a.split(":")[0]), a.split(":")[1]) for a in ARGS[1:]]); sys.exit(0)
    if cmd == "powers":
        write_powers(); sys.exit(0)
    if cmd == "check":
        sys.exit(check())
    if cmd == "plant":
        sys.exit(plant(ROUND1) or plant(ROUND2))
    if cmd == "compare2":
        compare(os.path.join(HERE, "chain_finite_compare2.csv") if not MUT else None, None, ROUND2); sys.exit(0)
    if cmd == "table":
        sys.exit(table(ARGS[1]))
    print(__doc__)
    sys.exit(2)
