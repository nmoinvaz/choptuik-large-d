#!/usr/bin/env python3
"""Why do seven direct rows of delta_all.csv at D 250-259.9 misfit the large-D series? (#1218)

    python3 delta_rows.py ident   [--raw DIR] [--mutate digit]
    python3 delta_rows.py base
    python3 delta_rows.py plants  --seeds 1-20 --out DIR [--procs 5]
    python3 delta_rows.py fits    --out DIR
    python3 delta_rows.py records --raw DIR [--out FILE]
    python3 delta_rows.py pair    [--mutate d]

The rules are fixed in criteria.md of raw I1218-dh370 before the first fit. The fit is delta_end.py's: weighted least
squares of a Chebyshev series in e = 1/(D - 2) at 384 bits, here with the D of a row read either as the float64 of the CSV
string (reading F, what #1205 did) or as the exact decimal string (reading S, the D_str the solve ran at). A row is tested
against the fit that leaves it out: z_loo = r / sqrt(1 - h) with the weighted residual r and leverage h of the fit with it,
or, against the base fit of the rows D >= 267, the prediction z (y - P(D)) / sqrt(err^2 + t^T N^-1 t).
"""
import argparse
import csv
import itertools
import json
import multiprocessing as mpr
import os
import statistics
import sys

import numpy as np
from flint import arb, arb_mat, ctx
from scipy.stats import chi2 as chi2_dist

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import delta_end as de  # noqa: E402

PREC = de.PREC
KS = tuple(range(11, 20))            # the band in which #1205's 30-row set was accepted
KTOP = KS[-1]
NPASS = 5                            # accepted at this many of the 9 degrees: the set passes
QUANT, RMAX = de.QUANT, de.RMAX
LEAF = 1e-20                         # 1 - h below this: the row is fixed by itself, score 0
DBASE = 267.0                        # the base fit: rows D >= DBASE
DLO, DHI = 250.0, 50000.0            # the Chebyshev interval, from the rows' range
SEVEN = (250.0, 253.06821491606533, 255.05502977642467, 256.5686101485725, 258.06797467813294, 259.0,
         259.89943950473935)
SHIFT_ROW, NOISY_ROW = 263.0, 4628.0  # planted defects (criteria.md sections 4 and 6)
SHIFT30 = 30.0                      # P4 shift of one row below DBASE, in err
PLANT_K = 14
MAXROUNDS = 12


def load_rows(reading, mutate=None):
    """the 37 direct rows sorted by D: dict(Ds, D (arb), y (arb), err, M, src); reading 'F' or 'S'"""
    ctx.prec = PREC
    rows = []
    for r in de.table_rows():
        if r["kind"] != "direct":
            continue
        rows.append(dict(Ds=r["D"], Ys=r["Delta"], err=float(r["err"]), M=r["M"], src=r["source"]))
    rows.sort(key=lambda x: float(x["Ds"]))
    for x in rows:
        if mutate == "digit" and float(x["Ds"]) == 263.0:
            x["Ds"] = "263.0000000000001"
        x["D"] = arb(float(x["Ds"])) if reading == "F" else arb(x["Ds"]).mid()
        x["y"] = arb(x["Ys"]).mid()
    return rows


def eps_interval():
    ctx.prec = PREC
    lo, hi = 1 / (arb(DHI) - 2), 1 / (arb(DLO) - 2)
    return lo, hi, 2 / (hi - lo), -(hi + lo) / (hi - lo)


def cheb(D, K=KTOP):
    """T_0..T_K at the Chebyshev variable of the row's D (arb list)"""
    lo, hi, al, be = eps_interval()
    x = al / (D - 2) + be
    T = [arb(1), x]
    for _ in range(K - 1):
        T.append(2 * x * T[-1] - T[-2])
    return T[:K + 1]


def prepare(rows):
    """per row: the weighted Chebyshev vector and the weighted value, as lists of arb"""
    ctx.prec = PREC
    for x in rows:
        s = arb(x["err"])
        x["w"] = [t / s for t in cheb(x["D"])]
        x["yw"] = x["y"] / s
    return rows


class Fit:
    """weighted least squares of the active rows at degree K"""

    def __init__(self, rows, active, K):
        ctx.prec = PREC
        self.K, self.active, self.n = K, list(active), len(active)
        self.dof = self.n - K - 1
        W = arb_mat([rows[i]["w"][:K + 1] for i in self.active])
        yv = arb_mat([[rows[i]["yw"]] for i in self.active])
        self.W = W
        N = (W.transpose() * W).mid()
        self.Ni = N.inv().mid()
        self.c = (self.Ni * (W.transpose() * yv)).mid()
        r = (W * self.c - yv).mid()
        self.r = [r[j, 0] for j in range(self.n)]
        self.rf = [float(v) for v in self.r]
        self.chi2 = float(sum((v * v for v in self.r), arb(0)))
        WN = (W * self.Ni).mid()
        self.h = [sum((WN[j, k] * W[j, k] for k in range(K + 1)), arb(0)) for j in range(self.n)]
        self.omh = [float(1 - v) for v in self.h]
        self.acc = (self.dof > 0 and self.chi2 <= chi2_dist.ppf(QUANT, self.dof)
                    and max(abs(v) for v in self.rf) <= RMAX)

    def z_loo(self):
        """z_loo of the active rows, 0 where 1 - h < LEAF"""
        out = []
        for v, o in zip(self.rf, self.omh):
            out.append(0.0 if o < LEAF else v / o ** 0.5)
        return out

    def value(self, D):
        """P(D) and its variance t^T N^-1 t, at the fit's degree"""
        ctx.prec = PREC
        t = arb_mat([[v] for v in cheb(D, self.K)])
        p = (self.c.transpose() * t)[0, 0]
        v = (t.transpose() * self.Ni * t)[0, 0]
        return p, v


def fits_all(rows, active, Ks=KS):
    return {K: Fit(rows, active, K) for K in Ks if len(active) - K - 1 > 0}


def passes(fs):
    return sum(f.acc for f in fs.values()) >= NPASS


def deletion(rows, maxrounds=MAXROUNDS):
    """rounds of: score every active row by the median over K of |z_loo|, stop when the set passes, else remove the
    highest. Returns dict(passed, removed=[(D string, score, accepted at the round)], final=chi2/dof per K)"""
    active = list(range(len(rows)))
    removed = []
    for rnd in range(maxrounds + 1):
        fs = fits_all(rows, active)
        nacc = sum(f.acc for f in fs.values())
        if nacc >= NPASS:
            return dict(passed=True, removed=removed, nacc=nacc,
                        final={K: f.chi2 / f.dof for K, f in fs.items()})
        if rnd == maxrounds:
            break
        zs = np.array([np.abs(f.z_loo()) for f in fs.values()])
        score = np.median(zs, axis=0)
        j = int(np.argmax(score))
        removed.append((rows[active[j]]["Ds"], float(score[j]), nacc))
        del active[j]
    return dict(passed=False, removed=removed, nacc=nacc, final={K: f.chi2 / f.dof for K, f in fs.items()})


def base_fit(rows, K=None):
    """fits of the rows D >= DBASE; returns (active indices, fits)"""
    active = [i for i, x in enumerate(rows) if float(x["Ds"]) >= DBASE]
    return active, fits_all(rows, active, KS if K is None else (K,))


def predict(rows, active, fs, i):
    """the base fits' prediction of row i: per accepted K, (z, f, shift, sd of the shift, P) with the row's D as read"""
    out = {}
    x = rows[i]
    for K, f in fs.items():
        if not f.acc:
            continue
        p, v = f.value(x["D"])
        d = x["y"] - p
        sd = (arb(x["err"]) ** 2 + v) ** 0.5
        out[K] = dict(z=float(d / sd), f=float(abs(d) / x["err"]), shift=float(d), sd=float(sd), sd_pred=float(v ** 0.5),
                      P=p)
    return out


def med(v):
    return statistics.median(v) if v else float("nan")


UNRES = 1.1e-3                       # median 1 - h below this: the leave-one-out sd is 30 err or more


def below(rows):
    return [i for i, x in enumerate(rows) if float(x["Ds"]) < DBASE]


def verdict_table(rowsF, rowsS):
    """step 1d: per row below DBASE, the leave-one-out z, deviation f and signed offset (err units) of the 37-row fit in
    readings F and S, the clean fit's predicted abscissa offset, and the verdict (criteria.md section 7)"""
    n = len(rowsS)
    fsF, fsS = fits_all(rowsF, range(n)), fits_all(rowsS, range(n))
    fsC = fits_all(rowsS, [i for i, x in enumerate(rowsS) if float(x["Ds"]) not in SEVEN])
    namedF = named(deletion(rowsF))
    out = {}
    for i in below(rowsS):
        e = rowsS[i]["err"]
        st = {}
        for tag, fs in (("F", fsF), ("S", fsS)):
            zl = [f.z_loo()[i] for f in fs.values()]
            om = [f.omh[i] for f in fs.values()]
            ok = [o >= LEAF for o in om]
            st[tag] = dict(z=med([abs(z) for z in zl]), omh=med(om),
                           f=med([abs(z) / o ** 0.5 for z, o, k in zip(zl, om, ok) if k]),
                           obs=med([-f.rf[i] / o for f, o, k in zip(fs.values(), om, ok) if k]),
                           sd=med([1 / o ** 0.5 for o, k in zip(om, ok) if k]))
        ctx.prec = PREC
        pred = med([float((f.value(rowsS[i]["D"])[0] - f.value(rowsF[i]["D"])[0]) / e) for f in fsC.values()])
        if st["S"]["omh"] < UNRES:
            v = "unresolved"
        elif st["S"]["z"] > 4:
            v = "understated"
        elif float(rowsS[i]["Ds"]) in namedF:
            v = "abscissa"
        else:
            v = "consistent"
        out[rowsS[i]["Ds"]] = dict(F=st["F"], S=st["S"], pred_F=pred, verdict=v, sep=abs(pred) / st["S"]["sd"])
    return out


def unresolved_rows(res):
    """rows whose verdict is unresolved in every seed"""
    return {float(Ds) for Ds in res[0]["P5null"] if all(r["P5null"][Ds]["verdict"] == "unresolved" for r in res)}


def parse_seeds(s):
    a, _, b = s.partition("-")
    return list(range(int(a), int(b or a) + 1))


def named(res):
    return {float(d) for d, _, _ in res["removed"]}


# --- ident ---------------------------------------------------------------------------------------------------------


def cmd_ident(args):
    import numpy as np  # noqa: F811  the state files
    de.check_blob()
    rows = load_rows("S", mutate=args.mutate)
    bad = 0
    print(f"{'D string':>22} {'float(D) - D_str':>18}  CSV=state=record  Delta  err")
    for x in rows:
        D = float(x["Ds"])
        if not (250.0 <= D <= 267.0):
            continue
        rec_path = state_meta = None
        for p in recpaths(args.raw, x["src"]):
            rec_path = p
        rec = json.loads(open(rec_path).readline()) if rec_path else None
        meta = state_meta_of(args.raw, x["src"], rec) if rec else None
        dstr_state = meta["D_str"] if meta else None
        ok_D = dstr_state == x["Ds"] and rec and rec["D_str"] in (x["Ds"], x["Ds"].rstrip("0"), x["Ds"])
        ok_y = rec and rec["Delta"][:40] == x["Ys"][:40]
        ok_e = rec and float(f"{rec['err_sum']:.1e}") == x["err"]
        diff = float(arb(float(x["Ds"])) - arb(x["Ds"]).mid()) if dstr_state else float("nan")
        print(f"{x['Ds']:>22} {diff:18.3e}  {'ok' if ok_D else 'MISMATCH'}  {'ok' if ok_y else 'MISMATCH'}  "
              f"{'ok' if ok_e else 'MISMATCH'}   {x['src'].split(':')[0]}")
        bad += not (ok_D and ok_y and ok_e)
    print(f"mismatches {bad}")
    return 1 if bad else 0


def recpaths(raw, src):
    p = os.path.join(raw, src.split(":")[0])
    return [p] if os.path.exists(p) else []


def state_meta_of(raw, src, rec):
    """meta of the state file named by the record, searched in the record's folder and its siblings"""
    import numpy as np  # noqa: F811
    base = os.path.dirname(os.path.join(raw, src.split(":")[0]))
    name = rec["state"]
    top = os.path.dirname(base) if os.path.basename(base) == "record" else base
    for root in (base, top, os.path.dirname(top)):
        for dirpath, _, files in os.walk(root):
            if name in files:
                z = np.load(os.path.join(dirpath, name), allow_pickle=True)
                return json.loads(str(z["meta"]))
    return None


# --- base ----------------------------------------------------------------------------------------------------------


def cmd_base(args):
    de.check_blob()
    rows = prepare(load_rows("S"))
    active, fs = base_fit(rows)
    print(f"base fit: {len(active)} rows D >= {DBASE:g}")
    for K, f in fs.items():
        print(f"  K {K}: chi2/dof {f.chi2 / f.dof:8.3f} (dof {f.dof}) max|r| {max(abs(v) for v in f.rf):6.2f} "
              f"{'accepted' if f.acc else 'rejected'}")
    n = sum(f.acc for f in fs.values())
    print(f"accepted at {n} of {len(KS)} degrees: {'PASS' if n >= NPASS else 'FAIL'}")
    return 0 if n >= NPASS else 1


# --- plants --------------------------------------------------------------------------------------------------------

_ROWS = {}


def _init():
    _ROWS["F"] = prepare(load_rows("F"))
    _ROWS["S"] = prepare(load_rows("S"))
    rows = _ROWS["S"]
    active, fs = base_fit(rows, PLANT_K)
    _ROWS["fit"] = fs[PLANT_K]
    # polynomial truth at the decimal and at the float64 abscissae of every row
    ctx.prec = PREC
    _ROWS["truth"] = {r: [_ROWS["fit"].value(x["D"])[0] for x in _ROWS[r]] for r in ("F", "S")}


def planted(rows_r, seed, kind, reading_rows, mutate_digit=False):
    """reading_rows: the rows as read (F or S); y generated at the decimal D from the base polynomial"""
    ctx.prec = PREC
    rng = np.random.RandomState(seed)
    z = rng.standard_normal(len(reading_rows))
    truth = _ROWS["truth"]["S"]
    out = []
    for i, x in enumerate(reading_rows):
        err = x["err"]
        shift = 0.0
        scale = 1.0
        D = float(x["Ds"])
        if kind == "P1" and D == SHIFT_ROW:
            shift = 30.0
        if kind == "P1" and D == NOISY_ROW:
            scale = 100.0
        if kind == "M1" and D == SHIFT_ROW:
            shift = 0.3
        y = truth[i] + arb(err) * arb(shift + scale * float(z[i]))
        out.append(y)
    return out


def with_y(rows, ys):
    ctx.prec = PREC
    new = []
    for x, y in zip(rows, ys):
        d = dict(x)
        d["y"] = y
        d["yw"] = y / arb(x["err"])
        new.append(d)
    return new


def one_seed(a):
    seed = a
    ctx.prec = PREC
    S, F = _ROWS["S"], _ROWS["F"]
    out = dict(seed=seed)
    for kind in ("P1", "P2", "M1"):
        ys = planted(S, seed, kind, S)
        out[kind] = sorted(named(deletion(with_y(S, ys))))
    ys = planted(S, seed, "P2", S)
    out["P3F"] = sorted(named(deletion(with_y(F, ys))))
    out["P3S"] = sorted(named(deletion(with_y(S, ys))))
    # M2: raise the 13th decimal of D 300's string; y stays the value at 300.0
    Sm = []
    for x in S:
        d = dict(x)
        if float(d["Ds"]) == 300.0:
            d["Ds"] = "300.0000000000001"
            d["D"] = arb(d["Ds"]).mid()
            d["w"] = [t / arb(d["err"]) for t in cheb(d["D"])]
        Sm.append(d)
    out["M2"] = sorted(named(deletion(with_y(Sm, ys))))
    # P4: the base fit's prediction of each row below DBASE, null and with its y raised by SHIFT30 err
    rows = prepare(with_y(S, ys))
    active, fs = base_fit(rows)
    p4 = {}
    for i in below(rows):
        pr = predict(rows, active, fs, i)
        e = rows[i]["err"]
        p4[rows[i]["Ds"]] = dict(z0=med([q["z"] for q in pr.values()]),
                                 z1=med([(q["shift"] + SHIFT30 * e) / q["sd"] for q in pr.values()]),
                                 sd_err=med([q["sd"] / e for q in pr.values()]))
    out["P4"] = p4
    # P5: the verdict table on P2's data (null), P3's data (abscissa: read F and S) and P1's data (shift)
    out["P5null"] = vt_small(verdict_table(prepare(with_y(S, ys)), prepare(with_y(S, ys))))
    out["P5abs"] = vt_small(verdict_table(prepare(with_y(F, ys)), prepare(with_y(S, ys))))
    ys1 = planted(S, seed, "P1", S)
    out["P5shift"] = vt_small(verdict_table(prepare(with_y(S, ys1)), prepare(with_y(S, ys1))))
    return out


def vt_small(t):
    return {Ds: dict(verdict=v["verdict"], obs_S=v["S"]["obs"], sd_S=v["S"]["sd"])
            for Ds, v in t.items()}


def cmd_plants(args):
    de.check_blob()
    os.makedirs(args.out, exist_ok=True)
    seeds = parse_seeds(args.seeds)
    with mpr.get_context("spawn").Pool(args.procs, initializer=_init) as pool:
        res = pool.map(one_seed, seeds)
    _init()
    F, S = _ROWS["F"], _ROWS["S"]
    err = {float(x["Ds"]): x["err"] for x in S}
    ratio = {}
    for i, x in enumerate(S):
        ratio[float(x["Ds"])] = abs(float(_ROWS["truth"]["S"][i] - _ROWS["truth"]["F"][i])) / x["err"]
    must = {d for d, v in ratio.items() if v >= 8}
    none = {d for d, v in ratio.items() if v < 2}
    n = len(res)
    p1 = sum(r["P1"] == [SHIFT_ROW, NOISY_ROW] for r in res)
    p2 = sum(r["P2"] == [] for r in res)
    p3f_must = sum(must <= set(r["P3F"]) for r in res)
    p3f_none = sum(bool(set(r["P3F"]) & none) for r in res)
    p3s = sum(r["P3S"] == [] for r in res)
    m1 = sum(bool(set(r["M1"]) & {SHIFT_ROW, NOISY_ROW}) for r in res)
    m2 = sum(any(abs(d - 300.0) < 1e-9 for d in r["M2"]) for r in res)
    print(f"abscissa rows with |P(D_dec) - P(D_float)| / err >= 8: {sorted(must)}")
    print(f"rows with that ratio < 2: {len(none)} of {len(S)}; the ratio of the seven: "
          + ", ".join(f"{d:g}:{ratio[d]:.3g}" for d in SEVEN))
    rules = [(f"P1 shift 30 + noise x100: removes exactly {{{SHIFT_ROW:g}, {NOISY_ROW:g}}}", p1, n - 2, ">="),
             ("P2 null: removes nothing", p2, n - 2, ">="),
             ("P3 reading F names every row of the abscissa set", p3f_must, n - 2, ">="),
             ("P3 reading F names a row with ratio < 2 (seeds)", p3f_none, 2, "<="),
             ("P3 reading S removes nothing", p3s, n - 2, ">="),
             ("M1 shift 0.3, noise x1: either row removed (seeds)", m1, 2, "<="),
             ("M2 digit: names D 300", m2, n - 2, ">=")]
    # P4: null calibration of the base-fit prediction; its resolution is reported
    for Ds in res[0]["P4"]:
        sd_err = med([r["P4"][Ds]["sd_err"] for r in res])
        null_ok = sum(abs(r["P4"][Ds]["z0"]) <= 4 for r in res)
        rules.append((f"P4 null D {Ds}: |median z| <= 4 (sd of the prediction {sd_err:.3g} err)", null_ok, n - 2, ">="))
    # P5: the verdict table
    res_below = list(res[0]["P5null"])
    for Ds in res_below:
        resolved = float(Ds) not in unresolved_rows(res)
        if not resolved:
            print(f"  P5 D {Ds}: unresolved in S (median 1 - h < {UNRES:g}), not tested")
            continue
        ratio_d = ratio[float(Ds)]
        c0 = sum(r["P5null"][Ds]["verdict"] == "consistent" for r in res)
        rules.append((f"P5 null D {Ds}: verdict consistent", c0, n - 2, ">="))
        if ratio_d >= 8:
            c1 = sum(r["P5abs"][Ds]["verdict"] == "abscissa" for r in res)
            rules.append((f"P5 abscissa D {Ds} (ratio {ratio_d:.3g}): abscissa", c1, n - 2, ">="))
        elif ratio_d < 2:
            c1 = sum(r["P5abs"][Ds]["verdict"] == "consistent" for r in res)
            rules.append((f"P5 abscissa D {Ds} (ratio {ratio_d:.3g}): consistent", c1, n - 2, ">="))
    sd263 = med([r["P5shift"]["263.0"]["sd_S"] for r in res])
    c2 = sum(r["P5shift"]["263.0"]["verdict"] == "understated"
             and abs(r["P5shift"]["263.0"]["obs_S"] - SHIFT30) <= 4 * r["P5shift"]["263.0"]["sd_S"] for r in res)
    rules.append((f"P5 shift D 263 +{SHIFT30:g} err (sd {sd263:.3g} err): understated, offset within 4 sd", c2, n - 2, ">="))
    ok = True
    for text, v, lim, op in rules:
        good = v >= lim if op == ">=" else v <= lim
        ok &= good
        print(f"  {'PASS' if good else 'FAIL'}  {text}: {v} of {n} (need {op} {lim})")
    json.dump(dict(results=res, must=sorted(must), none=sorted(none), ratio={str(k): v for k, v in ratio.items()}),
              open(os.path.join(args.out, f"plants_{args.seeds}.json"), "w"), indent=1)
    print("planted check:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


# --- fits ----------------------------------------------------------------------------------------------------------


def cmd_fits(args):
    de.check_blob()
    os.makedirs(args.out, exist_ok=True)
    out = {}
    for reading in ("F", "S"):
        rows = prepare(load_rows(reading))
        res = {}
        # 1a deletion rounds on the 37 rows
        d = deletion(rows)
        res["deletion"] = d
        print(f"\n=== reading {reading} ===")
        print(f"1a deletion rounds: {'passes' if d['passed'] else 'DOES NOT PASS'} after removing {len(d['removed'])} rows"
              f" (accepted at {d['nacc']} of {len(KS)} degrees)")
        for k, (Ds, sc, nacc) in enumerate(d["removed"], 1):
            print(f"   round {k}: remove D {Ds:>20}  score {sc:11.4g}  (accepted at {nacc} before)")
        print("   final chi2/dof per K: " + " ".join(f"{K}:{v:.3g}" for K, v in d["final"].items()))
        # 1b all subsets of the seven
        idx7 = [i for i, x in enumerate(rows) if float(x["Ds"]) in SEVEN]
        assert len(idx7) == 7
        sub = []
        for mask in range(128):
            gone = [idx7[b] for b in range(7) if mask >> b & 1]
            active = [i for i in range(len(rows)) if i not in gone]
            fs = fits_all(rows, active)
            nacc = sum(f.acc for f in fs.values())
            sub.append(dict(removed=sorted(float(rows[i]["Ds"]) for i in gone), nacc=nacc,
                            chi2dof_min=min(f.chi2 / f.dof for f in fs.values())))
        res["subsets"] = sub
        okset = [s for s in sub if s["nacc"] >= NPASS]
        minimal = [s for s in okset if not any(set(t["removed"]) < set(s["removed"]) for t in okset)]
        print(f"1b subsets of the seven left out: {len(okset)} of 128 pass; minimal removed sets:")
        for s in sorted(minimal, key=lambda s: (len(s["removed"]), s["removed"])):
            print(f"   {len(s['removed'])} rows {[f'{d:g}' for d in s['removed']]}  accepted {s['nacc']}/{len(KS)}")
        print(f"   none removed: accepted {sub[0]['nacc']}/{len(KS)}, min chi2/dof {sub[0]['chi2dof_min']:.4g}")
        keep250 = [s for s in okset if SEVEN[0] not in s["removed"]]
        print(f"   passing subsets that keep D 250: {len(keep250)} of {len(okset)}")
        # 1c base fit predictions
        active, fs = base_fit(rows)
        print(f"1c base fit (D >= {DBASE:g}, {len(active)} rows): accepted at {sum(f.acc for f in fs.values())} of {len(KS)}")
        pr = {}
        for i in below(rows):
            p = predict(rows, active, fs, i)
            pr[rows[i]["Ds"]] = {K: {k: v for k, v in q.items() if k != "P"} for K, q in p.items()}
            zs = [q["z"] for q in p.values()]
            fsv = [q["f"] for q in p.values()]
            sh = [q["shift"] for q in p.values()]
            sd = [q["sd"] for q in p.values()]
            sp = [q["sd_pred"] for q in p.values()]
            print(f"   D {rows[i]['Ds']:>20} err {rows[i]['err']:.2e}  z {med(zs):11.4g}  f {med(fsv):11.4g}  "
                  f"shift {med(sh):+.3e} sd {med(sd):.2e} (sd of P {med(sp):.2e})")
        res["predict"] = pr
        out[reading] = res
    # 1d verdict table (criteria.md section 7)
    vt = verdict_table(prepare(load_rows("F")), prepare(load_rows("S")))
    out["verdict"] = vt
    print("\n=== 1d verdicts: leave-one-out of the 37-row fit, K 11..19 medians (offsets in err of the row) ===")
    print(f"{'D':>20} {'zF':>10} {'zS':>10} {'fS':>9} {'obsS':>11} {'sdS':>9} {'predF':>11} {'sep':>9} {'1-h':>9}  verdict")
    for Ds, v in vt.items():
        print(f"{Ds:>20} {v['F']['z']:10.4g} {v['S']['z']:10.4g} {v['S']['f']:9.3g} {v['S']['obs']:+11.4g} "
              f"{v['S']['sd']:9.3g} {v['pred_F']:+11.4g} {v['sep']:9.3g} {v['S']['omh']:9.2e}  {v['verdict']}")
    json.dump(out, open(os.path.join(args.out, "fits.json"), "w"), indent=1, default=lambda o: o.item())
    return 0


# --- records -------------------------------------------------------------------------------------------------------

ROWS11 = {
    250.0: "I1098-mac-a/ladder_records/D250",
    253.06821491606533: "I1177-win2/pilot253/D253.06821491606533/record",
    255.05502977642467: "I1177-win2/pilot_records/D255.05502977642467/record",
    256.5686101485725: "I1177-win2/check256_records/D256.5686101485725/record",
    258.06797467813294: "I1177-win2/pilot_records/D258.06797467813294/record",
    259.0: "I1177-win2/rerun/D259.0/record",
    259.89943950473935: "I1177-win2/pilot_records/D259.89943950473935/record",
    259.903: "I1177-win2/rerun/D259.903/record",
    263.0: "I1087-mm5/D263",
    265.08: "I1087-mm5/D265.08",
    267.0: "I1087-mm5/D267",
}


def cmd_records(args):
    cols = ["D", "M", "kfreeze", "kstar", "changes_beyond_kstar", "err_resid", "err_tail", "err_xcheck_M", "err_sum",
            "F_final", "ks", "taylor_steps", "state_blob"]
    table = []
    for D, path in ROWS11.items():
        rec = json.loads(open(os.path.join(args.raw, path, "direct_s.jsonl")).readline())
        row = {c: rec.get(c) for c in cols if c != "D"}
        row["D"] = rec["D_str"]
        row["origin"] = rec["note"][:150]
        table.append(row)
    for r in table:
        print(f"D {r['D']:>20} M {r['M']} kf {r['kfreeze']} k* {r['kstar']} beyond {r['changes_beyond_kstar']:+.3e} "
              f"resid {r['err_resid']:.2e} tail {r['err_tail']:.2e} xM {r['err_xcheck_M']} sum {r['err_sum']:.2e} "
              f"F {r['F_final']:.2e} ks {r['ks']} steps {r['taylor_steps']}")
    if args.out:
        json.dump(table, open(args.out, "w"), indent=1)
    return 0


# --- pair ----------------------------------------------------------------------------------------------------------


def cmd_pair(args):
    de.check_blob()
    passed = {}
    for reading in ("F", "S"):
        rows = prepare(load_rows(reading))
        active, fs = base_fit(rows)
        i1 = next(i for i, x in enumerate(rows) if float(x["Ds"]) == SEVEN[-1])
        i2 = next(i for i, x in enumerate(rows) if float(x["Ds"]) == 259.903)
        if args.mutate == "d":
            rows[i2]["D"] = arb("259.9031")
            rows[i2]["w"] = [t / arb(rows[i2]["err"]) for t in cheb(rows[i2]["D"])]
        zs = []
        for K, f in fs.items():
            if not f.acc:
                continue
            ctx.prec = PREC
            t1 = arb_mat([[v] for v in cheb(rows[i1]["D"], K)])
            t2 = arb_mat([[v] for v in cheb(rows[i2]["D"], K)])
            dt = t2 - t1
            dP = (f.c.transpose() * dt)[0, 0]
            v = (dt.transpose() * f.Ni * dt)[0, 0]
            obs = rows[i2]["y"] - rows[i1]["y"]
            sd = (arb(rows[i1]["err"]) ** 2 + arb(rows[i2]["err"]) ** 2 + v) ** 0.5
            zs.append(float((obs - dP) / sd))
            last = (float(obs - dP), float(sd))
        print(f"reading {reading}: z_pair over K {[f'{z:.3g}' for z in zs]}  median {med(zs):.4g}  "
              f"(offset {last[0]:+.3e}, sd {last[1]:.2e}, last K)  -> {'PASS' if abs(med(zs)) <= 4 else 'FAIL'}")
        passed[reading] = abs(med(zs)) <= 4
    ok = passed["S"] and not passed["F"]
    print(f"the pair meets the fit read at its decimal and not read at float64: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("ident")
    p.add_argument("--raw", required=True)
    p.add_argument("--mutate", choices=["digit"])
    p = sub.add_parser("base")
    p = sub.add_parser("plants")
    p.add_argument("--seeds", default="1-20")
    p.add_argument("--out", required=True)
    p.add_argument("--procs", type=int, default=5)
    p = sub.add_parser("fits")
    p.add_argument("--out", required=True)
    p = sub.add_parser("records")
    p.add_argument("--raw", required=True)
    p.add_argument("--out")
    p = sub.add_parser("pair")
    p.add_argument("--mutate", choices=["d"])
    args = ap.parse_args(argv)
    return globals()["cmd_" + args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
