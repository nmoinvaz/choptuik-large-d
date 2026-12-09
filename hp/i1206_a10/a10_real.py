#!/usr/bin/env python3
"""#1206 Amendment 10, step 3: the real fits of the forms that passed the plants.

For each form and K 48 / K 56: the fit on all 1411 rows (and the ladder's Delta_inf row for Pinf), the held-out fit (rows of role fit) with
the z of H_t and H_d, the leave-one-out over the 118 full solves, and the scores of the low-D solves (D 3.020 to 3.030; 3.026 as an extra).
    python3 a10_real.py --forms P,Pinf,R2 [--procs 6] [--out DIR] [--commit ba27c49e1] [--loo-bits 256]
    python3 a10_real.py --repro36a      A8's leave-one-out of the seven (loo_a8.out) from this code, at 36a689988
"""
import csv
import json
import math
import os
import sys
import time
import multiprocessing as mp

import numpy as np
from flint import arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import a10lib as L  # noqa: E402
from a10lib import R  # noqa: E402

TILTED = os.path.join(HERE, "..", "step1", "tilted_points_a7.csv")
RAWPUSH = os.path.expanduser("~/Source/choptuik-large-d-raw")
OLD_SEVEN = (100.0, 150.0, 179.5, 180.0, 187.5, 196.0, 206.0)
KS = (48, 56)
# the low-D solves: D string, M, value, sigma, source (sigma = the tilted rows' model3x, extrapolated; see readings.md)
LOW = [
    ("3.020", 320, "2.2033045297805868301101566011986256436893855864769", 5.881883e-08, "I1153-dh610/march mqfr"),
    ("3.022", 320, "2.2271229748996523928665081334458762061541536609460", 3.731153e-08, "I1153-dh610/march mq"),
    ("3.024", 320, "2.2499424415683923887393203113219893082018870308107", 2.366844e-08, "I1153-dh610/march mqr"),
    ("3.026", 320, "2.2718554641530189243506213171582748181044482198336", 1.501400e-08, "I1153-dh610/march mq (extra)"),
    ("3.028", 384, "2.2929411616664630018837680361958409980162500460049", 9.524078e-09, "I1153-macm3/rn rn384, sigma of the M 320 row"),
    ("3.030", 320, "2.3132677466802840158901721211689694477871114269052", None, "I1153-dh610/pilot p5y (not in tilted_points_a7.csv)"),
]
# D ranges of the residual table, half-open [lo, hi); the last extra range is the one mm5 (#1233) found A8 to miss
RANGES = [(3.02, 3.5), (3.5, 8.0), (8.0, 74.0), (74.0, 216.0), (216.0, float("inf")), (3.1, 3.5)]
A8_K56 = os.path.join(HERE, "..", "repro", "formula_cut_refit_ns-18.2_K56_a8_repro.json")
G = {}


def pair_cover(e48, e56, nrows=None):
    """per row: |K48 - data| <= 3 |K56 - K48| (both from the full fits; e = fit - data); a zero spread is a miss"""
    sp = np.abs(e56 - e48)
    return (np.abs(e48) <= 3 * sp) & (sp > 0)


def range_stats(r, rows, cover=None):
    """max and median of |r| (r = residual / sigma, one entry per table row; a D = inf row past the end is skipped) by D range, and the
    fraction of the rows that the K 56 - K 48 spread covers within 3x"""
    a = np.abs(np.asarray(r[:len(rows)], dtype=float))
    D = np.array([x.D for x in rows])
    out = []
    for lo, hi in RANGES:
        k = (D >= lo) & (D < hi)
        out.append(dict(lo=lo, hi=hi, n=int(k.sum()), max=float(a[k].max()) if k.any() else float("nan"),
                        median=float(np.median(a[k])) if k.any() else float("nan"), n_gt3=int((a[k] > 3).sum()),
                        cover_frac=float(np.asarray(cover)[:len(rows)][k].mean()) if cover is not None and k.any() else None))
    return out


def a8_reference(commit):
    """A8's published K 48 and K 56 (repro coefficients) against the rows of `commit`: residual / sigma by D range, no refit"""
    setup(commit)
    rows = G["rows"]
    e, r = {}, {}
    for K in KS:
        c = [arb(x) for x in json.load(open(A8_K56.replace("K56", f"K{K}")))["c"]]
        err = [L.poly_at(c, T[:K + 1], 256) - x.y for x, T in zip(rows, G["T"])]
        e[K] = np.array([float(x) for x in err])
        r[K] = np.array([float(x / arb(rw.sigma)) for x, rw in zip(err, rows)])
    cover = pair_cover(e[48], e[56])
    return dict(K48=range_stats(r[48], rows, cover), K56=range_stats(r[56], rows))


def model3x_sigma(Ds):
    """3 exp(a + b D), (a, b) least squares on ln(sigma / 3) of the eight model3x rows of the tilted CSV (as dh610's note on #1206)"""
    pts = [(float(r["D"]), float(r["sigma"])) for r in csv.DictReader(open(TILTED)) if r["sigma_kind"] == "model3x"][:8]
    assert len(pts) == 8
    x = np.array([p[0] for p in pts])
    yv = np.log(np.array([p[1] for p in pts]) / 3)
    b, a = np.polyfit(x, yv, 1)
    return [3 * math.exp(a + b * float(s)) for s in Ds], float(np.abs(np.exp(a + b * x) * 3 / np.array([p[1] for p in pts]) - 1).max())


def setup(commit):
    ctx.prec = 256
    rows = L.load(commit, TILTED)
    G["rows"] = rows
    G["T"] = L.tables(rows, 56, 256)
    G["loo"] = [i for i, r in enumerate(rows) if r.group == "direct" and 74 <= r.D <= 215 and r.D not in OLD_SEVEN]
    G["low_rows"] = L.extra_rows([s[0] for s in LOW])
    G["low_T"] = L.tables(G["low_rows"], 56, 256)
    sig, dev = model3x_sigma([s[0] for s in LOW])
    G["low_sigma"] = [s[3] if s[3] is not None else sig[i] for i, s in enumerate(LOW)]
    G["sigma_fit_dev"] = dev
    ctx.prec = 256
    G["dinf"] = arb(L.DINF)


def data(K, commit, form):
    rows = G["rows"]
    inf = (G["dinf"], L.SIGMA_INF) if form == "Pinf" else None
    return L.Data(rows, [r.y for r in rows], K, 256, inf=inf, Tpre=G["T"])


def qmin(model, K, m, bits=256):
    """min |Q| over x in [-1, 1] (1001 points) for R; 1 for a polynomial"""
    if m == 0:
        return 1.0, 0
    ctx.prec = bits
    nP = K - m + 1
    best, sc, prev = 1e300, 0, None
    for k in range(1001):
        x = arb(-1) + arb(k) / 500
        T = [arb(1), x]
        for _ in range(m - 1):
            T.append(2 * x * T[-1] - T[-2])
        Q = 1 + sum((model.theta[nP + j - 1] * T[j] for j in range(1, m + 1)), arb(0))
        v = float(Q)
        best = min(best, abs(v))
        if prev is not None and (v > 0) != (prev > 0):
            sc += 1
        prev = v
    return best, sc


def init(commit):
    os.nice(10)
    setup(commit)
    G["commit"], G["d"] = commit, {}


def getd(K, form):
    key = (K, form == "Pinf")
    if key not in G["d"]:
        G["d"][key] = data(K, G["commit"], form)
    return G["d"][key]


def do_full(form):
    """the fits on all rows, the held-out fits and the low-D scores, at K 48 and K 56"""
    rows = G["rows"]
    res = dict(form=form, commit=G["commit"], python_flint="0.9.0", FLINT="3.6.0")
    t0 = time.time()
    dinf_ref = arb(L.DINF)
    e = {}
    for K in KS:
        d = getd(K, form)
        allidx = list(range(d.n))
        f = L.Form(form, K)
        info = {}
        m = f.fit(d, allidx)
        err = [m.at(d.T[i]) - d.y[i] for i in allidx]                     # fit - data
        e[K] = np.array([float(x) for x in err])
        r = np.array([float(x / arb(d.sig[i])) for x, i in zip(err, allidx)])
        dinf = m.delta_inf()
        qm, sc = qmin(m, K, f.m)
        info.update(steps=m.info["steps"], rel=m.info["rel"], converged=bool(m.info["converged"]), rows=d.n, chi2_per_dof=float(np.sum(r ** 2) / (d.n - K - 1)),
                    max_abs_r_over_sigma=float(np.abs(r).max()), Delta_inf=dinf.str(25, radius=False), Delta_inf_minus_ladder=float(dinf - dinf_ref),
                    Qmin=qm, Q_sign_changes=sc, theta=[t.str(50, radius=False) for t in m.theta])
        info["_r"] = r
        # held-out fit: the rows of role fit only
        hidx = d.idx(("fit",))
        mh = f.fit(d, hidx)
        for role in ("Ht", "Hd"):
            idx = d.idx((role,))
            rr = np.array([float((mh.at(d.T[i]) - d.y[i]) / arb(d.sig[i])) for i in idx])
            v = mh.pred_var(d, idx)
            z = rr / np.sqrt(1 + v)
            k = int(np.abs(z).argmax())
            info[role] = dict(D=[rows[i].Ds for i in idx], r_over_sigma=rr.tolist(), v=v.tolist(), z=z.tolist(), max_abs_z=float(np.abs(z).max()),
                              at_D=rows[idx[k]].Ds, converged=bool(mh.info["converged"]), steps=mh.info["steps"], rel=mh.info["rel"], fit_rows=len(hidx))
        # the low-D solves, at the final fit
        low = []
        for j, (Ds, M, val, sg, src) in enumerate(LOW):
            Trow = G["low_T"][j][:K + 1]
            fv = m.at(Trow)
            low.append(dict(D=Ds, M=M, source=src, value=val, sigma_solve=G["low_sigma"][j], fit=float(fv - arb(val)), fit_value=fv.str(20, radius=False),
                            sd_fit=m.sd_at(Trow)))
        info["low"] = low
        res[f"K{K}"] = info
    cover = pair_cover(e[48], e[56])
    for K in KS:
        res[f"K{K}"]["by_range"] = range_stats(res[f"K{K}"].pop("_r"), rows, cover if K == 48 else None)
    res["seconds_full"] = time.time() - t0
    return res


def do_loo(job):
    form, i = job
    rows = G["rows"]
    row = dict(D=rows[i].Ds, sigma=rows[i].sigma)
    for K in KS:
        d = getd(K, form)
        use = [j for j in range(d.n) if j != i]
        try:
            mi = L.Form(form, K).fit(d, use)
            row[f"pred{K}"] = float(mi.at(d.T[i]) - d.y[i])           # prediction - direct
            row[f"conv{K}"] = bool(mi.info["converged"])
        except ValueError as e:
            row[f"pred{K}"], row[f"conv{K}"] = float("nan"), False
            row[f"err{K}"] = str(e)
    row["spread"] = row["pred56"] - row["pred48"]
    row["r"] = -row["pred48"] / abs(row["spread"]) if row["spread"] else float("inf")      # (direct - prediction) / |spread|
    return form, i, row


def task(t):
    return ("full", t[1], do_full(t[1])) if t[0] == "full" else ("loo",) + do_loo(t[1])


def assemble(res, loo, out):
    form = res["form"]
    res["loo"] = loo
    r = np.array([x["r"] for x in loo])
    fin = np.isfinite(r)
    res["loo_summary"] = dict(n=len(r), n_finite=int(fin.sum()), rms_r=float(np.sqrt(np.mean(r[fin] ** 2))) if fin.all() else float("inf"),
                              rms_r_finite=float(np.sqrt(np.mean(r[fin] ** 2))) if fin.any() else float("inf"),
                              frac_abs_r_le_3=float(np.mean(np.abs(r) <= 3)), n_conv48=int(sum(x["conv48"] for x in loo)),
                              max_abs_miss=float(np.nanmax(np.abs([x["pred48"] for x in loo]))))
    json.dump(res, open(os.path.join(out, f"real_{form}.json"), "w"), indent=1)
    with open(os.path.join(out, f"loo_{form}.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["D", "sigma", "pred48_minus_direct", "pred56_minus_direct", "spread", "r", "conv48", "conv56"])
        for x in loo:
            w.writerow([x["D"], x["sigma"], x["pred48"], x["pred56"], x["spread"], x["r"], x["conv48"], x["conv56"]])
    return res["loo_summary"]


def repro_36a():
    """A8's leave-one-out of the seven (I1206-mac/a8/loo_a8.out): K 48 miss = formula - direct (loo_a8 r)"""
    setup("36a689988")
    rows = G["rows"]
    ref = {100.0: 3.681e-17, 150.0: -3.029e-19, 179.5: 2.268e-21, 180.0: 2.095e-21, 187.5: 2.194e-21, 196.0: 1.652e-21, 206.0: 9.605e-22}
    ref56 = {100.0: 2.834e-17, 150.0: -1.997e-19, 179.5: 2.070e-20, 180.0: 1.723e-20, 187.5: 1.140e-20, 196.0: 6.685e-21, 206.0: 3.262e-21}
    ok = True
    for K, rf in ((48, ref), (56, ref56)):
        d = data(K, "36a689988", "P")
        for i, r in enumerate(rows):
            if r.group == "direct" and r.D in OLD_SEVEN:
                use = [j for j in range(d.n) if j != i]
                m = L.Form("P", K).fit(d, use)
                miss = float(m.at(d.T[i]) - d.y[i])
                good = abs(miss - rf[r.D]) <= 2e-3 * abs(rf[r.D])
                ok &= good
                print(f"K {K} D {r.D:g}: miss {miss:.4e} A8 {rf[r.D]:.4e} {'ok' if good else 'DIFFERS'}")
    print("repro of loo_a8:", "ok" if ok else "DIFFERS")
    return 0 if ok else 1


def repro_heldout():
    """A8's final-fit table (comment 7447693388) from do_full at 36a689988: chi2/dof, max r/sigma, H_t and H_d max z at K 48 and K 56"""
    setup("36a689988")
    G["commit"], G["d"] = "36a689988", {}
    mut = "--mutate-heldout" in sys.argv       # control: the nine H_d rows moved by +10 sigma must fail the 3.5 bar
    if mut:
        for r in G["rows"]:
            if r.role == "Hd":
                r.y = r.y + arb(10 * r.sigma)
    res = do_full("P")
    ref = {48: (0.082, 1.79, 1.11, "3.031", 2.75, "300"), 56: (0.027, 1.44, 0.29, "3.032", 1.68, "300")}
    ok = True
    for K in KS:
        i = res[f"K{K}"]
        got = (i["chi2_per_dof"], i["max_abs_r_over_sigma"], i["Ht"]["max_abs_z"], i["Ht"]["at_D"], i["Hd"]["max_abs_z"], i["Hd"]["at_D"])
        good = all(abs(a - b) <= 0.006 * max(1, abs(b)) if not isinstance(b, str) else float(a) == float(b) for a, b in zip(got, ref[K]))
        ok &= good
        print(f"K {K}: chi2/dof {got[0]:.3f} max r/sigma {got[1]:.3f} Ht {got[2]:.3f} at {got[3]} Hd {got[4]:.3f} at {got[5]} | A8 {ref[K]} {'ok' if good else 'DIFFERS'}")
    if mut:
        zz = [res[f"K{K}"]["Hd"]["max_abs_z"] for K in KS]
        print(f"mutation: H_d max z {zz[0]:.2f} (K 48), {zz[1]:.2f} (K 56):", "the bar fires" if min(zz) > 3.5 else "THE BAR DOES NOT FIRE")
        return 0 if min(zz) > 3.5 else 1
    print("repro of A8's held-out table:", "ok" if ok else "DIFFERS")
    return 0 if ok else 1


def main():
    arg = lambda k, d: sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d  # noqa: E731
    if "--repro36a" in sys.argv:
        sys.exit(repro_36a())
    if "--repro-heldout" in sys.argv:
        sys.exit(repro_heldout())
    if "--a8ref" in sys.argv:
        out = arg("--out", os.path.join(HERE, "..", "a10", "real"))
        os.makedirs(out, exist_ok=True)
        st = a8_reference(arg("--commit", "ba27c49e1"))
        json.dump(st, open(os.path.join(out, "range_A8.json"), "w"), indent=1)
        for k in st:
            for x in st[k]:
                print(k, x)
        return
    forms = arg("--forms", "P").split(",")
    out = arg("--out", os.path.join(HERE, "..", "a10", "real"))
    commit = arg("--commit", "ba27c49e1")
    os.makedirs(out, exist_ok=True)
    ctx_ = mp.get_context("spawn")
    setup(commit)
    loo_idx = list(G["loo"])
    tasks = [("full", f) for f in forms[::-1]] + [("loo", (f, i)) for f in forms[::-1] for i in loo_idx]    # the slow forms first
    full, loo = {}, {f: {} for f in forms}
    t0 = time.time()
    with ctx_.Pool(int(arg("--procs", 18)), initializer=init, initargs=(commit,)) as pool:
        for k, t in enumerate(pool.imap_unordered(task, tasks)):
            if t[0] == "full":
                full[t[1]] = t[2]
                print(f"[{k + 1}/{len(tasks)}] full {t[1]} ({t[2]['seconds_full']:.0f} s), elapsed {time.time() - t0:.0f} s", flush=True)
            else:
                loo[t[1]][t[2]] = t[3]
            if t[0] == "loo" and len(loo[t[1]]) == len(loo_idx):
                print(f"[{k + 1}/{len(tasks)}] loo {t[1]} done, elapsed {time.time() - t0:.0f} s", flush=True)
    for f in forms:
        summ = assemble(full[f], [loo[f][i] for i in loo_idx], out)
        print(f, summ, flush=True)


if __name__ == "__main__":
    main()
