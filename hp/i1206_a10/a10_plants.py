#!/usr/bin/env python3
"""#1206 Amendment 10, step 2: the plants T1-T3 (and the controls C2, C3) through the forms P, Pinf, R2, R4, R6.

Data = truth + sigma N(0, 1) on every row of the tables at ba27c49e1 (numpy default_rng(seed); the D = inf row of Pinf takes the draw
after the last row). Each task (plant, seed, form) fits K 48 and K 56 on all rows, evaluates both at the low-D set and the ladder set,
and leaves each of the 118 full solves out in turn (cold SK start for R) and evaluates both at its D. The score at a D is
|fit_K48 - truth| <= 3 |fit_K56 - fit_K48| (a failed fit is a miss).
    python3 a10_plants.py [--procs 18] [--only PLANT,SEED,FORM ...] [--noise 1] [--out DIR]
"""
import json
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

COMMIT = "ba27c49e1"
TILTED = os.path.join(HERE, "..", "step1", "tilted_points_a7.csv")
A8_K56 = os.path.join(HERE, "..", "repro", "formula_cut_refit_ns-18.2_K56_a8_repro.json")
LOW_D = ["3.020", "3.022", "3.024", "3.028", "3.030"]
OLD_SEVEN = (100.0, 150.0, 179.5, 180.0, 187.5, 196.0, 206.0)
KS = (48, 56)
BITS = 256
FORMS = ("P", "Pinf", "R2", "R4", "R6")
PLANTS = {"T1": ("T1", 0.0), "T2": ("T2", 1e-14), "T3": ("T3", 1e-14), "C2": ("T2", 1e-10), "C3": ("T3", 1e-10)}
G = {}


def setup():
    ctx.prec = BITS
    rows = L.load(COMMIT, TILTED)
    G["rows"] = rows
    G["T"] = L.tables(rows, 56, BITS)
    G["loo"] = [i for i, r in enumerate(rows) if r.group == "direct" and 74 <= r.D <= 215 and r.D not in OLD_SEVEN]
    assert len(G["loo"]) == 118, len(G["loo"])
    lad = json.load(open(os.path.join(L.S.HP, "data", "ladder_fit_real22.json")))
    G["sets"] = {"low": L.extra_rows(LOW_D), "ladder": L.extra_rows(lad["points"])}
    G["Tset"] = {k: L.tables(v, 56, BITS) for k, v in G["sets"].items()}
    c = json.load(open(A8_K56))
    assert c["K"] == 56 and c["bits"] == 256 and c["n_s"] == L.NS
    G["c56"] = [arb(s) for s in c["c"]]
    G["dinf_truth"] = sum((ck * (1 if k % 2 == 0 else -1) for k, ck in enumerate(G["c56"])), arb(0))


def truth(kind, eps_at_100, rr, Trow):
    """the plant's value at the row's exact D, at 256 bits"""
    ctx.prec = BITS
    v = sum((ck * t for ck, t in zip(G["c56"], Trow)), arb(0))
    if kind == "T1":
        return v
    D = R.dexact(rr)
    ctx.prec = BITS
    if kind == "T2":      # eps Re[1/(D - 30 - 25 i)], the term is eps_at_100 at D 100
        eps = arb(str(eps_at_100)) * (arb(70) ** 2 + 625) / 70
        return v + eps * (D - 30) / ((D - 30) ** 2 + 625)
    if kind == "T3":      # eps sqrt(D + 30)
        eps = arb(str(eps_at_100)) / arb(130).sqrt()
        return v + eps * (D + 30).sqrt()
    raise ValueError(kind)


def init(procs_nice=10):
    os.nice(procs_nice)
    setup()


def run_task(job):
    plant, seed, form, noise = job
    kind, eps = PLANTS[plant]
    rows, T = G["rows"], G["T"]
    n = len(rows)
    t0 = time.time()
    tr = [truth(kind, eps, r, Ti) for r, Ti in zip(rows, T)]
    g = np.random.default_rng(seed).standard_normal(n + 1)
    ctx.prec = BITS
    y = [t + arb(float(g[i])) * arb(r.sigma) * noise for i, (t, r) in enumerate(zip(tr, rows))]
    inf = (G["dinf_truth"] + arb(float(g[n])) * arb(L.SIGMA_INF) * noise, L.SIGMA_INF) if form == "Pinf" else None
    out = dict(plant=plant, seed=seed, form=form, noise=noise, eps_at_100=eps, kind=kind)
    sets = {"low": G["sets"]["low"], "ladder": G["sets"]["ladder"]}
    ttr = {k: [truth(kind, eps, r, Ti) for r, Ti in zip(v, G["Tset"][k])] for k, v in sets.items()}
    full, loo = {}, {}
    for K in KS:
        d = L.Data(rows, y, K, BITS, inf=inf, Tpre=T)
        use = list(range(d.n))
        f = L.Form(form, K)
        try:
            m = f.fit(d, use)
            full[K] = m
            out[f"info{K}"] = dict(steps=m.info["steps"], rel=m.info["rel"], converged=bool(m.info["converged"]), cert=bool(m.info["cert"]))
        except ValueError as e:
            full[K] = None
            out[f"info{K}"] = dict(error=str(e))
        out[f"d{K}"] = d
    res = {}
    for k in sets:                                         # low-D and ladder: the full fit, evaluated
        errs, spr = [], []
        for j, Ti in enumerate(G["Tset"][k]):
            vals = []
            for K in KS:
                vals.append(None if full[K] is None else full[K].at(Ti[:K + 1]))
            errs.append(float(vals[0] - ttr[k][j]) if vals[0] is not None else float("nan"))
            spr.append(float(vals[1] - vals[0]) if None not in vals else float("nan"))
        res[k] = dict(D=[r.Ds for r in sets[k]], err=errs, spread=spr)
    errs, spr, fails = [], [], 0                           # the 118, left out one at a time
    for i in G["loo"]:
        vals = []
        for K in KS:
            d = out[f"d{K}"]
            use = [j for j in range(d.n) if j != i]
            try:
                vals.append(L.Form(form, K).fit(d, use).at(d.T[i]))
            except ValueError:
                vals.append(None)
        if None in vals:
            fails += 1
        errs.append(float(vals[0] - tr[i]) if vals[0] is not None else float("nan"))
        spr.append(float(vals[1] - vals[0]) if None not in vals else float("nan"))
    res["loo"] = dict(D=[rows[i].Ds for i in G["loo"]], err=errs, spread=spr, failed=fails)
    for K in KS:
        del out[f"d{K}"]
    out["sets"] = res
    out["seconds"] = time.time() - t0
    return out


def main():
    arg = lambda k, dflt: sys.argv[sys.argv.index(k) + 1] if k in sys.argv else dflt  # noqa: E731
    procs = int(arg("--procs", 18))
    noise = float(arg("--noise", 1))
    outdir = arg("--out", os.path.join(HERE, "..", "a10", "plants"))
    os.makedirs(outdir, exist_ok=True)
    only = [a for a in sys.argv[1:] if a.count(",") == 2 and not a.startswith("--")]
    jobs = []
    for plant in ("T1", "T2", "T3"):
        for seed in (1, 2, 3):
            for form in FORMS:
                jobs.append((plant, seed, form, noise))
    for plant in ("C2", "C3"):
        for seed in (1, 2, 3):
            jobs.append((plant, seed, "P", noise))
    if only:
        jobs = [j for j in jobs if f"{j[0]},{j[1]},{j[2]}" in only]
    tag = "" if noise == 1 else f"_noise{noise:g}"
    todo = [j for j in jobs if not os.path.exists(os.path.join(outdir, f"{j[0]}_{j[1]}_{j[2]}{tag}.json"))]
    todo.sort(key=lambda j: -(j[2].startswith("R")))        # the slow ones first
    print(f"{len(jobs)} jobs, {len(todo)} to run, {procs} procs", flush=True)
    t0 = time.time()
    ctxm = mp.get_context("spawn")
    with ctxm.Pool(min(procs, len(todo)) or 1, initializer=init) as pool:
        for k, out in enumerate(pool.imap_unordered(run_task, todo)):
            fn = os.path.join(outdir, f"{out['plant']}_{out['seed']}_{out['form']}{tag}.json")
            json.dump(out, open(fn, "w"))
            print(f"[{k + 1}/{len(todo)}] {out['plant']} seed {out['seed']} {out['form']}: {out['seconds']:.0f} s, loo fails {out['sets']['loo']['failed']}, "
                  f"elapsed {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
