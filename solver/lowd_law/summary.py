#!/usr/bin/env python3
"""The #1201 verdict, the Delta(3) span and the next decisive D from a results directory, beside the report's.

    python3 summary.py --old I1200-sprite/results/p2 --new I1201-mm5/results/added [--out summary.md]

Rules as PROTOCOL.md: the family verdict of each of the 15 cells (R, C, S x 5 windows) is stored in real_<m>.json; the real verdict is
a class that 10 or more of the 15 cells give *and* whose planted identification (planted_<w>_C.json, model C) is >= 90 % for every truth
family of that class in those windows, else undecided.  The Delta(3) span is the minimum to maximum over R, C, S and windows 0.05, 0.1
of F's and Q's prediction (a spread over fit choices, not a bound).  The next decisive D is 3 + eps* of the primary cell (C, 0.05) and
the extra point's planted identification (withpoint_<w>_C.json, and withpoint2 for a finer grid; only eps_x below the data's smallest eps) at the first eps_x in its grid with every rate >= 0.9.
"""
import argparse
import json
import os

import numpy as np

W = ("0.05", "0.1", "0.2", "0.4", "0.7")
M = ("R", "C", "S")


def load(d):
    o = {}
    o["real"] = {m: json.load(open(f"{d}/real_{m}.json")) for m in M}
    o["planted"] = {w: json.load(open(f"{d}/planted_{w}_C.json"))["confusion"] for w in W if os.path.exists(f"{d}/planted_{w}_C.json")}
    o["extra"] = {w: json.load(open(f"{d}/extra_{w}_C.json")) for w in W if os.path.exists(f"{d}/extra_{w}_C.json")}
    o["withpoint"] = {w: json.load(open(f"{d}/withpoint_{w}_C.json")) for w in ("0.05", "0.1") if os.path.exists(f"{d}/withpoint_{w}_C.json")}
    for w, r in o["withpoint"].items():   # a second, finer grid below the data (withpoint2_<w>_C.json), merged
        for tag in ("withpoint2", "withpoint3"):   # a later file overrides an earlier one at the same eps_x (more draws)
            f2 = f"{d}/{tag}_{w}_C.json"
            if os.path.exists(f2):
                r["rows"].update(json.load(open(f2))["rows"])
    return o


def verdict(o):
    cells = [(m, w, o["real"][m][w]["verdict"]) for m in M for w in W]
    cnt = {c: sum(1 for _, _, v in cells if v == c) for c in ("finite", "power", "undecided")}
    best = max(("finite", "power"), key=lambda c: cnt[c])
    ident = {}
    for w, conf in o["planted"].items():
        ident[w] = {t: conf[t]["rate"] for t in conf}
    need = [t for t in ("F", "Q")] if best == "finite" else ["P"]
    # the windows that give the verdict: those whose cell verdict is the class in the majority of error models
    wins = [w for w in W if sum(1 for m in M if o["real"][m][w]["verdict"] == best) >= 2]
    ok = cnt[best] >= 10 and bool(wins) and all(ident.get(w, {}).get(t, 0) >= 0.9 for w in wins for t in need)
    miss = {w: {t: ident[w][t] for t in need if ident.get(w, {}).get(t, 0) < 0.9} for w in wins if w in ident}
    miss = {w: v for w, v in miss.items() if v}
    return cnt, best, wins, ok, ident, miss


def span(o, fam, D="3.0"):
    v = [o["real"][m][w]["pred"][fam][D] for m in M for w in ("0.05", "0.1") if fam in o["real"][m][w]["pred"]]
    return min(v), max(v)


def report(tag, o, emax):
    cnt, best, wins, ok, ident, miss = verdict(o)
    word = best if ok else "undecided"
    L = [f"### {tag}", "", f"- cells: {cnt} (finite / power / undecided of 15)",
         f"- verdict word: **{word}**" + ("" if ok else f" (the majority class is {best}; windows giving it: {wins}; planted identification below 0.9: {miss})"),
         "- planted identification (model C), rate of the truth's class, per window: " + "; ".join(
             f"{w}: F {ident[w]['F']:.2f} P {ident[w]['P']:.2f} Q {ident[w]['Q']:.2f}" for w in ident)]
    for fam in ("F", "Q"):
        a, b = span(o, fam)
        L.append(f"- Delta(3), {fam}: {a:.4f} to {b:.4f} (spread over R, C, S x windows 0.05, 0.1; fit choices)")
    c05 = o["real"]["C"]["0.05"]
    L.append("- primary cell (C, 0.05): n %d; best K F %d, P %d (p %.4f), Q %d, L %d; LOO finite %.3g, power %.3g; Delta(3.02, 3.01, 3) F %.5f %.5f %.5f"
             % (c05["n"], c05["best"]["F"]["K"], c05["best"]["P"]["K"], c05["best"]["P"]["theta"], c05["best"]["Q"]["K"], c05["best"]["L"]["K"],
                c05["score_finite"], c05["score_power"], *[c05["pred"]["F"][d] for d in ("3.02", "3.01", "3.0")]))
    L.append("- eps* (F vs P differ by >= 1e-5): " + "; ".join(f"{m} {w}: {o['real'][m][w]['decisive_eps']:.4f}" + (" (at the data's edge: the fits differ by >= 1e-5 at the smallest eps)" if o['real'][m][w]['decisive_eps'] >= 0.99 * emax else "") if o['real'][m][w]['decisive_eps'] is not None else f"{m} {w}: none"
                                                              for m in M for w in ("0.05", "0.1")))
    if "0.05" in o["extra"]:
        e = o["extra"]["0.05"]
        L.append(f"- extra point at eps* = {e['eps_x']:.4f} (D {3 + e['eps_x']:.4f}), planted check: z >= 10 in F plants {e['truths']['F']['frac_z_ge_10']:.2f}, P plants {e['truths']['P']['frac_z_ge_10']:.2f}")
    if "0.05" in o["extra"]:
        t = o["extra"]["0.05"]["truths"]["F"]
        L.append("- F refit at window 0.05, model C, from 100 planted F draws: planted selection bias (mean refit - plant) at D 3.02, 3.01, 3: "
                 + ", ".join(f"{t['pred_mean'][D] - t['base_pred'][D]:+.2e}" for D in ("3.02", "3.01", "3.0"))
                 + "; estimator sd " + ", ".join(f"{t['pred_sd'][D]:.1e}" for D in ("3.02", "3.01", "3.0")))
    for w, r in o["withpoint"].items():
        exs = sorted({float(k.split('|')[1]) for k in r["rows"] if float(k.split('|')[1]) < emax}, reverse=True)
        # the largest eps_x such that every grid point at or below it identifies all three families at >= 0.9
        first = None
        for ex in sorted(exs):
            if all(r["rows"][f"{t}|{ex:g}"]["rate"] >= 0.9 for t in ("F", "P", "Q")):
                first = ex
            else:
                break
        L.append(f"- window {w}, one extra point of error 1e-6 identifies F, P, Q at >= 90 % where every grid point at or below eps_x = {first} passes (D {3 + first:.3f}); rates: " + "; ".join(
            f"{ex:g}: " + "/".join(f"{r['rows'][f'{t}|{ex:g}']['rate']:.2f}" for t in ("F", "P", "Q")) for ex in exs) if first else f"- window {w}: no eps_x in the grid gives all three >= 0.9")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--old", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--out")
    a = ap.parse_args()
    s = report("report (#1200), rows down to D 3.031", load(a.old), 0.031) + "\n" + report("rerun (#1201), rows down to D 3.020", load(a.new), 0.0199)
    print(s)
    if a.out:
        open(a.out, "w").write(s)
