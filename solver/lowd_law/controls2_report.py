#!/usr/bin/env python3
"""Report of the #1201 follow-up (criteria: raw I1201-mm5/controls2/CRITERIA.md).

    controls2_report.py CONTROLS2_DIR REAL_DIR [--out report.md]
CONTROLS2_DIR holds A/ (run_noerr_scan.sh) and B_<truth>_s<seed>/ (run_control.sh); REAL_DIR is results/added of the real rows.
The verdict of a B directory is summary.verdict on its merged cells, the rule of the real run.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import summary  # noqa: E402

W = summary.W
M = summary.M


def cellrow(c):
    return c["n"], c["verdict"], c["score_finite"], c["score_power"], c["score_finite"] / c["score_power"]


def partA(cd, rd):
    L = ["## A. `noerr` and other weightings (real rows, windows 0.05 to 0.7)", ""]
    real = {m: json.load(open(f"{rd}/real_{m}.json")) for m in M}
    runs = {"R": real["R"], "C": real["C"], "S": real["S"]}
    for f in sorted(glob.glob(f"{cd}/A/real_C_*.json")):
        runs[os.path.basename(f)[7:-5]] = json.load(open(f))
    L += ["| weighting | window | n | verdict | LOO finite | LOO power | ratio | LOO finite / n |", "|---|---|---|---|---|---|---|---|"]
    for k, r in runs.items():
        for w in W:
            if w in r:
                n, v, a, b, q = cellrow(r[w])
                L.append(f"| {k} | {w} | {n} | {v} | {a:.4g} | {b:.4g} | {q:.4g} | {a / n:.3g} |")
    A1 = []
    if "noerr" in runs and "sigpow_0_1e-3" in runs:
        for w in W:
            if w in runs["noerr"] and w in runs["sigpow_0_1e-3"]:
                q1 = runs["noerr"][w]["score_finite"] / runs["noerr"][w]["score_power"]
                q2 = runs["sigpow_0_1e-3"][w]["score_finite"] / runs["sigpow_0_1e-3"][w]["score_power"]
                A1.append((w, abs(q1 / q2 - 1)))
    L += ["", "A1, ratio at sigma 1e-6 against 1e-3 (relative difference): " + ", ".join(f"{w}: {d:.2e}" for w, d in A1) + f"; pass bar 1e-6: {'PASS' if A1 and max(d for _, d in A1) < 1e-6 else 'FAIL'}"]
    if "sigpow_1_1e-6" in runs:
        dd = []
        for w in W:
            if w in runs["sigpow_1_1e-6"] and w in runs["noerr"]:
                dd.append((w, abs(runs["sigpow_1_1e-6"][w]["score_finite"] / runs["sigpow_1_1e-6"][w]["score_power"] / (runs["noerr"][w]["score_finite"] / runs["noerr"][w]["score_power"]) - 1)))
        L.append("A1 mutant (sigma proportional to eps), relative change of the ratio: " + ", ".join(f"{w}: {d:.2e}" for w, d in dd)
                 + f"; fires (> 1e-3 in some window): {'YES' if dd and max(d for _, d in dd) > 1e-3 else 'NO'}")
    L += ["", "A2/A3, every weighting and window: finite-class LOO at most 2n (noise level) and the verdict there:"]
    for k, r in runs.items():
        ok = [w for w in W if w in r and r[w]["score_finite"] <= 2 * r[w]["n"]]
        L.append(f"- {k}: at noise level in windows {ok or 'none'}; verdicts " + ", ".join(f"{w}: {r[w]['verdict']}" for w in W if w in r))
    return L


def merge(d):
    o = {"real": {m: {} for m in M}, "planted": {}, "extra": {}, "withpoint": {}}
    for m in M:
        for w in W:
            f = f"{d}/real_{m}_{w}.json"
            if os.path.exists(f):
                o["real"][m].update(json.load(open(f)))
    for w in W:
        f = f"{d}/planted_{w}_C.json"
        if os.path.exists(f):
            o["planted"][w] = json.load(open(f))["confusion"]
    return o


def partB(cd):
    L = ["## B. Verdict-flip controls", "", "| control | seed | verdict word | cells finite / power / undecided | planted identification F / P / Q per window | pass |", "|---|---|---|---|---|---|"]
    det = []
    for t, want in (("P", "power"), ("finite", "finite")):
        for s in (1, 2, 3):
            d = f"{cd}/B_{t}_s{s}"
            if not os.path.exists(f"{d}/DONE"):
                L.append(f"| truth {t} | {s} | not done | | | |")
                continue
            o = merge(d)
            cnt, best, wins, ok, ident, miss = summary.verdict(o)
            word = best if ok else "undecided"
            idt = "; ".join(f"{w}: " + "/".join(f"{ident[w][x]:.2f}" for x in ("F", "P", "Q")) for w in W if w in ident)
            L.append(f"| truth {t} | {s} | **{word}** | {cnt['finite']} / {cnt['power']} / {cnt['undecided']} | {idt} | {'PASS' if word == want else 'FAIL'} |")
            tj = json.load(open(f"{d}/truth.json"))
            for w in W:
                c = o["real"]["C"][w]
                det.append(f"- truth {t} seed {s} window {w}: truth {tj['windows'][w]['fam']} K {tj['windows'][w]['K']}; model C verdict {c['verdict']}, n {c['n']}, "
                           f"best LOO / n: " + ", ".join(f"{f} {r['loo'] / c['n']:.3g}" for f, r in c["best"].items()) + f"; cells R/C/S: {[o['real'][m][w]['verdict'] for m in M]}")
    return L + ["", "Per window (model C):"] + det


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cd")
    ap.add_argument("rd")
    ap.add_argument("--out")
    a = ap.parse_args()
    L = partA(a.cd, a.rd) + [""] + partB(a.cd)
    txt = "\n".join(L)
    print(txt)
    if a.out:
        open(a.out, "w").write(txt + "\n")


if __name__ == "__main__":
    main()
