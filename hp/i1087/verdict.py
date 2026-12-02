#!/usr/bin/env python3
"""#1087: the posted criteria for the full solves at D 263, 265.08 and 267, applied to their records and singular values.

    cd hp && python3 i1087/verdict.py RAW/I1087-mm5 [--mutate none|delta|sigma|gain|kstar|force] [--csv OUT.csv]

Reads RAW/I1087-mm5/predict/predict.csv (the ladder fit's prediction and its bar E, posted before the runs), and for each D
D<D>/record.jsonl (ladder_record.py: Delta, err_sum, F_check), D<D>/run.log ("kstar rc N") and D<D>/sv/sv.csv (sv.py: gain,
sigma1.., converged). Criteria, as posted on #1087:
  converge   the final od |F| <= 1e-48 and the k* stage ends with rc 0 (and sv.py's sigma converged to 1e-3)
  delta      |Delta_solve - Delta_pred| <= E + err_sum at each D
  sigma1     sigma_1(265.08) >= 1/3 sqrt(sigma_1(263) sigma_1(267))
  gain       gain(265.08) <= 3 sqrt(gain(263) gain(267))
Prints each as OK or BAD against its stated bound, then the verdict: all OK = the wall is not in the continuum (it belongs to
the held system's discretization), any BAD = the wall is in the continuum. Exit 0 when all OK, 1 otherwise.
Controls (each must flip its criterion to BAD): --mutate delta (Delta at 265.08 +1e-18), sigma (sigma_1 there x 0.01), gain
(gain there x 100), kstar (rc 1); force (every criterion's bound x 0, a check that BAD is reported and the exit code is 1).
"""
import csv
import json
import math
import os
import re
import sys

import mpmath as mp

DS = ["263", "265.08", "267"]
KEY = {"263": "263.0", "265.08": "265.08", "267": "267.0"}     # predict.csv's D column


def last(path):
    return [json.loads(line) for line in open(path) if line.strip()][-1]


def load(raw, d):
    r = last(os.path.join(raw, f"D{d}", "record.jsonl"))
    log = open(os.path.join(raw, f"D{d}", "run.log")).read()
    rc = re.findall(r"kstar rc (\d+)", log)
    sv = list(csv.DictReader(open(os.path.join(raw, f"D{d}", "sv", "sv.csv"))))[-1]
    return dict(Delta=mp.mpf(r["Delta"]), err_sum=float(r["err_sum"]), F=float(r["F_check"]), prec=r["F_check_precision"],
                kstar_rc=int(rc[-1]) if rc else None, gain=float(sv["gain"]), sigma1=float(sv["sigma1"]),
                sv_conv=sv["converged"] == "True", sv_state=sv["state"])


def main(argv):
    mp.mp.dps = 50
    mut = "none"
    out = ""
    if "--mutate" in argv:
        i = argv.index("--mutate")
        mut = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    if "--csv" in argv:
        i = argv.index("--csv")
        out = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    raw = argv[0]
    pred = {r["D"]: (mp.mpf(r["Delta_pred"]), float(r["E"])) for r in csv.DictReader(open(os.path.join(raw, "predict", "predict.csv")))}
    pts = {d: load(raw, d) for d in DS}
    mid = pts["265.08"]
    if mut == "delta":
        mid["Delta"] += mp.mpf("1e-18")
    if mut == "sigma":
        mid["sigma1"] *= 0.01
    if mut == "gain":
        mid["gain"] *= 100
    if mut == "kstar":
        mid["kstar_rc"] = 1
    f = 0.0 if mut == "force" else 1.0
    rows, bad = [], 0

    def crit(name, d, value, bound, ok, note=""):
        nonlocal bad
        bad += (not ok)
        rows.append(dict(criterion=name, D=d, value=value, bound=bound, verdict="OK" if ok else "BAD", note=note))
        print(f"{'OK ' if ok else 'BAD'} {name:8s} D {d:>7s}  {value:<14s} against {bound:<14s} {note}")

    for d in DS:
        p, E = pred[KEY[d]]
        q = pts[d]
        crit("F", d, f"{q['F']:.2e} ({q['prec']})", "1e-48", bool(f) and q["F"] <= 1e-48)
        crit("kstar", d, f"rc {q['kstar_rc']}", "rc 0", bool(f) and q["kstar_rc"] == 0)
        crit("sv conv", d, str(q["sv_conv"]), "True", bool(f) and q["sv_conv"])
        diff = q["Delta"] - p
        bound = f * (E + q["err_sum"])
        crit("delta", d, mp.nstr(diff, 4), f"{bound:.3e}", abs(float(diff)) <= bound,
             f"(E {E:.2e} + err_sum {q['err_sum']:.2e})")
    s1 = pts["265.08"]["sigma1"]
    sb = f * math.sqrt(pts["263"]["sigma1"] * pts["267"]["sigma1"]) / 3
    crit("sigma1", "265.08", f"{s1:.4e}", f">= {sb:.4e}", s1 >= sb if f else False,
         f"(263 {pts['263']['sigma1']:.3e}, 267 {pts['267']['sigma1']:.3e})")
    g = pts["265.08"]["gain"]
    gb = f * 3 * math.sqrt(pts["263"]["gain"] * pts["267"]["gain"])
    crit("gain", "265.08", f"{g:.4e}", f"<= {gb:.4e}", g <= gb if f else False,
         f"(263 {pts['263']['gain']:.3e}, 267 {pts['267']['gain']:.3e})")
    print(("ALL OK" if not bad else f"{bad} BAD") + f"  (mutate {mut})")
    if out:
        with open(out, "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
