#!/usr/bin/env python3
"""#1108: the prediction (predict.json) against the planted runs. python3 compare_prediction.py PREDICT.json PLANTED_DIR
Measured E ratio = (F*E_w / F_w) / (F*E_e / F_e): the bar's ratio at equal F, which is what the prediction states
(it assumes F_w = F_e). Also the ratio of the median |err|, which needs no F. Both are medians over 20 seeds.
"""
import json
import os
import sys

pred = json.load(open(sys.argv[1]))
D = sys.argv[2]
NAME = {"T1 (poles": "T1", "B@0.055": "B@0.055", "T3 (T1": "T3", "T2 (T1": "T2", "T1 + pole at +0.1": "P@0.1",
        "T1 + pole at +0.055": "P@0.055"}


def load(n):
    d = json.load(open(os.path.join(D, f"planted_{n}.json")))
    v = d["ladders"][list(d["ladders"])[0]]
    return v


def row(v, t):
    r = v["truths"][t]["rows"][0]
    return r["E_med"] / v["F"], r["err_med"], r["K_med"]


e = load("e")
print(f"{'truth':8} {'r':>6} {'K*e pred':>8} {'K*e':>4} {'K*w pred':>8} {'K*w':>4} {'s ratio pred':>12} {'E ratio':>8} {'err ratio':>9} {'off':>5}")
for p in pred:
    t = next((v for k, v in NAME.items() if p["truth"].startswith(k)), None)
    if t is None:
        continue
    rn = "w" if p["r"] == "0.055" else f"w_r{p['r']}"
    w = load(rn)
    Ee, ee, Ke = row(e, t)
    Ew, ew, Kw = row(w, t)
    er, rr = Ew / Ee, ew / ee
    off = er / p["s_ratio"]
    print(f"{t:8} {p['r']:>6} {p['K_e']:8.1f} {Ke:4d} {p['K_w']:8.1f} {Kw:4d} {p['s_ratio']:12.2f} {er:8.2f} {rr:9.2f} {off:5.2f}")
