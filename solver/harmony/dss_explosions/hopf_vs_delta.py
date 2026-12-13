#!/usr/bin/env python3
"""The kappa-model's Hopf points against Choptuik's Delta/2 (notes/HARMONY.md item 6): at each D, kappa_c, Im lambda,
the period 2 pi / Im lambda of the cycle born there, and its ratio to Delta(D)/2.

    python3 solver/harmony/dss_explosions/hopf_vs_delta.py RAW [-o solver/harmony/dss_explosions/data/hopf_vs_delta.csv]

RAW is a clone of the raw-data repository. Hopf points: the last line of each hopf_k_D*.jsonl in
RAW/harmony-mac/dss_explosions (D 4-6) and RAW/I1275-mac (D 8-40, hopf_kappa.py); RAW/I377-mac/crit.jsonl (R = 0.85 x_h)
for a D neither has (D 10), and D = infinity from RAW/I377-mac/kcrit_inf.jsonl (setting A). Where two sources give the
same D, the hopf_k row is kept and both kappa_c are printed. Delta from hp/data/delta_all.csv: the stored row at D,
else a cubic through the four nearest rows (the column delta_from says which); Delta_inf from hp/data/formula_cut.json.
"""
import argparse
import csv
import glob
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
OUT = os.path.join(HERE, "data", "hopf_vs_delta.csv")
FOLDERS = ("harmony-mac/dss_explosions", "I1275-mac")


def delta_at(D, pts):
    for d, v in pts:
        if d == D:
            return v, "stored"
    near = sorted(pts, key=lambda p: abs(p[0] - D))[:4]
    s = 0.0
    for i, (xi, yi) in enumerate(near):
        L = 1.0
        for j, (xj, _) in enumerate(near):
            if j != i:
                L *= (D - xj) / (xi - xj)
        s += L * yi
    return s, "cubic through D " + " ".join(f"{x:g}" for x, _ in sorted(near))


def hopf_points(raw):
    H = {}
    for folder in FOLDERS:
        for f in sorted(glob.glob(os.path.join(raw, folder, "hopf_k_D*.jsonl"))):
            last = json.loads(open(f).read().strip().splitlines()[-1])
            if not last.get("hopf"):
                continue
            D = float(last["D"])
            if D in H:
                print(f"D {D:g}: kappa_c {H[D][0]:.10f} ({H[D][2]}) and {last['kappa_c']:.10f} ({folder})")
            H[D] = (last["kappa_c"], last["lam85"][1], folder)
    for line in open(os.path.join(raw, "I377-mac", "crit.jsonl")):
        r = json.loads(line)
        if r.get("R_over_xh") != 0.85 or not r.get("converged"):
            continue
        D, im = float(r["D"]), r["im_over_omega"] * r["omega"]
        if D in H:
            print(f"D {D:g}: kappa_c {H[D][0]:.10f} ({H[D][2]}) and {r['kappa_c']:.10f} (I377-mac/crit.jsonl)")
        else:
            H[D] = (r["kappa_c"], im, "I377-mac/crit.jsonl")
    for line in open(os.path.join(raw, "I377-mac", "kcrit_inf.jsonl")):
        r = json.loads(line)
        if r.get("setting") == "A" and r.get("converged"):
            H[math.inf] = (r["kappa_c"], r["lam"][1], "I377-mac/kcrit_inf.jsonl")
    return H


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("raw")
    ap.add_argument("-o", default=OUT)
    a = ap.parse_args()
    with open(os.path.join(ROOT, "hp", "data", "delta_all.csv"), newline="") as f:
        pts = sorted({float(r["D"]): float(r["Delta"]) for r in csv.DictReader(f) if r["D"]}.items())
    d_inf = float(json.load(open(os.path.join(ROOT, "hp", "data", "formula_cut.json")))["Delta_inf"])
    H = hopf_points(a.raw)
    os.makedirs(os.path.dirname(a.o), exist_ok=True)
    print(f"{'D':>5} {'kappa_c':>12} {'Im lambda':>11} {'2pi/Im':>9} {'Delta/2':>9} {'ratio':>8}")
    with open(a.o, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["D", "kappa_c", "im_lambda", "period", "half_delta", "ratio", "delta_from", "source"])
        for D in sorted(H):
            k, im, src = H[D]
            dl, how = (d_inf, "hp/data/formula_cut.json Delta_inf") if math.isinf(D) else delta_at(D, pts)
            T = 2 * math.pi / im
            w.writerow(["inf" if math.isinf(D) else f"{D:g}", f"{k:.10f}", f"{im:.10f}", f"{T:.8f}", f"{dl / 2:.8f}",
                        f"{T / (dl / 2):.6f}", how, src])
            print(f"{D:>5g} {k:12.9f} {im:11.7f} {T:9.6f} {dl / 2:9.6f} {T / (dl / 2):8.5f}")
    print("wrote", a.o)


if __name__ == "__main__":
    main()
