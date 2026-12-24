#!/usr/bin/env python3
"""The tables of proof/A_lemmas_M.md 7.2 and 7.3: Theorem A(M) at the zeros of the echoing solutions, M = 3 and M = 5.

Writes data/excited_echo_zeros_M<M>.csv, one row per zero, from the certificate files in data/ and the stored runs of the
hypotheses in lemmas_M_runs/echo_zeros_M<M>/. It reads files only and runs no integration. M = 3 (the default) has the
second, third and fourth echoing solutions (7.2); M = 5 has the second (7.3), on the C^2 chain.

    python3 excited_echo_zeros_M3.py [--M=5]          write the table
    python3 excited_echo_zeros_M3.py [--M=5] --check  rebuild it and compare with the stored file (exit 1 if they differ)
    python3 excited_echo_zeros_M3.py [--M=5] --check --mutate=margin|sha|frame|rho
        the rebuild with one input spoiled: a Krawczyk margin made negative, one digit of a certificate's sha256
        changed, a frame-test run made to fail, a rho_6a above 1. Each must exit 1.

A row is refused (exit 1) unless its certificate passes (all margins above 0; four at M = 3, six at M = 5), its frame
test has six passing runs with the smallest margin above +0.2, rho_6a < 1, lemma S closes and the covering's gluing check
passes. At M = 5 it is also refused unless the sets check says HOLD, and the Krawczyk test of the certificate's
sub-box (the box of lemma 6a's input) passes too.
Needs only the standard library. The hash is sha256 of the stored file."""
import csv
import hashlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
M = 5 if any(a.split("=")[0] == "--M" and a.split("=")[-1] == "5" for a in sys.argv[1:]) else 3
RUNS = os.path.join(HERE, "lemmas_M_runs", f"echo_zeros_M{M}")
OUT = os.path.join(DATA, {3: "excited_echo_zeros_M3.csv", 5: "excited_echo_zeros_M5.csv"}[M])

# tag, name, table (A, w/w_inf) as quoted by the task (second_zero_by_M.csv; notes/HARMONY.md, M = 3 row),
# the record box's file, its point file, lemma S's radius rp and the covering's radius, the start radius R0.
ZEROS = [
    ("e2b", "second", (3.770595, 1.128593), "A_M_box_M3_e2b_1e-17.json", "A_M_point_M3_e2b.json", "0.08", "0.0741"),
    ("ez1b", "Z1 (third)", (4.324200, 1.126256), "A_M_box_M3_ez1b_1e-17.json", "A_M_point_M3_ez1b.json", "0.07",
     "0.0741"),
    ("ez2b", "Z2 (fourth)", (5.003616, 1.403651), "A_M_box_M3_ez2b_1e-23.json", "A_M_point_M3_ez2b.json", "0.07",
     "0.05"),
]
# M = 5: tag, name, table (A, w/w_inf) as quoted by the task, the record box's file, the chart's file, lemma S's radius rp
# and the start radius R0
ZEROS5 = [
    ("s2b", "second", (3.661910241, 1.102974183), "A_M2_box_M5_s2b_1e-16.json", "A_M2_chart_M5_s2b.json", "0.08",
     "0.0622"),
]
COLUMNS5 = ["zero", "tag", "A_table", "w_table", "A", "w", "dA_table", "dw_table", "B3", "C3", "B5", "C5", "box_h",
            "box_w_A", "box_w_B", "R0", "krawczyk_box_margin_min", "sub_h", "sub_w3", "sub_w5",
            "krawczyk_sub_margin_min", "Yg_over_width_max", "H0_N", "H0_contraction", "H0_eta_der", "H1_rp",
            "H1_lemmaS", "H2_discs", "H2_slack", "H3_rho6a", "H3_Lambda", "sets", "frame_runs_pass",
            "frame_min_margin", "box_sha256", "chart_sha256"]
COLUMNS = ["zero", "tag", "A_table", "w_table", "A", "w", "dA_table", "dw_table", "B3", "C3", "box_h", "box_w", "R0",
           "krawczyk_margin_1", "krawczyk_margin_2", "krawczyk_margin_3", "krawczyk_margin_4", "Y_Dgt_radius",
           "g_radius", "H0_N", "H0_contraction", "H0_eta_der", "H1_rp", "H1_lemmaS", "H2_discs", "H2_slack",
           "H3_rho6a", "H3_Lambda", "frame_runs_pass", "frame_min_margin", "box_sha256", "point_sha256"]


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def read(path):
    return open(path, encoding="utf-8").read()


def margins(text):
    m = re.search(r"K\(X\) in int X: (True|False); relative margins ([^\n]*)", text)
    return m.group(1) == "True", [float(v) for v in m.group(2).split(",")]


def row(tag, name, table, boxf, pointf, rp, r0, mutate=None):
    refine = json.load(open(os.path.join(DATA, f"A_M_refine_M3_{tag}.json")))
    p = refine["p_out"]
    box = json.load(open(os.path.join(DATA, boxf)))
    kr = read(os.path.join(DATA, "..", "logs", f"A_M_krawczyk_M3_{tag}.log"))
    ok, mg = margins(kr)
    if mutate == "margin":
        mg[0] = -abs(mg[0])
    ydg = re.search(r"max radius of Y Dgt\(X\) ([0-9.e+-]+)", kr).group(1)
    grad = re.search(r"g\(p\^\) radius ([0-9.e+-]+)", kr).group(1)
    h0 = read(os.path.join(RUNS, f"h0_{tag}.log"))
    h0m = re.search(r"N = (\d+), k = \d+\): contraction over X ([0-9.]+).*?derivatives ([0-9.e+-]+)", h0)
    h1 = json.load(open(os.path.join(RUNS, f"h1_{tag}.json")))
    h3 = json.load(open(os.path.join(RUNS, f"h3_{tag}.json")))
    cov = json.load(open(os.path.join(RUNS, f"cover_{tag}_check.json")))
    sets = read(os.path.join(RUNS, f"sets_{tag}.log"))
    slack = re.search(r"slack ([+-][0-9.e+-]+) at", sets).group(1)
    fm = []
    for s in range(1, 7):
        okf, mgf = margins(read(os.path.join(RUNS, f"frame_{tag}_s{s}.log")))
        if mutate == "frame" and s == 1:
            okf = False
        fm.append((okf, min(mgf)))
    rho = float(re.match(r"\[([0-9.e+-]+)", h3["rho6a"]).group(1))
    if mutate == "rho":
        rho = 1.5
    lipS = re.match(r"\[([0-9.]+)", h1["lip_S"]).group(1)
    lam = re.match(r"\[([0-9.]+)", h3["Lambda"]).group(1)
    bsha, psha = sha(os.path.join(DATA, boxf)), sha(os.path.join(DATA, pointf))
    if mutate == "sha":
        bsha = ("0" if bsha[0] != "0" else "1") + bsha[1:]
    fails = []
    if not (ok and all(v > 0 for v in mg)):
        fails.append("Krawczyk test")
    if not (all(f[0] for f in fm) and min(f[1] for f in fm) > 0.2):
        fails.append("frame test")
    if not rho < 1:
        fails.append("rho_6a")
    if not (h1["ok_S"] and h1["ok_old"] and h1["ok"]):
        fails.append("lemma S")
    if not (cov["ok"] and cov["nfails"] == 0):
        fails.append("covering")
    if fails:
        sys.exit(f"{tag}: refused, failed: {', '.join(fails)}")
    return [name, tag, table[0], table[1], p[0][:25], p[1][:25], f"{float(p[0]) - table[0]:.2e}",
            f"{float(p[1]) - table[1]:.2e}", p[2][:25], p[3][:25], box["h"], box["w"][0] if isinstance(box["w"], list) else box["w"], r0, *[f"{v:+.3f}" for v in mg],
            ydg, grad, h0m.group(1), h0m.group(2), h0m.group(3), rp, lipS, sum(r["discs"] for r in cov["rows"]), slack,
            f"{rho:.5f}", lam, sum(f[0] for f in fm), f"{min(f[1] for f in fm):+.3f}", bsha, psha]


def row5(tag, name, table, boxf, pointf, rp, r0, mutate=None):
    refine = json.load(open(os.path.join(DATA, f"A_M_refine_M5_{tag}.json")))
    p = refine["p_out"]
    box = json.load(open(os.path.join(DATA, boxf)))
    kr = read(os.path.join(DATA, "..", "logs", f"A_M_krawczyk_M5_{tag}.log"))
    ks = read(os.path.join(RUNS, f"krawczyk_sub_{tag}.log"))
    ok, mg = margins(kr)
    oks, mgs = margins(ks)
    if mutate == "margin":
        mgs[0] = -abs(mgs[0])
    yg = max(float(v) for v in re.search(r"\|Y g\| per row / width ([^\n]*)", ks).group(1).split(","))
    sub = re.search(r"tested on: half-widths ([^\n]*)", ks).group(1).split(", ")
    h0 = read(os.path.join(RUNS, f"h0_{tag}.log"))
    h0m = re.search(r"N = (\d+), k = \d+\): contraction over X ([0-9.]+).*?derivatives ([0-9.e+-]+)", h0)
    h1 = json.load(open(os.path.join(RUNS, f"h1_{tag}.json")))
    h3 = json.load(open(os.path.join(RUNS, f"h3_{tag}.json")))
    cov = json.load(open(os.path.join(RUNS, f"cover_{tag}_check.json")))
    sets = read(os.path.join(RUNS, f"sets_{tag}.log"))
    sets_ok = bool(re.search(r"THEOREM A SETS \(M = 5, mutation None\): HOLD", sets))
    slack = re.search(r"at least 1e-19 in A and w/w_inf: True \(excess over 1e-19: ([+-][0-9.e+-]+),", sets).group(1)
    fm = []
    for s in range(1, 7):
        okf, mgf = margins(read(os.path.join(RUNS, f"frame_{tag}_s{s}.log")))
        okb, _ = margins(read(os.path.join(RUNS, f"frame_{tag}_s{s}_box.log")))
        if mutate == "frame" and s == 1:
            okf = False
        fm.append((okf and okb, min(mgf)))
    rho = float(re.match(r"\[([0-9.e+-]+)", h3["rho6a"]).group(1))
    if mutate == "rho":
        rho = 1.5
    lipS = re.match(r"\[([0-9.]+)", h1["lip_S"]).group(1)
    lam = re.match(r"\[([0-9.]+)", h3["Lambda"]).group(1)
    bsha, psha = sha(os.path.join(DATA, boxf)), sha(os.path.join(DATA, pointf))
    if mutate == "sha":
        bsha = ("0" if bsha[0] != "0" else "1") + bsha[1:]
    fails = []
    if not (ok and oks and all(v > 0 for v in mg + mgs)):
        fails.append("Krawczyk test")
    if not (all(f[0] for f in fm) and min(f[1] for f in fm) > 0.2):
        fails.append("frame test")
    if not rho < 1:
        fails.append("rho_6a")
    if not (h1["ok_S"] and h1["ok_old"] and h1["ok"]):
        fails.append("lemma S")
    if not (cov["ok"] and cov["nfails"] == 0):
        fails.append("covering")
    if not sets_ok:
        fails.append("sets")
    if fails:
        sys.exit(f"{tag}: refused, failed: {', '.join(fails)}")
    return [name, tag, table[0], table[1], p[0][:25], p[1][:25], f"{float(p[0]) - table[0]:.2e}",
            f"{float(p[1]) - table[1]:.2e}", p[2][:25], p[3][:25], p[4][:25], p[5][:25], box["h"], box["w"][0],
            box["w"][1], r0, f"{min(mg):+.3f}", sub[0], sub[2], sub[4], f"{min(mgs):+.3f}", f"{yg:.2e}",
            h0m.group(1), h0m.group(2), h0m.group(3), rp, lipS, sum(r["discs"] for r in cov["rows"]), slack,
            f"{rho:.5f}", lam, "HOLD", sum(f[0] for f in fm), f"{min(f[1] for f in fm):+.3f}", bsha, psha]


def build(mutate=None):
    if M == 5:
        return [COLUMNS5] + [row5(*z, mutate=mutate) for z in ZEROS5]
    return [COLUMNS] + [row(*z, mutate=mutate) for z in ZEROS]


def main():
    opts = {a.split("=", 1)[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:]}
    mutate = opts.get("--mutate")
    if mutate and "--check" not in opts:
        sys.exit("--mutate goes with --check")
    rows = build(mutate)
    if "--check" in opts:
        with open(OUT, newline="", encoding="utf-8") as fh:
            have = list(csv.reader(fh))
        want = [[str(v) for v in r] for r in rows]
        if have != want:
            print(f"excited_echo_zeros_M{M}.csv differs from the rebuild")
            sys.exit(1)
        print(f"excited_echo_zeros_M{M}.csv: {len(rows) - 1} rows equal the rebuild")
        return
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        csv.writer(fh, lineterminator="\n").writerows(rows)
    print(f"wrote {OUT}: {len(rows) - 1} rows")


if __name__ == "__main__":
    main()
