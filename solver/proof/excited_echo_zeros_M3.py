#!/usr/bin/env python3
"""The table of proof/A_lemmas_M.md 7.2: Theorem A(3) at the zeros of the second, third and fourth echoing solutions.

Writes data/excited_echo_zeros_M3.csv, one row per zero, from the certificate files in data/ and the stored runs of the
hypotheses in lemmas_M_runs/echo_zeros_M3/. It reads files only and runs no integration.

    python3 excited_echo_zeros_M3.py                  write the table
    python3 excited_echo_zeros_M3.py --check          rebuild it and compare with the stored file (exit 1 if they differ)
    python3 excited_echo_zeros_M3.py --check --mutate=margin|sha|frame|rho
        the rebuild with one input spoiled: a Krawczyk margin made negative, one digit of a certificate's sha256
        changed, a frame-test run made to fail, a rho_6a above 1. Each must exit 1.

A row is refused (exit 1) unless its certificate passes (all four margins above 0), its frame test has six passing runs
with the smallest margin above +0.2, rho_6a < 1, lemma S closes and the covering's gluing check passes.
Needs only the standard library. The hash is sha256 of the stored file."""
import csv
import hashlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
RUNS = os.path.join(HERE, "lemmas_M_runs", "echo_zeros_M3")
OUT = os.path.join(DATA, "excited_echo_zeros_M3.csv")

# tag, name, table (A, w/w_inf) as quoted by the task (second_zero_by_M.csv; notes/HARMONY.md, M = 3 row),
# the record box's file, its point file, lemma S's radius rp and the covering's radius, the start radius R0.
ZEROS = [
    ("e2b", "second", (3.770595, 1.128593), "A_M_box_M3_e2b_1e-17.json", "A_M_point_M3_e2b.json", "0.08", "0.0741"),
    ("ez1b", "Z1 (third)", (4.324200, 1.126256), "A_M_box_M3_ez1b_1e-17.json", "A_M_point_M3_ez1b.json", "0.07",
     "0.0741"),
    ("ez2b", "Z2 (fourth)", (5.003616, 1.403651), "A_M_box_M3_ez2b_1e-23.json", "A_M_point_M3_ez2b.json", "0.07",
     "0.05"),
]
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


def build(mutate=None):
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
            print("excited_echo_zeros_M3.csv differs from the rebuild")
            sys.exit(1)
        print(f"excited_echo_zeros_M3.csv: {len(rows) - 1} rows equal the rebuild")
        return
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        csv.writer(fh, lineterminator="\n").writerows(rows)
    print(f"wrote {OUT}: {len(rows) - 1} rows")


if __name__ == "__main__":
    main()
