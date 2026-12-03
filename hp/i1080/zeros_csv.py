#!/usr/bin/env python3
"""#1080: the two certified M = 3 excited zeros (#1079) and what the M = 5 walks found for them, with the control walk
d's end, as rows of one CSV: zero, M, status, A, w/w_inf, B3, C3, B5, C5, Re R1, Im R1, |R1|, sigma, r1, orientation,
the unapplied step, and the source file and row.

    cd hp && python3 i1080/zeros_csv.py RAW [--control D3DIR] [--d2 D2DIR] [--out zeros.csv]

RAW is a checkout of the raw-data repository holding I1079-macm3/levers/data (Theorem A(M = 3)'s box files),
I1079-macm3/m5/walk_x1b.jsonl (x1's walk, stopped by the rule after its iteration 3), I1080-win2/walk_x2.jsonl (x2's
walk, located at iteration 7, r1 0.17) and I1080-win2/ii_x2_r02.jsonl (x2's located point at r1 0.2). D3DIR is the
control walk's d3/ folder (rows_all.jsonl: d2's row 0 and each d3 row; k<n>/logs/walk.log): its last row is written with
the last walk log's verdict. D2DIR is d2/ (control_walk_d2.jsonl, logs/control_walk_d2.log): its last row is written
with that log's verdict and, from the row's `valued`, whether its centre point was valued. A row's point is the walk
row's (A, w/w_inf) and its harmonics the row's F3 (the solved v there), as zero_mp writes them; |R1| and sigma are the
row's own.
"""
import csv
import json
import math
import os
import re
import sys

FIELDS = ["zero", "M", "status", "A", "wf", "B3", "C3", "B5", "C5", "R1_re", "R1_im", "R1_abs", "sigma", "r1",
          "orientation", "step_dA", "step_dwf", "source"]
BOXES = {"x1": "I1079-macm3/levers/data/A_M_box_M3x1E2_h1e-12_w1e-13.json",
         "x2": "I1079-macm3/levers/data/A_M_box_M3x2E2_h1e-12_w1e-12.json"}
FUND_M5 = ("2.71857918921174", "0.999228403206568")          # Theorem A(5)'s box centre, control_check.py's target


def rows_of(path):
    return [json.loads(line) for line in open(path) if line.strip()]


def walk_row(zero, status, r, r1, src):
    v = list(r["F3"]) + [""] * (4 - len(r["F3"]))
    return dict(zero=zero, M=5, status=status, A=repr(r["A"]), wf=repr(r["wf"]), B3=v[0], C3=v[1], B5=v[2], C5=v[3],
                R1_re=repr(r["re"]), R1_im=repr(r["im"]), R1_abs=f"{math.hypot(r['re'], r['im']):.6e}",
                sigma=f"{r['sig']:.6e}", r1=r1, orientation=r.get("orientation", ""), step_dA=repr(float(r["dA"])),
                step_dwf=repr(float(r["dwf"])), source=src)


def build(raw, d3=None, d2=None):
    out = []
    for z, rel in BOXES.items():
        b = json.load(open(os.path.join(raw, rel)))
        out.append(dict(zero=z, M=3, status=f"certified (Theorem A(M = 3) box, h {b['h']}, w {b['w'][0]})",
                        A=b["p"][0], wf=b["p"][1], B3=b["p"][2], C3=b["p"][3], source=rel))
    rel = "I1079-macm3/m5/walk_x1b.jsonl"
    r = rows_of(os.path.join(raw, rel))[-1]
    out.append(walk_row("x1", "not located (walk stopped by rule 7111416293 after its iteration 3)", r, "0.17",
                        f"{rel}:{r['it']}"))
    rel = "I1080-win2/walk_x2.jsonl"
    r = rows_of(os.path.join(raw, rel))[-1]
    out.append(walk_row("x2", "located (iteration 7)", r, "0.17", f"{rel}:{r['it']}"))
    rel = "I1080-win2/ii_x2_r02.jsonl"
    r = rows_of(os.path.join(raw, rel))[-1]
    out.append(walk_row("x2", "located (check (ii), --iters=0)", r, "0.2", f"{rel}:{r['it']}"))
    out.append(dict(zero="fundamental", M=5, status="certified (Theorem A(5) box centre; control target)",
                    A=FUND_M5[0], wf=FUND_M5[1], source="control_check.py TARGET"))
    if d3:
        rows = rows_of(os.path.join(d3, "rows_all.jsonl"))
        ks = sorted((d for d in os.listdir(d3) if re.fullmatch(r"k\d+", d)), key=lambda d: int(d[1:]))
        log = open(os.path.join(d3, ks[-1], "logs", "walk.log")).read()
        v = [ln.split(":")[0] for ln in log.splitlines() if re.match(r"(NOT )?located:", ln)]
        status = (v[0] if v else "no verdict") + f" (control walk d3, {len(rows) - 1} rows after d2's row 0)"
        out.append(walk_row("control", status, rows[-1], "0.17", f"I1080-dh610/d3/rows_all.jsonl:{len(rows) - 1}"))
    if d2:
        rows = rows_of(os.path.join(d2, "control_walk_d2.jsonl"))
        log = open(os.path.join(d2, "logs", "control_walk_d2.log")).read()
        v = [ln.split(":")[0] for ln in log.splitlines() if re.match(r"(NOT )?located:", ln)]
        ok = all(rows[-1].get("valued", [True]))
        status = ((v[0] if v else "no verdict") + f" by the stop rule (control walk d2, {len(rows) - 1} rows after row 0); "
                  + ("every point valued" if ok else "a point not valued (the centre solve did not converge)"))
        out.append(walk_row("control d2", status, rows[-1], "0.17", f"I1080-dh610/d2/control_walk_d2.jsonl:{len(rows) - 1}"))
    return out


def main(argv):
    pos = [a for a in argv if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    for i, a in enumerate(argv):
        if a in ("--control", "--d2", "--out") and i + 1 < len(argv):
            opt[a[2:]] = argv[i + 1]
            pos = [p for p in pos if p != argv[i + 1]]
    rows = build(pos[0], opt.get("control"), opt.get("d2"))
    w = csv.DictWriter(sys.stdout, fieldnames=FIELDS)
    w.writeheader()
    w.writerows(rows)
    if opt.get("out"):
        with open(opt["out"], "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=FIELDS)
            w.writeheader()
            w.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
