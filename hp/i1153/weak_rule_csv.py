#!/usr/bin/env python3
"""The amplification / source rule of the tilted Newton step at D 3.010875, M 320 and M 384, from jac_diag's and
weak_rule.py's result files.

    python3 weak_rule_csv.py DIR OUT.csv [--mutate=rule]

DIR is I1153-dh610/nh/D3.010875 of the raw-data repository. Each row is one M: its state, the four smallest singular
values, the delta component and leading centre harmonic of the weakest vector, the step's max |dz|, the share of the
step in the 8 weakest right singular vectors (squared), those vectors' p1 energy at k >= 0.9 M, F's p1 energy at
k >= 0.9 M, and the verdict. The verdict is recomputed from the shares by the rule (AMPLIFICATION if the span share and
the vectors' high share are both >= 0.5; SOURCE if the span share is < 0.2 and F's high share >= 0.2; else MIXED) and
must equal the stored one. Exits 1 when a file is missing, a file's M is not its row's, sigma is not ascending or a
verdict differs; --mutate=rule moves the 0.5 bars to 0.7, so the M 384 verdict must differ.
"""
import csv
import json
import os
import sys

CASES = [(320, "diag/nhd310875s_D3.010875_M320.json", "weak_rule_m320_start.json"),
         (384, "diag/nhd17m384_D3.010875_M384.json", "weak_rule_m384.json")]
COLS = ["M", "D", "state", "sigma_1", "sigma_2", "sigma_3", "sigma_4", "delta_component_1", "harmonic_1", "max_dz",
        "span_share", "high_share", "F_high_share", "verdict", "diag_file", "rule_file"]


def verdict(span, hv, fh, bar):
    if span >= bar and hv >= bar:
        return "AMPLIFICATION"
    if span < 0.2 and fh >= 0.2:
        return "SOURCE"
    return "MIXED"


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    src, out = args
    bar = 0.7 if "--mutate=rule" in sys.argv else 0.5
    rows, bad = [], []
    for M, diag, rule in CASES:
        try:
            d = json.load(open(os.path.join(src, diag)))
            r = json.load(open(os.path.join(src, rule)))
        except OSError as e:
            sys.exit(f"weak_rule_csv: {e}")
        sv = [x["sigma"] for x in d["singular"]][:4]
        if d["M"] != M:
            bad.append(f"{diag}: M {d['M']}, not {M}")
        if sv != sorted(sv):
            bad.append(f"{diag}: sigma not ascending")
        v = verdict(r["span"], r["hv"], r["F_high"], bar)
        if v != r["verdict"]:
            bad.append(f"M {M}: the rule gives {v}, the file says {r['verdict']}")
        w = d["singular"][0]
        rows.append(dict(M=M, D=d["D"], state=d["state"], **{f"sigma_{i + 1}": f"{s:.6e}" for i, s in enumerate(sv)},
                         delta_component_1=f"{w['delta_component']:.3e}", harmonic_1=w["centre_harmonics"][0][1],
                         max_dz=f"{float(d['dz']):.6e}", span_share=f"{r['span']:.4f}", high_share=f"{r['hv']:.4f}",
                         F_high_share=f"{r['F_high']:.4f}", verdict=r["verdict"], diag_file=diag, rule_file=rule))
    with open(out, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=COLS)
        wr.writeheader()
        wr.writerows(rows)
    for row in rows:
        print(f"M {row['M']}: sigma_1 {row['sigma_1']} (k {row['harmonic_1']}), span {row['span_share']}, high "
              f"{row['high_share']}, F high {row['F_high_share']}: {row['verdict']}")
    if bad:
        print("FAIL: " + "; ".join(bad))
        sys.exit(1)
    print(f"{len(rows)} rows to {out}, every verdict as the rule gives it")


if __name__ == "__main__":
    main()
