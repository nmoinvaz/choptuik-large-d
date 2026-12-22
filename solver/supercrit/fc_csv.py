#!/usr/bin/env python3
"""Collect formal_check.py logs into CSV rows (stdout): one row per log with the fitted exponents of |E1/c|, |E2|,
|E3|, |E4| and the residuals times n^(K+1) at the largest n. With --momentum, momentum_check.py logs instead: the
fitted exponent of |R_M| and |R_M| n^(K+2) at the largest n. Exit 1 if a log has no exponent line.

    python3 fc_csv.py logs/formal_check_K2_tauf.log logs/formal_check_K2_tauf_mut_drop.log > formal_check.csv
    python3 fc_csv.py --momentum logs/momentum_check_*.log > momentum_check.csv

The logs are in I1318-moved/solver/supercrit/logs/ of the raw-data repository (choptuik-large-d-raw).
"""
import csv
import re
import sys

w = csv.writer(sys.stdout, lineterminator="\n")
if "--momentum" in sys.argv:
    w.writerow(["log", "pickle", "K", "profile", "mutation", "exp_RM", "expected", "n_max", "RM_nK2", "verdict"])
    ok = True
    for path in [a for a in sys.argv[1:] if not a.startswith("--")]:
        text = open(path).read()
        head = re.search(r"^(\S+): K = (\d+), profile (\w+)(?:, mutation (\w+))?", text, re.M)
        ex = re.search(r"fitted exponent \(n = [^)]*\): (\S+)\s+\(expected (-?\d+)\)", text)
        rows = re.findall(r"n =\s*(\d+):.*x n\^\d+: (\S+)", text)
        verdict = "PASS" if re.search(r"^PASS", text, re.M) else ("FAIL" if re.search(r"^FAIL", text, re.M) else "")
        if not (head and ex and rows):
            print(f"no momentum_check result in {path}", file=sys.stderr)
            ok = False
            continue
        w.writerow([path.split("/")[-1], head.group(1).split("/")[-1], head.group(2), head.group(3), head.group(4) or "",
                    ex.group(1), ex.group(2), rows[-1][0], rows[-1][1], verdict])
    sys.exit(0 if ok else 1)
w.writerow(["log", "pickle", "K", "profile", "mutation", "exp_E1c", "exp_E2", "exp_E3", "exp_E4", "expected",
            "n_max", "E1c_nK1", "E2_nK1", "E3_nK1", "E4_nK1", "verdict"])
ok = True
for path in [a for a in sys.argv[1:] if not a.startswith("--")]:
    text = open(path).read()
    head = re.search(r"^(\S+): K = (\d+), profile (\w+)(?:, mutation (\w+))?", text, re.M)
    ex = re.search(r"fitted exponents \(n = [^)]*\): (\S+) (\S+) (\S+) (\S+)\s+\(expected (-?\d+)\)", text)
    rows = re.findall(r"n =\s*(\d+):.*x n\^\d+: (\S+) (\S+) (\S+) (\S+)", text)
    verdict = "PASS" if re.search(r"^PASS", text, re.M) else ("FAIL" if re.search(r"^FAIL", text, re.M) else "")
    if not (head and ex and rows):
        print(f"no formal_check result in {path}", file=sys.stderr)
        ok = False
        continue
    w.writerow([path.split("/")[-1], head.group(1).split("/")[-1], head.group(2), head.group(3), head.group(4) or "",
                *ex.groups()[:4], ex.group(5), rows[-1][0], *rows[-1][1:], verdict])
sys.exit(0 if ok else 1)
