#!/usr/bin/env python3
"""Collect layer_tau_cmp.py and static_front.py logs into CSV rows (stdout). Exit 1 if a log has no result rows.

    python3 layer_csv.py --cmp logs/layer_tau_cmp_25600.log > layer_tau_cmp.csv
    python3 layer_csv.py --reduced logs/static_front.log > static_front_reduced.csv
    python3 layer_csv.py --finite logs/static_front.log > static_front_finite_n.csv

The logs are in I1318-moved/solver/supercrit/logs/ of the raw-data repository (choptuik-large-d-raw).
"""
import csv
import re
import sys

mode, paths = sys.argv[1], sys.argv[2:]
w = csv.writer(sys.stdout, lineterminator="\n")
ok = True
if mode == "--cmp":
    w.writerow(["log", "n", "Ey_kt", "Es_kt", "Ey_fbeta", "Es_fbeta"])
    pat = r"n =\s*(\d+): vs CSS at kt: E_y = (\S+), E_s = (\S+);\s+control, vs CSS at f beta: E_y = (\S+), E_s = (\S+)"
elif mode == "--reduced":
    w.writerow(["log", "k", "Y_s", "Y_inf", "d_inf", "d_inf_over_k", "compactness_behind", "max_d",
                "xi_front_minus_xi_s", "Ychi_over_sqrt2k_at_chi30"])
    pat = r"^\s+([\d.e+-]+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)$"
else:
    w.writerow(["log", "k", "n", "m_s", "kappa_over_sqrt_n", "u_inf_over_n", "d_inf", "rel", "first_layer",
                "rel_first_layer", "E2_residual"])
    pat = (r"k = (\S+), n =\s*(\d+): m_s = (\S+), kappa/sqrt\(n\) at the outer end (\S+), u_inf/n = (\S+) vs d_inf = "
           r"(\S+): rel (\S+);\s+first layer (\S+): rel (\S+);\s+E2 residual (\S+)")
for p in paths:
    rows = re.findall(pat, open(p).read(), re.M)
    if not rows:
        print(f"no rows in {p}", file=sys.stderr)
        ok = False
    for r in rows:
        w.writerow([p.split("/")[-1], *r])
sys.exit(0 if ok else 1)
