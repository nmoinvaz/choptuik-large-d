#!/usr/bin/env python3
"""Review of proof/B3_scope.md 15 (#364), assumption A2: how large may the change of variables from lemma S(3)'s (P, V, C) to B5's
(P, Phi, C, theta) be before (H8)(ii) is lost?

lemma S(3) (lemmas_M_runs/lemma6_sector_M3_rp0.1_1e-6.json): |eta_j(z)| <= (rho_S / w_j) |z|^k for p, v and |z|^(k+1) for c (fixed_point.py
line 312), k = 20, on D, which contains 0 <= arg z <= 2 alpha = 1.87 for |z| <= 0.0039.  On the arc |z| = n^(2 gamma - 1) = n^-0.4.
Phi = V + [(C - 1) Q] with Q = V + (1 + s) P (fixed_point.py docstring): no derivative of eta enters, so the change of variables is a
product of eta with constants of size (1 + 3 omega) <= 13 and the l1 sums over harmonics (at most 13 components).  Here F_conv =
13 x 13 x 100 is used as an upper estimate; the note uses 1e6.  For each row of data/b8m3_h8.csv (d0 = 0), the margin delta_ref - (T + R) is
compared with eta_Phi(F) = F * rho_S / w_min * n^(-0.4 k + 1.4); F_max is the factor at which the row's proof would fail.

    python3 b8m3_review_eta.py [--factor=F] [--dref=200]      exit 0 iff every row proved at dref is still proved with eta x factor
    --factor=1e200   the control: exit 1
"""
import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
d = json.load(open(os.path.join(HERE, "lemmas_M_runs", "lemma6_sector_M3_rp0.1_1e-6.json")))
rho_S = float(d["rho_S"].split("+/-")[0].strip("[ ]")) if isinstance(d["rho_S"], str) else float(d["rho_S"])
wmin = min(d["wts_S"])
k = d["k"]
F = float(OPTS.get("factor", str(13 * 13 * 100)))
dref = float(OPTS.get("dref", "200"))
gam = 0.3
ok, worst = True, math.inf
for r in csv.DictReader(open(os.path.join(HERE, "data", "b8m3_h8.csv"))):
    if r["d0"] != "0":
        continue
    L = float(r["L0"])
    T, R = float(r["T_Phi"]), float(r["R_Phi"])
    if T + R > dref:
        continue
    # ln eta in logs: no underflow
    ln_eta = math.log(F) + math.log(rho_S / wmin) + (-(1 - 2 * gam) * k + 2 - 2 * gam) * L
    eta = math.exp(ln_eta) if ln_eta > -700 else 0.0
    slack = dref - (T + R)
    fmax = math.exp(math.log(slack) - ln_eta + math.log(F))
    worst = min(worst, fmax)
    good = eta < slack
    ok &= good
    print(f"ln n = {L:6.2f}: T + R = {T + R:9.4f}, slack {slack:9.4f}, eta(F = {F:.3g}) = {eta:.3g}, F_max = {fmax:.3g}  {'ok' if good else 'LOST'}")
print(f"rho_S = {rho_S:.4g}, w_min = {wmin:.4g}, k = {k}; smallest F_max over the proved rows = {worst:.3g}")
print("A2 HOLDS FOR F = %.3g" % F if ok else "A2 LOST at F = %.3g" % F)
sys.exit(0 if ok else 1)
