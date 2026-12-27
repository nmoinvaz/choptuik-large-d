#!/usr/bin/env python3
"""second_box_plan_361.py LOG --own=V --high=V [--K=9] [--R=4e-17] [--C=1.2e13] [--op=490] [--tau=V]: how many samples nk_box.py needs for a box, by the arithmetic of its `join`
(#361, proof/A_all_second_box.md). A forecast, not a certificate.

LOG is a log of second_box_forecast_361.py or second_box_reach_361.py; the script reads its last "|Y_m| ... |X_m|" and "ellipses:" lines, the bounds B on the box.
--own is the largest near column at a node with its cut and rounding terms, --high the larger of the far columns, --R the X'F at a node, --C the second derivative, --op
the operator norm in tau. tau is that of --xsum=small with K nodes (--default: the allowance without the option), or --tau, the largest tau
a sample printed, which also holds the term of H frozen above the power N. It prints, for the smallest odd N that closes and for
N + 2 and N + 4, Z, X'F on the box and the radius."""
import re
import sys

import numpy as np

kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
text = open([v for v in sys.argv[1:] if not v.startswith("--")][0], encoding="utf-8", errors="replace").read()
nX = np.array([float(v) for v in re.findall(r"\|X_m\|((?: [0-9.e+-]+)+)", text)[-1].split()])
B = [(float(r), float(a), float(b)) for r, a, b in re.findall(r"([0-9.]+): ([0-9.e+infa]+), ([0-9.e+infa]+);", [s for s in text.splitlines() if "ellipses:" in s][-1])]
K, own, high = int(kw.get("K", 9)), float(kw["own"]), float(kw["high"])
R, C, op = float(kw.get("R", 4e-17)), float(kw.get("C", 1.2e13)), float(kw.get("op", 490))
allow = 20 * K * 2.3e-16 * nX.sum() if "default" in kw else 2.3e-16 * (nX[0] + (K + 2) * nX[1:].sum())
tau = float(kw["tau"]) if "tau" in kw else allow * (2 + op)


def between(most, t, col, N):
    best = np.inf
    for r, *b in B:
        for d in range(1, N):
            eps = 2 * b[col] * r ** -float(d) / (r - 1)
            cos = np.cos(np.pi * d / (2 * N)) - d * N * 2 ** -30
            if cos > 0 and np.isfinite(eps):
                best = min(best, (most + t + eps) / cos + eps + t)
    return best


print(f"K {K}, own {own}, high {high}, X'F at a node {R:.1e}, C {C:.2e}, tau {tau:.3g}")
found = []
for N in range(3, 200, 2):
    Z = max(between(own, tau, 0, N), high)
    XF = between(R, 0.0, 1, N)
    if not Z < 1 or not np.isfinite(XF):
        continue
    r = 2 * XF / max(1e-3, 1 - Z)
    left = XF + (Z - 1) * r + C * r * r / 2
    if left < 0 and Z + C * r < 1:
        found.append(N)
        print(f"N {N}: Z {Z:.4f}, X'F {XF:.2e}, r {r:.2e}, R + (Z - 1) r + C r^2/2 = {left:.2e}")
        if len(found) == 3:
            break
if not found:
    print("DOES NOT CLOSE for any N below 200")
sys.exit(0 if found else 1)
