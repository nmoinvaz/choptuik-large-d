#!/usr/bin/env python3
"""Is the certified limit solution (Theorem 1) the end at D = infinity of the branch D >= 2002 (Theorem 2)? Both have one zero in a ball of the same norm, sum |Y_(j,mu)| rho^j + |omega|.

    python3 limit_join.py CENTER.json box1p.poly.json [--mutate=shift]

The two centers, from the raw-data repository: I361-modes/infinity/CENTER.json (nk_cert.py, radius 1.4e-18) and I89-cone-sprite/centers/box1p.poly.json.xz, unpacked (nk_box.py on D >= 2002, radius
8.26e-15, data/cone_range.csv). The zeros are one if the small ball lies in the large one. Also prints the size of the mode of rate 2 at the center, h = Y_u + p (2T + 1 + omega d_theta) Y with
p + omega p' = -Y(0,theta)^2/4, whose first coefficient must not be 0. Writes limit_join.csv when both hold. Exit 1 if either fails; --mutate=shift moves omega by 1e-13 and must fail."""
import json
import sys

from flint import acb, arb, ctx

ctx.prec = 200
a = [v for v in sys.argv[1:] if not v.startswith("--")]; C, B = (json.load(open(f)) for f in a[:2]); assert C["rho"] == B["rho"] == "41/1024"


def add(Y, rows, s):
    for v in rows: Y[v[0], v[1]] = Y.get((v[0], v[1]), acb(0)) + s * acb(arb(v[2]) + (v[4] if len(v) > 4 else 0), arb(v[3]) + (v[5] if len(v) > 4 else 0))


Y, X = {}, {}; add(Y, C["Y"], 1); w = arb(C["omega"])
for k, rows in enumerate(B["Y"]): add(X, rows, (-1) ** k)      # e = 0 is the end s = -1 of the box
wb = sum(((-1) ** k * arb(v) for k, v in enumerate(B["w"])), arb(0)) + (arb("1e-13") if "--mutate=shift" in sys.argv else 0)
gap = sum((abs(Y.get(k, acb(0)) - X.get(k, acb(0))) for k in Y.keys() | X.keys()), arb(0)) + abs(w - wb); ok = bool(gap + arb("1.4e-18") < arb("8.26e-15"))
print(f"centers {gap.str(3)} apart, radii 1.4e-18 and 8.26e-15: {'one ball lies in the other, the same solution' if ok else 'NOT SHOWN'}")
Y0 = {m: v for (j, m), v in Y.items() if j == 0}; i = acb(0, 1)
q = lambda n: sum((Y0[m] * Y0[n - m] for m in Y0 if n - m in Y0), acb(0))
h1 = Y[1, 1] + sum((-q(1 - m) / 4 / (1 + i * (1 - m) * w) * (1 + i * m * w) * Y0[m] for m in Y0), acb(0))
size = abs(h1); print(f"first coefficient of the mode of rate 2 at the center: {size.str(6)}, against |Y(0,1)| = {abs(Y0[1]).str(6)}"); ok2 = bool(size > 1)
if ok and ok2 and "--mutate=shift" not in sys.argv:
    from pathlib import Path
    Path(__file__).with_name("limit_join.csv").write_text(f"quantity,value\ncenter_distance,{float(gap):.6e}\nmode2_first_coefficient,{float(size):.6f}\n")
sys.exit(int(not (ok and ok2)))
