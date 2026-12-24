#!/usr/bin/env python3
"""Low-frequency zeros of the D = infinity problem besides x2, by the number of harmonics M (#1326). x2's table is
x2_zero_by_M.py's. "new" is the M = 3 zero near (A, omega/omega_inf) = (7.012, 0.5025). There are more zeros along the
same curve: they are "new_" and A to three places, and none is paired with a zero at another M (no shift), since several
lie within one spacing of each other. "x1" at M = 3 is hp/i1080/zeros.csv's row; its M = 5 row is the zero that Newton
in (A, omega) on r1 (third_zero.py locate) reaches from that M = 3 place, which does not show by itself that it is x1's
continuation.

    python3 solver/inner_stokes/low_zeros_by_M.py RAW/I1326-macm3-lowzero solver/inner_stokes/data/low_zeros_by_M.csv

(from the root). Every zero is m7_zero_mp.py's record of a full Newton run (third_zero.py zero) at radius 0.15 and at
0.12, read as point plus full step. The script exits 1 and writes nothing unless each record's last full step is at
most 1e-8, the two radii agree to 1e-6 in (A, omega/omega_inf), and the known zero x2 at M = 5, found by the same
commands, agrees with hp/i1080/zeros.csv to 1e-6. Each --mutate=step|radius|control breaks one of these and must exit 1.
The "new_" rows at M = 5 are solved at --prec=160 --num_tol=1e-28 --num_n=26: at the other rows' 128 bits and 1e-22 the
two radii of the one near A = 6.944 differ by 7e-7 in A.
The columns are x2_zero_by_M.py's.
"""
import csv
import json
import os
import sys
from decimal import Decimal
from math import hypot

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RADII = ("0.15", "0.12")
# (zero, M, folder of the two records zero_r0.15.json and zero_r0.12.json)
ZEROS = [("new_6.436", 3, "m3b"), ("new_6.732", 3, "m3c"), ("new", 3, "m3new"), ("new_6.793", 5, "z3/p160"),
         ("new_6.944", 5, "new5/p160"), ("new_7.092", 5, "z2/p160"), ("x1", 5, "x1m5")]
# rows taken as they are from hp/i1080/zeros.csv
STORED = [("x1", 3)]
CONTROL = ("x2", 5, "x2m5")


def solved(raw, folder, mutate):
    """[(point plus full step as Decimals, last full step)] of the folder's records at the two radii"""
    out = []
    for rho in RADII:
        with open(os.path.join(raw, folder, f"zero_r{rho}.json")) as fh:
            d = json.load(fh)
        assert d["path"][2] == rho, f"{folder}: record is at radius {d['path'][2]}, not {rho}"
        h = d["history"][-1]
        p = [Decimal(x) for x in h["p_out"]]
        step = max(h["full_step_outer"], h["full_step_inner"])
        if mutate == "step":
            step += 2e-8
        if mutate == "radius" and rho == RADII[1]:
            p[0] += Decimal("2e-6")
        out.append((p, step))
    return out


def row(name, M, p, q, method, source):
    """one CSV row; p = [A, w, B3, C3, ...], q = the same zero's p at M - 2, or None"""
    F = [p[0]] + [hypot(p[k], p[k + 1]) for k in range(2, M + 1, 2)]
    ratio = [f"{b / a:.4f}" for a, b in zip(F, F[1:])] + ["", "", ""]
    return {"zero": name, "M": M, "A": f"{p[0]:.9f}", "w_over_winf": f"{p[1]:.9f}", "F3_over_F1": ratio[0],
            "F5_over_F3": ratio[1], "F7_over_F5": ratio[2],
            "shift_from_M_minus_2": f"{hypot(p[0] - q[0], p[1] - q[1]):.4f}" if q else "",
            "method": method, "source": source}


def main(raw, out, mutate=None):
    with open(os.path.join(ROOT, "hp/i1080/zeros.csv")) as fh:
        stored = {(r["zero"], int(r["M"])): r for r in csv.DictReader(fh) if r["zero"].startswith("x") and r["A"]}
    bad, rows, prev = [], [], {}
    for name, M in STORED:
        prev[name] = [float(stored[name, M][k]) for k in ("A", "wf", "B3", "C3")]
        rows.append(row(name, M, prev[name], None, "stored", "hp/i1080/zeros.csv"))
    for name, M, folder in [CONTROL] + ZEROS:
        s = solved(raw, folder, mutate)
        apart = float(max(abs(a - b) for a, b in zip(s[0][0][:2], s[1][0][:2])))
        step = max(x[1] for x in s)
        if step > 1e-8:
            bad.append(f"{name} M = {M}: full step {step:.1e} above 1e-8")
        if apart > 1e-6:
            bad.append(f"{name} M = {M}: the radii differ by {apart:.1e} in (A, w/w_inf)")
        p = [float(x) for x in s[0][0]]
        assert len(p) == M + 1, f"{folder}: {len(p)} values at M = {M}"
        if (name, M, folder) == CONTROL:
            ref = [float(stored[name, M][k]) for k in ("A", "wf")]
            if mutate == "control":
                ref[0] += 1e-4
            off = max(abs(a - b) for a, b in zip(p, ref))
            print(f"control {name} M = {M}: A {p[0]:.9f}, w/w_inf {p[1]:.9f}; {off:.1e} from hp/i1080/zeros.csv")
            if off > 1e-6:
                bad.append(f"control {name} M = {M}: {off:.1e} from the stored zero")
            continue
        rows.append(row(name, M, p, prev.get(name), "m7_zero_mp.py Newton, radii 0.15 and 0.12",
                        f"I1326-macm3-lowzero/{folder}/zero_r0.15.json"))
        prev[name] = p
        print(f"{name} M = {M}: A {p[0]:.9f}, w/w_inf {p[1]:.9f}; full step {step:.1e}, radii differ by {apart:.1e}")
    if bad:
        print("FAIL: " + "; ".join(bad))
        return 1
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{out}: {len(rows)} rows")
    return 0


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
    muts = [a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")]
    if len(args) != 2 or any(m not in ("step", "radius", "control") for m in muts):
        sys.exit(__doc__)
    sys.exit(main(args[0], args[1], muts[0] if muts else None))
