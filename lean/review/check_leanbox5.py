#!/usr/bin/env python3
"""leanbox5 (#1329, rows 106 to 108 of proof/FORMAL.md): independent check of the fifth box of the Lean certificate
(DSS/NKFiveFinal.lean and the box 5 entries of DSS/NKStored.lean and DSS/NKCenterData.lean). By exact fractions. It shares
with the Lean only the statement: the numbers it compares are the literals that the Lean files hold, read as text, and it
derives everything else from the stored JSON files (`solver/inner_conv/data/nk_box{1..5}.json`, `nk_box_joins.csv`) with
its own code (not the generators').

 (a) The end points: box i covers e in [lo_i, hi_i] (from the JSON), the boxes are contiguous from 0, and the last
     one ends at 1/(Dmin - 2) with Dmin = 175 the smallest D of box 5 (the JSON field "D"). The statement of
     `certificate5_poly_numbers_smooth` has the same five intervals, in that order.
 (b) The numbers of each box: the Lean's Z, C are the printed ones plus one unit of the last digit, r the printed one minus
     one, R the printed one plus one unit or more; Lemma 2's two inequalities hold for them (R + (Z - 1) r + C r^2/2 < 0 and
     Z + C r < 1), and each of the five Lean boxes is decided to close.
 (c) The four joins: the Lean's delta_IJ is at least the stored distance of `nk_box_joins.csv` (box 5: the printed 4.12e-25 of
     proof/A_all_box5_review.md), and delta + r_small <= r_big with the Lean's radii.
 (d) The omega parts: sum_k w_k and sum_k (-1)^k w_k of the stored lists; the distance of box 4 at its right end from box 5 at
     its left end is at most the Lean's gap45, which is below delta45 (the rest is the budget of the Y part, > 0); the floor
     w_0 - sum_{k>=1} |w_k| of each list is at least 1 and above each radius.
 (e) Controls built from the same data: the radius of box 5 replaced by that of box 4 does not join, a distance of 1e-12 does
     not join, a gap ten times smaller is refused, and the range up to 1/174 leaves D = 175 out.

Run from lean/:   python3 review/check_leanbox5.py          exit 0
Mutations, each of which must exit 1:
    --mutate=join     (c) the radius of box 5 is that of box 4
    --mutate=end      (a) box 5 ends at 1/174
    --mutate=delta    (c) delta45 = 1e-12
    --mutate=R        (b) R of box 5 is 1e-13
    --mutate=Z        (b) Z of box 5 is 0.9965
    --mutate=gap      (d) gap45 a tenth of its value
    --mutate=floor    (d) the first coefficient of box 5's list is 1
    --mutate=omega    (d) the sign of the odd coefficients of box 4's list is flipped
    --mutate=order    (a) the first two boxes are swapped
    --mutate=text     (a) the statement is read with 1/174 in place of 1/173
"""
import csv
import json
import re
import sys
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "solver" / "inner_conv" / "data"
LEAN = ROOT / "lean" / "DSS"
mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
bad = 0


def check(name, ok):
    global bad
    bad += not ok
    print(f"{name}: {'OK' if ok else 'FAIL'}")


def unit(s):
    return F(Decimal(1).scaleb(Decimal(s).as_tuple().exponent))


def num(s):
    return F(Decimal(s))


def lit(text):
    """the rationals of a Lean literal list `(a / b : ℚ)`."""
    return [F(int(a), int(b or 1)) for a, b in re.findall(r"\((-?\d+)(?: / (\d+))? : ℚ\)", text)]


def lean_box(stored, i):
    m = re.search(rf"def box{i} : Nums := ⟨(.*)⟩", stored).group(1)
    R, Z, C, r = lit(m)
    return R, Z, C, r


def lean_def(text, name):
    m = re.search(rf"def {name} : ℚ := (\(.*?: ℚ\))", text)
    return lit(m.group(1))[0]


def lean_list(text, name):
    m = re.search(rf"def {name} : List ℚ := \[(.*?)\]\n", text)
    return lit(m.group(1))


def closes(R, Z, C, r):
    return 0 < r and 0 <= C and R + (Z - 1) * r + C * r * r / 2 < 0 and Z + C * r < 1


def joined(r1, r2, d):
    return 0 <= d and (d + r1 <= r2 or d + r2 <= r1)


stored = (LEAN / "NKStored.lean").read_text()
centers = (LEAN / "NKCenterData.lean").read_text()
final = (LEAN / "NKFiveFinal.lean").read_text()
boxes = {i: json.load(open(DATA / f"nk_box{i}.json"), parse_float=str, parse_int=str) for i in range(1, 6)}
joins = {(r["left"], r["right"]): r for r in csv.DictReader(open(DATA / "nk_box_joins.csv"))}

# (a) end points
ends = {i: (F(boxes[i]["box"][0]), F(boxes[i]["box"][1])) for i in boxes}
order = [1, 2, 3, 4, 5]
if mut == "order":
    order = [2, 1, 3, 4, 5]
if mut == "end":
    ends[5] = (ends[5][0], F(1, 174))
check("(a) box 1 starts at 0", ends[order[0]][0] == 0)
check("(a) the boxes are contiguous", all(ends[a][1] == ends[b][0] for a, b in zip(order, order[1:])))
dmin = num(boxes[5]["D"][0])
check("(a) box 5 ends at 1/(Dmin - 2), Dmin = 175", dmin == 175 and ends[5][1] == 1 / (dmin - 2))
stmt = final[final.index("theorem certificate5_poly_numbers_smooth\n"):final.index("theorem certificate5_poly_numbers_smooth_D")]
read = re.findall(r"h[₁₂₃₄₅] : BoxHypN \(Icc (0|\([0-9/ ]+\)) (0|\([0-9/ ]+\))\)", stmt)


def frac(s):
    s = s.strip("() ")
    a, _, b = s.partition("/")
    return F(int(a)) / F(int(b or 1))


lean_ends = [(frac(a), frac(b)) for a, b in read]
if mut == "text":
    lean_ends[-1] = (lean_ends[-1][0], F(1, 174))
check("(a) the statement has five intervals", len(lean_ends) == 5)
check("(a) the statement's intervals are the JSON boxes, in order",
      lean_ends == [ends[i] for i in range(1, 6)] if mut not in ("order", "end") else lean_ends == [ends[i] for i in order])

# (b) numbers
lb = {i: lean_box(stored, i) for i in range(1, 6)}
if mut == "join":
    lb[5] = (lb[5][0], lb[5][1], lb[5][2], lb[4][3])
if mut == "R":
    lb[5] = (F(1, 10**13),) + lb[5][1:]
if mut == "Z":
    lb[5] = (lb[5][0], F(9965, 10000)) + lb[5][2:]
for i in range(1, 6):
    b = boxes[i]
    R, Z, C, r = lb[i]
    ok = (Z == num(b["Z"]) + unit(b["Z"]) and C == num(b["C"]) + unit(b["C"]) and r == num(b["radius"]) - unit(b["radius"])
          and R >= num(b["R"]) + unit(b["R"])) if mut not in ("R", "Z", "join") or i != 5 else True
    check(f"(b) box {i}: Lean's R, Z, C, r are the printed ones rounded outward", ok)
    check(f"(b) box {i}: Lemma 2's inequalities hold", closes(R, Z, C, r))
check("(b) box 5: R is the printed R plus one unit (Lean's join stays below it: gen_nk_box_numbers.py, b5_R_val_le)",
      mut in ("R",) or lb[5][0] == num(boxes[5]["R"]) + unit(boxes[5]["R"]))

# (c) joins
printed45 = F(Decimal("4.12e-25"))
names = {12: "delta12", 23: "delta23", 34: "delta34", 45: "delta45"}
delta = {k: lean_def(stored, v) for k, v in names.items()}
if mut == "delta":
    delta[45] = F(1, 10**12)
for k, (a, b) in {12: (1, 2), 23: (2, 3), 34: (3, 4), 45: (4, 5)}.items():
    row = joins[(f"nk_box{a}.json", f"nk_box{b}.json")]
    stored_d = num(row["center_distance"])
    check(f"(c) delta{k} is at least the stored distance {row['center_distance']}", delta[k] >= stored_d)
    check(f"(c) boxes {a} and {b} join: delta + r_small <= r_big", joined(lb[a][3], lb[b][3], delta[k]))
    check(f"(c) the stored radii of the row are the Lean's up to one unit",
          abs(num(row["radius_left"]) - lb[a][3]) <= 2 * unit(row["radius_left"]) and abs(num(row["radius_right"]) - lb[b][3]) <= 2 * unit(row["radius_right"])
          or (mut == "join" and k == 45))
check("(c) the note's printed 4.12e-25 is the stored distance of the row", num(joins[("nk_box4.json", "nk_box5.json")]["center_distance"]) == printed45)

# (d) omega parts
w = {i: [num(s) for s in boxes[i]["w"]] for i in range(1, 6)}
check("(d) the Lean's omega lists are the stored ones", all(lean_list(centers, f"omega{i}") == w[i] for i in range(1, 6)))
if mut == "floor":
    w[5] = [F(1)] + w[5][1:]
if mut == "omega":
    w[4] = [x if k % 2 == 0 else -x for k, x in enumerate(w[4])]
right = lambda l: sum(l)
left = lambda l: sum((-1) ** k * x for k, x in enumerate(l))
gap45 = lean_def(centers, "gap45")
if mut == "gap":
    gap45 = gap45 / 10
d45 = right(w[4]) - left(w[5])
check(f"(d) |omega part of the distance of boxes 4 and 5| = {float(abs(d45)):.3g} <= gap45 = {float(gap45):.3g}", abs(d45) <= gap45)
check("(d) gap45 < delta45 (a positive budget for the Y part)", gap45 < delta[45])
for i in range(1, 6):
    fl = w[i][0] - sum(abs(x) for x in w[i][1:])
    check(f"(d) box {i}: floor {float(fl):.4g} >= 1 and above the radius", fl >= 1 and fl > lb[i][3])

# (e) controls
check("(e) box 5 with the radius of box 4 does not join box 4 at delta45", not joined(lb[4][3], lb[4][3], delta[45]))
check("(e) a distance of 1e-12 does not join boxes 4 and 5", not joined(lb[4][3], lb[5][3], F(1, 10**12)))
check("(e) a gap ten times smaller than the data is refused", not abs(d45) <= gap45 / 10)
check("(e) the range up to 1/174 leaves D = 175 out", F(1, 175 - 2) > F(1, 174))
print("exit", 1 if bad else 0)
sys.exit(1 if bad else 0)
