#!/usr/bin/env python3
"""Referee's check for paper/math: do all balls that the paper calls "the balls of Theorem 2" hold one and the same solution?

The paper uses two sets of balls. Table I prints data/nk_box1.json to nk_box4.json. The light cone (data/cone_range.csv) and the limit
(limit_join.py) use later runs of ranges 1 to 3 with other centers. Here the centers are compared as polynomials in e, in ball arithmetic:
  within a range  sup over e of |older(e) - later(e)| <= sum over k of the norms of the differences of the Chebyshev coefficients
  at the ends     the distance of the centers of neighboring ranges at the common e, for Table I and for the later set
  at e = 0        the center of the run at D = infinity against both centers of range 1
Two balls hold one solution if (distance) + (smaller radius) <= (larger radius).

  python3 paper_review_math_joins.py DIR DATA [--csv FILE] [--mutate shift|swap]
DIR holds box1.json box1p.json box2.json box2p.json box3.json box3p.json box4.json CENTER.json, from the raw-data repository:
  I361-modebox-mm5/first/poly_box1.json.xz, I361-joins-mm5/poly_box2.json.xz and poly_box3.json.xz, I89-cone-sprite/centers/box?p.poly.json.xz,
  poly.json of I361-box4-win2/box4_join_inputs.tar.xz, I361-modes/infinity/CENTER.json.
DATA is solver/inner_conv/data. Controls, must exit 1: shift (omega of the later centers moved by 1e-10), swap (range 2 against range 3).
"""
import csv
import json
import os
import sys

from flint import acb, arb, ctx

ctx.prec = 200
args = [v for v in sys.argv[1:] if not v.startswith("--")]
opt = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
mut = opt.get("mutate", "")
DIR, DATA = args[:2]


def value(v):
    lo = len(v) > 4
    return acb(arb(v[2]) + (arb(v[4]) if lo else 0), arb(v[3]) + (arb(v[5]) if lo else 0))


def load(name):
    o = json.load(open(os.path.join(DIR, name + ".json")))
    assert o["rho"] == "41/1024", (name, o["rho"])
    many = isinstance(o.get("w"), list)
    w = [arb(x) for x in o["w"]] if many else [arb(o["omega"])]
    Y = [{(v[0], v[1]): value(v) for v in rows} for rows in (o["Y"] if many else [o["Y"]])]
    if mut == "shift" and name.endswith("p"):
        w[0] += arb("1e-10")
    return w, Y


def dist(a, b):
    return sum((abs(a[1].get(k, acb(0)) - b[1].get(k, acb(0))) for k in a[1].keys() | b[1].keys()), arb(0)) + abs(a[0] - b[0])


def end(p, s):
    """the center at the end s = 1 or -1 of its range"""
    Y = {}
    for k, rows in enumerate(p[1]):
        for q, v in rows.items():
            Y[q] = Y.get(q, acb(0)) + (s ** k) * v
    return sum((s ** k * v for k, v in enumerate(p[0])), arb(0)), Y


def whole(p, q):
    n = max(len(p[0]), len(q[0]))
    at = lambda u, k: (u[0][k], u[1][k]) if k < len(u[0]) else (arb(0), {})
    return sum((dist(at(p, k), at(q, k)) for k in range(n)), arb(0))


rec = {i: json.load(open(os.path.join(DATA, f"nk_box{i}.json"))) for i in (1, 2, 3, 4)}
rad = {str(i): arb(rec[i]["radius"]) for i in rec}
for r in csv.DictReader(open(os.path.join(DATA, "cone_range.csv"))):
    if r["end"] == "all" and r["box"] != "4":
        rad[r["box"] + "p"] = arb(r["r"])
c = {k: load("box" + k) for k in ("1", "1p", "2", "2p", "3", "3p", "4")}
c["inf"], rad["inf"] = load("CENTER"), arb("1.4e-18")
if mut == "swap":
    c["2p"] = c["3p"]
for i in (1, 2, 3, 4):       # the stored center is the one of the record
    d = sum((abs(arb(x) - y) for x, y in zip(rec[i]["w"], c[str(i)][0])), arb(0))
    print(f"range {i}: omega of the record against the stored center: {float(d.abs_upper()):.1e}")
    if not d < arb("1e-15"):
        print("FAIL  not the center of the record")
        sys.exit(1)
out, bad = [], 0


def test(what, d, a, b):
    global bad
    small, big = (a, b) if rad[a] < rad[b] else (b, a)
    ok = bool(d + rad[small] <= rad[big])
    bad += not ok
    out.append([what, a, b, f"{float(d.abs_upper()):.3e}", f"{float(rad[a].abs_upper()):.3e}", f"{float(rad[b].abs_upper()):.3e}", int(ok)])
    print(("ok    " if ok else "FAIL  ") + f"{what}: {a} against {b}: distance {out[-1][3]}, radii {out[-1][4]} and {out[-1][5]}", flush=True)


for i in "123":
    test(f"range {i} for every e", whole(c[i], c[i + "p"]), i, i + "p")
for i, j in ("12", "23", "34"):
    test(f"end between {i} and {j}, Table I", dist(end(c[i], 1), end(c[j], -1)), i, j)
for i, j in (("1p", "2p"), ("2p", "3p"), ("3p", "4")):
    test(f"end between {i} and {j}, later set", dist(end(c[i], 1), end(c[j], -1)), i, j)
one = (c["inf"][0][0], c["inf"][1][0])
for i in ("1", "1p"):
    test("e = 0", dist(end(c[i], -1), one), i, "inf")
if opt.get("csv"):
    with open(opt["csv"], "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([["where", "a", "b", "distance", "radius_a", "radius_b", "one_solution"]] + out)
print(f"{bad} failures")
sys.exit(1 if bad else 0)
