#!/usr/bin/env python3
"""#1329 (leanbind, rows 88 to 90): a check of the numbers of `BoxNumbers.Check` (lean/DSS/NKBindNums.lean) that shares only the statement with the
Lean. Pure Python, exact fractions (the stored numbers are doubles and decimals, read exactly), mpmath only where an `exp` occurs. The program's
formulas are written out here from nk_box.py:93-134 and nk_point.py:337-355, not imported.

    python3 review/check_leanbind.py [--data DIR]       DIR: the folder with nk_box_numbers{1..5}.json, nk_box_joins.csv (branch
                                                        wip/i361-box-numbers: solver/inner_conv/data); exit 0
    python3 review/check_leanbind.py --mutate=NAME      exit 1, for each NAME in
                                                        cos eps tau rho closes join q high dg ellipse omega nodeq

  cos      `CosCheck`: the rational lower bound of cos(pi d/2N) of the join (theta = 3.1416 d/(2N)/2^6, six doublings), with the allowance dN 2^-30
  zbox     boxes 1 and 2, column Z: (max own + max tV + eps)/c0 + eps + max tV, eps = 2 B rho^-d/(rho - 1), against the stored Z, with max(high, wide)
  rbox     the same for X'F (R, tF) against the stored R
  closes   `Nums.check` of the stored R, Z, C, r (two inequalities of Lemma 2)
  q        the contraction constant q < 1 at every node
  nodeq    `NodeArith`: Lean's `qbRat` (nk_box.py:93-98's e + de as the right end, eps1 = 0 and 1) from the stored norms `n` and `k` is below 1 at every node
           and at most 1.2 times the stored q (the Lean constant is not the program's q: it is 17% larger)
  join     the stored center distance of two boxes: delta + r_small <= r_big (nk_box_joins.csv)
  high     `zHigh` against the program's `high` of nk_point.py:348 (equal without errf) on random numbers
  dg       `dGF` (second order kept) at most 1.01 times the program's dG of nk_box.py:110 when dE <= 1e-6
  ellipse  `qEll`, `d0Ell`, `opEll` against nk_box.py:121-124 on random numbers
  omega    the column of omega: `1 + XO(A bW opz + Ad G)` with bW = k Z/w, Ad = A k/w is at most the program's 1 + XO(2 + A max(op, (opz Z + G) k/w));
           |d_omega a_p| <= |a_p|/|omega| (`Ad`); and the finding: |a_(0,0)| = 1 + e exceeds the program's Amax = 1/sqrt(1 + w^2) + e
"""
import csv
import json
import math
import random
import re
import sys
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ROOT = Path(__file__).resolve().parents[2]
random.seed(1329)
BOXES = {1: (F(0), F(1, 2000)), 2: (F(1, 2000), F(13, 10000)), 3: (F(13, 10000), F(21, 6250)), 4: (F(21, 6250), F(1, 198)),
         5: (F(1, 198), F(1, 173))}
fails = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)


def dec(s):
    return F(Decimal(str(s)))


def data_dir():
    for a in sys.argv[1:]:
        if a.startswith("--data="):
            return Path(a.split("=", 1)[1])
    for d in (ROOT / "solver" / "inner_conv" / "data", Path.home() / "outleanbind" / "data"):
        if (d / "nk_box_numbers1.json").exists():
            return d
    sys.exit("no nk_box_numbers1.json: git fetch origin wip/i361-box-numbers, or --data=DIR")


# --- the box step: cos, eps, the bound on the whole box ---
def cos_low(N, d, k=6):
    th = F(31416, 10000) * d / (2 * N) / 2 ** k
    c = 1 - th ** 2 / 2 - 5 * th ** 4 / 96
    ok = th <= 1 and 2 ** k * th <= 3
    for _ in range(k):
        if c < 0:
            ok = False
        c = 2 * c * c - 1
    if MUT == "cos":
        c += F(1, 100)
    ok = ok and float(c) <= math.cos(math.pi * d / (2 * N)) + 1e-15
    return c, ok


def box_bound(m, tau, B, vr, d, N):
    c0, ok = cos_low(N, d)
    c0 -= F(d * N, 2 ** 30)
    eps = 2 * B * F(1) / vr ** d / (vr - 1)
    if MUT == "eps":
        eps *= 10 ** 6
    if MUT == "rho":
        vr = F(10001, 10000)
        eps = 2 * B * F(1) / vr ** d / (vr - 1)
    return ((m + tau + eps) / c0 + eps + tau if c0 > 0 else None), ok, eps, c0


def nums_check(R, Z, C, r):
    return r > 0 and C >= 0 and R + (Z - 1) * r + C * r * r / 2 < 0 and Z + C * r < 1


def check_data():
    D = data_dir()
    text = (ROOT / "lean" / "DSS" / "NKStored.lean").read_text()                                   # lean/DSS/NKStored.lean box1 .. box5
    stored = {}
    for i in BOXES:
        vals = [F(int(x), int(y or 1)) for x, y in re.findall(r"\((\d+)(?: / (\d+))? : ℚ\)", re.search(rf"def box{i} : Nums := ⟨(.*)⟩", text).group(1))]
        stored[i] = dict(R=vals[0], Z=vals[1], C=vals[2], r=vals[3])
    radii = {}
    for i in BOXES:
        j = json.load(open(D / f"nk_box_numbers{i}.json"))
        nodes = j["nodes"]
        N = j["N"]
        mx = lambda k: max(dec(v[k]) for v in nodes)
        tau, taue = mx("tV"), mx("tF")
        if MUT == "tau":
            tau *= 10 ** 4
        Zj, Rj = j["Z"], j["R"]
        zv, okz, ez, c0 = box_bound(mx("own"), tau, dec(Zj["B"]), dec(Zj["rho"]), Zj["d"], N)
        rv, okr, er, _ = box_bound(mx("R"), taue, dec(Rj["B"]), dec(Rj["rho"]), Rj["d"], N)
        check(f"cos box {i}", okz and okr, f"c0 = {float(c0):.6f} (d {Zj['d']}, {Rj['d']}, N {N})")
        Zbox = max(zv, mx("high"), mx("wide"))
        check(f"zbox box {i}", Zbox <= stored[i]["Z"], f"Z {float(Zbox):.5f} <= stored {float(stored[i]['Z']):.5f}; eps {float(ez):.2e}")
        check(f"rbox box {i}", rv <= stored[i]["R"], f"R {float(rv):.3e} <= stored {float(stored[i]['R']):.3e}; eps {float(er):.2e}")
        C = stored[i]["C"] * (10 ** 5 if MUT == "closes" else 1)
        check(f"closes box {i}", nums_check(stored[i]["R"], stored[i]["Z"], C, stored[i]["r"]))
        q = max(dec(v["q"]) for v in nodes) * (100 if MUT == "q" else 1)
        check(f"q box {i}", q < 1, f"max q {float(q):.4f}")
        radii[i] = stored[i]["r"]
        a, b = BOXES[i]
        c, h = (a + b) / 2, (b - a) / 2
        xs = [F(round(math.cos(math.pi * (2 * k + 1) / (2 * N)) * 2 ** 30), 2 ** 30) for k in range(N)]
        srt = sorted(float(x) for x in xs)
        gm = [-1.0] + [(u + v) / 2 for u, v in zip(srt, srt[1:])] + [1.0]
        worst, ratio = F(0), F(0)
        for k, nd in enumerate(nodes):
            r = srt.index(float(xs[k]))
            gap = max(gm[r + 1] - srt[r], srt[r] - gm[r]) * (1 + 1e-9)
            bk = c + h * xs[k] + h * F(gap)
            rho = F(41, 1024)
            W, Zn, P, E, K = [dec(nd["n"][t]) for t in "WZPE"] + [dec(nd["k"])]
            if MUT == "nodeq":
                Zn *= 100
            for eps1 in (F(0), F(1)):
                nu = 1 / (1 - rho * eps1)
                qb = (1 + bk / (1 - bk) * rho * E) * (F(1, 2) * bk * rho * K * nu * Zn * W) + bk / (1 - bk) * rho * (P + 2 * E)
                worst = max(worst, qb)
                if eps1 == 0:
                    ratio = max(ratio, qb / dec(nd["q"]))
        check(f"nodeq box {i}", worst < 1 and ratio <= F(12, 10), f"max qbRat {float(worst):.4f}, ratio to the stored q {float(ratio):.3f}")
    rows = list(csv.DictReader(open(D / "nk_box_joins.csv")))
    for row in rows[:1]:
        delta = dec(row["center_distance"]) * (10 ** 8 if MUT == "join" else 1)
        rl, rr = dec(row["radius_left"]), dec(row["radius_right"])
        check("join 1-2", delta + rl <= rr or delta + rr <= rl, f"delta {float(delta):.2e}, radii {float(rl):.2e}, {float(rr):.2e}")
        check("join radii = stored r", rl >= radii[1] * F(99, 100) and rr >= radii[2] * F(99, 100), "the csv radii are the printed r")


# --- formulas of the program on random numbers ---
def check_formulas():
    ok1 = ok2 = ok3 = ok4 = ok5 = True
    for _ in range(2000):
        J = random.randint(10, 90)
        rho = random.uniform(0.02, 0.05)
        ef, c, W, G, y1, z1, qq = (random.uniform(0, 2e-3), random.uniform(0.5, 2), random.uniform(5, 20), random.uniform(20, 100),
                                   random.uniform(5, 20), random.uniform(0, 0.01), random.uniform(0, 0.05))
        d0 = (y1 + z1 * c / rho) / (1 - qq)
        back = (c * W + rho * G) / 2
        high = (1 / (2 * J + 3) + ef) * (c ** 2 / rho + d0 * back / (J + 3))                       # nk_point.py:348 without errf
        lean = (1 / (2 * (J + 1) + 1) + ef) * (c ** 2 / rho + ((y1 + z1 * c / rho) / (1 - qq)) * (c * W + rho * G) / (2 * ((J + 1) + 2)))
        if MUT == "high":
            lean *= 0.9
        ok1 &= abs(high - lean) <= 1e-12 * abs(high)
        # dG (nk_box.py:106-110): first order times 1.01; Lean's chain keeps the second order
        dE = random.uniform(0, 1e-6)
        Y, Z, k = random.uniform(5, 20), random.uniform(20, 100), 1 + random.uniform(0, 1e-3)
        dc_p = 1.01 * c * rho * (1.01 * dE) / 2
        dZ_p = 1.01 * k * dc_p * Y / rho
        dG_p = 1.01 * (dc_p * Z + c * dZ_p)
        dc = c * (rho / 2 * dE * math.exp(rho / 2 * dE))
        dZ = dc * Y / rho
        dG = dc * (Z + dZ) + c * dZ * (4 if MUT == "dg" else 1)
        ok2 &= dG <= dG_p
        # nk_box.py:121-124 `ellipse`
        gH, kB, Zb, Wb, r1b, y1b, z1b, cb, Gb = (random.uniform(1, 1.5), random.uniform(1, 1.1), random.uniform(0, 0.02), W, random.uniform(0, 0.02), y1,
                                                 random.uniform(0, 0.02), c, G)
        q = gH * (kB * z1b * Wb / 2 + r1b)
        if q < 1:
            d0e = gH * (y1b + z1b * cb * kB / rho) / (1 - q)
            backe = (cb * Wb * kB + rho * Gb) / 2
            op = cb ** 2 * kB / rho + d0e * backe
            opz = cb + gH * z1b / (1 - q) * backe
            lean_op = cb ** 2 * kB / rho + (gH * (y1b + z1b * cb * kB / rho) / (1 - (gH * (kB * z1b * Wb / 2 + r1b)))) * ((cb * Wb * kB + rho * Gb) / 2)
            if MUT == "ellipse":
                lean_op += 1e-3
            ok3 &= abs(op - lean_op) <= 1e-12 * abs(op)
            # the column of omega: Lean 1 + XO (A bW opz + Ad G), bW = kB Zb2 / w, Ad = A kB / w; program 1 + XO (2 + A max(op, (opz Z + G) kB / w))
            w, A, XO, Z2 = random.uniform(3, 6), random.uniform(0.2, 1.1), random.uniform(1, 50), random.uniform(20, 100)
            lean_om = 1 + XO * (A * (kB * Z2 / w * opz) + A * kB / w * Gb * (3 if MUT == "omega" else 1))
            prog_om = 1 + XO * (2 + A * max(op, (opz * Z2 + Gb) * kB / w))
            ok4 &= lean_om <= prog_om * (1 + 1e-12)
        # |d_omega a_p| <= |a_p| / |omega|
        j, mu, w, e = random.randint(0, 60), random.choice([1, 3, 5, 31, 101]), random.uniform(3, 6), random.uniform(0, 0.005)
        a = lambda w: (1 + e * (2 * j + 1)) / complex(2 * j + 1, mu * w)
        da = (a(w * (1 + 1e-7)) - a(w * (1 - 1e-7))) / (2e-7 * w)
        ok5 &= abs(da) <= abs(a(w)) / w * (1 + 1e-5)
    check("high: zHigh = the program's high (without errf)", ok1)
    check("dg: dGF <= 1.01 * the program's dG", ok2)
    check("ellipse: qEll, d0Ell, opEll = nk_box.py:121-124", ok3)
    check("omega: Lean's column bound <= the program's", ok4)
    check("omega: |d_omega a_p| <= |a_p|/|omega|", ok5)
    # the finding: X' is the identity outside the block, A acts on every harmonic of f; |a_(0,0)| = 1 + e, the program's Amax is for odd mu only
    amax = [1 / math.sqrt(1 + (0.999999 * w) ** 2) + e for w in (3.7, 4.0, 5.0) for e in (0.0, 1e-3)]
    print("note  XA must also be >= 1 + e for the even harmonics (Lean's hXA covers every f of S rho): the program's Amax alone is",
          f"{max(amax):.3f} < 1 (nk_point.py:324); the stored XA is not in the json")


if __name__ == "__main__":
    check_data()
    check_formulas()
    print("FAILED: " + ", ".join(fails) if fails else "all checks passed")
    sys.exit(1 if fails else 0)
