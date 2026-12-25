#!/usr/bin/env python3
"""nk_box_49_check.py: the assembly of the second box certificate, from the interval records and the centers alone
(review of #361, section 15 of proof/A_all_box_second.md).  It imports nothing from nk_box_second.py.

    nk_box_49_check.py --parts=CENTRE:DIR:CUT,... [--csv=data/nk_box_second.csv] [--mutate=NAME] [--top=21/5000]

Reads interval_K_of_CUT.json of each part that exists (a part may hold only some intervals of its cut) and, from the
records' own numbers, rebuilds in python-flint (arb, balls, so every inequality is rigorous for the floats stored):
  * Z from the parts of its worst column (and, as a second, stricter Z, from the sum of each part's maximum over all
    columns), Y0 from its five parts, the discriminant (1 - Z)^2 - 2 Z2 Y0, the smaller root r_min and the bound r_max,
    and the two inequalities of the radius test at the record's own r_min and r_max;
  * the end points as exact fractions: the intervals touch, start at 0 and end at --top, each of positive width, and
    every a is amin + k width of its center;
  * the hypotheses that depend on the settings: the disc is at least 10 half-widths, e1 (2J + 4) < 1 on the disc,
    q < 1, tau and the interpolation part of Z from tau, a Lebesgue constant of the nodes, J + 2 <= J_c, L >= M_c;
  * the join of section 10 at every shared end, from the centers: the cut (degree 7 in t) polynomials evaluated at the
    shared e as exact rationals, the distance = sum over (p, mu) of |dY| + |d omega|, plus the allowance for the
    rounding of the program's own shifted coefficients, and  distance + r_min(left) <= r_max(right).
Exits 0 only when every check holds.  The controls: --mutate=zraise (one Z raised to 1.01), drop (an interval left out),
moved (a center's omega moved), endpoint (an end point off by 1e-12), dropterm (the tail left out of one Z),
kdeg (a record cut at another degree), disc (the disc of one record set to 5 half-widths).
Needs python-flint; no longdouble."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import re
import sys
from fractions import Fraction

import numpy as np
from flint import arb, ctx

if not __debug__: raise SystemExit("run without -O")
ctx.prec = 200
S = 128                       # the centers are stored on the grid 2^-128 (their own field "S")
RSTAR = 1e-6                  # the radius on which the program's Z2 holds (a constant of the program, section 9)
KDEG = 7
ok_all = True


def fail(msg):
    global ok_all
    ok_all = False
    print("FAIL:", msg)


def load_centre(path):
    raw = gzip.open(path, "rt").read(); d = json.loads(raw)
    Y = [np.array([[[int(x) for x in row] for row in deg] for deg in part], dtype=object) for part in d["Y"]]
    return dict(Y=Y, w=[int(x) for x in d["w"]], amin=Fraction(d.get("amin", "0")), bmax=Fraction(d["bmax"]), S=d["S"],
                JC=d["JC"], MC=d["MC"], rho=Fraction(*d["rho"]), sha=hashlib.sha256(raw.encode()).hexdigest(),
                deg=d["degree"])


def weights(cen, a, b, t):
    """exact W_k with  x(t) = sum_k coef_k W_k : the centre polynomial in s = 2 (e - amin)/(bmax - amin) - 1, on the
    interval [a, b] with e = (a + b)/2 + (b - a)/2 t, Taylor-expanded in t and cut at degree KDEG"""
    wide = cen["bmax"] - cen["amin"]
    s0 = (a + b - 2 * cen["amin"]) / wide - 1; sig = (b - a) / wide
    return [sum(math.comb(k, j) * s0 ** (k - j) * sig ** j * Fraction(t) ** j for j in range(min(k, KDEG) + 1))
            for k in range(len(cen["w"]))]


def end_values(cen, a, b, t):
    """Y at the end t = +-1 as two integer arrays (re, im) over the common denominator den << S, and omega over it"""
    W = weights(cen, a, b, t)
    den = 1
    for w in W: den = den * w.denominator // math.gcd(den, w.denominator)
    Wi = [int(w * den) for w in W]
    out = []
    for part in cen["Y"]:
        acc = np.zeros(part.shape[1:], dtype=object); acc[:] = 0
        for k, wk in enumerate(Wi):
            if wk: acc += part[k] * wk
        out.append(acc)
    om = sum(cen["w"][k] * Wi[k] for k in range(len(Wi)))
    return out, om, den


def join_distance(c0, a0, b0, c1, a1, b1):
    """sum |dY| + |d omega| between the left centre at its upper end and the right one at its lower end, an upper bound
    (floats raised by 1e-9, plus the rounding of the program's shifted coefficients)"""
    (y0, w0, d0), (y1, w1, d1) = end_values(c0, a0, b0, 1), end_values(c1, a1, b1, -1)
    rows = max(y0[0].shape[0], y1[0].shape[0]); cols = max(y0[0].shape[1], y1[0].shape[1])
    assert y0[0].shape[1] == y1[0].shape[1] == c0["MC"] + 1 == c1["MC"] + 1
    def pad(x):
        o = np.zeros((rows, cols), dtype=object); o[:] = 0; o[:x.shape[0], :x.shape[1]] = x; return o
    # bring both to the denominator d0 * d1 << S
    dY = [pad(y0[i]) * d1 - pad(y1[i]) * d0 for i in (0, 1)]
    scale = float(d0 * d1) * 2.0 ** S
    modulus = np.hypot(np.array(dY[0], dtype=float), np.array(dY[1], dtype=float)) / scale
    sy = math.fsum(modulus.ravel()) * (1 + 1e-9)
    dw = abs(Fraction(w0 * d1 - w1 * d0, d0 * d1 << S))
    allowance = 2 * rows * cols * 8 * 2.0 ** -S                    # 8 coefficients, half a unit each, two centres
    return sy + float(dw) * (1 + 1e-9) + allowance, sy, float(dw)


def lebesgue(n):
    """an upper bound of max over [-1, 1] of sum |l_i| for the n Chebyshev nodes cos((2i+1) pi/(2n)): a grid of 400001
    points, each |l_i| raised by Markov's inequality, and the sum by its Lipschitz constant (n-1)^2 sum_i max|l_i|"""
    t = [math.cos((2 * i + 1) * math.pi / (2 * n)) for i in range(n)]
    N = 400001; g = np.linspace(-1, 1, N); dh = 2.0 / (N - 1) / 2
    ls = []
    for i in range(n):
        l = np.ones_like(g)
        for k in range(n):
            if k != i: l *= (g - t[k]) / (t[i] - t[k])
        ls.append(np.abs(l))
    ls = np.array(ls); m = (n - 1) ** 2 * dh
    assert m < 0.1
    Mi = ls.max(axis=1) / (1 - m)
    lip = (n - 1) ** 2 * Mi.sum()
    return float(ls.sum(axis=0).max() + lip * dh) * (1 + 1e-9)


def read_parts(spec, cut_only=None):
    recs = []
    for part in spec.split(","):
        centre, folder, cut = part.split(":")
        cen = load_centre(centre)
        for k in range(int(cut)):
            p = os.path.join(folder, f"interval_{k}_of_{cut}.json")
            if not os.path.exists(p): continue
            r = json.load(open(p))
            recs.append(dict(rec=r, cen=cen, k=k, cut=int(cut), path=p, centre=centre))
    return recs


def check_record(x, lebs):
    r, cen, k, cut = x["rec"], x["cen"], x["k"], x["cut"]
    a, b = Fraction(r["a"]), Fraction(r["b"])
    tag = f"[{a}, {b}]"
    width = (cen["bmax"] - cen["amin"]) / cut
    if not a < b: fail(f"{tag}: width not positive")
    if a != cen["amin"] + k * width or b != cen["amin"] + (k + 1) * width: fail(f"{tag}: not the {k}th of {cut} of its centre")
    if r["centre_sha256"] != cen["sha"]: fail(f"{tag}: centre hash")
    if r["mutate"] is not None or not r["closes"]: fail(f"{tag}: mutated or does not close")
    if r["KDEG"] != KDEG: fail(f"{tag}: KDEG {r['KDEG']}")
    if Fraction(r["rho"]) != cen["rho"] or r["JC"] != cen["JC"] or r["MC"] != cen["MC"]: fail(f"{tag}: sizes of the centre")
    # Z from its parts
    Z, Y0, Z2 = r["Z"], r["Y0"], r["Z2"]
    if Z != max(r["Z_near"], r["Z_far_mu"], r["Z_far_j"]): fail(f"{tag}: Z is not the largest of its three")
    top = r["near_top"][0]
    if top["Z"] != r["Z_near"] or list(top["at"]) != list(r["Z_near_at"]): fail(f"{tag}: worst column")
    parts = ("block", "rounding", "interp", "node", "tail")
    ssum = sum((arb(top[p]) for p in parts), arb(0))
    if not ssum.upper() <= arb(top["Z"]).lower() * (1 + arb(1e-15)): fail(f"{tag}: the parts of Z exceed Z")
    if top["Z"] > float(ssum.upper()) * (1 + 3e-9): fail(f"{tag}: Z is much larger than its parts")
    # the stricter Z: the sum of each part's maximum over all columns, with the two far ones as they are
    zn_alt = sum((arb(r["near_parts"][p]) for p in parts), arb(0)) * (1 + arb(1e-9))
    zalt = max(float(zn_alt.upper()), r["Z_far_mu"], r["Z_far_j"])
    # Y0 from its parts
    ysum = sum((arb(v) for v in r["Y0_parts"].values()), arb(0))
    if not ysum.upper() <= arb(Y0): fail(f"{tag}: Y0 below the sum of its parts")
    if Y0 > float(ysum.upper()) * (1 + 3e-9): fail(f"{tag}: Y0 much larger than its parts")
    # discriminant and radii, in arb on the stored floats
    z, y0, z2 = arb(Z), arb(Y0), arb(Z2)
    if not z < 1: fail(f"{tag}: Z >= 1"); return None
    disc = (1 - z) ** 2 - 2 * z2 * y0
    if not disc > 0: fail(f"{tag}: discriminant not positive"); return None
    rm = 2 * y0 / ((1 - z) + disc.sqrt())                         # the smaller root
    rp = ((1 - z) + disc.sqrt()) / z2                              # the larger root
    rmin, rmax = r["rmin"], r["rmax"]
    poly = lambda q: y0 + (z - 1) * arb(q) + z2 * arb(q) * arb(q) / 2
    if not bool(rm < rmin): fail(f"{tag}: r_min not above the smaller root")
    if not (bool(poly(rmin) < 0) and bool(poly(rmax) < 0)): fail(f"{tag}: poly >= 0 at a radius")
    if not bool(z + z2 * arb(rmax) < 1): fail(f"{tag}: Z + Z2 r_max >= 1")
    if not (rmin <= rmax <= RSTAR): fail(f"{tag}: radii out of order or above r*")
    # my own radii, rounded outward: r_min the smallest valid (upper end of the smaller root), r_max the largest valid
    rmin_mine = float(rm.upper()); rmax_mine = min(RSTAR, float(((1 - z) / z2).lower()))
    if rmin < rmin_mine: fail(f"{tag}: recorded r_min below mine")
    if rmax > rmax_mine * (1 + 1e-12): fail(f"{tag}: recorded r_max above mine")
    margin = float(((1 - z) ** 2 / (2 * z2 * y0)).mid())
    margin_alt = None
    if zalt < 1 and ((1 - arb(zalt)) ** 2 > 2 * z2 * y0): margin_alt = float(((1 - arb(zalt)) ** 2 / (2 * z2 * y0)).mid())
    else: margin_alt = 0.0
    # the hypotheses that depend on the settings
    J = r["J"]; d = r["disc"]; PD = r["PD"]
    m, h = (a + b) / 2, (b - a) / 2
    rd = Fraction(r["rdisc"]); rr = rd / h
    if abs(d["r"] / float(rr) - 1) > 1e-12: fail(f"{tag}: disc radius in t is not rdisc/h")
    if not rr >= 10: fail(f"{tag}: disc is {float(rr):.2f} half-widths, below 10")
    er = m + rd
    e1 = er / (1 - er)
    cond = e1 * (2 * J + 4)
    if not cond < 1: fail(f"{tag}: e1 (2J + 4) = {float(cond):.3f}")
    if d["er"] < float(er): fail(f"{tag}: the program's e_r is below m + rdisc")
    dmine = 1 / (1 - cond)
    if d["d"] < float(dmine): fail(f"{tag}: d on the disc below 1/(1 - e1 (2J+4))")
    if not d["q"] < 1: fail(f"{tag}: q >= 1")
    Mx = max(d["Mh"], d["Mw"]); rt = arb(d["r"])
    tau = arb(Mx) * rt ** (-(PD + 1)) / (1 - 1 / rt)
    if tau.upper() > arb(d["tau"]) * (1 + arb(1e-12)): fail(f"{tag}: tau recomputed above the record's")
    if PD not in lebs: lebs[PD] = lebesgue(PD + 1)
    if r["lebesgue"] < lebs[PD]: fail(f"{tag}: recorded Lebesgue constant {r['lebesgue']:.4f} below mine {lebs[PD]:.4f}")
    interp = arb(r["adag"]) * (1 + arb(lebs[PD])) * tau
    if interp.upper() > arb(r["near_parts"]["interp"]): fail(f"{tag}: interpolation part of Z below adag (1 + L) tau")
    if not J + 2 <= r["JC"]: fail(f"{tag}: J + 2 above J_c")
    if not r["L"] >= r["MC"]: fail(f"{tag}: L below M_c")
    if not r["nu1"] > r["M"]: fail(f"{tag}: nu1 not above M")
    return dict(part=x["centre"], k=k, Y0=Y0, Z2=Z2, Da=r["Delta_a"], Db=r["Delta_b"], a=a, b=b, Z=Z, zalt=zalt, margin=margin, margin_alt=margin_alt, rmin=rmin, rmax=rmax, r=float(rr), J=J,
                interp=r["near_parts"]["interp"], cond=float(cond), at=tuple(r["Z_near_at"]), PD=PD)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--parts", required=True); ap.add_argument("--csv"); ap.add_argument("--top", default="21/5000")
    ap.add_argument("--mutate", choices=["zraise", "drop", "moved", "endpoint", "dropterm", "kdeg", "disc"])
    ap.add_argument("--out"); ap.add_argument("--table", action="store_true", help="print the per-part maxima of section 14 and 15")
    args = ap.parse_args()
    xs = read_parts(args.parts)
    xs.sort(key=lambda x: Fraction(x["rec"]["a"]))
    mut = args.mutate
    n0 = len(xs)
    mid = len(xs) // 2
    if mut == "zraise": xs[mid]["rec"]["Z"] = 1.01
    if mut == "drop": del xs[mid]
    if mut == "endpoint":
        r = xs[mid]["rec"]; r["b"] = str(Fraction(r["b"]) + Fraction(1, 10 ** 12))
    if mut == "dropterm":
        r = xs[mid]["rec"]; t0 = r["near_top"][0]
        t0["Z"] -= t0["tail"]; r["Z_near"] = t0["Z"]; r["Z"] = max(r["Z_near"], r["Z_far_mu"], r["Z_far_j"])
    if mut == "kdeg": xs[mid]["rec"]["KDEG"] = 8
    if mut == "disc":
        r = xs[mid]["rec"]
        h = (Fraction(r["b"]) - Fraction(r["a"])) / 2
        r["rdisc"] = str(5 * h)
    if mut == "moved":
        c = xs[mid]["cen"]; c["w"] = list(c["w"]); c["w"][0] += int(1e-11 * 2 ** S)
    ctx.prec = 200
    lebs = {}
    rows = []
    for x in xs:
        o = check_record(x, lebs)
        if o: rows.append(o)
    # the cover: exact end points
    top = Fraction(args.top)
    pos = Fraction(0)
    for x in xs:
        a, b = Fraction(x["rec"]["a"]), Fraction(x["rec"]["b"])
        if a != pos: fail(f"gap or overlap: covered to {pos}, next starts at {a}")
        pos = b
    if pos != top: fail(f"the last end is {pos}, not {top}")
    # the joins, from the centers
    njoin = 0; worst = (0.0, None); jl = []
    for l, rt in zip(xs, xs[1:]):
        a0, b0 = Fraction(l["rec"]["a"]), Fraction(l["rec"]["b"]); a1, b1 = Fraction(rt["rec"]["a"]), Fraction(rt["rec"]["b"])
        if b0 != a1: continue
        dist, sy, dw = join_distance(l["cen"], a0, b0, rt["cen"], a1, b1)
        njoin += 1
        ok = dist + l["rec"]["rmin"] <= rt["rec"]["rmax"]
        also = dist + rt["rec"]["rmin"] <= l["rec"]["rmax"]
        ratio = (dist + l["rec"]["rmin"]) / rt["rec"]["rmax"]
        if ratio > worst[0]: worst = (ratio, str(b0))
        jl.append((b0, dist, ratio, l["centre"] != rt["centre"]))
        if not ok: fail(f"join at {b0}: dist {dist:.3e} + r_min {l['rec']['rmin']:.3e} > r_max {rt['rec']['rmax']:.3e}")
        if not also: print(f"note: join at {b0} fails in the other direction")
    if jl:
        print("joins between two centers (e, centers differ by, (that + r_min left)/r_max right):")
        for e_, dd, rr_, between in jl:
            if between: print(f"  {str(e_):>10s}  {dd:.2e}  {rr_:.4f}")
        inner = [dd for _, dd, _, bt in jl if not bt]
        print(f"inside a center's range: {len(inner)} joins, the largest distance {max(inner):.2e}")
    # the table
    if args.csv:
        with open(args.csv) as f: crow = list(csv.DictReader(f))
        if len(crow) != len(xs): fail(f"csv has {len(crow)} rows, {len(xs)} records")
        for c, x in zip(crow, xs):
            r = x["rec"]
            if Fraction(c["e_lo"]) != Fraction(r["a"]) or Fraction(c["e_hi"]) != Fraction(r["b"]): fail(f"csv ends at {r['a']}")
            for k_, v in (("Z", r["Z"]), ("Y0", r["Y0"]), ("Z2", r["Z2"]), ("r_min", r["rmin"]), ("r_max", r["rmax"])):
                if float(c[k_]) != v: fail(f"csv {k_} at {r['a']}")
    print(f"{len(xs)} records (of {n0}), {njoin} joins, last end {pos}")
    if rows:
        zm = max(rows, key=lambda q: q["Z"]); mm = min(rows, key=lambda q: q["margin"]); ma = min((q for q in rows if q["a"] >= Fraction(9, 2500)), key=lambda q: q["margin_alt"])
        print(f"largest Z {zm['Z']:.6f} on [{zm['a']}, {zm['b']}] at {zm['at']}")
        print(f"smallest (1-Z)^2/(2 Z2 Y0) {mm['margin']:.3f} on [{mm['a']}, {mm['b']}]; on e >= 9/2500 with the sum of the parts' maxima instead of Z "
              f"{ma['margin_alt']:.3f} on [{ma['a']}, {ma['b']}]")
        print(f"smallest disc {min(q['r'] for q in rows):.2f} half-widths; largest e1 (2J+4) {max(q['cond'] for q in rows):.3f}; "
              f"largest interpolation part of Z {max(q['interp'] for q in rows):.2e}")
        print(f"r_min largest {max(q['rmin'] for q in rows):.3e}, r_max smallest {min(q['rmax'] for q in rows):.3e}; "
              f"tightest join {worst[0]:.4f} of r_max at {worst[1]}")
        print("Lebesgue constants of the nodes:", {k: round(v, 4) for k, v in sorted(lebs.items())})
    if args.table:
        print("part                     n   Z max        Y0 max       Z2 max       r_min max    r_max min    interp max   Z of the last"
              "   Delta at the upper e")
        for c in dict.fromkeys(q["part"] for q in rows):
            g = [q for q in rows if q["part"] == c]
            print(f"{os.path.basename(c):22.22s} {len(g):3d}  {max(q['Z'] for q in g):.6f}  {max(q['Y0'] for q in g):.4e}  "
                  f"{max(q['Z2'] for q in g):.4e}  {max(q['rmin'] for q in g):.4e}  {min(q['rmax'] for q in g):.4e}  "
                  f"{max(q['interp'] for q in g):.3e}  {g[-1]['Z']:.6f}  {g[-1]['Db']}")
        print("Z, margin (1-Z)^2/(2 Z2 Y0) and interp of each interval from 9/2500:")
        for q in rows:
            if q["a"] >= Fraction(9, 2500): print(f"  [{str(q['a']):>13s}, {str(q['b']):>13s}] J {q['J']} PD {q['PD']} disc {q['r']:5.1f}  Z {q['Z']:.5f} at {q['at']}  margin {q['margin']:.3f}  interp {q['interp']:.2e}  e1(2J+4) {q['cond']:.3f}")
    if args.out:
        json.dump(dict(rows=[{k: (str(v) if isinstance(v, Fraction) else v) for k, v in q.items()} for q in rows], ok=ok_all),
                  open(args.out, "w"), indent=1)
    print("OK" if ok_all else "FAILS")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
