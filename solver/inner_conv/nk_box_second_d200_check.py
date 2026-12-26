#!/usr/bin/env python3
"""nk_box_second_d200_check.py: an independent assembly of the second certificate's records (review of #361, D 200).

It shares no code with nk_box_second.py or nk_box_second_wide.py.  From the interval records and the centre files alone:

    nk_box_second_d200_check.py cover --parts=CENTRE:DIR:CUT,... [--n=52] [--cover=cover.json] [--mutate=...]
        per record: its [a, b] is the k-th of CUT parts of its centre's range (exact fractions); the centre's hash; Z is
        the largest of its three parts and the top near column's five parts add to Z_near; Y0 is the sum of its parts;
        the radius test in exact fractions (Y0 + (Z - 1) r + Z2 r^2/2 < 0 and Z + Z2 r < 1 at r_min and r_max) and
        r_min above, r_max below, the roots in arb rounded outward; the disc: R <= m, m + R < 1, R > h for the records
        of the wide program (Lemma 10), and d of the older ones against 1/(1 - e1 (2J + 4)).  Then the ends touch from
        0 to the last end, and at each shared end the two centres, each cut at the degree its record names and evaluated
        by exact weights, differ by D with D + r_min(left) <= r_max(right).  With --cover, D is also compared with the
        join distances of that cover.json.
    nk_box_second_d200_check.py lemma10 [--mutate=left]
        |1/(1 + e1 (2p + 2))| and |1/((1 - e)(1 + e1 (2p + 2)))| at 2000 points of the circle |e - m| = R of each
        of the six discs of the three new intervals and the repeats, p up to 500, against 1; with --mutate=left the disc
        crosses Re e = 0 and it must fail.

Every command exits 0 only when its check holds; --mutate = gap | Z | join | endpoint | disc (cover) makes it fail.
Needs python-flint.  No longdouble."""
import argparse
import gzip
import hashlib
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np
from flint import arb, ctx

RHO = Fraction(5, 128)
B = 192
UP = 1e-9
WIDE_HASH = "8c0554eddc73361e61d8c066727b20e281c2b2b7d14b072f53288403e7642f33"
FIELDS = ("Y",)


def say(*a): print(time.strftime("%H:%M:%S", time.gmtime()), *a, flush=True)


def load_centre(path):
    raw = gzip.open(path, "rt").read(); d = json.loads(raw)
    assert Fraction(*d["rho"]) == RHO
    Y = tuple(np.array([[[int(x) for x in row] for row in deg] for deg in d["Y"][i]], dtype=object) for i in (0, 1))
    return dict(Y=Y, w=[int(x) for x in d["w"]], S=d["S"], amin=Fraction(d.get("amin", "0")), bmax=Fraction(d["bmax"]),
                sha=hashlib.sha256(raw.encode()).hexdigest(), JC=d["JC"], MC=d["MC"])


def weights(cen, a, b, kdeg, t):
    """the centre polynomial in s = 2 (e - amin)/(bmax - amin) - 1 as the Taylor polynomial in t on [a, b], cut at
    degree kdeg, at t: the weights of its coefficients (exact)"""
    wide = cen["bmax"] - cen["amin"]
    n = len(cen["w"])
    s0 = (a + b - 2 * cen["amin"]) / wide - 1; sig = (b - a) / wide
    return [sum(math.comb(k, j) * s0 ** (k - j) * sig ** j * Fraction(t) ** j for j in range(min(k, kdeg) + 1))
            for k in range(n)]


def end_value(cen, a, b, kdeg, t):
    """Y rows (re, im integers on 2^-B, odd harmonics) and omega (integer on 2^-B) of the cut centre at t"""
    W = weights(cen, a, b, kdeg, t)
    den = 1
    for w in W: den = den * w.denominator // math.gcd(den, w.denominator)
    Wi = [int(w * den) for w in W]
    sc = den << cen["S"]
    fl = lambda x: (x << B) // sc if x >= 0 else -((-x << B) // sc)
    out = []
    for part in cen["Y"]:
        acc = np.zeros(part.shape[1:], dtype=object); acc[:] = 0
        for k, wk in enumerate(Wi): acc += part[k] * wk
        out.append(np.frompyfunc(fl, 1, 1)(acc))
    return out, fl(sum(cen["w"][k] * Wi[k] for k in range(len(Wi))))


def distance(x0, x1):
    """sum over (p, mu) of the moduli of the differences, and |d omega|, in arb, the upper end as a float"""
    (r0, i0), w0 = x0; (r1, i1), w1 = x1
    rows = max(r0.shape[0], r1.shape[0]); wide = max(r0.shape[1], r1.shape[1])

    def pad(a):
        out = np.zeros((rows, wide), dtype=object); out[:] = 0
        d = (wide - a.shape[1]) // 2
        out[:a.shape[0], d:d + a.shape[1]] = a
        return out

    re = pad(r0) - pad(r1); im = pad(i0) - pad(i1)
    s = arb(0)
    for x, y in zip(re.ravel(), im.ravel()):
        if x or y: s += (arb(int(x)) ** 2 + arb(int(y)) ** 2).sqrt()
    s = (s + abs(arb(w0 - w1))) / arb(2) ** B
    return s.upper()


def radius_exact(r):
    """the radius test in exact fractions; and r_min, r_max again in arb, rounded outward"""
    Z, Y0, Z2 = (Fraction(r[k]) for k in ("Z", "Y0", "Z2"))
    lo, hi = Fraction(r["rmin"]), Fraction(r["rmax"])
    ok = Z < 1 and 0 < lo <= hi <= Fraction(1, 10 ** 6)
    for x in (lo, hi):
        ok = ok and Y0 + (Z - 1) * x + Z2 * x * x / 2 < 0 and Z + Z2 * x < 1
    ctx.prec = 200
    Za, Ya, Za2 = arb(r["Z"]), arb(r["Y0"]), arb(r["Z2"])
    disc = (1 - Za) ** 2 - 2 * Za2 * Ya
    if not bool(disc > 0): return False, None, None
    rmin_up = (2 * Ya / (1 - Za + disc.sqrt())).upper()                  # the smaller root, rounded up
    rmax_dn = ((1 - Za) / Za2).lower()                                    # Z + Z2 r < 1 fails at this r
    ok = ok and bool(arb(r["rmin"]) >= rmin_up) and bool(arb(r["rmax"]) <= rmax_dn) and r["rmax"] <= 1e-6
    return bool(ok), rmin_up, rmax_dn


def check_record(r, cen, k, cut, mutate=None):
    """the checks of one record, a list of what fails"""
    bad = []
    a, b = Fraction(r["a"]), Fraction(r["b"])
    wide = (cen["bmax"] - cen["amin"]) / cut
    if (a, b) != (cen["amin"] + k * wide, cen["amin"] + (k + 1) * wide): bad.append("a, b are not the k-th of cut")
    if r["centre_sha256"] != cen["sha"]: bad.append("another centre")
    if r.get("mutate") is not None: bad.append("a mutated run")
    if not r["closes"]: bad.append("does not close")
    if Fraction(r["rho"]) != RHO or Fraction(r["rhop"]) <= RHO: bad.append("rho")
    if r["Z"] != max(r["Z_near"], r["Z_far_mu"], r["Z_far_j"]): bad.append("Z is not the largest of its parts")
    top = r["near_top"][0]
    zsum = sum(top[p] for p in ("block", "rounding", "interp", "node", "tail")) * (1 + UP)
    if abs(zsum - r["Z_near"]) > 1e-12 * r["Z_near"] or top["Z"] != r["Z_near"]: bad.append("the top column's parts do not give Z_near")
    if any(x["Z"] > r["Z_near"] for x in r["near_top"]): bad.append("a near column above Z_near")
    ysum = sum(r["Y0_parts"].values()) * (1 + UP)
    if abs(ysum - r["Y0"]) > 1e-12 * r["Y0"]: bad.append("Y0 is not its parts' sum")
    ok, rmin_up, rmax_dn = radius_exact(r)
    if not ok: bad.append("the radius test fails")
    m, h = (a + b) / 2, (b - a) / 2
    R = Fraction(r["rdisc"])
    d = r["disc"]
    if r["code_sha256"] == WIDE_HASH:
        if not (R <= m and m + R < 1 and R > h): bad.append("Lemma 10's disc condition fails: R <= m, m + R < 1, R > h")
        if not (d["d"] <= 1 + 2 * UP and d["r"] >= float(R / h) * (1 - 1e-15) and d["er"] >= float((m + R)) * (1 - 1e-15)):
            bad.append("the disc constants of the record are not Lemma 10's")
    else:
        e1 = d["er"] / (1 - d["er"]); x = e1 * (2 * (r["J"] + 1) + 2)
        if not (x < 1 and d["d"] >= 1 / (1 - x)): bad.append("the old d is below 1/(1 - e1 (2J + 4))")
    return bad, rmin_up, rmax_dn


def cover(args):
    parts = [p.split(":") for p in args.parts.split(",")]
    mut = args.mutate
    recs = []; ok = True
    cache = {}
    for centre, folder, cut in parts:
        cen = load_centre(centre); cache[centre] = cen
        for k in range(int(cut)):
            p = os.path.join(folder, f"interval_{k}_of_{cut}.json")
            if not os.path.exists(p): continue
            r = json.load(open(p))
            recs.append(dict(r=r, cen=cen, k=k, cut=int(cut), a=Fraction(r["a"]), b=Fraction(r["b"])))
    recs.sort(key=lambda x: x["a"])
    say(f"{len(recs)} records")
    if args.n and len(recs) != args.n and not mut: say(f"expected {args.n} records"); ok = False
    if mut == "gap": del recs[len(recs) // 2]
    if mut == "Z": recs[len(recs) // 2]["r"]["Z"] = 1.0001; recs[len(recs) // 2]["r"]["Z_near"] = 1.0001
    if mut == "endpoint":
        x = recs[len(recs) // 2]; x["a"] += Fraction(1, 10 ** 12); x["r"]["a"] = str(x["a"])
    if mut == "disc":
        x = [y for y in recs if y["r"]["code_sha256"] == WIDE_HASH][-1]
        x["r"]["rdisc"] = str(2 * (x["a"] + x["b"]) / 2)                  # R = 2 m: the disc crosses Re e = 0
    hashes = {}
    for x in recs:
        r = x["r"]
        hashes[r["code_sha256"][:16]] = hashes.get(r["code_sha256"][:16], 0) + 1
        bad, _, _ = check_record(r, x["cen"], x["k"], x["cut"], mut)
        if bad:
            ok = False
            say(f"[{x['a']}, {x['b']}]: " + "; ".join(bad))
    say("code hashes of the records: " + ", ".join(f"{k} x{v}" for k, v in sorted(hashes.items())))
    pos = Fraction(0)
    for x in recs:
        if x["a"] != pos: say(f"gap or overlap at {pos} / {x['a']}"); ok = False
        pos = x["b"]
    if pos != Fraction(1, 198): say(f"the last end is {pos}, not 1/198 (D = 200)"); ok = False
    theirs = {}
    if args.cover:
        for j in json.load(open(args.cover))["joins"]: theirs[Fraction(j["e"])] = j["distance"]
    worst = 0.0
    ctx.prec = 200
    for left, right in zip(recs, recs[1:]):
        if left["b"] != right["a"]: continue
        e0 = left["b"]
        kd0, kd1 = left["r"]["KDEG"], right["r"]["KDEG"]
        x0 = end_value(left["cen"], left["a"], left["b"], kd0, 1)
        x1 = end_value(right["cen"], right["a"], right["b"], kd1, -1)
        if mut == "join" and right is recs[len(recs) // 2]:
            x1 = (x1[0], x1[1] + int(Fraction(1, 10 ** 11) * (1 << B)))      # a center moved by 1e-11 in omega
        dist = distance(x0, x1)
        good = bool(dist + arb(left["r"]["rmin"]) <= arb(right["r"]["rmax"]))
        note = ""
        if e0 in theirs:
            rel = abs(float(dist) - theirs[e0]) / max(theirs[e0], 1e-300)
            worst = max(worst, rel)
            note = f"  (the program's cover: {theirs[e0]:.3e})"
        say(f"join at {e0}: centres {float(dist):.3e} apart, r_min(left) {left['r']['rmin']:.3e}, r_max(right) "
            f"{right['r']['rmax']:.3e}: {'same solution' if good else 'NOT SHOWN'}{note}")
        ok &= good
    if args.cover: say(f"largest relative difference to the program's join distances: {worst:.2e}")
    zs = max(x["r"]["Z"] for x in recs)
    say(f"largest Z {zs:.6f}, largest Y0 {max(x['r']['Y0'] for x in recs):.3e}, largest Z2 {max(x['r']['Z2'] for x in recs):.3e}, "
        f"largest r_min {max(x['r']['rmin'] for x in recs):.4e}, smallest r_max {min(x['r']['rmax'] for x in recs):.4e}")
    say(f"[0, {pos}] by {len(recs)} intervals: " + ("covered, each closes, neighbours join" if ok else "FAILS"))
    return 0 if ok else 1


def lemma10(args):
    """the two multipliers on the circle |e - m| = R, for the six discs; the three new intervals and the repeats"""
    discs = [(Fraction(21, 5000) + Fraction(3329, 742500)) / 2, (Fraction(3329, 742500) + Fraction(7079, 1485000)) / 2,
             (Fraction(7079, 1485000) + Fraction(1, 198)) / 2, (Fraction(209, 50000) + Fraction(21, 5000)) / 2,
             (Fraction(13, 10000) + Fraction(151, 106250)) / 2, (Fraction(83, 70000) + Fraction(13, 10000)) / 2]
    radii = [Fraction(1, 250)] * 3 + [Fraction(1, 8000), Fraction(1, 1000), Fraction(6, 5000)]
    ok = True
    th = np.linspace(0, 2 * np.pi, 2001)
    p = np.arange(0, 501)[:, None]
    for m, R in zip(discs, radii):
        if args.mutate == "left": R = m * Fraction(3, 2)
        e = float(m) + float(R) * np.exp(1j * th)[None, :]
        e1 = e / (1 - e)
        mult = 1 / (1 + e1 * (2 * p + 2))
        mult2 = mult / (1 - e)
        mx, mx2 = float(np.abs(mult).max()), float(np.abs(mult2).max())
        say(f"m = {float(m):.6f} R = {float(R):.6f}: Re e >= {float(m - R):+.2e}; largest |1/(1 + e1(2p+2))| {mx:.6f}, "
            f"with 1/(1-e) {mx2:.6f}")
        ok &= mx <= 1 + 1e-12 and mx2 <= 1 + 1e-12
    say("Lemma 10's two multipliers are at most 1 on every disc" if ok else "a multiplier is above 1")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=["cover", "lemma10"])
    ap.add_argument("--parts"); ap.add_argument("--n", type=int, default=52); ap.add_argument("--cover")
    ap.add_argument("--mutate", choices=["gap", "Z", "join", "endpoint", "disc", "left"])
    args = ap.parse_args()
    if not __debug__: raise SystemExit("run without -O")
    return {"cover": cover, "lemma10": lemma10}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
