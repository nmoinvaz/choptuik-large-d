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
    nk_box_second_d200_check.py z2 --parts=... --at=A,A2 [--mutate=norm]
        Z2 of the records whose lower end is A, again from the centre and the record's eps_all, a_dagger and the formulas of
        section 9, in float64 (the centre's norms by sums of moduli, P by an FFT product): to 1e-4 and not below the record.
    nk_box_second_d200_check.py delta --parts=... [--dlo=200] [--mutate=shift]
        the stored Delta of hp/data/delta_all.csv (rows solved at the decimal of D) and data/nk_runs.csv with D >= dlo
        against 2 pi / (omega +- r_min) of the cover, omega evaluated exactly; --mutate=shift raises each Delta by 1e-8
    nk_box_second_d200_check.py lemma1q --parts=... --at=A,A2 [--ratio=11/10] [--mutate=norm]
        the contraction constant of Lemma 1's chain on the real interval at rho and rho', from the centre's norms (exit 1 at 1 or above)
    nk_box_second_d200_check.py csv --csv=data/nk_box_second_wide.csv --records=DIR [--mutate=stale]
        the three rows of the CSV against the three records of the new intervals, column by column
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


def load_centre(path, names=("Y",)):
    raw = gzip.open(path, "rt").read(); d = json.loads(raw)
    assert Fraction(*d["rho"]) == RHO
    out = {}
    for nm in names:
        out[nm] = tuple(np.array([[[int(x) for x in row] for row in deg] for deg in d[nm][i]], dtype=object) for i in (0, 1))
    return dict(out, w=[int(x) for x in d["w"]], S=d["S"], amin=Fraction(d.get("amin", "0")), bmax=Fraction(d["bmax"]),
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


def shifted_float(cen, name, a, b, kdeg):
    """the centre's field on [a, b] as the Taylor polynomial in t cut at kdeg: a complex float array (t degree, power,
    harmonic), the scaled coefficients (rho^p included)"""
    wide = cen["bmax"] - cen["amin"]
    n = len(cen["w"])
    s0 = (a + b - 2 * cen["amin"]) / wide - 1; sig = (b - a) / wide
    T = np.array([[float(math.comb(k, j) * s0 ** (k - j) * sig ** j) if k >= j else 0.0 for k in range(n)]
                  for j in range(kdeg + 1)])
    sc = 2.0 ** -cen["S"]
    re, im = (np.array(x.astype(float)) * sc for x in cen[name])
    return np.einsum("jk,kpm->jpm", T, re + 1j * im)


def z2_again(rec, cen, k, cut):
    """Lemma 9's Z2 from the centre and the record's eps_all, a_dagger and wlo, by the formulas of section 9 (float64)"""
    from scipy.signal import fftconvolve
    a, b = Fraction(rec["a"]), Fraction(rec["b"]); kd = rec["KDEG"]
    m, h = (a + b) / 2, (b - a) / 2
    F = {nm: shifted_float(cen, nm, a, b, kd) for nm in ("Y", "c", "E", "Z")}
    nrm = lambda x: float(np.abs(x).sum())
    Y2 = fftconvolve(F["Y"], F["Y"]); Zs = fftconvolve(F["Z"], F["Z"])
    P = Y2 / 2
    Zp = np.zeros_like(Zs)
    Zp[:, 1:, :] = Zs[:, :-1, :]
    rho = float(RHO)
    e_t = np.zeros(Zs.shape[0] + 1, complex)
    P = np.pad(P, ((0, 1), (0, 0), (0, 0))) if False else P
    Pn = np.zeros((Zs.shape[0] + 1,) + Zs.shape[1:], complex)
    Pn[:Y2.shape[0], :Y2.shape[1], :Y2.shape[2]] += Y2 / 2
    Pn[:Zs.shape[0], :, :] += float(m) * rho * Zp / 2
    Pn[1:Zs.shape[0] + 1, :, :] += float(h) * rho * Zp / 2
    ev = rec["eps_all"]
    UPf = 1 + 1e-9
    y0 = nrm(F["Y"]) * UPf; c0 = nrm(F["c"]) * UPf + ev["c"]; Z0 = nrm(F["Z"]) * UPf + ev["Z"]
    E0 = nrm(F["E"]) * UPf + ev["E"]; P0 = nrm(Pn) * UPf + ev["P"]
    wc = [x / 2.0 ** cen["S"] for x in rec_w(cen, a, b, kd)]
    wlo = (wc[0] - sum(abs(x) for x in wc[1:])) * (1 - 1e-12)
    bb = float(b) * (1 + 1e-12); b1 = bb / (1 - bb)
    wl = wlo - 1e-6
    # smallest nonnegative dE with step(dE) <= dE, as the section says "any dE with right side at most dE will do"
    def dZf(dE, x): return (c0 * math.exp(rho * dE / 2) * (y0 + x) - c0 * y0 + c0 * y0 * x / wl) / (1 - x / wl) / rho
    def step(dE, x):
        dZ = dZf(dE, x)
        dP = y0 * x + x * x / 2 + bb * rho * (Z0 * dZ + dZ * dZ / 2)
        return dP + b1 * rho * (dE * (P0 + E0) + (E0 + dE) * (dP + dE))
    al = (1 / math.hypot(1, wlo) + bb) * UPf
    best = None
    for x in (0.25, 0.5, 1.0, 1.5, 2.0):
        dE = 0.0
        try:
            for _ in range(500):
                new = step(dE, x)
                if new - dE < 1e-13 * new: break
                dE = new
            dE = dE * (1 + 1e-6) + 1e-12
            if not step(dE, x) <= dE: continue
        except OverflowError: continue
        g = lambda dE, x: al / (1 - x / wl) * c0 * math.exp(rho * dE / 2) * (Z0 + dZf(dE, x))
        v = 2 * (g(dE, x) - al * c0 * Z0) / (x - 1e-6) ** 2
        if best is None or v < best[0]: best = (v, x)
    # Lemma 7 (far powers) from the same norms
    J = rec["J"]; UPf = 1 + 1e-9
    beta = UPf / rho; eps = bb; e1 = b1; rh = rho / (2 * (J + 3))
    k = 1 + e1 * rho * E0
    g = k * eps * rho * Z0 * beta * c0 * rh * y0 + e1 * rho * (P0 + 2 * E0)
    dE = k * (y0 + eps * rho * Z0 * beta * c0) / (1 - g)
    dc = c0 * rh * dE; dZ = beta * (dc * y0 + c0)
    zj = (1 / (2 * J + 3) + eps) * (dc * Z0 + c0 * dZ) * UPf
    return rec["adag"] * best[0], dict(y0=y0, c0=c0, Z0=Z0, E0=E0, P0=P0, wlo=wlo, x=best[1], zj=zj)


def rec_w(cen, a, b, kd):
    """omega's Taylor coefficients in t (exact integers on 2^-S rounded as floats of the exact rationals)"""
    wide = cen["bmax"] - cen["amin"]; n = len(cen["w"])
    s0 = (a + b - 2 * cen["amin"]) / wide - 1; sig = (b - a) / wide
    return [float(sum(Fraction(cen["w"][k]) * math.comb(k, j) * s0 ** (k - j) * sig ** j for k in range(j, n))) for j in range(kd + 1)]


def lemma1q(args):
    """the contraction constant of Lemma 1's chain on the real interval at rho and at rho' = ratio rho, from the centre's norms:
    q = d [(1 + e1 r |E|) exp(r |E| / 2) e r |Z| beta |Y| r |c| / 2 + e1 r (|P| + 2 |E|)], r the radius, beta = 1/r, d = 1, e the upper end"""
    parts = [p.split(":") for p in args.parts.split(",")]
    sel = [Fraction(x) for x in args.at.split(",")]
    ratio = Fraction(args.ratio)
    for centre, folder, cut in parts:
        cen = None
        for k in range(int(cut)):
            p = os.path.join(folder, f"interval_{k}_of_{cut}.json")
            if not os.path.exists(p): continue
            r = json.load(open(p))
            if Fraction(r["a"]) not in sel: continue
            if cen is None: cen = load_centre(centre, ("Y", "c", "E", "Z"))
            a, b = Fraction(r["a"]), Fraction(r["b"]); kd = r["KDEG"]
            F = {nm: shifted_float(cen, nm, a, b, kd) for nm in ("Y", "c", "E", "Z")}
            m, h = float((a + b) / 2), float((b - a) / 2)
            from scipy.signal import fftconvolve
            Y2 = fftconvolve(F["Y"], F["Y"]); Zs = fftconvolve(F["Z"], F["Z"])
            Zp = np.zeros_like(Zs); Zp[:, 1:, :] = Zs[:, :-1, :]
            rho0 = float(RHO)
            Pn = np.zeros((Zs.shape[0] + 1,) + Zs.shape[1:], complex)
            Pn[:Y2.shape[0], :Y2.shape[1], :Y2.shape[2]] += Y2 / 2
            Pn[:Zs.shape[0]] += m * rho0 * Zp / 2; Pn[1:Zs.shape[0] + 1] += h * rho0 * Zp / 2
            out = []
            for sc in (1.0, float(ratio)):
                w = sc ** np.arange(F["Y"].shape[1])[None, :, None]
                wP = sc ** np.arange(Pn.shape[1])[None, :, None]
                nm = lambda x, ww: float((np.abs(x) * ww).sum())
                y, c, E, Z = (nm(F[n], w) for n in ("Y", "c", "E", "Z")); P = nm(Pn, wP)
                rr = rho0 * sc; eps = float(b) * (1 + 1e-12); e1 = eps / (1 - eps)
                q = (1 + e1 * rr * E) * math.exp(rr * E / 2) * eps * rr * Z * (1 / rr) * y * rr / 2 * c + e1 * rr * (P + 2 * E)
                out.append(q)
            say(f"[{r['a']}, {r['b']}] e_max {float(b):.6f}: contraction constant of Lemma 1 at rho {out[0]:.3f}, at rho' = {float(ratio)} rho {out[1]:.3f}")
            if args.mutate == "norm": out[1] *= 2
            if out[1] >= 1 or out[0] >= 1: return 1
    return 0


def z2(args):
    parts = [p.split(":") for p in args.parts.split(",")]
    sel = [Fraction(x) for x in args.at.split(",")]
    ok = True
    for centre, folder, cut in parts:
        cen = None
        for k in range(int(cut)):
            p = os.path.join(folder, f"interval_{k}_of_{cut}.json")
            if not os.path.exists(p): continue
            r = json.load(open(p))
            if Fraction(r["a"]) not in sel: continue
            if cen is None: cen = load_centre(centre, ("Y", "c", "E", "Z"))
            z, info = z2_again(r, cen, k, int(cut))
            if args.mutate == "norm": z *= 0.9
            rel = z / r["Z2"] - 1
            good = z <= r["Z2"] * (1 + 1e-6) and abs(rel) < 1e-4
            zjrel = info["zj"] / r["Z_far_j"] - 1
            good = good and abs(zjrel) < 1e-4 and info["zj"] <= r["Z_far_j"] * (1 + 1e-6)
            say(f"   Lemma 7 again: Z_far_j of the record {r['Z_far_j']:.6f}, again {info['zj']:.6f} (ratio - 1 = {zjrel:+.1e})")
            ok &= good
            say(f"[{r['a']}, {r['b']}]: Z2 of the record {r['Z2']:.6e}, again {z:.6e} (ratio - 1 = {rel:+.2e}); Cauchy radius {info['x']}; "
                f"norms y {info['y0']:.4f} c {info['c0']:.4f} Z {info['Z0']:.4f} E {info['E0']:.5f} P {info['P0']:.5f}; wlo {info['wlo']:.6f}")
    say("Z2 agrees" if ok else "Z2 DIFFERS")
    return 0 if ok else 1


def omega_at(cen, a, b, kdeg, t):
    W = weights(cen, a, b, kdeg, t)
    den = 1
    for w in W: den = den * w.denominator // math.gcd(den, w.denominator)
    return arb(sum(cen["w"][k] * int(W[k] * den) for k in range(len(W)))) / arb(den) / arb(2) ** cen["S"]


def delta(args):
    """every row of hp/data/delta_all.csv with D in [--dlo, 240.2] solved at the exact decimal of D (kinds direct, ladder_fit)
    and the certificate row of data/nk_runs.csv, against 2 pi / (omega +- r_min) of the interval of the cover that holds
    e = 1/(D - 2): the stored Delta within the ball widened by the row's own error"""
    import csv
    from decimal import Decimal
    here = os.path.dirname(os.path.abspath(__file__))
    rows = [(q["D"], q["Delta"], q["err"] or "0", q["kind"], "delta_all") for q in
            csv.DictReader(open(os.path.join(here, "..", "..", "hp", "data", "delta_all.csv"), newline=""))
            if q["D"] != "inf" and float(q["D"]) >= args.dlo and q["kind"] in ("direct", "ladder_fit")]
    rows += [(q["D"], q["Delta"], q["Delta_err"], "certificate", "nk_runs") for q in
             csv.DictReader(open(os.path.join(here, "data", "nk_runs.csv"), newline=""))
             if q["D"] != "inf" and float(q["D"]) >= args.dlo and q["closes"] == "yes"]
    parts = [p.split(":") for p in args.parts.split(",")]
    recs = []
    for centre, folder, cut in parts:
        cen = None
        for k in range(int(cut)):
            p = os.path.join(folder, f"interval_{k}_of_{cut}.json")
            if not os.path.exists(p): continue
            if cen is None: cen = load_centre(centre)
            recs.append((Fraction(json.load(open(p))["a"]), Fraction(json.load(open(p))["b"]), json.load(open(p)), cen))
    recs.sort(key=lambda x: x[0])
    ctx.prec = 200
    ok = True; n = 0; worst = 0.0; low = 0
    for D, Delta, err, kind, src in rows:
        e = 1 / (Fraction(Decimal(D)) - 2)
        hit = [x for x in recs if x[0] <= e <= x[1]]
        if not hit: continue
        a, b, r, cen = hit[0]
        t = (2 * e - a - b) / (b - a)
        om = omega_at(cen, a, b, r["KDEG"], t)
        ball = 2 * arb.pi() / (om + arb(0, r["rmin"]))
        stored = Fraction(Decimal(Delta))
        if args.mutate == "shift": stored *= 1 + Fraction(1, 10 ** 8)
        gap = abs(arb(stored.numerator) / arb(stored.denominator) - ball.mid())
        good = bool(gap <= ball.rad() + arb(err))
        if e > Fraction(21, 5000):
            worst = max(worst, float(gap.mid()) / float((ball.rad() + arb(err)).mid()))
        n += 1; low += e > Fraction(21, 5000)
        ok &= good
        if not good or args.verbose: say(f"D = {D} ({kind}): stored {float(stored):.15f}, centre {float(ball.mid()):.15f}, |gap| {float(gap.mid()):.2e}, radius {float(ball.rad()):.2e}: {'inside' if good else 'OUTSIDE'}")
    say(f"{n} stored rows with D >= {args.dlo} ({low} of them above e = 21/5000); the largest of |gap| / (radius + row error) among those {worst:.3f}")
    say("every stored row is inside the enclosure" if ok and n else "a stored row is OUTSIDE (or none was found)")
    return 0 if ok and n else 1


def csv_rows(args):
    """data/nk_box_second_wide.csv against the three records of --records (a folder): every column that a record holds"""
    import csv
    rows = list(csv.DictReader(open(args.csv, newline="")))
    ok = True
    recs = {}
    for k in range(3):
        r = json.load(open(os.path.join(args.records, f"interval_{k}_of_3.json")))
        recs[r["a"]] = r
    if len(rows) != 3 or set(r["e_lo"] for r in rows) != set(recs): say("the rows are not the three intervals"); ok = False
    for row in rows:
        r = recs.get(row["e_lo"])
        if r is None: continue
        a, b = Fraction(r["a"]), Fraction(r["b"])
        want = dict(e_hi=r["b"], D_lo=str(2 + 1 / b), D_hi=str(2 + 1 / a), Delta_at_e_lo=r["Delta_a"], Delta_at_e_hi=r["Delta_b"],
                    rho=r["rho"], rhop=r["rhop"], rdisc=r["rdisc"], centre_sha256=r["centre_sha256"], program_sha256=r["code_sha256"])
        for k in ("Z", "Y0", "Z2", "r_min", "r_max"):
            rk = {"r_min": "rmin", "r_max": "rmax"}.get(k, k)
            if args.mutate == "stale" and k == "Z": r = dict(r, Z=r["Z"] * 1.0001)
            if float(row[k]) != r[rk]: say(f"[{r['a']}] {k}: CSV {row[k]} record {r[rk]!r}"); ok = False
        for k in ("J", "M", "nu1", "L", "Jw", "JC", "MC", "PD"):
            if int(row[k]) != r[{"nu1": "nu1"}.get(k, k)]: say(f"[{r['a']}] {k}: CSV {row[k]} record {r[k]}"); ok = False
        for k, v in want.items():
            if str(row[k]) != str(v) and not (k.startswith("D_") and Fraction(row[k]) == Fraction(v)):
                say(f"[{r['a']}] {k}: CSV {row[k]} record {v}"); ok = False
    say("the CSV agrees with the records" if ok else "the CSV DIFFERS from the records")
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
    ap.add_argument("cmd", choices=["cover", "lemma10", "z2", "delta", "csv", "lemma1q"])
    ap.add_argument("--csv"); ap.add_argument("--ratio", default="11/10"); ap.add_argument("--records"); ap.add_argument("--dlo", type=float, default=200.0); ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--at", help="z2: the lower ends of the intervals to repeat, a, comma separated")
    ap.add_argument("--parts"); ap.add_argument("--n", type=int, default=52); ap.add_argument("--cover")
    ap.add_argument("--mutate", choices=["gap", "Z", "join", "endpoint", "disc", "left", "norm", "shift", "stale"])
    args = ap.parse_args()
    if not __debug__: raise SystemExit("run without -O")
    return {"cover": cover, "lemma10": lemma10, "z2": z2, "delta": delta, "csv": csv_rows, "lemma1q": lemma1q}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
