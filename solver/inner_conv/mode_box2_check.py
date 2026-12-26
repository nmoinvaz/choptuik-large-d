#!/usr/bin/env python3
"""mode_box2_check.py: a second check of the sub-box and the joins of the box 1/2000 <= e <= 9/10000 (#361, proof/A_all_modes_box2_review.md).

It reads the centers' polynomials (nk_box.py's poly.json, Chebyshev series in e) with mpmath and shares no code with sub_box.py, mode_box.py or mode_box_review.py.

    python3 mode_box2_check.py poly P.json A.json LO HI LO2 HI2 --rcert=1.31e-14 --rfields=2e-14 [--tol=1e-30]
        P.json: the certified center of [LO, HI]; A.json: the same polynomials written for [LO2, HI2]. At 7 values of e of [LO2, HI2] it forms Y, E-hat and w from both and prints the
        largest difference in the norms sum |Y_(j,mu)| (and the same weighted with rho^j) + |w|. Exit 0 if it is below --tol and rcert + difference is below rfields.
    python3 mode_box2_check.py omega NK1.json NK2.json P.json [--cert=1.31e-14]
        w of the first box (nk_box1.json) at e = 1/2000, of the old second box (nk_box2.json) and of P.json (the second box's new center), compared at e = 1/2000 and over the box
        of P. Only w: this is a necessary condition for one solution, not the join (nk_box_join.py needs the first box's poly.json). Exit 0 if all differences are below the radii.
    python3 mode_box2_check.py cert JOIN.log OUT.json --lo=1/2000 --hi=9/10000
        the certificate of the join log written as the json record that mode_box_review.py cover reads, for the sub-box [lo, hi] of the log's box (e = 1/(D - 2) at its two D)

--mutate=shift (e of A moved by 1e-9), drop (the last Chebyshev order of A left out), bigr (rfields below rcert + the difference): each must exit 1.
"""
import json
import re
import sys
from fractions import Fraction

import mpmath as mp

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and "=" in v)
mutate = kw.get("mutate")
mp.mp.dps = 80
RHO = mp.mpf(41) / 1024
E_VALUES = [Fraction(1, 2000), Fraction(1, 1700), Fraction(1, 1500), Fraction(7, 10000), Fraction(3, 4000), Fraction(4, 5000), Fraction(9, 10000)]


def tm(F, K):
    """T_0(t), ..., T_(K-1)(t) as mpf, t an exact Fraction"""
    t = mp.mpf(F.numerator) / F.denominator; out = [mp.mpf(1), t]
    while len(out) < K: out.append(2 * t * out[-1] - out[-2])
    return out[:K]


def val(v):
    """hi + lo as one mpc, as nk_point.unpacked reads an entry [j, mu, re, im, re_lo, im_lo]"""
    return mp.mpc(mp.mpf(v[2]) + (mp.mpf(v[4]) if len(v) > 4 else 0), mp.mpf(v[3]) + (mp.mpf(v[5]) if len(v) > 4 else 0))


def load(path):
    o = json.load(open(path)); return o, [mp.mpf(v) for v in o["w"]]


def evaluate(rows, T):
    """{(j, mu): sum_m T_m c_m} from the Chebyshev orders' entry lists"""
    out = {}
    for m, y in enumerate(rows):
        if mutate == "drop" and m == len(rows) - 1: continue
        for v in y: out[v[0], v[1]] = out.get((v[0], v[1]), 0) + T[m] * val(v)
    return out


def norms(x, z):
    """sum |x - z| and sum rho^j |x - z| over the union of the keys"""
    s = sw = mp.mpf(0)
    for k in set(x) | set(z):
        d = abs(x.get(k, 0) - z.get(k, 0)); s += d; sw += d * RHO ** k[0]
    return s, sw


def cmd_poly(a):
    P, A = a[0], a[1]; lo, hi, lo2, hi2 = (Fraction(v) for v in a[2:6]); rc, rf = mp.mpf(kw["rcert"]), mp.mpf(kw["rfields"]); tol = mp.mpf(kw.get("tol", "1e-30"))
    (po, pw), (ao, aw) = load(P), load(A); assert po["rho"] == ao["rho"] and len(pw) == len(aw) and len(po["Y"]) == len(ao["Y"]) and lo <= lo2 < hi2 <= hi, "polynomials of different shape, or no sub-box"
    worst = dict(Y=mp.mpf(0), Yw=mp.mpf(0), Eh=mp.mpf(0), Ehw=mp.mpf(0), w=mp.mpf(0)); K = len(pw)
    for e in E_VALUES:
        ts, tb = (2 * e - lo - hi) / (hi - lo), (2 * e - lo2 - hi2) / (hi2 - lo2)
        if mutate == "shift": tb += Fraction(1, 10 ** 9)
        Tp, Ta = tm(ts, K), tm(tb, K); d = {}
        for name in ("Y", "Eh"): d[name], d[name + "w"] = norms(evaluate(po[name], Tp), evaluate(ao[name], Ta))
        d["w"] = abs(sum(c * t for c, t in zip(pw, Tp)) - sum(c * t for c, t in zip(aw, Ta)))
        print(f"e = {e}: Y {mp.nstr(d['Y'], 3)} (rho-weighted {mp.nstr(d['Yw'], 3)}), E-hat {mp.nstr(d['Eh'], 3)} ({mp.nstr(d['Ehw'], 3)}), w {mp.nstr(d['w'], 3)}", flush=True)
        for k in worst: worst[k] = max(worst[k], d[k])
    big = max(worst["Y"], worst["Eh"]) + worst["w"]; print(f"largest difference in the norm |Y| + |w|: {mp.nstr(worst['Y'] + worst['w'], 3)}; with E-hat: {mp.nstr(big, 3)}")
    rf = rf if mutate != "bigr" else rc
    ok = big < tol and rc + big < rf; print(f"rcert {mp.nstr(rc, 3)} + difference {mp.nstr(big, 3)} = {mp.nstr(rc + big, 6)} against rfields {mp.nstr(rf, 3)}"); print("PASS" if ok else "FAIL"); return 0 if ok else 1


def cmd_omega(a):
    n1, n2, P = (json.load(open(a[0])), json.load(open(a[1])), load(a[2])[1]); w1, w2 = [mp.mpf(v) for v in n1["w"]], [mp.mpf(v) for v in n2["w"]]
    if mutate == "shift": P = [P[0] + mp.mpf("1e-8")] + P[1:]
    rc = mp.mpf(kw.get("cert", "1.31e-14")); r1, r2 = mp.mpf(n1["radius"]), mp.mpf(n2["radius"]); at = lambda w, s: sum(c * s ** k for k, c in enumerate(w))
    e1, e2 = Fraction(n1["box"][1]), Fraction(n2["box"][0]); assert e1 == e2 == Fraction(1, 2000)
    a1, a2, a3 = at(w1, 1), at(w2, -1), at(P, -1); print(f"w(1/2000): first box {mp.nstr(a1, 25)}, old second box {mp.nstr(a2, 25)}, new second box {mp.nstr(a3, 25)}")
    d13, d23 = abs(a1 - a3), abs(a2 - a3); print(f"|w1 - w_new| {mp.nstr(d13, 3)} (first box radius {mp.nstr(r1, 3)}), |w_old - w_new| {mp.nstr(d23, 3)} (old second radius {mp.nstr(r2, 3)})")
    ts = [mp.mpf(i) / 20 - 1 for i in range(41)]; worst = max(abs(sum(c * mp.chebyt(k, t) for k, c in enumerate(w2)) - sum(c * mp.chebyt(k, t) for k, c in enumerate(P))) for t in ts)
    print(f"over the whole box (41 values of s): largest |w_old - w_new| {mp.nstr(worst, 3)}")
    ok = d13 + rc < r1 and d23 + rc < r2 and worst + rc < r2; print("PASS" if ok else "FAIL"); return 0 if ok else 1


def cmd_cert(a):
    text = open(a[0]).read(); m = re.search(r"^CLOSES: every real D from (\S+) to (\S+), one solution within (\S+) of the center.*, rho (\S+)$", text, re.M); z = re.search(r"^Z (\S+); \|X'F''\| <= (\S+); r (\S+):", text, re.M)  # the radius of the Z line has 3 digits, the CLOSES line rounds it to 2
    assert m and z, "no verdict in the log"; whole = sorted(1 / (Fraction(v) - 2) for v in (m[1], m[2])); lo, hi = Fraction(kw["lo"]), Fraction(kw["hi"]); big = whole
    assert big[0] <= lo < hi <= big[1], "no sub-box"
    json.dump(dict(box=[str(lo), str(hi)], D=[m[1], m[2]], rho=m[4], radius=z[3], closes=True, Z=z[1], C=z[2]), open(a[1], "w"), indent=1); print(f"wrote {a[1]}: box {lo} {hi}, radius {z[3]}, Z {z[1]}, C {z[2]}"); return 0


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]; sys.exit(dict(poly=cmd_poly, omega=cmd_omega, cert=cmd_cert)[args[0]](args[1:]))
