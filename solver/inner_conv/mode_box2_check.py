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

    python3 mode_box2_check.py review back|node|count|norms POLY [RECORDS.jsonl ...] --box=LO,HI [--e=...] [--a=-0.1 --want=3 --J=30]
        mode_box_review.py's own back, node, count and norms with its center map x = (e - 1/4000)/(1/4000), written for the first box [0, 1/2000], replaced by that of [LO, HI]
        (its e lists for back and node by the box's ends and middle). That map and the e lists are the only changes; the file is read and not edited. The program is the reviewer's, so
        what it shares with mode_box.py (the equations, Node) stays shared. --mutate=box takes the first box's map instead: back must fail.

    python3 mode_box2_check.py kbound FIELDS.npz RECORDS.jsonl ... [--rounding=3.33e-16]
        the factor k = 1/(1 - 1.01 R/w0) that mode_box.py hands to moved_by, as the run's float64 code forms it (without the + 1e-15 of main), against the exact k = 1/(1 - R/wmin) that
        1/|a + i mu w'| <= k/|a + i mu w| needs for |w' - w| <= R, in exact fractions. Then, per stored piece, the largest column plus t times its `errors`, t = the relative shortfall
        of k - 1 if k were --rounding too small (moved_by is a series in (R, k - 1) with nonnegative coefficients, so a k - 1 smaller by the factor 1/(1 + t) lowers every moved field
        by at most that factor; the fields' errors enter a column only through `errors`). Exit 0 if k >= the exact k and every column plus its increase stays below 1.

    python3 mode_box2_check.py fields FIELDS.npz A.json LO HI [--tol=1e-13]
        the field file's e, w and Y at its Ny nodes of y against A.json's polynomials at the same e (t = y exactly): the field file was made from this center. The Y of the field file is
        a float64 interpolation from K_f states, so the difference is its dropped orders and rounding, not zero. Exit 0 if every node is below --tol in sum |Y| + |w|.

    python3 mode_box2_check.py tails FIELDS.npz RECORDS.jsonl ... --terms=run|5
        mode_box.py's `tails` sums the Neumann series of the E equation to n terms and bounds the rest by d0 back q^(n+1), added to every tail T(k). The paths into the block weigh the
        tails by chi, whose differences sum to XA (the largest column of X'A), so a tail larger by delta moves a column by XA delta. For each piece (sg = Re l - r; q, d0, back from the
        field file's norms, formed here) this prints the largest XA delta, delta = d0 back (q^6 - q^(n+1)), n the first n >= 5 with q^(n+1) < 1e-16 (the run's code), and tells if the
        largest column plus XA delta stays below 1. --terms=run: the run's code (delta 0). --terms=5: five terms, as before this box. An estimate from the stored XA, not a rerun.

    python3 mode_box2_check.py path FIELDS.npz RECORDS.jsonl ... --re=-0.1 [--code=SHA12] [--rmax=0.13]
        what mode_path.py leaves open (it asks for the hash of a given field file, one pair of box ends and r <= 0.13): here every record must carry the field file's hash and its whole
        box string, the line's re, mutate null, the one code (--code names it), and r <= rmax (the aliasing weight 1.3 h of mode_box.py holds for r <= 0.13), and the discs must cover 0 <= Im
        lam <= w by mode_path.py's rule. The settings J, M, M2, Lm, N1 are printed, not required to agree (each record is a bound on its own). Exit 0 if all hold.

--mutate=shift (poly: the variable t of A moved by 1e-9; omega: w of P moved by 1e-8; fields: y moved by 1e-3), drop (the last Chebyshev order of A left out; path: the discs over the line's middle left out), bigr (rfields below rcert + the difference; path: one r of 0.19), box (review: the first box's map; path: one record's box string with another radius), low (kbound: 0.99 for 1.01), w (kbound: w0 = 5.0), hash (path: one record's fields hash changed), code (path: one record's code changed), short (path: the widest disc half as large): each must exit 1.
"""
import json
import re
import sys
from fractions import Fraction

import mpmath as mp

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and "=" in v)
mutate = kw.get("mutate")
assert mutate in (None, "shift", "drop", "short", "bigr", "box", "low", "w", "noE", "hash", "code"), "no such mutation"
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


def cmd_review(a):
    import os
    cmd, poly, rest = a[0], a[1], a[2:]; path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "mode_box_review.py"); src = open(path).read()
    lo, hi = (Fraction(v) for v in kw["box"].split(",")); ec, eh = float((lo + hi) / 2), float((hi - lo) / 2)
    if mutate == "box": ec = eh = 0.00025
    for old, new in (("x = (e - 0.00025) / 0.00025", "x = (e - EC) / EH"), ("for e in (0.0, 0.000125, 0.00025, 0.000375, 0.0005):", "for e in BACK_E:"), ("for e in (0.00025, 0.0005):", "for e in NODE_E:")):
        assert src.count(old) == 1, f"mode_box_review.py changed: {old!r}"; src = src.replace(old, new)
    ns = {"__name__": "mode_box_review_box", "__file__": path, "EC": ec, "EH": eh, "BACK_E": [ec + eh * t for t in (-1, -0.5, 0, 0.5, 1)], "NODE_E": [ec, ec + eh]}; sys.path.insert(0, os.path.dirname(path)); exec(compile(src, path, "exec"), ns)
    center = ns["Center"](poly); print(f"review {cmd}: x = (e - {ec:.6g}) / {eh:.6g}")
    return dict(back=lambda: ns["cmd_back"](center), node=lambda: ns["cmd_node"](center), count=lambda: ns["cmd_count"](center), norms=lambda: ns["cmd_norms"](center, rest))[cmd]()


def cmd_kbound(a):
    import numpy as np
    o = np.load(a[0]); w = o["w"]; N = len(w); C = np.array([[(1 if k == 0 else 2) / N * np.cos(np.pi * k * (2 * i + 1) / (2 * N)) for i in range(N)] for k in range(N)]) @ w
    w0 = float(sum(C[k] * np.cos(k * np.pi / 2) for k in range(N))); cw = np.abs(C) * (1 + 1e-9) + 1e-17; dw = float(o["dw"]); wmin = float(C[0] - cw[1:].sum() - dw); R = float(o["R"])
    if mutate == "w": w0 = 5.0
    k_run = 1 / (1 - (0.9 if mutate == "low" else 1.01) * R / w0); need = 1 / (1 - Fraction(R) / Fraction(wmin)); kap_need = float(need - 1); kap = float(Fraction(k_run) - 1); eps = float(kw.get("rounding", "3.33e-16"))
    print(f"R {R:.3g}, w at the center {w0:.9f}, w lowest {wmin:.9f}; k - 1 of the run {kap:.4e}, needed {kap_need:.4e}: run minus needed {float(Fraction(k_run) - need):+.2e} ({100 * float(Fraction(k_run) - need) / kap_need:+.2f}% of k - 1)")
    t = max(0.0, kap_need / (kap - eps) - 1) if kap > eps else float("inf"); print(f"if k - 1 were {eps:.2e} smaller (the worst rounding of the two operations): moved_by's fields at most {100 * t:.1f}% larger")
    recs = [json.loads(v) for f in a[1:] for v in open(f)]; worst = max(max(v["near"], v["high"], v["wide"]) + t * v["errors"] for v in recs); col = max(max(v["near"], v["high"], v["wide"]) for v in recs); top = max(v["errors"] for v in recs)
    print(f"{len(recs)} pieces: largest column {col:.4f}, largest `errors` {top:.3e}; largest column + {t:.3f} errors = {worst:.6f}, increase {worst - col:.2e} against 1 - column = {1 - col:.4f}")
    tm_ = 1e-15 / kap; print(f"with main's + 1e-15: k - 1 is {100 * tm_:.1f}% larger, so the fields' moved terms are at most that much larger and the columns by at most {tm_ * top:.2e}")
    ok = float(Fraction(k_run) - need) >= 0 and worst < 1; print("PASS" if ok else "FAIL"); return 0 if ok else 1


def cmd_fields(a):
    import numpy as np
    o = np.load(a[0]); ao, aw = load(a[1]); lo, hi = Fraction(a[2]), Fraction(a[3]); tol = mp.mpf(kw.get("tol", "1e-13")); Ny = len(o["w"]); K = len(aw); worst = mp.mpf(0); Y = o["Y"]
    assert Fraction(float(o["ec"])) == (lo + hi) / 2 or abs(Fraction(float(o["ec"])) - (lo + hi) / 2) < Fraction(1, 10 ** 15), "the field file is about another box"
    for i in range(Ny):
        y = Fraction(float(np.cos(np.pi * (2 * i + 1) / (2 * Ny)))); t = y + (Fraction(1, 1000) if mutate == "shift" else 0); T = tm(t, K); ev = evaluate(ao["Y"], T); h = Y.shape[2] // 2
        dY = sum((abs(mp.mpc(complex(Y[i, j, m + h])) - ev.get((j, m), 0)) for j in range(Y.shape[1]) for m in range(-h, h + 1)), mp.mpf(0)); dY += sum(abs(v) for k, v in ev.items() if k[0] >= Y.shape[1] or abs(k[1]) > h)
        e_poly = (lo + hi) / 2 + (hi - lo) / 2 * y; dw = abs(sum(c * x for c, x in zip(aw, T)) - mp.mpf(float(o["w"][i]))); de = abs(mp.mpf(float(o["e"][i])) - mp.mpf(e_poly.numerator) / e_poly.denominator)
        print(f"node {i}: e - e(y) {mp.nstr(de, 2)}, sum |Y_file - Y_poly| {mp.nstr(dY, 3)}, |w_file - w_poly| {mp.nstr(dw, 3)}"); worst = max(worst, dY + dw)
    ok = worst < tol; print(f"largest {mp.nstr(worst, 3)} against {mp.nstr(tol, 2)}"); print("PASS" if ok else "FAIL"); return 0 if ok else 1


def cmd_tails(a):
    import numpy as np
    o = np.load(a[0]); N = o["c"].shape[0]; rho = float(o["rho"]); C = np.array([[(1 if k == 0 else 2) / N * np.cos(np.pi * k * (2 * i + 1) / (2 * N)) for i in range(N)] for k in range(N)])
    n = {k: float(sum(np.abs(c).sum() for c in np.tensordot(C, o[k], 1))) * (1 + 1e-9) for k in ("c", "W", "G", "Y1", "Z1", "R1")}; recs = [json.loads(v) for f in a[1:] for v in open(f)]; out = []
    for v in recs:
        sg = v["l"][0] - v["r"]; beta = max(1.0, 2 / (2 + sg)); q = beta * n["Z1"] * n["W"] / 2 + n["R1"]; d0 = (n["Y1"] + beta * n["Z1"] * n["c"] / rho) / (1 - q); back = (beta * n["c"] * n["W"] + rho * n["G"]) / 2
        run = next(m for m in range(5, 60) if q ** (m + 1) < 1e-16); delta = d0 * back * (q ** 6 - q ** (run + 1)) if kw.get("terms", "run") == "5" else 0.0
        out.append((max(v["near"], v["high"], v["wide"]), v["XA"] * delta, v["XA"], delta, run, q, v["l"][1]))
    top = max(out, key=lambda t: t[0] + t[1])
    print(f"{len(recs)} pieces, --terms={kw.get('terms', 'run')}: n of the run {sorted({t[4] for t in out})}, q up to {max(t[5] for t in out):.4f}; largest XA {max(t[2] for t in out):.3e}, largest delta {max(t[3] for t in out):.2e}, largest XA delta {max(t[1] for t in out):.3e}")
    print(f"largest column {max(t[0] for t in out):.4f}; largest column + XA delta {top[0] + top[1]:.4f} at Im {top[6]:.4f}; pieces with column + XA delta >= 1: {sum(t[0] + t[1] >= 1 for t in out)}")
    ok = top[0] + top[1] < 1; print("PASS" if ok else "FAIL"); return 0 if ok else 1


def cmd_path(a):
    import hashlib
    import numpy as np
    o = np.load(a[0]); sha = hashlib.sha256(open(a[0], "rb").read()).hexdigest()[:12]; box = str(o["box"]); re_ = float(kw["re"]); rmax = float(kw.get("rmax", 0.13)) * (1 + 1e-6); N = len(o["w"])
    C = np.array([[(1 if k == 0 else 2) / N * np.cos(np.pi * k * (2 * i + 1) / (2 * N)) for i in range(N)] for k in range(N)]) @ o["w"]; wmax = float(C[0] + (np.abs(C[1:]) * (1 + 1e-9) + 1e-17).sum() + o["dw"])
    recs = sorted((json.loads(v) for f in a[1:] for v in open(f)), key=lambda v: v["l"][1] - v["r"]); assert recs, "no records"; bad = []
    if mutate == "hash": recs[len(recs) // 2]["fields"] = "0" * 12
    if mutate == "box": recs[len(recs) // 2]["box"] = recs[len(recs) // 2]["box"].replace("radius 2e-14", "radius 1e-14")
    if mutate == "bigr": recs[len(recs) // 2]["r"] = 0.19
    if mutate == "code": recs[len(recs) // 2]["code"] = "0" * 12
    if mutate == "drop": recs = [v for v in recs if abs(v["l"][1] - wmax / 2) > v["r"]]
    if mutate == "short": max(recs, key=lambda v: v["r"])["r"] /= 2
    codes = {v["code"] for v in recs}; want = kw.get("code")
    for what, n in (("fields hash", sum(v["fields"] != sha for v in recs)), ("box string", sum(v["box"] != box for v in recs)), ("re or mutate", sum(v["re"] != re_ or v["l"][0] != re_ or v["mutate"] is not None for v in recs)), ("r above rmax", sum(not 0 < v["r"] <= rmax for v in recs)), ("column or nu", sum(max(v["near"], v["high"], v["wide"]) >= 1 or v["nu"] >= 0.9 for v in recs))):
        if n: bad.append(f"{n} records with r above {rmax:.4f}" if what == "r above rmax" else f"{n} records with the wrong {what}")
    if len(codes) != 1 or (want and codes != {want}): bad.append(f"codes {sorted(codes)}, wanted {want or 'one'}")
    at = 0.0
    for v in recs:
        if v["l"][1] - v["r"] > at + 1e-12: bad.append(f"gap: nothing covers {at:.6f} to {v['l'][1] - v['r']:.6f}")
        at = max(at, v["l"][1] + v["r"] * (1 - 1e-7))
    if at < wmax: bad.append(f"ends at Im {at:.6f}, w reaches {wmax:.6f}")
    sets = {}
    for v in recs: k = (v["J"], v["M"], v["M2"], v["Lm"], v["N1"]); sets[k] = sets.get(k, 0) + 1
    print(f"Re {re_}: {len(recs)} records, fields {sha}, box '{box}', code {sorted(codes)}, settings (J, M, M2, Lm, N1) {sets}, largest r {max(v['r'] for v in recs):.8f}, to Im {at:.6f} of w up to {wmax:.6f}, largest column {max(max(v['near'], v['high'], v['wide']) for v in recs):.4f}")
    for b in bad: print("FAIL:", b)
    print("FAIL" if bad else "PASS"); return 1 if bad else 0


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]; sys.exit(dict(poly=cmd_poly, omega=cmd_omega, cert=cmd_cert, review=cmd_review, kbound=cmd_kbound, fields=cmd_fields, tails=cmd_tails, path=cmd_path)[args[0]](args[1:]))
