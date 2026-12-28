#!/usr/bin/env python3
"""far_box_ends.py: do the two ends of the new box e in [1/173, 1/98] name the same solution as the proofs beside it? (#89, proof/A_far_box_ends.md)

    far_box_ends.py unique [--out=FILE.json]                 the radius in which each old proof's zero is unique (Lemma 2 of proof/A_all.md), every rounding outward
    far_box_ends.py dist SPECA SPECB --norm=l1|star --rho=R [--J=90 --M=33 --J0=90 --lam=0.8] [--e=1/98]     the distance of two stored centers at one e, in balls
    far_box_ends.py ends SPEC.json [--mutate=...]            the verdict at each end for the box record's r_new (spec.new.record: far_box_record.py); exit 0 when every end joins
        SPEC = {"new": {"record": REC.json}, "ends": [{"label", "e": "1/173", "old": "box5", "new_center": C, "old_center": C, "old_declared": {...}}, ...]}
        the new center of every end is the file of the record's poly_sha256, far_box_cone.py topoly's poly.json: {"kind": "nk_poly", "path", "sha256", "box": [A, B]}, A, B the record's e-box.
        mkcheb's npz (conv_cheb) has another hash and is refused; so is any file that is neither the record's polynomial nor a node center of its plan. The old center is the proof's own file: box 5 at e = 1/173 (nk_poly poly.json, sha256 c67f8449..., box [1/198, 1/173], r_unique 4.1431e-12), D 100 at
        e = 1/98 (conv c90_73r_90_100.npz, sha256 7600ed7d..., J0 90, r_unique 7.6074e-14). The record's J0 must be the old proof's (D 100: 90).
    far_box_ends.py mkcheb OUT.npz --box=A,B --Kc=K NODE.npz ...   Chebyshev coefficients (Kc terms) of conv.py states at the Chebyshev nodes of the box, ascending in e (far_box_close.bar_vectors)
    far_box_ends.py check [--mutate=...]                      planted checks of the conversion, the distance, the uniqueness radius and the verdict
    mutations (each must exit 1, with a FAIL line): shift (a center moved by 1e-11), rho (rho mixed up in the conversion), tail (coefficients beyond the smaller support
    dropped), J0 (the new proof at J0 45 against the old one's 90), norms (the l1 distance in place of the old proof's star norm at D 100), unique (the radius r of the old
    proof in place of its uniqueness radius)

A center spec is a dict: {"kind": "conv" | "conv_cheb" | "nk_json" | "nk_poly", "path": FILE, "sha256": HEX, "box": [A, B] (the Chebyshev kinds)}.
  conv       conv.py's npz: x = (D_(j,mu) rho0^j, omega) for odd mu > 0, rho0 = the file's float (the scale far_weighted_cert.Center divides by: arb(rho0), the double)
  conv_cheb  mkcheb's npz: C[m] the Chebyshev coefficients (in s = (2 e - A - B)/(B - A)) of such x
  nk_json    nk_point.py's saved center: Y = [j, mu, re, im, re rest, im rest] scaled by rho^j at the file's "rho"
  nk_poly    nk_box.py's poly.json: the same, one list per Chebyshev term m, and "w" the Chebyshev coefficients of omega
Every coefficient is converted to the norm's rho by (rho/rho0)^j, in balls of 200 bits. The distance runs over the union of both centers' coefficients.

What is proved here and what is computed is in proof/A_far_box_ends.md. Run from solver/inner_conv. Needs python-flint (balls of 200 bits), no 80-bit type."""
import argparse
import hashlib
import json
import math
import os
import sys
from decimal import Decimal
from fractions import Fraction

import numpy as np
from flint import acb, arb, ctx, fmpq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ctx.prec = 200
MUT = [None]
_argv = sys.argv; sys.argv = sys.argv[:1]
import far_box_join as fj  # noqa: E402
import far_box_record as fr  # noqa: E402
sys.argv = _argv
FAILS = []


def say(ok, msg):
    if not ok: FAILS.append(msg)
    print(("ok   " if ok else "FAIL ") + msg, flush=True)
    return ok


def fq(x):
    x = Fraction(x)
    return arb(fmpq(x.numerator, x.denominator))


def up_f(x):
    """the double above an arb's upper end"""
    return math.nextafter(float(arb(x).upper()), math.inf)


def dn_f(x):
    return math.nextafter(float(arb(x).lower()), -math.inf)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while part := f.read(1 << 24): h.update(part)
    return h.hexdigest()


def dec_up(s, down=False):
    """a printed decimal (rounded to nearest at its last digit) moved outward by half a unit of that digit, as an exact Fraction"""
    d = Decimal(s); unit = Decimal(1).scaleb(d.as_tuple().exponent)
    return Fraction(d + (-unit if down else unit) / 2)


# ---------------------------------------------------------------------------------------------------------------- centers
class Center:
    """Y: {(p, mu): acb} the coefficients Y_(p,mu) rho_c^p of both signs of mu, omega: an arb, rho_c: an arb, the scale of the stored coefficients"""
    def __init__(s, Y, omega, rho_c, info): s.Y, s.omega, s.rho_c, s.info = Y, omega, rho_c, info

    def at(s, rho):
        """the coefficients scaled to rho: Y_(p,mu) rho^p"""
        q = fq(rho) / s.rho_c
        if MUT[0] == "rho": q = s.rho_c / fq(rho)
        pw = {}; out = {}
        for (p, mu), v in s.Y.items():
            if p not in pw: pw[p] = q ** p
            out[p, mu] = v * pw[p]
        return out, s.omega


def cheb_T(s, K):
    """T_0(s) ... T_(K-1)(s) in balls, s an exact Fraction"""
    x = fq(s); t = [arb(1), x]
    while len(t) < K: t.append(2 * x * t[-1] - t[-2])
    return t[:K]


def conv_unpack(x, M, J, rho0):
    Lc = M + 1; K = (M + 1) // 2; n = 2 * K * (J + 1); assert len(x) == n + 1, (len(x), n)
    zz = np.asarray(x[:n]).reshape(J + 1, K, 2); Y = {}
    for p in range(J + 1):
        for i in range(K):
            a, b = arb(float(zz[p, i, 0])), arb(float(zz[p, i, 1])); mu = 2 * i + 1
            Y[p, mu] = acb(a, b); Y[p, -mu] = acb(a, -b)
    return Y, arb(float(x[n]))


def load_center(spec, e=None):
    """a Center at the exact Fraction e (the Chebyshev kinds and the single-state kinds check that the file's e is e)"""
    path = os.path.expanduser(spec["path"]); got = sha(path)
    if spec.get("sha256") and spec["sha256"] != got: raise Refused(f"{path}: sha256 {got[:16]} is not the {spec['sha256'][:16]} of the spec")
    k = spec["kind"]
    if k == "conv":
        z = np.load(path); Y, w = conv_unpack(z["x"], int(z["M"]), int(z["J"]), float(z["rho"]))
        if e is not None and abs(float(z["e"]) - float(e)) > 1e-15: raise Refused(f"{path}: the state is at e = {float(z['e'])!r}, not {e}")
        return Center(Y, w, arb(float(z["rho"])), dict(J=int(z["J"]), M=int(z["M"]), kind=k, sha=got))
    if k == "conv_cheb":
        z = np.load(path); a, b = (Fraction(v) for v in spec["box"])
        if [Fraction(v) for v in z["box"].tolist()] != [a, b]: raise Refused(f"{path}: the box of the file is {z['box'].tolist()}, the spec's is {spec['box']}")
        if not a <= Fraction(e) <= b: raise Refused(f"e = {e} is outside the box [{a}, {b}]")
        C = z["C"]; T = cheb_T((2 * Fraction(e) - a - b) / (b - a), C.shape[0]); J, M = int(z["J"]), int(z["M"])
        x = [sum((arb(float(C[m, i])) * T[m] for m in range(C.shape[0])), arb(0)) for i in range(C.shape[1])]
        K = (M + 1) // 2; n = 2 * K * (J + 1); Y = {}
        for p in range(J + 1):
            for i in range(K):
                j = (p * K + i) * 2; mu = 2 * i + 1; Y[p, mu] = acb(x[j], x[j + 1]); Y[p, -mu] = acb(x[j], -x[j + 1])
        return Center(Y, x[n], arb(float(z["rho"])), dict(J=J, M=M, kind=k, sha=got, Kc=C.shape[0]))
    o = json.load(open(path))
    if k == "nk_json":
        Y = {}
        for v in o["Y"]: Y[v[0], v[1]] = acb(arb(v[2]) + v[4], arb(v[3]) + v[5])
        return Center(Y, arb(o["omega"]), fq(Fraction(o["rho"])), dict(J=max(p for p, _ in Y), M=max(abs(m) for _, m in Y), kind=k, sha=got, D=o["D"]))
    if k == "nk_poly":
        a, b = (Fraction(v) for v in spec["box"])
        if not a <= Fraction(e) <= b: raise Refused(f"e = {e} is outside the box [{a}, {b}]")
        K = len(o["Y"]); T = cheb_T((2 * Fraction(e) - a - b) / (b - a), K); Y = {}
        for m, ys in enumerate(o["Y"]):
            for v in ys:
                z = acb(arb(v[2]) + v[4], arb(v[3]) + v[5]) * T[m]; Y[v[0], v[1]] = Y.get((v[0], v[1]), acb(0)) + z
        w = sum((arb(v) * T[m] for m, v in enumerate(o["w"])), arb(0))
        return Center(Y, w, fq(Fraction(o["rho"])), dict(J=max(p for p, _ in Y), M=max(abs(m) for _, m in Y), kind=k, sha=got, K=K, w_coeff=o["w"]))
    raise Refused(f"unknown center kind {k}")


class Refused(Exception):
    pass


# ---------------------------------------------------------------------------------------------------------------- distances
def union_keys(A, B):
    if MUT[0] == "tail":
        pa = max(p for p, _ in A); ma = max(abs(m) for _, m in A); pb = max(p for p, _ in B); mb = max(abs(m) for _, m in B)
        return [k for k in A.keys() & B.keys() if k[0] <= min(pa, pb) and abs(k[1]) <= min(ma, mb)]
    return list(A.keys() | B.keys())


def dist_l1(ca, cb, rho):
    """sum |Y_a - Y_b| rho^p over every coefficient of the union of the supports, plus |omega_a - omega_b|; an arb"""
    A, wa = ca.at(rho); B, wb = cb.at(rho); z = acb(0); s = arb(0)
    for k in union_keys(A, B): s += abs(A.get(k, z) - B.get(k, z))
    return s + abs(wa - wb)


def weight(p, mu, J0): return (1 + arb(p + abs(mu)) / J0) ** 2


def dist_star(ca, cb, rho, J, M, J0, lam):
    """|x_a - x_b|_* = max(|(Y_B, omega)|, lam ||Y_F||_w), B = {p <= J, |mu| <= M}, w = (1 + (p + |mu|)/J0)^2, over the union of the supports. Returns (upper arb, block, rest)"""
    A, wa = ca.at(rho); B, wb = cb.at(rho); z = acb(0); sb = (wa - wb) ** 2; sf = arb(0)
    for (p, mu) in union_keys(A, B):
        d = A.get((p, mu), z) - B.get((p, mu), z); t = abs(d) ** 2 * weight(p, mu, J0) ** 2
        if p <= J and abs(mu) <= M: sb += t
        else: sf += t
    blk = arb(sb.upper()).sqrt(); rest = (lam if isinstance(lam, arb) else arb(float(lam))) * arb(sf.upper()).sqrt()
    return (blk if blk > rest else rest), blk, rest


# ---------------------------------------------------------------------------------------------------------------- the old proofs
def kappa_star(src, tgt):
    """sup of |x|_*tgt over |x|_*src <= 1 at the same J0, tgt's rho not above src's: far_box_join.kappa_star"""
    return fj.kappa_star(src, tgt)


D100 = dict(center_sha256="7600ed7d3dbf26518117171e08d5dc6ce10c5574b86525a99a5591d0c2008781", Z="0.7634509889211624", a_dag="89002035.82129827", lam="0.7999691981405367",
            cert_name="c90_73r_90_100.npz", cert_J0=90, cert_rows_sha256="57663d80deb88c82ed3d76197330c1f80f3022eb1e40173ec4bcd15644e643ac")


JOIN_CSV = os.path.join(HERE, "data", "far_weighted_join.csv")
CERT_CSV = os.path.join(HERE, "data", "far_weighted_cert.csv")
BOX5_JSON = os.path.join(HERE, "data", "nk_box5.json")


def verify_cert_rows(path=None):
    """the rows of the cert CSV that far_weighted_block_join reads for the D 100 center (by name and J0) are the ones the proof used: their sha256 is the constant's"""
    name, J0 = D100["cert_name"], D100["cert_J0"]
    rows = "\n".join(l for l in open(path or CERT_CSV).read().split("\n") if l.startswith(f"{name},{J0},"))
    if hashlib.sha256(rows.encode()).hexdigest() != D100["cert_rows_sha256"] and MUT[0] != "nocertsha":
        raise Refused(f"the rows of data/far_weighted_cert.csv for {name} at J0 {J0} are not the D 100 proof's (sha256 differs)")


def old_d100(radius_s=None, path=None):
    """the D 100 proof's constants from data/far_weighted_join.csv (float64 from rounded-up arb values; moved up one double) and the radius of uniqueness. The proof is anchored by the constants D100
    above (the sha256 of its center, Z, a_dag, lambda), not by the CSV: a CSV that names another center or other numbers is refused"""
    import csv
    rows = list(csv.DictReader(open(path or JOIN_CSV))); v = {r["quantity"]: r["value"] for r in rows}
    if any(r["center_sha256"] != D100["center_sha256"] for r in rows): raise Refused(f"data/far_weighted_join.csv names a center other than the D 100 proof's (sha256 {D100['center_sha256'][:16]})")
    for k in ("Z", "a_dag", "lam"):
        if v[k] != D100[k]: raise Refused(f"data/far_weighted_join.csv has {k} {v[k]}, the D 100 proof's is {D100[k]}")
    return dict(Z=float(v["Z"]), lam=float(v["lam"]), a_dag=float(v["a_dag"]), KZ2=float(v["KZ2"]), G2=float(v["G2"]), R=float(v["R"]), r=float(v["radius"]), omega=float(v["omega"]), sha=v and None,
                center_sha=D100["center_sha256"])


def contraction_radius(holds, lo, hi, steps=100):
    """the largest r' in [lo, hi) the predicate `holds` (Z + C(r') r' < 1, true at lo) accepts, by bisection, rounded down: the result satisfies `holds` (Lemma 2's uniqueness: the map x - X'F(x) contracts on |x - x0| <= r')"""
    assert holds(lo), "the contraction fails at the radius of Lemma 2 itself"
    assert not holds(hi), "the search range ends too early"
    for _ in range(steps):
        mid = (lo + hi) / 2
        if holds(mid): lo = mid
        else: hi = mid
    return lo


def unique_d100(verbose=True):
    """the radius r' in |.|_* up to which Lemma 2's contraction holds: Z + C(r') r' < 1, C(r') = a_dag K Z2~(G r') G^2 with K Z2~ the certified bound for the ball ||Y||_w + |omega| <= G r' (far_weighted_block_join.quadratic)"""
    o = old_d100(); up1 = lambda x: math.nextafter(x, math.inf)
    verify_cert_rows()
    sys.argv, keep = sys.argv[:1], sys.argv
    import far_weighted_block_join as bj
    sys.argv = keep; ctx.prec = 200
    Z = arb(up1(o["Z"])); ad = arb(up1(o["a_dag"])); lam = arb(o["lam"]); g2 = (1 + 1 / lam) ** 2 if o["lam"] <= 1 else 2 * (1 + 1 / lam ** 2); g2 = arb(g2.upper()); kz = bj.kz2_of("c90_73r_90_100.npz", 90, o["omega"])
    csv_g2 = arb(o["G2"])
    assert g2 <= csv_g2 * (1 + arb(1e-12)), (g2, csv_g2)
    def holds(r):
        r = fq(r); s = arb((g2.sqrt() * r).upper()); k = kz(s)
        return k is not None and (Z + ad * arb(k.upper()) * g2 * r).upper() < 1
    r_u = contraction_radius(holds, Fraction(o["r"]), Fraction(1, 10 ** 9), 70); r_u = fq(r_u)
    ct = ad * arb(kz(arb((g2.sqrt() * r_u).upper())).upper()) * g2
    out = dict(proof="d100", norm="star", rho="1/25", J=90, M=33, J0=90, lam=o["lam"], e="1/98", Z=o["Z"], C_at_ru=up_f(ct), r=o["r"], r_unique=dn_f(r_u), C_at_r=up_f(ad * arb(o["KZ2"]) * g2),
               source="data/far_weighted_join.csv (and data/far_weighted_cert.csv through far_weighted_block_join.quadratic)", center_sha256=o["center_sha"], rounded="Z, a_dag moved up one double; K Z2~ at the larger ball in balls")
    if verbose: print(f"D 100 (star, rho 1/25, J 90, M 33, J0 90, lambda {o['lam']:.6f}): Z {o['Z']:.6f}, C(r) {out['C_at_r']:.4e}, C(r_u) {out['C_at_ru']:.4e}, r {o['r']:.4e}, unique in r_u = {out['r_unique']:.4e}")
    return out


BOX5 = dict(json_sha256="98547caf323175585ebfd887019f77a3746bad4a9062fbd1f72bbde0498a0922", Z="0.9626", C="9.01e+09", R="1.13e-14", radius="6.03e-13", code_commit="127a62bd8")


def unique_box5(verbose=True, path=None):
    """box 5 of nk_box.py (l1 at rho 41/1024, with omega): Z, C, R, r as printed in data/nk_box5.json (nearest at the last digit, so moved outward by half a digit), the file anchored by BOX5
    (its sha256 and the printed numbers). nk_point.curvature(r, ...) at 127a62bd8 = min over x in [0.02, 2.5] of 4 sup(x)/(x - r)^2, sup free of r: C(r') = C(r) ((x - r)/(x - r'))^2
    <= C(r) ((0.02 - r)/(0.02 - r'))^2, where r goes in rounded down (the factor falls as r rises) and r' up"""
    path = path or BOX5_JSON; rec = json.load(open(path))
    if sha(path) != BOX5["json_sha256"]: raise Refused("data/nk_box5.json is not box 5's record (sha256 differs)")
    for k in ("Z", "C", "R", "radius"):
        if rec[k] != BOX5[k]: raise Refused(f"data/nk_box5.json has {k} {rec[k]}, box 5's is {BOX5[k]}")
    Z = dec_up(rec["Z"]); C = dec_up(rec["C"]); r = dec_up(rec["radius"]); r_dn = dec_up(rec["radius"], down=MUT[0] != "rup"); R = dec_up(rec["R"]); x0 = Fraction(2, 100)
    gr = lambda rp: ((x0 - r_dn) / (x0 - rp)) ** 2
    lo = contraction_radius(lambda rp: Z + C * gr(rp) * rp < 1, r, Fraction(1, 10 ** 9))
    out = dict(proof="box5", norm="l1", rho="41/1024", e_box=[rec["box"][0], rec["box"][1]], Z=float(Z), C_at_ru=float(C * gr(lo)), C=float(C), r=float(r), r_unique=float(lo) * (1 - 1e-15), R=float(R),
               source="data/nk_box5.json", rounded="Z, C, r, R moved up by half a unit of their last printed digit; C(r') by the factor ((0.02 - r)/(0.02 - r'))^2 with r moved down", record_code=rec["code"], Delta=rec["Delta"], w=rec["w"])
    assert Fraction(out["r_unique"]) < lo
    if verbose: print(f"box 5 (l1, rho 41/1024): printed Z {rec['Z']}, C {rec['C']}, r {rec['radius']}; used Z {float(Z):.5f}, C {float(C):.4e}; unique in r_u = {out['r_unique']:.4e}")
    return out


OLD_POLY5 = "c67f8449103ae89874085e85fbcb6d9bf8eba11d87156953b1b1bf14ee7cdf04"
OLD_POLY4 = "040c4cc2bfd4066f6134a8cc559d5d53029af0da3a5d7456e20d3340520c4e25"


def old_proof(name):
    """the registry: what each old proof is, its center's hash and where its constants are"""
    if name == "box5":
        u = unique_box5(False); u.update(center_sha256=OLD_POLY5, box=["1/198", "1/173"], K=10); return u
    if name == "d100":
        u = unique_d100(False); return u
    raise Refused(f"no old proof named {name}")


# ---------------------------------------------------------------------------------------------------------------- the ends
def refuse_unless_belongs(label, new, old, dec):
    """the new proof's declared norm against the old proof named: the old proof's own rho, J, M, J0 and lambda, and rho_new at least rho_old"""
    rho_o, rho_n = Fraction(old["rho"]), Fraction(new["rho"])
    if rho_n < rho_o: raise Refused(f"{label}: rho_new {rho_n} < rho_old {rho_o}: the new ball is not inside the old norm's ball")
    for k in ("J", "M", "J0"):
        if k in dec and k in old and dec[k] != old[k]: raise Refused(f"{label}: the spec declares {k} {dec[k]}, the proof {old['proof']} has {old[k]}")
    if "lam" in dec and abs(dec["lam"] - old["lam"]) > 1e-12: raise Refused(f"{label}: lambda {dec['lam']} is not the proof's {old['lam']}")
    if "rho" in dec and Fraction(dec["rho"]) != rho_o: raise Refused(f"{label}: rho {dec['rho']} is not the proof's {old['rho']}")
    if old["norm"] == "star" and new["J0"] != old["J0"]: raise Refused(f"{label}: J0 {new['J0']} of the new proof against J0 {old['J0']} of {old['proof']}: another norm")


def end_verdict(label, spec, new, old, e, rnew):
    """one end. spec: its dict; new: the new proof's dict (rho, J, M, J0, lam, r?); old: old_proof(name); e: Fraction. Refuses (Refused) what does not belong to the proof named"""
    rho_o, rho_n = Fraction(old["rho"]), Fraction(new["rho"])
    refuse_unless_belongs(label, new, old, spec.get("old_declared", {}))
    cs = spec["old_center"]
    if cs.get("sha256") is not None and cs["sha256"] != old["center_sha256"]: raise Refused(f"{label}: the center's sha256 {cs['sha256'][:16]} is not that of proof {old['proof']} ({old['center_sha256'][:16]})")
    if sha(os.path.expanduser(cs["path"])) != old["center_sha256"]: raise Refused(f"{label}: the file {cs['path']} is not the center of proof {old['proof']} (sha256 differs)")
    if old["proof"] == "box5" and (cs["kind"] != "nk_poly" or [Fraction(v) for v in cs["box"]] != [Fraction(v) for v in old["box"]]): raise Refused(f"{label}: box 5's center is nk_poly on {old['box']}")
    ca = load_center(spec["new_center"], e); cb = load_center(cs, e)
    if old["proof"] == "box5" and cb.info["w_coeff"] != old["w"]: raise Refused(f"{label}: the polynomial's omega coefficients are not those recorded in data/nk_box5.json")
    if new["J"] > ca.info["J"] or new["M"] > ca.info["M"]: raise Refused(f"{label}: the new center reaches J {ca.info['J']}, M {ca.info['M']}, short of its block J {new['J']}, M {new['M']}")
    ca = faults(ca, new)
    out = dict(label=label, e=str(e), old=old["proof"], why=None, **join_numbers(ca, cb, new, old, rnew))
    if not out["ok"]: out["why"] = f"dist {out['dist']:.3e} + kappa {out['kappa']:.4f} r_new {out['r_new']:.3e} = {out['need']:.3e} > r_unique {out['r_unique']:.3e}"
    return out


def join_numbers(ca, cb, new, old, rn):
    """the numbers of one end from two centers at one e: the distance in the old norm, kappa new -> old, the verdict. ca: the new center, cb: the old proof's"""
    rho_o = Fraction(old["rho"]); rn = Fraction(rn); extra = {}
    star = old["norm"] == "star" and MUT[0] != "norms"
    if star:
        d, blk, rest = dist_star(ca, cb, rho_o, old["J"], old["M"], old["J0"], old["lam"]); extra.update(dist_block=up_f(blk), dist_rest=up_f(rest))
        kap = kappa_star(dict(J=new["J"], M=new["M"], lam=new["lam"]), dict(J=old["J"], M=old["M"], lam=old["lam"]))
    else:
        d = dist_l1(ca, cb, rho_o)
        kap = fj.kappa_l1(dict(J=new["J"], M=new["M"], lam=new["lam"], J0=new["J0"])) if old["norm"] == "l1" else kappa_star(dict(J=new["J"], M=new["M"], lam=new["lam"]), dict(J=old["J"], M=old["M"], lam=old["lam"]))
    r_u = Fraction(old["r_unique"]) if MUT[0] != "unique" else Fraction(old["r"])
    return dict(decide(Fraction(up_f(d)), Fraction(kap), rn, r_u), **extra)


def decide(du, ku, rn, r_u):
    """the new ball {|x - xn| <= rn} lies in the old proof's ball of uniqueness {|x - xo| <= r_u}: du + ku rn <= r_u (du an upper bound of |xn - xo| in the old norm, ku of the conversion new -> old)"""
    need = du + ku * rn; rmax = (r_u - du) / ku
    return dict(dist=float(du), kappa=float(ku), r_new=float(rn), need=float(need), r_unique=float(r_u), r_new_max=float(rmax) if rmax > 0 else 0.0, ok=bool(need <= r_u))


def faults(ca, new):
    """the planted faults of --mutate: omega of the new center moved by 1e-11; its coefficients read as stored at the new proof's rho (a conv.py file is at its own)"""
    if MUT[0] == "shift": ca = shifted(ca, 1e-11)
    if MUT[0] == "rho": ca = Center(ca.Y, ca.omega, fq(Fraction(new["rho"])), ca.info)
    return ca


def shifted(c, dw):
    """omega moved by dw (a planted fault)"""
    return Center(c.Y, c.omega + arb(dw), c.rho_c, c.info)


def new_from_record(spec, rnew):
    """the new proof of the box record the spec names: rho (the polynomial's), J, M, J0, lambda and r_new are the record's. A declaration in the spec or on the command line that differs is refused"""
    if "record" not in spec.get("new", {}): raise Refused("the spec names no box record (new.record): the block, lambda, r_new and the center file are the box proof's, not the caller's")
    try: rec = fr.load(os.path.expanduser(spec["new"]["record"]))
    except fr.Refused as err: raise Refused(f"the box record: {err}")
    new = dict(rho=rec["rho_l1"], J=rec["J"], M=rec["M"], J0=rec["J0"], lam=rec["lam"], r=repr(rec["r"]))
    for k, v in spec["new"].items():
        if k != "record" and str(v) != str(new[k]) and not (k in ("lam", "r") and abs(float(v) - float(new[k])) <= 1e-12 * abs(float(new[k]))): raise Refused(f"the spec declares {k} {v}, the box record has {new[k]}")
    if rnew is not None and float(rnew) != rec["r"]: raise Refused(f"--rnew {float(rnew):.6e} is not the box record's r {rec['r']:.6e}")
    return rec, new


def belongs_to_record(label, spec, rec):
    """the end's new center is the box's own: its file is the record's center file, or the centre of one of the nodes the plan names; its e lies in the record's e-box"""
    cs = spec["new_center"]; h = sha(os.path.expanduser(cs["path"]))
    if h != rec["poly_sha256"] and h not in rec["node_centers"].values(): raise Refused(f"{label}: the new center {os.path.basename(cs['path'])} (sha256 {h[:16]}) is not the box record's polynomial ({rec['poly_sha256'][:16]}) or a node's center")
    a, b = (Fraction(v) for v in rec["e_box"])
    if not a <= Fraction(spec["e"]) <= b: raise Refused(f"{label}: e {spec['e']} is outside the record's e-box [{rec['e_box'][0]}, {rec['e_box'][1]}]")
    if cs.get("kind") in ("nk_poly", "conv_cheb") and [Fraction(v) for v in cs["box"]] != [a, b]: raise Refused(f"{label}: the new center's box {cs['box']} is not the record's e-box {rec['e_box']}")


def ends(spec_path, rnew, out=None):
    spec = json.load(open(os.path.expanduser(spec_path))); rec, new = new_from_record(spec, rnew)
    if MUT[0] == "J0": new["J0"] = 45
    ok = True; rows = []
    for e in spec["ends"]:
        try:
            belongs_to_record(e["label"], e, rec)
            t = end_verdict(e["label"], e, new, old_proof(e["old"]), Fraction(e["e"]), Fraction(rec["r"]))
        except Refused as err:
            say(False, f"{e['label']}: REFUSED: {err}"); ok = False; continue
        rows.append(t)
        say(t["ok"], f"{t['label']} (old proof {t['old']}): dist {t['dist']:.4e}, kappa {t['kappa']:.4f}, r_new {t['r_new']:.3e}: need {t['need']:.4e} <= unique radius {t['r_unique']:.4e}; the join holds for r_new up to {t['r_new_max']:.4e}" + ("" if t["ok"] else f" -- {t['why']}"))
        ok &= t["ok"]
    if out:
        import flint
        hashes = {k: sha(os.path.expanduser(v["path"])) for k, v in [(f"{e['label']} {w}", e[w]) for e in spec["ends"] for w in ("new_center", "old_center")]}
        json.dump(dict(ends=rows, ok=bool(ok), mutate=MUT[0], sha256=hashes, code=sha(__file__), python_flint=flint.__version__, flint=getattr(flint, "__FLINT_VERSION__", "?"), spec=spec), open(out, "w"), indent=1, default=float); print("wrote", out)
    print("exit", 0 if ok else 1)
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------- mkcheb
def mkcheb(out, box, Kc, files):
    """Chebyshev coefficients of the conv states at the nodes cos((2 i + 1) pi / 2N) (s descending in i), the files given ascending in e as far_box_close.bar_vectors takes them; first Kc coefficients"""
    a, b = (Fraction(v) for v in box.split(",")); N = len(files); zs = [np.load(f) for f in files]
    for z in zs: assert (int(z["M"]), int(z["J"]), float(z["rho"])) == (int(zs[0]["M"]), int(zs[0]["J"]), float(zs[0]["rho"])), "the states differ in M, J or rho"
    X = [z["x"] for z in zs][::-1]; T = np.polynomial.chebyshev.chebvander(np.cos(np.pi * (2 * np.arange(N) + 1) / (2 * N)), N - 1)
    C = np.array([2.0 / N * sum(T[i, k] * X[i] for i in range(N)) for k in range(Kc)]); C[0] /= 2
    np.savez(out, C=C, M=zs[0]["M"], J=zs[0]["J"], rho=zs[0]["rho"], box=np.array([str(a), str(b)])); print(f"wrote {out}: {Kc} terms of {N} nodes, box [{a}, {b}]")
    return 0


# ---------------------------------------------------------------------------------------------------------------- checks
def planted_center(rng, J, M, rho_c, scale=1e-3):
    Y = {}
    for p in range(J + 1):
        for mu in range(1, M + 1, 2):
            a, b = arb(float(rng.normal() * scale * 0.5 ** p)), arb(float(rng.normal() * scale * 0.5 ** p)); Y[p, mu] = acb(a, b); Y[p, -mu] = acb(a, -b)
    return Center(Y, arb(3.6 + 0.01 * float(rng.normal())), arb(rho_c), dict(J=J, M=M))


class mutated:
    """run a block with one mutation on, and put the caller's back"""
    def __init__(s, name): s.name = name
    def __enter__(s): s.old, MUT[0] = MUT[0], s.name
    def __exit__(s, *a): MUT[0] = s.old


def restore(c, rho_new, rho_old_c):
    """the same center stored at another scale: Y_(p,mu) rho_old_c^p -> Y_(p,mu) rho_new^p"""
    q = fq(rho_new) / c.rho_c
    return Center({k: v * q ** k[0] for k, v in c.Y.items()}, c.omega, fq(rho_new), c.info)


def planted_ends():
    """planted ends: (name, must the join hold, the verdict or the refusal). Each mutation of --mutate flips one of them"""
    rng = np.random.default_rng(11); res = []; rho_n = Fraction(41, 1024)
    old = dict(proof="planted", norm="star", rho="1/25", J=4, M=5, J0=8, lam=0.8, r=1e-9, r_unique=1e-8)
    new = dict(rho="41/1024", J=4, M=3, J0=8, lam=0.8)
    cb = planted_center(rng, 9, 9, 0.05)

    def run(name, want, ca, cb_, nw=new, od=old, rn=Fraction(1, 10 ** 11)):
        nw = dict(nw)
        if MUT[0] == "J0": nw["J0"] = 45
        try:
            refuse_unless_belongs(name, nw, od, {}); r = join_numbers(faults(ca, nw), cb_, nw, od, rn)
        except Refused as err: res.append((name, want, f"refused: {err}", False)); return
        res.append((name, want, f"dist {r['dist']:.3e}, need {r['need']:.3e} against {r['r_unique']:.3e}", r["ok"]))
    run("same center, stored at another rho", True, restore(cb, rho_n, 0.05), cb, od=dict(old, r_unique=1e-12), rn=Fraction(1, 10 ** 13))
    c2 = Center(dict(cb.Y), cb.omega + arb(3e-9), cb.rho_c, cb.info); run("omega 3e-9 away (inside the ball)", True, c2, cb)
    c3 = Center(dict(cb.Y), cb.omega + arb(3e-8), cb.rho_c, cb.info); run("omega 3e-8 away (outside the ball)", False, c3, cb)
    cut = Center({k: v for k, v in cb.Y.items() if k[0] <= 5}, cb.omega, cb.rho_c, dict(J=5, M=9)); run("the new center has no coefficient beyond p 5, the old one does", False, cut, cb)
    # the l1 sum of a difference spread over the old block is much larger than its star norm
    od = dict(old, J=9, M=19, J0=90, lam=0.8, r_unique=0.0); nw = dict(new, J=9, M=19, J0=90)
    Y = {}; Y2 = {}
    for p in range(10):
        for mu in range(1, 20, 2): Y[p, mu] = acb(arb(1e-3), arb(0)); Y[p, -mu] = Y[p, mu]; Y2[p, mu] = acb(arb(1e-3) + arb(2e-13), arb(0)); Y2[p, -mu] = Y2[p, mu]
    ca = Center(Y2, arb(3.6), fq(Fraction(1, 25)), dict(J=9, M=19)); cb2 = Center(Y, arb(3.6), fq(Fraction(1, 25)), dict(J=9, M=19))
    with mutated(None): dl = float(dist_l1(ca, cb2, Fraction(1, 25))); ds = float(dist_star(ca, cb2, Fraction(1, 25), 9, 19, 90, 0.8)[0])
    od["r_unique"] = 3 * ds; od["r"] = 3 * ds / 10
    print(f"     (planted spread difference: l1 {dl:.3e}, star {ds:.3e}, unique radius {od['r_unique']:.3e})")
    run("a difference spread over the block: star norm inside, l1 sum outside", True, ca, cb2, nw=nw, od=od, rn=Fraction(0))
    od2 = dict(old, r=1e-9, r_unique=1e-8); c4 = Center(dict(cb.Y), cb.omega + arb(4e-9), cb.rho_c, cb.info)
    run("dist 4e-9 between the old radius 1e-9 and the unique radius 1e-8", True, c4, cb, od=od2, rn=Fraction(1, 10 ** 9))
    return res


def check():
    rng = np.random.default_rng(7)
    ca = planted_center(rng, 6, 9, 0.05); cb = Center(dict(ca.Y), ca.omega, ca.rho_c, ca.info)
    rho = Fraction(41, 1024); rc = Fraction(1, 20)
    A, w = ca.at(rho); q = float(rho) / 0.05
    err = max(abs(complex(A[k]) - complex(ca.Y[k]) * q ** k[0]) for k in A)
    say(err < 1e-12 * max(abs(complex(v)) for v in A.values()), f"conversion rho_c 0.05 -> 41/1024 against numpy ((rho/rho_c)^p): largest difference {err:.1e}")
    big = 2e-3
    for k in list(cb.Y): cb.Y[k] = cb.Y[k] + acb(arb(1e-6) if k[0] % 2 else arb(0), 0)
    cb.Y[9, 1] = acb(arb(big), arb(0)); cb.Y[9, -1] = acb(arb(big), arb(0)); cb.omega = ca.omega + arb(3e-7)
    Br, _ = cb.at(rho)
    d = dist_l1(ca, cb, rho); ref = sum(abs(complex(A.get(k, 0)) - complex(Br[k])) for k in set(A) | set(Br)) + 3e-7
    say(abs(float(d) - ref) < 1e-9 * ref, f"l1 distance of two planted centers (one has a coefficient at p 9, beyond the other's support): {float(d):.6e}, numpy {ref:.6e}")
    J0, J, M, lam = 8, 4, 5, 0.7
    d3, blk, rest = dist_star(ca, cb, rho, J, M, J0, lam)
    sb = (3e-7) ** 2; sf = 0.0
    for k in set(A) | set(Br):
        z = abs(complex(A.get(k, 0)) - complex(Br.get(k, 0))) ** 2 * (1 + (k[0] + abs(k[1])) / J0) ** 4
        if k[0] <= J and abs(k[1]) <= M: sb += z
        else: sf += z
    rf = max(math.sqrt(sb), lam * math.sqrt(sf)); say(abs(float(d3) - rf) < 1e-9 * rf, f"star distance (J {J}, M {M}, J0 {J0}, lambda {lam}): {float(d3):.6e}, numpy {rf:.6e}")
    with mutated("tail"): dt = dist_l1(ca, cb, rho)
    say(float(dt) < 0.9 * float(d), f"the coefficients beyond the smaller support are in the distance: with them {float(d):.4e}, without {float(dt):.4e} (must be smaller)")
    back = Center(dict(ca.at(rho)[0]), ca.omega, fq(rho), {}); Y2, _ = back.at(rc); e2 = max(abs(complex(Y2[k]) - complex(ca.Y[k])) for k in Y2)
    say(e2 < 1e-13, f"round trip rho_c -> 41/1024 -> rho_c: largest difference {e2:.1e}")
    u5 = unique_box5(False); rec = json.load(open(os.path.join(HERE, "data", "nk_box5.json"))); naive = (1 - float(rec["Z"])) / float(rec["C"])
    say(0.99 * naive < u5["r_unique"] < naive and u5["r_unique"] > u5["r"], f"box 5 uniqueness radius {u5['r_unique']:.4e}: below (1 - Z)/C of the printed values {naive:.4e}, above Lemma 2's r {u5['r']:.3e}")
    r_dn = dec_up(rec["radius"], down=True); x0 = Fraction(2, 100); Zu, Cu = dec_up(rec["Z"]), dec_up(rec["C"]); ruf = Fraction(u5["r_unique"])
    say(Zu + Cu * ((x0 - r_dn) / (x0 - ruf)) ** 2 * ruf < 1, "box 5: the uniqueness radius satisfies the contraction test with the printed r rounded down in the factor (it rises as r falls)")
    import tempfile as _tf
    td = _tf.mkdtemp()
    def tamper(src, name, fn):
        out = os.path.join(td, name); open(out, "w").write(fn(open(src).read())); return out
    def refuses(name, fn):
        try: fn(); got = False
        except Refused as err: got = True; print("     ", str(err)[:110])
        say(got, f"refused: {name}")
    refuses("a join CSV that names c90_73 and its hash", lambda: old_d100(path=tamper(JOIN_CSV, "j1.csv", lambda s: s.replace(D100["center_sha256"], sha(os.path.join(os.path.expanduser("~/Source/out-farblock"), "c90_73_90_100.npz")) if os.path.exists(os.path.join(os.path.expanduser("~/Source/out-farblock"), "c90_73_90_100.npz")) else "0" * 64))))
    refuses("a join CSV with another Z", lambda: old_d100(path=tamper(JOIN_CSV, "j2.csv", lambda s: s.replace(D100["Z"], "0.7634509889211625"))))
    refuses("a join CSV with another lambda", lambda: old_d100(path=tamper(JOIN_CSV, "j3.csv", lambda s: s.replace(D100["lam"], "0.7"))))
    refuses("a cert CSV whose D 100 rows differ", lambda: verify_cert_rows(tamper(CERT_CSV, "c1.csv", lambda s: s.replace("c90_73r_90_100.npz,90,2,0.0,M_s(Y;j=0),", "c90_73r_90_100.npz,90,2,0.0,M_s(Y;j=0),9", 1))))
    refuses("a box 5 record with box 4's Z and C", lambda: unique_box5(False, tamper(BOX5_JSON, "b1.json", lambda s: s.replace(BOX5["Z"], "0.8261").replace(BOX5["C"], "5.66e+09"))))
    k_, d_ = Fraction(3), Fraction(1, 100); ru = contraction_radius(lambda r: k_ * d_ + k_ * r < 1, Fraction(1, 1000), Fraction(10)); other = 2 / k_ + d_
    say(ru < other and ru > other / 3 and ru <= (1 - k_ * d_) / k_, f"toy F = x + 3 x^2/2: contraction radius {float(ru):.6f} <= (1 - Z)/C {float((1 - k_ * d_) / k_):.6f}, the other zero lies {float(other):.6f} from the center")
    s1 = decide(Fraction(1, 10), Fraction(3, 2), Fraction(1, 5), Fraction(2, 5)); s2 = decide(Fraction(11, 100), Fraction(3, 2), Fraction(1, 5), Fraction(2, 5))
    say(s1["ok"] and not s2["ok"], "dist + kappa r <= r_u: equality passes, one hundredth more fails")
    kk = kappa_star(dict(J=90, M=29, lam=0.8), dict(J=90, M=33, lam=0.799969)); say(abs(kk - 1.6008) < 5e-4, f"kappa new (M 29, 0.8) -> old (M 33, 0.799969): {kk:.4f} (A_far_box.md 5.6: 1.6008)")
    kl = fj.kappa_l1(dict(J=90, M=29, lam=0.8, J0=90)); say(abs(kl - 59.154) < 5e-3, f"kappa new -> l1: {kl:.3f} (A_far_box.md 5.6: 59.154)")
    od = dict(proof="planted", norm="star", rho="1/25", J=90, M=33, J0=90, lam=0.8, r=1e-9, r_unique=1e-8, center_sha256="0" * 64); nw = dict(rho="41/1024", J=90, M=29, J0=90, lam=0.8)
    for name, nw_, dec in (("rho_new 1/25 against an old 41/1024", dict(nw, rho="1/25"), {"rho": "1/25"}), ("J0 45 against 90", dict(nw, J0=45), {}), ("old M declared 29", nw, {"M": 29}), ("old J declared 80", nw, {"J": 80}),
                           ("old lambda declared 0.7", nw, {"lam": 0.7}), ("old rho declared 1/30", nw, {"rho": "1/30"})):
        o2 = dict(od, rho="41/1024") if name.startswith("rho_new") else od
        try: refuse_unless_belongs(name, nw_, o2, dec); got = False
        except Refused: got = True
        say(got, f"refused: {name}")
    try: refuse_unless_belongs("same", nw, od, {"M": 33, "J": 90, "J0": 90, "lam": 0.8, "rho": "1/25"}); got = True
    except Refused: got = False
    say(got, "the declared fields of the proof itself are accepted")
    import tempfile
    with tempfile.NamedTemporaryFile(suffix=".npz") as f:
        f.write(b"not the center"); f.flush()
        try: end_verdict("sha", dict(old_center=dict(path=f.name, kind="conv"), new_center=dict(path=f.name, kind="conv")), nw, od, Fraction(1, 98), Fraction(1, 10 ** 15)); got = False
        except Refused: got = True
    say(got, "refused: an old center whose sha256 is not the proof's")
    for name, want, what, got in planted_ends(): say(got == want, f"planted end '{name}': join {'holds' if got else 'does not hold'} ({what}); expected {'to hold' if want else 'not to hold'}")
    print("exit", 1 if FAILS else 0)
    return 1 if FAILS else 0


def unique_cmd(out):
    u = [unique_box5(), unique_d100()]
    if out:
        json.dump(u, open(out, "w"), indent=1); print("wrote", out)
    return 0


def dist_cmd(sa, sb, norm, rho, e, J, M, J0, lam):
    a = json.load(open(sa)); b = json.load(open(sb)); ca = load_center(a, e); cb = load_center(b, e)
    d = dist_l1(ca, cb, rho) if norm == "l1" else dist_star(ca, cb, rho, J, M, J0, lam)[0]
    print(f"distance in the {norm} norm at rho {rho}: {float(arb(d).upper()):.6e}  (ball {arb(d).str(8)})")
    return 0


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cmd"); ap.add_argument("args", nargs="*"); ap.add_argument("--out"); ap.add_argument("--rnew"); ap.add_argument("--mutate")
    ap.add_argument("--norm", default="l1"); ap.add_argument("--rho", default="41/1024"); ap.add_argument("--e"); ap.add_argument("--J", type=int, default=90); ap.add_argument("--M", type=int, default=33)
    ap.add_argument("--J0", type=int, default=90); ap.add_argument("--lam", type=float, default=0.8); ap.add_argument("--box"); ap.add_argument("--Kc", type=int, default=6)
    a = ap.parse_intermixed_args(); MUT[0] = a.mutate
    if a.mutate not in (None, "shift", "rho", "tail", "J0", "norms", "unique", "nocertsha", "rup"): print("unknown mutation", a.mutate); return 2
    try:
        if a.cmd == "check": return check()
        if a.cmd == "unique": return unique_cmd(a.out)
        if a.cmd == "ends": return ends(a.args[0], Fraction(a.rnew) if a.rnew else None, a.out)
        if a.cmd == "mkcheb": return mkcheb(a.out or a.args[0], a.box, a.Kc, a.args[1:] if a.out else a.args[1:])
        if a.cmd == "dist": return dist_cmd(a.args[0], a.args[1], a.norm, Fraction(a.rho), Fraction(a.e) if a.e else None, a.J, a.M, a.J0, a.lam)
    except Refused as err:
        print("FAIL REFUSED:", err); return 1
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main())
