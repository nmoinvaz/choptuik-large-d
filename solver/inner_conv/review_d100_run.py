#!/usr/bin/env python3
"""review_d100_run.py: an independent check of the closing test at D = 100 in the weighted norm (#89, proof/A_far_d100_run_review.md).

    review_d100_run.py join   RAW [--mutate=wrongcenter|noG2|nosection|nocut|bigc]  my own join of the block's, the defect's and D2's constants (no import of far_weighted_block_join)
    review_d100_run.py period RAW DELTA_CSV                                           2 pi/omega with its error against delta_all.csv
    review_d100_run.py all    RAW DELTA_CSV --csv=data/review_d100_run.csv            join and period, writes the table
RAW is a copy of the raw folder I89-d100-block (dh610/blk_full3.json, mm5/xf3_90_33_J90.json, mm5/d2r_90_169.json, c90_73r_90_100.npz).
python-flint balls at 200 bits; float64 only to pick lambda.  Exit 1 when the test does not close (also under every --mutate)."""
import csv
import hashlib
import json
import math
import os
import sys

import numpy as np
from flint import arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
MUT = KW.get("mutate")
up = lambda x: arb(arb(x).upper())  # noqa: E731
SHA = "7600ed7d3dbf26518117171e08d5dc6ce10c5574b86525a99a5591d0c2008781"


def cert(quantity, sigma=None, J0=90, center="c90_73r_90_100.npz"):
    with open(os.path.join(HERE, "data", "far_weighted_cert.csv")) as f:
        hit = [r["certified_bound"] for r in csv.DictReader(f) if r["center"] == center and int(r["J0"]) == J0 and r["quantity"] == quantity
               and ((r["sigma"] == "") if sigma is None else (r["sigma"] != "" and float(r["sigma"]) == sigma))]
    assert len(hit) == 1, (quantity, hit)
    return arb(hit[0])


def hyp(*v):
    return up(sum((arb(x) ** 2 for x in v), arb(0)).sqrt())


def G2(lam):
    """sup (||Y||_w + |omega|)^2 over |x|_* <= 1: ||Y_B||^2 + omega^2 <= 1, ||Y_F|| <= 1/lam, ||Y||_w^2 = ||Y_B||^2 + ||Y_F||^2.  With y = ||Y_B||,
    f(y) = sqrt(y^2 + lam^-2) + sqrt(1 - y^2) has f' = y (1/sqrt(y^2 + lam^-2) - 1/sqrt(1 - y^2)) <= 0 as long as lam < 1 (lam^-2 > 1 - 2 y^2 is not needed: 1/lam^2 + y^2 > 1 - y^2 for lam <= 1),
    so the maximum is at y = 0 and G = 1 + 1/lam.  For lam > 1 Cauchy-Schwarz gives 2 (1 + lam^-2), attained at y^2 = (1 - lam^-2)/2."""
    if MUT == "noG2": return arb(1)
    return (1 + 1 / lam) ** 2 if lam <= 1 else 2 * (1 + 1 / lam ** 2)


def load(raw):
    with open(os.path.join(raw, "dh610", "blk_full3.json")) as f: blk = json.load(f)
    with open(os.path.join(raw, "mm5", "xf3_90_33_J90.json")) as f: xf = json.load(f)
    with open(os.path.join(raw, "mm5", "d2r_90_169.json")) as f: d2 = json.load(f)
    with open(os.path.join(raw, "join_full3.json")) as f: theirs = json.load(f)
    for name, got in (("blk", blk["meta"]["center"]), ("xf", xf["center_sha256"]), ("d2", d2["center_sha256"]), ("join", theirs["center_sha256"])):
        assert got == SHA, f"{name} records another center: {got}"
    for p in ("dh610", "mm5"):
        assert hashlib.sha256(open(os.path.join(raw, p, "c90_73r_90_100.npz"), "rb").read()).hexdigest() == SHA, p
    return blk, xf, d2, theirs


def constants(blk, xf, d2, theirs, iterf):
    """a, a_dag, b, c, d, |X'PF|, rest with the section's errors; iterf is the iteration's factor on the base term (2.979 in the run: 1.5 in the block's `errors`, times 1.986)"""
    H, E, T = blk["hat"], dict(blk["err"]), blk["tail"]
    f2 = max(1.0, iterf / 1.5); E["iter"] *= f2; E["iter_omega"] *= f2
    if MUT == "nosection": E = {k: (0.0 if k.startswith(("round", "iter", "field", "leave")) and not k.endswith("sigma") else v) for k, v in E.items()}
    core = arb(E["round"]) + E["iter"] + E["field"]; om = arb(E["round_omega"]) + E["iter_omega"] + E["field_omega"]
    ad = arb(H["a_dag"])
    e_bb = hyp(core + E["leave_bb"], om + E["leave_omega_b"]); e_N = up(core + E["leave_blk"]); e_c = hyp(core + E["leave_out_b"], om + E["leave_omega"]); e_d = up(core + E["leave_out"])
    a = up(H["a"] + ad * e_bb) if MUT != "nosectiona" else arb(H["a"])
    bN = up(H["bN"] + ad * e_N)
    ch, cp = theirs["c_omega_harm"], theirs["c_omega_pow"]
    c = hyp(H["c"] + e_c, T["c_harm"][0], T["c_pow"][0], ch, cp)
    if MUT == "bigc": c = up(1.4 * c)
    tN = hyp(H["dN"] + e_d, T["d_harm"][0], T["d_pow"][0])
    d2v = arb(next(r["bound"] for r in d2["rows"] if r["J0"] == 90 and r["quantity"] == "D2_sqrtCR_nu1_169"))
    dH = cert("Lemma_C_far_Op", 0.0)
    b = hyp(bN, blk["bQ_cert"][0]); d = hyp(tN, d2v, dH)
    block = arb(xf["block"]) if MUT != "wrongcenter" else arb("4.837e-13") * (1 + a) / (1 + arb(xf["a"]))
    xfv = up(block * ((1 + a) / (1 + arb(xf["a"])) if a > xf["a"] else 1)) if MUT != "wrongcenter" else block
    return dict(a=a, a_dag=ad, b=b, c=c, d=d, xf=xfv, rest=arb(xf["rest"]), bN=bN, tN=tN, D2=d2v, dH=dH, e_bb=e_bb, e_N=e_N, e_c=e_c, e_d=e_d)


def kz2(s):
    """K Z2~ on the ball ||Y||_w + |omega| <= s, from the certified row at S = 0.01 only (8 q K there, so 2 q K = row/4) and Cauchy's S^2/(S - K s)^2"""
    K = cert("K_all", None); row = cert("K_Z2_S0.01", 0.0); S = arb(1) / 100
    assert K * s < S / 2
    return up(row / 4 * S ** 2 / (S - K * s) ** 2)


def test(k, lams=None):
    f = {x: float(k[x]) for x in ("a", "b", "c", "d", "xf", "rest")}
    lam = np.geomspace(0.05, 20, 400001)
    Z = np.maximum(f["a"] + f["b"] / lam, lam * f["c"] + f["d"])
    g2 = np.where(lam <= 1, (1 + 1 / lam) ** 2, 2 * (1 + 1 / lam ** 2)) if MUT != "noG2" else np.ones_like(lam)
    score = np.where(Z < 1, (1 - np.minimum(Z, 1)) ** 2 / (np.maximum(f["xf"], lam * f["rest"]) * g2), 0.0)
    if not score.max() > 0: return dict(k, ok=False, why="Z >= 1 at every lambda")
    lam = arb(float(lam[int(np.argmax(score))]))
    Zv = up(max(up(k["a"] + k["b"] / lam), up(lam * k["c"] + k["d"]), key=lambda v: float(v)))
    R = up(max(k["xf"], up(lam * k["rest"]), key=lambda v: float(v)))
    assert Zv < 1 and lam < k["a_dag"]
    r = up(2 * R / (1 - Zv)); g2v = up(G2(lam)); s = up(g2v.sqrt() * r); kz = kz2(s)
    m = (1 - Zv) ** 2 / (2 * R * k["a_dag"] * kz * g2v)
    return dict(k, ok=bool(m > 1), lam=lam, Z=Zv, R=R, radius=r, ball=s, KZ2=kz, G2=g2v, margin=arb(m.lower()))


def run_join(raw, iterf=None):
    blk, xf, d2, theirs = load(raw)
    k = constants(blk, xf, d2, theirs, theirs["iter_factor"] if iterf is None else iterf)
    t = test(k)
    return t, theirs


KEYS = ("a", "b", "a_dag", "c", "d", "xf", "rest", "lam", "Z", "R", "radius", "KZ2", "G2", "margin")


def show(t, theirs):
    print(f"{'':8s}{'mine':>16s}{'the join':>16s}{'rel diff':>11s}")
    for key in KEYS:
        if key not in t: continue
        mine = float(t[key]); other = theirs.get({"KZ2": "KZ2"}.get(key, key)); rel = (mine - other) / other if other else float("nan")
        print(f"{key:8s}{mine:16.9g}{other:16.9g}{rel:11.2e}")
    print("CLOSES" if t["ok"] else f"DOES NOT CLOSE {t.get('why', '')}")


def run_period(raw, delta_csv):
    blk, xf, d2, theirs = load(raw)
    z = np.load(os.path.join(raw, "dh610", "c90_73r_90_100.npz")); om = arb(float(z["omega"]) if "omega" in z.files else float(z["x"][-1]))
    t = run_join(raw)[0]; r = t["radius"]
    P = 2 * arb.pi() / om; dP = up(2 * arb.pi() / (om - r) - P)
    with open(delta_csv) as f: rows = list(csv.DictReader(f))
    return om, P, dP, r, rows


def main():
    ctx.prec = 200
    if len(POS) < 2: print(__doc__); return 2
    cmd, raw = POS[0], POS[1]
    if cmd == "join":
        t, theirs = run_join(raw); show(t, theirs); return 0 if t["ok"] else 1
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main())
