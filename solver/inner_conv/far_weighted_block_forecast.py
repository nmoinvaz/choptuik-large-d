#!/usr/bin/env python3
"""far_weighted_block_forecast.py: the strip-limited terms of the full case (M 33, J 90) from the enclosure of the c90 centre, no run of the section (#89).
    far_weighted_block_forecast.py F90.pkl --J0=90 --adag=8.90e7 --csv=data/far_weighted_block_forecast.csv
Prints, for J0, the Op1 (Young, l1_w) and Lemma C near Op at each certified strip, then the terms that depend on M2 and Lm."""
import csv
import sys

import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
sys.argv = sys.argv[:1]
import far_weighted_block as fb  # noqa: E402

SIG = (0.05, 0.1, 0.15, 0.19)


def timing(files, J, M2, Lm, N1, M, threads_ratio=1.0):
    """times of the steps of three runs of `far_weighted_block.py bounds` (one JSON each) fitted by the cost laws of the note (section 5) and put at the full size:
    section ~ cols N1 len(o)^2; a ~ n^3; bN ~ n^2 cols; a_dag, c, dN ~ n^3 / rows cols^2 (Gram of the smaller side)"""
    import json
    rows = []
    for fn in files:
        o = json.load(open(fn)); n = o["n"]; C = o["nc"]; R = o["rows"]; Lo = o["Lm"] + 1; N1_ = R // Lo - 1; t = o["time"]; rows.append((n, C, R, Lo, N1_, t, o["rss_mb"]))
    full_n = (J + 1) * (M + 1) + 1; full_C = (J + 2) * ((M2 + 1) // 2) + 1; full_Lo = Lm + 1; units = lambda C, N1_, Lo: C * N1_ * Lo ** 2
    beta = np.mean([r[5]["section"] / units(r[1], r[4], r[3]) for r in rows]); print("section s per cols*N1*len(o)^2:", [f"{r[5]['section'] / units(r[1], r[4], r[3]):.3g}" for r in rows])
    cost = dict(a=lambda n, C, R: n ** 3, bN=lambda n, C, R: n ** 2 * 2 * C, a_dag=lambda n, C, R: n ** 3, c=lambda n, C, R: (2 * n) ** 2 * R, dN=lambda n, C, R: min(2 * C, R) ** 2 * max(2 * C, R))
    out = dict(section=beta * units(full_C, N1, full_Lo) / threads_ratio)
    for k, f in cost.items():
        b = np.mean([r[5][k] / f(r[0], r[1], r[2]) for r in rows]); out[k] = b * f(full_n, full_C, (N1 + 1) * full_Lo) / threads_ratio
    print(f"full case n {full_n} cols {full_C} rows {(N1 + 1) * full_Lo}: predicted seconds on the machine of the runs (4 threads):", {k: round(v) for k, v in out.items()})
    V = (N1 + 1) * full_Lo * full_C * 16 / 2 ** 30; dn = (min(2 * full_C, (N1 + 1) * full_Lo)) ** 2 * 8 * 4 / 2 ** 30
    print(f"memory: V {V:.1f} GiB, dense rows of d_N {(N1 + 1) * full_Lo * 2 * full_C * 16 / 2 ** 30:.1f} GiB, real embedding of the Gram of d_N (3 copies) {dn:.1f} GiB; peak RSS of the runs (MB) {[round(r[6]) for r in rows]}")


def main():
    if POS[0] == "timing":
        timing(POS[1:], int(KW.get("J", 90)), int(KW.get("M2", 160)), int(KW.get("Lm", 210)), int(KW.get("N1", 140)), int(KW.get("M", 33))); return 0
    J0 = int(KW.get("J0", 90)); adag = float(KW.get("adag", 8.9e7)); M = int(KW.get("M", 33)); res = fb._Unpickler(open(POS[0], "rb")).load(); fl = fb.load_fields(POS[0]); Y = fb.Young(fl, J0)
    op1 = {}; opc = {}
    for sg in SIG:
        o = Y.op1(Y.norms(sg, 1.0, True)); op1[sg] = None if o is None else o["op"]; v = fb.near_op(res, J0, sg); opc[sg] = None if v is None else float(v)
        print(f"sigma {sg}: Op1 {op1[sg]}, Lemma C near Op {opc[sg]}")
    best = lambda ops, k: min((o * np.exp(-sg * k), sg) for sg, o in ops.items() if o is not None)
    rows = []
    for M2 in (127, 140, 150, 160, 168, 175, 185):
        bq = adag * np.sqrt(2) * best(opc, M2 + 1 - M)[0]
        for Lm in (141, 160, 175, 190, 200, 210, 225):
            if Lm < M2 + 2: continue
            lb = best(op1, 2 * Lm + 2 - M2 - M)[0]; lo = best(op1, Lm + 1 - M2)[0]; th = np.sqrt(2) * best(opc, Lm + 1 - M2)[0]
            rows.append(dict(J0=J0, M=M, M2=M2, Lm=Lm, bQ=bq, adag_leave_blk=adag * lb, leave_out=lo, tail_harm=th))
    for r in rows: print({k: (f"{v:.3g}" if isinstance(v, float) else v) for k, v in r.items()})
    lemma_e(res, fl, Y, J0, adag, M, op1, opc, best)
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as fh: w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    return 0


def lemma_e(res, fl, Y, J0, adag, M, op1, opc, best):
    """Lemma E for the full case with the float64 constants of proof/A_far_d100.md (J0 90 column) and the losses of this note: Z and the defect it allows against the centre's certified defect"""
    import far_weighted_whole as fwh
    fl64 = dict(a=2.68e-7, bN=0.5447, c=0.0707, dN=0.3524, D2=0.1619, dH=0.6114); K, KZ2 = 89.958, float(KW.get("kz2", 6901)); y0 = fb.y0_cert(res, [J0])[J0]
    o0 = Y.op1(Y.norms(0.0, 1.0, False))["op"]; oE = Y.op1(Y.norms(0.0, 1.0, True))["op"]; print(f"Op1 {o0:.2f}, with the enclosure's remainder {oE:.2f}; certified Y0 {y0[0]:.3e} (array {y0[1]:.3e})")
    for M2, Lm, N1 in ((127, 141, 102), (160, 210, 102), (160, 210, 140), (168, 225, 140), (150, 200, 140)):
        k = (Lm + 1) + (N1 + 2); g = fb.gam(1) / 1.01 * 4 * (k + 4) * 1.01 * (2 * 8 + 12); er = g * o0 + (oE - o0)
        lb = best(op1, 2 * Lm + 2 - M2 - M)[0]; lo = best(op1, Lm + 1 - M2)[0]; th = np.sqrt(2) * best(opc, Lm + 1 - M2)[0]; bq = adag * np.sqrt(2) * best(opc, M2 + 1 - M)[0]
        a = fl64["a"] + 1e-6 + adag * (er + lb); bN = fl64["bN"] + adag * (er + lb); c = np.hypot(fl64["c"] + er + lo, th); dN = np.hypot(fl64["dN"] + er + lo, th)
        b = np.hypot(bN, bq); d = float(np.sqrt(dN ** 2 + fl64["D2"] ** 2 + fl64["dH"] ** 2)); lt = fwh.lam_test(a, b, c, d); Z = lt["Zmax"]; allowed = (1 - Z) ** 2 / (2 * 1.22 * adag * KZ2) if Z < 1 else 0.0
        print(f"M2 {M2} Lm {Lm} N1 {N1}: a {a:.3g} b_N {bN:.4f} bQ {bq:.3g} c {c:.4f} d_N {dN:.4f} d {d:.4f}: closes {lt['ok']}, Z {Z:.4f}; allowed defect {allowed:.3e}, margin {allowed / y0[0]:.1f}")


if __name__ == "__main__": sys.exit(main())
