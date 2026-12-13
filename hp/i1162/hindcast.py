#!/usr/bin/env python3
"""#1162 step 4's second half: the extrapolation's error against D, and an estimate for D 100000.

    python3 -I hindcast.py --raw=../../../choptuik-large-d-raw-i1162 [--out=hindcast] [--mutate=deg1|omega]

Criteria H1-H4 are those posted on #1162 before the run (comment 7371370268); H5 is an addition (consistency with step 3).
Targets: every released D from 1000 to 32000. Each is predicted by a degree-2 fit in u = 1/n through the three nearest
released D below it (fit.predict at 160 digits), against its own released state, per block, with step 3's measure (largest
absolute difference over the block's largest value). Node 4 is left out (D >= 10000 only). A degree-2 interpolation errs by
about c3 |omega|, omega = prod (u_T - u_i); H2 asks whether e / |omega| is constant across targets, H3 whether its median
over D 2000-32000 predicts D 50000's measured error, H4 gives D 100000's error from it. --mutate=deg1 fits degree 1 (H5
must fail); --mutate=omega uses only the nearest factor of omega in H3's prediction (H3 must fail).
Writes <out>.csv (target, block), <out>_law.csv (block) and <out>_d100000.csv. Exit 0 if H1-H3, the H2 control and H5 hold.
"""
import csv
import os
import statistics
import sys

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as cm  # noqa: E402
import fit  # noqa: E402

HMAX = 13
NIN = 3
LAW_FROM, LAW_TO = 2000, 32000
FIRST = 1000
FACTOR = 10
SHARE = 0.8
WIDEN = 3
T100 = "100000.0"


def opt(name, default=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{name}="):
            return a.split("=", 1)[1]
    return default


def maxabs(v):
    return max(abs(x) for x in v)


def omega(us, ut):
    w = mp.mpf(1)
    for u in us:
        w *= ut - u
    return abs(w)


def main():
    mp.mp.dps = cm.DPS
    raw = opt("raw")
    out = opt("out", "hindcast")
    mut = opt("mutate")
    if raw is None:
        raise SystemExit(__doc__)
    deg = 1 if mut == "deg1" else 2
    S = [s for s in cm.read_all(raw) if s["M"] == 48]
    fit.add_harmonics(S)
    M, K = S[0]["M"], S[0]["K"]
    g = fit.block_slices(M, K)
    best = {}
    for s in S:
        if s["D_str"] not in best or s["h"] > best[s["D_str"]]["h"]:
            best[s["D_str"]] = s
    Ds = sorted(best, key=lambda d: mp.mpf(d))
    targets = [d for d in Ds if FIRST <= mp.mpf(d) <= 32000 or d == "50000.0"]
    blocks = [b for b in fit.block_names(M, K, HMAX) if not b.startswith("n4")]

    def tgt_of(D):
        return dict(D_str=D, n=mp.mpf(D) - 2)

    rows = {}
    for D in targets:
        t = tgt_of(D)
        for b in blocks:
            ins = fit.inputs_for(S, b, t, "ladder")[-NIN:]
            if len(ins) < NIN or b.startswith("p1_k") and int(b[4:]) > best[D]["h"]:
                continue
            ns = [s["n"] for s in ins]
            ut = 1 / t["n"]
            T = fit.values(best[D], b, g)
            pred = fit.predict(ns, [fit.values(s, b, g) for s in ins], ut, deg)
            err = maxabs([p - x for p, x in zip(pred, T)])
            us = [1 / n for n in ns]
            rows[(D, b)] = dict(target=D[:-2], block=b, inputs=" ".join(s["D_str"][:-2] for s in ins), deg=deg,
                                err_abs=err, err_rel=err / maxabs(T), omega=omega(us, ut), omega1=abs(ut - us[-1]))
    # H1: one row per target and block
    expect = [(D, b) for D in targets if FIRST <= mp.mpf(D) <= 32000 or D == "50000.0" for b in blocks
              if not (b.startswith("p1_k") and int(b[4:]) > best[D]["h"])]
    h1 = len(rows) == len(expect) and all(k in rows for k in expect)

    law_D = [D for D in targets if LAW_FROM <= mp.mpf(D) <= LAW_TO]
    law = {}
    for b in blocks:
        r2 = [rows[(D, b)]["err_rel"] / rows[(D, b)]["omega"] for D in law_D if (D, b) in rows]
        r1 = [rows[(D, b)]["err_rel"] / rows[(D, b)]["omega1"] for D in law_D if (D, b) in rows]
        if not r2:
            continue
        s = sorted(r2)
        c3 = s[len(s) // 2] if len(s) % 2 else (s[len(s) // 2 - 1] + s[len(s) // 2]) / 2
        law[b] = dict(ratios=r2, c3=c3, lo=min(r2), hi=max(r2), spread=max(r2) / min(r2), spread1=max(r1) / min(r1),
                      n=len(r2))

    h2_pass = [b for b, L in law.items() if L["spread"] <= FACTOR]
    h2_share = len(h2_pass) / len(law)
    widen = statistics.median([float(L["spread1"] / L["spread"]) for L in law.values()])
    h2_ctrl = widen >= WIDEN
    h2 = h2_share >= SHARE

    # H3: D 50000 against c3 |omega|
    h3_rows = {}
    for b, L in law.items():
        if ("50000.0", b) not in rows:
            continue
        r = rows[("50000.0", b)]
        w = r["omega1"] if mut == "omega" else r["omega"]
        pred = L["c3"] * w
        h3_rows[b] = dict(pred=pred, meas=r["err_rel"], ratio=pred / r["err_rel"])
    h3_ok = [b for b, r in h3_rows.items() if 1 / FACTOR <= r["ratio"] <= FACTOR]
    h3_share = len(h3_ok) / len(h3_rows) if h3_rows else 0
    h3 = h3_share >= SHARE

    # H5: D 50000's rows equal step 3's (issue set, degree 2)
    hv = {}
    for r in csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "heldout_p1.csv"))):
        if r["target"] == "50000.0" and r["set"] == "issue" and r["deg"] == "2" and r["err_rel"]:
            hv["p1_k%s" % r["harmonic"]] = mp.mpf(r["err_rel"])
    for r in csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "heldout.csv"))):
        if r["target"] == "50000.0" and r["set"] == "issue" and r["deg"] == "2" and r["err_rel"] and r["block"] != "p1" \
                and not r["block"].startswith("n4") and r["block"] != "x4":
            hv[r["block"]] = mp.mpf(r["err_rel"])
    h5_bad = [b for b, v in hv.items() if ("50000.0", b) in rows
              and abs(rows[("50000.0", b)]["err_rel"] - v) > mp.mpf("1e-5") * v]
    h5_n = len([b for b in hv if ("50000.0", b) in rows])
    h5 = h5_n > 0 and not h5_bad

    cols = ["target", "block", "inputs", "deg", "err_abs", "err_rel", "omega", "omega1", "e_over_omega", "e_over_omega1"]
    with open(f"{out}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for (D, b), r in sorted(rows.items(), key=lambda kv: (mp.mpf(kv[0][0]), blocks.index(kv[0][1]))):
            w.writerow([r["target"], b, r["inputs"], r["deg"], mp.nstr(r["err_abs"], 6), mp.nstr(r["err_rel"], 6),
                        mp.nstr(r["omega"], 6), mp.nstr(r["omega1"], 6), mp.nstr(r["err_rel"] / r["omega"], 6),
                        mp.nstr(r["err_rel"] / r["omega1"], 6)])
    with open(f"{out}_law.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["block", "targets", "c3_median", "e_over_omega_min", "e_over_omega_max", "spread", "spread_ctrl",
                    "within_10", "d50000_pred", "d50000_meas", "pred_over_meas", "h3_within_10"])
        for b, L in law.items():
            h = h3_rows.get(b)
            w.writerow([b, L["n"], mp.nstr(L["c3"], 6), mp.nstr(L["lo"], 6), mp.nstr(L["hi"], 6), mp.nstr(L["spread"], 5),
                        mp.nstr(L["spread1"], 5), int(L["spread"] <= FACTOR),
                        mp.nstr(h["pred"], 6) if h else "", mp.nstr(h["meas"], 6) if h else "",
                        mp.nstr(h["ratio"], 5) if h else "", int(b in h3_ok) if h else ""])

    print(f"H1: {len(rows)} rows, {len(targets)} targets D {targets[0][:-2]}-32000 and 50000, {len(blocks)} blocks: "
          f"{'ok' if h1 else 'FAIL'}")
    print(f"H2: e/|omega| within {FACTOR}x across D {LAW_FROM}-{LAW_TO} in {len(h2_pass)} of {len(law)} blocks "
          f"({h2_share:.0%}, need {SHARE:.0%}): {'pass' if h2 else 'FAIL'}")
    print(f"    median block spread {statistics.median([float(L['spread']) for L in law.values()]):.3g}; "
          f"control (first factor only) widens it {widen:.3g}x (need {WIDEN}x): {'fired' if h2_ctrl else 'NOT FIRED'}")
    print(f"H3: c3 |omega| against D 50000's measured error: {len(h3_ok)} of {len(h3_rows)} blocks within {FACTOR}x "
          f"({h3_share:.0%}, need {SHARE:.0%}): {'pass' if h3 else 'FAIL'}")
    print(f"H5 (addition): D 50000 rows equal step 3's (issue set, degree 2) to 1e-5 relative: {h5_n - len(h5_bad)} of {h5_n}: "
          f"{'ok' if h5 else 'FAIL'}")
    for b in h5_bad:
        print(f"    differs: {b}: {mp.nstr(rows[('50000.0', b)]['err_rel'], 6)} against {mp.nstr(hv[b], 6)}")
    print(f"\n{'block':>7s} {'c3':>10s} {'min':>10s} {'max':>10s} {'spread':>7s} {'ctrl':>8s}  {'D50000 pred':>11s} "
          f"{'meas':>9s} {'ratio':>7s}")
    for b, L in law.items():
        h = h3_rows.get(b)
        print(f"{b:>7s} {mp.nstr(L['c3'], 3):>10s} {mp.nstr(L['lo'], 3):>10s} {mp.nstr(L['hi'], 3):>10s} "
              f"{mp.nstr(L['spread'], 3):>7s} {mp.nstr(L['spread1'], 3):>8s}  "
              f"{mp.nstr(h['pred'], 3) if h else '':>11s} {mp.nstr(h['meas'], 3) if h else '':>9s} "
              f"{mp.nstr(h['ratio'], 3) if h else '':>7s}")

    # H4: D 100000 from D 20000, 32000, 50000
    d100 = []
    if h2 and h3 and h2_ctrl and mut is None:
        n100 = mp.mpf(T100) - 2
        u100 = 1 / n100
        ins_D = ["20000.0", "32000.0", "50000.0"]
        us = [1 / (mp.mpf(d) - 2) for d in ins_D]
        w100 = omega(us, u100)
        w50 = rows[("50000.0", blocks[0])]["omega"]
        for b, L in law.items():
            d100.append(dict(block=b, inputs=" ".join(d[:-2] for d in ins_D), omega=w100, est=L["c3"] * w100,
                             lo=L["lo"] * w100, hi=L["hi"] * w100, basis=f"{L['n']} targets D {LAW_FROM}-{LAW_TO}"))
        # node 4: D 50000's one measured point, scaled by omega; step 3's measured error from heldout.csv
        for r in csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "heldout.csv"))):
            if r["target"] == "50000.0" and r["set"] == "issue" and r["deg"] == "2" and r["block"].startswith("n4") \
                    and r["err_rel"]:
                e = mp.mpf(r["err_rel"])
                d100.append(dict(block=r["block"], inputs=" ".join(d[:-2] for d in ins_D), omega=w100,
                                 est=e * w100 / w50, lo=None, hi=None, basis="one point (D 50000), scaled by omega"))
        with open(f"{out}_d100000.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["block", "inputs", "omega", "est_err_rel", "est_min", "est_max", "basis"])
            for r in d100:
                w.writerow([r["block"], r["inputs"], mp.nstr(r["omega"], 6), mp.nstr(r["est"], 6),
                            mp.nstr(r["lo"], 6) if r["lo"] is not None else "", mp.nstr(r["hi"], 6) if r["hi"] is not None else "",
                            r["basis"]])
        print(f"\nH4: D 100000 from D 20000, 32000, 50000 at degree 2, omega = {mp.nstr(w100, 4)} "
              f"(D 50000's was {mp.nstr(w50, 4)}); range = over targets (a spread, not a bound)")
        for r in d100:
            rng = f"  [{mp.nstr(r['lo'], 2)} .. {mp.nstr(r['hi'], 2)}]" if r["lo"] is not None else "  one point"
            print(f"    {r['block']:>7s} {mp.nstr(r['est'], 3)}{rng}")
        print(f"    worst estimated block {max(d100, key=lambda r: r['est'])['block']} "
              f"{mp.nstr(max(r['est'] for r in d100), 3)}")
    else:
        print("\nH4: not reported (H2, H3 or the H2 control failed, or a mutation run)")

    ok = h1 and h2 and h2_ctrl and h3 and h5
    print("\nverdict:", "H1-H3, the control and H5 hold" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
