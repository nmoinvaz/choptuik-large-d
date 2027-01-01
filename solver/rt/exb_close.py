"""The closing test of the change-of-T part of K2 (exrig_tpart.py) with the b of each chain of exb_split.py, and the groups it needs.

    python3 exb_close.py BBAR_OLD.csv BBAR_U2.csv [--true TRUE.csv] [--scan A.csv,B.csv,...] [--mutate=NAME]        exits 1 on a miss

The two files are the outputs of `exb_split.py bbar` (the old chain of cone_tail.py and the chain u2), one row per part. b of a chain is
the largest over the parts of max(cert_nq, cert_nw), the certified B-bar(1, 1) at x = 1. For each chain and each of 140 and 280 groups:
K2 total = K2 + 2 c_T L + X2 with c_T = c_D + b c_conv, against 1 / (4 S^2 eps), and the largest b that the test allows. L, rho, S and eps
are those of exrig_tpart.py (float64 and the stored sums of the exmat run: numerical evidence). Between the two group counts the allowed b
is interpolated as a power of the number of groups (two points: an estimate, not a computation), and beyond 280 extrapolated the same way.

Checks (each can fail): the old chain's b is the b of exrig_tpart.py (2.121469e5, 7 digits); b of a chain is at least the largest lower
bound of the true norm in TRUE.csv (the dual programs of `exb_split.py true`), and each link's float B-bar (profiles of the float64 orbit) in
the part of each time of TRUE.csv is at least that link's true norm (within 1e-4: the lower bounds rescale by a supremum sampled on 4000 points). Mutations (each must exit 1): chain (the u2 file given as
the old one), low (the true norms times 1e3; with --scan too).
"""
import argparse
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import exrig_tpart as xt  # noqa: E402
import exgaps_tpart as et  # noqa: E402

B_EXRIG = 2.121469e5
X2 = 2.291802e4
SE = {140: (2.6e5, 3.4e-24), 280: (5.1e5, 3.0e-25)}


def b_of_csv(path):
    rows = list(csv.DictReader(open(path)))
    v = np.array([max(float(r["cert_nq"]), float(r["cert_nw"])) for r in rows])
    return float(v.max()), int(v.argmax()), len(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("old")
    ap.add_argument("new")
    ap.add_argument("--true", help="CSV of `exb_split.py true` with every link at one time")
    ap.add_argument("--scan", help="comma-separated CSVs of `exb_split.py true` for nq, nw at many times")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    if a.mutate == "chain":
        a.old = a.new
    bad = []
    ball = {}
    for r in csv.DictReader(open(os.path.join(HERE, "data", "exist2_ball.csv"))):
        if r["solution"] == "2":
            ball[int(r["groups"])] = (float(r["rho"]), float(r["L"]), float(r["K2"]))
    bs = {}
    for name, path in (("old", a.old), ("u2", a.new)):
        b, j, n = b_of_csv(path)
        bs[name] = b
        print(f"chain {name}: b = {b:.6e} (part {j} of {n})")
    if abs(bs["old"] / B_EXRIG - 1) > 1e-6:
        bad.append(f"the old chain's b is {bs['old']:.6e}, not the {B_EXRIG:.6e} of exrig_tpart.py")
    if a.true:
        rows = list(csv.DictReader(open(a.true)))
        lo = max(float(r["lower"]) for r in rows if r["link"] in ("nq", "nw")) * (1e3 if a.mutate == "low" else 1)
        print(f"largest lower bound of the true norm in {os.path.basename(a.true)}: {lo:.6e}")
        for name, b in bs.items():
            if not b >= lo:
                bad.append(f"chain {name}: b below the lower bound of the true norm")
        T_PARTS = 560
        for name, path in (("old", a.old), ("u2", a.new)):
            crow = list(csv.DictReader(open(path)))
            worst = np.inf
            for r in rows:
                j = min(int(float(r["t_over_T"]) * T_PARTS), T_PARTS - 1)
                fl = float(crow[j]["float_" + r["link"]])
                tr = float(r["lower"]) * (1e3 if a.mutate == "low" else 1)
                worst = min(worst, fl / tr)
                if not fl * (1 + 1e-4) >= tr:
                    bad.append(f"chain {name}: the float B-bar of link {r['link']} in part {j} is below the true norm")
            print(f"chain {name}: float B-bar over the true norm, link by link in the part of t/T = {rows[0]['t_over_T']}: smallest ratio {worst:.3g}")
        cr = {n: list(csv.DictReader(open(p))) for n, p in (("old", a.old), ("u2", a.new))}
        j = min(int(float(rows[0]["t_over_T"]) * T_PARTS), T_PARTS - 1)
        print(f"links in part {j} (t/T = {rows[0]['t_over_T']}):")
        print("| link | B-bar old, certified | B-bar old, float | B-bar u2, certified | B-bar u2, float | true norm (lower bound) |")
        print("|---|---|---|---|---|---|")
        for r in rows:
            k = r["link"]
            print(f"| {k} | {float(cr['old'][j]['cert_' + k]):.3g} | {float(cr['old'][j]['float_' + k]):.3g} | "
                  f"{float(cr['u2'][j]['cert_' + k]):.3g} | {float(cr['u2'][j]['float_' + k]):.3g} | {float(r['lower']):.3g} |")
    if a.scan:
        rows = [r for f in a.scan.split(",") for r in csv.DictReader(open(f))]
        for nm in ("nq", "nw"):
            rs = [r for r in rows if r["link"] == nm]
            top = max(rs, key=lambda r: float(r["lower"]))
            print(f"scan, {nm}: {len(rs)} times, largest lower bound {float(top['lower']):.5e} and program value {float(top['upper']):.5e} "
                  f"at t/T = {top['t_over_T']}; largest program value {max(float(r['upper']) for r in rs):.5e}")
        hi = max(float(r["upper"]) for r in rows)
        for name, b in bs.items():
            if not b >= hi * (1e3 if a.mutate == "low" else 1):
                bad.append(f"chain {name}: b below the largest program value of the scan")
        print(f"the certified b of each chain over the largest program value of the scan: old {bs['old'] / hi:.3g}, u2 {bs['u2'] / hi:.3g}")
    print("| groups | chain | b | c_T | 2 c_T L | K2 total | K2 allowed | allowed / total | largest b allowed |")
    print("|---|---|---|---|---|---|---|---|---|")
    bmax = {}
    for G in (140, 280):
        eta_m = xt.ETA_STAR + et.growth(G)[0]
        cdv, cc, _ = et.check_B(eta_m)
        rho, L, K2 = ball[G]
        S, eps = SE[G]
        allowed = 1 / (4 * S * S * eps)
        bmax[G] = ((allowed - K2 - X2) / (2 * L) - cdv) / cc
        for name, b in bs.items():
            cT = cdv + b * cc
            tot = K2 + 2 * cT * L + X2
            print(f"| {G} | {name} | {b:.4e} | {cT:.4e} | {2 * cT * L:.2e} | {tot:.2e} | {allowed:.2e} | {allowed / tot:.2f} | {bmax[G]:.3e} |")
    p = np.log(bmax[280] / bmax[140]) / np.log(2)
    print(f"largest b allowed as a power of the groups, between 140 and 280: G^{p:.2f}")
    for name, b in bs.items():
        Gneed = 140 * (b / bmax[140]) ** (1 / p)
        print(f"chain {name}: the test allows b at about {Gneed:.0f} groups by that power law "
              f"({'between the two computed counts' if Gneed <= 280 else 'beyond the computed counts: an extrapolation'})")
    et_bad = list(et.bad)
    bad += et_bad
    print("FAIL: " + "; ".join(bad) if bad else "PASS")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
