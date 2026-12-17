"""Where the data's approximant spread comes from: the estimator on blends of a fitted family and the data (issue #434,
information only).

    python3 blend.py KIND <dir with I82-win2's sigF_*.json> LAMBDA[,LAMBDA...] [--out FILE] [--real REAL_JSON]

At each node the input is sigma_family + lambda (sigma_data - sigma_family), with the family of rich_family.py unshifted
(its own fit, within its fit error of the data).  lambda = 0 is the family, lambda = 1 the data.  For each lambda it
prints the primary set's half-range of x1 per node (Re, Im) and the number of approximants admitted, as
second_zero.py does.  No planted truth exists for 0 < lambda < 1, so no error is computed: this shows how much of the
coefficients' difference from the family the data's spread needs.  lambda = 1 must reproduce second_zero.py real's
spreads (I203-mac/v2/real.json), the check of this script: with --real, lambda = 1's per-node half-ranges and admitted
counts are compared with that file's, and the script exits 1 when one differs by more than 1e-9 relative.
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lapl  # noqa: E402
import rich_family  # noqa: E402
import second_zero as sz  # noqa: E402


def main(argv):
    kind, D, lams = argv[1], argv[2], [mp.mpf(x) for x in argv[3].split(",")]
    out = argv[argv.index("--out") + 1] if "--out" in argv else None
    mp.mp.dps = lapl.DPS
    b = rich_family.RichBase(kind)
    data = [lapl.load_sigma(os.path.join(D, f"sigF_w{w}_K45_J1500_p1280.json"))[0] for w in sz.WS]
    fam = [b.sigma(mp.mpf(w)) for w in sz.WS]
    mp.mp.dps = lapl.DPS
    res = {}
    for lam in lams:
        sigs = [[f + lam * (d - f) for f, d in zip(fs, ds)] for fs, ds in zip(fam, data)]
        print(f"lambda {mp.nstr(lam, 6)} (family {kind})", flush=True)
        r = sz.run_three(sigs, log=lambda s: print(s, flush=True) if "rejected" not in s else None)
        p = r["primary"]
        adm = [sum(1 for x in recs if x.get("ok")) for recs in r["nodes"]]
        line = "  ".join(f"{w}: +-{p['node'][w]['re_half_range']:.1e}, +-{p['node'][w]['im_half_range']:.1e}i "
                         f"({a}/70)" for w, a in zip(sz.WS, adm)) if p["n"] else "primary empty"
        print(f"  lambda {mp.nstr(lam, 6)}: primary half-range per node {line}; crossing {p.get('cross')}", flush=True)
        res[mp.nstr(lam, 6)] = r
    if out:
        json.dump(res, open(out, "w"), indent=1, default=str)
    one = mp.nstr(mp.mpf(1), 6)
    if "--real" in argv and one in res:
        real = json.load(open(argv[argv.index("--real") + 1]))
        bad = []
        for i, w in enumerate(sz.WS):
            for k in ["re_half_range", "im_half_range"]:
                a, e = res[one]["primary"]["node"][w][k], real["primary"]["node"][w][k]
                if abs(a - e) > 1e-9 * abs(e):
                    bad.append(f"{w} {k} {a} vs {e}")
            na = sum(1 for x in res[one]["nodes"][i] if x.get("ok"))
            ne = sum(1 for x in real["nodes"][i] if x.get("ok"))
            if na != ne:
                bad.append(f"{w} admitted {na} vs {ne}")
        print("check, lambda = 1 against the real run: " + ("matches" if not bad else "DIFFERS: " + "; ".join(bad)))
        return 1 if bad else 0
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
