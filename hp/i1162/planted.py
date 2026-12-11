#!/usr/bin/env python3
"""#1162 step 2: the fit recovers a planted truth, and its checks can fail.

    python3 -I planted.py --raw ../../../choptuik-large-d-raw-i1162 [--out planted]

Checks 1-4 are those posted on #1162 before the run (comment 7370980479). The real states give only the D set, the
input selection and the scale of each block's coefficients; the planted c(n) = c_inf + c1 x + c2 x^2 (+ c3 x^3 + c4 x^4),
x = u / max u over the block's inputs, replaces every input's values and the target's. Writes <out>.csv (one row per
target, variant, block, degree and check) and prints each check's verdict. Exit 0 if checks 1 and 3 pass in every
judged block and the controls 2 and 4 fire in every judged block with c2 != 0, 1 otherwise.
"""
import csv
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as cm  # noqa: E402
import fit  # noqa: E402

with mp.workdps(cm.DPS):
    TOL = mp.mpf(10) ** -100
FACTOR = mp.mpf("1.5")
TARGETS = [dict(D_str="50000.0", h=17), dict(D_str="32000.0", h=13)]
VARIANTS = ["issue", "ladder"]


def opt(name, default=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{name}="):
            return a.split("=", 1)[1]
    return default


def poly(C, x):
    """the polynomial with coefficient lists C (power, then entry) at x"""
    return [mp.fsum(c[e] * x ** i for i, c in enumerate(C)) for e in range(len(C[0]))]


def main():
    mp.mp.dps = cm.DPS
    raw = opt("raw")
    out = opt("out", "planted")
    if raw is None:
        raise SystemExit(__doc__)
    S = cm.read_all(raw)
    S = [s for s in S if s["M"] == 48]
    fit.add_harmonics(S)
    M, K = S[0]["M"], S[0]["K"]
    g = fit.block_slices(M, K)
    rows = []
    for tgt in TARGETS:
        tgt["n"] = mp.mpf(tgt["D_str"]) - 2
        ut = 1 / tgt["n"]
        for variant in VARIANTS:
            for name in fit.block_names(M, K, tgt["h"]):
                ins = fit.inputs_for(S, name, tgt, variant)
                ns = [s["n"] for s in ins]
                if len(ns) < 3:
                    rows.append(dict(target=tgt["D_str"], variant=variant, block=name, inputs=len(ns), deg="", check="",
                                     note="fewer than 3 inputs: not judged"))
                    continue
                V = [fit.values(s, name, g) for s in ins]
                C, _ = fit.coefficients(ns, V, 2)  # real scale and structure of the block's coefficients
                us = [1 / n for n in ns]
                umax = max(us)
                xt = ut / umax
                xs = [u / umax for u in us]
                c1, c2 = max(abs(v) for v in C[1]), max(abs(v) for v in C[2])
                r = min(mp.mpf(1), c2 / c1) if c1 else mp.mpf(0)
                tail = [[r * c for c in C[2]], [r * r * c for c in C[2]]]  # c3, c4
                Cq = C
                Ct = C + tail
                C2x = [C[0], C[1], [2 * c for c in C[2]]]  # control 2: c2 doubled at the target
                C4x = [C[0], C[1], [4 * c for c in C[2]]] + tail  # control 4: c2 times 4 at the target
                nent = len(C[0])

                def run(Ctr, Ctg, deg):
                    Vin = [poly(Ctr, x) for x in xs]
                    res = fit.fit(ns, Vin, ut, deg)
                    T = poly(Ctg, xt)
                    return res, T

                def stats(pred, T):
                    err = max(abs(p - t) for p, t in zip(pred, T))
                    top = max(abs(t) for t in T)
                    return err, top

                base = dict(target=tgt["D_str"], variant=variant, block=name, inputs=len(ns), c2=mp.nstr(c2, 6))
                # check 1 and its control 2: degree 2, exact quadratic truth
                res, T = run(Cq, Cq, 2)
                pred = res[0]
                err, top = stats(pred, T)
                ok1 = err <= TOL * top
                rows.append(dict(base, deg=2, check=1, err=mp.nstr(err, 6), rel=mp.nstr(err / top, 6), spread="", ratio="",
                                 passed=int(ok1)))
                if c2 > 0:
                    res2, T2 = run(Cq, C2x, 2)
                    err2, top2 = stats(res2[0], T2)
                    inj = max(abs(abs(p - t) - abs(c) * xt ** 2) for p, t, c in zip(res2[0], T2, C[2]))
                    fired = err2 > TOL * top2 and inj <= TOL * top2
                    rows.append(dict(base, deg=2, check=2, err=mp.nstr(err2, 6), rel=mp.nstr(err2 / top2, 6), spread="",
                                     ratio="", passed=int(fired), note=f"injected-size mismatch {mp.nstr(inj / top2, 3)}"))
                # check 3 and its control 4: truth with a tail, degrees 1 and 2
                for deg in (1, 2):
                    res, T = run(Ct, Ct, deg)
                    if res is None or res[1] is None:
                        rows.append(dict(base, deg=deg, check=3, note="no stated spread: not judged"))
                        continue
                    pred, spr = res
                    err, top = stats(pred, T)
                    sp = max(spr)
                    ok3 = err <= FACTOR * sp
                    rows.append(dict(base, deg=deg, check=3, err=mp.nstr(err, 6), rel=mp.nstr(err / top, 6),
                                     spread=mp.nstr(sp, 6), ratio=mp.nstr(err / sp, 6), passed=int(ok3)))
                    if c2 > 0:
                        res4, T4 = run(Ct, C4x, deg)
                        err4, top4 = stats(res4[0], T4)
                        fired = err4 > FACTOR * sp
                        rows.append(dict(base, deg=deg, check=4, err=mp.nstr(err4, 6), rel=mp.nstr(err4 / top4, 6),
                                         spread=mp.nstr(sp, 6), ratio=mp.nstr(err4 / sp, 6), passed=int(fired)))
    cols = ["target", "variant", "block", "inputs", "deg", "check", "c2", "err", "rel", "spread", "ratio", "passed", "note"]
    with open(f"{out}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols)
        w.writeheader()
        w.writerows([{c: r.get(c, "") for c in cols} for r in rows])

    names = {1: "exact quadratic, degree 2", 2: "control: c2 doubled at the target", 3: "tail truth, error <= 1.5 spread",
             4: "control: c2 times 4 at the target"}
    bad = False
    print(f"{'check':45s} {'judged':>6s} {'pass':>5s} {'fail':>5s}   worst")
    for c in (1, 2, 3, 4):
        js = [r for r in rows if r.get("check") == c and "passed" in r]
        npass = sum(r["passed"] for r in js)
        nf = len(js) - npass
        if c in (1, 3):
            worst = max((mp.mpf(r["rel"]) for r in js), default=0) if c == 1 else max((mp.mpf(r["ratio"]) for r in js),
                                                                                    default=0)
            wtxt = f"max rel err {mp.nstr(worst, 3)}" if c == 1 else f"max err/spread {mp.nstr(worst, 3)}"
        else:
            wtxt = "min err/spread " + mp.nstr(min((mp.mpf(r["ratio"]) for r in js), default=0), 3) if c == 4 else \
                "min rel err " + mp.nstr(min((mp.mpf(r["rel"]) for r in js), default=0), 3)
        print(f"{c} {names[c]:43s} {len(js):6d} {npass:5d} {nf:5d}   {wtxt}")
        if not js or nf:
            bad = True
    nj = [r for r in rows if "not judged" in r.get("note", "")]
    print(f"\nnot judged: {len(nj)} rows (fewer than 3 inputs, or no stated spread); listed in {out}.csv")
    for r in rows:
        if r.get("check") in (1, 2, 3, 4) and "passed" in r and not r["passed"]:
            print(f"  FAIL check {r['check']}: D {r['target']} {r['variant']} {r['block']} deg {r['deg']} err {r['err']} "
                  f"spread {r['spread']} ratio {r['ratio']}")
    print("\nverdict:", "FAIL" if bad else "PASS: checks 1 and 3 hold, controls 2 and 4 fire")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
