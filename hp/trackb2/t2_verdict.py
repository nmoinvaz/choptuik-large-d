"""T2's verdicts (ii) and (iii), G1, and the ray control, from t2_mms.py's output files (hp/trackb2/PLAN.md, #1148).

  (ii)   at each D: |Delta(P) - Delta(P + 64 bits)| <= 1e-30, with P the run's bits
  (iii)  kappa(4·10^3)/kappa(10^3) in [1/3, 3] and cost(4·10^3)/cost(10^3) <= 1.4, at the same bits; the stop rule's
         1/10-10 and 2.0 are reported beside them
  G1     the smallest bits b (64-bit steps) at which (ii) holds; the same b at both D and b <= 85 digits (282 bits)
  ray    the --mutate=ray runs at D 4·10^3: (ii) fails by more than 1e-10, or a run does not reach (i)

    python3 t2_verdict.py DIR [--bits=218,282,346]

reads DIR/t2_D<D>_b<bits>[_<mutate>].json; writes DIR/t2_verdict.json and appends T2's rows to DIR/trackb2.csv (D, M, P,
kappa, kappa_raw, cost_s, Delta_M, Delta_record, diff, test). Exit status 0 when (ii), (iii) and G1 pass and the ray
control fires.
"""
import json
import os
import sys

import mpmath as mp

mp.mp.dps = 60


def load(d, D, b, mut=""):
    fn = "%s/t2_D%d_b%d%s.json" % (d, D, b, ("_" + mut) if mut else "")
    return json.load(open(fn)) if os.path.exists(fn) else None


def main():
    d = sys.argv[1]
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[2:] if a.startswith("--"))
    bl = [int(v) for v in o.get("bits", "218,282,346").split(",")]
    res, ok = {}, True
    g1 = {}
    for D in (1000, 4000):
        for b in bl:
            r1, r2 = load(d, D, b), load(d, D, b + 64)
            if r1 and r2:
                diff = abs(mp.mpf(r1["Delta"]) - mp.mpf(r2["Delta"]))
                res["ii_D%d_b%d" % (D, b)] = float(diff)
                if diff <= mp.mpf("1e-30") and r1["pass_i"] and r2["pass_i"] and D not in g1:
                    g1[D] = b
    b0 = g1.get(1000)
    res["G1"] = g1
    g1ok = b0 is not None and g1.get(4000) == b0 and b0 <= 282
    print("G1: smallest bits with (ii): D 1000 %s, D 4000 %s -> %s" % (g1.get(1000), g1.get(4000),
                                                                      "PASS" if g1ok else "FAIL"))
    ok &= g1ok
    bb = b0 if b0 is not None else bl[-1]
    r1, r4 = load(d, 1000, bb), load(d, 4000, bb)
    for D in (1000, 4000):
        v = res.get("ii_D%d_b%d" % (D, bb))
        good = v is not None and v <= 1e-30
        print("(ii) D %d at %d bits: |Delta(P) - Delta(P+64)| = %s -> %s" % (D, bb, v, "PASS" if good else "FAIL"))
        ok &= good
    if r1 and r4:
        kr, cr = r4["kappa"] / r1["kappa"], r4["cost_s"] / r1["cost_s"]
        krr = r4["kappa_raw"] / r1["kappa_raw"]
        good = 1 / 3 <= kr <= 3 and cr <= 1.4
        res.update(kappa_ratio=kr, kappa_raw_ratio=krr, cost_ratio=cr)
        print("(iii) at %d bits: kappa ratio %.3f (raw %.3f), cost ratio %.3f -> %s; stop rule (1/10-10, 2.0): %s" % (
            bb, kr, krr, cr, "PASS" if good else "FAIL",
            "inside" if 0.1 <= kr <= 10 and cr <= 2.0 else "OUTSIDE"))
        ok &= good
    else:
        print("(iii): runs missing")
        ok = False
    ra, rb = load(d, 4000, bb, "ray"), load(d, 4000, bb + 64, "ray")
    if ra and rb:
        diff = float(abs(mp.mpf(ra["Delta"]) - mp.mpf(rb["Delta"])))
        fired = diff > 1e-10 or not (ra["pass_i"] and rb["pass_i"])
        res["ray_diff"] = diff
        print("ray control: |Delta(P) - Delta(P+64)| = %.3e, (i) %s/%s -> %s" % (
            diff, ra["pass_i"], rb["pass_i"], "FIRES (as required)" if fired else "DOES NOT FIRE"))
        ok &= fired
    else:
        print("ray control: runs missing")
        ok = False
    print("T2 verdict: %s" % ("PASS" if ok else "FAIL"))
    with open("%s/t2_verdict.json" % d, "w") as fh:
        json.dump(res, fh, indent=1)
    with open("%s/trackb2.csv" % d, "a") as fh:
        for D in (1000, 4000):
            for b in bl + [bl[-1] + 64]:
                for mut in ("", "inside", "source", "ray"):
                    r = load(d, D, b, mut)
                    if r:
                        fh.write("%d,%d,%.1f,%.6g,%.6g,%.1f,%s,%s,%.3e,%s\n" % (
                            D, r["M"], r["digits"], r["kappa"], r["kappa_raw"], r["cost_s"], r["Delta"][:40],
                            r["Delta_star"], r["dDelta"], "T2" + ((" " + mut) if mut else "")))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
