#!/usr/bin/env python3
"""Review RV2: a planted-truth test of the Delta_inf bar whose truth is NOT produced by the fitting code.

hp/planted_dinf.py builds its truth from the degree-18 1/D fit to the real points (a fixture made by the code under
test, and inside the fitted model class) and adds iid Gaussian noise. Here:

  truth  R(D) = the README's rational formula P8/Q2 in eps = 1/(D-2) (fitted to the f64 points 4 <= D <= 30.2 by
         solver/formula_all.py, so independent of the double-double data and of the 1/D fits); its limit is
         a0 = 1.6438975180 exactly; poles at D = -3.2 and -11.0, close to the singularity the real data suggest.
         It matches the real double-double points to <= 6e-8, so it has the real function's large-scale shape.
  noise  N1: the real data's own residual pattern: Delta_i - P18(D_i), P18 the degree-18 1/D fit to the cleaned
             real points (so the junk points, the kfreeze-cut bias at 35.35-37 and the noisier points above 60.1
             are transplanted at their own D);
         N2: iid Gaussian with the leave-one-out rms per band (hp/review/rv2_noise.py), no junk;
         N3: N1 plus a smooth systematic error: +3e-15 on every point above D = 60.1 (the size of the largest
             recorded corrections there).
Each plant goes through the same 48-fit selection (rv2_fits.grid: dmax 60.1 and 61.03, dmin 10, 12, 15, cleaning
on / off, 1/D and 1/(D-2), the two lowest degrees within 2.5x of the group's best max residual).

    python3 hp/review/rv2_planted.py
Pass: the planted limit inside the 48-fit range for N1-N3.

#1189: --window=67.767091 runs the same test with the data to D 67.767091 (the last double-double row) and the 48 fits' upper ends
65.0 and 67.767091 (hp/planted_dinf_w67.py's), the control and the pass rules unchanged. The default is the old window. The criteria were
pushed before the run (raw I1189-win2/criteria_rv2.md). --only=NAME runs one plant and --out=DIR writes its record; --verdict=DIR grades
the records: the old rules (N1-N3 inside, C1 outside) and S, whether 1.6438937454 +- 3.0e-9 (o = +2.405e-9, B = 3.0e-9, part 1's) holds.
"""
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb  # noqa: E402

import rv2_fits as RF  # noqa: E402

A = ["1.6438975180", "4.0378045077e1", "2.5233285989e2", "2.0673502321e2", "-3.5709850575e2", "3.1347320996e2",
     "-4.1891374574e2", "3.2695252782e2", "-1.6050467699e2"]
Bc = ["1", "1.8251453626e1", "6.8182050167e1"]
A = [arb(a) for a in A]
Bc = [arb(b) for b in Bc]
LIMIT = A[0]
ARGS = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), "1") for a in sys.argv[1:] if a.startswith("--"))
WINDOW = float(ARGS.get("window", 61.03))
UPPERS = (60.1, 61.03) if WINDOW == 61.03 else (65.0, WINDOW)
O_PART1, B_PART1 = 2.405e-9, 3.0e-9


def plant_e(spec, sign=1):
    """#1198: the stored rows' offset e(D) from the no-cut solution as a function d -> arb, from --plant_e: 'const:X' or
    'nodes:D1=e1,D2=e2,...' (piecewise linear in D, flat beyond the ends); sign=-1 is the mutation"""
    kind, _, body = spec.partition(":")
    if kind == "const":
        return lambda d: sign * arb(body)
    pts = sorted((float(a), arb(b)) for a, b in (t.split("=") for t in body.split(",")))

    def e(d):
        d = float(d)
        if d <= pts[0][0]:
            return sign * pts[0][1]
        for (d0, e0), (d1, e1) in zip(pts, pts[1:]):
            if d <= d1:
                return sign * (e0 + (e1 - e0) * arb(repr((d - d0) / (d1 - d0))))
        return sign * pts[-1][1]
    return e


def R(d):
    e = 1 / (arb(RF.fmpq(*float(d).as_integer_ratio())) - 2)
    num = sum((A[k] * e ** k for k in range(len(A))), arb(0))
    den = sum((Bc[k] * e ** k for k in range(len(Bc))), arb(0))
    return num / den


def main():
    if "verdict" in ARGS:
        sys.exit(verdict(ARGS["verdict"]))
    pts, run = RF.load()
    allD = sorted(pts)
    keep, _ = RF.clean(pts, [d for d in allD if 10 <= d <= WINDOW])
    f = RF.Fit(pts, keep, "1/D", 18)
    _, _, c = f.solve(18)
    lo_, hi_ = f.a, f.b

    def P18(d):
        u = (2 * RF.tvar(d, "1/D") - (lo_ + hi_)) / (hi_ - lo_)
        return sum((c[k, 0] * u ** k for k in range(19)), arb(0))

    resid = {d: pts[d] - P18(d) for d in allD}
    shape = max(abs(float((R(d) - pts[d]).mid())) for d in allD if d >= 10)
    print(f"truth R(D) = P8/Q2, limit {RF.fmt(LIMIT)}; max |R - real Delta| on 10..61.03: {shape:.1e}")
    loo = {(10, 27): 1e-16, (27, 35.25): 1.2e-15, (35.25, 45): 1e-15, (45, 60.1): 1e-17, (60.1, 62): 4e-16,
           (62, 67.8): 1e-16}   # the last band: #1189 (the old file gave no noise above D 62; the real residual rms there is 3e-17 to 8e-17)
    rng = random.Random(7)

    def iid(d):
        for (a, b), s in loo.items():
            if a <= d < b:
                return arb(rng.gauss(0, s))
        return arb(0)

    plants = {
        "N1 real residual pattern": {d: R(d) + resid[d] for d in allD},
        "N2 iid per-band noise": {d: R(d) + iid(d) for d in allD},
        "N3 N1 + 3e-15 above 60.1": {d: R(d) + resid[d] + (arb("3e-15") if d > 60.1 else 0) for d in allD},
    }
    if "plant_e" in ARGS:
        e = plant_e(ARGS["plant_e"], -1 if ARGS.get("mutate") == "e_sign" else 1)
        plants["N5 N1 + e(D) above 60.1"] = {d: R(d) + resid[d] + (e(d) if d > 60.1 else 0) for d in allD}

    # informative: ten times N3's coherent error only widens the range (the 60.1 snapshot does not see it)
    plants["N4 N1 + 3e-14 above 60.1"] = {d: R(d) + resid[d] + (arb("3e-14") if d > 60.1 else 0) for d in allD}

    def nonan(d):
        t10 = 10 / arb(RF.fmpq(*float(d).as_integer_ratio()))
        return arb("1e-4") * t10 * t10 * t10.sqrt()

    # negative control: a term non-analytic at 1/D = 0, 1e-4 (10/D)^(5/2), outside the fitted class: the limit is
    # unchanged but the polynomial extrapolation cannot follow it, so the truth must fall outside the range
    plants["C1 control: N1 + 1e-4 (10/D)^(5/2)"] = {d: R(d) + resid[d] + nonan(d) for d in allD}
    bad = 0
    for name, p in plants.items():
        if "only" in ARGS and not name.startswith(ARGS["only"]):
            continue
        rows = RF.grid(p, dmaxes=UPPERS)
        lo, hi, n = RF.span(rows)
        cen = (lo + hi) / 2
        inside = lo <= LIMIT.mid() <= hi
        if name.startswith("C"):
            bad += inside            # the control must fall outside
        else:
            bad += not inside
        print(f"{name:28s} {n} fits: range {float((lo - LIMIT).mid()):+.2e} .. {float((hi - LIMIT).mid()):+.2e} about "
              f"the planted limit; centre off by {float((cen - LIMIT).mid()):+.2e}; half-width {float((hi - lo) / 2):.1e}; "
              f"{'inside' if inside else 'OUTSIDE'}", flush=True)
        for r in rows:
            if r["use"] and r["clean"]:
                print(f"     D {r['dmin']:>2}..{r['dmax']:<5} {r['model']:3s} deg {r['deg']}: "
                      f"{float((r['lim'] - LIMIT).mid()):+.2e} (res {r['res']:.1e})")
        if "out" in ARGS:
            os.makedirs(ARGS["out"], exist_ok=True)
            json.dump({"plant": name, "n": n, "lo_minus_L": float((lo - LIMIT).mid()), "hi_minus_L": float((hi - LIMIT).mid()),
                       "centre_minus_L": float((cen - LIMIT).mid()), "inside": bool(inside), "window": WINDOW,
                       "fits": [[r["dmin"], r["dmax"], r["model"], r["deg"], float((r["lim"] - LIMIT).mid()), r["res"], r["clean"]]
                                for r in rows if r["use"]]},
                      open(os.path.join(ARGS["out"], name.split()[0] + ".json"), "w"), indent=1)
    if "only" in ARGS:
        return
    print("PASS (N1-N3 inside, control outside)" if not bad else f"FAIL ({bad} of {len(plants)} plants on the wrong side)")
    sys.exit(1 if bad else 0)


def verdict(out):
    """grade the records of --only runs: the old rules and S (#1189)"""
    names = ("N1", "N2", "N3", "N4", "C1") + (("N5",) if os.path.exists(os.path.join(out, "N5.json")) else ())
    rec = {n: json.load(open(os.path.join(out, n + ".json"))) for n in names}
    old = all(rec[n]["inside"] for n in ("N1", "N2", "N3")) and not rec["C1"]["inside"]
    dev = {n: abs(rec[n]["centre_minus_L"] - O_PART1) for n in names if n != "C1"}
    for n in names:
        r = rec[n]
        print(f"{n}: {r['n']} fits, range {r['lo_minus_L']:+.2e} .. {r['hi_minus_L']:+.2e}, centre {r['centre_minus_L']:+.2e}, "
              f"centre - o {r['centre_minus_L'] - O_PART1:+.2e}, {'inside' if r['inside'] else 'OUTSIDE'}")
    gated = ("N1", "N2", "N3") + (("N5",) if "N5" in rec else ())   # #1198: N5 (the measured offsets of the stored rows) joins S
    S = all(dev[n] <= B_PART1 for n in gated)
    k_tight = not all(dev[n] <= B_PART1 / 10 for n in ("N1", "N2", "N3"))
    k_shift = not all(abs(rec[n]["centre_minus_L"] - O_PART1 - 2 * B_PART1) <= B_PART1 for n in ("N1", "N2", "N3"))
    c1 = not rec["C1"]["inside"]
    print(f"old rules (N1-N3 inside, C1 outside): {old}; S (|centre - o - L| <= B): {S}, largest {max(dev[n] for n in gated):.2e} over {', '.join(gated)}")
    print(f"controls: C1 outside {c1}; S against B/10 fails {k_tight}; S against L + 2B fails {k_shift}")
    if not (c1 and k_tight and k_shift):
        print("VERDICT: VOID (a control did not fire)")
        return 1
    v = "SURVIVES" if old and S else "NOT SURVIVE"
    print(f"VERDICT: {v}" + ("" if old and S else f"; the bar covering N1-N3 about o would be {max(dev[n] for n in gated):.1e}"
                              if old else "; the old rules fail"))
    return 0 if old and S else 1


if __name__ == "__main__":
    main()
