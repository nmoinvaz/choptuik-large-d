#!/usr/bin/env python3
"""Planted-truth test of the Delta_inf error bar with the fit window run to D = 67.767091 (#1189 part 1): the same plants,
the same production path (dinf_budget.grid) as planted_dinf.py, over the 1199 double-double rows that exist instead of the 850
of D <= 61.03. The criteria were written before any plant ran (raw I1189-win2/criteria_part1.md, 58cc9914e); this file
implements them and changes none.

Window: the dd rows D 8.25 to 67.767091 (1199 rows, GRID_SHA). The 48 fits: upper ends D <= 65.0 and D <= 67.767091 (UPPERS),
lower ends 10, 12, 15, cleaning on and off, models 1/D and 1/(D-2), the two lowest degrees at the noise floor. Plants T1-T6 as
planted_dinf.PLANTS (frozen), the base the degree-18 1/D fit to the cleaned real rows of this window, noise and junk as there.
Seed 1 calibrates, seeds 2 and 3 are held out.

Calibration (seed 1, T1-T5): o = the mean over the plants of (centre of the plant's 48 limits - the planted limit L); the bar
B = the larger of half the range of the real 48 fits and max |offset_p - o|, rounded up to one significant figure.
Grading (seeds 2 and 3, T1-T5, ten runs): G1 L is inside [min, max] of the plant's 48 limits; G2 |centre - o - L| <= B.
Verdict: PASS if G1 and G2 hold in all ten runs and B <= 7.5e-9; PARTIAL if they hold and B < 1.5e-8; FAIL otherwise.
Controls (each must fail, or the verdict is void): K1 the ten runs graded against L + 2B; K2 graded with B / 10; K3 the grid
checks (fingerprint of this window; one row more, one less and the old window's rows change it, a row above the end does not; the old
window's fingerprint is unchanged); K4 T6 at 1e-3, seed 2, fails G2.

    python3 planted_dinf_w67.py run NAME SEED [--out=DIR] [--size=1e-3]   one plant (NAME T1..T6, or real), one seed; writes DIR/NAME_sSEED.json
    python3 planted_dinf_w67.py verdict --out=DIR                          the calibration, the grading, the controls and the verdict
    python3 planted_dinf_w67.py selftest                                   K3 (seconds)
"""
import json
import math
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import dd_fits_mp as F  # noqa: E402
import dinf_budget as B  # noqa: E402
import planted_dinf as P  # noqa: E402

DSNAP = 67.767091
UPPERS = (65.0, DSNAP)
GRID_N, GRID_SHA = 1199, "7edbd6897b64b019"
OLD_BAR = 1.5e-8
GRADED = ("T1", "T2", "T3", "T4", "T5")
args = dict(a.lstrip("-").split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
pos = [a for a in sys.argv[1:] if not a.startswith("--")]


def snapshot(table=None):
    return B.load_snapshot(table, dsnap=DSNAP)


def run(name, seed):
    """one plant (or the real data) through the 48 fits: the record that verdict() grades"""
    T0 = time.time()
    real, allD = snapshot()
    base = F.clean(real, [d for d in allD if 10 <= d <= DSNAP], verbose=False)
    ev, res, _ = F.fit(real, base, "1/D", 18)
    L = F.limit(ev)
    rec = {"plant": name, "seed": seed, "L": mp.nstr(L, 20), "base_residual": float(res)}
    if name == "real":
        pts, junk = real, []
    else:
        h, size = P.PLANTS["T6" if name == "T6big" else name]
        size = "1e-3" if name == "T6big" else size
        if "size" in args:
            size = args["size"]
        pts, junk = P.make(allD, ev, h, size, seed)
        rec["size"] = size
        kept = F.clean(pts, [d for d in allD if 10 <= d <= DSNAP], verbose=False)
        rec["junk_caught"] = all(d not in kept for d in junk)
    rows = B.grid(pts, allD, verbose=False, dmaxes=UPPERS)
    used = [r for r in rows if r[7]]
    lims = [r[5] for r in used]
    lo, hi = min(lims), max(lims)
    rec.update(nfit=len(used), lo=mp.nstr(lo, 20), hi=mp.nstr(hi, 20), lo_minus_L=float(lo - L), hi_minus_L=float(hi - L),
               centre_minus_L=float((lo + hi) / 2 - L), halfrange=float((hi - lo) / 2),
               worst_used_residual=float(max(r[6] for r in used)), seconds=round(time.time() - T0))
    for u in UPPERS:
        v = [r[5] for r in used if r[0] == u]
        rec[f"spread_{u}"] = float(max(v) - min(v)) if v else None
        rec[f"n_{u}"] = len(v)
    return rec


def sig1(x):
    """x rounded up to one significant figure"""
    e = math.floor(math.log10(x))
    return math.ceil(x / 10 ** e) * 10 ** e


def verdict(out):
    recs = {}
    for f in os.listdir(out):
        if f.endswith(".json") and "_s" in f:
            r = json.load(open(os.path.join(out, f)))
            recs[(r["plant"], r["seed"])] = r
    need = [("real", 1)] + [(p, 1) for p in GRADED] + [(p, s) for p in GRADED for s in (2, 3)] + [("T6big", 2)]
    miss = [k for k in need if k not in recs]
    if miss:
        print(f"verdict: runs missing: {miss}")
        return 2
    real = recs[("real", 1)]
    offs = [recs[(p, 1)]["centre_minus_L"] for p in GRADED]
    o = sum(offs) / len(offs)
    dev = max(abs(x - o) for x in offs)
    B_ = sig1(max(real["halfrange"], dev))
    print(f"real: {real['nfit']} fits, range {real['lo']} .. {real['hi']}, half-range {real['halfrange']:.2e}; spread by upper end: "
          + ", ".join(f"D <= {u}: {real[f'spread_{u}']:.2e} ({real[f'n_{u}']} fits)" for u in UPPERS))
    print("calibration (seed 1): offsets " + ", ".join(f"{p} {x:+.2e}" for p, x in zip(GRADED, offs)) + f"; o = {o:+.3e}; largest |offset - o| {dev:.2e}")
    print(f"bar B = {B_:.1e} (the old bar {OLD_BAR:.1e})")

    def grade(Bv, shift=0.0):
        fails = []
        for p in GRADED:
            for s in (2, 3):
                r = recs[(p, s)]
                g1 = r["lo_minus_L"] - shift <= 0 <= r["hi_minus_L"] - shift
                g2 = abs(r["centre_minus_L"] - o - shift) <= Bv
                if not (g1 and g2):
                    fails.append((p, s, "G1" if not g1 else "", "G2" if not g2 else ""))
        return fails

    for p in GRADED + ("T6",):
        for s in (1, 2, 3):
            r = recs.get((p, s))
            if r:
                print(f"  {p} seed {s}: range {r['lo_minus_L']:+.2e} .. {r['hi_minus_L']:+.2e}, centre - o - L {r['centre_minus_L'] - o:+.2e}, "
                      f"junk caught {r.get('junk_caught')}" + ("  (info)" if p == "T6" else ""))
    fails = grade(B_)
    print(f"held-out grading (ten runs): G1 and G2 hold in {10 - len(fails)} of 10" + (f"; fails {fails}" if fails else ""))
    k1 = bool(grade(B_, shift=2 * B_))
    k2 = bool(grade(B_ / 10))
    k4 = abs(recs[("T6big", 2)]["centre_minus_L"] - o) > B_
    k3a, _, k3b = selftest(quiet=True)
    print(f"controls: K1 (against L + 2B) fails: {k1}; K2 (B / 10) fails: {k2}; K3 grid checks pass: {k3a}, its mutations fire: {k3b}; "
          f"K4 (T6 at 1e-3, seed 2) fails G2: {k4}")
    controls = k1 and k2 and k3a and k3b and k4
    if not controls:
        print("VERDICT: VOID (a control did not fire)")
        return 1
    if fails or B_ >= OLD_BAR:
        v = "FAIL"
    elif B_ <= 7.5e-9:
        v = "PASS"
    else:
        v = "PARTIAL"
    print(f"VERDICT: {v}: B = {B_:.1e}, correction o = {o:+.3e}")
    if "json" in args:
        runs = {f"{p}_s{s}": {k: x for k, x in r.items() if k not in ("L", "lo", "hi")} for (p, s), r in sorted(recs.items())}
        json.dump({"verdict": v, "B": B_, "o": o, "largest_offset_deviation": dev, "real": {k: real[k] for k in real},
                   "heldout_fails": fails, "controls": {"K1": k1, "K2": k2, "K3_grid": k3a, "K3_mutations": k3b, "K4": k4}, "runs": runs},
                  open(args["json"], "w"), indent=1)
    centre = (mp.mpf(real["lo"]) + mp.mpf(real["hi"])) / 2
    print(f"  real centre {mp.nstr(centre, 12)}, less o: {mp.nstr(centre - mp.mpf(o), 12)} +- {B_:.1e}")
    return 0 if v in ("PASS", "PARTIAL") else 1


def grid_checks(extra_row=None):
    """[(label, ok)]: this window's D grid is the logged one, the old window's is its own, and the fingerprint reacts to a row more, a
    row less, the old window's rows, and not to a row above the end. extra_row puts one more row into the table before the grid is
    taken (a mutation, which must make the first check fail)"""
    table, _ = F.load_points()
    real = dict(table)
    if extra_row is not None:
        real[extra_row] = mp.mpf(0)
    got = P.grid_fingerprint(snapshot(real)[1])
    base = snapshot(table)[1]
    ne = lambda allD: P.grid_fingerprint(allD) != (GRID_N, GRID_SHA)  # noqa: E731
    return [(f"this window's D grid is the logged one: {got[0]} rows, {got[1]} (logged {GRID_N}, {GRID_SHA})", got == (GRID_N, GRID_SHA)),
            ("the old window's grid (D <= 61.03) is unchanged: " f"{P.GRID_N} rows, {P.GRID_SHA}",
             P.grid_fingerprint(B.load_snapshot(table, dsnap=B.DSNAP_OLD)[1]) == (P.GRID_N, P.GRID_SHA)),
            ("control: one row more inside the grid is seen", ne(sorted(base + [base[len(base) // 2] + 1e-6]))),
            ("control: one row less is seen", ne(base[:-1])),
            ("control: the old window's rows are another grid", ne(B.load_snapshot(table, dsnap=B.DSNAP_OLD)[1])),
            ("control: a row above the end changes nothing",
             P.grid_fingerprint(snapshot({**table, DSNAP + 1: mp.mpf(0)})[1]) == (GRID_N, GRID_SHA))]


def selftest(quiet=False):
    """(the grid checks pass, the logged grid, the controls fire): the controls are the last four checks"""
    ck = grid_checks()
    if not quiet:
        for label, ok in ck:
            print(f"{'ok  ' if ok else 'FAIL'} {label}")
    mut = not all(ok for _, ok in grid_checks(extra_row=40.123456))
    if not quiet:
        print(f"{'ok  ' if mut else 'FAIL'} mutation: one extra row (D = 40.123456) in the table makes the grid check fail")
    return all(ok for _, ok in ck), None, all(ok for _, ok in ck[2:]) and mut


def main():
    mp.mp.dps = P.DPS
    cmd = pos[0] if pos else ""
    if cmd == "selftest":
        ok, _, mut = selftest()
        sys.exit(0 if ok and mut else 1)
    if cmd == "verdict":
        sys.exit(verdict(args["out"]))
    if cmd == "run" and len(pos) == 3:
        rec = run(pos[1], int(pos[2]))
        out = args.get("out", ".")
        os.makedirs(out, exist_ok=True)
        json.dump(rec, open(os.path.join(out, f"{pos[1]}_s{pos[2]}.json"), "w"), indent=1)
        print(json.dumps({k: v for k, v in rec.items() if k not in ("L", "lo", "hi")}))
        return
    print(__doc__)
    sys.exit(2)


if __name__ == "__main__":
    main()
