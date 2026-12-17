"""Issue #434's bar on one planted run: does the family's approximant spread match the real data's?

    python3 spread_verdict.py REAL_JSON PLANTED_JSON [--mutate=spread_x10|admit_minus5]

REAL_JSON is second_zero.py real's output (I203-mac/v2/real.json).  PLANTED_JSON is a second_zero.py planted output;
a real output there is read as one seed (the data as its own planted run, the control that must meet the bar).
Spread at a node: the half-range of the primary set's x1 (qhp, 21-23 coefficients, pooled), Re and Im separately, the
quantity #203 quotes as +-.  For the planted run, its median over the seeds, as in spread_compare.py (#214).
Admitted at a node: the approximants with ok (all 70 of lapl.run_node: 52 qhp, 18 Pade), per seed.
The bar is met when, at every node, real/planted lies in 1/3-3 for Re and for Im, and at least 66 of 70 are admitted
in every seed.  Exits 0 when it is met, 2 when not.
Also printed: the planted crossing error |w_c - w_p| per seed and its max (an estimator error under that family), and
the per-node |x1 error| of the primary medians.
Mutations (controls of the verdict itself; each must turn a met bar into exit 2): spread_x10 multiplies the planted
half-ranges by 10, admit_minus5 counts 5 fewer admitted at every node and seed.
"""
import json
import statistics
import sys

WS = ["1.09", "1.10", "1.11"]
LO, HI = 1 / 3, 3.0
MIN_ADMIT, N_ALL = 66, 70


def seeds_of(a):
    """{seed: result} of a planted output; a real output is one seed"""
    return a["seeds"] if "seeds" in a else {"real": a}


def half_ranges(res, w):
    q = res["primary"]["node"][w] if res["primary"]["n"] else None
    return (q["re_half_range"], q["im_half_range"]) if q else (float("nan"), float("nan"))


def main(argv):
    mutate = None
    args = []
    for a in argv[1:]:
        if a.startswith("--mutate="):
            mutate = a.split("=", 1)[1]
            if mutate not in ("spread_x10", "admit_minus5"):
                raise SystemExit(f"unknown mutation {mutate}")
        else:
            args.append(a)
    real = json.load(open(args[0]))
    pl = json.load(open(args[1]))
    seeds = seeds_of(pl)
    scale = 10.0 if mutate == "spread_x10" else 1.0
    drop = 5 if mutate == "admit_minus5" else 0
    print(f"planted: {args[1]}: family {pl.get('family', 'real data')}, w_p {pl.get('wp')}, noise {pl.get('noise')}, "
          f"seeds {','.join(str(s) for s in seeds)}" + (f"; MUTATED: {mutate}" if mutate else ""))
    print("| node | real Re, Im | planted Re, Im (median over seeds) | real/planted Re, Im | admitted min/median/max "
          "| in band | admitted >= 66 |")
    print("|---|---|---|---|---|---|---|")
    ok_all = True
    for i, w in enumerate(WS):
        rr, ri = half_ranges(real, w)
        hr = [half_ranges(r, w) for r in seeds.values()]
        pre = statistics.median(x[0] for x in hr) * scale
        pim = statistics.median(x[1] for x in hr) * scale
        rat = (rr / pre if pre > 0 else float("inf"), ri / pim if pim > 0 else float("inf"))
        band = all(LO <= x <= HI for x in rat)
        adm = [sum(1 for r in res["nodes"][i] if r.get("ok")) - drop for res in seeds.values()]
        assert all(len(res["nodes"][i]) == N_ALL for res in seeds.values()), "expected 70 approximants per node"
        aok = min(adm) >= MIN_ADMIT
        ok_all &= band and aok
        print(f"| {w} | {rr:.1e}, {ri:.1e} | {pre:.1e}, {pim:.1e} | {rat[0]:.3g}, {rat[1]:.3g} | "
              f"{min(adm)}/{statistics.median(adm):g}/{max(adm)} of {N_ALL} | {band} | {aok} |")
    if "wp" in pl:
        wp = pl["wp"]
        errs = []
        for s, res in seeds.items():
            p = res["primary"]
            errs.append(abs(p["cross"] - wp) if "cross" in p else float("inf"))
        print(f"crossing error |w_c - w_p| per seed: " + ", ".join(f"{e:.1e}" for e in errs)
              + f"; max {max(errs):.2e}")
        for w in WS:
            t = pl["truth"][w]
            xe = [abs(complex(r["primary"]["node"][w]["re"] - t[0], r["primary"]["node"][w]["im"] - t[1]))
                  for r in seeds.values() if r["primary"]["n"]]
            if xe:
                print(f"  |x1 error| at {w}: max {max(xe):.1e}, median {statistics.median(xe):.1e}")
    print(f"bar (real/planted in {LO:.3g}-{HI:g} at every node, Re and Im; >= {MIN_ADMIT} of {N_ALL} admitted at "
          f"every node and seed): {'MET' if ok_all else 'not met'}")
    return 0 if ok_all else 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
