#!/usr/bin/env python3
"""#1206 Amendment 10, step 2: the pass tables of the plants (a10_plants.py's JSONs) -> CSVs.

A D is a hit when fit_K48 and fit_K56 are finite and |fit_K48 - truth| <= 3 |fit_K56 - fit_K48|. A (plant, seed) passes under the pooled reading
when the hits are >= 90% of the 145 D of the three sets together (118 left out, 5 low-D, 22 ladder), under the per-set reading when each set has
>= 90%. A form passes when it passes every plant T1-T3 at every seed. The controls C2 and C3 (P with the term at 1e-10) must fail under the
pooled reading at every seed. R's m is the one of the passing R(m) with the smallest RMS of (fit_K48 - truth) / |spread| over the 118, all plants
and seeds pooled (a failed fit counts as infinite), ties to the smaller m.
    python3 a10_table.py [--dir DIR] [--out DIR] [--mutate truth10]
--mutate truth10 moves every truth by 10 |spread| before scoring: every form must then fail.
"""
import csv
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
arg = lambda k, d: sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d  # noqa: E731
DIR = arg("--dir", os.path.join(HERE, "..", "a10", "plants"))
OUT = arg("--out", os.path.join(HERE, "..", "a10"))
MUT = arg("--mutate", None)
BAR, FRAC = 3.0, 0.9
SETS = ("loo", "low", "ladder")


def score(j):
    h, n, per, ratio = 0, 0, {}, None
    for k in SETS:
        e, s = np.array(j["sets"][k]["err"]), np.array(j["sets"][k]["spread"])
        if MUT == "truth10":
            e = e - 10 * np.abs(s)
        ok = np.isfinite(e) & np.isfinite(s) & (np.abs(e) <= BAR * np.abs(s))
        per[k] = float(ok.mean())
        h += int(ok.sum())
        n += len(ok)
        if k == "loo":
            with np.errstate(divide="ignore", invalid="ignore"):
                ratio = np.where(np.isfinite(e) & np.isfinite(s) & (s != 0), e / np.abs(s), np.inf)
    return h / n, per, ratio


def main():
    recs = []
    for fn in sorted(glob.glob(os.path.join(DIR, "*.json"))):
        j = json.load(open(fn))
        if j["noise"] != 1:
            continue
        pooled, per, ratio = score(j)
        i48, i56 = j["info48"], j["info56"]
        recs.append(dict(plant=j["plant"], seed=j["seed"], form=j["form"], pooled=pooled, **{f"frac_{k}": per[k] for k in SETS},
                         pass_pooled=pooled >= FRAC, pass_per_set=all(per[k] >= FRAC for k in SETS), loo_failed=j["sets"]["loo"]["failed"],
                         full_fail=int("error" in i48) + int("error" in i56),
                         sk_steps48=i48.get("steps", ""), sk_converged48=i48.get("converged", ""), sk_rel48=i48.get("rel", ""),
                         sk_steps56=i56.get("steps", ""), sk_converged56=i56.get("converged", ""), sk_rel56=i56.get("rel", ""),
                         rms_ratio_loo=float(np.sqrt(np.mean(ratio ** 2))), _ratio=ratio))
    os.makedirs(OUT, exist_ok=True)
    sfx = f"_{MUT}" if MUT else ""
    cols = [c for c in recs[0] if not c.startswith("_")]
    with open(os.path.join(OUT, f"plants_scores{sfx}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(recs)
    forms = sorted({r["form"] for r in recs if r["plant"] in ("T1", "T2", "T3")}, key=lambda s: (s[0] == "R", s))
    rows = []
    for fm in forms:
        rr = [r for r in recs if r["form"] == fm and r["plant"] in ("T1", "T2", "T3")]
        d = dict(form=fm, n_runs=len(rr), pass_pooled_all=all(r["pass_pooled"] for r in rr) and len(rr) == 9,
                 pass_per_set_all=all(r["pass_per_set"] for r in rr) and len(rr) == 9)
        for p in ("T1", "T2", "T3"):
            pr = [r for r in rr if r["plant"] == p]
            d[f"{p}_pooled_min"] = min((r["pooled"] for r in pr), default="")
            d[f"{p}_passes"] = sum(r["pass_pooled"] for r in pr)
        ratios = np.concatenate([r["_ratio"] for r in rr]) if rr else np.array([np.inf])
        d["rms_ratio_loo_all"] = float(np.sqrt(np.mean(ratios ** 2)))
        rows.append(d)
    with open(os.path.join(OUT, f"plants_forms{sfx}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    ctl = [r for r in recs if r["plant"] in ("C2", "C3")]
    with open(os.path.join(OUT, f"plants_controls{sfx}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, ["plant", "seed", "form", "pooled", "frac_loo", "frac_low", "frac_ladder", "pass_pooled", "fires"], extrasaction="ignore")
        w.writeheader()
        for r in ctl:
            w.writerow(dict(r, fires=not r["pass_pooled"]))
    print(f"{'form':6}{'T1':>14}{'T2':>14}{'T3':>14}  pooled-all  per-set-all  rms|r|(118)")
    for d in rows:
        print(f"{d['form']:6}" + "".join(f"{str(d[p + '_passes']) + '/3 ' + format(d[p + '_pooled_min'], '.2f'):>14}" for p in ("T1", "T2", "T3"))
              + f"  {str(d['pass_pooled_all']):10}  {str(d['pass_per_set_all']):11}  {d['rms_ratio_loo_all']:.3g}")
    for r in ctl:
        print(f"control {r['plant']} seed {r['seed']} {r['form']}: pooled {r['pooled']:.2f} (loo {r['frac_loo']:.2f}, low {r['frac_low']:.2f}, "
              f"ladder {r['frac_ladder']:.2f}) {'FIRES' if not r['pass_pooled'] else 'DOES NOT FIRE'}")
    passing = [d for d in rows if d["form"].startswith("R") and d["pass_pooled_all"]]
    if passing:
        best = min(passing, key=lambda d: (d["rms_ratio_loo_all"], int(d["form"][1:])))
        print("R passes with m in", [d["form"] for d in passing], "-> m =", best["form"][1:])
    else:
        print("no R(m) passes the plants")


if __name__ == "__main__":
    main()
