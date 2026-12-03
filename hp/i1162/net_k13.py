#!/usr/bin/env python3
"""#1162 step 4: net movement of p1's harmonic 13 and of Delta over a tail, beside the logged outer-0 step.

    python3 -I net_k13.py --raw=../../../choptuik-large-d-raw-i1162 --tails=work_tails.csv [--out=net_k13]

Reads the start and released state of each tail (work.TAIL_SPEC) and the outer-0 row of work_tails.csv. Writes <out>.csv.
Harmonic 13's (a, b) are in the fit's scaled units (times sqrt(n)); native is that over sqrt(n), the units of the solver's
state and so of the logged step. D 10000 and D 20000 start from the patched state; the D 32000 and D 50000 copies stored
here are the unpatched M 32 resample, so their k13 rows are not the start the run used. D 10000 and D 20000 are released
through h23; D 20000's h15 took one outer step. Also writes <out>_inner.csv: for each h13 outer step, whether its inner solve
converged or stopped at its floor, its residual, the step's lam (1 is a full step) and the state's Delta after the
step minus the released Delta (the jsonl keeps 40 digits). Exit 0 once the CSVs are written.
"""
import csv
import json
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as cm  # noqa: E402
import fit  # noqa: E402
import work  # noqa: E402

mp.mp.dps = 160
K13 = 13


def opt(name, default=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{name}="):
            return a.split("=", 1)[1]
    return default


def main():
    raw = opt("raw")
    tails = opt("tails", "work_tails.csv")
    out = opt("out", "net_k13")
    outer0 = {}
    for r in csv.DictReader(open(tails)):
        if r["harm"] == "13" and r["outer"] == "0" and r["step_or_check"] == "step":
            outer0[r["D"]] = r
    rows = []
    released_delta = {}
    for sp in work.TAIL_SPEC:
        a, b = work.load_state(raw, sp["start"], sp["D"]), work.load_state(raw, sp["released"], sp["D"])
        fit.add_harmonics([a, b])
        g = fit.block_slices(a["M"], a["K"])
        sq = mp.sqrt(a["n"])
        dk = max(abs(x - y) for x, y in zip(a["ck"][K13], b["ck"][K13]))
        dD = abs(fit.values(a, "Delta", g)[0] - fit.values(b, "Delta", g)[0])
        released_delta[int(float(sp["D"]))] = fit.values(b, "Delta", g)[0]
        r0 = outer0[str(int(float(sp["D"])))]
        step, pend = float(r0["dh"]), abs(float(r0["dDelta"]))
        rows.append(dict(D=int(float(sp["D"])), start_patched="yes" if a["meta"].get("held") else "no (M 32 values)",
                         k13_value_scaled=mp.nstr(max(abs(x) for x in b["ck"][K13]), 6),
                         k13_net_scaled=mp.nstr(dk, 4), k13_net_native=mp.nstr(dk / sq, 4),
                         step_outer0=f"{step:.4e}", step_over_net_native=mp.nstr(step / (dk / sq), 3),
                         delta_net=mp.nstr(dD, 4), pending_dDelta_outer0=f"{pend:.4e}",
                         pending_over_delta_net=mp.nstr(pend / dD, 3)))
    with open(f"{out}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(" ".join(f"{k}={v}" for k, v in r.items()))
    inner = []
    for sp in work.TAIL_SPEC:
        for path, shift in sp["jsonl"]:
            for line in open(os.path.join(raw, path)):
                r = json.loads(line)
                if r.get("harm") != 13 or "trials" not in r:
                    continue
                t = r["trials"][-1]
                D = int(float(sp["D"]))
                inner.append(dict(D=D, outer=r["outer"] + shift, accepted=r["accepted"], lam=r["lam"],
                                  delta_minus_released=mp.nstr(mp.mpf(r["Delta"]) - released_delta[D], 4),
                                  inner_conv=t["inner_conv"], inner_floor=t["inner_floor"], inner_steps=t["inner_steps"],
                                  inner_F=f"{t['inner_F']:.3e}", dh=f"{r['dh']:.4e}"))
    with open(f"{out}_inner.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(inner[0]))
        w.writeheader()
        w.writerows(inner)
    for r in inner:
        print(" ".join(f"{k}={v}" for k, v in r.items()))


if __name__ == "__main__":
    main()
