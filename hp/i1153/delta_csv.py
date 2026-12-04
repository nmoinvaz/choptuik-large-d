#!/usr/bin/env python3
"""#1153 step 4: one CSV row per tilted solve of a raw folder (the folder's pilot.py result files).

    python3 delta_csv.py DIR SERIES.csv OUT.csv [--selftest [--mutate=probe]]

DIR holds pilot.py's `<tag>_D<D>_M<M>.json` results; SERIES.csv is I1153-mac/p3/pilot_predictions.csv (its M512 rows are the
series' values; a result without `final`, from P1, takes gap_min from its jsonl's last row). Rows: every solve and every --replan run (kind solve, replan, or replan_coarse for a --tol_step above 1e-20,
the replan control), at its D and M. Not rows: the `probe*` runs (--it_max 0, no solve) and the --mutate=nochart control (it
never produces a Delta). Columns:
  D, M, run (the result's file stem), kind, converged, reason, Delta (every digit of the stored hi + lo words), F (the final
  max |F|), newton_steps, tilted_steps (the plan used), own_plan_steps (the converged state's own plan), margin_min, gap_min,
  series_Delta (the M512 row at D), series_tail_est, Delta_minus_series, Delta384_minus_Delta320 (on both rows of a pair of
  the same kind at the same D), wall_s, rev.
--selftest builds planted result files, checks the rows, and exits 1 when a check fails; --mutate=probe keeps the probe runs
as rows, so the row count check then fails.
"""
import csv
import glob
import json
import os
import re
import sys
import tempfile
from decimal import Decimal, getcontext

getcontext().prec = 50
COLS = ["D", "M", "run", "kind", "converged", "reason", "Delta", "F", "newton_steps", "tilted_steps", "own_plan_steps",
        "margin_min", "gap_min", "series_Delta", "series_tail_est", "Delta_minus_series", "Delta384_minus_Delta320", "wall_s",
        "rev"]


def series_of(path):
    with open(path) as f:
        return {r["D"]: (r["Delta"], r["tail_est"]) for r in csv.DictReader(f) if r["series"] == "M512"}


def kind_of(res):
    if not res.get("replan"):
        return "solve"
    return "replan" if res["tol_step"] <= 1e-20 else "replan_coarse"


def rows_of(d, series, keep_probe=False):
    rows = []
    for p in sorted(glob.glob(os.path.join(d, "*_D*_M*.json"))):
        stem = os.path.basename(p)[:-len(".json")]
        m = re.fullmatch(r"(?P<tag>.+?)(?P<nochart>_nochart)?_D[0-9.]+_M\d+", stem)
        if not m or (m["tag"].startswith("probe") and not keep_probe) or m["nochart"]:
            continue
        r = json.load(open(p))
        if "final" not in r:  # the P1 results predate it: the last state's row of the jsonl
            last = [json.loads(ln) for ln in open(p[:-len(".json")] + ".jsonl") if ln.strip()][-1]
            r["final"] = dict(gap_min=last["gap_min"])
        if r.get("mutate", "none") != "none":
            continue
        Ds = repr(float(r["D"]))
        ser, tail = series.get(Ds, (None, None))
        rows.append(dict(D=Ds, M=r["M"], run=stem, kind=kind_of(r), converged=r["converged"], reason=r["reason"],
                         Delta=r["Delta_str"], F=r["F"], newton_steps=r["steps_taken"], tilted_steps=r["steps_tilted"],
                         own_plan_steps=r.get("own_plan_steps"), margin_min=r["margin_min"], gap_min=r["final"]["gap_min"],
                         series_Delta=ser, series_tail_est=tail,
                         Delta_minus_series="" if ser is None else f"{Decimal(r['Delta_str']) - Decimal(ser):.6e}",
                         Delta384_minus_Delta320="", wall_s=r["wall_s"], rev=r.get("rev")))
    by = {(r["D"], r["kind"], r["M"]): r for r in rows}
    for (D, kind, M), r in by.items():
        if M == 384 and (D, kind, 320) in by:
            diff = f"{Decimal(r['Delta']) - Decimal(by[(D, kind, 320)]['Delta']):.6e}"
            r["Delta384_minus_Delta320"] = by[(D, kind, 320)]["Delta384_minus_Delta320"] = diff
    return sorted(rows, key=lambda r: (-float(r["D"]), r["kind"], r["M"]))


def selftest(mutate):
    with tempfile.TemporaryDirectory() as d:
        base = dict(converged=True, reason="tol", F=1e-29, steps_taken=6, steps_tilted=1409, own_plan_steps=841, margin_min=1e-3,
                    final=dict(gap_min=-3e-5), wall_s=1.0, rev="x", mutate="none", tol_step=1e-30)

        def put(name, **kw):
            json.dump(dict(base, **kw), open(os.path.join(d, name + ".json"), "w"))
        put("pilot_D3.0425_M320", D=3.0425, M=320, Delta_str="2.4262710360672")
        put("pilot_D3.0425_M384", D=3.0425, M=384, Delta_str="2.4262710359508")
        put("pilot_D3.043150_M320", D=3.04315, M=320, Delta_str="2.4315907418847")
        put("replan_D3.0425_M320", D=3.0425, M=320, Delta_str="2.4262710360671", replan=True)
        put("replan_ctl_D3.0425_M320", D=3.0425, M=320, Delta_str="2.4262710300000", replan=True, tol_step=1e-6)
        put("probe_D3.0300_M320", D=3.03, M=320, Delta_str="2.3132683073560", converged=False, reason="it_max")
        put("pilot_nochart_D3.043150_M320", D=3.04315, M=320, Delta_str="2.4315907418847", mutate="nochart", converged=False)
        series = {"3.0425": ("2.426271035955", "1e-12")}
        rows = rows_of(d, series, keep_probe=mutate == "probe")
        want = [("row count (the probe and the nochart control are not rows)", len(rows), 5),
                ("kinds", sorted(r["kind"] for r in rows), ["replan", "replan_coarse", "solve", "solve", "solve"])]
        s384 = next(r for r in rows if r["run"] == "pilot_D3.0425_M384")
        s320 = next(r for r in rows if r["run"] == "pilot_D3.0425_M320")
        want += [("M difference on both rows of the pair", (s384["Delta384_minus_Delta320"], s320["Delta384_minus_Delta320"]),
                  ("-1.164000e-10",) * 2),
                 ("Delta minus series", s320["Delta_minus_series"], "1.122000e-10"),
                 ("D without a series row has blank columns", next(r for r in rows if r["D"] == "3.04315")["series_Delta"], None)]
        ok = True
        for name, got, exp in want:
            good = got == exp
            ok &= good
            print(f"{'ok  ' if good else 'FAIL'} {name}: {got} (expected {exp})")
        return ok


def main():
    if "--selftest" in sys.argv:
        sys.exit(0 if selftest(next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")) else 1)
    d, ser, out = sys.argv[1:4]
    rows = rows_of(d, series_of(ser))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, COLS)
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows in {out}")


if __name__ == "__main__":
    main()
