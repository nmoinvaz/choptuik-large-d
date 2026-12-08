#!/usr/bin/env python3
"""#1153 step 4: one CSV row per tilted solve of a raw folder (the folder's pilot.py result files).

    python3 delta_csv.py DIR SERIES.csv OUT.csv [--selftest [--mutate=probe|role|build|sigma]]

DIR holds pilot.py's `<tag>_D<D>_M<M>.json` results; SERIES.csv is I1153-mac/p3/pilot_predictions.csv (its M512 rows are the
series' values; a result without `final`, from P1, takes gap_min from its jsonl's last row). Rows: every solve and every --replan run (kind solve, replan, or replan_coarse for a --tol_step above 1e-20,
the replan control), at its D and M. Not rows: the `probe*` runs (--it_max 0, no solve), the `startonly*` copies of runs
that ended on their start (no call), the `mqs*` builds of a start state (march_rn.py: `converged` null, no call) and the
--mutate=nochart control (it never produces a Delta). Columns:
  D, M, run (the result's file stem), kind, converged, reason, role, Delta (every digit of the stored hi + lo words), Delta_err,
  F (the final max |F|), newton_steps, tilted_steps (the plan used), own_plan_steps (the converged state's own plan), margin_min, gap_min,
  series_Delta (the M512 row at D), series_tail_est, Delta_minus_series, Delta384_minus_Delta320 (on both rows of a pair of
  the same kind at the same D), sigma, sigma_kind, wall_s, rev.
sigma with sigma_kind model3x (the column pair of I1206-mac/step1/tilted_points.csv) is a model and no measurement: sigma(D) = 3 exp(a
+ b D), the tilted points' fit with a and b below, which reproduces that file's eight model3x values to 1.5e-7 and which the rows
below D 3.031 extrapolate unchecked.
role is converged (the run's --tol at most 1e-20: the floor or 1e-28), feeder (converged to a --tol above 1e-20, a state that
only feeds the next predictor) or unconverged. Delta_err is the Delta shift one more Newton call would make, to first order:
the |dDelta|/|F before it| (Delta's gain) of the last call that began at |F| >= 1e-16, times the final |F|; each row has
its own, from its own jsonl, and blank when no call began at |F| >= 1e-16. A feeder's is about 1e-15, a converged row's
about 1e-30.
--selftest builds planted result files, checks the rows, and exits 1 when a check fails; --mutate=probe keeps the probe runs
as rows, so the row count check then fails, and --mutate=role labels every converged row converged, so the role check fails.
"""
import csv
import glob
import json
import math
import os
import re
import sys
import tempfile
from decimal import Decimal, getcontext

getcontext().prec = 50
COLS = ["D", "M", "run", "kind", "converged", "reason", "role", "Delta", "Delta_err", "F", "newton_steps", "tilted_steps", "own_plan_steps",
        "margin_min", "gap_min", "series_Delta", "series_tail_est", "Delta_minus_series", "Delta384_minus_Delta320",
        "sigma", "sigma_kind", "wall_s", "rev"]
SIGMA_A, SIGMA_B = 669.5437758564784, -227.57986489508423


def sigma_model(D, mutate=""):
    return 3 * math.exp(SIGMA_A + (SIGMA_B + (1e-4 if mutate == "sigma" else 0)) * D)


def series_of(path):
    with open(path) as f:
        return {r["D"]: (r["Delta"], r["tail_est"]) for r in csv.DictReader(f) if r["series"] == "M512"}


def kind_of(res):
    if not res.get("replan"):
        return "solve"
    return "replan" if res["tol_step"] <= 1e-20 else "replan_coarse"


def role_of(res, mutate=""):
    if not res["converged"]:
        return "unconverged"
    return "converged" if res.get("tol", 1e-28) <= 1e-20 or mutate == "role" else "feeder"


def err_of(jsonl):
    """the Delta shift one more call would make: |dDelta| / |F before| of the last call that began above the floor's noise
    (|F| >= 1e-16), times the final |F|; None without such a call"""
    rows = [json.loads(ln) for ln in open(jsonl) if ln.strip()] if os.path.exists(jsonl) else []
    for i in range(len(rows) - 1, 0, -1):
        if rows[i - 1]["F"] >= 1e-16:
            gain = abs(Decimal(rows[i]["Delta_str"]) - Decimal(rows[i - 1]["Delta_str"])) / Decimal(rows[i - 1]["F"])
            return gain * Decimal(rows[-1]["F"])
    return None


def rows_of(d, series, keep_probe=False, mutate="", keep_build=False):
    rows = []
    for p in sorted(glob.glob(os.path.join(d, "*_D*_M*.json"))):
        stem = os.path.basename(p)[:-len(".json")]
        m = re.fullmatch(r"(?P<tag>.+?)(?P<nochart>_nochart)?_D[0-9.]+_M\d+", stem)
        if not m or (m["tag"].startswith(("probe", "startonly")) and not keep_probe) or m["nochart"]:
            continue
        r = json.load(open(p))
        if r.get("converged") is None and not keep_build:  # a build of a start state: no call, no Delta
            continue
        if "final" not in r:  # the P1 results predate it: the last state's row of the jsonl
            last = [json.loads(ln) for ln in open(p[:-len(".json")] + ".jsonl") if ln.strip()][-1]
            r["final"] = dict(gap_min=last["gap_min"])
        if r.get("mutate", "none") != "none":
            continue
        Ds = repr(float(r["D"]))
        ser, tail = series.get(Ds, (None, None))
        err = err_of(p[:-len(".json")] + ".jsonl")
        rows.append(dict(D=Ds, M=r["M"], run=stem, kind=kind_of(r), converged=r["converged"], reason=r["reason"],
                         role=role_of(r, mutate), Delta=r["Delta_str"], Delta_err="" if err is None else f"{err:.1e}", F=r["F"], newton_steps=r["steps_taken"], tilted_steps=r["steps_tilted"],
                         own_plan_steps=r.get("own_plan_steps"), margin_min=r["margin_min"], gap_min=r["final"]["gap_min"],
                         series_Delta=ser, series_tail_est=tail,
                         Delta_minus_series="" if ser is None else f"{Decimal(r['Delta_str']) - Decimal(ser):.6e}",
                         Delta384_minus_Delta320="",
                         sigma=f"{sigma_model(float(r['D']), mutate):.6e}", sigma_kind="model3x", wall_s=r["wall_s"], rev=r.get("rev")))
    by = {(r["D"], r["kind"], r["M"]): r for r in rows}
    for (D, kind, M), r in by.items():
        if M == 384 and (D, kind, 320) in by:
            diff = f"{Decimal(r['Delta']) - Decimal(by[(D, kind, 320)]['Delta']):.6e}"
            r["Delta384_minus_Delta320"] = by[(D, kind, 320)]["Delta384_minus_Delta320"] = diff
    return sorted(rows, key=lambda r: (-float(r["D"]), r["kind"], r["M"]))


def s_role(rows, run):
    return next(r["role"] for r in rows if r["run"] == run)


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
        json.dump(dict(D=3.02, M=320, converged=None, reason=None, mutate="none", Delta_str="2.2", final=dict(gap_min=0.0), F=1.0,
                       steps_taken=0, steps_tilted=1, margin_min=1e-3, wall_s=1.0), open(os.path.join(d, "mqs_D3.0200_M320.json"), "w"))
        put("probe_D3.0300_M320", D=3.03, M=320, Delta_str="2.3132683073560", converged=False, reason="it_max")
        put("pilot_nochart_D3.043150_M320", D=3.04315, M=320, Delta_str="2.4315907418847", mutate="nochart", converged=False)
        put("p5x_D3.0350_M320", D=3.035, M=320, Delta_str="2.3611338646", tol=1e-12, reason="tol")
        put("p5x_D3.0325_M320", D=3.0325, M=320, Delta_str="2.3376981110", reason="floor")
        put("startonly_r2_p5x_D3.0350_M320", D=3.035, M=320, Delta_str="2.3611338646", converged=False, reason="start")
        for name, dF, F in (("p5x_D3.0350_M320", 1e-9, 5e-14), ("p5x_D3.0325_M320", 1e-9, 4e-29)):
            rows_j = [dict(it=0, F=0.09, Delta_str="2.4"), dict(it=1, F=dF, Delta_str="2.3611338646"),
                      dict(it=2, F=F, Delta_str=str(Decimal("2.3611338646") + Decimal("2e-11")))]
            if name.endswith("0325_M320"):  # a last call at the floor, whose shift is noise and not the gain
                rows_j.append(dict(it=3, F=3e-29, Delta_str=rows_j[-1]["Delta_str"]))
            open(os.path.join(d, name + ".jsonl"), "w").write("\n".join(json.dumps(x) for x in rows_j) + "\n")
        series = {"3.0425": ("2.426271035955", "1e-12")}
        rows = rows_of(d, series, keep_probe=mutate == "probe", mutate=mutate if mutate in ("role", "sigma") else "",
                       keep_build=mutate == "build")
        feeder = next(r for r in rows if r["run"] == "p5x_D3.0350_M320")
        floor = next(r for r in rows if r["run"] == "p5x_D3.0325_M320")
        want = [("row count (the probe, the startonly copy, the mqs build and the nochart control are not rows)", len(rows), 7),
                ("kinds", sorted(r["kind"] for r in rows), ["replan", "replan_coarse"] + ["solve"] * 5),
                ("roles: a --tol 1e-12 result is a feeder, a floor result and an older result without tol are converged",
                 (feeder["role"], floor["role"], s_role(rows, "pilot_D3.0425_M320")), ("feeder", "converged", "converged")),
                ("the feeder's err is |dDelta|/|F before| x |F| = 2e-11/1e-9 x 5e-14", feeder["Delta_err"], "1.0e-15"),
                ("the floor row's err takes the gain of the last call above the floor: 2e-11/1e-9 x 3e-29", floor["Delta_err"], "6.0e-31"),
                ("a result without a jsonl has no err", next(r for r in rows if r["run"] == "pilot_D3.0425_M320")["Delta_err"], "")]
        s384 = next(r for r in rows if r["run"] == "pilot_D3.0425_M384")
        s320 = next(r for r in rows if r["run"] == "pilot_D3.0425_M320")
        want += [("M difference on both rows of the pair", (s384["Delta384_minus_Delta320"], s320["Delta384_minus_Delta320"]),
                  ("-1.164000e-10",) * 2),
                 ("Delta minus series", s320["Delta_minus_series"], "1.122000e-10"),
                 ("sigma at D 3.022 and 3.028 (the values quoted with those rows), and its kind",
                  (f"{sigma_model(3.022, mutate):.6e}", f"{sigma_model(3.028, mutate):.6e}", s320["sigma_kind"]),
                  ("3.731153e-08", "9.524078e-09", "model3x")),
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
