#!/usr/bin/env python3
"""#1095: the tables of record from the output of run_probes.sh OUT, written beside this script:
- probe_*.csv: copies of OUT's probe tables (ladder_fit.py probe --csv);
- shift_controls.csv: the shift controls of ladder_fit.py controls (OUT/controls_*.json) and the mutated controls'
  logs, one row per ladder and case;
- real_shift.csv: ladder_fit.py real on the 20 records, unmutated and with --mutate=shift and shift10
  (OUT/real_*.json, OUT/real_*.log).
Exit 1 when an expected file is missing.

    cd hp && python3 i1095/collate.py OUT
"""
import csv
import glob
import json
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LADDERS = {"X": ("1e-25", "2.7154"), "A": ("1e-23", "3.03"), "E20": ("1e-23", "2.96")}


def rc(log):
    """the exit code run_probes.sh appended to the log"""
    last = open(log).read().strip().splitlines()[-1]
    return int(last.split()[1])


def main():
    out = sys.argv[1]
    need = (["controls_%s.json" % k for k in LADDERS] + ["real_%s.json" % m for m in ("none", "shift", "shift10")]
            + ["control_lowdeg_A.log", "control_var_A.log", "probe_sqrt.csv", "probe_elog.csv"])
    miss = [f for f in need if not os.path.exists(os.path.join(out, f))]
    if miss:
        print("missing in %s: %s" % (out, ", ".join(miss)))
        sys.exit(1)
    for f in sorted(glob.glob(os.path.join(out, "probe_*.csv"))):
        shutil.copy(f, os.path.join(HERE, os.path.basename(f)))
    rows = []
    for lk, (sg, F) in LADDERS.items():
        J = json.load(open(os.path.join(out, "controls_%s.json" % lk)))
        code = rc(os.path.join(out, "controls_%s.log" % lk))
        b = J["base"]
        rows.append(dict(ladder=lk, sigma=sg, F=F, case="unmutated", seeds=10, fired=b["flagged_real"],
                         rule="real", by="", passed_outside_E="", err_over_E_max=b["ratio_max"], res_max="",
                         loo_max=b["loo_max"], controls_exit=code))
        s = J["shift"]
        rows.append(dict(ladder=lk, sigma=sg, F=F, case="+30 sigma at D 1000", seeds=10, fired=s["fired"],
                         rule="old (no quote, leave-one-out alarm, D 1000 dropped)", by="",
                         passed_outside_E=s["passed_wrong"], err_over_E_max="", res_max="", loo_max="",
                         controls_exit=code))
        rows.append(dict(ladder=lk, sigma=sg, F=F, case="+30 sigma at D 1000", seeds=10, fired=s["flagged_real"],
                         rule="real", by="", passed_outside_E="", err_over_E_max="", res_max="", loo_max="",
                         controls_exit=code))
        t = J["shift10"]
        seeds = [x for x in t["seeds"] if x is not None]
        rows.append(dict(ladder=lk, sigma=sg, F=F, case="+10 sigma at D 1000", seeds=10, fired=t["fired"], rule="real",
                         by=" ".join("%s %d" % (k, v) for k, v in t["by"].items() if v),
                         passed_outside_E=t["passed_wrong"],
                         err_over_E_max=max((x["err_over_E"] for x in seeds), default=""),
                         res_max=max((x["res_c"] for x in seeds), default=""),
                         loo_max=max((abs(x["loo"]) for x in seeds if x["loo"] is not None), default=""),
                         controls_exit=code))
        rows.append(dict(ladder=lk, sigma=sg, F=F, case="tight (E / 10)", seeds=J["base"]["quoted"],
                         fired=J["tight"]["fired"], rule="coverage", by="", passed_outside_E="", err_over_E_max="",
                         res_max="", loo_max="", controls_exit=code))
    for m in ("lowdeg", "var"):
        log = os.path.join(out, "control_%s_A.log" % m)
        line = [x for x in open(log) if x.startswith("mutation")][0]
        fired = int(line.split("fired in ")[1].split(" ")[0])
        rows.append(dict(ladder="A", sigma="1e-23", F="3.03", case="mutate=" + m, seeds=10, fired=fired,
                         rule="no quote or outside F E", by="", passed_outside_E="", err_over_E_max="", res_max="",
                         loo_max="", controls_exit=rc(log)))
    with open(os.path.join(HERE, "shift_controls.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: ("%.4g" % v if isinstance(v, float) else v) for k, v in r.items()})
    real = []
    for m in ("none", "shift", "shift10"):
        J = json.load(open(os.path.join(out, "real_%s.json" % m)))
        loo = [abs(z) for z in J["check_loo"].values() if z is not None]
        real.append(dict(mutate=m, Delta_inf=J["Delta_inf"], E=J["E"], h=J["h"], s=J["s"], D0=J["D0"],
                         central="%s lev %d K %d" % tuple(J["central"]), check1_max=J["check_max_resid"],
                         check2_max=max(loo), check2_unchecked=len(J["check_loo_unrun"]),
                         exit=rc(os.path.join(out, "real_%s.log" % m))))
    with open(os.path.join(HERE, "real_shift.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(real[0]))
        w.writeheader()
        for r in real:
            w.writerow({k: ("%.4g" % v if isinstance(v, float) else v) for k, v in r.items()})
    print("wrote shift_controls.csv (%d rows), real_shift.csv (%d rows) and %d probe tables to %s" % (
        len(rows), len(real), len(glob.glob(os.path.join(out, "probe_*.csv"))), HERE))


if __name__ == "__main__":
    main()
