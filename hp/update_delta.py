#!/usr/bin/env python3
"""Rebuild every Delta table from the raw-data repository and check the master table, in one command. The tables are
updated after every new result.

    cd hp && python3 update_delta.py RAWDIR

The steps, in order:
0. raw_sources.py check --raw=RAWDIR: every raw-data folder of data/raw_sources.csv is in the raw-data repository's
   origin/main and, where it is not overlaid, in the commit hp/pinned_raw.sh pins; it lists the lift, relayout and tilted
   folders there that no row names. Its controls --mutate=missing and --mutate=unregister run with those of step 6.
1. export_qd.py RAWDIR writes data/delta_qd.csv.
2. export_lowD.py --raw RAWDIR writes data/delta_dd_lowD.csv and data/gamma_tau_lowD.csv (gamma on the tau-mapped
   grid, #1094).
3. export_dd.py --raw RAWDIR writes data/delta_dd.csv, which takes the low-D rows.
3b. freezing_cut.py RAWDIR writes data/freezing_cut.csv, the freezing cut's size at D 68.0, 70.114552 and 73.0 from the
   records of I1176-dh170 (#1176), which export_delta_all.py adds to the err of the qd and pinned rows of D 67.7 to 73.3.
3c. kf21_rows.py RAWDIR writes data/delta_kf21.csv, the kfreeze 21 polishes of the qd rows of D 67.74 to 73.0 and the
   polish of the one-step pinned row D 73.1 (#1176), which export_delta_all.py takes into the qd and pinned rows.
4. export_delta_all.py RAWDIR writes data/delta_all.csv, its companion data/delta_err_terms.csv (the err_terms columns, #1178) and data/delta_fits.csv.
4b. track_c.py csv writes data/delta_series.csv, track C's 1/n series fitted on the rows up to D 245.64 (#804), and
   export_delta_all.py RAWDIR runs again, so the table takes its series rows.
5. export_delta_all.py --verify checks the master table, the series rows and the weak pivot's coverage (#806).
6. Each --mutate control runs and must fail by its check (one per kind, and held, frontier and t85 for the chains'
   checks, fits, fits_table and half for the error bar over the held fit's degree, pinned_qd, gap, neighbours and
   cross for the pinned rows' rules, qd_neighbours, dm_neighbours and one_sided for the rules of the qd rows with one
   start and the low-D rows at one M, series for the series rows, weak_pivot, K halved, for the weak pivot's err,
   tau_gamma for the tau-mapped gamma's rows, cut_back and cut_pinned for the freezing cut in the kfreeze 21 and pinned rows'
   err, kf21 and onestep for the kfreeze 21 rows' value and the one-step rows' label, and unconverged for the dd rows' own
   unconverged step (#1178 M4), columns, missing and companion for the err_terms columns of #1178 section 6 (a term ten times as
   large, a missing entry dropped, the companion's first row dropped); freezing_cut.py --verify --mutate=point and kf21_rows.py --verify --mutate=point for the two
   tables' own checks).
   A kind with no rows has nothing to mutate, and its control is reported as skipped.
   The master table is then restored and verified again.
6b. err_classes.py repoint --write moves each line that data/err_kinds.csv cites to the line of its file that holds the
   anchor, and stops the run when an anchor is gone or two lines that hold it are equally near. Then err_classes.py check:
   every err_kind of the table has a class (data/err_kinds.csv, #1178), every row's err_terms columns
   add up to its err and carry each term's class (C10-C13: C13 pairs delta_all.csv with its companion), and its controls (err_classes.py controls: each --mutate must
   fail, on the check it targets).
6b'. export_gamma.py --verify: data/gamma_all.csv (gamma with the terms its error is formed from, #1178 section 6b) is what its
   sources give, its controls --mutate=terms, missing, gamma and drop must fail, and err_classes.py check --table
   data/gamma_all.csv passes. It needs no raw-data clone.
6c. export_lowD.py --verify_picks: no low-D value rests on a record whose series tail is above TAIL_MAX (a node set too short
   for M, which the solve's |F| does not see; #1178 E2), and its control --mutate=pick (the smaller |F| whatever the node
   layout) must fail.
7. export_delta_all.py --interp_check checks the interpolation of the comparison fits at D 173, 174 and 186 to 191, and
   its control --mutate=interp must fail.
7b. export_delta_all.py --lam_screen screens the chain_fit backbone's gauge rate (#637; past D 250.46 against each
   state's stored prediction, #787), and its controls --mutate=lam and --mutate=lam_pred must fail.
8. compare_published.py writes data/delta_published_compare.csv, every published value against ours.
9. compare_gamma_published.py writes data/gamma_published_compare.csv, the published gamma and Delta below D = 14
   against ours (#620), whose check in check_numbers.py fails once our values move by more than 1e-10.
10. ../make_all_values.py writes all_values.csv, every value of the tables above in one file.

It prints each table's row count before and after, and the master table's new and changed rows. It exits 1 if a step
fails, a control passes or a row is gone (other than rows that chain_fit replaces). A low-D task with new points must
first be added to data/raw_sources.csv (raw_sources.py add), and the counts quoted in notes/QUAD_DOUBLE.md 13.25 are
updated by hand.
"""
import csv
import os
import subprocess
import sys

from export_delta_all import COLS, fit_span, replaced

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
TABLES = ["freezing_cut.csv", "delta_kf21.csv", "delta_qd.csv", "delta_dd_lowD.csv", "gamma_tau_lowD.csv", "delta_dd.csv", "delta_all.csv", "delta_err_terms.csv", "delta_fits.csv",
          "delta_series.csv"]


def rows(name):
    p = os.path.join(DATA, name)
    if not os.path.exists(p):
        return {}
    with open(p, newline="") as f:
        return {r[0]: r for r in list(csv.reader(f))[1:] if r}


def run(args, expect=0):
    r = subprocess.run([sys.executable] + args, cwd=HERE, capture_output=True, text=True)
    last = (r.stdout.strip().splitlines() or [""])[-1]
    # a control fails by its check (exit 1 after the verify line), not by a crash; exit 2 is a kind with no rows
    skip = expect == 1 and r.returncode == 2
    ok = (r.returncode == 0) if expect == 0 else (skip or (r.returncode == 1 and last.startswith("verify:")))
    tag = "skip" if skip else "ok  " if ok else "FAIL"
    print(f"  {tag} {' '.join(args)}: exit {r.returncode}; {last[:110]}", flush=True)
    if not ok:
        sys.stderr.write(r.stdout[-2000:] + r.stderr[-2000:])
    return ok


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    raw = os.path.abspath(sys.argv[1])
    before = {t: rows(t) for t in TABLES}
    ok = True
    print("exports:", flush=True)
    ok &= run(["raw_sources.py", "check", f"--raw={raw}"])
    ok &= run(["export_qd.py", raw])
    ok &= run(["export_lowD.py", "--raw", raw])
    ok &= run(["export_dd.py", "--raw", raw])
    ok &= run(["freezing_cut.py", raw])
    ok &= run(["kf21_rows.py", raw])
    ok &= run(["export_delta_all.py", raw])
    ok &= run(["track_c.py", "csv"])
    ok &= run(["export_delta_all.py", raw])
    if not ok:
        return 1
    master = os.path.join(DATA, "delta_all.csv")
    companion = os.path.join(DATA, "delta_err_terms.csv")
    with open(master, "rb") as f:
        built = f.read()
    with open(companion, "rb") as f:
        built_companion = f.read()
    print("checks of the master table:", flush=True)
    for m in ("missing", "unregister"):
        ok &= run(["raw_sources.py", "check", f"--raw={raw}", f"--mutate={m}"], expect=1)
    ok &= run(["freezing_cut.py", raw, "--verify"])
    ok &= run(["freezing_cut.py", raw, "--mutate=point"], expect=1)
    ok &= run(["kf21_rows.py", raw, "--verify"])
    ok &= run(["kf21_rows.py", raw, "--mutate=point"], expect=1)
    ok &= run(["export_delta_all.py", raw, "--verify"])
    for m in ("dd", "qd", "pinned", "pinned_qd", "gap", "neighbours", "cross", "chain_fit", "chain", "held", "frontier",
              "projector", "t85", "fits", "fits_table", "half", "qd_neighbours", "dm_neighbours", "one_sided",
              "direct", "series", "weak_pivot", "M", "seconds", "Delta", "tau_gamma", "cut_back", "cut_pinned", "kf21", "onestep", "unconverged",
              "columns", "missing", "companion", "ladder_fit", "ladder_D", "rank", "replaced_file"):
        ok &= run(["export_delta_all.py", raw, "--verify", f"--mutate={m}"], expect=1)
    with open(master, "wb") as f:
        f.write(built)
    with open(companion, "wb") as f:
        f.write(built_companion)
    ok &= run(["export_delta_all.py", raw, "--verify"])
    # every err_kind has a class (bound, estimator or cross-check) that rests on a cited line; each control must fail
    ok &= run(["err_classes.py", "repoint", "--write"])     # the cited lines follow code that moved
    ok &= run(["err_classes.py", "check"])
    ok &= run(["err_classes.py", "controls"])     # every --mutate must fail, each on the check it targets
    ok &= run(["export_gamma.py", "--verify"])
    for m in ("terms", "missing", "gamma", "drop"):
        ok &= run(["export_gamma.py", "--verify", f"--mutate={m}"], expect=1)
    ok &= run(["err_classes.py", "check", "--table=data/gamma_all.csv"])
    ok &= run(["export_lowD.py", "--raw", raw, "--verify_picks"])
    ok &= run(["export_lowD.py", "--raw", raw, "--mutate=pick"], expect=1)
    ok &= run(["export_delta_all.py", raw, "--interp_check"])
    ok &= run(["export_delta_all.py", raw, "--interp_check", "--mutate=interp"], expect=1)
    ok &= run(["export_delta_all.py", raw, "--lam_screen"])
    ok &= run(["export_delta_all.py", raw, "--lam_screen", "--mutate=lam"], expect=1)
    ok &= run(["export_delta_all.py", raw, "--lam_screen", "--mutate=lam_pred"], expect=1)
    ok &= run(["compare_published.py"])
    ok &= run(["compare_gamma_published.py"])
    ok &= run([os.path.join("..", "make_all_values.py")])
    print("tables:", flush=True)
    for t in TABLES:
        b, a = before[t], rows(t)
        new = sorted(set(a) - set(b), key=float)
        changed = [k for k in a if k in b and a[k] != b[k]]
        gone = [k for k in b if k not in a]
        # rows that chain_fit replaces (export_delta_all.py), the old ones staying in git history
        span = fit_span([dict(zip(COLS, a[k])) for k in a]) if t == "delta_all.csv" else None
        repl = [k for k in gone if span and replaced(dict(zip(COLS, b[k])), span)]
        print(f"  {t}: {len(b)} -> {len(a)} rows, {len(new)} new, {len(changed)} changed, {len(gone)} gone"
              + (f" ({len(repl)} rows replaced by chain_fit)" if repl else "")
              + (f"; new D {new[0]}..{new[-1]}" if new else ""), flush=True)
        ok &= len(gone) == len(repl)
    print("done" if ok else "FAILED", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
