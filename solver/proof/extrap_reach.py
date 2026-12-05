#!/usr/bin/env python3
"""Does a number of check_numbers.py read hp/export_delta_all.py's extrapolate_fits? The control of float64_audit_table.py's EXCLUDE of it
and of the table's claim that a check carries it (#1185).

extrapolate_fits fits np.polyfit(D, log err, 1) to the last EXTRAP_N chain_fit rows that have a fits term and sets the err of the chain_fit
rows past the comparison chains' frontier from it. The audit finds that call at 4.2e-13 and the table builder pools it into every check whose
producer is export_delta_all.py. This script moves the fit and reads which items of check_numbers.py move.

    python3 solver/proof/extrap_reach.py SCRATCH RAW [--check=NAME] [--keep]
        SCRATCH   a git worktree of this repository (git worktree add --detach SCRATCH HEAD) whose hp/data tables it rewrites and restores
        RAW       the pinned raw tree (bash hp/pinned_raw.sh <raw clone> <dest>), from which export_delta_all.py rebuilds the tables
        --check   checks, comma separated, whose items must not move, besides the checks whose rows in SCRATCH's data/float64_audit.csv say
                  "left out of the path: extrapolate_fits"; --keep leaves the last variant's tables in SCRATCH

Variants, each: the tables rewritten by export_delta_all.py (no --verify) with the fit's (slope, intercept) changed, then every item of every
check read back (float64_audit_table.py --items):
    base      unchanged: the tables must equal the committed ones
    eps       both coefficients times 1 + 1e-9 (2400 times the audited error): no item of any check may move
    half      both coefficients times 0.5: the err of the rows moves, and no item of any check may move
    control   intercept + 14, the rows' err times 1.2e6: an item of a check that reads the rows must move
Passes (exit 0) iff base reproduces the tables, eps and half move no item, the control moves an item, no variant moves an item of a check that
leaves the fit out, and every check whose item the control moves has extrapolate_fits on its path in the table (a row's `where` names it). The
last rule fails for a reader the table does not cover: solver_limits while it is kind C. The control is what shows that the probe can fail: with
--check=NAME for a check that reads the rows (chain_dM_table: its largest chain_fit err) the run must exit 1. A check that carries the fit and
moves no item is printed as "carries it, no item moves": it is a candidate for an EXCLUDE, not a failure."""
import csv
import json
import os
import subprocess
import sys

PY = sys.executable
VARIANTS = [("eps", (1 + 1e-9, 1 + 1e-9, 0.0)), ("half", (0.5, 0.5, 0.0)), ("control", (1.0, 1.0, 14.0))]
DRIVER = """
import os, runpy, sys, numpy as np
ss, si, shift = (float(x) for x in sys.argv[1:4]); script, raw = sys.argv[4:6]
sys.path.insert(0, os.getcwd())
pf = np.polyfit
np.polyfit = lambda *a, **k: (lambda c: (c[0] * ss, c[1] * si + shift))(pf(*a, **k))
sys.argv = [script, raw]
runpy.run_path(script, run_name="__main__")
"""


def sh(cmd, cwd, out=None):
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"extrap_reach: {' '.join(cmd)[:120]} exited {r.returncode}\n{r.stdout[-400:]}{r.stderr[-800:]}")
    return r.stdout


def items(scratch, tag):
    out = os.path.join(scratch, f"extrap_reach_{tag}.json")
    sh([PY, os.path.join("solver", "proof", "float64_audit_table.py"), "--items", out], scratch)
    got = json.load(open(out))
    os.remove(out)
    return got


def tables(scratch):
    return sorted(l[3:] for l in sh(["git", "status", "--porcelain", "--", "hp/data"], scratch).splitlines())


def table_claims(scratch):
    """(checks that leave extrapolate_fits out of their path, checks that carry it) in SCRATCH's committed audit table"""
    left, carry = set(), set()
    for r in csv.DictReader(open(os.path.join(scratch, "data", "float64_audit.csv"))):
        if "left out of the path: extrapolate_fits" in r["note"]:
            left.add(r["check"])
        if "extrapolate_fits" in r["where"]:
            carry.add(r["check"])
    return left, carry


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict((a[2:] + "=").split("=")[:2] for a in sys.argv[1:] if a.startswith("--"))
    if len(args) != 2:
        sys.exit(__doc__)
    scratch, raw = (os.path.abspath(a) for a in args)
    left, carry = table_claims(scratch)
    targets = left | {c for c in opts.get("check", "").split(",") if c}
    hp = os.path.join(scratch, "hp")
    restore = lambda: sh(["git", "checkout", "-q", "--", "hp/data"], scratch)    # noqa: E731
    if tables(scratch):
        sys.exit("extrap_reach: SCRATCH's hp/data is not clean")
    fails = []
    for name, coef in [("base", (1.0, 1.0, 0.0))] + VARIANTS:
        sh([PY, "-c", DRIVER, *map(repr, coef), "export_delta_all.py", raw], hp)
        changed = tables(scratch)
        got = items(scratch, name)
        if name == "base":
            ref = got
            print(f"base: {len(got)} items of {len({i['check'] for i in got})} checks; the tables {'equal the committed ones' if not changed else 'DIFFER: ' + ', '.join(changed)}")
            if changed:
                fails.append("base does not reproduce the committed tables")
        else:
            if len(got) != len(ref):
                sys.exit(f"extrap_reach: {name} has {len(got)} items, base {len(ref)}")
            moved = [(a, b) for a, b in zip(ref, got) if (a["check"], a["label"], a["quoted"]) != (b["check"], b["label"], b["quoted"]) or a["computed"] != b["computed"]]
            by = {}
            for a, b in moved:
                by.setdefault(a["check"], []).append(f"{a['label']}: {a['computed']:.6g} -> {b['computed']:.6g}" if b["computed"] is not None and a["computed"] is not None else a["label"])
            print(f"{name}: tables changed: {', '.join(changed) or 'none'}; items moved: {len(moved)} in {len(by)} checks")
            for c, v in by.items():
                print(f"    {c}: {'; '.join(v[:3])}{' ...' if len(v) > 3 else ''}")
            for t in sorted(targets & set(by)):
                fails.append(f"{name} moves {len(by[t])} items of {t}")
            if name != "control" and moved:
                fails.append(f"{name} moves {len(moved)} items")
            if name == "control":
                if not any(c not in targets for c in by):
                    fails.append("the control moves no item of any other check: the probe could not have seen a reader")
                fails += [f"the control moves an item of {c}, whose path in the table lacks extrapolate_fits" for c in sorted(set(by) - carry - targets)]
                print(f"    leave it out of their path: {', '.join(sorted(left)) or 'none'}; carry it and no item moves: "
                      f"{', '.join(sorted(carry - set(by) - targets)) or 'none'}")
        if not ("keep" in opts and name == VARIANTS[-1][0]):
            restore()
    print("PASS" if not fails else "FAIL: " + "; ".join(fails))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
