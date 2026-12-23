#!/usr/bin/env python3
"""Every tracked CSV names the script that makes it (#1319).

A tracked CSV passes when its file name appears in a tracked .py, .sh, .rs or .yml file, or when a row of
data/csv_makers.csv covers it. The registry's columns are file, maker, command, note, sorted by file; `file` is a path
or a glob (fnmatch, so `*` crosses folders) that stands for a family such as hp/data/stretched_*_mconv.csv. `maker` is
one of

    a tracked script's path                the script that writes the table (command says how)
    raw:FOLDER/script                      a script that lives only in the raw-data repository; note says what it does
    hand                                   typed from logs; note says from which

The check fails on a tracked CSV with neither, on a registry row that is out of order, repeated or matches no tracked
file, on a maker that is not a tracked file, and on a raw or hand row without a note.

    python3 check_csv_makers.py [--mutate=plant|stale|gone] [--list]

--list prints each CSV with how it passed. The controls each must exit 1: plant adds a CSV that nothing names,
stale adds a registry row that matches nothing, gone points a registry row at a maker that does not exist.
Needs git and the standard library."""
import csv
import fnmatch
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
REGISTRY = "data/csv_makers.csv"
COLUMNS = ["file", "maker", "command", "note"]
SCRIPT_EXT = (".py", ".sh", ".rs", ".yml")


def tracked():
    out = subprocess.run(["git", "-C", ROOT, "ls-files", "-z"], capture_output=True, check=True).stdout
    return [f for f in out.decode().split("\0") if f]


def named_in_scripts(csvs, files):
    """csv path -> first script that holds its file name. The name must not continue a longer word on its left."""
    want = {c: (os.path.basename(c), re.compile(r"(?<![A-Za-z0-9_.-])" + re.escape(os.path.basename(c)))) for c in csvs}
    found = {}
    for f in files:
        if not f.endswith(SCRIPT_EXT):
            continue
        try:
            text = open(os.path.join(ROOT, f), encoding="utf-8", errors="replace").read()
        except OSError:
            continue
        for c, (name, rx) in want.items():
            if c not in found and name in text and rx.search(text):
                found[c] = f
    return found


def read_registry():
    with open(os.path.join(ROOT, REGISTRY), newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    return rows[0] if rows else [], rows[1:]


def main(argv):
    mutate = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), "")
    if mutate not in ("", "plant", "stale", "gone"):
        print("--mutate takes plant, stale or gone")
        return 2
    files = tracked()
    tset = set(files)
    csvs = [f for f in files if f.endswith(".csv")]
    head, rows = read_registry()
    if mutate == "plant":
        csvs.append("zz_planted" + "_table.csv")   # not spelled whole, or this file would name it
    if mutate == "stale":
        rows.append(["zz_no_such_table_*.csv", "hand", "", "planted"])
        rows.sort(key=lambda r: r[0])
    if mutate == "gone":
        rows[0] = [rows[0][0], "zz_no_such_maker.py", rows[0][2], rows[0][3]]
    bad = []
    if head != COLUMNS:
        bad.append(f"{REGISTRY}: columns are {head}, not {COLUMNS}")
    names = [r[0] for r in rows if r]
    if names != sorted(names):
        bad.append(f"{REGISTRY}: rows are not sorted by file")
    for n in {n for n in names if names.count(n) > 1}:
        bad.append(f"{REGISTRY}: {n} appears twice")
    for i, r in enumerate(rows, 2):
        if len(r) != 4 or not r[0] or not r[1]:
            bad.append(f"{REGISTRY} line {i}: a row needs file, maker, command and note columns, with file and maker set")
            continue
        file, maker, _, note = r
        if maker == "hand":
            kind = "hand"
        elif maker.startswith("raw:"):
            kind = "raw"
            folder, _, script = maker[4:].partition("/")
            if not folder or not script:
                bad.append(f"{REGISTRY}: {file}: a raw maker is raw:FOLDER/script, not {maker!r}")
        else:
            kind = "tree"
            if maker not in tset:
                bad.append(f"{REGISTRY}: {file}: maker {maker} is not a tracked file")
        if kind != "tree" and not note.strip():
            bad.append(f"{REGISTRY}: {file}: a {kind} maker needs a note")
        if not any(fnmatch.fnmatchcase(c, file) for c in csvs):
            bad.append(f"{REGISTRY}: {file} matches no tracked CSV")
    named = named_in_scripts(csvs, files)
    how = {}
    for c in csvs:
        if c == REGISTRY:
            continue
        reg = [r[0] for r in rows if r and fnmatch.fnmatchcase(c, r[0])]
        how[c] = (named.get(c), reg[0] if reg else None)
        if not named.get(c) and not reg:
            bad.append(f"{c}: named by no tracked script and covered by no row of {REGISTRY}")
    if "--list" in argv:
        for c in csvs:
            s, r = how.get(c, (None, None))
            print(f"{c}\t{'script ' + s if s else '-'}\t{'registry ' + r if r else '-'}")
    both = sum(1 for s, r in how.values() if s and r)
    print(f"{len(csvs)} tracked CSVs: {sum(1 for s, r in how.values() if s)} named by a script, "
          f"{sum(1 for s, r in how.values() if r)} covered by the registry ({both} by both), {len(rows)} registry rows")
    for b in bad:
        print("FAIL", b)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
