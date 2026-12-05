#!/usr/bin/env python3
"""Stored parts of a Delta, read as the doubles they name (#1165, notes/DD_PARTS.md).

hp/data/delta_all.csv, delta_qd.csv and delta_series.csv store each part (Delta_q0..3, Delta_hi, Delta_lo) as repr() of
an f64. Taking the text itself as the number, at 40 or 60 digits, reads a decimal that differs from the double by up to
half an ulp (1.1e-16 for a first part near 1.7). part() and total() read the double. A JSON number is a double already, so a
json.loads record's Delta_hi is exact as it is; a "Delta" string written by mp.nstr is a decimal built to be read as one.
Neither needs this.

    python3 dd_parts.py check [--mutate=text|source] [--root=DIR]    exit 1 on any failure
    python3 dd_parts.py audit [RAW]                                  every site of #1165, what it reads, the size of the text reading

check: (P) planted rows with a known exact sum: total() must equal it exactly and the old reading must miss it by 1e-17
or more; (S) no tracked .py outside JSON_SITES passes a CSV part's text to mpf (a subscript of a row by the part's name, and its f-string
forms: OLD) or builds a list of the parts' raw text with row.get (OLD_LIST), and every file in FIXED imports this
module (INLINE files convert with float() on the line). --mutate=text makes (P) read the text; --mutate=source adds the
old line to a fixed file's source; each must exit 1. --root=DIR scans another tree, for example an export of the commit
before the fix.
"""
import csv
import json
import math
import os
import random
import re
import subprocess
import sys
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
QD = tuple(f"Delta_q{i}" for i in range(4))
DD = QD[:2]


def part(text):
    """The double that a stored part's text names, exactly, as an mpf; an empty part is 0."""
    return mp.mpf(0) if text in ("", None) else mp.mpf(float(text))


def total(row, names=QD):
    """Sum of the row's parts, rounded once to the caller's precision (exact in 110 bits for two parts of a Delta near 1.7)."""
    return mp.fsum(part(row[n]) for n in names)


def text_total(row, names=QD):
    """The reading this module replaces: the parts' decimal text taken as exact numbers. Kept for the controls and the audit."""
    return mp.fsum(mp.mpf(row[n]) for n in names if row[n] not in ("", None))


# files that read a part as a double through this module (the 13 files of #1165 that read CSV text)
FIXED = ["hp/track_c.py", "hp/track_c_fold.py", "hp/chain_vs_series.py", "hp/qd_remainder.py", "hp/form_s.py",
         "hp/jump.py", "check_numbers.py", "make_all_values.py"]
INLINE = ["solver/basics/eeg_gap.py"]       # standalone: converts with float() on the line
# files that read Delta_hi / Delta_lo from json.loads records, which are doubles (types checked by `audit`)
JSON_SITES = {
    "hp/chain_dM.py": "gamma_dd.py record: Delta, Delta_lo are float() values",
    "hp/dd_fits_mp.py": "load_points(scan=): scan_hp.py writes float() values",
    "hp/large_d_extrap.py": "scan_hp.py records: float() values",
    "hp/lowD_highM_report.py": "lowD_highM.py records: float() values",
    "matter/sigma_ms/chain_table.py": "run_eta.py: Delta_hi, Delta_lo are float(); qd.Delta is mp.nstr(.., 60), a decimal built to be read",
    "matter/sigma_ms/fit_min.py": "run_eta.py records: Delta_hi, Delta_lo are float()",
    "matter/sigma_ms/tables.py": "run_eta.py records: Delta_hi, Delta_lo are float()",
}
OLD = re.compile(r"mpf\(\s*\w+\[\s*f?[\"'](Delta_q(\d|%d|\{)|Delta_hi|Delta_lo)")
# a list of the parts' raw text built with row.get, which a later mpf(text) reads (make_all_values.py before #1177's fix)
OLD_LIST = re.compile(r"\[\s*\w+\.get\(\s*f?[\"']Delta_q(\d|%d|\{)")
SKIP = {".git", "lean", "target", "node_modules", "__pycache__", ".venv", "venv"}


def py_files(root):
    # tracked files only: agents' worktrees under .claude/ hold old copies of the readers
    r = subprocess.run(["git", "-C", root, "ls-files", "-z", "--", "*.py"], capture_output=True, text=True)
    if r.returncode == 0:
        yield from (f for f in r.stdout.split("\0") if f)
        return
    for d, ds, fs in os.walk(root):
        ds[:] = [x for x in ds if x not in SKIP]
        for f in fs:
            if f.endswith(".py"):
                yield os.path.relpath(os.path.join(d, f), root)


def source_hits(root, mutate=None):
    """[(file, line no, line)] of the old reading outside JSON_SITES, and the FIXED files that do not import dd_parts."""
    hits, no_import = [], []
    for rel in py_files(root):
        rel = rel.replace(os.sep, "/")
        if rel in JSON_SITES:
            continue
        text = open(os.path.join(root, rel), encoding="utf-8", errors="replace").read()
        if mutate == "source" and rel == FIXED[0]:
            text += '\nv = mp.mpf(r["Delta_' + 'q0"])\n'      # the old reading, split so that this line does not match
        for n, line in enumerate(text.splitlines(), 1):
            if OLD.search(line) or OLD_LIST.search(line):
                hits.append((rel, n, line.strip()))
    for rel, needle in [(f, "dd_parts") for f in FIXED] + [(f, "mpf(float(") for f in INLINE]:
        p = os.path.join(root, rel)
        if not os.path.exists(p) or needle not in open(p, encoding="utf-8").read():
            no_import.append(rel)
    return hits, no_import


def exact(x):
    man, ex = x.man_exp
    return Fraction(int(man)) * Fraction(2) ** int(ex)


def planted(n=40, seed=1165):
    """n rows of four parts with a known exact sum (Fractions of the doubles); the first row's first part is chosen so that
    its decimal text misses the double by at least 4e-17, which is the 17th digit of a number near 1.7."""
    rng = random.Random(seed)
    rows = []
    for i in range(n):
        while True:
            q0 = 1.5 + rng.random()
            gap = abs(Fraction(repr(q0)) - Fraction(q0))
            if i > 0 or gap >= 4e-17:
                break
        q1 = (rng.random() - 0.5) * 2.2e-16
        q2 = (rng.random() - 0.5) * 2.4e-32
        q3 = (rng.random() - 0.5) * 2.6e-48
        r = {"Delta_q0": repr(q0), "Delta_q1": repr(q1), "Delta_q2": repr(q2) if i % 5 else "", "Delta_q3": repr(q3) if i % 7 else ""}
        want = sum((Fraction(float(r[k])) for k in QD if r[k] != ""), Fraction(0))
        rows.append((r, want))
    return rows


def check(mutate=None, root=ROOT):
    """[(label, ok, detail)]"""
    out = []
    read = text_total if mutate == "text" else total
    with mp.workdps(80):                          # 4 parts down to 1e-48 and 53 bits more need about 220 bits
        rows = planted()
        bad = sum(exact(read(r)) != w for r, w in rows)
        miss = [abs(exact(text_total(r)) - w) for r, w in rows]
        out.append(("P1 every planted row's sum is exact", bad == 0, f"{bad} of {len(rows)} rows differ from the exact sum"))
        out.append(("P2 control: the text reading misses the first row by 1e-17 or more", miss[0] >= Fraction(1, 10 ** 17),
                    f"first row misses by {float(miss[0]):.2e}, {sum(m >= Fraction(1, 10 ** 17) for m in miss)} of {len(rows)} rows by 1e-17 or more"))
        r0, w0 = rows[0]
        change = abs(exact(read(r0)) - exact(text_total(r0)))
        out.append(("P3 the first row's sum differs from the text reading by 1e-17 or more", change >= Fraction(1, 10 ** 17),
                    f"{float(change):.2e}"))
    hits, no_import = source_hits(root, mutate)
    out.append(("S1 no file outside JSON_SITES reads a part with mp.mpf(text)", not hits,
                f"{len(hits)} lines: " + "; ".join(f"{f}:{n}" for f, n, _ in hits[:6]) + (" ..." if len(hits) > 6 else "")))
    out.append(("S2 every fixed file imports dd_parts or converts with float()", not no_import,
                f"missing in {no_import}" if no_import else f"{len(FIXED) + len(INLINE)} files"))
    return out


def cmd_check(opts):
    root = os.path.abspath(opts.get("root", ROOT))
    ok = True
    for label, good, detail in check(opts.get("mutate"), root):
        print(f"{'ok  ' if good else 'FAIL'} {label}: {detail}")
        ok &= good
    print("dd_parts check: " + ("PASS" if ok else "FAIL") + (f" (mutation {opts['mutate']})" if opts.get("mutate") else ""))
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------- audit
def rows_of(path):
    with open(os.path.join(ROOT, path)) as f:
        return list(csv.DictReader(l for l in f if not l.startswith("#")))


def size(rows, names, dps):
    """(n, max, rms) of |text reading - double reading| of the rows' sums at dps digits"""
    d = []
    with mp.workdps(dps):
        for r in rows:
            d.append(float(abs(text_total(r, names) - total(r, names))))
    return len(d), max(d, default=0.0), math.sqrt(sum(x * x for x in d) / max(1, len(d)))


def kinds(path):
    """{field: {type name: count}} of the Delta fields of a jsonl file"""
    c = {}
    for ln in open(path):
        if not ln.strip():
            continue
        r = json.loads(ln)
        for k in ("Delta", "Delta_lo", "Delta_hi", "Delta_w", "Delta_w_lo", "Delta_c", "Delta_c_lo"):
            if k in r:
                c.setdefault(k, {}).setdefault(type(r[k]).__name__, 0)
                c[k][type(r[k]).__name__] += 1
        if isinstance(r.get("qd"), dict) and "Delta" in r["qd"]:
            c.setdefault("qd.Delta", {}).setdefault(type(r["qd"]["Delta"]).__name__, 0)
            c["qd.Delta"][type(r["qd"]["Delta"]).__name__] += 1
    return c


SERIES_KINDS = ("dd", "qd", "chain_fit")
SERIES_DD_FROM = 8.25         # the continuation's first D: below it the dd rows are the low-D solver's (err_kind dM), not a fit input


def in_series(r, dmax):
    """True for a row of data/delta_all.csv that track C is fitted on (#801, #1178 E1): the rows of kind dd (from D 8.25), qd and
    chain_fit up to dmax. By the row's kind and D, not by an err_kind string: the qd rows fell out of the input for two weeks when their
    err_kind changed from "starts" to "kernel" """
    D = float(r["D"])
    return D <= dmax and (r["kind"] in ("qd", "chain_fit") or (r["kind"] == "dd" and D >= SERIES_DD_FROM))


def cmd_audit(args):
    raw = args[0] if args else None
    da, dq, ds = rows_of("hp/data/delta_all.csv"), rows_of("hp/data/delta_qd.csv"), rows_of("hp/data/delta_series.csv")
    sel = {
        "track_c.py:70": [r for r in da if in_series(r, 245.64 + 1e-9)],
        "form_s.py:419": da,
        "jump.py:119": [r for r in da if r["kind"] == "series"],
        "eeg_gap.py:47": [r for r in da if r["kind"] == "dd" and 10 <= float(r["D"]) <= 61.1],
        "eeg_gap.py:67": [r for r in da if r["published_ref"] == "EEG2026" and float(r["D"]) >= 62],
    }
    print("CSV sites (parts are repr of an f64): n rows, max and rms of |text reading - double reading| of the sum read")
    print(f"{'site':<22}{'file read':<18}{'digits':>6}{'n':>6}{'max':>11}{'rms':>11}")
    csv_sites = [("track_c.py:70", "delta_all.csv", QD, 60), ("chain_vs_series.py:35", "delta_qd.csv", QD, 60),
                 ("qd_remainder.py:28", "delta_qd.csv", QD, 60), ("form_s.py:419", "delta_all.csv", DD, 40),
                 ("jump.py:119", "delta_all.csv", DD, 40), ("track_c_fold.py:107", "delta_series.csv", DD, 60),
                 ("track_c.py:356", "delta_series.csv", DD, 60), ("eeg_gap.py:47", "delta_all.csv", DD, 60),
                 ("eeg_gap.py:67", "delta_all.csv", DD, 60), ("check_numbers.py:2911", "delta_series.csv", DD, 40),
                 ("check_numbers.py:2980", "delta_series.csv", DD, 40)]
    data = {"delta_all.csv": da, "delta_qd.csv": dq, "delta_series.csv": ds}
    for name, f, names, dps in csv_sites:
        rows = sel.get(name, data[f])
        n, mx, rms = size(rows, names, dps)
        print(f"{name:<22}{f:<18}{dps:>6}{n:>6}{mx:>11.2e}{rms:>11.2e}")
    print("\nJSON sites (json.loads records): the Delta types in the stored files; float is exact under mp.mpf")
    files = ["hp/data/lowD_dd.jsonl", "hp/data/lowD_dd_local.jsonl", "hp/data/lowD_highM/lift_D3.7.jsonl",
             "hp/data/lowD_highM/fallback_test_points.jsonl"]
    if raw:
        files += [os.path.join(raw, f) for f in ("I639-mac/data/sm_records.jsonl", "I639-mac/checks/sm_records.jsonl",
                                                 "I916-mac/out/sm_records.jsonl", "I271-macm3/gamma_dd.jsonl",
                                                 "T12-win/scratch/t12/scan_up14.jsonl", "T13-win/scratch/t13/scan_up22.jsonl")]
    for f in files:
        p = f if os.path.isabs(f) else os.path.join(ROOT, f)
        if os.path.exists(p):
            print(f"  {f}: {kinds(p)}")
        else:
            print(f"  {f}: not found")
    hits, _ = source_hits(ROOT)
    print(f"\nsource scan: {len(hits)} remaining lines read a part with mp.mpf(text) outside JSON_SITES")
    for h in hits:
        print("  %s:%d  %s" % h)
    return 0


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    pos = [a for a in sys.argv[2:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[2:] if a.startswith("--") and "=" in a)
    if cmd == "check":
        sys.exit(cmd_check(opt))
    if cmd == "audit":
        sys.exit(cmd_audit(pos))
    sys.exit(__doc__)
