#!/usr/bin/env python3
"""Writes the stored ladder records again with hp/ladder_record.py and compares them field by field (#1178, D6).

    python3 hp/ladder_records_check.py RAWDIR [--only=250,300] [--script=PATH] [--mutate=gain|pending]     exit 0 iff every record is equal

RAWDIR is a clone of the raw-data repository. Its I1098-mac-a/ladder_records/make_records.sh holds, for each of the 22 points, the
exact ladder_record.py command that wrote D<D>/direct_s.jsonl; this script takes those commands from it (the `rec D ...` statements,
with $L and $F filled in), runs each with the output in a temporary file, and compares the record with the stored one: the same keys in
the same order and every value equal. The records were written by ladder_record.py of wip/large-d-form-s df2d5f3e or later; main has
it from the commit that brought err_xcheck_kernel and --kstar_json in (#1178).
--script=PATH runs another ladder_record.py (main's older one is the control: its records lack err_xcheck_kernel and differ). --mutate=gain
adds one unit of the fifth digit to every --gain (a record whose bound comes from --kstar_json does not use it).
--mutate=pending does the same to every --pending value and runs only the records that have one (each must then differ).
Each control exits 1."""
import json
import os
import re
import shlex
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))


def statements(text, L, F):
    """[(D, argv)] of the `rec D ...` statements of make_records.sh, a backslash joining its lines"""
    out, cur = [], None
    for line in text.splitlines():
        if cur is None and re.match(r"rec \d+ ", line):
            cur = []
        if cur is not None:
            cur.append(line.rstrip("\\"))
            if not line.endswith("\\"):
                s = " ".join(cur).replace("$L", L).replace("$F", F)
                words = shlex.split(s)
                out.append((int(words[1]), words[2:]))
                cur = None
    return out


def main():
    args = sys.argv[1:]
    pos = [a for a in args if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in args if a.startswith("--"))
    if not pos:
        print(__doc__)
        return 2
    L = os.path.join(pos[0], "I1098-mac-a", "ladder_records").replace("\\", "/")
    script = opt.get("script", os.path.join(HERE, "ladder_record.py"))
    text = open(os.path.join(L, "make_records.sh"), encoding="utf-8").read()
    F = re.search(r'^F="(.*)"$', text, re.M).group(1)
    only = {int(x) for x in opt["only"].split(",")} if "only" in opt else None
    bad, n = 0, 0
    for D, argv in statements(text, L, F):
        if only and D not in only:
            continue
        if opt.get("mutate") == "gain":
            i = argv.index("--gain")
            g = float(argv[i + 1])
            argv[i + 1] = repr(g * (1 + 2e-5))              # the gain moves by 2e-5 relative, err_resid with it
        if opt.get("mutate") == "pending":
            if "--pending" not in argv:
                continue
            i = argv.index("--pending")
            k, v, b = argv[i + 1].split("|", 2)
            argv[i + 1] = f"{k}|{float(v) * (1 + 2e-5)!r}|{b}"   # the recomputed term moves by 2e-5 relative, err_tail with it
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "rec.jsonl")
            argv = [out if a == f"{L}/D{D}/direct_s.jsonl" else a for a in argv]
            r = subprocess.run([sys.executable, script] + argv, capture_output=True, text=True, encoding="utf-8")
            if r.returncode != 0 or not os.path.exists(out):
                print(f"D {D}: ladder_record.py exit {r.returncode}: {(r.stderr.strip().splitlines() or [''])[-1][:160]}")
                bad += 1
                n += 1
                continue
            new = [json.loads(x) for x in open(out, encoding="utf-8") if x.strip()][-1]
        old = [json.loads(x) for x in open(f"{L}/D{D}/direct_s.jsonl", encoding="utf-8") if x.strip()][-1]
        diff = sorted(k for k in set(old) | set(new) if old.get(k, "<absent>") != new.get(k, "<absent>"))
        same = not diff and list(old) == list(new)
        n += 1
        bad += not same
        print(f"D {D}: {len(old)} fields, " + ("equal" if same else f"DIFFERS in {diff[:6]}{'...' if len(diff) > 6 else ''}"
                                               + ("" if list(old) == list(new) else " (key order differs)")), flush=True)
    ok = bad == 0 and n > 0
    print(f"{n - bad} of {n} records equal the stored ones" + ("" if ok else ": FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
