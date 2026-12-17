#!/usr/bin/env python3
"""The A/B of #1299, 2 MB pages on form S's far-point residual, one row per run, in data/hugepages_ab.csv.

Arm A ran with glibc's default allocation, arm B with GLIBC_TUNABLES=glibc.malloc.hugetlb=1, on dh610 (i7-12700,
glibc 2.44, transparent huge pages in madvise mode), 5 threads on CPUs 0,2,4,6,8. Each run is read from the raw-data
repository's I1299-dh610 folder (git objects only, `git show REV:path`, so the clone needs a fetch, never a checkout):
<tag>_<n><arm>.log holds ab_res.py's line (residual seconds, sha256 of the residual's parts) and `/usr/bin/time -v`'s
output, <tag>_<n><arm>.mem the Rss and AnonHugePages samples (every 2 s). The pilot is not exported.

Columns: case (C1: D 10000's tail state h19; C2: D 100000's h17 state, both at ks 10600), run (order within the case),
arm, residual_s, user_s, sys_s, minor_faults, max_rss_mb, peak_huge_mb (the largest AnonHugePages sample), sha256 (the
first 16 hex digits), source, raw_commit (the last raw commit that changed the run's log at REV).

    cd hp && python3 export_hugepages_ab.py [--raw CLONE] [--rev REV]             writes the table
    cd hp && python3 export_hugepages_ab.py --verify [--raw CLONE] [--rev REV]    rebuilds it and compares every cell
    cd hp && python3 export_hugepages_ab.py --verify --mutate=cell                 the control: must fail --verify
"""
import argparse
import csv
import io
import os
import re
import subprocess
import sys

FOLDER = "I1299-dh610"
CASES = {"C1": "c1", "C2": "c2"}
COLS = ["case", "run", "arm", "residual_s", "user_s", "sys_s", "minor_faults", "max_rss_mb", "peak_huge_mb", "sha256",
        "source", "raw_commit"]
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "hugepages_ab.csv")


def git(raw, *args):
    return subprocess.run(["git", "-C", raw, *args], check=True, capture_output=True, text=True).stdout


def rows(raw, rev):
    names = git(raw, "ls-tree", "--name-only", f"{rev}:{FOLDER}").split()
    out = []
    for case, tag in CASES.items():
        runs = sorted((int(m[1]), m[2], n) for n in names if (m := re.fullmatch(rf"{tag}_(\d+)([AB])\.log", n)))
        if not runs:
            sys.exit(f"FAIL no runs of {tag} in {FOLDER} at {rev}")
        for n, arm, name in runs:
            path = f"{FOLDER}/{name}"
            t = git(raw, "show", f"{rev}:{path}")
            mem = git(raw, "show", f"{rev}:{path[:-4]}.mem")

            def g(pat):
                m = re.search(pat, t)
                if not m:
                    sys.exit(f"FAIL {path}: no match for {pat}")
                return m[1]
            huge = [int(x) for x in re.findall(r"AnonHugePages: (\d+) kB", mem)]
            out.append({"case": case, "run": n, "arm": arm,
                        "residual_s": g(r"residual ([\d.]+) s"), "user_s": g(r"User time \(seconds\): ([\d.]+)"),
                        "sys_s": g(r"System time \(seconds\): ([\d.]+)"),
                        "minor_faults": g(r"Minor \(reclaiming a frame\) page faults: (\d+)"),
                        "max_rss_mb": f"{int(g(r'Maximum resident set size .kbytes.: (\d+)')) / 1024:.0f}",
                        "peak_huge_mb": f"{max(huge, default=0) / 1024:.0f}", "sha256": g(r"sha256 (\w+)"),
                        "source": path, "raw_commit": git(raw, "log", "-1", "--format=%h", rev, "--", path).strip()})
    return out


def text(rs):
    buf = io.StringIO()
    w = csv.DictWriter(buf, COLS, lineterminator="\n")
    w.writeheader()
    w.writerows(rs)
    return buf.getvalue()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=os.path.join(HERE, "..", "..", "choptuik-large-d-raw"))
    ap.add_argument("--rev", default="origin/main")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--mutate", choices=["cell"])
    a = ap.parse_args()
    rs = rows(a.raw, a.rev)
    if a.mutate == "cell":
        rs[0]["residual_s"] = f"{float(rs[0]['residual_s']) + 0.01:.2f}"
    new = text(rs)
    if a.verify:
        old = open(OUT, encoding="utf-8").read()
        bad = [(i, c) for i, (x, y) in enumerate(zip(csv.DictReader(io.StringIO(old)), csv.DictReader(io.StringIO(new))))
               for c in COLS if x[c] != y[c]]
        n = len(rs) * len(COLS)
        if bad or old.count("\n") != new.count("\n"):
            print(f"DIFFERS: {n - len(bad)}/{n} cells agree; first difference row {bad[0][0] if bad else '?'} "
                  f"{bad[0][1] if bad else 'row count'}")
            sys.exit(1)
        print(f"{n}/{n} cells agree")
        return
    open(OUT, "w", encoding="utf-8").write(new)
    print(f"wrote {OUT}: {len(rs)} rows")


if __name__ == "__main__":
    main()
