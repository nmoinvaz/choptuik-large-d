#!/usr/bin/env python3
"""What one point of #1153's tilted walk costs, and where its f64 Jacobian's time goes, as two tables:

data/walk_cost.csv, one row per walk point W<n> of I1153-mm5/frontier/h22 (the folders data/raw_sources.csv registers for
export_tilted_lowD), from the point's solve record (*_M320.json) and its iterations (*_M320.jsonl): point, D, M, nodes,
kt (the Taylor order), threads, plan_steps (the plan's Taylor steps over every segment), valley_steps (the tilted valley
segment's), own_valley_steps (the converged state's own plan there, pilot.py's own_plan_steps), valley_headroom
(valley_steps - own_valley_steps: pilot.py's bar 5 needs it at least 0), newton_calls, call_s (each Newton call's
seconds, in order), wall_s, peak_rss_mb, seg_steps (each segment's steps, outward), source.

data/jacobian_profile.csv, one row per (profile, group) of the macOS samples that the registry lists for this reader
(role profile), from their "Sort by top of stack" section: profile, M, form (the D products the call ran), group,
self_samples (the samples whose innermost frame is in the group), share (of the busy samples: every sample but the
threads' idle wait, __psynch_cvwait). The section lists only functions with 5 samples or more.

    cd hp && python3 export_walk_cost.py [--raw CLONE] [--rev REV]            writes both tables
    cd hp && python3 export_walk_cost.py --verify [--raw CLONE] [--rev REV]   rebuilds them, compares cell by cell
    cd hp && python3 export_walk_cost.py --verify --mutate=idle|calls         the controls: each must fail --verify
      idle   the idle wait counted as busy
      calls  each point's last Newton call dropped
"""
import argparse
import csv
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from raw_sources import GIT_LOCATION_VARS, pairs  # noqa: E402

RAW = os.path.join(HERE, "..", "..", "choptuik-large-d-raw")
WALK = os.path.join(HERE, "data", "walk_cost.csv")
PROF = os.path.join(HERE, "data", "jacobian_profile.csv")
WALK_COLS = ["point", "D", "M", "nodes", "kt", "threads", "plan_steps", "valley_steps", "own_valley_steps",
             "valley_headroom", "newton_calls", "call_s", "wall_s", "peak_rss_mb", "seg_steps", "source"]
PROF_COLS = ["profile", "M", "form", "group", "self_samples", "share"]
POINT = re.compile(r"^I1153-mm5/frontier/h22/W\d+$")
IDLE = "__psynch_cvwait"
# (group, the substrings of a function's name that put it there), first match wins
GROUPS = [("series products (cs_range)", ("cs_range_into",)),
          ("series squares (cs_sq)", ("cs_sq_into",)),
          ("plain step (sums inlined)", ("taylor_coeffs_cols",)),
          ("tilted step (own work)", ("taylor_coeffs_tilted",)),
          ("field copies (memmove)", ("_platform_memmove", "memcpy")),
          ("zero fills (memset)", ("_platform_memset", "__bzero")),
          ("D products (dense)", ("dmat_apply", "3sme")),
          ("D products (FFT)", ("3fft",))]
OTHER = "other"


def git(raw, *args):
    env = {k: v for k, v in os.environ.items() if k not in GIT_LOCATION_VARS}
    out = subprocess.run(["git", "-C", raw, *args], capture_output=True, text=True, env=env)
    if out.returncode:
        sys.exit(f"export_walk_cost: git {' '.join(args)} failed: {out.stderr.strip()}")
    return out.stdout


def walk(raw, rev, mutate):
    rows = []
    for path, _ in pairs("export_tilted_lowD"):
        if not POINT.match(path):
            continue
        names = [n for n in git(raw, "ls-tree", "--name-only", f"{rev}:{path}").split() if n.endswith("_M320.json")]
        if len(names) != 1:
            sys.exit(f"export_walk_cost: {path} has {len(names)} *_M320.json files, not 1")
        j = f"{path}/{names[0]}"
        m = json.loads(git(raw, "show", f"{rev}:{j}"))
        its = [json.loads(ln) for ln in git(raw, "show", f"{rev}:{j[:-5]}.jsonl").splitlines() if ln.strip()]
        calls = [r["t"] for r in its if r.get("t")]
        if len(calls) != m["newton_calls"]:
            sys.exit(f"export_walk_cost: {j}: {len(calls)} timed iterations, {m['newton_calls']} Newton calls")
        if mutate == "calls":
            calls = calls[:-1]
        seg = m["seg_steps"]
        rows.append(dict(point=path.rsplit("/", 1)[1], D=repr(m["D"]), M=str(m["M"]), nodes=str(len(seg) + 1),
                         kt=str(m["kt"]), threads=str(m["threads"]), plan_steps=str(sum(seg)),
                         valley_steps=str(m["steps_tilted"]), own_valley_steps=str(m["own_plan_steps"]),
                         valley_headroom=str(m["steps_tilted"] - m["own_plan_steps"]),
                         newton_calls=str(m["newton_calls"]), call_s=" ".join(repr(t) for t in calls),
                         wall_s=repr(m["wall_s"]), peak_rss_mb=repr(m["peak_rss_mb"]),
                         seg_steps=" ".join(map(str, seg)), source=j))
    if not rows:
        sys.exit("export_walk_cost: no walk points registered")
    return sorted(rows, key=lambda r: -float(r["D"]))


def profile(raw, rev, mutate):
    rows = []
    for path, role in pairs("export_walk_cost"):
        text = git(raw, "show", f"{rev}:{path}")
        sec = text.split("Sort by top of stack, same collapsed (when >= 5):", 1)
        if len(sec) != 2:
            sys.exit(f"export_walk_cost: {path} has no top-of-stack section")
        counts = {}
        for ln in sec[1].split("Binary Images:", 1)[0].splitlines():
            m = re.match(r"^\s+(\S.*?)\s+(\d+)$", ln)
            if m:
                counts[m[1]] = counts.get(m[1], 0) + int(m[2])
        busy = sum(n for f, n in counts.items() if mutate == "idle" or not f.startswith(IDLE))
        g = {name: 0 for name, _ in GROUPS} | {OTHER: 0}
        for f, n in counts.items():
            if f.startswith(IDLE):
                continue
            g[next((name for name, keys in GROUPS if any(k in f for k in keys)), OTHER)] += n
        M = re.search(r"_M(\d+)_", path)[1]
        form = "FFT" if g["D products (FFT)"] else "dense"
        rows += [dict(profile=path, M=M, form=form, group=k, self_samples=str(n), share=repr(n / busy))
                 for k, n in g.items()]
    return rows


def write(path, cols, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def diff(path, cols, rows):
    old = list(csv.DictReader(open(path, newline="")))
    cells = [(i, c) for i in range(max(len(old), len(rows))) for c in cols]
    bad = [(i, c) for i, c in cells if i >= len(old) or i >= len(rows) or old[i].get(c) != rows[i].get(c)]
    print(f"{os.path.basename(path)}: {len(cells) - len(bad)}/{len(cells)} cells agree"
          + (f"; first difference row {bad[0][0]} {bad[0][1]}" if bad else ""))
    return not bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=RAW)
    ap.add_argument("--rev", default="origin/main")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--mutate", default="none", choices=["none", "idle", "calls"])
    a = ap.parse_args()
    w, p = walk(a.raw, a.rev, a.mutate), profile(a.raw, a.rev, a.mutate)
    if not a.verify:
        if a.mutate != "none":
            sys.exit("export_walk_cost: a control is for --verify, not for writing the tables")
        write(WALK, WALK_COLS, w)
        write(PROF, PROF_COLS, p)
        print(f"wrote {WALK}: {len(w)} walk points; {PROF}: {len(p)} rows")
        return 0
    ok = diff(WALK, WALK_COLS, w)
    ok &= diff(PROF, PROF_COLS, p)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
