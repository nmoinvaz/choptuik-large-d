#!/usr/bin/env python3
"""What one point of #1153's tilted walk costs, how its start was made, and where its f64 Jacobian's time goes, as two
tables:

data/walk_cost.csv, one row per walk point W<n> of I1153-mm5/frontier/h22, D = 3.0109375 - (n + 1) 3.125e-5 (W0 is the
folder F, W1 the folder W). A point whose solve record the registry lists (data/raw_sources.csv, the rows of
export_tilted_lowD) has every column; a point with only a build log so far has the build columns, point and D. From the
solve record (*_M320.json) and its iterations (*_M320.jsonl): D, M, nodes, kt (the Taylor order), threads, plan_steps
(the plan's Taylor steps over every segment), valley_steps (the tilted valley segment's), own_valley_steps (the
converged state's own plan there, pilot.py's own_plan_steps), valley_headroom (valley_steps - own_valley_steps:
pilot.py's bar 5 needs it at least 0), newton_calls, call_s (each Newton call's seconds, in order), wall_s, peak_rss_mb,
seg_steps (each segment's steps, outward), start (built: the start march_rn.py --build --keep_chart made; copy: the
state of an earlier point; re-noded: W0's node_half.py start), start_state (the start file's name), rerun_state (for a
point re-run from its last state after it stopped at its call cap, the rerun's start; the record under the lane's name
is then the rerun's, *_first.json the first run's, and the point's calls, wall, chords and least margin are both runs'),
F_start (state 0's max|F|), F (the last state's), chord_rows (the iterations that ran chord steps), chord_steps (the
chord steps taken), margin_min (the least kernel margin over the solve's states), source. From the build's transcript
W<n>/build/build_start.out (build_start.sh KEEP=1) and its logs: build (yes, no, regated, or empty where no build ran;
regated: the build's own gate said no only on B2's margin clause, and the lane ran it as a built start under the later
gate, t5 m441: W59), build_s (the transcript's first time stamp to its last), model_margin and min_xxi (check B1's
numbers: the kept chart's model margin min(c - x + omega x_theta) and least x_xi at the predicted state), b1 and keep
(the B1 and KEEP verdicts; b1 reported from W59 on, where B1 is reported and not gated, and the gate is KEEP, state 0's
max|F| and B2's consistency clause), build_source (the log they come from: the build's own, <tag>_build.out, when it
ran, else the keep control's, <tag>_keep_build.out, which is the same build with the kept h moved by one ulp after B1,
so its B1 is the build's; since W23 that control stopped at B1 and the build never ran). The lane log probe_stop.txt
says for each point from W13 on whether it ran from a built or a copy start; the export checks that against start, and
the build's B1 numbers against the chart line of the same log, the keep control's and the gate line of build_start.out,
and exits 1 on a disagreement.

data/jacobian_profile.csv, one row per (profile, group) of the macOS samples that the registry lists for this reader
(role profile), from their "Sort by top of stack" section: profile, M, form (the D products the call ran), group,
self_samples (the samples whose innermost frame is in the group), share (of the busy samples: every sample but the
threads' idle wait, __psynch_cvwait). The section lists only functions with 5 samples or more.

    cd hp && python3 export_walk_cost.py [--raw CLONE] [--rev REV]            writes both tables
    cd hp && python3 export_walk_cost.py --verify [--raw CLONE] [--rev REV]   rebuilds them, compares cell by cell
    cd hp && python3 export_walk_cost.py --verify --mutate=NAME               the controls: each must fail --verify
      idle     the idle wait counted as busy
      calls    each point's last Newton call dropped
      control  the build columns read from the sign control's log, whose B1 tests a flipped h
      kind     a built start's file name not recognised, so every start reads as a copy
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
             "valley_headroom", "newton_calls", "call_s", "wall_s", "peak_rss_mb", "seg_steps", "start", "start_state",
             "rerun_state", "F_start", "F", "chord_rows", "chord_steps", "margin_min", "build", "build_s", "model_margin", "min_xxi", "b1",
             "keep", "source", "build_source"]
RECORD_COLS = WALK_COLS[1:WALK_COLS.index("margin_min") + 1] + ["source"]
PROF_COLS = ["profile", "M", "form", "group", "self_samples", "share"]
H22 = "I1153-mm5/frontier/h22"
POINT = re.compile(r"^I1153-mm5/frontier/h22/(W\d*|F)$")
NAMES = {"F": "W0", "W": "W1"}  # the walk's first two points have folders of their own names
LANE = f"{H22}/probe_stop.txt"  # the lanes' log: one "W<n> build passed" or "did not pass" line per built-or-copied point
BUILT = "h22wbs_D"  # march_rn.py --build's output: <tag>s_D<D>_M<M>.npz, with tag <point's tag>b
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


def ls(raw, rev, path):
    """the names in the tree path at rev, none if it is not there"""
    env = {k: v for k, v in os.environ.items() if k not in GIT_LOCATION_VARS}
    out = subprocess.run(["git", "-C", raw, "ls-tree", "--name-only", f"{rev}:{path}"], capture_output=True, text=True,
                         env=env)
    return out.stdout.split() if out.returncode == 0 else []


def seconds(stamp):
    h, m, s = map(int, stamp.split(":"))
    return 3600 * h + 60 * m + s


def start_kind(state, mutate):
    if BUILT in state and mutate != "kind":
        return "built"
    return "re-noded" if state.startswith("start_D") else "copy"


def record(raw, rev, path, mutate, bad):
    """the record columns of one registered point"""
    names = [n for n in ls(raw, rev, path) if n.endswith("_M320.json")]
    if len(names) > 1:
        # a point re-run from its last state keeps the rerun's tagged record beside its copy under the lane's name
        if len({git(raw, "show", f"{rev}:{path}/{n}") for n in names}) != 1:
            sys.exit(f"export_walk_cost: {path} has {len(names)} *_M320.json files that differ, not 1 or copies")
        names = sorted(names)[:1]
    if len(names) != 1:
        sys.exit(f"export_walk_cost: {path} has {len(names)} *_M320.json files, not 1")
    j = f"{path}/{names[0]}"
    runs = [j[:-5] + "_first.json", j] if j[:-5].split("/")[-1] + "_first.json" in ls(raw, rev, path) else [j]
    ms, calls, chords = [], [], []
    for jr in runs:                                     # the first run's, then the rerun's from its last state
        m = json.loads(git(raw, "show", f"{rev}:{jr}"))
        its = [json.loads(ln) for ln in git(raw, "show", f"{rev}:{jr[:-5]}.jsonl").splitlines() if ln.strip()]
        c = [r["t"] for r in its if r.get("t")]
        if len(c) != m["newton_calls"]:
            sys.exit(f"export_walk_cost: {jr}: {len(c)} timed iterations, {m['newton_calls']} Newton calls")
        ch = [r for r in its if "chords" in r]
        if m.get("chord_rows") is not None and m["chord_rows"] != len(ch):
            bad.append(f"{jr}: chord_rows {m['chord_rows']}, {len(ch)} iterations with chord steps")
        if ms and m["seg_steps"] != ms[0]["seg_steps"]:
            bad.append(f"{jr}: the rerun's plan differs from the first run's")
        ms.append(m), calls.extend(c), chords.extend(ch)
    if mutate == "calls":
        calls = calls[:-1]
    m0, m = ms[0], ms[-1]
    seg = m["seg_steps"]
    return dict(D=repr(m["D"]), M=str(m["M"]), nodes=str(len(seg) + 1), kt=str(m["kt"]), threads=str(m["threads"]),
                plan_steps=str(sum(seg)), valley_steps=str(m["steps_tilted"]), own_valley_steps=str(m["own_plan_steps"]),
                valley_headroom=str(m["steps_tilted"] - m["own_plan_steps"]),
                newton_calls=str(sum(r["newton_calls"] for r in ms)), call_s=" ".join(repr(t) for t in calls),
                wall_s=repr(sum(r["wall_s"] for r in ms)), peak_rss_mb=repr(max(r["peak_rss_mb"] for r in ms)),
                seg_steps=" ".join(map(str, seg)), start=start_kind(m0["state"], mutate), start_state=m0["state"],
                rerun_state=m["state"] if len(ms) > 1 else "", F_start=repr(m0["F_start"]), F=repr(m["F"]),
                chord_rows=str(len(chords)), chord_steps=str(sum(r["chords"] for r in chords)),
                margin_min=repr(min(r["margin_min"] for r in ms)), source=j)


def chart_line(text, where, bad):
    """the kept chart's model margin and min x_xi at the predicted state, as printed: march_rn.py prints the line before
    any control changes h"""
    got = re.findall(r"Z1's chart on the predicted state: model margin (\S+), min\(c - x\) \S+, min x_xi (\S+)$", text,
                     re.M)
    if len(got) != 1:
        bad.append(f"{where}: {len(got)} chart lines, not 1")
        return None, None
    return got[0]


def build(raw, rev, folder, mutate, bad):
    """the build columns of one point, from its build_start.sh transcript and march_rn.py's logs"""
    bdir = f"{folder}/build"
    names = ls(raw, rev, bdir)
    if "build_start.out" not in names:
        return dict(build="", build_s="", model_margin="", min_xxi="", b1="", keep="", build_source=""), None
    tr = git(raw, "show", f"{rev}:{bdir}/build_start.out")
    head = re.findall(r"^(\d\d:\d\d:\d\d) build start D (\S+) tag (\S+) ", tr, re.M)
    if len(head) != 1:
        sys.exit(f"export_walk_cost: {bdir}/build_start.out has {len(head)} build start lines, not 1")
    t0, D, tag = head[0]
    stamps = re.findall(r"^(\d\d:\d\d:\d\d) ", tr, re.M)
    verdict = tr.strip().splitlines()[-1]
    if not verdict.startswith(("BUILD yes ", "BUILD no ")):
        sys.exit(f"export_walk_cost: {bdir}/build_start.out ends without a BUILD line")
    built = f"{tag}_build.out" in names
    log = f"{bdir}/{tag}_sign_build.out" if mutate == "control" else f"{bdir}/{tag}_{'' if built else 'keep_'}build.out"
    text = git(raw, "show", f"{rev}:{log}")
    margin, xxi = chart_line(text, log, bad)
    b1 = re.findall(r"^\S+ B1: (pass|FAIL): model margin (\S+) \(bar \S+\), min x_xi (\S+) \(bar", text, re.M)
    b1 += [("reported",) + g for g in re.findall(r"^\S+ B1 \(reported, not gated\): (?:at or above|below) its bar: "
                                                 r"model margin (\S+) \(bar \S+\), min x_xi (\S+) \(bar", text, re.M)]
    # B2 from W59 on: both clauses gated (W59, m439) or the consistency clause only (m445); (verdict, only, diff, bar)
    b2 = re.findall(r"^\S+ B2: (pass|FAIL): kernel margin \S+ (\(consistency clause only\), |\(bar \S+\), )model \S+, "
                    r"difference (\S+) \(bar (\S+)\)", text, re.M)
    if len(b1) != 1 or b1[0][1:] != (margin, xxi):
        bad.append(f"{log}: B1 tests {b1}, not the kept chart's margin {margin} and min x_xi {xxi}")
    keep = re.findall(r"^\S+ KEEP: (pass|FAIL): ", text, re.M) if built else []
    if built:  # the keep control is the same build up to B1: its chart line must be the build's
        kc = chart_line(git(raw, "show", f"{rev}:{bdir}/{tag}_keep_build.out"), f"{bdir}/{tag}_keep_build.out", bad)
        if kc != (margin, xxi):
            bad.append(f"{bdir}: the keep control's chart line {kc}, the build's {(margin, xxi)}")
    yes = verdict.startswith("BUILD yes ")
    gate = re.search(r" B1 (\S+) (?:\([^)]*\) )?B2 ", verdict)
    reported = b1[:1] == [("reported", margin, xxi)]
    passed = (b2[:1] == [("pass",) + b2[0][1:]] and len(b2) == 1) if reported else b1[:1] == [("pass", margin, xxi)]
    if yes != (built and passed and keep == ["pass"]) or (yes and gate[1] != margin):
        bad.append(f"{bdir}: {verdict[:60]}..., but B1 {b1}, B2 {b2}, KEEP {keep}, the gate's B1 {gate and gate[1]}")
    # a build whose own gate failed only B2's margin clause (consistency within its bar) passes the later gate
    regated = (not yes and built and reported and keep == ["pass"] and len(b2) == 1 and b2[0][1].startswith("(bar")
               and float(b2[0][2]) <= float(b2[0][3]))
    return dict(build="yes" if yes else "regated" if regated else "no",
                build_s=str((seconds(stamps[-1]) - seconds(t0)) % 86400),
                model_margin=margin or "", min_xxi=xxi or "", b1=b1[0][0] if b1 else "", keep=keep[0] if keep else "",
                build_source=log), D


def lane_kinds(raw, rev):
    """{point: built or copy}, from the last build line of each point in the lanes' log"""
    kinds = {}
    for n, how in re.findall(r"^\S+ lane \w+: (W\d+) build (passed|did not pass)", git(raw, "show", f"{rev}:{LANE}"),
                             re.M):
        kinds[n] = "built" if how == "passed" else "copy"
    return kinds


def walk(raw, rev, mutate):
    rows, bad, seen = [], [], set()
    for path, _ in pairs("export_tilted_lowD"):
        if POINT.match(path):
            seen.add(path.rsplit("/", 1)[1])
            rows.append(dict(point=NAMES.get(path.rsplit("/", 1)[1], path.rsplit("/", 1)[1]),
                             **record(raw, rev, path, mutate, bad)))
    if not rows:
        sys.exit("export_walk_cost: no walk points registered")
    # points that have a build log but no registered record yet (their solve is running); a build still running (its
    # transcript has no BUILD line yet) is left out
    for f in ls(raw, rev, H22):
        if re.fullmatch(r"W\d+", f) and f not in seen and "build" in ls(raw, rev, f"{H22}/{f}"):
            names = ls(raw, rev, f"{H22}/{f}/build")
            tr = git(raw, "show", f"{rev}:{H22}/{f}/build/build_start.out") if "build_start.out" in names else ""
            if tr and not re.search(r"^BUILD (yes|no) ", tr, re.M):
                print(f"export_walk_cost: {f}'s build is still running, left out")
                continue
            rows.append(dict(point=f, **{c: "" for c in RECORD_COLS}))
    lanes = lane_kinds(raw, rev)
    for r in rows:
        folder = f"{H22}/{dict((v, k) for k, v in NAMES.items()).get(r['point'], r['point'])}"
        b, D = build(raw, rev, folder, mutate, bad)
        r.update(b)
        if D is not None and r["D"] and float(D) != float(r["D"]):
            bad.append(f"{folder}: the build's D {D}, the record's {r['D']}")
        r["D"] = r["D"] or repr(float(D))
        if r["start"] and r["point"] in lanes and lanes[r["point"]] != r["start"]:
            bad.append(f"{r['point']}: start {r['start']} ({r['start_state']}), the lane log says {lanes[r['point']]}")
        if r["start"] == "built" and r["build"] not in ("yes", "regated"):
            bad.append(f"{r['point']}: a built start without a passed build")
    for b in bad:
        print("export_walk_cost: disagreement:", b)
    return sorted(rows, key=lambda r: -float(r["D"])), not bad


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
    ap.add_argument("--mutate", default="none", choices=["none", "idle", "calls", "control", "kind"])
    a = ap.parse_args()
    (w, agree), p = walk(a.raw, a.rev, a.mutate), profile(a.raw, a.rev, a.mutate)
    if not a.verify:
        if a.mutate != "none":
            sys.exit("export_walk_cost: a control is for --verify, not for writing the tables")
        if not agree:
            sys.exit("export_walk_cost: the sources disagree (above); nothing written")
        write(WALK, WALK_COLS, w)
        write(PROF, PROF_COLS, p)
        print(f"wrote {WALK}: {len(w)} walk points; {PROF}: {len(p)} rows")
        return 0
    ok = diff(WALK, WALK_COLS, w)
    ok &= diff(PROF, PROF_COLS, p)
    return 0 if ok and agree else 1


if __name__ == "__main__":
    sys.exit(main())
