#!/usr/bin/env python3
"""Which stored periods of the solutions 2, 3 and 4 solved by rtshoot rest on the solver's prior alone? (#1326)

    python3 solver/newmath/prior_check.py list TREE ... --repos=REPO,REPO --out=POINTS.csv

    python3 solver/newmath/prior_check.py pilot TREE ... --repos=REPO,REPO --out=CASES.csv
    python3 solver/newmath/prior_check.py run CASES.csv DIR --repos=REPO,REPO --exe=RTSHOOT [--priors=1e-3,1e-5] [--jobs=2 --threads=3 --memory=8 --cap=5400]
    python3 solver/newmath/prior_check.py table CASES.csv DIR ... --out=RESULT.csv
    python3 solver/newmath/prior_check.py control DIR --repos=REPO,REPO --exe=RTSHOOT [--mutate=same_prior]
    python3 solver/newmath/prior_check.py plot solver/newmath/prior_check_pilot.csv [--check] [--mutate=ratio]

The committed tables: list writes solver/newmath/prior_check_points.csv, every point with its stored error, M, log, state file and other
programs' values (verdict: not run, no prior or no log, since the test was stopped at the pilot). table writes solver/newmath/prior_check_pilot.csv from the pilot's cases and the control's (CASES.csv may be a
comma-separated list), and solver/newmath/prior_check_noise12.csv from three cases at noise 1e-12 (--noise=1e-12 as the last flag) of
solutions 4 and 5. plot draws solver/newmath/prior_check.svg from the first; --check exits 1
if the file differs, as it must with --mutate=ratio.

TREE is a folder holding raw folders of the two raw-data repositories (I1328-rt-logs, I1326-third-dh610, I1326-lowd-mm5, I1326-third96-mm5,
I1326-low4-mm5, I1326-fourth-checks-mm5, I1326-s4low-win2), as `git archive` writes them. list finds for each point of hp/data/solutions_all_D.csv with
method RT, best 1 and grade solved the log of its solve, and from the log's lines which of rtshoot's three Newton paths made it:
noise (--noise, the weak directions fit with a prior), cut (--cut, the weak directions left at the start's values) and plain. Only the first has a prior.
It finds the stored state of each point among the .rts files of the REPOs (clones of the raw-data repositories, read from origin/main), by the period the
state itself gives, and the values other programs have at the same D: solutions_all_D.csv, solver/newmath/flow_period.csv, and the running check of the
flow program (flow_check_starts.csv of origin/wip/i1326-flowcheck).

A case is one stored state with the flags of one noise stage: the stored solve's last, or, for a state made without --noise, the ladder's flags at its M
with noise 1e-26. The error compared is the first one printed, at the stored state, so the flags end there: one Jacobian in the run's own arithmetic
(no --fast, --iter=1), as the last ones of the stored solves. run solves each case once for each --prior into DIR/<case>.p<prior>.log, and skips the
logs that are already complete. --memory bounds the sum of the concurrent runs' peaks in GB.

table reads the first error each log printed and the period it goes with (the printed one plus the move printed beside it). A case is flagged, verdict
prior, if the error grows more than 10 times for a prior 100 times larger: near 100 it is the prior's width, near 1 the rows fix the period.

control runs the test on two planted systems made from one stored state of solution 2 at M = 48, through the same program: one with the equations' and
the constraint's weights switched off, so that only the prior holds the period, and one with the constraint taken as certain. It exits 0 if the first is
flagged and the second is not. --mutate=same_prior compares two runs at the same prior, and must exit 1.
"""
import csv
import glob
import math
import os
import re
import statistics
import struct
import subprocess
import sys
import threading
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TABLE = os.path.join(ROOT, "hp", "data", "solutions_all_D.csv")
SOLUTIONS = "234"
SOLVED = re.compile(r"^(?:\[ *[\d.]+ s\] )?SOLVED.*? D ([\d.]+) Delta ([\d.]+)(?: M (\d+))?")
NEWTON = re.compile(r"Newton .*; (\d+) unknowns")
AT = re.compile(r"^\[ *[\d.]+ s\] D \S+ M (\d+) kc")      # rtshoot walk names its M here
SAME = Decimal("2e-12")


def read(path):
    with open(path, newline="") as f: return list(csv.DictReader(f))


def stored():
    return [r for r in read(TABLE) if r["solution"] in SOLUTIONS and r["method"] == "RT" and r["best"] == "1" and r["grade"] == "solved"]


def mode_of(lines):
    """the Newton path of one solve, from what it printed"""
    text = "\n".join(lines)
    if re.search(r"^ +noise \S+: strong", text, re.M): return "noise"
    if re.search(r"^ +cut \S+ step", text, re.M): return "cut"
    if re.search(r"^ +Newton \|F\|", text, re.M): return "plain"
    return "unknown"


def command_of(lines):
    return next((s.strip() for s in lines if " newton " in s and "--" in s), "")


def solves(tree):
    """each SOLVED line of each log under tree, with the lines of its own solve"""
    for path in sorted(glob.glob(os.path.join(tree, "**", "*.log"), recursive=True)):
        with open(path, errors="replace") as f: lines = f.read().splitlines()
        first, size, walked = 0, None, 0
        for i, line in enumerate(lines):
            m = NEWTON.search(line)
            if m: size = int(m[1])
            m = AT.match(line)
            if m: walked = int(m[1])
            m = SOLVED.match(line)
            if not m: continue
            own = lines[first:i + 1]
            # without an M on its line: the walk's, or from 7 fields at each of 8 nodes, 3 at the center, 4 at the light cone, and mu
            M = int(m[3]) if m[3] else walked or ((size - 1) // 63 if size else 0)
            yield dict(D=Decimal(m[1]), Delta=Decimal(m[2]), M=M, log=os.path.relpath(path, tree), mode=mode_of(own), command=command_of(own), lines=own, tree=tree)
            first = i + 1


def git(repo, *args, data=None):
    return subprocess.run(["git", "-C", repo, *args], input=data, capture_output=True, check=True).stdout


def read_state(text):
    """(D, M, Delta) of a state file: Delta = 4 pi mu + 2 pi mean of the second field's harmonics at the first node"""
    lines = text.split("\n")
    head, i = {}, 1
    while lines[i].split()[0] != "n":
        w = lines[i].split()
        head[w[0]] = w[1:]
        i += 1
    if "D" not in head: return None
    rows = [[struct.unpack(">d", bytes.fromhex(v))[0] for v in line.split()] for line in lines[i + 1:] if line]
    M = int(head["M"][0])
    mean = math.fsum(v for r in rows[M:2 * M] for v in r) / M
    return float(head["D"][0]), M, 4 * math.pi * math.fsum(rows[-1]) + 2 * math.pi * mean


def states(repos):
    """every state file of the two issues' raw folders"""
    for repo in repos:
        tree = [line.split(None, 3) for line in git(repo, "ls-tree", "-r", "origin/main").decode().splitlines()]
        rts = [(w[2], w[3]) for w in tree if w[3].endswith(".rts") and re.match(r"I132[68]", w[3])]
        shas = "".join(sha + "\n" for sha, _ in rts).encode()
        # a partial clone would otherwise ask for one blob at a time
        if subprocess.run(["git", "-C", repo, "config", "--get", "remote.origin.partialclonefilter"], capture_output=True).returncode == 0:
            git(repo, "-c", "fetch.negotiationAlgorithm=noop", "fetch", "origin", "--no-tags", "--no-write-fetch-head", "--recurse-submodules=no",
                "--filter=blob:none", "--stdin", data=shas)
        blobs, at = git(repo, "cat-file", "--batch", data=shas), 0
        for sha, name in rts:
            end = blobs.index(b"\n", at)
            size = int(blobs[at:end].split()[2])
            text, at = blobs[end + 1:end + 1 + size].decode(errors="replace"), end + size + 2
            if not text.startswith("rtshoot 1"): continue
            got = read_state(text)
            if got: yield (os.path.basename(repo.rstrip("/")), name, *got)


def number(text):
    """the error column holds a word when there is no bound"""
    try: return float(text)
    except ValueError: return float("nan")


def others():
    """(solution, D, program, grade, Delta, error) of the values other programs have"""
    for r in read(TABLE):
        if r["solution"] in SOLUTIONS and r["method"] != "RT" and r["grade"] in ("solved", "preliminary") and r["D"] != "inf":
            yield r["solution"], float(r["D"]), r["method"], r["grade"], float(r["Delta"]), number(r["error"])
    for r in read(os.path.join(ROOT, "solver", "newmath", "flow_period.csv")):
        if r["solution"] in SOLUTIONS: yield r["solution"], float(r["D"]), "flow", "solved", float(r["period"]), float(r["error"])
    text = subprocess.run(["git", "-C", ROOT, "show", "origin/wip/i1326-flowcheck:solver/newmath/flow_check_starts.csv"], capture_output=True, text=True).stdout
    runs = {}
    for r in csv.DictReader(text.splitlines()):
        # its h is the half period, and the bumped starts and the resolution changes are left to its own table
        if r["status"] == "converged": runs.setdefault((r["solution"], float(r["D"])), []).append(2 * float(r["h"]))
    for (solution, D), v in runs.items():
        if solution in SOLUTIONS: yield solution, D, "flow check, running", "preliminary", statistics.median(v), max(v) - min(v)


def list_points(trees, repos, out):
    found = [s for t in trees for s in solves(t)]
    held = list(states(repos))
    other = list(others())
    rows, missing = [], 0
    for p in stored():
        D, Delta, M = Decimal(p["D"]), Decimal(p["Delta"]), int(p["M"])
        tol = max(SAME, Decimal(1).scaleb(Delta.as_tuple().exponent))
        hit = [s for s in found if abs(s["D"] - D) < Decimal("1e-11") and abs(s["Delta"] - Delta) <= tol and s["M"] == M]
        best = min(hit, key=lambda s: (abs(s["Delta"] - Delta), not s["command"], s["log"]), default=None)
        missing += best is None
        beside = best["log"][:-4] + ".rts" if best else ""
        state = [h for h in held if abs(h[2] - float(D)) < 1e-11 and h[3] == M and abs(h[4] - float(Delta)) < 1e-11]
        state = min(state, key=lambda h: (h[1] != beside, h[1]), default=None)
        same = [o for o in other if o[0] == p["solution"] and abs(o[1] - float(D)) < 1e-9]
        rows.append(dict(solution=p["solution"], D=p["D"], M=p["M"], Delta=p["Delta"], error=p["error"], table=os.path.basename(p["source"]),
                         mode=best["mode"] if best else "", log=best["log"] if best else "",
                         state=f"{state[0]}:{state[1]}" if state else "",
                         others="; ".join(f"{o[2]} {o[3]} {o[4] - float(Delta):+.1e}" + ("" if math.isnan(o[5]) else f" +- {o[5]:.1e}") for o in same),
                         verdict="no log" if not best else "not run" if best["mode"] == "noise" else "no prior"))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    count = {}
    for r in rows: count[r["solution"], r["table"], r["mode"]] = count.get((r["solution"], r["table"], r["mode"]), 0) + 1
    for k, n in sorted(count.items()): print(f"solution {k[0]} {k[1]} mode {k[2] or '-'}: {n}")
    print(f"{len(rows)} points, {missing} without a log, {sum(not r['state'] for r in rows)} without a state, {sum(bool(r['others']) for r in rows)} with another program's value")
    return 0


# rtshoot's peak memory in GB by harmonics with exact factors: 96 and 128 from time -l lines of earlier solves, above by the square of M
MEMORY = {48: 0.8, 64: 1.5, 96: 2.9, 128: 4.0, 160: 6.5, 192: 12.0, 224: 16.0, 256: 21.0}
PILOT = (("5", "6", "I1326-low5-mm5/walk/M128/6", "-1.0e-4"), ("5", "6.25", "I1326-low5-mm5/walk/M96/6.25", "-1.8e-8"),
         ("4", "4", "I1326-low4-mm5/s4walk/fine128b/4", "-1.4e-11"), ("4", "5", "I1326-fourth-checks-mm5/s4/fine128/5", "+4e-14"))
NOTE = re.compile(r"by the rows ([\d.e+-]+)")
STAGE = re.compile(r"noise (\S+): strong .*; C (\S+); weak step (\S+), Delta (\S+) (\S+) \+- (\S+); (\d+) s")


def flags_of(lines, M):
    """the flags of one noise stage for the state this log made"""
    flags = dict(w[2:].split("=", 1) for w in command_of(lines).split() if w.startswith("--"))
    if "noise" not in flags:
        flags = dict(kc=str(max(120, 2 * M)), ks="240", weak=str(2 * M + 32), fast="1", iter="8", noise="1e-26", tau_c="1e-9", tol="1e-8")
        flags["pass"] = "1e-4"
    # a wrapper of the stored runs added this one and said so
    if any("and --full=1" in line for line in lines): flags["full"] = "1"
    kept = next((m[1] for line in lines if (m := re.search(r"stage (\S+) kept", line))), None)
    flags["noise"] = kept or flags["noise"].split(",")[-1]
    flags.pop("accept", None)
    flags.pop("prior", None)
    # the error at the stored state needs one Jacobian, and exact factors as the last ones of the stored solves: without --fast it is the first
    flags.pop("fast", None)
    flags["iter"] = "1"
    return " ".join(f"--{k}={v}" for k, v in flags.items())


def case(found, solution, D, M, Delta, log, state, mode, off=""):
    # a log may hold several solves one after another: the one of this state is the one that ended at its period
    lines = next(s["lines"] for s in found if s["log"] == log and abs(float(s["Delta"]) - float(Delta)) < 1e-11)
    notes = [m[1] for line in lines if line.startswith("SOLVED") and (m := NOTE.search(line))]
    return dict(case=f"s{solution}_D{D}_M{M}", solution=solution, D=D, M=M, Delta=Delta, mode=mode, off=off, state=state,
                error=notes[-1] if notes and mode == "noise" else "", flags=flags_of(lines, int(M)))


def write_rows(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def pilot(trees, repos, out):
    held = {(h[0], h[1]): h for h in states(repos)}
    found = [s for t in trees for s in solves(t)]
    rows = []
    for solution, D, base, off in PILOT:
        h = next(h for (repo, name), h in held.items() if name == base + ".rts")
        rows.append(case(found, solution, D, h[3], f"{h[4]:.13f}", base + ".log", f"{h[0]}:{h[1]}", "noise", off))
    write_rows(out, rows)
    for r in rows: print(r["case"], r["error"], r["flags"])
    return 0


def run(cases, out, repos, exe, priors, jobs, threads, memory, cap):
    os.makedirs(os.path.join(out, "states"), exist_ok=True)
    where = {os.path.basename(r.rstrip("/")): r for r in repos}
    cond, used = threading.Condition(), []

    def one(c, prior, need):
        stem = os.path.join(out, f"{c['case']}.p{prior}")
        start = os.path.join(out, "states", c["case"] + ".rts")
        repo, name = c["state"].split(":", 1)
        with open(start, "wb") as f: f.write(git(where[repo], "show", "origin/main:" + name))
        cmd = ["/usr/bin/time", "-l", exe, "newton", start, stem + ".rts", *c["flags"].split(), "--prior=" + prior]
        with open(stem + ".log", "w") as f:
            f.write(" ".join(cmd) + "\n")
            f.flush()
            try:
                rc = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, env=dict(os.environ, RAYON_NUM_THREADS=str(threads)), timeout=cap).returncode
            except subprocess.TimeoutExpired:
                rc = "cap"
            f.write(f"END rc {rc}\n")
        print(f"{c['case']} prior {prior}: rc {rc}", flush=True)
        with cond:
            used.remove(need)
            cond.notify_all()

    def done(c, prior):
        path = os.path.join(out, f"{c['case']}.p{prior}.log")
        if not os.path.exists(path): return False
        with open(path, errors="replace") as f: return re.search(r"^END rc \d", f.read(), re.M) is not None

    # rtshoot exits 1 on NOT SOLVED, which one Jacobian may well print, so any exit code is a finished run
    waiting = [(c, prior) for prior in priors for c in read(cases) if not done(c, prior)]
    workers = []
    with cond:
        while waiting:
            fits = lambda: next((j for j in waiting if len(used) < jobs and (not used or sum(used) + MEMORY[int(j[0]["M"])] <= memory)), None)
            cond.wait_for(fits)
            c, prior = job = fits()
            waiting.remove(job)
            used.append(MEMORY[int(c["M"])])
            workers.append(threading.Thread(target=one, args=(c, prior, used[-1])))
            workers[-1].start()
    for w in workers: w.join()
    return 0


FLAG = 10.0


def first_error(path):
    """(period, error) at the first weak solve of a log, as decimals, or None"""
    if not os.path.exists(path): return None
    with open(path, errors="replace") as f:
        for line in f:
            if m := STAGE.search(line): return Decimal(m[4]) + Decimal(m[5]), Decimal(m[6])
    return None


def judge(cases, dirs, priors=("1e-5", "1e-3")):
    for c in cases:
        got = []
        for prior in priors:
            found = [first_error(os.path.join(d, f"{c['case']}.p{prior}.log")) for d in dirs]
            got.append(next((g for g in found if g), None))
        row = dict(case=c["case"], solution=c["solution"], D=c["D"], M=c["M"], miss=c.get("off", ""), state_Delta=c["Delta"], stored_error=c["error"])
        for prior, g in zip(priors, got):
            row["period_" + prior] = f"{g[0]:.20f}" if g else ""
            row["error_" + prior] = f"{g[1]:.1e}" if g else ""
        ratio = float(got[1][1] / got[0][1]) if all(got) and got[0][1] else None
        row["ratio"] = "" if ratio is None else f"{ratio:.3g}"
        row["ratio_stored"] = f"{float(got[1][1]) / float(c['error']):.3g}" if got[1] and c["error"] else ""
        row["verdict"] = "not run" if ratio is None else "prior" if ratio > FLAG else "equations"
        yield row


def table(cases, dirs, out):
    rows = list(judge([c for path in cases.split(",") for c in read(path)], dirs))
    write_rows(out, rows)
    for r in rows: print(r["solution"], r["D"], r["M"], r["error_1e-5"], r["error_1e-3"], r["ratio"], r["verdict"])
    return 0


CONTROL = (6.8515625, 48)
PLANTS = (("unfixed", dict(noise="1e30", tau_c="1e30"), "prior"), ("fixed", dict(tau_c="1e-30"), "equations"))


def control(out, repos, exe, mutate, jobs, threads, memory, cap):
    if mutate not in (None, "same_prior"): sys.exit(__doc__)
    D, M, Delta, name, repo = next((h[2], h[3], h[4], h[1], h[0]) for h in states(repos) if abs(h[2] - CONTROL[0]) < 1e-9 and h[3] == CONTROL[1])
    rows = []
    for plant, change, _ in PLANTS:
        flags = dict(w[2:].split("=", 1) for w in flags_of([], M).split())
        flags.update(change)
        rows.append(dict(case="plant_" + plant, solution="2", D=D, M=M, Delta=f"{Delta:.13f}", error="", state=f"{repo}:{name}",
                         flags=" ".join(f"--{k}={v}" for k, v in flags.items())))
    os.makedirs(out, exist_ok=True)
    cases = os.path.join(out, "control_cases.csv")
    write_rows(cases, rows)
    priors = ("1e-5", "1e-5") if mutate else ("1e-5", "1e-3")
    run(cases, out, repos, exe, list(dict.fromkeys(priors)), jobs, threads, memory, cap)
    bad = 0
    for (plant, _, want), r in zip(PLANTS, judge(rows, [out], priors)):
        ok = r["verdict"] == want
        bad += not ok
        print(f"planted {plant}: errors {r['error_' + priors[0]]} and {r['error_' + priors[1]]}, ratio {r['ratio']}, verdict {r['verdict']}, want {want}: {'ok' if ok else 'FAILED'}")
    return 1 if bad else 0


LABEL = {"s5_D6_M128": ("solution 5, D 6", "known wrong"), "s5_D6.25_M96": ("solution 5, D 6.25", "known wrong"),
         "s4_D4_M128": ("solution 4, D 4", "known right"), "s4_D5_M128": ("solution 4, D 5", "known right"),
         "plant_unfixed": ("planted", "only the prior"), "plant_fixed": ("planted", "rows fix it")}
DRAWN = (("miss", "known miss of the period", 7), ("error_1e-5", "printed error, prior 1e-5", 0), ("error_1e-3", "printed error, prior 1e-3", 1))


def draw(rows):
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    from data_graphs import GRID, INK, INK_SOFT, SERIES, Axis, Svg, legend, marker
    svg = Svg(860)
    svg.text(20, 26, "The prior test flags neither of the two periods known to be wrong", size=15, fill=INK, weight="bold")
    svg.text(20, 45, "Errors in \u0394 from one exact Jacobian at each stored state. A ratio near 100 means the error is the prior's width; 1, that it is not.", size=11)
    legend(svg, 840, 68, [(name, SERIES[i]) for _, name, i in DRAWN])
    top, bottom, left = 84, 400, 86
    y = Axis(1e-27, 1e-2, bottom, top, log=True)
    for e in range(-26, -1, 4):
        svg.line(left, y(10.0 ** e), 840, y(10.0 ** e), GRID)
        svg.text(left - 8, y(10.0 ** e) + 4, f"1e{e}", size=11, anchor="end", tabular=True)
    svg.add(f'<text x="24" y="{(top + bottom) / 2:.0f}" font-size="12" fill="{INK}" text-anchor="middle" '
            f'transform="rotate(-90 24 {(top + bottom) / 2:.0f})">size of the miss or error in \u0394</text>')
    step = (840 - left) / len(rows)
    for n, r in enumerate(rows):
        x = left + step * (n + 0.5)
        for (column, name, i), dx, shape in zip(DRAWN, (-16, 0, 16), ("diamond", "circle", "square")):
            if r[column]:
                v = abs(float(r[column]))
                marker(svg, shape, x + dx, y(v), SERIES[i], f"{name}: {v:.1e}")
        for line, text in enumerate((*LABEL[r["case"]], f"ratio {r['ratio']}", "flagged" if r["verdict"] == "prior" else "passes")):
            svg.text(x, bottom + 18 + 15 * line, text, size=11, fill=INK if line in (0, 3) else INK_SOFT, anchor="middle", weight="bold" if line == 3 else "normal")
    return svg.finish(bottom + 76)


def plot(path, check, mutate):
    if mutate not in (None, "ratio"): sys.exit(__doc__)
    rows = read(path)
    if mutate: rows[0]["ratio"] = "100"
    text, out = draw(rows), os.path.join(os.path.dirname(os.path.abspath(path)), "prior_check.svg")
    if check:
        with open(out) as f: same = f.read() == text
        print(f"{out}: {'matches' if same else 'DIFFERS from'} {path}")
        return 0 if same else 1
    with open(out, "w") as f: f.write(text)
    return 0


def main():
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if args[:1] == ["list"] and len(args) > 1 and "out" in kw: return list_points(args[1:], kw.get("repos", "").split(","), kw["out"])
    repos = kw.get("repos", "").split(",")
    if args[:1] == ["pilot"] and len(args) > 1 and "out" in kw: return pilot(args[1:], repos, kw["out"])
    if args[:1] == ["table"] and len(args) > 2 and "out" in kw: return table(args[1], args[2:], kw["out"])
    if args[:1] == ["plot"] and len(args) == 2: return plot(args[1], "check" in kw, kw.get("mutate"))
    limits = (int(kw.get("jobs", 2)), int(kw.get("threads", 3)), float(kw.get("memory", 8)), float(kw.get("cap", 5400)))
    if args[:1] == ["control"] and len(args) == 2 and "exe" in kw: return control(args[1], repos, kw["exe"], kw.get("mutate"), *limits)
    if args[:1] == ["run"] and len(args) == 3 and "exe" in kw:
        return run(args[1], args[2], repos, kw["exe"], kw.get("priors", "1e-3,1e-5").split(","), *limits)
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
