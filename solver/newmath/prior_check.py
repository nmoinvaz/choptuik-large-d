#!/usr/bin/env python3
"""Which stored periods of the solutions 2, 3 and 4 solved by rtshoot rest on the solver's prior alone? (#1326)

    python3 solver/newmath/prior_check.py list TREE ... --repos=REPO,REPO --out=POINTS.csv

TREE is a folder holding raw folders of the two raw-data repositories (I1328-rt-logs, I1326-third-dh610, I1326-lowd-mm5, I1326-third96-mm5,
I1326-low4-mm5, I1326-fourth-checks-mm5, I1326-s4low-win2), as `git archive` writes them. list finds for each point of hp/data/solutions_all_D.csv with
method RT, best 1 and grade solved the log of its solve, and from the log's lines which of rtshoot's three Newton paths made it:
noise (--noise, the weak directions fit with a prior), cut (--cut, the weak directions left at the start's values) and plain. Only the first has a prior.
It finds the stored state of each point among the .rts files of the REPOs (clones of the raw-data repositories, read from origin/main), by the period the
state itself gives, and the values other programs have at the same D: solutions_all_D.csv, solver/newmath/flow_period.csv, and the running check of the
flow program (flow_check_starts.csv of origin/wip/i1326-flowcheck).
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
            yield dict(D=Decimal(m[1]), Delta=Decimal(m[2]), M=M, log=os.path.relpath(path, tree), mode=mode_of(own), command=command_of(own), tree=tree)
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
                         mode=best["mode"] if best else "", log=best["log"] if best else "", command=best["command"] if best else "",
                         state=f"{state[0]}:{state[1]}" if state else "",
                         others="; ".join(f"{o[2]} {o[3]} {o[4] - float(Delta):+.1e}" + ("" if math.isnan(o[5]) else f" +- {o[5]:.1e}") for o in same)))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    count = {}
    for r in rows: count[r["solution"], r["table"], r["mode"]] = count.get((r["solution"], r["table"], r["mode"]), 0) + 1
    for k, n in sorted(count.items()): print(f"solution {k[0]} {k[1]} mode {k[2] or '-'}: {n}")
    print(f"{len(rows)} points, {missing} without a log, {sum(not r['state'] for r in rows)} without a state, {sum(bool(r['others']) for r in rows)} with another program's value")
    return 0


def main():
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if args[:1] == ["list"] and len(args) > 1 and "out" in kw: return list_points(args[1:], kw.get("repos", "").split(","), kw["out"])
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
