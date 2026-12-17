#!/usr/bin/env python3
"""Every timing of hp's f64 Newton call that bears on the kernel slowdown of #1296 (37da2258, "the Taylor recurrence in
7.5 Cauchy sums per order, not 12"), one row per measured run, in data/kernel_timings.csv.

Each run is read from its record in the raw-data repository (git objects only, `git show REV:path`, so the clone needs a
fetch, never a checkout). SOURCES below lists the records, one line per folder (or per group of runs in one folder);
BUILDS the kernels they ran; MACHINES the CPUs. Readers:
  bench        a `hp/i1295/bench_step.py step` record (<run>.json: t_call, t_jac, threads), with its `/usr/bin/time -l`
               output in <run>.time, in <run>.log, or in a run log given by the source (the `=== <kernel> <n> HH:MM:SS
               load {..}` blocks of I1295-mac/kernel_ab, which also give the 1-minute load at the start); a
               load_<run>.log beside it (a sample a minute) gives the load at the start and its median, and a
               thermal_starts.log the Thermal Budget at the start
  walk         a point of #1153's walk (*_M320.json and .jsonl, as export_walk_cost.py reads them); its kernel is the
               venv that run_<point>.out.venv beside its folder names, or the map's "" where that file is absent
  rii          a `hp/i1274/rii.py run` log: the `newton k:` lines' seconds, the factor `M(sigma)` line's, and the
               `/usr/bin/time` output (GNU -v or macOS -l) after them
  step_timing  a `step_timing_check.py --reps 6` log of I1153-dh170/kernel_ab (time_<n>_<B>.log): the six block calls'
               wall seconds are the Newton calls, the dense calls' Jacobian entries the Jacobian; the load at the start
               from the folder's driver log (`run <n> build <B> load ...`)
Columns: machine, cpu, threads, procs (processes of this kind running at once), comparison (the set the run is timed
in), role (base: the comparison's reference kernel; test otherwise), build (BUILDS key), venv, kernel_commit (hp's
commit; empty where the record names none), multidouble, form, run, state, M, tilted, plan_steps (the steps of the plan
the Newton calls ran, where the record gives it: a walk point's steps_tilted, step_timing's "plan steps"), calls, call_s
(each Newton call's seconds, as recorded), call_mean_s, jacobian_mean_s, factor_s, user_s, max_rss_mb, instructions,
cycles, ipc (instructions / cycles, of the whole process: for rii runs that includes the factor), load_start (1-minute
load average at the start), load_median (its median over the run's samples), thermal_budget_start (macOS's Thermal
Budget at the start, as macm3's thermal_starts.log reads it from the unified log; 65000 where it logs 'cap'; unit not
verified), source, raw_commit (the last raw commit that changed the source at REV). An empty cell is a value the run did
not record. macOS `time -l` counts instructions and cycles of the process it starts; where that is a wrapper (`nice
timeout python ...`) the counts are the wrapper's, under 1e6 per user-CPU second against about 6e9 for a run, and are
left out (WRAPPER).

    cd hp && python3 export_kernel_timings.py [--raw CLONE] [--rev REV]            writes the table
    cd hp && python3 export_kernel_timings.py --verify [--raw CLONE] [--rev REV]   rebuilds it from the records and the
                                                                                   build citations, compares every cell
    cd hp && python3 export_kernel_timings.py --verify --mutate=cell|build         the controls: each must fail --verify
      cell   one cell of the rebuilt table changed (the first row's call_mean_s, +0.1 s)
      build  one build's multidouble version changed (dh370's 55e8acb2 build to 10.2.0), which its citation lacks

A new folder is one line in SOURCES. A kernel not in BUILDS goes into that line's map as a tuple (key, venv, commit,
multidouble, form, cite), on the base build's machine; a new form also needs a color in plot_kernel_timings.py's
FORM_SLOT. --verify reads REV, so a table built before a source grew fails it at a later REV.
"""
import argparse
import csv
import fnmatch
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from raw_sources import GIT_LOCATION_VARS  # noqa: E402

RAW = os.path.join(HERE, "..", "..", "choptuik-large-d-raw")
OUT = os.path.join(HERE, "data", "kernel_timings.csv")
COLS = ["machine", "cpu", "threads", "procs", "comparison", "role", "build", "venv", "kernel_commit", "multidouble",
        "form", "run", "state", "M", "tilted", "plan_steps", "calls", "call_s", "call_mean_s", "jacobian_mean_s",
        "factor_s", "user_s", "max_rss_mb", "instructions", "cycles", "ipc", "load_start", "load_median", "thermal_budget_start", "source", "raw_commit"]
WRAPPER = 1e6

# machine: (CPU, the raw file that names it)
MACHINES = {
    "mm5": ("Apple M5 Pro", "I1295-mm5/README.md"),
    "mac": ("Apple M5", "I1295-mac/README.md"),
    "macm3": ("Apple M3", "I1274-macm3/README.md"),
    "dh370": ("i7-8700", "I1274-dh370/d30990625_m320_h22/README.md"),
    "dh610": ("i7-12700", "I1274-dh610/d3108125_m320_h22/README.md"),
    "dh170": ("i7-7700", "I1153-dh170/kernel_ab/README.md"),
}
# build: (machine, venv, hp commit or "", multidouble, form, the raw file that states the build). --verify checks that
# the citation names the commit, and names the multidouble version or the commit's hp/Cargo.toml pins it.
BUILDS = {
    "mm5-1274": ("mm5", "venv-1274", "65bdff00", "7.3.0", "old", "I1295-mm5/forecast.md"),
    "mm5-1294": ("mm5", "venv-1294", "55e8acb2", "10.3.0", "main", "I1294-mm5/README.md"),
    "mm5-1295": ("mm5", "venv-1295", "d1d5147d", "10.3.0", "lanetilt", "I1295-mm5/README.md"),
    "mm5-1295-fft": ("mm5", "venv-1295", "d1d5147d", "10.3.0", "lanetilt+fft", "I1295-mm5/README.md"),
    "mac-1239s": ("mac", "venv-1239s", "", "7.3.0", "old", "I1295-mac/README.md"),
    "mac-mid": ("mac", "bench-lowd/venv-base", "9781a75f", "9.0.0", "main", "I1295-mac/README.md"),
    "mac-fft": ("mac", "venv-fft", "", "10.2.0", "main", "I1295-mac/README.md"),
    "macm3-1274": ("macm3", "venv-1274", "65bdff00", "7.3.0", "old", "I1274-macm3/README.md"),
    "macm3-pre": ("macm3", "venv-ab-pre", "c898bc3ba", "8.0.0", "parent", "I1295-macm3/ab_37da2258/README.md"),
    "macm3-post": ("macm3", "venv-ab-post", "37da22587", "8.0.0", "37da2258", "I1295-macm3/ab_37da2258/README.md"),
    "macm3-1294": ("macm3", "venv-1294", "55e8acb2", "10.3.0", "main", "I1294-macm3/README.md"),
    "dh370-937": ("dh370", "venv-1274n", "937cee01c", "10.0.0", "main", "I1274-dh370/d30990625_m320_h22/README.md"),
    "dh370-55e8": ("dh370", "venv-55e8acb2", "55e8acb2", "10.3.0", "main", "I1274-dh370/d30959375_m320_h22/README.md"),
    "dh610-1284": ("dh610", "venv-1284", "937cee01c", "10.0.0", "main", "I1274-dh610/d3108125_m320_h22/README.md"),
    "dh610-1294": ("dh610", "venv-1294", "55e8acb2", "10.3.0", "main", "I1274-dh610/d300975_m320_h22/README.md"),
    "dh170-X": ("dh170", "venv-1274", "8259d1c46", "7.3.0", "old", "I1153-dh170/kernel_ab/README.md"),
    "dh170-Y": ("dh170", "venv-kab-y", "c898bc3ba", "8.0.0", "parent", "I1153-dh170/kernel_ab/README.md"),
    "dh170-W": ("dh170", "venv-kab-w", "37da22587", "8.0.0", "37da2258", "I1153-dh170/kernel_ab/README.md"),
    "dh170-Z": ("dh170", "venv-kab-z", "b9064340b", "8.0.0", "main", "I1153-dh170/kernel_ab/README.md"),
    "dh170-S": ("dh170", "venv-kab-s", "670adf0cf", "8.0.0", "cs_w", "I1153-dh170/kernel_ab/README.md"),
    "dh170-F": ("dh170", "venv-kab-f", "783d46c8f", "8.2.0", "fused", "I1153-dh170/kernel_ab/fused/README.md"),
    "dh170-F2": ("dh170", "venv-kab-f2", "441d6f30c", "8.2.0", "fused2", "I1153-dh170/kernel_ab/fused2/README.md"),
    "dh170-M9": ("dh170", "venv-kab-m9", "9781a75f4", "9.0.0", "main", "I1153-dh170/kernel_ab/fused_x86/README.md"),
    "dh170-G": ("dh170", "venv-kab-g", "f57f415e", "9.0.0", "fused-x86", "I1153-dh170/kernel_ab/fused_x86/README.md"),
}
# One line per source: (path, with {a,b} and {m..n} braces and * wildcards; reader; comparison; processes at once; base
# build; run key -> build; extra reader arguments). The key is the run's name without its trailing _<n> (bench), its build
# letter (step_timing), or its venv (walk and rii; "" for a walk point whose venv file is absent). The lines of one
# comparison name the same base.
KAB = "I1153-dh170/kernel_ab"
SOURCES = [
    ("I1295-mm5/bench/{old_1,base_*,branch_1,branch_2,branch_fft}.json", "bench", "mm5: W37, one process", 1, "mm5-1274", {"old": "mm5-1274", "base": "mm5-1294", "branch": "mm5-1295", "branch_fft": "mm5-1295-fft"}),
    ("I1153-mm5/frontier/h22/W{33..52}", "walk", "mm5: the walk, two lanes", 2, "mm5-1274", {"": "mm5-1274", "venv-1274": "mm5-1274", "venv-1294": "mm5-1294"}),
    ("I1153-mm5/frontier/h22/R4/W5{1,2}r", "walk", "mm5: W51r and W52r, two at once", 2, "mm5-1274", {"venv-1274": "mm5-1274"}),
    ("I1295-mac/kernel_ab/tilt_out/*.json", "bench", "mac: W37, one process", 1, "mac-1239s", {"old": "mac-1239s", "mid": "mac-mid", "main": "mac-fft"}, "I1295-mac/kernel_ab/run6.log"),
    ("I1295-mac/kernel_ab/m256/*.json", "bench", "mac: M 256 untilted, loaded", 1, "mac-1239s", {"old": "mac-1239s", "fft": "mac-fft"}, "I1295-mac/kernel_ab/run4.log"),
    ("I1274-macm3/{d3107500,d31084375,d30965625}_m320_h22/rii_m320_block.log", "rii", "macm3: gamma runs, one process", 1, "macm3-1274", {"venv-1274": "macm3-1274", "venv-1294": "macm3-1294"}),
    ("I1295-macm3/ab_37da2258/*.json", "bench", "macm3: 37da2258 against its parent, one process", 1, "macm3-pre", {"pre": "macm3-pre", "post": "macm3-post"}),
    ("I1274-dh370/{d3108750,d31078125,d30990625,d30959375,d3009500}_m320_h22/run.log", "rii", "dh370: gamma runs, one process", 1, "dh370-937", {"venv-1274n": "dh370-937", "venv-55e8acb2": "dh370-55e8"}),
    ("I1274-dh610/{d3108125,d3105,d31025,d300975,d3009625}_m320_h22/run.log", "rii", "dh610: gamma runs, two jobs", 2, "dh610-1284", {"venv-1284": "dh610-1284", "venv-1294": "dh610-1294"}),
    (f"{KAB}/time_{{1..4}}_*.log", "step_timing", "dh170: runs 1-4, alone", 1, "dh170-X", {"X": "dh170-X", "Z": "dh170-Z"}, f"{KAB}/time_driver.log"),
    (f"{KAB}/time_{{5..10}}_*.log", "step_timing", "dh170: runs 5-10, alone", 1, "dh170-Y", {"X": "dh170-X", "Y": "dh170-Y", "Z": "dh170-Z"}, f"{KAB}/time_driver2.log"),
    (f"{KAB}/time_{{11..16}}_*.log", "step_timing", "dh170: runs 11-16, beside a job", 2, "dh170-Y", {"Y": "dh170-Y", "W": "dh170-W", "Z": "dh170-Z"}, f"{KAB}/time_driver3.log"),
    (f"{KAB}/time_{{17..22}}_*.log", "step_timing", "dh170: runs 17-22, beside a job", 2, "dh170-Y", {"Y": "dh170-Y", "S": "dh170-S", "W": "dh170-W"}, f"{KAB}/time_driver4.log"),
    (f"{KAB}/fused/time_*.log", "step_timing", "dh170: fused, beside a job", 2, "dh170-Y", {"Y": "dh170-Y", "F": "dh170-F", "Z": "dh170-Z"}, f"{KAB}/fused/driver_time.log"),
    (f"{KAB}/fused2/time_*.log", "step_timing", "dh170: fused2, beside a job", 2, "dh170-Y", {"Y": "dh170-Y", "F2": "dh170-F2", "F": "dh170-F", "X": "dh170-X"}, f"{KAB}/fused2/driver.log"),
    (f"{KAB}/fused_x86/time_*.log", "step_timing", "dh170: fused_x86, beside a job", 2, "dh170-M9", {"M9": "dh170-M9", "G": "dh170-G"}, f"{KAB}/fused_x86/driver.log"),
]


class Raw:
    """git objects of the raw clone at one revision"""

    def __init__(self, path, rev):
        self.path, self.rev, self.cache = path, rev, {}
        self.files = self.git("ls-tree", "-r", "--name-only", rev).split("\n")

    def git(self, *args):
        env = {k: v for k, v in os.environ.items() if k not in GIT_LOCATION_VARS}
        out = subprocess.run(["git", "-C", self.path, *args], capture_output=True, text=True, env=env)
        if out.returncode:
            sys.exit(f"export_kernel_timings: git {' '.join(args)} failed: {out.stderr.strip()}")
        return out.stdout

    def show(self, path):
        if path not in self.cache:
            self.cache[path] = self.git("show", f"{self.rev}:{path}")
        return self.cache[path]

    def has(self, path):
        return path in self.files

    def commit(self, path):
        return self.git("log", "-1", "--format=%h", "--abbrev=9", self.rev, "--", path).strip()

    def glob(self, pattern):
        """the files (or, for a pattern of folders, the folders) that pattern names, in natural order"""
        pats = expand(pattern)
        def match(f, p):  # a * stays within one folder
            return f.count("/") == p.count("/") and fnmatch.fnmatchcase(f, p)

        hits = sorted({f for f in self.files for p in pats if match(f, p)}, key=natural)
        if not hits:
            dirs = {f.rsplit("/", 1)[0] for f in self.files}
            hits = sorted({d for d in dirs for p in pats if match(d, p)}, key=natural)
        return hits


def expand(pattern):
    """{a,b} and {m..n} braces, expanded left to right"""
    m = re.search(r"\{([^{}]*)\}", pattern)
    if not m:
        return [pattern]
    body = m[1]
    r = re.fullmatch(r"(\d+)\.\.(\d+)", body)
    alts = [str(n) for n in range(int(r[1]), int(r[2]) + 1)] if r else body.split(",")
    return [q for a in alts for q in expand(pattern[:m.start()] + a + pattern[m.end():])]


def natural(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


def num(x):
    """a cell's text for a number: the shortest repr, empty for None"""
    if x is None:
        return ""
    if isinstance(x, float) and x.is_integer() and abs(x) < 1e15:
        return str(int(x))
    return repr(x)


def median(xs):
    xs = sorted(xs)
    return (xs[len(xs) // 2] + xs[(len(xs) - 1) // 2]) / 2


def mean(xs):
    return sum(xs) / len(xs) if xs else None


def g6(x):
    return "" if x is None else f"{x:.6g}"


def time_l(text):
    """macOS /usr/bin/time -l: real, user, max RSS (bytes), instructions, cycles"""
    out = {}
    m = re.search(r"([\d.]+) real\s+([\d.]+) user", text)
    if m:
        out["user"] = float(m[2])
    for key, pat in (("rss", r"(\d+)\s+maximum resident set size"), ("ins", r"(\d+)\s+instructions retired"),
                     ("cyc", r"(\d+)\s+cycles elapsed")):
        m = re.search(pat, text)
        if m:
            out[key] = int(m[1])
    if "rss" in out:
        out["rss_mb"] = out.pop("rss") / 1e6
    return out


def time_v(text):
    """GNU /usr/bin/time -v: user, max RSS (kB)"""
    out = {}
    m = re.search(r"User time \(seconds\): ([\d.]+)", text)
    if m:
        out["user"] = float(m[1])
    m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", text)
    if m:
        out["rss_mb"] = int(m[1]) * 1024 / 1e6
    return out


def counters(t):
    """instructions, cycles and their ratio, when they are the run's own process's"""
    ins, cyc, user = t.get("ins"), t.get("cyc"), t.get("user")
    if ins is None or cyc is None or not user or ins < WRAPPER * user:
        return dict(instructions="", cycles="", ipc="")
    return dict(instructions=str(ins), cycles=str(cyc), ipc=f"{ins / cyc:.4f}")


def venv_of(kernel_path):
    m = re.search(r"/Source/(.+?)/lib/", kernel_path)
    return m[1] if m else ""


def read_bench(raw, path, extra):
    j = json.loads(raw.show(path))
    run = path.rsplit("/", 1)[1][:-5]
    t, load, load_med, budget = {}, None, None, None
    tpath, lpath = path[:-5] + ".time", path[:-5] + ".log"
    if raw.has(tpath):
        t = time_l(raw.show(tpath))
    elif raw.has(lpath) and "instructions retired" in raw.show(lpath):
        t = time_l(raw.show(lpath))
    elif extra:
        name, n = re.fullmatch(r"(.+)_(\d+)", run).groups()
        blocks = re.split(r"^(?==== )", raw.show(extra[0]), flags=re.M)
        hit = [b for b in blocks if re.match(rf"=== {re.escape(name)} {n} \S+ load \{{ ([\d.]+)", b)]
        if len(hit) != 1:
            sys.exit(f"export_kernel_timings: {extra[0]} has {len(hit)} blocks for {run}")
        load = float(re.match(r"=== \S+ \d+ \S+ load \{ ([\d.]+)", hit[0])[1])
        t = time_l(hit[0])
    folder = path.rsplit("/", 1)[0]
    if raw.has(f"{folder}/load_{run}.log"):
        # one sample a minute, `HH:MM:SS { 1-min 5-min 15-min } ...`
        ld = [float(x) for x in re.findall(r"^\S+ \{ ([\d.]+)", raw.show(f"{folder}/load_{run}.log"), re.M)]
        load, load_med = ld[0], median(ld)
    if raw.has(f"{folder}/thermal_starts.log"):
        # the Thermal Budget at the run's start; 'cap' is the 65,000 the kernel stops logging at
        m = re.search(rf"^{re.escape(run)}\s+\S+\s+(\S+)", raw.show(f"{folder}/thermal_starts.log"), re.M)
        budget = (65000 if m[1] == "cap" else int(m[1].replace(",", ""))) if m else None
    return dict(key=re.sub(r"_\d+$", "", run), venv=venv_of(j["kernel"]), run=run, state=j["state"], M=str(j["M"]),
                tilted=str(j["tilt"]), threads=str(j["threads"]), calls=[j["t_call"]], jac=[j["t_jac"]], factor=None,
                t=t, load=load, load_med=load_med, budget=budget)


def read_walk(raw, folder, extra):
    point = folder.rsplit("/", 1)[1]
    names = [f for f in raw.files if f.startswith(folder + "/") and f.endswith("_M320.json") and f.count("/") ==
             folder.count("/") + 1]
    if len(names) != 1:
        sys.exit(f"export_kernel_timings: {folder} has {len(names)} *_M320.json files, not 1")
    m = json.loads(raw.show(names[0]))
    its = [json.loads(ln) for ln in raw.show(names[0][:-5] + ".jsonl").splitlines() if ln.strip()]
    calls = [r["t"] for r in its if r.get("t")]
    if len(calls) != m["newton_calls"]:
        sys.exit(f"export_kernel_timings: {names[0]}: {len(calls)} timed iterations, {m['newton_calls']} Newton calls")
    vfile = f"{folder.rsplit('/', 1)[0]}/run_{point}.out.venv"
    venv = ""
    if raw.has(vfile):
        venv = re.match(r"venv (\S+)", raw.show(vfile))[1].rsplit("/", 1)[1]
    return dict(key=venv, venv=venv, run=point, state=m["state"], M=str(m["M"]), tilted=str(m["steps_tilted"] > 0), steps=str(m["steps_tilted"] or ""),
                threads=str(m["threads"]), calls=calls, jac=[], factor=None,
                t=dict(user=None, rss_mb=m["peak_rss_mb"]), load=None, source=names[0])


def read_rii(raw, path, extra):
    text = raw.show(path)
    head = re.search(r"^\[\s*\d+ s\] (\S+): D \S+ M (\d+) .*? tilt (\w+)", text, re.M)
    calls = [float(x) for x in re.findall(r"^\[\s*\d+ s\] newton \d+: .*\(([\d.]+) s\)$", text, re.M)]
    if not head or not calls:
        sys.exit(f"export_kernel_timings: {path} has no start line or no Newton line")
    f = re.search(r"^\[\s*\d+ s\] M\(sigma\) at .*\(([\d.]+) s\)$", text, re.M)
    # the run's chain.sh activates its venv and may set the threads (TH=6)
    chain = raw.show(path.rsplit("/", 1)[0] + "/chain.sh")
    venv = re.search(r"Source/([^/\s]+)/bin", chain)
    th = (re.search(r"--threads (\d+)", text) or re.search(r"--storage block .*?--threads (\d+)", chain)
          or re.search(r"^TH=(\d+)$", chain, re.M))
    t = time_v(text) if "User time (seconds)" in text else time_l(text)
    run = path.split("/")[-2]
    venv = venv[1] if venv else ""
    return dict(key=venv, venv=venv, run=run, state=head[1].rstrip(":"), M=head[2], tilted=head[3],
                threads=th[1] if th else "", calls=calls, jac=[], factor=float(f[1]) if f else None, t=t, load=None)


def read_step_timing(raw, path, extra):
    text = raw.show(path)
    run = path.rsplit("/", 1)[1][:-4]
    n, letter = re.fullmatch(r"time_(\d+)_(\w+)", run).groups()
    hk = re.search(r"^hpkernel (\S+) \(multidouble-([\d.]+),", text, re.M)
    st = re.search(r"^(\S+\.npz): D \S+ M (\d+) .*?, (\d+) plan steps, (\d+) threads, (\d+) reps", text, re.M)
    block = [float(x) for x in re.findall(r"rep \d+ block: wall\s+([\d.]+) s", text)]
    dense = [float(x) for x in re.findall(r"rep \d+ dense: wall .*?entries \(residual, Jacobian, factorization, "
                                          r"solve\) \S+ ([\d.]+)", text)]
    if not hk or not st or len(block) != int(st[5]) or len(dense) != int(st[5]):
        sys.exit(f"export_kernel_timings: {path}: header or reps not as expected")
    load = None
    if extra:
        m = re.search(rf"^\S+ run {n} build {letter} load ([\d.]+)", raw.show(extra[0]), re.M)
        load = float(m[1]) if m else None
    return dict(key=letter, venv=hk[1].split("/Source/", 1)[1].split("/lib/", 1)[0], run=run, state=st[1], M=st[2],
                tilted="", steps=st[3], threads=st[4], calls=block, jac=dense, factor=None, t={}, load=load, md=hk[2])


READERS = {"bench": read_bench, "walk": read_walk, "rii": read_rii, "step_timing": read_step_timing}


def rows(raw, mutate="none"):
    builds = dict(BUILDS)
    if mutate == "build":
        b = builds["dh370-55e8"]
        builds["dh370-55e8"] = b[:3] + ("10.2.0",) + b[4:]
    out, bases = [], {}
    for src in SOURCES:
        pattern, reader, comp, procs, base, keymap, *extra = src
        if bases.setdefault(comp, base) != base:
            sys.exit(f"export_kernel_timings: comparison {comp!r} names two bases")
        hits = raw.glob(pattern)
        if not hits:
            sys.exit(f"export_kernel_timings: {pattern} matches nothing at {raw.rev}")
        for path in hits:
            r = READERS[reader](raw, path, extra)
            if r["key"] not in keymap:
                sys.exit(f"export_kernel_timings: {path}: run key {r['key']!r} is not in its source's map")
            bkey = keymap[r["key"]]
            if isinstance(bkey, tuple):  # a build given in the source line: (key, venv, commit, md, form, cite)
                b = builds[base]
                if builds.setdefault(bkey[0], (b[0], *bkey[1:])) != (b[0], *bkey[1:]):
                    sys.exit(f"export_kernel_timings: build {bkey[0]} is defined twice")
                bkey = bkey[0]
            machine, venv, commit, md, form, _ = builds[bkey]
            if r["venv"] and r["venv"] != venv:
                sys.exit(f"export_kernel_timings: {path} ran {r['venv']}, its build {bkey} is {venv}")
            if r.get("md") and r["md"] != md:
                sys.exit(f"export_kernel_timings: {path} names multidouble {r['md']}, its build {bkey} {md}")
            src_path = r.get("source", path)
            t = r["t"]
            out.append(dict(
                machine=machine, cpu=MACHINES[machine][0], threads=r["threads"], procs=str(procs), comparison=comp,
                role="base" if bkey == base else "test", build=bkey, venv=venv, kernel_commit=commit, multidouble=md,
                form=form, run=r["run"], state=r["state"], M=r["M"], tilted=r["tilted"], plan_steps=r.get("steps", ""),
                calls=str(len(r["calls"])),
                call_s=" ".join(num(c) for c in r["calls"]), call_mean_s=g6(mean(r["calls"])),
                jacobian_mean_s=g6(mean(r["jac"])), factor_s=num(r["factor"]), user_s=num(t.get("user")),
                max_rss_mb=g6(t.get("rss_mb")), **counters(t), load_start=num(r["load"]),
                load_median=g6(r.get("load_med")), thermal_budget_start=num(r.get("budget")), source=src_path,
                raw_commit=raw.commit(src_path)))
    if mutate == "cell":
        out[0]["call_mean_s"] = g6(float(out[0]["call_mean_s"]) + 0.1)
    return out, builds


def cite_check(raw, builds):
    """every build's commit and multidouble version, and every machine's CPU, against the raw file that states them"""
    bad = []
    for key, (machine, venv, commit, md, form, cite) in builds.items():
        text = " ".join(raw.show(cite).split())
        pin = ""
        if commit:
            toml = subprocess.run(["git", "-C", HERE, "show", f"{commit}:hp/Cargo.toml"], capture_output=True,
                                  text=True).stdout
            m = re.search(r'^multidouble\s*=\s*"=?([^"]+)"', toml, re.M)
            pin = m[1] if m else ""
        if commit and commit[:8] not in text:
            bad.append(f"{key}: {cite} does not name {commit}")
        if venv.rsplit("/", 1)[-1] not in text and not commit:
            bad.append(f"{key}: {cite} does not name {venv}")
        if f"multidouble {md}" not in text and f"multidouble crate {md}" not in text and md != pin:
            bad.append(f"{key}: multidouble {md} is neither in {cite} nor pinned by {commit or 'its commit'} ({pin})")
    for machine, (cpu, cite) in MACHINES.items():
        if cpu not in raw.show(cite):
            bad.append(f"{machine}: {cite} does not name {cpu}")
    print(f"builds and machines: {len(builds) + len(MACHINES) - len(bad)}/{len(builds) + len(MACHINES)} citations "
          f"agree" + (f"; {bad[0]}" + (f" (and {len(bad) - 1} more)" if len(bad) > 1 else "") if bad else ""))
    return not bad


def write(rows_):
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows_)


def diff(rows_):
    old = list(csv.DictReader(open(OUT, newline="")))
    cells = [(i, c) for i in range(max(len(old), len(rows_))) for c in COLS]
    bad = [(i, c) for i, c in cells if i >= len(old) or i >= len(rows_) or old[i].get(c) != rows_[i].get(c)]
    print(f"{os.path.basename(OUT)}: {len(cells) - len(bad)}/{len(cells)} cells agree"
          + (f"; first difference row {bad[0][0]} {bad[0][1]}" if bad else ""))
    return not bad


def summary(rows_):
    """each comparison's runs as a signed percent of time against its base's mean"""
    comps = {}
    for r in rows_:
        comps.setdefault(r["comparison"], []).append(r)
    print(f"{'comparison':33} {'role':4} {'build':13} {'form':12} {'run':18} {'call (s)':>9} {'vs base':>8}")
    for comp, rs in comps.items():
        base = mean([float(r["call_mean_s"]) for r in rs if r["role"] == "base"])
        for r in rs:
            d = (float(r["call_mean_s"]) / base - 1) * 100
            print(f"{comp:33} {r['role']:4} {r['build']:13} {r['form']:12} {r['run']:18} {r['call_mean_s']:>9} "
                  f"{d:+7.1f}%")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=RAW)
    ap.add_argument("--rev", default="origin/main")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--mutate", default="none", choices=["none", "cell", "build"])
    a = ap.parse_args()
    raw = Raw(a.raw, a.rev)
    out, builds = rows(raw, a.mutate)
    if not a.verify:
        if a.mutate != "none":
            sys.exit("export_kernel_timings: a control is for --verify, not for writing the table")
        write(out)
        summary(out)
        print(f"wrote {OUT}: {len(out)} runs from raw {raw.git('rev-parse', '--short=9', a.rev).strip()}")
        return 0
    ok = diff(out)
    ok &= cite_check(raw, builds)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
