#!/usr/bin/env python3
"""Is the period of a solution at D = 4 determined by flow_period, or does it return the period it is given?

A field that is not smooth on the past light cone holds a part |v|^p and exists for every period nearby. A program that
lets such a part in has a small residual at any period. The test solves with the half period h free (a), held at the
solved value (b) and held off it (c), and reads mu, the closing error in the integral norm of flow_period/src/misfit.rs.

  held.py run STATES OUT [--workers=5] [--minutes=120]   every solve, as logs and states in OUT; a solve whose log has its
                                                         last line is not run again, so a second call resumes
  held.py csv OUT --csv=solver/newmath/held.csv          one row per solve, read from the logs
  held.py table solver/newmath/held.csv                  mu of (a), (b), (c) and the control, per solution and grid
  held.py verify solver/newmath/held.csv [--mutate=held|blind]   exit 1 if a bar fails

STATES holds s<solution>_<grid>.txt, the stored states at D = 4 of the raw-data folders I1326-flow-mm5,
I1326-flow-low-mm5 and I1326-flow6-mm5; the folder I1326-held-mm5 has them under states/. FLOW_PERIOD_BIN names the
program (default flow_period/target/release/flow_period); one solve takes one thread and about 1 GB.

--mutate=held puts the residual of (a) in place of (c), and --mutate=blind puts (c) in place of the control: both must fail.
"""
import argparse
import csv
import os
import re
import resource
import subprocess
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("FLOW_PERIOD_BIN", os.path.join(HERE, "flow_period/target/release/flow_period"))
# stated error of each period at D 4 (notes/FLOW_PERIOD.md, section 2) and the power p of the part at the cone
STATED = {1: 6.4e-14, 2: 1.7e-12, 3: 1.9e-11, 4: 3.4e-11, 5: 7.6e-10, 6: 1.9e-12}
POWER = {1: 1.63, 2: 2.95, 3: 4.30, 4: 5.70, 5: 7.10, 6: 8.50}
GRIDS = {1: ("G1", "G2"), 2: ("G1", "G2"), 3: ("G1", "G2"), 4: ("G1", "G2"), 5: ("G2", "G3"), 6: ("G1", "G2")}
# other numbers of powers at the cone and other places where the cone series is matched
VARIANTS = {"k50": "k=50", "k64": "k=64", "x015": "x1=0.15", "x030": "x1=0.3"}
SHIFTS = {"c+": 1e-3, "c-": -1e-3, "c5": 1e-5}
FIELDS = "solution,grid,variant,k,x1,run,shift,period,residual_largest,mu,free_part,steps,converged".split(",")


def jobs(states):
    """(name, wanted runs) of every series of solves, first grids first."""
    out = []
    for first, variant in ((0, ""), (1, "")):
        for s, g in GRIDS.items():
            out.append((s, g[first], variant, ("a", "b", "c+", "c-", "c5", "blind")))
    for s in (3, 6):
        for v in VARIANTS:
            out.append((s, "G2", v, ("a", "c+", "c5")))
    return [j for j in out if os.path.exists(os.path.join(states, f"s{j[0]}_{j[1]}.txt"))]


def stem(s, grid, variant, run):
    return "_".join(x for x in (f"s{s}", grid, variant, run) if x)


def finished(log):
    return os.path.exists(log) and re.search(r"^(NOT )?SOLVED D ", open(log).read(), re.M) is not None


def command(states, out, s, grid, variant, run):
    new = os.path.join(out, stem(s, grid, variant, run) + ".txt")
    # the floor of solutions 5 and 6 lies above the default goal
    floor = "1e-14" if s >= 5 else "1e-17"
    if run == "a":
        c = [os.path.join(states, f"s{s}_{grid}.txt"), new, f"tol={floor}", "it=4"]
        return c + ([VARIANTS[variant]] if variant else [])
    start = os.path.join(out, stem(s, grid, variant, "a") + ".txt")
    h = float(open(start).read().split("\n")[2].split()[0])
    if run == "b":
        return [start, new, "hold=1", f"tol={floor}", "it=3"]
    c = [start, new, "hold=1", f"dh={h * SHIFTS.get(run, SHIFTS['c+'])!r}", "tol=1e-13", "it=6"]
    return c + ([f"blind={POWER[s]}"] if run == "blind" else [])


def limit():
    resource.setrlimit(resource.RLIMIT_CPU, (3600, 3600))


def solve(states, out, job):
    log = os.path.join(out, stem(*job) + ".log")
    if not finished(log):
        env = dict(os.environ, RAYON_NUM_THREADS="1")
        with open(log, "w") as f:
            subprocess.run([BIN, "solve", *command(states, out, *job)], stdout=f, stderr=subprocess.STDOUT, env=env,
                           preexec_fn=limit)
    return job


def run(states, out, workers, minutes):
    os.makedirs(out, exist_ok=True)
    stop = time.time() + 60 * minutes
    waiting = [(i, (s, g, v, r), (s, g, v, "a")) for i, (s, g, v, runs) in enumerate(jobs(states)) for r in runs]
    ready = {j for _, j, _ in waiting if finished(os.path.join(out, stem(*j) + ".log"))}
    waiting = [w for w in waiting if w[1] not in ready]
    with ThreadPoolExecutor(workers) as pool:
        busy = set()
        while waiting or busy:
            for w in sorted(waiting):
                if len(busy) >= workers or time.time() > stop:
                    break
                _, job, needs = w
                if job[3] == "a" or needs in ready:
                    waiting.remove(w)
                    busy.add(pool.submit(solve, states, out, job))
            if not busy:
                break
            done, busy = wait(busy, return_when=FIRST_COMPLETED)
            for d in done:
                job = d.result()
                ok = finished(os.path.join(out, stem(*job) + ".log"))
                if ok:
                    ready.add(job)
                print(time.strftime("%H:%M", time.gmtime()), stem(*job), "done" if ok else "FAILED", flush=True)
    print(time.strftime("%H:%M", time.gmtime()), "END", "left", len(waiting), flush=True)


def row(out, s, grid, variant, r):
    log = os.path.join(out, stem(s, grid, variant, r) + ".log")
    if not finished(log):
        return None
    t = open(log).read()
    last = re.search(r"^last residual largest (\S+) mu (\S+)", t, re.M)
    end = re.search(r"^(NOT SOLVED|SOLVED) D \S+ period (\S+)", t, re.M)
    free = re.findall(r"free part (\S+)", t)
    spec = re.search(r"x1: ([\d.e-]+), xs: [\d.e-]+, k: (\d+)", t)
    return {"solution": s, "grid": grid, "variant": variant, "k": spec[2], "x1": float(spec[1]), "run": r,
            "shift": SHIFTS.get(r, SHIFTS["c+"] if r == "blind" else 0.0), "period": end[2],
            "residual_largest": last[1], "mu": last[2], "free_part": free[-1] if r == "blind" else "",
            "steps": len(re.findall(r"^  it \d", t, re.M)), "converged": int(end[1] == "SOLVED")}


def to_csv(out, path):
    every = [(s, g, v, r) for s, gs in GRIDS.items() for g in gs for v in ("", *VARIANTS) for r in ("a", "b", *SHIFTS, "blind")]
    rows = [x for x in (row(out, *j) for j in every) if x]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(len(rows), "rows to", path)


def series(path, mutate=""):
    out = {}
    for r in csv.DictReader(open(path)):
        out.setdefault((int(r["solution"]), r["grid"], r["variant"]), {})[r["run"]] = r
    for (s, g, v), runs in sorted(out.items()):
        mu = {k: float(r["mu"]) for k, r in runs.items()}
        if "a" not in mu or "c+" not in mu:
            continue
        if mutate == "held":
            mu = {k: mu["a"] if k.startswith("c") else m for k, m in mu.items()}
        if mutate == "blind" and "blind" in mu:
            mu["blind"] = mu["c+"]
        floor = max(mu["a"], mu.get("b", 0.0))
        h = float(runs["a"]["period"]) / 2
        # mu per unit of h, and the error of the period that the residual at the floor allows
        slope = mu["c+"] / (SHIFTS["c+"] * h)
        allowed = 2 * floor / slope
        bars = {"stays": min(mu[k] for k in mu if k.startswith("c")) >= 1000 * floor,
                "linear": "c5" not in mu or 50 <= mu["c+"] / mu["c5"] <= 200,
                "sides": "c-" not in mu or 0.5 <= mu["c-"] / mu["c+"] <= 2,
                "error": allowed < STATED[s]}
        if "blind" in mu:
            bars["control"] = mu["blind"] <= 1000 * floor
        yield s, g, v, runs, mu, slope, allowed, bars


def table(path):
    print(f"{'sol':>3} {'grid':>4} {'cone':>5} {'mu (a)':>9} {'mu (b)':>9} {'+0.001%':>9} {'+0.1%':>9} {'-0.1%':>9}"
          f" {'control':>9} {'free part':>9} {'mu/h':>9} {'allowed':>9} {'stated':>8}  fails")
    e = lambda x: "        -" if x is None else f"{x:9.2e}"
    for s, g, v, runs, mu, slope, allowed, bars in series(path):
        free = float(runs["blind"]["free_part"]) if "blind" in runs else None
        bad = " ".join(k for k, ok in bars.items() if not ok) or "none"
        print(f"{s:>3} {g:>4} {v or '-':>5} {e(mu['a'])} {e(mu.get('b'))} {e(mu.get('c5'))} {e(mu['c+'])} {e(mu.get('c-'))}"
              f" {e(mu.get('blind'))} {e(free)} {e(slope)} {e(allowed)} {STATED[s]:8.1e}  {bad}")


def verify(path, mutate):
    bad = [f"solution {s} {g} {v}: {k}" for s, g, v, *_, bars in series(path, mutate) for k, ok in bars.items() if not ok]
    have = {(s, g) for s, g, v, *_ in series(path, mutate) if not v}
    bad += [f"solution {s} {g}: no runs" for s, gs in GRIDS.items() for g in gs if (s, g) not in have]
    print("\n".join(bad) or "every bar passes")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=("run", "csv", "table", "verify"))
    ap.add_argument("paths", nargs="+")
    ap.add_argument("--workers", type=int, default=5)
    ap.add_argument("--minutes", type=float, default=120)
    ap.add_argument("--csv", default=os.path.join(HERE, "held.csv"))
    ap.add_argument("--mutate", default="", choices=("", "held", "blind"))
    a = ap.parse_args()
    if a.command == "run":
        run(a.paths[0], a.paths[1], a.workers, a.minutes)
    elif a.command == "csv":
        to_csv(a.paths[0], a.csv)
    elif a.command == "table":
        table(a.paths[0])
    else:
        verify(a.paths[0], a.mutate)
