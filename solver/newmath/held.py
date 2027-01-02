#!/usr/bin/env python3
"""Is the period of a solution at D = 4 determined by flow_period, or does it return the period it is given?

A field that is not smooth on the past light cone holds a part |v|^p and exists for every period nearby. A program that
lets such a part in has a small residual at any period. The test solves with the half period h free (a), held at the
solved value (b) and held off it (c), and reads mu, the closing error in the integral norm of flow_period/src/misfit.rs.
The shifts of 0.1 % start on the line through (a) and the +0.001 % solution (NEEDS lists what each solve starts from).
After each (a), flow_period's drift mode gives, from one Jacobian, the least mu per unit of h that holds h off, to first
order (column mu_per_h). The shifts above were not run to the end for solutions 5 and 6, whose solves take 5 to 10 minutes
a step. For both, h is set free from a start 1e-9 off (ret, and a2 a further step of solution 6), which has to return.
Solution 5 also holds h 1e-9 off (c9, and c9b a further step). It was not held at any larger shift. The held solves of
solution 6 were stopped before they converged: csv keeps each as a row with converged 0, whose mu is only an upper bound,
and no bar rests on them.

  held.py run STATES OUT [--workers=5] [--minutes=120]   every solve, as logs and states in OUT; a solve whose log has its
                                                         last line is not run again, so a second call resumes
  held.py csv OUT --csv=solver/newmath/held.csv          one row per solve, read from the logs
  held.py table solver/newmath/held.csv                  mu of (a), (b), (c) and the control, per solution and grid
  held.py verify solver/newmath/held.csv [--mutate=held|blind]   exit 1 if a bar fails
  held.py plot solver/newmath/held.csv [--check]         solver/newmath/held.svg from the rows; --check: exit 1 if it differs

STATES holds s<solution>_<grid>.txt, the stored states at D = 4 of the raw-data folders I1326-flow-mm5,
I1326-flow-low-mm5 and I1326-flow6-mm5; the folder I1326-held-mm5 has them under states/. FLOW_PERIOD_BIN names the
program (default flow_period/target/release/flow_period); one solve takes one thread and about 1 GB.

verify fails unless the bars that fail are the ones in EXPECTED. --mutate=held puts the residual of (a) in place of every
(c), and --mutate=blind puts (c) in place of the control: both must fail.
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
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("FLOW_PERIOD_BIN", os.path.join(HERE, "flow_period/target/release/flow_period"))
# stated error of each period at D 4 (notes/FLOW_PERIOD.md, section 2) and the power p of the part at the cone
STATED = {1: 6.4e-14, 2: 1.7e-12, 3: 1.9e-11, 4: 3.4e-11, 5: 7.6e-10, 6: 1.9e-12}
POWER = {1: 1.63, 2: 2.95, 3: 4.30, 4: 5.70, 5: 7.10, 6: 8.50}
GRIDS = {1: ("G1", "G2"), 2: ("G1", "G2"), 3: ("G1", "G2"), 4: ("G1", "G2"), 5: ("G2", "G3"), 6: ("G1", "G2")}
# other numbers of powers at the cone and other places where the cone series is matched
# the first grid has 50 powers
VARIANTS = {"k64": "k=64", "x015": "x1=0.15", "x030": "x1=0.3"}
SHIFTS = {"c+": 1e-3, "c-": -1e-3, "c5": 1e-5, "c9": 1e-9}
STIFF = {5: "G2", 6: "G1"}
# the residual norm of solution 6 does not reach the stated error of its period
EXPECTED = {(6, g, v): {"error"} for g, v in (("G1", ""), ("G2", ""), ("G1", "k64"), ("G1", "x015"), ("G1", "x030"))}
# the bar of 1000 times the free solve's mu was set for shifts of 0.001 %; solution 5, held 1e-9 off, is 146 times above it
EXPECTED[5, "G2", ""] = {"stays"}
FIELDS = "solution,grid,variant,k,x1,run,shift,period,residual_largest,mu,free_part,steps,converged,mu_per_h".split(",")


def jobs(states):
    """Every solve as (solution, grid, variant, run), in the order they start: what the answer needs first."""
    every = []
    for grid, runs in ((0, ("a", "c5", "c+")), (0, ("b", "blind")), (0, ("c-",)), (1, ("a", "c5", "c+")),
                       (None, ("a", "c5", "c+")), (1, ("b", "c-", "blind"))):
        if grid is None:
            series = [(s, "G1", v) for s in (3, 6) for v in VARIANTS]
        else:
            series = [(s, g[grid], "") for s, g in GRIDS.items()]
        every += [(s, g, v, r) for s, g, v in series for r in runs]
    every = [(s, g, "", r) for s, g in STIFF.items() for r in ("ret", "c9") if (s, r) != (6, "c9")] + every
    every += [(5, "G2", "", "c9b"), (6, "G1", "", "a2")]
    return [j for j in every if os.path.exists(os.path.join(states, f"s{j[0]}_{j[1]}.txt"))]


def stem(s, grid, variant, run):
    return "_".join(x for x in (f"s{s}", grid, variant, run) if x)


def finished(log):
    return os.path.exists(log) and re.search(r"^(NOT )?SOLVED D ", open(log).read(), re.M) is not None


# the solve each one starts from
NEEDS = {"b": "a", "c5": "a", "c+": "c5", "c-": "c5", "blind": "c+", "ret": "a", "c9": "a", "a2": "ret", "c9b": "c9"}


def predictor(a, small, factor, path):
    """The state a + factor (small - a): the line through (a) and the +0.001 % solution, in the header of (a)."""
    def value(line):
        return sum(Fraction(float(x)) for x in line.split())

    rows = []
    for i, (x, y) in enumerate(zip(open(a).read().split("\n"), open(small).read().split("\n"), strict=True)):
        # the header is four lines; of the others, the values are the ones written with an exponent
        if i >= 4 and "e" in x:
            v = value(x) + factor * (value(y) - value(x))
            x = f"{float(v):.17e} {float(v - Fraction(float(v))):.17e}"
        rows.append(x)
    with open(path, "w") as f:
        f.write("\n".join(rows))


def command(states, out, s, grid, variant, run):
    new = os.path.join(out, stem(s, grid, variant, run) + ".txt")
    # the floor of solutions 5 and 6 lies above the default goal
    floor = "1e-14" if s >= 5 else "1e-17"
    if run == "a":
        # there the stored state is at its floor, and further corrections only cost time
        # after another matching distance, one correction of solution 6 is not yet at its floor
        steps = 1 if s >= 5 and not variant.startswith("x") else 3 if s >= 5 else 4
        c = [os.path.join(states, f"s{s}_{grid}.txt"), new, f"tol={floor}", f"it={steps}"]
        return c + ([VARIANTS[variant]] if variant else [])
    a, small, plus = (os.path.join(out, stem(s, grid, variant, r) + ".txt") for r in ("a", "c5", "c+"))
    if run == "b":
        return [a, new, "hold=1", f"tol={floor}", "it=1"]
    if run == "blind":
        # h is already held at +0.1 % in this start; the control has to reach the level of (a)
        return [plus, new, "hold=1", f"blind={POWER[s]}", "tol=1e-23", "it=6"]
    h = float(open(a).read().split("\n")[2].split()[0])
    if run == "ret":
        goal = ["tol=1e-20", "it=3"] if s == 5 else ["tol=1e-14", "it=5"]
        return [a, new, f"dh={h * SHIFTS['c9']!r}", *goal]
    if run == "a2":
        return [os.path.join(out, stem(s, grid, variant, "ret") + ".txt"), new, "tol=1e-20", "it=1"]
    if run == "c9":
        return [a, new, "hold=1", f"dh={h * SHIFTS[run]!r}", "tol=1e-13", "it=4"]
    if run == "c9b":
        # the first stop is on the size of the correction, one step short of the held minimum
        return [os.path.join(out, stem(s, grid, variant, "c9") + ".txt"), new, "hold=1", "tol=1e-17", "it=1"]
    start = a
    if run != "c5":
        start = os.path.join(out, stem(s, grid, variant, run) + ".start")
        predictor(a, small, int(round(SHIFTS[run] / SHIFTS["c5"])), start)
    return [start, new, "hold=1", f"dh={h * SHIFTS[run]!r}", "tol=1e-13", "it=6"]


def limit():
    resource.setrlimit(resource.RLIMIT_CPU, (3600, 3600))


def solve(states, out, job):
    log = os.path.join(out, stem(*job) + ".log")
    env = dict(os.environ, RAYON_NUM_THREADS="1")
    if not finished(log):
        with open(log, "w") as f:
            subprocess.run([BIN, "solve", *command(states, out, *job)], stdout=f, stderr=subprocess.STDOUT, env=env,
                           preexec_fn=limit)
    new, first = (os.path.join(out, stem(*job) + x) for x in (".txt", ".drift"))
    if job[3] == "a" and finished(log) and not os.path.exists(first):
        with open(first, "w") as f:
            subprocess.run([BIN, "drift", new], stdout=f, stderr=subprocess.STDOUT, env=env, preexec_fn=limit)
    return job


def run(states, out, workers, minutes):
    os.makedirs(out, exist_ok=True)
    stop = time.time() + 60 * minutes
    waiting = jobs(states)
    ready = {j for j in waiting if finished(os.path.join(out, stem(*j) + ".log"))}
    waiting = [j for j in waiting if j not in ready]
    with ThreadPoolExecutor(workers) as pool:
        busy = set()
        while waiting or busy:
            for job in list(waiting):
                if len(busy) >= workers or time.time() > stop:
                    break
                if job[3] == "a" or (*job[:3], NEEDS[job[3]]) in ready:
                    waiting.remove(job)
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
    if not os.path.exists(log):
        return None
    t = open(log).read()
    if finished(log):
        last = re.search(r"^last residual largest (\S+) mu (\S+)", t, re.M).groups()
        solved, period = re.search(r"^(NOT SOLVED|SOLVED) D \S+ period (\S+)", t, re.M).groups()
    else:
        # a held solve that was stopped: its last correction, never counted as converged
        held = re.findall(r"held: residual largest (\S+) mu (\S+)", t)
        if r not in SHIFTS or not held:
            return None
        last, solved, period = held[-1], "STOPPED", re.findall(r"^  it \d.* period (\S+)", t, re.M)[-1]
    free = re.findall(r"free part (\S+)", t)
    spec = re.search(r"x1: ([\d.e-]+), xs: [\d.e-]+, k: (\d+)", t)
    drift = os.path.join(out, stem(s, grid, variant, r) + ".drift")
    first = re.search(r"mu per unit h (\S+)", open(drift).read()) if os.path.exists(drift) else None
    return {"mu_per_h": first[1] if first else "",
            "solution": s, "grid": grid, "variant": variant, "k": spec[2], "x1": float(spec[1]), "run": r,
            "shift": SHIFTS.get(r, SHIFTS["c+"] if r == "blind" else SHIFTS["c9"] if r == "ret" else 0.0), "period": period,
            "residual_largest": last[0], "mu": last[1], "free_part": free[-1] if r == "blind" else "",
            "steps": len(re.findall(r"^  it \d", t, re.M)), "converged": int(solved == "SOLVED")}


def to_csv(out, path):
    every = [(s, g, v, r) for s, gs in GRIDS.items() for g in gs for v in ("", *VARIANTS) for r in ("a", "b", *SHIFTS, "c9b", "blind", "ret", "a2")]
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
        if "c9b" in runs:
            runs["c9"] = runs["c9b"]
        mu = {k: float(r["mu"]) for k, r in runs.items()}
        held = [k for k in SHIFTS if k in mu]
        # mu per unit of h from (a); the same state solved to its end in "ret" stands in where (a) has no drift
        slope = next((float(runs[k]["mu_per_h"]) for k in ("a", "ret") if k in runs and runs[k]["mu_per_h"]), None)
        if "a" not in mu or slope is None:
            continue
        if mutate == "held":
            mu.update({k: mu["a"] for k in held})
        if mutate == "blind" and "blind" in mu:
            mu["blind"] = mu["c+"]
        floor = max(mu["a"], mu.get("b", 0.0))
        h = float(runs["a"]["period"]) / 2
        # the error of the period that a residual of size floor allows: twice the error of h
        allowed = 2 * floor / slope
        bars = {"error": allowed < STATED[s]}
        # an unconverged held solve only bounds mu from above, so no bar rests on it
        done = [k for k in held if runs[k]["converged"] == "1"]
        if done:
            bars["stays"] = min(mu[k] for k in done) >= 1000 * floor
            bars["first order"] = all(0.5 <= mu[k] / (slope * abs(SHIFTS[k]) * h) <= 2 for k in done)
        if "c5" in done and "c+" in done:
            bars["linear"] = 50 <= mu["c+"] / mu["c5"] <= 200
        if "c-" in done and "c+" in done:
            bars["sides"] = 0.5 <= mu["c-"] / mu["c+"] <= 2
        if "ret" in runs:
            bars["return"] = abs(Fraction(runs["ret"]["period"]) - Fraction(runs["a"]["period"])) < STATED[s]
        if "blind" in mu:
            bars["control"] = mu["blind"] <= 1000 * floor
        yield s, g, v, runs, mu, slope, allowed, bars


def table(path):
    print(f"{'sol':>3} {'grid':>4} {'cone':>5} {'mu (a)':>9} {'+0.001%':>9} {'+0.1%':>9} {'-0.1%':>9} {'1e-9':>9}"
          f" {'control':>9} {'mu/h':>9} {'allowed':>9} {'stated':>8}  fails")
    e = lambda x: "        -" if x is None else f"{x:9.2e}"
    for s, g, v, runs, mu, slope, allowed, bars in series(path):
        bad = ", ".join(k for k, ok in bars.items() if not ok) or "none"
        print(f"{s:>3} {g:>4} {v or '-':>5} {e(mu['a'])} {e(mu.get('c5'))} {e(mu.get('c+'))} {e(mu.get('c-'))}"
              f" {e(mu.get('c9'))} {e(mu.get('blind'))} {e(slope)} {e(allowed)} {STATED[s]:8.1e}  {bad}")
        left = [k for k in (*SHIFTS, "blind") if k in runs and runs[k]["converged"] != "1"]
        if left:
            print(f"{'':>15} not converged, mu only an upper bound: {', '.join(left)}")
        for k, what in (("ret", "from 1e-9 off"), ("a2", "one more run")):
            if k in runs:
                moved = float(Fraction(runs[k]["period"]) - Fraction(runs["a"]["period"]))
                print(f"{'':>15} {what}: the period returns to (a)'s within {moved:+.1e}, mu {float(runs[k]['mu']):.2e}")


def svg_text(path):
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    import data_graphs as G
    import solution_colors
    colors = {**solution_colors.ramp([1, 2, 3, 4, 5]), 6: G.SERIES[4]}
    first = {s: (runs, mu, slope) for s, g, v, runs, mu, slope, *_ in series(path) if not v and g == GRIDS[s][0]}
    svg = G.Svg(900)
    y = G.caption(svg, 16, 26, "D = 4: closing error with the period held off. Solutions 1 to 4 are held at 0.1 %",
                  "Per solution, its color. Sloped line: first order, from one Jacobian. Points: held solves (circle first "
                  "grid, square second).")
    svg.text(16, y - 14, "Flat dashed line: the free solve's own closing error. Triangle: the stated error of the period. "
             "The residual holds a period where its slope is above its dashes.", size=10)
    svg.text(16, y, "Solution 5 was held 1e-9 off only. The test of solution 6 was not completed: it has the first-order "
             "line and no held point.", size=10)
    top, h = y + 40, 440
    xv = G.Axis(1e-26, 1e-2, 90, 760, log=True)
    yv = G.Axis(1e-30, 1e-2, top + h, top, log=True)
    for e in range(-30, -1, 4):
        svg.line(90, yv(10.0 ** e), 760, yv(10.0 ** e), G.GRID)
        svg.text(84, yv(10.0 ** e) + 4, f"1e{e}", size=11, anchor="end", tabular=True)
    for e in range(-26, -1, 4):
        svg.line(xv(10.0 ** e), top, xv(10.0 ** e), top + h, G.GRID)
        svg.text(xv(10.0 ** e), top + h + 16, f"1e{e}", size=11, anchor="middle", tabular=True)
    svg.line(90, top, 90, top + h, G.INK_SOFT)
    svg.line(90, top + h, 760, top + h, G.INK_SOFT)
    svg.text(425, top + h + 36, "how far the period is held off, as a part of the period", size=12, fill=G.INK,
             anchor="middle")
    svg.add(f'<text x="24" y="{top + h / 2:.1f}" font-size="12" fill="{G.INK}" text-anchor="middle" '
            f'transform="rotate(-90 24 {top + h / 2:.1f})">closing error per unit of H that stays (μ)</text>')
    clip = lambda v: min(max(v, 1e-30), 1e-2)
    for s, (runs, mu, slope) in sorted(first.items()):
        period = float(runs["a"]["period"])
        per = slope * period / 2  # mu per unit of relative shift
        lo, hi = max(1e-26, 1e-30 / per), min(1e-2, 1e-2 / per)
        svg.line(xv(lo), yv(per * lo), xv(hi), yv(per * hi), colors[s], 1.6)
        floor = yv(clip(mu["a"]))
        meet = min(max(mu["a"] / per, 1e-26), 1e-2)
        svg.add(f'<line x1="{xv(1e-26):.1f}" y1="{floor:.1f}" x2="{xv(meet):.1f}" y2="{floor:.1f}" stroke="{colors[s]}" '
                f'stroke-width="1.2" stroke-dasharray="5 4"/>')
        t = STATED[s] / period
        tx, ty = xv(t), yv(clip(per * t))
        svg.add(f'<path d="M {tx - 6:.1f} {ty + 10:.1f} L {tx + 6:.1f} {ty + 10:.1f} L {tx:.1f} {ty:.1f} Z" fill="{colors[s]}">'
                f'<title>solution {s}: stated error {STATED[s]}</title></path>')
    for s, g, v, runs, mu, *_ in series(path):
        if v:
            continue
        for k in SHIFTS:
            if k in mu and runs[k]["converged"] == "1":
                G.marker(svg, "circle" if g == GRIDS[s][0] else "square", xv(abs(SHIFTS[k])), yv(clip(mu[k])), colors[s],
                         f"solution {s}, grid {g}, {k}: mu {runs[k]['mu']}")
    G.legend(svg, 760, top - 12, [(f"solution {s}" + {5: ", 1e-9 only", 6: ", not completed"}.get(s, ""), colors[s]) for s in sorted(colors)])
    G.better_hint(svg, 90, top, 670, h, "right", label="held firmer", reverse=False)
    hh = G.footnote(svg, ["held.py; held.csv of solver/newmath; flow_period in double-double"], None, [], top + h + 40,
                    "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(hh)


def plot(path, check):
    text = svg_text(path)
    svg = os.path.join(HERE, "held.svg")
    if check:
        same = os.path.exists(svg) and open(svg, encoding="utf-8").read() == text
        print("held.svg", "is current" if same else "DIFFERS")
        sys.exit(0 if same else 1)
    open(svg, "w", encoding="utf-8").write(text)
    print(svg)


def verify(path, mutate):
    found = {(s, g, v): {k for k, ok in bars.items() if not ok} for s, g, v, *_, bars in series(path, mutate)}
    bad = [f"solution {s} {g} {v}: fails {sorted(f)}, expected {sorted(EXPECTED.get((s, g, v), set()))}"
           for (s, g, v), f in found.items() if f != EXPECTED.get((s, g, v), set())]
    bad += [f"solution {s} {gs[0]}: no runs" for s, gs in GRIDS.items() if (s, gs[0]) not in [k[:2] for k in found]]
    print("\n".join(bad) or f"every bar passes but the expected {EXPECTED}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=("run", "csv", "table", "verify", "plot"))
    ap.add_argument("paths", nargs="+")
    ap.add_argument("--workers", type=int, default=5)
    ap.add_argument("--minutes", type=float, default=120)
    ap.add_argument("--csv", default=os.path.join(HERE, "held.csv"))
    ap.add_argument("--mutate", default="", choices=("", "held", "blind"))
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    if a.command == "run":
        run(a.paths[0], a.paths[1], a.workers, a.minutes)
    elif a.command == "csv":
        to_csv(a.paths[0], a.csv)
    elif a.command == "table":
        table(a.paths[0])
    elif a.command == "plot":
        plot(a.paths[0], a.check)
    else:
        verify(a.paths[0], a.mutate)
