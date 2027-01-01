#!/usr/bin/env python3
"""The stored shooting periods (method RT) of solutions 2 and 3 against the flow program, which shares no method with the shooting (#1326).

    python3 solver/newmath/flow_against_rt.py walks ANCHORS --bin=FLOW_PERIOD --dir=DIR [--jobs=6]
    python3 solver/newmath/flow_against_rt.py compare DIR --out=solver/newmath/flow_against_rt.csv [--mutate=moved]
    python3 solver/newmath/flow_against_rt.py controls [--mutate=loose]
    python3 solver/newmath/flow_against_rt.py plot solver/newmath/flow_against_rt.csv [--check] [--mutate=point]

walks takes the solutions of the flow program at D 4, ANCHORS/s2_4_G1.txt and ANCHORS/s3_4_G1.txt, and goes from each through the stored
dimensions on both sides, in steps of at most 0.1 in D. Each start is the polynomial in D through up to three solutions already found (the program's
predict), so no start comes from a stored state. Stored points above D 10 are left out: the flow program is tested at D 4 to 8, and at
D 17.6 its period moves by 1e-3 with the half width of the series on the cone. A step that fails is halved, six times at most. Every dimension is solved on the first grid; every
third stored one, and every one whose period differs from the stored one by more than the stored error, on the second grid too; and on a third grid
where the second still differs by more than both errors, as a check of the verdict. Each solve uses one thread, at most --jobs of them at a time
(DIR/jobs, if written, replaces the number while the walks run), the walks' own solves first. DIR gets sol/, logs/, solves.csv and progress.txt;
a second run takes up the solves already made.

compare writes one row per stored point. The pass criterion is |flow - stored| <= stored error + grid error. The grid error is |G2 - G1| where
both grids were solved, and else the larger of that number at the two nearest such dimensions of the same walk, an estimate. With
--mutate=moved the period of one point that passes with a grid error under 1e-7 is moved by 1e-6, and the command exits 1 when the row is
marked, as it must.

controls: a period moved by 1e-6 against a grid error of 1e-12 and a stated error of 1e-10, and solution 5's old shooting value at D 6 from
solver/newmath/flow_period.csv, must both be marked; exits 1 otherwise (--mutate=loose adds 1e-3 to the grid error).

plot draws flow_against_rt.svg next to the table; --check exits 1 unless the file on disk is what the table gives (--mutate=point changes one
difference in memory, so the check must fail).

The third grid's difference is a column of its own and does not enter the verdict.

    python3 solver/newmath/flow_against_rt.py second DIR SOLUTION:D ... --bin=FLOW_PERIOD

second solves the second grid at dimensions a walk was ended before reaching it there, and adds the solves to DIR/solves.csv.

    python3 solver/newmath/flow_against_rt.py why DIR --bin=FLOW_PERIOD --out=solver/newmath/flow_against_rt_grid.csv [--solution=2 --d=3.1575]

why finds which setting carries the difference between the two grids at one point of a walk: it solves the first grid again with one of n0, nn,
nf and k at a time at its second-grid value, two solves at a time, and writes each period's distance from the first grid's. A last row, nf26, is the
second grid with nf=26.

    python3 solver/newmath/flow_against_rt.py offset TABLE DIR --bin=FLOW_PERIOD --out=OFFSET.csv [--one=5.13125] [--mutate=label]

Shooting walks that add up their steps stand a few ulps beside the D they are listed at (D_solved of solver/rt/data/rt_values.csv; the table of
all D keeps only D). For every point of TABLE that is outside and has such a row, offset takes the slope of the stored periods in D times that
offset out of the difference. It tests this on the one point --one: the flow program solves it at the exact value of the D_solved double, on the
second grid from the walk's solution in DIR, and must give the stored period within the stored error + the point's grid error. --mutate=label
takes that one value at the listed D and must exit 1. compare with --offset=OFFSET.csv adds the corrected differences as columns.

The committed files: compare writes solver/newmath/flow_against_rt.csv, offset writes solver/newmath/flow_against_rt_offset.csv, and plot draws
solver/newmath/flow_against_rt.svg from the first.
"""
import contextlib
import csv
import os
import re
import subprocess
import sys
import threading
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, getcontext

getcontext().prec = 34
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
G1 = ["n0=20", "nn=24", "nf=18", "k=50"]
G2 = ["n0=26", "nn=30", "nf=22", "k=60"]
G3 = ["n0=28", "nn=36", "nf=26", "k=64", "pieces=24"]
GRIDS = {"G1": G1, "G2": G2, "G3": G3}
STEP, TOL, HALVINGS = Decimal("0.1"), "1e-15", 6
TOP = Decimal(10)  # stored points above this D are left out
SOLVES = ["solution", "branch", "D", "grid", "nodes", "start_period", "period", "moved", "last_step", "steps", "seconds", "outcome", "file"]


def stored(solution):
    """the best shooting rows of one solution, by D"""
    with open(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv"), newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["solution"] == solution and r["method"] == "RT" and r["best"] == "1" and r["grade"] == "solved"]
    return sorted(rows, key=lambda r: Decimal(r["D"]))


def read_log(text):
    """(start period, period, last step, Newton steps, outcome) of one solve's log"""
    start = re.search(r"start period (\S+)", text)
    end = re.search(r"^(SOLVED|NOT SOLVED) D \S+ period (\S+) ", text, re.M)
    steps = re.findall(r"^  it \d+ .*? next (\S+) ", text, re.M)
    again = re.findall(r"^ +same matrix: .* next (\S+)$", text, re.M)
    if not (start and end):
        return (Decimal(start[1]) if start else None), None, None, len(steps), "failed"
    last = text.rstrip().rfind("same matrix:") > text.rstrip().rfind("\n  it ")
    return Decimal(start[1]), Decimal(end[2]), (again if last and again else steps or [""])[-1], len(steps), end[1]


class Gate:
    """at most DIR/jobs solves at a time, the walks' own before the finer grids"""

    def __init__(self, path, jobs):
        self.path, self.jobs, self.running, self.urgent, self.cond = path, jobs, 0, 0, threading.Condition()

    def limit(self):
        try:
            with open(self.path) as f:
                return int(f.read())
        except (OSError, ValueError):
            return self.jobs

    @contextlib.contextmanager
    def slot(self, urgent):
        with self.cond:
            self.urgent += urgent
            while self.running >= self.limit() or (not urgent and self.urgent):
                self.cond.wait(30)
            self.urgent -= urgent
            self.running += 1
            self.cond.notify_all()
        try:
            yield
        finally:
            with self.cond:
                self.running -= 1
                self.cond.notify_all()


LOCK = threading.Lock()


class Walk:
    def __init__(self, solution, branch, binary, out, gate, finer):
        self.solution, self.branch, self.bin, self.out, self.gate, self.finer = solution, branch, binary, out, gate, finer
        self.env = dict(os.environ, RAYON_NUM_THREADS="1")
        for d in ("sol", "logs"):
            os.makedirs(os.path.join(out, d), exist_ok=True)

    def call(self, log, urgent, *args):
        cmd = ["/usr/bin/time", "-l", self.bin, *args]
        with self.gate.slot(urgent):
            r = subprocess.run(cmd, capture_output=True, text=True, env=self.env)
        with open(log, "a") as f:
            f.write(" ".join(cmd) + "\n" + r.stdout + r.stderr + f"END rc {r.returncode}\n")
        return r.returncode, r.stdout

    def files(self, d, grid):
        stem = f"s{self.solution}_{d}_{grid}"
        return os.path.join(self.out, "sol", stem + ".txt"), os.path.join(self.out, "logs", stem + ".log")

    def earlier(self, d, grid):
        """the log text of an earlier run's solve that succeeded"""
        out, log = self.files(d, grid)
        if os.path.exists(log) and os.path.exists(out):
            with open(log) as f:
                runs = f.read().split("END rc")
            if len(runs) > 1 and read_log(runs[-2])[4] == "SOLVED":
                return runs[-2]

    def solve(self, d, grid, start, nodes, at=None):
        """solve at d on one grid from the file start, or take up an earlier run's solve; returns (ok, period, solution file)"""
        out, log = self.files(d, grid)
        text = self.earlier(d, grid)
        new = text is None
        if new:
            _, text = self.call(log, grid == "G1", "solve", start, out, f"d={at or d}", *GRIDS[grid], f"tol={TOL}", "it=12")
        first, period, last, steps, outcome = read_log(text)
        moved = None if period is None else period - first
        # a period far from its start is another solution
        if outcome == "SOLVED" and abs(moved) > Decimal("0.02") * abs(first):
            outcome = "jumped"
        if new:
            seconds = re.search(r" (\d+) s\s*$", text)
            self.record(d, grid, nodes, first, period, moved, last, steps, seconds[1] if seconds else "", outcome, out)
        return outcome == "SOLVED", period, out

    def record(self, *row):
        with LOCK:
            self.write(*row)

    def write(self, *row):
        path = os.path.join(self.out, "solves.csv")
        new = not os.path.exists(path)
        with open(path, "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new:
                w.writerow(SOLVES)
            d, grid, nodes, first, period, moved, last, steps, seconds, outcome, name = row
            w.writerow([self.solution, self.branch, d, grid, " ".join(map(str, nodes)), first, period, "" if moved is None else f"{moved:.3e}", last, steps, seconds, outcome,
                        os.path.basename(name)])

    def say(self, line):
        with LOCK:
            with open(os.path.join(self.out, "progress.txt"), "a") as f:
                f.write(line + "\n")
            print(line, flush=True)

    def start(self, solved, d):
        """a start at d from the nearest solutions, none closer to another than half the step"""
        step = min(abs(d - x) for x, _ in solved)
        nodes = []
        for x, path in sorted(solved, key=lambda s: abs(d - s[0])):
            if all(abs(x - y) >= step / 2 for y, _ in nodes):
                nodes.append((x, path))
            if len(nodes) == 3:
                break
        if len(nodes) == 1:
            return nodes[0][1], [nodes[0][0]]
        out = os.path.join(self.out, "sol", f"s{self.solution}_{d}_start.txt")
        rc, _ = self.call(os.path.join(self.out, "logs", f"s{self.solution}_{d}_start.log"), True, "predict", out, *[p for _, p in nodes], f"d={d}")
        return (out if rc == 0 else None), [x for x, _ in nodes]

    def fine(self, row, target, period, path):
        """the second grid at a stored dimension, and the third where the second still differs"""
        ok, two, path = self.solve(target, "G2", path, [])
        if not ok:
            return self.say(f"FAIL {self.solution} {target} G2")
        stored_period, error = Decimal(row["Delta"]), Decimal(row["error"] or 0)
        if abs(two - stored_period) > error + abs(two - period):
            ok, three, _ = self.solve(target, "G3", path, [])
            self.say(f"OUTSIDE {self.solution} {target} G2 {two - stored_period:.1e} G3 {three - stored_period:.1e}" if ok else f"FAIL {self.solution} {target} G3")

    def run(self, anchor):
        four, up = Decimal(4), self.branch == "up"
        rows = {Decimal(r["D"]): r for r in stored(self.solution)}
        targets = sorted((d for d in rows if (four < d <= TOP if up else d <= four)), reverse=not up)
        solved, count = [(four, anchor)], 0
        for target in targets:
            halvings = 0
            while True:
                last = solved[-1][0]
                if target == four:
                    d = four
                else:
                    n = int((abs(target - last) / STEP).to_integral_value(rounding="ROUND_CEILING"))
                    d = target if n <= 1 and not halvings else (last + (target - last) / max(n, 1) / 2**halvings).quantize(Decimal("1e-12"))
                start, nodes = None, []
                if self.earlier(d, "G1") is None:
                    start, nodes = (anchor, []) if d == four else self.start(solved, d)
                    ok, period, path = (False, None, None) if start is None else self.solve(d, "G1", start, nodes)
                else:
                    ok, period, path = self.solve(d, "G1", start, nodes)
                if not ok:
                    halvings += 1
                    if halvings > HALVINGS or target == four:
                        return self.say(f"STOP {self.solution} {self.branch} at D {target}: no solve at D {d} from D {last} after {halvings - 1} halvings")
                    continue
                if d != four:
                    solved.append((d, path))
                else:
                    solved = [(four, path)]
                halvings = max(halvings - 1, 0)
                if d == target:
                    break
            row, count = rows[target], count + 1
            differs = abs(period - Decimal(row["Delta"])) > Decimal(row["error"] or 0)
            if count % 3 == 1 or differs:
                self.finer.submit(self.fine, row, target, period, path).add_done_callback(self.failed)
            self.say(f"POINT {self.solution} {target} {self.branch} {period - Decimal(row['Delta']):.1e}")
        self.say(f"END {self.solution} {self.branch} {count} points")

    def failed(self, future):
        if future.exception():
            self.say(f"FAIL {self.solution} {self.branch}: {future.exception()!r}")


def walks(anchors, binary, out, jobs):
    os.makedirs(out, exist_ok=True)
    gate = Gate(os.path.join(out, "jobs"), jobs)
    with ThreadPoolExecutor(8) as finer:
        threads = [threading.Thread(target=Walk(solution, branch, binary, out, gate, finer).run, args=(os.path.join(anchors, f"s{solution}_4_G1.txt"),))
                   for solution in ("3", "2") for branch in ("down", "up")]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
    print("END walks", flush=True)


def last_solves(directory):
    """(solution, D, grid) -> the latest solved row of solves.csv, with its branch"""
    out = {}
    with open(os.path.join(directory, "solves.csv"), newline="") as f:
        for r in csv.DictReader(f):
            if r["outcome"] == "SOLVED":
                out[r["solution"], Decimal(r["D"]), r["grid"]] = r
    return out


def judge(rows, solves, solution):
    """one dict per stored row of a solution"""
    both = {(solves[k]["branch"], k[1]): abs(Decimal(solves[k]["period"]) - Decimal(solves[solution, k[1], "G1"]["period"]))
            for k in solves if k[0] == solution and k[2] == "G2" and (solution, k[1], "G1") in solves}
    for r in rows:
        d = Decimal(r["D"])
        out = dict(solution=solution, D=r["D"], stored_period=r["Delta"], stored_error=r["error"], flow_period="", grid_error="", grids="", difference="", third_grid_difference="", verdict="left out, above D 10" if d > TOP else "not reached")
        one, two, three = (solves.get((solution, d, g)) for g in ("G1", "G2", "G3"))
        if one:
            if two:
                period, error, grids = Decimal(two["period"]), both[two["branch"], d], "G1 G2"
            else:
                near = sorted((abs(x - d), e) for (b, x), e in both.items() if b == one["branch"])[:2]
                period, error, grids = Decimal(one["period"]), max((e for _, e in near), default=None), "G1"
            difference = period - Decimal(r["Delta"])
            out.update(flow_period=period, grids=grids, difference=f"{difference:.3e}")
            if three:
                out.update(third_grid_difference=f"{Decimal(three['period']) - Decimal(r['Delta']):.3e}")
            if error is None:
                out.update(verdict="no grid error")
            else:
                error = max(error, Decimal(one["last_step"] or 0) if grids == "G1" else Decimal(two["last_step"] or 0))
                inside = abs(difference) <= Decimal(r["error"] or 0) + error
                out.update(grid_error=f"{error:.1e}", verdict=("inside" if inside else "outside") + ("" if r["error"] else ", no stored error"))
        yield out


def solved_at():
    """(solution, D) -> (stored Delta, D_solved) of every shooting row of rt_values.csv"""
    out = {}
    with open(os.path.join(ROOT, "solver", "rt", "data", "rt_values.csv"), newline="") as f:
        for r in csv.DictReader(f):
            out.setdefault((r["solution"], Decimal(r["D"])), []).append((Decimal(r["Delta"]), r["D_solved"]))
    return out


def offset(table, directory, binary, out, one, mutate):
    if mutate not in (None, "label"):
        sys.exit(__doc__)
    with open(table, newline="") as f:
        rows = list(csv.DictReader(f))
    known, result, tested = solved_at(), [], None
    for solution in ("2", "3"):
        periods = sorted((Decimal(r["D"]), Decimal(r["stored_period"]), r) for r in rows if r["solution"] == solution)
        for i, (d, period, r) in enumerate(periods):
            if not r["verdict"].startswith("outside"):
                continue
            at = next((a for delta, a in known.get((solution, d), []) if a and abs(delta - period) < Decimal("1e-20")), None)
            if at is None or Decimal(float(at)) == d:
                continue
            below, above = periods[max(i - 1, 0)], periods[min(i + 1, len(periods) - 1)]
            slope = (above[1] - below[1]) / (above[0] - below[0])
            shift = Decimal(float(at)) - d
            corrected = Decimal(r["difference"]) + slope * shift
            allowed = Decimal(r["stored_error"] or 0) + Decimal(r["grid_error"])
            row = dict(solution=solution, D=r["D"], D_solved=at, offset=f"{shift:.3e}", slope=f"{slope:.4f}", stored_period=r["stored_period"], stored_error=r["stored_error"],
                       grid_error=r["grid_error"], difference_at_D=r["difference"], difference_at_D_solved=f"{corrected:.3e}", flow_solved_at_D_solved="",
                       verdict="inside" if abs(corrected) <= allowed else "outside")
            result.append(row)
            if d == Decimal(one):
                tested = (row, r, allowed)
    if tested is None:
        sys.exit(f"D {one} is not one of the points outside at the listed D with a D_solved")
    row, r, allowed = tested
    walk = Walk(row["solution"], "offset", binary, os.path.join(directory, "offset"), Gate(os.path.join(directory, "offset-jobs"), 1), None)
    ok, value, _ = walk.solve(Decimal(row["D"]), "G2", os.path.join(directory, "sol", f"s{row['solution']}_{row['D']}_G2.txt"), [], at=Decimal(float(row["D_solved"])))
    if not ok:
        sys.exit(f"D {one}: no solve at D_solved")
    row["flow_solved_at_D_solved"] = value
    if mutate:
        value = Decimal(r["flow_period"])
    miss = value - Decimal(row["stored_period"])
    passed = abs(miss) <= allowed
    print(f"solution {row['solution']} D {row['D']} solved at D {row['D_solved']}: flow - stored {miss:.2e}, allowed {allowed:.2e}, {'passes' if passed else 'FAILS'}")
    if not mutate:
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, list(result[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(result)
        v = [x["verdict"] for x in result]
        print(f"{len(result)} points corrected by offset times slope: " + ", ".join(f"{v.count(x)} {x}" for x in sorted(set(v))))
    return 0 if passed else 1


def compare(directory, out, mutate, offsets=None):
    if mutate not in (None, "moved"):
        sys.exit(__doc__)
    solves, table, marked = last_solves(directory), [], None
    for solution in ("2", "3"):
        rows = stored(solution)
        if mutate and marked is None:
            i = next(i for i, r in enumerate(judge(rows, solves, solution)) if r["verdict"].startswith("inside") and Decimal(str(r["grid_error"])) < Decimal("1e-7"))
            rows[i] = dict(rows[i], Delta=str(Decimal(rows[i]["Delta"]) + Decimal("1e-6")))
            marked = (solution, rows[i]["D"])
        table += list(judge(rows, solves, solution))
    again = {}
    if offsets:
        with open(offsets, newline="") as f:
            again = {(r["solution"], r["D"]): r for r in csv.DictReader(f)}
    for r in table:
        row = again.get((r["solution"], r["D"]), {})
        r.update(D_solved=row.get("D_solved", ""), difference_at_D_solved=row.get("difference_at_D_solved", ""), verdict_at_D_solved=row.get("verdict", ""))
    if mutate:
        row = next(r for r in table if (r["solution"], r["D"]) == marked)
        print(f"solution {marked[0]} D {marked[1]} moved by 1e-6: {row['verdict']}, difference {row['difference']}")
        return 1 if row["verdict"].startswith("outside") else 0
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, list(table[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(table)
    for solution in ("2", "3"):
        v = [r["verdict"].split(",")[0] for r in table if r["solution"] == solution]
        print(f"solution {solution}: {len(v)} points, " + ", ".join(f"{v.count(x)} {x}" for x in sorted(set(v))))


def controls(mutate):
    if mutate not in (None, "loose"):
        sys.exit(__doc__)
    loose = Decimal("1e-3") if mutate else Decimal(0)
    with open(os.path.join(HERE, "flow_period.csv"), newline="") as f:
        old = next(r for r in csv.DictReader(f) if r["solution"] == "5" and Decimal(r["D"]) == 6)
    cases = (("a period moved by 1e-6", Decimal("1e-6"), Decimal("1e-10") + Decimal("1e-12")),
             ("solution 5 at D 6, the old shooting value " + old["stored"], abs(Decimal(old["period"]) - Decimal(old["stored"])),
              Decimal(old["stored_error"]) + Decimal(old["error"])))
    good = True
    for name, difference, allowed in cases:
        marked = difference > allowed + loose
        good &= marked
        print(f"{name}: difference {difference:.2e}, allowed {allowed + loose:.2e}, {'marked' if marked else 'NOT MARKED'}")
    return 0 if good else 1


def draw(rows):
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    from data_graphs import GRID, INK, INK_SOFT, SERIES, Axis, Svg, text_width
    inside, outside, allowed = SERIES[0], SERIES[7], SERIES[9]
    above = sum(r["verdict"].startswith("left out") for r in rows)
    rows = [r for r in rows if not r["verdict"].startswith("left out")]
    reached = [r for r in rows if r["difference"]]
    explained = sum(r.get("verdict_at_D_solved") == "inside" for r in reached)
    bad = sum(r["verdict"].startswith("outside") for r in reached) - explained
    rounded = SERIES[1]
    svg = Svg(900)
    svg.text(20, 26, f"{bad} of {len(reached)} stored shooting periods disagree with the flow program; {explained} more are listed at a rounded D", size=15, fill=INK, weight="bold")
    svg.text(20, 45, f"One dot a stored D; {len(rows) - len(reached)} of the {len(rows)} stored points were not reached and are drawn on the bottom line. "
             f"D axis is logarithmic in D \u2212 3; {above} points above D 10 are left out.", size=11)
    lx = 24
    for mark, label in (("dot", "blue: inside both errors"), ("bad", "red: outside them"),
                        ("rounded", "orange: only the listed D is off"),
                        ("dash", "gray dash: stored + grid error"), ("ring", "ring: not reached")):
        if mark == "dash":
            svg.line(lx - 4, 64, lx + 4, 64, allowed, 2)
        elif mark == "ring":
            svg.add(f'<circle cx="{lx}" cy="64" r="3" fill="{GRID}" stroke="{INK_SOFT}"/>')
        else:
            svg.add(f'<circle cx="{lx}" cy="64" r="3.2" fill="{dict(dot=inside, bad=outside, rounded=rounded)[mark]}"/>')
        svg.text(lx + 10, 68, label, size=11, fill=INK)
        lx += text_width(label, 11) * 0.9 + 22
    x = Axis(6e-5, 7, 86, 880, log=True)
    top = 92
    for solution in ("3", "2"):
        bottom = top + 220
        y = Axis(1e-19, 1e-3, bottom, top + 14, log=True)
        svg.text(86, top + 4, f"solution {solution}", size=12, fill=INK)
        for e in range(-18, -2, 3):
            svg.line(86, y(10.0 ** e), 880, y(10.0 ** e), GRID)
            svg.text(78, y(10.0 ** e) + 4, f"1e{e}", size=11, anchor="end", tabular=True)
        for d in (3.0001, 3.001, 3.01, 3.1, 4, 8):
            svg.line(x(d - 3), top + 14, x(d - 3), bottom, GRID)
            svg.text(x(d - 3), bottom + 16, f"D {d:g}", size=11, anchor="middle", tabular=True)
        for r in (r for r in rows if r["solution"] == solution):
            px = x(float(Decimal(r["D"]) - 3))
            if not r["difference"]:
                svg.add(f'<circle cx="{px:.1f}" cy="{bottom:.1f}" r="3" fill="{GRID}" stroke="{INK_SOFT}"><title>D {r["D"]}: not reached</title></circle>')
                continue
            value = min(max(abs(float(r["difference"])), 1e-19), 1e-3)
            if r["grid_error"]:
                bound = min(max(float(r["stored_error"] or 0) + float(r["grid_error"]), 1e-19), 1e-3)
                svg.line(px - 4, y(bound), px + 4, y(bound), allowed, 2)
            color = rounded if r.get("verdict_at_D_solved") == "inside" else outside if r["verdict"].startswith("outside") else inside
            svg.add(f'<circle cx="{px:.1f}" cy="{y(value):.1f}" r="3.2" fill="{color}"><title>D {r["D"]}: difference {r["difference"]}, {r["verdict"]}</title></circle>')
        top = bottom + 44
    svg.add(f'<text x="24" y="320" font-size="12" fill="{INK}" text-anchor="middle" transform="rotate(-90 24 320)">size of the difference in the period \u0394</text>')
    return svg.finish(top)


def plot(path, check, mutate):
    if mutate not in (None, "point"):
        sys.exit(__doc__)
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if mutate:
        next(r for r in rows if r["difference"])["difference"] = "1e-4"
    text, out = draw(rows), os.path.join(os.path.dirname(os.path.abspath(path)), "flow_against_rt.svg")
    if check:
        with open(out) as f:
            same = f.read() == text
        print(f"{out}: {'matches' if same else 'DIFFERS from'} {path}")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


def why(directory, binary, out, solution="2", d="3.1575"):
    os.makedirs(os.path.join(directory, "why"), exist_ok=True)
    base = os.path.join(directory, "sol", f"s{solution}_{d}_G1.txt")

    def with_value(grid, key, value):
        return [f"{key}={value}" if v.split("=")[0] == key else v for v in grid]

    def run(key, grid, start=base):
        stem = os.path.join(directory, "why", f"s{solution}_{d}_{key}")
        if not os.path.exists(stem + ".log") or read_log(open(stem + ".log").read())[4] != "SOLVED":
            with open(stem + ".log", "w") as log:
                subprocess.run([binary, "solve", base, stem + ".txt", f"d={d}", *grid, f"tol={TOL}", "it=12"], stdout=log, stderr=subprocess.STDOUT,
                               env=dict(os.environ, RAYON_NUM_THREADS="1"))
        _, period, _, _, outcome = read_log(open(stem + ".log").read())
        return key, grid, period if outcome == "SOLVED" else None

    second = dict(v.split("=") for v in G2)
    with ThreadPoolExecutor(2) as pool:
        solved = list(pool.map(run, ("n0", "nn", "nf", "k"), [with_value(G1, k, second[k]) for k in ("n0", "nn", "nf", "k")]))
    finest = run("nf26", with_value(G2, "nf", "26"), base.replace("_G1.txt", "_G2.txt"))
    with open(os.path.join(directory, "solves.csv"), newline="") as f:
        walk = {r["grid"]: Decimal(r["period"]) for r in csv.DictReader(f) if (r["solution"], r["D"], r["outcome"]) == (solution, d, "SOLVED")}
    rows = [("G1", G1, walk["G1"])] + solved + [("G2", G2, walk["G2"]), finest]
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["solution", "D", "changed", "n0", "nn", "nf", "k", "period", "minus_G1"])
        for changed, grid, period in rows:
            shift = "" if period is None else f"{period - walk['G1']:.3e}"
            w.writerow([solution, d, changed, *[v.split("=")[1] for v in grid], "" if period is None else period, shift])
            print(changed, shift or "not solved")


def second(directory, binary, points):
    """the second grid at dimensions a walk left on the first, each point written as SOLUTION:D"""
    for point in points:
        solution, d = point.split(":")
        walk = Walk(solution, "down" if Decimal(d) < 4 else "up", binary, directory, Gate(os.path.join(directory, "second-jobs"), 1), None)
        ok, period, _ = walk.solve(Decimal(d), "G2", os.path.join(directory, "sol", f"s{solution}_{d}_G1.txt"), [])
        print(point, period if ok else "not solved")


def main():
    kw = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if args[:1] == ["walks"] and len(args) == 2 and {"bin", "dir"} <= set(kw):
        return walks(args[1], kw["bin"], kw["dir"], int(kw.get("jobs", 6)))
    if args[:1] == ["compare"] and len(args) == 2 and "out" in kw:
        return compare(args[1], kw["out"], kw.get("mutate"), kw.get("offset"))
    if args[:1] == ["offset"] and len(args) == 3 and {"bin", "out"} <= set(kw):
        return offset(args[1], args[2], kw["bin"], kw["out"], kw.get("one", "5.13125"), kw.get("mutate"))
    if args[:1] == ["why"] and len(args) == 2 and {"bin", "out"} <= set(kw):
        return why(args[1], kw["bin"], kw["out"], kw.get("solution", "2"), kw.get("d", "3.1575"))
    if args[:1] == ["second"] and len(args) > 2 and "bin" in kw:
        return second(args[1], kw["bin"], args[2:])
    if args[:1] == ["plot"] and len(args) == 2:
        return plot(args[1], "check" in kw, kw.get("mutate"))
    if args == ["controls"]:
        return controls(kw.get("mutate"))
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
