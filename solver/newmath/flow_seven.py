#!/usr/bin/env python3
"""Solution 7 of the flow of one function, walked down in D from its solved state (notes/FLOW_SEVEN.md, #1326).

The program is solver/newmath/flow_period. FOLDER holds the states in sol/ and the logs in logs/. Run from the repository's root as
`python3 solver/newmath/flow_seven.py CMD`.

  known STATE FOLDER --bin=PROGRAM [--mutate=known]  the known case: STATE is solution 6 at D 7, solved as `moved` solves; exits 1 unless
                                                     both periods are within 1e-10 of flow_period.csv
  stall START FOLDER --bin=PATCHED [--mutate=damp]  the walk's failed start at D 4.6848 solves when a step is also accepted on a
                                                     tenfold fall of the residual or a residual under 1e-9; exits 1 without
  walk FOLDER --bin=PROGRAM [--to=4] [--grid=G1|W]   solves on a walk grid at falling D, each start extrapolated from
                                                     --states=4 states of that grid at least --gap=0.04 apart in D
  moved FOLDER D... --bin=PROGRAM [--dh=0.001]       at each D, from the walk's state: grid G2 with the start's half period up by dh,
                                                     and grid G3 (more points and pieces) with it down by dh
  table FOLDER [--write]                             flow_seven_solves.csv (every solve) and flow_seven.csv (each D that has two
                                                     grids and starts moved to both sides, with the step from solution 6 and the
                                                     rule of period_step.py)
  check [--mutate=grid|side|period|rule|drift]       exits 1 unless flow_seven.csv follows from flow_seven_solves.csv by that
                                                     rule, every step is within 1.2 % of period_step.rule, and the two drift numbers of
                                                     flow_seven_drift.csv agree

  plot [--check]                                     flow_seven.svg from flow_seven.csv; --check exits 1 unless it is current
  modes FOLDER D... --bin=PROGRAM [--write]          flow_seven_modes.csv from the rates outputs FOLDER/s7_<D>_<grid>.out of two grids (the
                                                     program of raw I1326-growthdd) and the cone's rate of the state beside each
  count [--mutate=mode|cone|grid]                    exits 1 unless at every D of flow_seven_modes.csv both grids have 13 settled real
                                                     rates above the cone's, agree on them within 1e-6 and share no complex rate
  build DIR [--mutate=generic]                        copies the program to DIR, applies flow_seven.patch, builds it and exits 1 unless it has fma instructions; prints its path
  drift STATE... --bin=PATCHED [--write] [--mutate=drift]   flow_seven_drift.csv: how far the period can move per unit of
                                                     residual, from the Newton matrix; exits 1 unless a Newton step gives it back
  start OUT HIGH LOW PERIOD --bin=PATCHED [--cone=0.7]   a start at the period PERIOD from two solutions at one D, HIGH the one
                                                     with the longer period (it did not work; see the note)
"""
import csv
import glob
import math
import os
import platform
import re
import resource
import shutil
import subprocess
import sys
import time
from decimal import Decimal

import period_step
from growth_flow import LINE, SETTLED, real

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def build(out):
    out = os.path.abspath(out)
    crate = os.path.join(HERE, "flow_period")
    os.makedirs(out, exist_ok=True)
    for name in ("Cargo.toml", "Cargo.lock"):
        shutil.copy(os.path.join(crate, name), out)
    for name in ("src", ".cargo"):
        shutil.copytree(os.path.join(crate, name), os.path.join(out, name), dirs_exist_ok=True)
    subprocess.run(["patch", "-p1", "-d", out, "-i", os.path.join(HERE, "flow_seven.patch")], check=True)
    env = dict(os.environ, RUSTFLAGS="-C target-cpu=x86-64") if MUT == "generic" else None
    subprocess.run(["cargo", "build", "--release"], check=True, cwd=out, env=env)  # cargo reads .cargo/config.toml from the working directory
    exe = os.path.join(out, "target", "release", "flow_period")
    native(exe)
    print(exe)


def native(exe):
    """exits 1 unless the binary has the fused multiply-add instructions of a native build (1825 vfmadd; 389 without the flags)"""
    word, least = ("fmla", 1) if platform.machine() in ("arm64", "aarch64") else ("vfmadd", 1000)
    text = subprocess.run(["objdump", "-d", exe], check=True, capture_output=True, text=True).stdout
    n = text.count(word)
    print(f"{word} instructions in {exe}: {n}")
    if n < least:
        sys.exit(f"FAIL: {exe} has {n} {word}, fewer than {least}: built without target-cpu=native")


def start(out, high, low, period):
    cone = float(KW.get("cone", "0.7"))
    extra = [f"cone={cone}"] if cone else []
    subprocess.run([os.path.expanduser(KW["bin"]), "predict", out, high, low, f"p={period}", "cmin=-2", *extra], check=True)


WALKS = ("G1", "W")  # the walk's grids, which carry no accepted period
GRIDS = {"W": "n0=20 nn=28 nf=22 jn=4 wn=0.3 wf=0.4 x1=0.2 xs=0.4 k=50",
         "G1": "n0=20 nn=24 nf=18 jn=4 wn=0.3 wf=0.4 x1=0.2 xs=0.4 k=50",
         "G2": "n0=26 nn=30 nf=22 jn=4 wn=0.3 wf=0.4 x1=0.2 xs=0.4 k=60",
         "G3": "n0=28 nn=36 nf=26 jn=4 wn=0.3 wf=0.4 x1=0.2 xs=0.4 k=64 pieces=24"}
STOPS = (7.0, 6.0, 5.0, 4.5, 4.0)  # each walk solves these D exactly
STALLED = 20.997335940761  # solution 7 at D 4.6848 on grid W, by full Newton steps
MOVED = 1e-3  # a start counts as moved when its period is at least this far from the end
MUT = KW.get("mutate")
SOLVES = ["D", "grid", "start", "start_period", "n0", "nn", "nf", "k", "pieces", "period", "residual", "last_step", "seconds"]
ACCEPTED = ["D", "period", "error", "solves", "moved_starts", "walk_minus_period", "period6", "step", "rule", "miss"]
DRIFT = ["D", "state", "period", "residual", "drift", "check"]
MODES = ["D", "grid", "half_period", "kappa", "rank", "rate", "phase", "residual", "change"]


def solve(bin, source, out, log, *keys, cpu=7200):
    """one solve under a CPU time limit; the period, or None when it did not converge"""
    cpu = int(float(KW.get("cpu", cpu)))
    with open(log, "w") as f:
        rules = (f"drop={KW.get('drop', '10')}", f"full={KW.get('full', '1e-9')}")  # keys of the built program only
        keys = (f"tol={KW.get('tol', '1e-11')}", *rules, *KW.get("keys", "").split(), *keys)
        subprocess.run([bin, "solve", source, out, *keys], stdout=f, stderr=subprocess.STDOUT,
                       preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_CPU, (cpu, cpu)))
    end = re.search(r"^SOLVED D \S+ period (\S+) ", open(log).read(), re.M)
    return float(end[1]) if end else None


def at_floor(log):
    """the period of a solve that stopped at its rounding floor, where no full Newton step can pass any more, else None"""
    its = re.findall(r"^  it \d+ residual (\S+) .*? period (\S+) next (\S+)", open(log).read(), re.M)
    return float(its[-1][1]) if its and float(its[-1][0]) < 1e-12 and float(its[-1][2]) < 1e-9 else None


def stored_period(D):
    """the parabola through the three stored periods of solution 7 at the lowest D"""
    with open(os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv")) as f:
        rows = sorted((float(r["D"]), float(r["Delta"])) for r in csv.DictReader(f) if r["solution"] == "7" and r["best"] == "1")[:3]
    return sum(P * math.prod((D - b) / (a - b) for b, _ in rows if b != a) for a, P in rows)


def known(source, folder):
    want = next(Decimal(r["period"]) for r in read("flow_period.csv") if r["solution"] == "6" and float(r["D"]) == 7)
    want += Decimal("1e-9") if MUT == "known" else 0
    ok = True
    os.makedirs(folder, exist_ok=True)
    for grid, side, sign in (("G2", "up", 1), ("G3", "down", -1)):
        name = os.path.join(folder, f"s6_7_{grid}_{side}")
        if not os.path.exists(name + ".log"):
            solve(os.path.expanduser(KW["bin"]), source, name + ".txt", name + ".log", f"dh={sign * MOVED}", "it=30", *GRIDS[grid].split(), cpu=20000)
        with open(name + ".log") as f:
            end = re.search(r"^SOLVED D \S+ period (\S+) ", f.read(), re.M)
        off = Decimal(end[1]) - want if end else None
        good = off is not None and abs(off) <= Decimal("1e-10")
        print(f"solution 6 at D 7, {grid} moved {side}:", f"{off:.1e} from the stored period" if end else "not solved", "" if good else " FAIL")
        ok &= good
    return ok


def stall(source, folder):
    """SOURCE is the walk's start at D 4.6848, refused by the damping test alone (--mutate=damp) at every step"""
    os.makedirs(folder, exist_ok=True)
    name = os.path.join(folder, f"s7_4.6848_W_{MUT or 'drop'}")
    off = ["drop=inf", "full=0"] if MUT == "damp" else []
    P = solve(os.path.expanduser(KW["bin"]), source, name + ".txt", name + ".log", "d=4.6848", "it=12", *GRIDS["W"].split(), *off)
    P = P or at_floor(name + ".log")  # the walk's own rule: the corrections bottom out near 3e-11 here
    good = P is not None and abs(P - STALLED) < 1e-8
    print("D 4.6848 from the walk's failed start:", "not solved" if P is None else f"period {P:.12f}", "" if good else " FAIL")
    return good


def walked_states(sol):
    """the walk's states, lowest D first; at a D solved on both walk grids the finer one"""
    found = {}
    for name in WALKS[::-1]:
        for p in glob.glob(os.path.join(sol, f"s7_*_{name}.txt")):
            found.setdefault(float(re.search(r"s7_([\d.]+)_", os.path.basename(p))[1]), p)
    return sorted(found.items())


def walk(folder):
    bin, to = os.path.expanduser(KW["bin"]), float(KW.get("to", "4"))
    step, most = float(KW.get("step", "0.05")), float(KW.get("max-step", "0.4"))
    sol, logs = os.path.join(folder, "sol"), os.path.join(folder, "logs")
    grid = KW.get("grid", "G1")
    done = [(d, p) for d, p in walked_states(sol) if p.endswith(f"_{grid}.txt")]  # the other grid's error would be extrapolated too
    assert done, f"no solved state on grid {grid} in DIR/sol"
    while done[0][0] > to + 1e-9:
        if time.time() > float(KW.get("deadline", "inf")):
            sys.exit(f"deadline at D {done[0][0]:g}")
        last = done[0][0]
        D = round(max([last - step, to, *(s for s in STOPS if s < last - 1e-9)]), 4)
        start, out = os.path.join(folder, "start.txt"), os.path.join(sol, f"s7_{D:g}_{grid}.txt")
        log = os.path.join(logs, f"s7_{D:g}_{grid}_walk.log")
        trial = os.path.join(folder, "trial.txt")  # the program saves unfinished states, so a state is named solved only at the end
        near = [done[0]]
        for q in done[1:]:  # states close together differ by their grids' errors, which the extrapolation would magnify
            if q[0] - near[-1][0] >= float(KW.get("gap", "0.04")):
                near.append(q)
        said = subprocess.run([bin, "predict", start, *[p for _, p in near[:int(KW.get("states", "4"))]], f"d={D:g}", "cmin=-2"], capture_output=True, text=True)
        guess = re.search(r"^start at D \S+ period (\S+)", said.stdout, re.M)
        want = stored_period(D) if len(done) < 3 else float(guess[1]) if guess else 0.0
        keys = [f"h={want / 2:.12f}"] if len(done) < 3 else []
        P = solve(bin, start, trial, log, f"d={D:g}", *keys, f"it={KW.get('it', '30' if len(done) < 3 else '12')}", *GRIDS[grid].split()) if guess else None
        if guess and P is None:
            P = at_floor(log)  # good enough to extrapolate from; accepted periods come from moved()
        if P is not None and abs(P - want) < 0.02:
            iterations = len(re.findall(r"^  it \d", open(log).read(), re.M))
            print(f"D {D:g} period {P:.12f} start off by {P - want:+.1e} iterations {iterations} step {last - D:g}", flush=True)
            os.replace(trial, out)
            done.insert(0, (D, out))
            step = min(most, step * (1.5 if iterations <= 4 else 1.25 if iterations <= 6 else 1.0 if iterations <= 8 else 0.7))
        else:
            os.replace(log, f"{log[:-4]}_{last - D:g}.failed") if os.path.exists(log) else None
            step = (last - D) / 2
            print(f"D {D:g} failed ({said.stderr.strip()[-200:] if not guess else P}), step now {step:g}", flush=True)
            if step < float(KW.get("min-step", "0.005")):
                sys.exit(f"stopped at D {last:g}")


def moved(folder, *Ds):
    bin, dh = os.path.expanduser(KW["bin"]), float(KW.get("dh", "0.001"))
    for D in Ds:
        source = dict(walked_states(os.path.join(folder, "sol")))[float(D)]
        for grid, start, sign in (("G2", "up", 1), ("G3", "down", -1)):
            if KW.get("only", grid) != grid:
                continue
            name = f"s7_{float(D):g}_{grid}_{start}"
            if "resume" in KW and os.path.exists(os.path.join(folder, "sol", name + ".txt")):
                continue
            P = solve(bin, source, os.path.join(folder, "sol", name + ".txt"), os.path.join(folder, "logs", name + ".log"), f"dh={sign * dh}", "it=30",
                      *GRIDS[grid].split(), cpu=20000)
            print(name, "not solved" if P is None else f"period {P:.12f}", flush=True)


def read(name):
    with open(os.path.join(HERE, name)) as f:
        return list(csv.DictReader(f))


def write(name, fields, rows):
    with open(os.path.join(HERE, name), "w", newline="") as f:
        w = csv.DictWriter(f, fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read_log(path):
    """one converged solve from its log s7_<D>_<grid>_<start>.log, else None"""
    with open(path) as f:
        t = f.read()
    end = re.search(r"^SOLVED D \S+ period (\S+) \S+ (\d+) s", t, re.M)
    name = re.match(r"s7_([\d.]+)_(G\d|W)_(\w+)\.log$", os.path.basename(path))
    if not end or not name:
        return None
    first = t.split("\n")[0]
    its = re.findall(r"(?:-> |same matrix: residual )(\S+) .*?next (\S+)", t)
    row = {k: re.search(rf"\b{k}: (\d+)", first)[1] for k in ("n0", "nn", "nf", "k")}
    started = re.search(r"start period (\S+)", first)
    row.update(D=name[1], grid=name[2], start=name[3], start_period=format(float(started[1]), ".9f"),
               pieces=re.search(r"pieces (\d+)", first)[1], period=str(round(Decimal(end[1]), 14)), residual=its[-1][0],
               last_step=its[-1][1], seconds=end[2])
    return row


def accept(q, factor=1.0):
    """the row of flow_seven.csv for the solves q at one D, or None without two grids and starts moved to both sides"""
    fine = [r for r in q if r["grid"] not in WALKS]
    if len({(r["nn"], r["nf"]) for r in fine}) < 2:
        return None
    top = max(fine, key=lambda r: (int(r["nn"]), int(r["pieces"]), r["start"]))
    P = Decimal(top["period"])
    moved = [float(r["start_period"]) - float(P) for r in fine if abs(float(r["start_period"]) - float(P)) >= MOVED]
    if not (any(x > 0 for x in moved) and any(x < 0 for x in moved)):
        return None
    D = float(top["D"])
    p = [Decimal(r["period"]) for r in fine]
    walked = [Decimal(r["period"]) for r in q if r["grid"] in WALKS]
    six = {float(r["D"]): Decimal(r["period"]) for r in read("flow_period.csv") if r["solution"] == "6"}.get(D)
    want = factor * period_step.rule(D)
    return dict(zip(ACCEPTED, (top["D"], top["period"], f"{max(p) - min(p):.1e}", len(fine), " ".join(f"{x:+.0e}" for x in sorted(moved)),
                               f"{walked[-1] - P:.1e}" if walked else "", six or "", f"{P - six:.9f}" if six else "",
                               f"{want:.6f}", f"{want / float(P - six) - 1:+.5f}" if six else "")))


def third(points):
    """the third divided difference over four (x, y)"""
    x, v = [p[0] for p in points], [p[1] for p in points]
    for k in range(1, 4):
        v = [(v[i + 1] - v[i]) / (x[i + k] - x[i]) for i in range(len(v) - 1)]
    return v[0]


def table(folder):
    rows = [r for r in map(read_log, sorted(glob.glob(os.path.join(folder, "logs", "*.log")))) if r]
    rows.sort(key=lambda r: (float(r["D"]), r["grid"], r["start"]))
    best = []
    for D in sorted({r["D"] for r in rows}, key=float):
        row = accept([r for r in rows if r["D"] == D])
        best += [row] if row else []
    for r in best:
        print(" ".join(f"{k}={r[k]}" for k in ACCEPTED))
    print(len(rows), "solves,", len(best), "accepted")
    walk = {(float(r["D"]), r["grid"]): r["period"] for r in rows if r["grid"] in WALKS}
    for D in sorted({d for d, g in walk if all((d, w) in walk for w in WALKS)}, reverse=True):
        print(f"D {D:g}: walk on G1 minus on W {float(walk[D, 'G1']) - float(walk[D, 'W']):+.1e}")
    smooth = sorted((D, float(P)) for (D, g), P in walk.items() if g == "W" and D <= 4.95)
    thirds = [third(smooth[i:i + 4]) for i in range(len(smooth) - 3)]
    if thirds:
        print(f"walk on W, D {smooth[0][0]:g} to {smooth[-1][0]:g}: third divided differences of the period {min(thirds):.3f} to {max(thirds):.3f}")
    if "write" in KW:
        write("flow_seven_solves.csv", SOLVES, rows)
        write("flow_seven.csv", ACCEPTED, best)


def check():
    solves, rows, drifts = read("flow_seven_solves.csv"), read("flow_seven.csv"), read("flow_seven_drift.csv")
    first = rows[0]["D"]
    if MUT == "grid":
        solves = [r for r in solves if not (r["D"] == first and r["grid"] == "G3")]
    if MUT == "side":
        solves = [r for r in solves if not (r["D"] == first and r["start"] == "down")]
    if MUT == "period":
        rows[0]["period"] = str(Decimal(rows[0]["period"]) + Decimal("1e-8"))
    if MUT == "drift":
        drifts[0]["check"] = f"{0.99 * float(drifts[0]['check']):.4e}"
    ok = True
    for r in rows:
        again = accept([s for s in solves if s["D"] == r["D"]], 1.05 if MUT == "rule" else 1.0)
        bad = ["not accepted by its solves"] if again is None else [k for k in ACCEPTED if str(again[k]) != r[k]]
        miss = again and again["miss"]
        bad += ["step further than 1.2 % from the rule"] if miss and abs(float(miss)) > 0.012 else []
        print(f"D {r['D']}: {r['period']} +- {r['error']}" + (f", step {r['step']} rule {r['rule']}" if r["step"] else "")
              + ("  FAIL: " + ", ".join(bad) if bad else ""))
        ok &= not bad
    for r in drifts:
        agree = abs(float(r["drift"]) - float(r["check"])) <= 1e-3 * float(r["drift"])
        print(f"D {r['D']} {r['state']}: drift {r['drift']}, Newton step {r['check']}" + ("" if agree else "  FAIL"))
        ok &= agree
    return ok


def plot():
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    import data_graphs as G
    import solution_colors
    col = solution_colors.ramp([1, 2, 3, 4, 5]) | {6: G.SERIES[4], 7: G.SERIES[6]}
    rows = [r for r in read("flow_seven.csv") if r["step"]]
    Ds = [4 + k * 0.02 for k in range(266)]
    svg = G.Svg(960)
    y = G.caption(svg, 16, 26, "Step of the period from solution 6 to solution 7",
                  "Dots: solved, two grids and moved starts. Rings: forecast, not solved. Line: the step rule, no fitted number.")
    top, hh = y + 20, 330
    X, Y = G.axes(svg, 86, top, 840, hh, (3.8, 9.5), (0, 4), "dimension D", "step of the period", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    pts = " ".join(f"{X(D):.1f},{Y(period_step.rule(D)):.1f}" for D in Ds)
    svg.add(f'<polyline points="{pts}" fill="none" stroke="{G.INK}" stroke-width="1.5"/>')
    for D in (4, 4.5):
        if not any(float(r["D"]) == D for r in rows):
            svg.add(f'<circle cx="{X(D):.1f}" cy="{Y(period_step.rule(D)):.1f}" r="7" fill="none" stroke="{col[7]}" stroke-width="2.5">'
                    f'<title>D {D:g}: rule {period_step.rule(D):.3f}, not solved</title></circle>')
    for r in rows:
        svg.add(f'<circle cx="{X(float(r["D"])):.1f}" cy="{Y(float(r["step"])):.1f}" r="7" fill="{col[7]}" stroke="{G.SURFACE}" stroke-width="2">'
                f'<title>D {r["D"]}: step {r["step"]}, rule {r["rule"]}</title></circle>')
    low = top + hh + 88
    svg.text(86, low - 14, "How far the rule is from the solved step, in percent. Shaded: the 1.2 % set in advance.", size=12, fill=G.INK)
    X, Y = G.axes(svg, 86, low, 840, 190, (3.8, 9.5), (-1.5, 1.5), "dimension D", "rule minus solved (%)", xfmt=lambda v: f"{v:g}",
                  yfmt=lambda v: f"{v:+g}" if v else "0")
    svg.add(f'<rect x="{X(3.8):.1f}" y="{Y(1.2):.1f}" width="840" height="{Y(-1.2) - Y(1.2):.1f}" fill="{col[7]}" fill-opacity="0.12"/>')
    for r in rows:
        m = 100 * float(r["miss"])
        svg.add(f'<circle cx="{X(float(r["D"])):.1f}" cy="{Y(m):.1f}" r="7" fill="{col[7]}" stroke="{G.SURFACE}" stroke-width="2"/>')
        svg.text(X(float(r["D"])), Y(m) - 12, f"{m:+.2f}", size=11, fill=G.INK, anchor="middle")
    h = G.footnote(svg, ["solver/newmath/flow_seven.csv"], None, ["numerical evidence"], low + 190 + 44, "https://github.com/nmoinvaz/choptuik-large-d")
    new, out = svg.finish(h), os.path.join(HERE, "flow_seven.svg")
    if "check" in KW:
        same = os.path.exists(out) and open(out).read() == new
        print("flow_seven.svg", "matches the table" if same else "DIFFERS")
        return same
    with open(out, "w") as f:
        f.write(new)


def kappa(bin, state):
    """half the period and int (1 - q^2) ds over it on the light cone, as flow_period.py takes it"""
    with open(state) as f:
        h = float(f.read(400).split("\n")[2].split()[0])
    said = subprocess.run([bin, "track", state], capture_output=True, text=True, check=True).stdout
    t = [[float(v) for v in r.split()] for r in said.split("\n") if r]
    s, g = [r[0] for r in t] + [h], [1 - r[3] for r in t] + [1 - t[0][3]]
    return h, sum((g[i] + g[i + 1]) / 2 * (s[i + 1] - s[i]) for i in range(len(t)))


def modes(folder, *Ds):
    rows = []
    for D in Ds:
        for grid in ("G2", "G3"):
            name = os.path.join(folder, f"s7_{float(D):g}_{grid}")
            h, k = kappa(os.path.expanduser(KW["bin"]), name + ".txt")
            with open(name + ".out") as f:
                L = [m.groups() for m in map(LINE.match, f) if m]
            for rank, (rate, phase, res, change) in enumerate((v for v in L if float(v[0]) > -0.05), 1):
                rows.append(dict(zip(MODES, (f"{float(D):g}", grid, f"{h:.12f}", f"{k:.6f}", rank, f"{float(rate):.9f}", f"{float(phase):.6f}", res, change))))
    if "write" in KW:
        write("flow_seven_modes.csv", MODES, rows)
    return count(rows)


def count(rows=None):
    rows = rows or read("flow_seven_modes.csv")
    ok = True
    for D in sorted({r["D"] for r in rows}, key=float):
        got, pairs, bad = [], [], []
        for grid in ("G2", "G3"):
            q = [r for r in rows if r["D"] == D and r["grid"] == grid]
            L = [(float(r["rate"]), float(r["phase"]), float(r["residual"]), float(r["change"])) for r in q]
            if MUT == "mode" and grid == "G3":
                L.pop(3)
            R = real(L)
            h, k = float(q[0]["half_period"]), float(q[0]["kappa"]) * (1.001 if MUT == "cone" else 1)
            if MUT == "grid" and grid == "G3":
                R[3] += 1e-5
            if len(R) != 14:
                bad.append(f"{grid} has {len(R) - 1} above the cone's, not 13")
            if abs(R[-1] * h - k) >= 2e-4:
                bad.append(f"{grid}: the smallest rate times h is {R[-1] * h:.6f}, the cone's kappa {k:.6f}")
            got.append(R)
            pairs.append([(v, abs(p)) for v, p, a, b in L if 1e-6 < abs(p) < math.pi - 1e-5 and v > 0.05 and max(a, b) < SETTLED])
        d = max((abs(a - b) for a, b in zip(*got)), default=9)
        if d >= 1e-6:
            bad.append(f"the grids differ by {d:.1e}")
        if any(abs(a[0] - b[0]) + abs(a[1] - b[1]) <= 0.01 for a in pairs[0] for b in pairs[1]):
            bad.append("the grids share a complex rate")
        print(f"D {D}: {len(got[0]) - 1} and {len(got[1]) - 1} modes above the cone's rate, largest difference {d:.1e}" + ("  FAIL: " + "; ".join(bad) if bad else ""))
        ok &= not bad
    return ok


def drift(*states):
    rows, ok = [], True
    for state in states:
        extra = ["mutate=drift"] if MUT == "drift" else []
        said = subprocess.run([os.path.expanduser(KW["bin"]), "drift", state, *extra], capture_output=True, text=True, check=True).stdout
        m = re.search(r"^drift D (\S+) period (\S+) residual (\S+) drift (\S+) check (\S+)", said, re.M)
        rows.append(dict(zip(DRIFT, (m[1], os.path.basename(state)[:-4], f"{float(m[2]):.12f}", m[3], m[4], m[5]))))
        agree = abs(float(m[4]) - float(m[5])) <= 1e-3 * float(m[4])
        print(m[0] + ("" if agree else "  FAIL"), flush=True)
        ok &= agree
    if "write" in KW:
        write("flow_seven_drift.csv", DRIFT, rows)
    return ok


if __name__ == "__main__":
    commands = {"known": lambda: known(*ARGS[1:3]), "build": lambda: build(ARGS[1]), "start": lambda: start(*ARGS[1:5]), "walk": lambda: walk(ARGS[1]), "stall": lambda: stall(*ARGS[1:3]), "moved": lambda: moved(*ARGS[1:]),
                "table": lambda: table(ARGS[1]), "check": check, "plot": plot, "modes": lambda: modes(*ARGS[1:]), "count": count, "drift": lambda: drift(*ARGS[1:])}
    sys.exit(1 if commands[ARGS[0]]() is False else 0)
