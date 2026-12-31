"""Black holes of solver/matter/axi_collapse read from the redshift gam instead of 2 m / r (#1335).

A surface r = R(y) on a cone u = const has the cone's generator d/dr as its outgoing null normal, and its area
element does not depend on R', so its outgoing expansion is n exp(-gam) / R > 0: no apparent horizon lies on a cone.
A horizon is approached as gam -> infinity at a finite u.

The rule.  gam(u) is the largest gam on the cone, so E = exp(-gam) is its smallest value over the angles.  A run is
made with the compactness stop off and stopped at gam = 16.
  collapse   gam reaches 16 and, on the climb that ends the run, the u taken by each of the last three decades of E
             shrinks by at least half from one decade to the next, so E goes to zero at a finite u
  dispersed  the program's dispersal test fires and gam never reached 16
  undecided  everything else; it is no side of a bisection

    python3 axi_horizon.py check [--mutate=area|slow|first]                identity and planted histories
    python3 axi_horizon.py known BIN STORED.csv WORK OUT.csv [--procs P] [--mutate=gam3|low|first]
    python3 axi_horizon.py ends BISECT.csv BIN WORK OUT.csv [--procs P] [--only NAME...] [-- run options]
    python3 axi_horizon.py table OUT.csv [--mutate=low]                    decisions again from a stored table
    python3 axi_horizon.py run BIN WORK OUT.csv P... [--procs P] -- run options of axi_collapse
    python3 axi_horizon.py bisect BIN WORK OUT.csv LO HI [--rounds N] [--points K] [--procs P] -- run options

ends takes, from each bisection in BISECT.csv (column run; or several files of axi_bisect.py joined by commas, each
one bisection), the run called a black hole that is closest to the threshold, and runs it again.

A climb can be given up: gam has risen to 15 and fallen back to 6 before the run went on.  The decades are therefore
read between the last upward crossings of the levels.  The first crossings, which the rule first used, leave 7 of the
93 round runs undecided (--mutate=first).

known runs every amplitude of a stored bisection of axi_bisect.py, or those after --only, and asks for the same side.
WORK keeps one history per run and is reused.  --mutate=gam3 reads gam divided by 3, --mutate=first reads first
crossings, --mutate=low reads gam = 1 as collapse, --mutate=area gives the angles a factor that changes the area
element, --mutate=slow accepts decades that do not shrink.  Exits 1 with a FAIL line.

The stored tables, from solver/matter:

    known BIN data/axi_round_bisect.csv WORK data/axi_horizon_round.csv
    ends data/axi_growth_bisect.csv BIN WORK data/axi_horizon_ends.csv -- --maxsteps 150000
        (the limit binds only for oblate_n2.0_per60_nl9, which stalls)
    ends data/axi_bisect_eps0.1_per40.csv,data/axi_bisect_eps0.5_per40.csv,data/axi_bisect_eps0.75_per40.csv BIN WORK
         data/axi_horizon_ends_D4.csv -- --maxsteps 400000
    known BIN data/axi_bisect_eps0.01_D3.9_per60.csv WORK data/axi_horizon_eps0.01_D3.9.csv --only P...

The last is the test of the frozen rule, stopped after 12 of the 56 amplitudes; P... is the column p of the table.
"""
import csv
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

LEVEL = 16.0
SHRINK = 0.5
# the compactness bound of the stored round bisection
BOUND = 0.85
STOP = ["--bh", "1e9", "--gbh", repr(LEVEL)]
HEAD = ["run", "p", "stored", "two_m_r", "program", "decision", "gam", "gam_y", "u", "t3", "t2", "t1", "t0", "u_h", "grow_r", "grow_y",
        "steps", "options"]


def crossings(history, level, first=False):
    """u of the last upward crossing of level - k ln 10 by gam, k = 3, 2, 1, 0; None where there is none."""
    out = []
    for k in (3, 2, 1, 0):
        want, found, prev = level - k * math.log(10), None, None
        for u, g in history:
            if g >= want and (prev is None or prev[1] < want):
                found = u if prev is None else prev[0] + (u - prev[0]) * (want - prev[1]) / (g - prev[1])
                if first:
                    break
            prev = (u, g)
        out.append(found)
    return out


def decide(program, gam, times, level=LEVEL, shrink=SHRINK):
    """(decision, extrapolated u of E = 0) from the program's verdict, the largest gam and the crossing times."""
    if gam >= level and None not in times:
        d3, d2, d1 = (times[i + 1] - times[i] for i in range(3))
        if d3 > 0 and d2 > 0 and d1 > 0 and d2 <= shrink * d3 and d1 <= shrink * d2:
            r = d1 / d2
            return "collapse", times[3] + d1 * r / (1 - r)
        return "undecided", math.nan
    if program == "dispersed" and gam < level:
        return "dispersed", math.nan
    return "undecided", math.nan


def read_history(path):
    """(u, gam) of each row, and the largest average compactness 2 m / r"""
    with open(path, encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh) if r.get("grow_y")]
    return [(float(r["u"]), float(r["gam"])) for r in rows], max(float(r["comp"]) for r in rows)


def one(binary, work, p, opts, mutate=None):
    """Runs amplitude p unless its history is in work, and decides."""
    name = os.path.join(work, f"p{p}")
    if not os.path.exists(name + ".out"):
        out = subprocess.run([binary, "run", "--p", p, *opts, *STOP, "--history", name + ".csv"], capture_output=True,
                             text=True, check=True).stdout
        with open(name + ".out", "w", encoding="utf-8", newline="\n") as fh:
            fh.write(out)
    with open(name + ".out", encoding="utf-8") as fh:
        d = {line.split()[0]: line.split()[1:] for line in fh if line.strip()}
    history, comp = read_history(name + ".csv")
    level = LEVEL
    if mutate == "gam3":
        history = [(u, g / 3) for u, g in history]
    if mutate == "low":
        level = 1.0
    gam = max(g for _, g in history)
    times = crossings(history, level, first=mutate == "first")
    decision, u_h = decide(d["verdict"][0], gam, times, level)
    if mutate == "low" and gam >= level:
        decision = "collapse"
    row = {"p": p, "two_m_r": "black_hole" if comp >= BOUND else "dispersed", "program": d["verdict"][0], "decision": decision, "gam": f"{gam:.6e}", "gam_y": d["gam"][1],
           "u": d["u"][0], "u_h": f"{u_h:.15e}", "grow_r": d["grow"][1], "grow_y": d["grow"][2], "steps": d["steps"][0],
           "options": " ".join(opts)}
    row.update({f"t{3 - i}": "" if t is None else f"{t:.15e}" for i, t in enumerate(times)})
    return row


def write(path, rows):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, HEAD, lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)


SIDE = {"dispersed": "dispersed", "black_hole": "collapse", "black_hole_nan": "collapse"}


def compare(rows):
    """The rule against 2 m / r of the same run; where the stored table of another build differs, it is printed."""
    bad = [r for r in rows if r["decision"] != SIDE[r["two_m_r"]]]
    for r in bad[:8]:
        print(f"  p = {r['p']}: 2 m / r says {r['two_m_r']}, gam says {r['decision']} (largest gam {r['gam']})")
    for r in rows:
        if r["two_m_r"] != r["stored"]:
            print(f"  p = {r['p']}: 2 m / r of this build says {r['two_m_r']}, the stored table {r['stored']}")
    below = [float(r["p"]) for r in rows if r["decision"] == "dispersed"]
    above = [float(r["p"]) for r in rows if r["decision"] == "collapse"]
    if below and above:
        print(f"gam:    largest dispersed {max(below)!r}, smallest collapse {min(above)!r}")
    stored_below = max(float(r["p"]) for r in rows if r["stored"] == "dispersed")
    stored_above = min(float(r["p"]) for r in rows if r["stored"] != "dispersed")
    print(f"stored: largest dispersed {stored_below!r}, smallest black hole {stored_above!r}")
    if bad:
        print(f"FAIL {len(bad)} of {len(rows)} runs change side")
        return 1
    print(f"all {len(rows)} runs on the side that 2 m / r gives them")
    return 0


def planted():
    """(name, history, expected decision, program verdict)"""
    a = 5.0
    u = [a - 1.0 * math.exp(-0.05 * k) for k in range(1, 600)]
    linear = [(x, -math.log(0.3 * (a - x))) for x in u]
    square = [(x, -math.log(0.3 * (a - x) ** 2)) for x in u]
    grid = [0.01 * k for k in range(1, 3000)]
    never = [(x, x) for x in grid]
    turning = [(x, -math.log((x - 3) ** 2 + 0.02)) for x in grid]
    # a climb to gam = 15 that is given up, then a linear one to the end
    climb = [2.0 - math.exp(-0.05 * k) for k in range(1, 300)]
    given_up = [(x, -math.log(0.3 * (2.0 - x))) for x in climb if -math.log(0.3 * (2.0 - x)) < 15]
    given_up += [(2.0, 6.0)] + [(x, -math.log(0.3 * (a - x))) for x in u if x > 4.5]
    return [("e^-gam linear in u", linear, "collapse", "black_hole_gam"),
            ("e^-gam square in u", square, "collapse", "black_hole_gam"),
            ("e^-gam exponential, never zero", never, "undecided", "black_hole_gam"),
            ("e^-gam turns back", turning, "dispersed", "dispersed"),
            ("a climb given up, then e^-gam linear in u", given_up, "collapse", "black_hole_gam")]


def area_identity(mutate):
    """The outgoing expansion of r = R(y) on a cone, from the metric."""
    import sympy as sp

    u, r, y = sp.symbols("u r y")
    n = sp.Symbol("n", positive=True)
    gam, f, b, bb = (sp.Function(x)(u, r, y) for x in ("gam", "f", "b", "B"))
    R = sp.Function("R")(y)
    S = 1 - y ** 2
    ang = r ** 2 * sp.exp(2 * ((n if mutate == "area" else n - 1)) * S * f) / S
    circle = r ** 2 * sp.exp(-2 * S * f) * S
    g = sp.zeros(3)
    g[0, 1] = g[1, 0] = -sp.exp(gam)
    g[0, 0] = -2 * sp.exp(gam) * bb + ang * (S * b) ** 2
    g[0, 2] = g[2, 0] = ang * S * b
    g[2, 2] = ang
    jac = sp.Matrix([0, R.diff(y), 1])
    q_yy = (jac.T * g * jac)[0]
    # the area element is q_yy times one factor of the circle metric for each of the n - 1 sphere directions
    q_r = sp.log(g[2, 2]) / 2 + (n - 1) * sp.log(circle) / 2
    theta = sp.simplify(sp.expand_log(q_r, force=True).diff(r))
    inverse = g.inv()
    k = [-inverse[a, 0] for a in range(3)]
    fails = []
    if sp.simplify(q_yy - g[2, 2]) != 0:
        fails.append("R' enters the induced metric")
    if sp.simplify(inverse[0, 0]) != 0 or sp.simplify(k[1] - sp.exp(-gam)) != 0 or sp.simplify(k[2]) != 0:
        fails.append("-grad u is not exp(-gam) d/dr")
    if sp.simplify(theta - n / r) != 0:
        fails.append(f"d ln(area) / dr is {theta}, not n / r")
    return fails


def check(mutate):
    bad = area_identity(mutate)
    for f in bad:
        print(f"FAIL identity: {f}")
    if not bad:
        print("identity: the outgoing expansion of every r = R(y) on a cone is n exp(-gam) / R")
    for name, history, want, program in planted():
        gam = max(g for _, g in history)
        times = crossings(history, LEVEL, first=mutate == "first")
        got = decide(program, gam, times, shrink=2.0 if mutate == "slow" else SHRINK)
        line = f"planted {name}: {got[0]}"
        if got[0] != want:
            print(f"FAIL {line}, expected {want}")
            bad.append(name)
        else:
            print(line + (f", u of zero {got[1]:.6f}" if want == "collapse" else ""))
    return 1 if bad else 0


def flag(args, name, default):
    return int(args[args.index(name) + 1]) if name in args else default


def main():
    argv = sys.argv[1:]
    mutate = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), None)
    argv = [a for a in argv if not a.startswith("--mutate=")]
    opts = []
    if "--" in argv:
        cut = argv.index("--")
        argv, opts = argv[:cut], argv[cut + 1:]
    command = argv[0]
    procs = flag(argv, "--procs", 8)
    if command == "check":
        return check(mutate)
    if command == "table":
        with open(argv[1], encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        for r in rows:
            times = [float(r[f"t{3 - i}"]) if r[f"t{3 - i}"] else None for i in range(4)]
            decision = decide(r["program"], float(r["gam"]), times)[0]
            if mutate == "low" and float(r["gam"]) >= 1:
                decision = "collapse"
            if decision != r["decision"]:  # the stored rows carry the last crossings
                print(f"FAIL p = {r['p']}: table has {r['decision']}, the rule gives {decision}")
                return 1
        print(f"{len(rows)} decisions agree with the table")
        return compare(rows) if rows and rows[0]["stored"] and not rows[0]["run"] else 0
    if command == "ends":
        table = []
        for path in argv[1].split(","):
            with open(path, encoding="utf-8") as fh:
                name = os.path.splitext(os.path.basename(path))[0].removeprefix("axi_bisect_")
                table += [{"run": name, **r} for r in csv.DictReader(fh) if r["verdict"].startswith("black")]
        binary, work, out = argv[2], argv[3], argv[4]
        only = argv[argv.index("--only") + 1:] if "--only" in argv else None
        closest = {}
        for r in table:
            if (only is None or r["run"] in only) and (r["run"] not in closest
                                                       or float(r["p"]) < float(closest[r["run"]]["p"])):
                closest[r["run"]] = r

        def job(s):
            folder = os.path.join(work, s["run"])
            os.makedirs(folder, exist_ok=True)
            row = one(binary, folder, s["p"], s["options"].split() + opts, mutate)
            row.update(run=s["run"], stored=s["verdict"])
            print(f"{s['run']}: p = {s['p']} was {s['verdict']}, gam says {row['decision']} (program "
                  f"{row['program']}, largest gam {row['gam']} at r {row['grow_r']}, y {row['grow_y']})", flush=True)
            return row

        with ThreadPoolExecutor(procs) as pool:
            rows = list(pool.map(job, closest.values()))
        write(out, rows)
        return 0
    binary = argv[1]
    if command == "known":
        stored, work, out = argv[2], argv[3], argv[4]
        with open(stored, encoding="utf-8") as fh:
            table = list(csv.DictReader(fh))
        if "--only" in argv:
            table = [s for s in table if s["p"] in argv[argv.index("--only") + 1:]]
        os.makedirs(work, exist_ok=True)
        # a bisection can hold an amplitude twice; one history per amplitude
        unique = {s["p"]: s for s in table}
        with ThreadPoolExecutor(procs) as pool:
            def job(s):
                row = one(binary, work, s["p"], s["options"].split(), mutate)
                row["stored"] = s["verdict"]
                return row
            done = {r["p"]: r for r in pool.map(job, unique.values())}
        rows = [done[s["p"]] for s in table]
        if mutate is None:
            write(out, rows)
        return compare(rows)
    work, out = argv[2], argv[3]
    os.makedirs(work, exist_ok=True)
    rows = []
    with ThreadPoolExecutor(procs) as pool:
        def batch(ps):
            got = list(pool.map(lambda p: one(binary, work, p, opts, mutate), ps))
            rows.extend(got)
            write(out, rows)
            for r in got:
                print(f"  p = {r['p']}: {r['decision']} (program {r['program']}, gam {r['gam']}, r {r['grow_r']}, "
                      f"y {r['grow_y']})", flush=True)
            return got

        if command == "run":
            batch([a for i, a in enumerate(argv[4:], 4) if not a.startswith("--") and argv[i - 1] != "--procs"])
            return 0
        lo, hi = float(argv[4]), float(argv[5])
        rounds, points = flag(argv, "--rounds", 8), flag(argv, "--points", 7)
        a, b = batch([repr(lo), repr(hi)])
        if a["decision"] != "dispersed" or b["decision"] != "collapse":
            print(f"FAIL ends: p = {lo!r} is {a['decision']}, p = {hi!r} is {b['decision']}")
            return 1
        for k in range(rounds):
            ps = sorted({lo + (hi - lo) * i / (points + 1) for i in range(1, points + 1)} - {lo, hi})
            ps = [p for p in ps if lo < p < hi]
            if not ps:
                break
            got = batch([repr(p) for p in ps])
            above = [float(r["p"]) for r in got if r["decision"] == "collapse"]
            new_hi = min(above + [hi])
            new_lo = max([float(r["p"]) for r in got if r["decision"] == "dispersed" and float(r["p"]) < new_hi] + [lo])
            open_runs = sum(r["decision"] == "undecided" for r in got)
            stuck = (new_lo, new_hi) == (lo, hi)
            lo, hi = new_lo, new_hi
            print(f"round {k + 1}: p* in [{lo!r}, {hi!r}], width {(hi - lo) / lo:.2e}, undecided {open_runs}", flush=True)
            if stuck:
                print("stopped: every run inside the bracket is undecided")
                break
    return 0


if __name__ == "__main__":
    sys.exit(main())
