#!/usr/bin/env python3
"""Runs of center_climb.py side by side, and what they say about the loose numbers (notes/CENTER_CLIMB_RUNS.md, #1326).

Each run gets its own copy of solver/newmath under DIR/NAME (and of the Python files of solver/proof and hp that it imports), with the stored `free`, `valley`, `planted`, `climb` and `measure` rows taken out, so a row found afterwards is from that run.

Run from the repository's root as `python3 solver/newmath/center_climb_runs.py CMD`. One thread for each process, float64. Needs numpy,
scipy, mpmath and python-flint (requirements.txt).

  run DIR [NAME ...] [--procs=9]   the runs of RUNS, or those named, at the lowest priority; DIR/NAME/log.txt and exit.txt
  collect DIR                      write center_climb_runs.csv: the rows of all runs and the marks of the solved courses (part `solved`)
  loose                            for each case with both searches: what the measure leaves at the solved course, along the straight line between the two places, and the directions
                                   of the Jacobian that hold the difference; rows of part `loose` in center_climb_runs.csv
  table                            the tables, from center_climb_runs.csv
  check [--mutate=start|drop]      center_climb_runs.csv holds every run of RUNS, and the start without options is bit for bit that of cf3eda0e6. start: a half period 3 % too long in the
                                   default. drop: one run taken out of the table"""
import concurrent.futures
import csv
import math
import os
import shutil
import subprocess
import sys

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
OUT = os.path.join(HERE, "center_climb_runs.csv")
HEAD = "run", "part", "D", "solution", "case", "name", "value"
BASE = "cf3eda0e6"


def runs():
    """name: (command, D, solution, options)"""
    out = {}
    for d in (0.12, 0.15, 0.25, 0.3):
        out[f"a-free-4-4-delta{d:g}"] = "free", 4.0, 4, {"delta": d}
    for c in ("free", "valley"):
        out[f"b-{c}-4-6-M5"] = c, 4.0, 6, {"M": 5}
    for D, k in ((5.0, 5), (5.0, 6), (4.5, 5), (3.5, 4)):
        for c in ("free", "valley"):
            out[f"{'c' if D == 5 else 'd'}-{c}-{D:g}-{k}"] = c, D, k, {}
    for k in (4, 5, 6):
        for c in ("free", "valley"):
            out[f"m3-{c}-4-{k}"] = c, 4.0, k, {}
        for name, o in (("long", {"long": 1.03}), ("short", {"long": 0.97}), ("steep", {"climb": 1.2})):
            out[f"e-{name}-4-{k}"] = "free", 4.0, k, o
    return out


def case(cmd, o):
    """the name center_climb.py gives its rows"""
    if cmd == "valley":
        return f"from the solved course, M {o.get('M', 3)}"
    wrong = "".join(f", {a} x {o[b]:g}" for a, b in (("h", "long"), ("climb", "climb")) if b in o)
    return f"from the fall, delta {o.get('delta', 0.2):g}, M {o.get('M', 3)}{wrong}"


def argv(cmd, D, k, o):
    return [cmd, f"{D:g},{k}"] + [f"--{a}={b:g}" for a, b in o.items()]


def read(path):
    return list(csv.DictReader(open(path, newline="", encoding="utf-8"))) if os.path.exists(path) else []


def write(path, head, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, head, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def one(directory, name, spec):
    d = os.path.join(directory, name)
    if os.path.exists(d):
        raise SystemExit(f"{d} exists, take a fresh folder")
    shutil.copytree(HERE, os.path.join(d, "solver", "newmath"), ignore=shutil.ignore_patterns("__pycache__", "*.svg"))
    for sub in ("hp", os.path.join("solver", "proof")):
        os.makedirs(os.path.join(d, sub), exist_ok=True)
        for f in os.listdir(os.path.join(ROOT, sub)):
            if f.endswith(".py"):
                shutil.copy(os.path.join(ROOT, sub, f), os.path.join(d, sub, f))
    stored = os.path.join(d, "solver", "newmath", "center_climb.csv")
    old = read(stored)
    write(stored, list(old[0]), [r for r in old if r["part"] == "fall"])
    low = {"creationflags": subprocess.IDLE_PRIORITY_CLASS} if os.name == "nt" else {"preexec_fn": lambda: os.nice(10)}
    command = [sys.executable, "-B", "-u", os.path.join("solver", "newmath", "center_climb.py"), *argv(*spec)]
    with open(os.path.join(d, "log.txt"), "w", encoding="utf-8", newline="\n") as log:
        log.write("center_climb.py " + " ".join(argv(*spec)) + "\n")
        log.flush()
        code = subprocess.run(command, cwd=d, stdout=log, stderr=subprocess.STDOUT, env=dict(os.environ, PYTHONIOENCODING="utf-8"), **low).returncode
    open(os.path.join(d, "exit.txt"), "w", newline="\n").write(f"{code}\n")
    print(f"{name}: exit {code}", flush=True)
    return code


def run():
    directory, names = os.path.abspath(ARGS[1]), ARGS[2:] or list(runs())
    with concurrent.futures.ThreadPoolExecutor(int(KW.get("procs", 9))) as pool:
        codes = list(pool.map(lambda n: one(directory, n, runs()[n]), names))
    print(f"all done: {len(codes)} runs, {sum(c != 0 for c in codes)} with an exit code other than 0")
    return int(any(codes))


def program():
    """center_climb as a module"""
    keep, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, HERE)
    import center_climb
    sys.argv = keep
    return center_climb


def collect():
    cc, out, seen = program(), [], set()
    for name, (cmd, D, k, o) in runs().items():
        dirs = [os.path.join(os.path.abspath(a), name) for a in ARGS[1:]]
        d = next((v for v in reversed(dirs) if os.path.exists(os.path.join(v, "exit.txt"))), None)
        if d is None:
            print(f"{name}: not run")
            continue
        new = [r for r in read(os.path.join(d, "solver", "newmath", "center_climb.csv")) if (r["part"], r["D"], r["solution"], r["case"]) == (cmd, f"{D:g}", str(k), case(cmd, o))]
        log = open(os.path.join(d, "log.txt"), encoding="utf-8").read().splitlines()
        turns = [v.split(":", 1) for v in log if v.startswith("  ") and v.split(":")[0].strip().isdigit()]
        ends = [i for i, v in enumerate(log) if v.startswith("  end:")]
        last = [v for v in log[ends[-2] if len(ends) > 1 else 0:ends[-1]] if v.startswith("  ") and v.split(":")[0].strip().isdigit()] if ends else []
        before = last[-1].split()[2].rstrip(";") if last else "nan"
        new += [{"case": case(cmd, o), "name": a, "value": b} for a, b in (("exit", open(os.path.join(d, "exit.txt")).read().strip()), ("turns", str(len(turns))),
                                                                          ("turns of the last stage", str(len(last))), ("left before the last turn", before))]
        if turns:
            t = turns[0][1].strip()
            new += [{"case": case(cmd, o), "name": "left at the start", "value": t.split()[1].rstrip(";")}, {"case": case(cmd, o), "name": "h at the start", "value": t.split("; h ")[1].split(",")[0]},
                    {"case": case(cmd, o), "name": "L at the start", "value": t.split()[-1]}]
        out += [dict(run=name, part=cmd, D=f"{D:g}", solution=k, case=r["case"], name=r["name"], value=r["value"]) for r in new]
        seen.add((D, k))
    for D, k in sorted(seen):
        m = cc.solved(D, k)[0]
        m["v"] = cc.PLACE[D, k]
        out += [dict(run="", part="solved", D=f"{D:g}", solution=k, case="solved", name=a, value=f"{b:.5g}") for a, b in m.items() if not math.isnan(b)]
    out += [r for r in read(OUT) if r["part"] == "loose"]
    write(OUT, HEAD, out)
    print(f"{OUT}: {len(out)} rows")
    return 0


def values(run):
    return {r["name"]: r["value"] for r in read(OUT) if r["run"] == run}


def pairs():
    """(tag, D, solution, M, the run from the fall, the run from the solved course)"""
    R = runs()
    return [(v[4:] if v.startswith("m3-") else v[2:], R[v][1], R[v][2], R[v][3].get("M", 3), v.replace("valley", "free"), v) for v in R if R[v][0] == "valley"]


def one_loose(spec):
    import numpy as np
    cc = program()
    tag, D, k, M, free, valley = spec
    tag = tag.replace("valley-", "")
    out = []

    def say(name, value):
        out.append(dict(run=f"loose-{tag}", part="loose", D=f"{D:g}", solution=k, case=f"M {M}", name=name, value=value))
        print(f"{tag}: {name} = {value}", flush=True)

    _, c = cc.solved(D, k)
    at = cc.left(D, np.r_[c.h, cc.PLACE[D, k], 0.15], cc.CURVE, cc.POWERS, rate=lambda D, p, x: c(np.asarray(x, float)))
    say("left at the solved course", f"{np.linalg.norm(at[0]):.5f}")
    P = []
    for v in (free, valley):
        m = values(v)
        P.append(np.array([float(m[f"number {i}"]) for i in range(5 + 2 * M)]))
    pf, pv = P
    for s in (0.0, 0.25, 0.5, 0.75, 1.0):
        r, _, course, _ = cc.left(D, pv + s * (pf - pv), cc.CURVE, cc.POWERS)
        m = course.marks()
        say(f"line {s:g} left", f"{np.linalg.norm(r):.5f}")
        say(f"line {s:g} L", f"{m['L']:.4f}")
    for where, p in (("valley", pv), ("free", pf)):
        unit = cc.units(D, p)
        r, _, course, t = cc.left(D, p, cc.CURVE, cc.POWERS)
        J = []
        for j in range(len(p)):
            q = p.copy()
            q[j] += 0.03 * unit[j]
            J.append((cc.left(D, q, cc.CURVE, cc.POWERS, None, None if j == 0 else t)[0] - r) / 0.03)
        _, s, V = np.linalg.svd(np.array(J).T, full_matrices=False)
        d = V @ ((pf - pv) / unit)
        base = course.marks()
        say(f"at {where}: difference, units", f"{np.linalg.norm(d):.3f}")
        for i in range(len(s)):
            say(f"at {where}: singular value {i}", f"{s[i]:.3g}")
            say(f"at {where}: difference along {i}", f"{d[i]:.3f}")
        # a step along a direction, signed so that L grows
        for i in range(len(s) - 3, len(s)):
            m = cc.Course(D, p + 0.1 * V[i] * unit, field=False).marks()
            sign = 1 if m["L"] >= base["L"] else -1
            for a in ("h", "v", "L", "least", "F -1", "F -0.5"):
                say(f"at {where}: direction {i}, change of {a} per unit", f"{10 * sign * (m[a] - base[a]):.4f}")
            for j, v in enumerate(V[i]):
                say(f"at {where}: direction {i}, part of number {j}", f"{sign * v:.3f}")
    return out


def loose():
    have = {r["run"] for r in read(OUT)}
    todo = [p for p in pairs() if p[4] in have and p[5] in have]
    with concurrent.futures.ProcessPoolExecutor(int(KW.get("procs", 7))) as pool:
        new = [r for out in pool.map(one_loose, todo) for r in out]
    write(OUT, HEAD, [r for r in read(OUT) if r["part"] != "loose"] + new)
    return 0


NAMES = "h", "v", "least", "F -1", "F -0.5", "L", "slope of arcoth F"


def capped(m):
    """the last stage used all its 12 turns"""
    return m["turns of the last stage"] == "12"


def table():
    R = runs()
    solved = {(r["D"], r["solution"], r["name"]): float(r["value"]) for r in read(OUT) if r["part"] == "solved"}
    print("Against the solved course (v: difference, else in %)\n\n| run | D, k | " + " | ".join(NAMES) + " | left | turns |")
    print("|" + "---|" * (len(NAMES) + 4))
    done = set()
    for name, (cmd, D, k, o) in R.items():
        m, key = values(name), (f"{D:g}", str(k))
        if key not in done:
            done.add(key)
            print(f"| solved | {D:g}, {k} | " + " | ".join(f"{solved[*key, a]:.3f}" for a in NAMES) + " | | |")
        if "h" in m:
            print(f"| {name} | {D:g}, {k} | " + " | ".join(f"{float(m[a]) - solved[*key, a]:+.3f}" if a == "v" else f"{100 * (float(m[a]) / solved[*key, a] - 1):+.1f} %" for a in NAMES)
                  + f" | {m['left']} | {m['turns']}{', at the cap' if capped(m) else ''} |")
        else:
            print(f"| {name} | {D:g}, {k} | no result, exit {m.get('exit', 'none')} |")
    print("\nWrong starts against the search from the unchanged start\n\n| run | start's h | start's L | " + " | ".join(NAMES) + " | left |")
    print("|" + "---|" * (len(NAMES) + 4))
    for name, (cmd, D, k, o) in R.items():
        if name.startswith("e-"):
            m, b = values(name), values(f"m3-free-4-{k}")
            if "h" in m and "h" in b:
                print(f"| {name} | {float(m['h at the start']):.4f} | {float(m['L at the start']):.3f} | " + " | ".join(
                    f"{float(m[a]) - float(b[a]):+.3f}" if a == "v" else f"{100 * (float(m[a]) / float(b[a]) - 1):+.1f} %" for a in NAMES) + f" | {m['left']} |")
    for name, (cmd, D, k, o) in R.items():
        m = values(name)
        if "h" in m:
            print(f"{name}: singular values " + " ".join(m[f"singular value {i}"] for i in range(5 + 2 * o.get("M", 3))))
    return 0


def check():
    import numpy as np
    cc = program()
    mut = KW.get("mutate")
    source = subprocess.run(["git", "-C", ROOT, "show", f"{BASE}:solver/newmath/center_climb.py"], capture_output=True, check=True).stdout.decode("utf-8")
    old = {"__file__": os.path.join(HERE, "center_climb.py"), "__name__": "old"}
    keep, sys.argv = sys.argv, sys.argv[:1]
    exec(compile(source, "old", "exec"), old)
    sys.argv = keep
    ok = True
    for D, k in ((4.0, 4), (4.0, 5), (4.0, 6), (5.0, 5), (3.5, 4)):
        same = np.array_equal(old["start"](D, k, 3, 0.2), cc.start(D, k, 3, 0.2, long=1.03 if mut == "start" else 1.0))
        ok &= same
        print(f"D {D:g}, solution {k}: the start without options is {'' if same else 'not '}that of {BASE}")
    have = {r["run"] for r in read(OUT) if r["name"] == "h" and r["part"] != "solved"}
    if mut == "drop":
        have.discard(next(iter(runs())))
    missing = [v for v in runs() if v not in have]
    ok &= not missing
    print(f"{len(runs()) - len(missing)} of {len(runs())} runs in the table" + (f", missing {' '.join(missing)}" if missing else ""))
    print("pass" if ok else "FAIL")
    return int(not ok)


if __name__ == "__main__":
    named = {"run": run, "collect": collect, "loose": loose, "table": table, "check": check}
    sys.exit(named[ARGS[0]]() if ARGS and ARGS[0] in named else __doc__)
