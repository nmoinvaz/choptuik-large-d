#!/usr/bin/env python3
"""Periods of solutions 1 to 5 at low D from a second program, against the stored ones (notes/FLOW_CHECK.md, #1326).

The second program treats a solution as a flow of one function H(X) inside the past light cone, with H -> -H after half a
period h. It is not in this repository: FLOWDIR is its folder and STATES the folder of the solved states that its states.csv
lists. This script uses its equations, grids, start from a state and closing matrix, and solves with plain full Newton steps
(an LU solve with partial pivoting; no ridge, no damping; the grid fixed at the start's). EXE is the built crate solver/newmath/flow_period (double-double, its own Newton's method)
and STARTER is solver/newmath/flow_period.py. One more change to the Python program's
integrator, made from here: the step times the spectral radius of the flow's Jacobian is kept at or below 5 (cap_steps).

Run from the repository's root:
  python3 solver/newmath/flow_check.py solve FLOWDIR STATES OUT K D [VARIANT ...]   the solves of one state, into OUT/*.json
  python3 solver/newmath/flow_check.py run FLOWDIR STATES OUT TABLE [--procs=7]     the queue; TABLE is starts, all or controls
  python3 solver/newmath/flow_check.py dd EXE STARTER FLOWDIR STATES OUT [--procs=7] [--only=4,5]
                                                                                    the queue of the double-double program
  python3 solver/newmath/flow_check.py dd ... --state                                the open states, each from its own stored state
  python3 solver/newmath/flow_check.py walk EXE STARTER FLOWDIR STATES OUT [--procs=8] [--side=up|down]
                                                                                    after `dd`: the open states, by small steps in D
  python3 solver/newmath/flow_check.py table FLOWDIR OUT[,OUT2] TABLE               TABLE's CSV from the JSONs, without solving
  python3 solver/newmath/flow_check.py stopped FOUND                                record the solves that a queue was stopped on
  python3 solver/newmath/flow_check.py bump EXE FOUND OUT [--procs=8] [--only=3,4] [--kinds=bump,times,small]
                                                                                    double-double starts with H changed, from `dd`'s files
  python3 solver/newmath/flow_check.py ddcontrol EXE FROM OUT                       the controls in double-double, from FROM's solutions
  python3 solver/newmath/flow_check.py finer EXE FOUND OUT [--procs=8]              the small differences, once more on a finer grid
  python3 solver/newmath/flow_check.py differ FLOWDIR THIRD OTHER FINER             what else says about each state that differs
  python3 solver/newmath/flow_check.py check [--mutate=shift|drop|stored|keep|same|differ]
                                                                                    the stored tables; a mutation must exit 1
  python3 solver/newmath/flow_check.py summary                                      median and largest difference per solution
  python3 solver/newmath/flow_check.py plot [--check [--mutate=svg]]                flow_check.svg from flow_check.csv

VARIANT is S:N:RTOL:START with S pieces of the half period, N points in each domain, the integrator's relative tolerance, and
START one of kept (the state's h), up (h x 1.001), down (h x 0.999), bump (H plus 1% of its largest value in a Gaussian at
X = 0.5 of width 0.15), times (H x (1 + 1% of that Gaussian)), small (as bump with 0.1%). `bump` centers its Gaussian at
X = 0.3 with width 0.08. --from=J starts from solution J's state at D, --doff=X solves at D + X.

flow_check.csv, written by `table FLOWDIR OUT_FLOAT64,OUT_DOUBLE_DOUBLE all`: one row per state and program, with the three
solves of the period and the verdict.
flow_check_starts.csv, written by `table FLOWDIR F,B starts` after `run FLOWDIR STATES F starts` and `bump EXE DD B`, with DD
the OUT of the `dd` queue: one row per solve, moved starts and single changes of pieces, N and rtol.
flow_check_controls.csv, written by `table FLOWDIR OUT controls` after `run FLOWDIR STATES OUT controls` and `ddcontrol EXE
FROM OUT`, where FROM is the OUT of the `dd` queue: the wrong solution's start and a D off by 0.001, which must be reported as
different.
flow_check_differ.csv, written by `differ FLOWDIR THIRD OTHER FINER` after `table` and `finer EXE FOUND FINER`: one row per state that differs from its stored
value or has none. THIRD is the folder I1326-s5exact-win2 of the second raw-data repository (end values of
solver/inner_conv/log_colloc.py --exact, a third program) and OTHER is solver/newmath/flow_period.csv from origin/main, the
double-double program from other starts. FINER holds one more solve of each double-double state that differs by less than
1e-8 in h: 4 more
pieces than the second grid, 32 points next to the cone, rtol 1e-13 and half the time step (cfl 2.5).
Float64; no np.longdouble. Needs numpy, scipy, python-flint, mpmath, gmpy2, multidouble and sympy.
"""
import csv
import io
import json
import math
import os
import re
import subprocess
import sys
import time
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
MAIN = os.path.join(HERE, "flow_check.csv")
STARTS = os.path.join(HERE, "flow_check_starts.csv")
CONTROLS = os.path.join(HERE, "flow_check_controls.csv")
SVG = os.path.join(HERE, "flow_check.svg")
DIFFER = os.path.join(HERE, "flow_check_differ.csv")
PAPER = "hp/data/solutions_all_D.csv"
PAPER_AT = "9201ea0a5"  # later tables take periods and errors from the flow program, which cannot check itself
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")

PIECE = 0.33  # largest length of a piece in ln T on the first grid
LEAST = 12  # fewest pieces
BASE = (20, 1e-12)  # points per domain and rtol on the first grid
DD_PIECE, DD_LEAST = 0.4, 20  # the double-double program: largest piece and fewest pieces
DD_BASE = (24, 1e-12)  # its points per domain next to the cone and rtol: the program's defaults
DD_FINE = (28, 3e-13, 4)  # points, rtol and extra pieces on the second grid, with 22 points inside and 20 in the other domains
DD_MORE = ["n0=22", "nf=20"]
DD_LEAST_ERR = Decimal("1e-11")  # least error of a double-double h: its time step at cfl 5 is off by a few 1e-12
NEAR = 0.6  # farthest D of a solution that a double-double start is taken from
ANCHOR = {1: 4.0, 2: 4.0, 3: 4.0, 4: 4.0, 5: 7.0}  # where each solution's queue begins, from the stored state
FROM_STATE = 3.8  # from this D up solutions 1 to 4 start from their stored states, which takes the fewest Newton steps
SLOW = 0.03  # a solve whose last two Newton steps are shorter than this fraction is stopped
FINER_BELOW = 1e-8  # differences under this get one more, finer solve: a larger one is a thousand spreads
WALK_PIECES = 20  # pieces of the solutions a walk in D predicts from
WALK_STEP = {("down", 2): 0.1, ("down", 3): 0.08, ("down", 4): 0.08, ("up", 3): 0.1, ("up", 4): 0.25, ("up", 5): 0.25}
WALK_ORDER = [("down", 2), ("up", 3), ("down", 3), ("up", 5), ("down", 4), ("up", 4)]  # which chain gets a free process first
WALK_LEAST = 0.015  # a walk ends where its step would have to be smaller
DD_BAR = 1e-11  # largest final residual of a double-double solve that counts: its two known cases end below 2e-14
FINE = (22, 3e-13, 4)  # points, rtol and extra pieces on the second
STEPS = 14  # most Newton steps
CAP = 5.0  # largest step x spectral radius; --cap=0 leaves the program's adaptive steps alone
COUNTS = {1: 1, 2: 28, 3: 44, 4: 34, 5: 12}  # states from D 3.2 to 8 in the folder's states.csv
AGREE = 1e-6  # largest spread of h over the three solves of a state, relative to h
RESBAR = 5e-9  # largest final residual of a solve that counts: 5 times the floor of the two known cases
MOVE = 1e-3  # relative move of h in the up and down starts
MAINCOLS = ["solution", "D", "program", "M", "h_state", "h_paper", "h_paper_err", "pieces_a", "n_a", "h_a_up", "h_a_down", "res_a_up", "res_a_down",
            "pieces_b", "n_b", "h_b_up", "res_b_up", "start_from", "gain", "seconds", "spread", "counted", "why_not", "h_flow", "h_flow_err", "diff", "differs"]
STARTCOLS = ["program", "solution", "D", "pieces", "n", "rtol", "start", "h_state", "h_start", "h", "h_minus_state", "residual", "gain", "steps", "status", "seconds"]
DIFFERCOLS = ["solution", "D", "h_flow", "h_paper", "diff", "h_paper_err", "differs", "third_harmonics", "flow_minus_third", "paper_minus_third",
              "flow_minus_pieces", "pieces_err",
              "flow_minus_other", "finer_minus_flow", "finer_residual", "flow_off_curve", "paper_off_curve", "curve_change"]
CURVE_POINTS = 8  # the nearest states that a curve goes through
NOCURVE = 6.0  # solution 5 at this D and below is decided elsewhere and is left out of the curves
CONTROLCOLS = ["control", "program", "solution", "D", "from_solution", "D_solved", "pieces", "n", "h_row", "h", "residual", "status", "diff", "reported"]


def states(flowdir):
    with open(os.path.join(flowdir, "states.csv"), newline="") as fh:
        return [(int(k), float(D), int(M), f) for k, D, M, f in csv.reader(fh)]


def paper_rows():
    text = subprocess.run(["git", "-C", ROOT, "show", f"{PAPER_AT}:{PAPER}"], capture_output=True, text=True, encoding="utf-8", check=True).stdout
    return list(csv.DictReader(io.StringIO(text)))


def paper():
    """(solution, D) -> (half period, its error) from the stored solves of the table of all solutions. The flow program's own rows
    and fits are left out: the best solved row of the others, or a preliminary one where none is solved."""
    rows = {}
    for r in paper_rows():
        if r["method"] in ("fit", "flow") or r["D"] == "inf" or r["grade"] not in ("solved", "preliminary"):
            continue
        try:
            err = float(r["error"]) / 2
        except ValueError:  # empty or "open"
            err = math.nan
        rank = (r["grade"] != "solved", r["best"] != "1", math.inf if math.isnan(err) else err)
        key = int(r["solution"]), float(r["D"])
        if key not in rows or rank < rows[key][0]:
            rows[key] = (rank, (Decimal(r["Delta"]) / 2, err))
    return {k: v[1] for k, v in rows.items()}

def grids(h):
    s = max(LEAST, math.ceil(h / PIECE))
    return (s, *BASE), (s + FINE[2], FINE[0], FINE[1])


def grids_dd(h):
    s = max(DD_LEAST, math.ceil(h / DD_PIECE))
    return (s, *DD_BASE), (s + DD_FINE[2], DD_FINE[0], DD_FINE[1])


def grids_of(record):
    return (grids_dd if record.get("program") == "double-double" else grids)(record["h_state"])


def label(v):
    return f"{v[0]}:{v[1]}:{v[2]:g}:{v[3]}"


def name(k, D, source, doff, tag=""):
    return f"s{k}_D{D:g}" + (f"_from{source}" if source != k else "") + (f"_off{doff:g}" if doff else "") + tag + ".json"


def records_of(folders, program="float64"):
    """(solution, D, from, doff) -> the record of one program, its solves merged over the files of the folders (comma separated)."""
    merged = {}
    for out in folders.split(","):
        for f in sorted(os.listdir(out)):
            if f.endswith(".json"):
                r = read(os.path.join(out, f))
                if "h_state" in r and r.get("program", "float64") == program:
                    key = r["solution"], r["D"], r["from"], r["doff"]
                    merged.setdefault(key, {**r, "solves": {}})["solves"].update(r["solves"])
    return merged


def read(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def write(path, text):
    with open(path + ".tmp", "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    os.replace(path + ".tmp", path)


def peak_gb():
    if sys.platform != "win32":
        import resource
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2**30 if sys.platform == "darwin" else 2**20)
    import ctypes
    from ctypes import wintypes

    class Counters(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("faults", wintypes.DWORD)] + [(n, ctypes.c_size_t) for n in
                    ("peak_ws", "ws", "a", "b", "c", "d", "pagefile", "peak_pagefile")]

    c = Counters()
    c.cb = ctypes.sizeof(c)
    handle = ctypes.windll.kernel32.GetCurrentProcess
    handle.restype = wintypes.HANDLE
    get = ctypes.windll.psapi.GetProcessMemoryInfo
    get.argtypes = [wintypes.HANDLE, ctypes.c_void_p, wintypes.DWORD]
    get(handle(), ctypes.byref(c), c.cb)
    return max(c.peak_ws, c.peak_pagefile) / 2**30


# the solve

def cap_steps(flow_class, cap):
    """Keep the integrator's step times the spectral radius of the flow's Jacobian at or below cap. Past that DOP853 runs at the
    edge of its stability region and the tangent matrix over the same steps grows without bound. The program's own integrator is
    called over intervals of length cap / radius, so it cannot take a longer step."""
    import numpy as np
    own = flow_class.evolve

    def evolve(f, h, S, rtol=1e-9, atol=None, steps=None, tangent=False, h0=None):
        if steps is not None:
            return own(f, h, S, rtol, atol, steps, tangent, h0)
        t, y, taken, count = 0.0, h.copy(), [], 0
        while t < S * (1 - 1e-13):
            if count % 20 == 0:
                jacobian = f.rhs(np.c_[y, np.eye(f.M)])[:, 1:]
                if not np.isfinite(jacobian).all():
                    raise RuntimeError("flow")
                radius = abs(np.linalg.eigvals(jacobian)).max()
            length = min(cap / radius, S - t)
            y, part = own(f, y, length, rtol, atol, h0=length)
            taken += part
            t += length
            count += 1
        return y, taken

    flow_class.evolve = evolve


def newton(problem, imat, log):
    """Full Newton steps on the closing conditions of the pieces. Returns the status and the history."""
    import numpy as np
    from scipy.linalg import lu_factor, lu_solve
    pieces = problem.S
    ends = problem.ends()
    miss = problem.residual(ends)
    history = [{"residual": max(float(abs(v).max()) for v in miss), "h": float(problem.h)}]
    for step in range(STEPS):
        off = np.cumsum([0] + [f.M for f in problem.f])
        T = off[-1]
        A, b = np.zeros((T + 1, T + 1)), np.zeros(T + 1)
        for j in range(pieces):
            f, k = problem.f[j], (j + 1) % pieces
            Z = f.evolve(problem.H[j], 0, steps=ends[j][1], tangent=True)
            through = imat(f, problem.f[k])
            A[off[k]:off[k + 1], off[j]:off[j + 1]] += through @ Z[:, 1:]
            A[off[k]:off[k + 1], off[k]:off[k + 1]] -= (1 if k else -1) * np.eye(problem.f[k].M)
            A[off[k]:off[k + 1], T] = through @ f.rhs(Z[:, 0]) / pieces
            b[off[k]:off[k + 1]] = -miss[j]
        flow0 = problem.f[0].rhs(problem.H[0])
        A[T, :off[1]] = flow0 * np.gradient(np.log(problem.f[0].X + .02))
        if not np.isfinite(A).all():
            return "diverged", history
        lu = lu_factor(A, overwrite_a=True)  # LU with partial pivoting, as np.linalg.solve
        x = lu_solve(lu, b)
        last = np.zeros(T + 1)
        last[T] = 1
        gain = float(abs(lu_solve(lu, last, trans=1)).sum())  # largest move of h per unit of residual
        for j in range(pieces):
            problem.H[j] = problem.H[j] + x[off[j]:off[j + 1]]
        problem.h = problem.h + x[T]
        try:
            ends = problem.ends()
            miss = problem.residual(ends)
            residual = max(float(abs(v).max()) for v in miss)
        except RuntimeError:
            residual = math.inf
        before = history[-1].get("dh", math.inf)
        history.append({"residual": residual, "h": float(problem.h), "dh": float(x[T]), "dx": float(abs(x[:T]).max()), "gain": gain})
        log(history)
        if not residual < 1e2 or not problem.h > 0:
            return "diverged", history
        if residual < RESBAR and abs(x[T]) < 1e-9 * problem.h:
            return "converged", history
        # at the floor: the step in h is small and no longer halves
        if residual < RESBAR and abs(before) / 2 < abs(x[T]) < 1e-5 * problem.h:
            return "floor", history
        if step >= 5 and residual > history[-6]["residual"] / 2:
            return "stalled", history
    return "steps", history


def solve(flowdir, statesdir, out, k, D, variants):
    k, D, source, doff = int(k), float(D), int(KW.get("from", k)), float(KW.get("doff", 0))
    os.environ["FLOW_REPO"], os.environ["FLOW_STATES"] = ROOT, statesdir
    sys.path.insert(0, flowdir)
    sys.argv = sys.argv[:1]
    import numpy as np
    import dsf
    import dss
    import st2
    for key in states(flowdir):
        dss.rc.STATES[key[0], key[1]] = key[3]  # read the file that states.csv lists
    dsf.KN = 20
    cap = float(KW.get("cap", CAP))
    if cap:
        cap_steps(dsf.Flow, cap)
    path = os.path.join(out, name(k, D, source, doff, KW.get("tag", "")))
    record = read(path) if os.path.exists(path) else {"solution": k, "D": D, "from": source, "doff": doff, "cap": cap, "solves": {}}
    start = time.time()
    state = st2.FromState((source, D))
    record.update(h_state=float(state.d.h), load_seconds=round(time.time() - start, 1))
    for text in variants:
        if text == "default":
            a, b = grids(record["h_state"])
            todo = [(*a, "up"), (*a, "down"), (*b, "up")]
        else:
            s, n, rtol, kind = text.split(":")
            todo = [(int(s), int(n), float(rtol), kind)]
        for v in todo:
            key = label(v)
            if key in record["solves"] and record["solves"][key]["status"] not in ("running", "error"):
                continue
            s, n, rtol, kind = v
            t0 = time.time()
            h = state.d.h * {"up": 1 + MOVE, "down": 1 - MOVE}.get(kind, 1)

            def fun(when, X):
                H = state(when, X)
                shape = np.exp(-((X - .5) / .15)**2)
                if kind == "bump":
                    return H + .01 * abs(H).max() * shape
                if kind == "small":
                    return H + .001 * abs(H).max() * shape
                return H * (1 + .01 * shape) if kind == "times" else H

            entry = record["solves"][key] = {"pieces": s, "n": n, "rtol": rtol, "start": kind, "h_start": float(h), "status": "running"}

            def log(history):
                entry.update(history=history, steps=len(history) - 1, h=history[-1]["h"], residual=history[-1]["residual"],
                             seconds=round(time.time() - t0, 1), peak_gb=round(peak_gb(), 2))
                write(path, json.dumps(record, indent=1))

            try:
                problem = dsf.Problem(D + doff - 2, fun, state.d.h, s, N=n, rtol=rtol)
                problem.h = h  # H keeps the state's clock times, so up and down move h alone
                entry["points"] = [f.M for f in problem.f]
                status, history = newton(problem, dsf.imat, log)
                log(history)
                entry["status"] = status
            except (RuntimeError, np.linalg.LinAlgError, ValueError, MemoryError) as e:
                entry.update(status="error", error=f"{type(e).__name__}: {e}", seconds=round(time.time() - t0, 1))
            write(path, json.dumps(record, indent=1))
            print(f"s {k} D {D:g} {key}: {entry['status']} h {entry.get('h', math.nan):.12g} residual {entry.get('residual', math.nan):.1e}"
                  f" steps {entry.get('steps')} {entry['seconds']} s peak {entry.get('peak_gb')} GB", flush=True)
    return 0


# the tables

def good(e, program="float64"):
    return e is not None and e["status"] in ("converged", "floor") and e["residual"] <= (DD_BAR if program == "double-double" else RESBAR)


def judge(row):
    """counted, why_not, h_flow, diff and differs from a row's solves; strings as in the CSV."""
    bar = DD_BAR if row["program"] == "double-double" else RESBAR
    triple = [(row[f"h_{t}"], row[f"res_{t}"]) for t in ("a_up", "a_down", "b_up")]
    failed = [t for t, (h, r) in zip(("first grid, start up", "first grid, start down", "second grid"), triple) if not h or float(r) > bar]
    hs = [Decimal(h) for h, _ in triple if h]
    spread = (max(hs) - min(hs)) if len(hs) > 1 else None
    if not any(h or r for h, r in triple):
        why = "not run"
    elif failed:
        why = "no solve: " + ", ".join(failed)
    elif not spread <= Decimal(repr(AGREE)) * max(hs):
        why = "the three solves disagree"
    else:
        why = ""
    out = {"spread": "" if spread is None else f"{float(spread):.2e}", "counted": "no" if why else "yes", "why_not": why, "h_flow": "", "h_flow_err": "", "diff": "", "differs": ""}
    if not why:
        h = Decimal(row["h_b_up"])
        paper_h = row["h_paper"]
        diff = h - Decimal(paper_h or row["h_state"])
        err = row["h_paper_err"]
        own = max(spread, DD_LEAST_ERR) if row["program"] == "double-double" else spread
        said = "no stored value" if not paper_h else "no stored error" if not err else "yes" if abs(diff) > own + Decimal(err) else "no"
        out.update(h_flow=row["h_b_up"], h_flow_err=f"{float(own):.2e}", diff=f"{float(diff):.3e}", differs=said)
    return out


def main_row(k, D, M, record, stored):
    a, b = grids_of(record)
    solves = record["solves"]
    program = record.get("program", "float64")
    row = {"solution": k, "D": f"{D:g}", "program": program, "M": M, "h_state": repr(record["h_state"]), "h_paper": "", "h_paper_err": "",
           "pieces_a": a[0], "n_a": a[1], "pieces_b": b[0], "n_b": b[1]}
    if (k, D) in stored:
        row["h_paper"], err = str(stored[k, D][0]), stored[k, D][1]
        row["h_paper_err"] = "" if math.isnan(err) else f"{err:.2e}"
    seconds, begun = 0.0, []
    for tag, v in (("a_up", (*a, "up")), ("a_down", (*a, "down")), ("b_up", (*b, "up"))):
        e = solves.get(label(v))
        row[f"h_{tag}"] = str(e.get("h_digits") or repr(e["h"])) if good(e, program) else ""
        row[f"res_{tag}"] = "" if not e or e["status"] == "running" else f"{e['residual']:.2e}" if "residual" in e else "inf"
        seconds += e.get("seconds", 0.0) + e.get("earlier_seconds", 0.0) if e else 0.0
        if e:
            d = e.get("from_D", record["D"])
            two = f",{e['from_D2']:g}" if "from_D2" in e else ""
            begun.append(f"D{d:g}{two}" if d != record["D"] else "self" if e.get("from_solution", "state") != "state" else "state")
    row["start_from"] = " ".join(begun) if program == "double-double" else ""
    row["gain"], row["seconds"] = gain_of(solves.get(label((*a, "up")))), round(seconds)
    return {**row, **judge(row)}


def gain_of(e):
    """How far h moves per unit of residual, at the last step of a solve."""
    g = next((x["gain"] for x in reversed(e.get("history", [])) if "gain" in x), None) if e else None
    return "" if g is None else f"{g:.1e}"


def save_csv(path, cols, rows):
    import io
    buf = io.StringIO()
    w = csv.DictWriter(buf, cols, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    write(path, buf.getvalue())


def table(flowdir, out, which, folder=None):
    """TABLE's CSV from the JSONs of OUT (one folder or several, comma separated), beside this script or in `folder`."""
    stored = paper()
    listed = states(flowdir)
    records = records_of(out)
    main, starts, controls = [], [], []
    for program in ("float64", "double-double"):
        of_program = records_of(out, program)
        for k, D, M, _ in listed if which == "all" else []:
            rec = of_program.get((k, D, k, 0))
            if rec and 3.2 <= D <= 8 and any(e["status"] != "running" for e in rec["solves"].values()):
                main.append(main_row(k, D, M, rec, stored))
    have = {(r["solution"], r["D"]) for r in main}
    for k, D, M, _ in listed if which == "all" else []:
        if 3.2 <= D <= 8 and (k, f"{D:g}") not in have:
            row = {**dict.fromkeys(MAINCOLS, ""), "solution": k, "D": f"{D:g}", "M": M}
            if (k, D) in stored:
                row["h_paper"] = str(stored[k, D][0])
                row["h_paper_err"] = "" if math.isnan(stored[k, D][1]) else f"{stored[k, D][1]:.2e}"
            main.append({**row, **judge(row)})
    for rec in [*records.values(), *records_of(out, "double-double").values()] if which == "starts" else []:
        if rec["from"] == rec["solution"] and not rec["doff"] and rec["D"] in STARTS_D.get(rec["solution"], ()):
            for e in rec["solves"].values():
                if e["status"] != "running":
                    starts.append({"program": rec.get("program", "float64"), "solution": rec["solution"], "D": f"{rec['D']:g}", "pieces": e["pieces"], "n": e["n"], "rtol": f"{e['rtol']:g}",
                                   "start": e["start"], "h_state": repr(rec["h_state"]), "h_start": repr(e["h_start"]),
                                   "h": repr(e["h"]) if "h" in e else "", "h_minus_state": f"{e['h'] - rec['h_state']:.2e}" if "h" in e else "",
                                   "residual": f"{e['residual']:.2e}" if "residual" in e else "", "gain": gain_of(e),
                                   "steps": e.get("steps", ""),
                                   "status": "diverged" if "infs or NaNs" in e.get("error", "") else e["status"], "seconds": round(e.get("seconds", 0))})
    second = records_of(out, "double-double")
    for program, of_program, cases in (("float64", records, CONTROL), ("double-double", second, DD_CONTROL)) if which == "controls" else ():
        for tag, k, D, source, doff in cases:
            rec = of_program.get((k, D, source, doff))
            for e in rec["solves"].values() if rec else []:
                if e["status"] == "running":
                    continue
                ref = float(stored[k, D][0])
                diff = e["h"] - ref if "h" in e else math.nan
                said = "no solve" if not good(e, program) else "different" if abs(diff) > AGREE * ref else "same"
                controls.append({"control": tag, "program": program, "solution": k, "D": f"{D:g}", "from_solution": source, "D_solved": f"{D + doff:g}",
                                 "pieces": e["pieces"], "n": e["n"], "h_row": repr(ref), "h": repr(e["h"]) if "h" in e else "",
                                 "residual": f"{e['residual']:.2e}" if "residual" in e else "", "status": e["status"],
                                 "diff": "" if math.isnan(diff) else f"{diff:.3e}", "reported": said})
    for path, cols, rows, keys in ((MAIN, MAINCOLS, main, ("solution", "D", "program")), (STARTS, STARTCOLS, starts, ("program", "solution", "D", "pieces", "n", "rtol", "start")),
                                   (CONTROLS, CONTROLCOLS, controls, ("control", "program", "solution", "pieces", "n"))):
        if rows:
            save_csv(os.path.join(folder, os.path.basename(path)) if folder else path, cols, sorted(rows, key=lambda r: tuple(float(r[c]) if c in ("solution", "D", "pieces", "n", "rtol") else r[c] for c in keys)))
    return 0


# what else says about a difference

def third_values(folder):
    """D -> (half period, harmonics) from the third program's logs: at each D the end value with the most harmonics and, of
    those, the smallest tail in N."""
    best_of = {}
    for f in sorted(os.listdir(folder)):
        if not f.endswith(".log"):
            continue
        with open(os.path.join(folder, f), encoding="utf-8", errors="replace") as fh:
            for m in re.finditer(r"^D (\S+) M (\d+) .*?: Delta (\S+) .*?tails N (\S+) M ", fh.read(), re.M):
                D, M, rank = float(m[1]), int(m[2]), (int(m[2]), -float(m[4]))
                if D not in best_of or rank > best_of[D][0]:
                    best_of[D] = (rank, Decimal(m[3]) / 2, M)
    return {D: (h, M) for D, (_, h, M) in best_of.items()}


def curve(points, D):
    """The polynomial in ln(D - 2) through all the points, at D, in 50 digits."""
    from mpmath import mp, mpf
    with mp.workdps(50):
        x = [mp.log(mpf(repr(d)) - 2) for d, _ in points]
        at = mp.log(mpf(repr(D)) - 2)
        total = mpf(0)
        for i, (_, h) in enumerate(points):
            term = mpf(str(h))
            for j, other in enumerate(x):
                if j != i:
                    term *= (at - other) / (x[i] - other)
            total += term
        return Decimal(mp.nstr(total, 40))


def finer(exe, found, out):
    """Each double-double state that differs by less than FINER_BELOW, solved once more from its second grid's solution."""
    os.makedirs(out, exist_ok=True)
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1"}
    low = getattr(subprocess, "IDLE_PRIORITY_CLASS", 0)
    queue, running = [], {}
    for r in best(rows_of(MAIN)):
        if r["program"] == "double-double" and r["differs"] == "yes" and abs(float(r["diff"])) < FINER_BELOW:
            k, D = int(r["solution"]), float(r["D"])
            if not os.path.exists(os.path.join(out, name(k, D, k, 0, "_finer"))):
                queue.append((k, D))
    while queue or running:
        while queue and len(running) < int(KW.get("procs", 8)):
            k, D = queue.pop(0)
            s = grids_dd(read(os.path.join(found, name(k, D, k, 0)))["h_state"])[1][0]
            stem = os.path.join(out, name(k, D, k, 0, "_finer")[:-5])
            cmd = [exe, "solve", os.path.join(found, name(k, D, k, 0)[:-5]) + f".up{s}.sol", stem + ".sol", f"pieces={s + DD_FINE[2]}", "nn=32",
                   "n0=24", "nf=22", "rtol=1e-13", "cfl=2.5", "it=10"]
            fh = open(stem + ".log", "w", encoding="utf-8")
            p = subprocess.Popen(cmd if low else ["nice", "-n", "10", *cmd], stdout=fh, stderr=subprocess.STDOUT, env=env, creationflags=low)
            running[k, D] = (p, fh, stem, s + DD_FINE[2], time.time())
        time.sleep(2)
        for key, (p, fh, stem, pieces, t0) in list(running.items()):
            if p.poll() is None and time.time() - t0 < float(KW.get("timeout", 3600)):
                continue
            if p.poll() is None:
                p.kill()
                p.wait()
            fh.close()
            del running[key]
            with open(stem + ".log", encoding="utf-8", errors="replace") as lf:
                entry = dd_entry(lf.read(), p.returncode)
            entry.update(solution=key[0], D=key[1], pieces=pieces, n=32, rtol=1e-13, cfl=2.5, seconds=round(time.time() - t0, 1))
            write(stem + ".json", json.dumps(entry, indent=1))
            print(f"{time.strftime('%H:%M:%S', time.gmtime())} s{key[0]} D {key[1]:g}: {entry['status']} h {entry.get('h', math.nan):.12g}"
                  f" residual {entry.get('residual', math.nan):.1e} {entry['seconds']} s", flush=True)
    return 0


def stopped(found):
    """Records as "stopped" the solves of FOUND that a queue was stopped on: a log with a start file and no entry."""
    for f in sorted(os.listdir(found)):
        m = re.fullmatch(r"s(\d)_D([\d.]+)\.(up|down)(\d+)\.log", f)
        if not m:
            continue
        k, D, kind, pieces = int(m[1]), float(m[2]), m[3], int(m[4])
        path = os.path.join(found, name(k, D, k, 0))
        record = read(path) if os.path.exists(path) else {"solution": k, "D": D, "from": k, "doff": 0.0, "program": "double-double", "solves": {}}
        if "h_state" not in record:
            with open(path[:-5] + ".start", encoding="utf-8") as fh:
                record["h_state"] = float(fh.read().split("\n")[2].split()[0])
        a, b = grids_dd(record["h_state"])
        v = (*a, kind) if pieces == a[0] else (*b, kind) if pieces == b[0] and kind == "up" else None
        if v is None or label(v) in record["solves"]:
            continue
        with open(os.path.join(found, f), encoding="utf-8", errors="replace") as fh:
            text = fh.read()
        entry = dd_entry(text, 1)
        first = text.split("\n", 1)[0].split(" ")[0]
        entry.update(status="stopped", pieces=v[0], n=v[1], rtol=v[2], start=kind, from_D=D,
                     from_solution="state" if first.endswith(".start") else "solution")
        record["solves"][label(v)] = entry
        write(path, json.dumps(record, indent=1))
        print(f"s{k} D {D:g} {label(v)}: stopped after {entry['steps']} steps, residual {entry.get('residual', math.inf):.1e}")
    return 0


def bumped(text, X, kind):
    """A start file with H at the grid's points plus 1% of its largest value in a Gaussian at X = 0.3 of width 0.08 (kind bump),
    or times 1 + 1% of that Gaussian (times); small is the bump with 0.1%. The file also holds series coefficients about the
    cone, kept as they are: the Gaussian is 4e-19 of its height where the series takes over."""
    lines = text.split("\n")
    i = 4
    while i < len(lines) and lines[i].strip():
        mm = int(lines[i].split()[1])
        top = max(abs(float(v.split()[0])) for v in lines[i + 1:i + 1 + len(X)])
        for j, x in enumerate(X):
            shape = math.exp(-((x - .3) / .08)**2)
            value = float(lines[i + 1 + j].split()[0])
            value = value * (1 + .01 * shape) if kind == "times" else value + (.001 if kind == "small" else .01) * top * shape
            lines[i + 1 + j] = f"{value!r} 0"
        i += 1 + mm
    return "\n".join(lines)


def bump(exe, found, out):
    """The moved starts of H in double-double: each state of STARTS_D from its start file in FOUND with H changed and h kept."""
    os.makedirs(out, exist_ok=True)
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1"}
    low = getattr(subprocess, "IDLE_PRIORITY_CLASS", 0)
    only = [int(x) for x in KW["only"].split(",")] if "only" in KW else list(STARTS_D)
    queue, running = [(k, D, kind) for k in only for D in STARTS_D[k] for kind in KW.get("kinds", "bump,times").split(",")], {}
    while queue or running:
        while queue and len(running) < int(KW.get("procs", 8)):
            k, D, kind = queue.pop(0)
            with open(os.path.join(found, name(k, D, k, 0)[:-5]) + ".start", encoding="utf-8") as fh:
                text = fh.read()
            h = float(text.split("\n")[2].split()[0])
            s, n, rtol = grids_dd(h)[0]
            grid = subprocess.run([exe, "grid", f"d={D!r}", "j=14"], capture_output=True, text=True, check=True, env=env).stdout.split("\n")
            stem = os.path.join(out, name(k, D, k, 0, f"_{kind}")[:-5])
            write(stem + ".start", bumped(text, [float(v) for v in grid[2:] if v], kind))
            cmd = [exe, "solve", stem + ".start", stem + ".sol", f"pieces={s}", f"nn={n}", f"rtol={rtol:g}", "it=14"]
            fh = open(stem + ".log", "w", encoding="utf-8")
            p = subprocess.Popen(cmd if low else ["nice", "-n", "10", *cmd], stdout=fh, stderr=subprocess.STDOUT, env=env, creationflags=low)
            running[k, D, kind] = (p, fh, stem, h, (s, n, rtol), time.time())
        time.sleep(2)
        for key, (p, fh, stem, h, (s, n, rtol), t0) in list(running.items()):
            if p.poll() is None and time.time() - t0 < float(KW.get("timeout", 3600)):
                continue
            late = p.poll() is None
            if late:
                p.kill()
                p.wait()
            fh.close()
            del running[key]
            k, D, kind = key
            with open(stem + ".log", encoding="utf-8", errors="replace") as lf:
                entry = dd_entry(lf.read(), p.returncode)
            if late:
                entry["status"] = "stopped"
            entry.update(pieces=s, n=n, rtol=rtol, start=kind, h_start=h, seconds=round(time.time() - t0, 1))
            record = {"solution": k, "D": D, "from": k, "doff": 0.0, "program": "double-double", "h_state": h,
                      "solves": {label((s, n, rtol, kind)): entry}}
            write(stem + ".json", json.dumps(record, indent=1))
            print(f"{time.strftime('%H:%M:%S', time.gmtime())} s{k} D {D:g} {kind}: {entry['status']} h {entry.get('h', math.nan):.12g}"
                  f" residual {entry.get('residual', math.nan):.1e} {entry['seconds']} s", flush=True)
    return 0


def differ(flowdir, third, other, refined):
    rows = rows_of(MAIN)
    values = third_values(third)
    pieces = {(int(r["solution"]), float(r["D"])): (Decimal(r["Delta"]) / 2, r["error"])
              for r in paper_rows() if r["method"] == "pieces" and r["D"] != "inf"}  # the rows of log_colloc.py
    theirs = {}
    for r in rows_of(other):
        theirs[int(r["solution"]), float(r["D"])] = Decimal(r["period"]) / 2
    out = []
    for r in best(rows):
        if r["counted"] != "yes" or r["differs"] not in ("yes", "no stored value"):
            continue
        k, D, h = int(r["solution"]), float(r["D"]), Decimal(r["h_flow"])
        row = {c: r.get(c, "") for c in DIFFERCOLS}
        if D in values and k == 5:
            other, M = values[D]
            row.update(third_harmonics=M, flow_minus_third=f"{float(h - other):.2e}",
                       paper_minus_third=f"{float(Decimal(r['h_paper']) - other):.2e}" if r["h_paper"] else "")
        if (k, D) in pieces:
            value, error = pieces[k, D]
            row.update(flow_minus_pieces=f"{float(h - value):.2e}", pieces_err=f"{float(error) / 2:.2e}" if error else "")
        if (k, D) in theirs:
            row["flow_minus_other"] = f"{float(h - theirs[k, D]):.2e}"
        path = os.path.join(refined, name(k, D, k, 0, "_finer"))
        if os.path.exists(path):
            entry = read(path)
            if "h_digits" in entry:
                row.update(finer_minus_flow=f"{float(Decimal(entry['h_digits']) - h):.2e}", finer_residual=f"{entry['residual']:.2e}")
        others = [(float(q["D"]), Decimal(q["h_flow"])) for q in best(rows) if int(q["solution"]) == k and q["counted"] == "yes"
                  and float(q["D"]) != D and (k != 5 or float(q["D"]) > NOCURVE)]
        points = sorted(others, key=lambda q: abs(q[0] - D))[:CURVE_POINTS]
        # only between the other points
        if (k != 5 or D > NOCURVE) and len(points) == CURVE_POINTS and min(points)[0] < D < max(points)[0]:
            there = curve(points, D)
            row["flow_off_curve"] = f"{float(h - there):.2e}"
            row["curve_change"] = f"{float(there - curve(points[:-1], D)):.2e}"
            row["paper_off_curve"] = f"{float(Decimal(r['h_paper']) - there):.2e}" if r["h_paper"] else ""
        out.append(row)
    save_csv(DIFFER, DIFFERCOLS, out)
    for row in out:
        print(" ".join(f"{c}={row[c]}" for c in DIFFERCOLS if row[c] != ""))
    return 0


# the queue

STARTS_D = {2: (4.0, 5.03125), 3: (4.0, 5.0), 4: (4.0, 5.0)}  # solution 2 has no state at D 5
CONTROL = [("wrong solution", 4, 4.0, 3, 0.0), ("D off by 0.001", 2, 4.0, 2, 1e-3), ("D off by 0.001", 3, 4.0, 3, 1e-3)]
DD_CONTROL = CONTROL + [("D off by 0.001", 4, 4.0, 4, 1e-3)]  # float64 does not solve solution 4


def jobs(flowdir, which):
    """(k, D, source, doff, variants, tag) of a table."""
    if which == "all":
        return [(k, D, k, 0.0, ["default"], "") for k, D, _, _ in states(flowdir) if 3.2 <= D <= 8]
    out = []
    if which == "starts":
        stored = paper()
        for k, Ds in STARTS_D.items():
            for D in Ds:
                (s, n, rtol), _ = grids(float(stored[k, D][0]) if (k, D) in stored else 4.5)
                variants = [(s, n, rtol, kind) for kind in ("up", "down", "bump", "kept")]
                variants += [(s, FINE[0], rtol, "up"), (s, 24, rtol, "up"), (s, n, FINE[1], "up"), (s, n, 1e-11, "up"), (s + 4, n, rtol, "up"), (s + 8, n, rtol, "up"), (s, n, rtol, "times"), (s, n, rtol, "small")]
                out += [(k, D, k, 0.0, [label(v)], f"_v{i}") for i, v in enumerate(variants)]
    else:
        stored = paper()
        for _, k, D, source, doff in CONTROL:
            (s, n, rtol), _ = grids(float(stored[source, D][0]))
            out.append((k, D, source, doff, [label((s, n, rtol, "up"))], ""))
    return out


def run(flowdir, statesdir, out, which):
    os.makedirs(out, exist_ok=True)
    procs = int(KW.get("procs", 7))  # a process peaks at 1.2 GB while it reads its state
    queue, running = jobs(flowdir, which), {}
    if "only" in KW:
        queue = [j for j in queue if j[0] in [int(x) for x in KW["only"].split(",")]]
    # hardest first: the higher solutions, then the lower D
    queue.sort(key=lambda j: (-j[0], j[1]))
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1"}
    while queue or running:
        while queue and len(running) < procs:
            k, D, source, doff, variants, tag = queue.pop(0)
            stem = name(k, D, source, doff, tag)[:-5]
            old = os.path.join(out, stem + ".json")
            if os.path.exists(old) and variants != ["default"]:
                have = read(old)["solves"]
                if all(v in have and have[v]["status"] not in ("running", "error") for v in variants):
                    continue
            log = open(os.path.join(out, stem + ".log"), "a", encoding="utf-8")
            cmd = [sys.executable, "-B", os.path.abspath(__file__), "solve", flowdir, statesdir, out, str(k), repr(D), *variants,
                   f"--from={source}", f"--doff={doff!r}", f"--tag={tag}", f"--cap={KW.get('cap', CAP)}"]
            low = getattr(subprocess, "IDLE_PRIORITY_CLASS", 0)
            p = subprocess.Popen(cmd if low else ["nice", "-n", "10", *cmd], stdout=log, stderr=subprocess.STDOUT, env=env, creationflags=low)
            running[stem] = (p, log, time.time())
        time.sleep(2)
        for stem, (p, log, t0) in list(running.items()):
            late = time.time() - t0 > float(KW.get("timeout", 3600))
            if late and p.poll() is None:
                p.kill()
                p.wait()
            if p.poll() is not None:
                log.close()
                del running[stem]
                print(f"{time.strftime('%H:%M:%S', time.gmtime())} {stem}: {'timed out' if late else 'exit ' + str(p.returncode)}, {len(queue)} waiting", flush=True)
                table(flowdir, out, which, folder=out)
    return 0


# the double-double program

# a Newton step, and a further correction with the same matrix
STEP = re.compile(r"^(?:  it \d+ residual .*?-> |       same matrix: residual )(\S+) .*?period (\S+) next ")


def dd_entry(text, exit_code):
    """A solve's entry from the program's log."""
    steps = [m.groups() for m in map(STEP.match, text.splitlines()) if m]
    if not steps:
        return {"status": "error", "error": (text.strip().splitlines() or ["no output"])[-1][:200], "steps": 0}
    residual, period = float(steps[-1][0]), Decimal(steps[-1][1])
    moved = abs(period - Decimal(steps[-2][1])) if len(steps) > 1 else Decimal("Infinity")
    if exit_code == 0 and "\nSOLVED " in "\n" + text:
        status = "converged"
    else:
        status = "floor" if residual <= DD_BAR and moved <= Decimal("1e-9") * period else "stalled"
    return {"status": status, "h": float(period / 2), "h_digits": str(period / 2), "residual": residual, "steps": len(steps)}


def crawling(log):
    with open(log, encoding="utf-8", errors="replace") as lf:
        steps = re.findall(r"^  it \d+ residual (\S+) .*? step (\S+) of ", lf.read(), re.M)
    return len(steps) > 1 and all(float(q) < SLOW for _, q in steps[-2:]) and float(steps[-1][0]) > 1e-3


def dd(exe, starter, flowdir, statesdir, out):
    """The queue of the double-double program, one thread a solve. The two solves on the first grid start with h moved up and down,
    from the stored state for solutions 1 to 4 from D 3.8 up. Elsewhere the states are taken outward in D from those that solve:
    each starts from the nearest solved D of its solution, extrapolated with the next one where there is one, with D and h set to
    its own. The second grid starts from the first grid's solution, h moved up."""
    os.makedirs(out, exist_ok=True)
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1",
           "PYTHONPATH": HERE}
    only = [int(x) for x in KW["only"].split(",")] if "only" in KW else None
    files = {(k, D): f for k, D, M, f in states(flowdir) if 3.2 <= D <= 8 and (only is None or k in only)}
    queue, running, pending, records = [], {}, {}, {}
    for k, D in files:
        path = os.path.join(out, name(k, D, k, 0))
        records[k, D] = read(path) if os.path.exists(path) else {"solution": k, "D": D, "from": k, "doff": 0.0, "program": "double-double", "solves": {}}
        # a source counts as tried once all three solves have reported, so a stopped queue takes up where it was
        old = records[k, D]["solves"]
        full = "h_state" in records[k, D] and all(label((*g, t)) in old for g, t in zip((*grids_dd(records[k, D]["h_state"])[:1] * 2, grids_dd(records[k, D]["h_state"])[1]), ("up", "down", "up")))
        records[k, D]["tried"] = list({"state" if e.get("from_solution", "state") == "state" else "self" if e["from_D"] == D else e["from_D"]
                                       for e in old.values()}) if full else []
    low = getattr(subprocess, "IDLE_PRIORITY_CLASS", 0)

    def save(k, D):
        write(os.path.join(out, name(k, D, k, 0)), json.dumps(records[k, D], indent=1))

    def stem(k, D):
        return os.path.join(out, name(k, D, k, 0)[:-5])

    def wanted(k, D):
        a, b = grids_dd(records[k, D]["h_state"])
        return [(*a, "up"), (*a, "down"), (*b, "up")]

    def solved(k, D):
        if "h_state" not in records[k, D]:
            return None
        return next((v for v in wanted(k, D) if good(records[k, D]["solves"].get(label(v)), "double-double")), None)

    def complete(k, D):
        return "h_state" in records[k, D] and all(good(records[k, D]["solves"].get(label(v)), "double-double") for v in wanted(k, D))

    def pick():
        """The next state and what it starts from: a D, "state" or "self"; None when every open state waits or is used up."""
        busy = {key[:2] for key in running} | {q[:2] for q in queue}
        idle = [key for key in files if key not in busy and not complete(*key)]
        done_at = {key: solved(*key) for key in files}
        count = {k: sum(key[0] == k for key in busy) for k, _ in files}

        def seed(k):
            seeds = [d for (j, d), v in done_at.items() if v and j == k] or [ANCHOR[k]]
            mine = [(min(abs(D - d) for d in seeds), D) for j, D in idle if j == k and "state" not in records[j, D]["tried"]]
            return (k, min(mine)[1], "state") if mine else None

        for k, D in idle:
            if done_at[k, D] and label(wanted(k, D)[2]) not in records[k, D]["solves"]:
                return k, D, "self"
        if "state" in KW:  # every open state from its own stored state, the highest D first
            mine = [(-D, k) for k, D in idle if "state" not in records[k, D]["tried"]]
            return (min(mine)[1], -min(mine)[0], "state") if mine else None
        here = [(count[k], k, D) for k, D in idle if k < 5 and D >= FROM_STATE and "state" not in records[k, D]["tried"]]
        if here:
            return (*min(here)[1:], "state")
        for k in sorted(count):
            if not count[k] and not any(v and j == k for (j, _), v in done_at.items()) and seed(k):
                return seed(k)
        # the solution with the fewest states running goes first, solution 5 after the others
        near = []
        for k, D in idle:
            for (j, d), v in done_at.items():
                if v and j == k and d != D and abs(d - D) <= NEAR and d not in records[k, D]["tried"]:
                    near.append((count[k], k == 5, abs(d - D), k, D, d))
        if near:
            return min(near)[3:]
        for k, D in idle:
            if done_at[k, D] and "self" not in records[k, D]["tried"]:
                return k, D, "self"
        for k in sorted(count):
            if not count[k] and seed(k):
                return seed(k)
        if not running and not queue:
            for k, D in idle:
                if "state" not in records[k, D]["tried"]:
                    return k, D, "state"
        return None

    def solves_of(k, D, source):
        *first, second = wanted(k, D)
        solves = records[k, D]["solves"]
        if source == "self" and label(second) not in solves:
            return [(k, D, second, source)]
        rest = first + ([second] if label(second) in solves else [])
        return [(k, D, v, source) for v in rest if not good(solves.get(label(v)), "double-double")]

    def take(k, D, source):
        if source != "self" or "h_state" not in records[k, D] or label(wanted(k, D)[2]) in records[k, D]["solves"]:
            records[k, D]["tried"].append(source)
        if "h_state" in records[k, D] and os.path.exists(stem(k, D) + ".start"):
            queue.extend(solves_of(k, D, source))
        else:
            pending[k, D] = source
            queue.append((k, D, "start", source))

    def sol(k, D, v):
        return f"{stem(k, D)}.{v[3]}{v[0]}.sol"

    def beyond(k, D, near):
        """The solved D next past near, seen from D, on the same number of pieces; None without one."""
        pieces = grids_dd(records[k, near]["h_state"])[0][0]
        past = [(abs(d - near), d) for (j, d) in files if j == k and (near - d) * (D - near) > 0 and abs(d - near) <= NEAR and solved(j, d)
                and solved(j, d)[0] == pieces]
        return min(past)[1] if past and solved(k, near)[0] == pieces else None

    def launch(k, D, what, source):
        log = stem(k, D) + (".start.log" if what == "start" else f".{what[3]}{what[0]}.log")
        if what == "start":
            pieces = grids_dd(float(paper_h[k, D][0]) if (k, D) in paper_h else DD_LEAST * DD_PIECE)[0][0]
            cmd = [sys.executable, "-B", starter, "start", os.path.join(statesdir, files[k, D]), stem(k, D) + ".start", f"--pieces={pieces}", f"--bin={exe}"]
        else:
            s, n, rtol, kind = what
            h = records[k, D]["h_state"]
            if source == "state":
                begin, extra = stem(k, D) + ".start", []
            elif source == "self":
                begin, extra = sol(k, D, solved(k, D)), [f"h={h!r}"]
            else:
                begin, extra = sol(k, source, solved(k, source)), [f"d={D!r}", f"h={h!r}"]
                far = beyond(k, D, source)
                if far is not None:
                    guess = sol(k, D, what) + ".from"
                    ran = subprocess.run([exe, "predict", guess, begin, sol(k, far, solved(k, far)), f"d={D!r}"], capture_output=True, text=True, env=env)
                    if not ran.returncode:
                        begin, used[k, D, what] = guess, far
            shift = h * MOVE * (1 if kind == "up" else -1)
            cmd = [exe, "solve", begin, sol(k, D, what), *extra, f"dh={shift!r}", f"pieces={s}", f"nn={n}", f"rtol={rtol:g}", "it=14"]
            cmd += DD_MORE if n == DD_FINE[0] else []
        fh = open(log, "w", encoding="utf-8")
        p = subprocess.Popen(cmd if low else ["nice", "-n", "10", *cmd], stdout=fh, stderr=subprocess.STDOUT, env=env, creationflags=low)
        running[k, D, what] = (p, fh, log, time.time(), source)

    paper_h, procs, used = paper(), int(KW.get("procs", 7)), {}
    while True:
        while len(running) < procs:
            if queue:
                launch(*queue.pop(0))
                continue
            choice = pick()
            if choice is None:
                break
            take(*choice)
        if not running and not queue:
            break
        time.sleep(2)
        for key, (p, fh, log, t0, source) in list(running.items()):
            k, D, what = key
            stopped = ""
            if p.poll() is None:
                if time.time() - t0 > float(KW.get("timeout", 3600)):
                    stopped = "timed out"
                elif what != "start" and crawling(log):
                    stopped = "crawling"
                if not stopped:
                    continue
                p.kill()
                p.wait()
            fh.close()
            del running[key]
            with open(log, encoding="utf-8", errors="replace") as lf:
                text = lf.read()
            if what == "start":
                source = pending.pop((k, D))
                if p.returncode:
                    print(f"{time.strftime('%H:%M:%S', time.gmtime())} s{k} D {D:g}: no start: {text.strip()[-200:]}", flush=True)
                    records[k, D]["tried"] = [source, "state", "self"]
                    continue
                with open(stem(k, D) + ".start", encoding="utf-8") as sf:
                    records[k, D]["h_state"] = float(sf.read().split("\n")[2].split()[0])
                queue[:0] = solves_of(k, D, source)
                continue
            s, n, rtol, kind = what
            entry = dd_entry(text, p.returncode)
            entry.update(pieces=s, n=n, rtol=rtol, start=kind, seconds=round(time.time() - t0, 1),
                         from_D=D if source in ("state", "self") else source, from_solution="state" if source == "state" else "solution")
            if stopped:
                entry["status"] = stopped
            if (k, D, what) in used:
                entry["from_D2"] = used.pop((k, D, what))
            old = records[k, D]["solves"].get(label(what))
            if old:
                entry["earlier_seconds"] = old.get("seconds", 0.0) + old.get("earlier_seconds", 0.0)
            records[k, D]["solves"][label(what)] = entry
            save(k, D)
            second = wanted(k, D)[2]
            if (good(entry, "double-double") and what != second and label(second) not in records[k, D]["solves"]
                    and not any(q[:3] == (k, D, second) for q in queue) and (k, D, second) not in running):
                queue.insert(0, (k, D, second, "self"))
            print(f"{time.strftime('%H:%M:%S', time.gmtime())} s{k} D {D:g} {label(what)} from {source}: {entry['status']} h {entry.get('h', math.nan):.12g}"
                  f" residual {entry.get('residual', math.nan):.1e} steps {entry['steps']} {entry['seconds']} s", flush=True)
            table(flowdir, out, "all", folder=out)
    print(f"{sum(complete(*key) for key in files)} of {len(files)} states have all three solves")
    return 0

def walk(exe, starter, flowdir, statesdir, out):
    """The states the queue leaves open, reached by small steps in D after dd() has run. A chain per solution and direction
    holds solutions on WALK_PIECES pieces and predicts the next D with the polynomial through its last three. At a listed D
    the two first-grid solves start from the prediction with the state's h moved up and down, and the second grid from their
    solution, as in dd(). A step whose solves all fail is halved, and a chain that runs out of halvings drops its nearest point."""
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1",
           "PYTHONPATH": HERE}
    low = getattr(subprocess, "IDLE_PRIORITY_CLASS", 0)
    files = {(k, D): f for k, D, M, f in states(flowdir) if 3.2 <= D <= 8}
    paper_h = paper()
    folder = os.path.join(out, "walk")
    os.makedirs(folder, exist_ok=True)

    def path(k, D):
        return os.path.join(out, name(k, D, k, 0))

    def record(k, D):
        return read(path(k, D)) if os.path.exists(path(k, D)) else {"solution": k, "D": D, "from": k, "doff": 0.0, "program": "double-double", "solves": {}}

    def wanted(h):
        a, b = grids_dd(h)
        return [(*a, "up"), (*a, "down"), (*b, "up")]

    def solution(k, D, v):
        return f"{path(k, D)[:-5]}.{v[3]}{v[0]}.sol"

    def held(k, D):
        """A solution of this state on WALK_PIECES pieces, if it has one."""
        r = record(k, D)
        if "h_state" not in r:
            return None
        return next((solution(k, D, v) for v in wanted(r["h_state"])[:2]
                     if v[0] == WALK_PIECES and good(r["solves"].get(label(v)), "double-double") and os.path.exists(solution(k, D, v))), None)

    def run(cmd, log):
        fh = open(log, "w", encoding="utf-8")
        return subprocess.Popen(cmd if low else ["nice", "-n", "10", *cmd], stdout=fh, stderr=subprocess.STDOUT, env=env, creationflags=low), fh

    chains = []
    for side, k in [c for c in WALK_ORDER if KW.get("side", c[0]) == c[0]]:
        open_ = sorted((D for j, D in files if j == k and not all(good(record(k, D)["solves"].get(label(v)), "double-double")
                                                                  for v in wanted(record(k, D).get("h_state", 0.0)))
                        and (D < FROM_STATE) == (side == "down")), reverse=side == "down")
        if not open_:
            continue
        ahead = [(abs(D - open_[0]), D) for j, D in files if j == k and held(k, D) and (D > open_[0]) == (side == "down")]
        points = [(D, held(k, D)) for _, D in sorted(ahead)[:3]][::-1]
        if points:
            chains.append({"k": k, "side": side, "targets": open_, "points": points, "step": WALK_STEP[side, k], "at": None})
    jobs, queue = {}, []

    def begin(c):
        """Predict at the chain's next D and queue its solves."""
        front, t = c["points"][-1][0], c["targets"][0]
        D = t if abs(t - front) <= 1.25 * c["step"] else round(front + (c["step"] if t > front else -c["step"]), 5)
        k = c["k"]
        guess = os.path.join(folder, f"s{k}_D{D:g}.from")
        use = [f for _, f in c["points"][-3:]][::-1]
        ran = subprocess.run([exe, "predict", guess, *use, f"d={D!r}"], capture_output=True, text=True, env=env)
        if ran.returncode:
            print(f"s{k} D {D:g}: no prediction: {ran.stderr.strip()[-200:]}", flush=True)
            c["targets"] = []
            return
        c["at"] = {"D": D, "guess": guess, "near": [d for d, _ in c["points"][-2:]][::-1], "left": set(), "sol": None}
        listed = D == t
        if listed and "h_state" not in record(k, D):
            start = os.path.join(out, name(k, D, k, 0)[:-5]) + ".start"
            pieces = grids_dd(float(paper_h[k, D][0]) if (k, D) in paper_h else DD_LEAST * DD_PIECE)[0][0]
            subprocess.run([sys.executable, "-B", starter, "start", os.path.join(statesdir, files[k, D]), start, f"--pieces={pieces}", f"--bin={exe}"],
                           capture_output=True, env=env)
            r = record(k, D)
            with open(start, encoding="utf-8") as fh:
                r["h_state"] = float(fh.read().split("\n")[2].split()[0])
            write(path(k, D), json.dumps(r, indent=1))
        todo = []
        if listed:
            todo = [("A", v) for v in wanted(record(k, D)["h_state"])[:2]]
        if not listed or todo[0][1][0] != WALK_PIECES:
            todo.append(("walk", (WALK_PIECES, *DD_BASE, "walk")))
        for role, v in todo:
            old = record(k, D)["solves"].get(label(v)) if role == "A" else None
            if old and good(old, "double-double") and os.path.exists(solution(k, D, v)):
                if v[0] == WALK_PIECES:
                    c["at"]["sol"] = solution(k, D, v)
                continue
            c["at"]["left"].add(label(v))
            queue.append((c, role, D, v))
        if listed:  # a first-grid solve that is already good gets its second grid here
            r = record(k, D)
            *first, second = wanted(r["h_state"])
            if any(good(r["solves"].get(label(v)), "double-double") for v in first) and not good(r["solves"].get(label(second)), "double-double"):
                queue.append((c, "B", D, second))
        if not c["at"]["left"]:
            advance(c)

    def advance(c):
        at = c["at"]
        c["at"] = None
        if at["sol"]:
            c["points"] = [q for q in c["points"] if q[0] != at["D"]] + [(at["D"], at["sol"])]  # two points at one D give no polynomial
            c["step"] = min(WALK_STEP[c["side"], c["k"]], c["step"] * 1.5)
            if at["D"] == c["targets"][0]:
                c["targets"].pop(0)
        else:
            c["step"] = abs(at["D"] - c["points"][-1][0]) / 2
            if c["step"] < WALK_LEAST and len(c["points"]) > 2:
                # solutions from different starts can sit at different phases, and no polynomial joins those: drop the nearest
                c["points"].pop()
                c["step"] = WALK_STEP[c["side"], c["k"]]
            elif c["step"] < WALK_LEAST:
                print(f"s{c['k']} {c['side']}: stopped before D {c['targets'][0]:g}, step below {WALK_LEAST}", flush=True)
                c["targets"] = []

    def launch(c, role, D, v):
        k = c["k"]
        n_, nn, rtol, kind = v
        if role == "walk":
            cmd = [exe, "solve", c["at"]["guess"], os.path.join(folder, f"s{k}_D{D:g}.sol"), f"d={D!r}", f"pieces={n_}", f"nn={nn}", f"rtol={rtol:g}", "it=14"]
            log = os.path.join(folder, f"s{k}_D{D:g}.log")
        else:
            h = record(k, D)["h_state"]
            shift = h * MOVE * (1 if kind == "up" else -1)
            if role == "B":
                start, extra = next(solution(k, D, w) for w in wanted(h)[:2] if good(record(k, D)["solves"].get(label(w)), "double-double")), [f"h={h!r}"]
            else:
                start, extra = c["at"]["guess"], [f"d={D!r}", f"h={h!r}"]
            cmd = [exe, "solve", start, solution(k, D, v), *extra, f"dh={shift!r}", f"pieces={n_}", f"nn={nn}", f"rtol={rtol:g}", "it=14"]
            cmd += DD_MORE if nn == DD_FINE[0] else []
            log = path(k, D)[:-5] + f".{kind}{n_}.log"
        p, fh = run(cmd, log)
        jobs[p] = (c, role, D, v, fh, log, time.time(), None if role != "A" else (c["at"]["near"]))

    while True:
        for c in chains:
            while c["targets"] and c["at"] is None:
                begin(c)
        while queue and len(jobs) < int(KW.get("procs", 8)):
            queue.sort(key=lambda q: (chains.index(q[0]), q[1] == "B"))
            launch(*queue.pop(0))
        if not jobs and not queue:
            break
        time.sleep(2)
        for p, (c, role, D, v, fh, log, t0, near) in list(jobs.items()):
            stopped = ""
            if p.poll() is None:
                stopped = "timed out" if time.time() - t0 > float(KW.get("timeout", 3600)) else "crawling" if crawling(log) else ""
                if not stopped:
                    continue
                p.kill()
                p.wait()
            fh.close()
            del jobs[p]
            with open(log, encoding="utf-8", errors="replace") as lf:
                entry = dd_entry(lf.read(), p.returncode)
            n_, nn, rtol, kind = v
            entry.update(pieces=n_, n=nn, rtol=rtol, start=kind, seconds=round(time.time() - t0, 1))
            if stopped:
                entry["status"] = stopped
            k = c["k"]
            ok = good(entry, "double-double")
            if role != "walk":
                r = record(k, D)
                old = r["solves"].get(label(v))
                if old:
                    entry["earlier_seconds"] = old.get("seconds", 0.0) + old.get("earlier_seconds", 0.0)
                entry.update(from_D=near[0] if near else D, from_solution="solution")
                if near and len(near) > 1:
                    entry["from_D2"] = near[1]
                r["solves"][label(v)] = entry
                write(path(k, D), json.dumps(r, indent=1))
                second = wanted(r["h_state"])[2]
                if role == "A" and ok and not good(r["solves"].get(label(second)), "double-double") \
                        and not any(q[1] == "B" and q[0]["k"] == k and q[2] == D for q in queue) \
                        and not any(j[1] == "B" and j[0]["k"] == k and j[2] == D for j in jobs.values()):
                    queue.append((c, "B", D, second))
            print(f"{time.strftime('%H:%M:%S', time.gmtime())} s{k} D {D:g} {label(v)} {role}: {entry['status']} h {entry.get('h', math.nan):.12g}"
                  f" residual {entry.get('residual', math.nan):.1e} steps {entry['steps']} {entry['seconds']} s", flush=True)
            if role != "B":
                c["at"]["left"].discard(label(v))
                if ok and n_ == WALK_PIECES:
                    c["at"]["sol"] = os.path.join(folder, f"s{k}_D{D:g}.sol") if role == "walk" else solution(k, D, v)
                if not c["at"]["left"]:
                    advance(c)
            table(flowdir, out, "all", folder=out)
    print("walk ended")
    return 0


def ddcontrol(exe, found, out):
    """The controls in double-double: a solve from FOUND's solution of the source, at D + doff, to be compared with solution k."""
    os.makedirs(out, exist_ok=True)
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1"}
    low = getattr(subprocess, "IDLE_PRIORITY_CLASS", 0)
    for _, k, D, source, doff in DD_CONTROL:
        h_state = read(os.path.join(found, name(source, D, source, 0)))["h_state"]
        s, n, rtol = grids_dd(h_state)[0]
        stem = os.path.join(out, name(k, D, source, doff, "_dd")[:-5])
        cmd = [exe, "solve", os.path.join(found, name(source, D, source, 0)[:-5]) + f".up{s}.sol", stem + ".sol", f"d={D + doff!r}", f"pieces={s}",
               f"nn={n}", f"rtol={rtol:g}", "it=14"]
        text = ""
        if os.path.exists(stem + ".log"):
            with open(stem + ".log", encoding="utf-8", errors="replace") as fh:
                text = fh.read()
        if "\nSOLVED " not in text:  # a log that already ends solved is read again, not run again
            with open(stem + ".log", "w", encoding="utf-8") as fh:
                subprocess.run(cmd if low else ["nice", "-n", "10", *cmd], stdout=fh, stderr=subprocess.STDOUT, env=env, creationflags=low)
            with open(stem + ".log", encoding="utf-8", errors="replace") as fh:
                text = fh.read()
        entry = dd_entry(text, 0 if "\nSOLVED " in text else 1)
        took = re.findall(r"^(?:NOT )?SOLVED .* (\d+) s$", text, re.M)
        entry.update(pieces=s, n=n, rtol=rtol, start="solved", seconds=int(took[-1]) if took else 0)
        record = {"solution": k, "D": D, "from": source, "doff": doff, "program": "double-double", "h_state": h_state,
                  "solves": {label((s, n, rtol, "solved")): entry}}
        write(stem + ".json", json.dumps(record, indent=1))
        print(f"solution {k} from {source} at D {D + doff:g}: {entry['status']} h {entry.get('h', math.nan):.12g}"
              f" residual {entry.get('residual', math.nan):.1e} {entry['seconds']} s", flush=True)
    return 0


# the check

def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return ok


def rows_of(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def check():
    stored = paper()
    main, controls = rows_of(MAIN), rows_of(CONTROLS)
    if MUT == "drop":  # a whole state, which may have a row from each program
        main = [r for r in main if (r["solution"], r["D"]) != (main[0]["solution"], main[0]["D"])]
    counted = [r for r in main if r["counted"] == "yes"]
    if MUT == "shift":
        counted[0]["h_a_down"] = str(Decimal(counted[0]["h_a_down"]) * Decimal("1.00001"))
    if MUT == "stored":
        r = next(r for r in main if r["h_paper"])
        r["h_paper"] = str(Decimal(r["h_paper"]) * Decimal("1.000000001"))
    if MUT == "same":
        controls[0]["h"] = controls[0]["h_row"]
    differing = rows_of(DIFFER)
    if MUT == "differ":
        differing = differing[1:]
    ok = True
    bad = [r for r in main if any(judge(r)[c] != r[c] for c in ("spread", "counted", "why_not", "h_flow", "h_flow_err", "diff", "differs"))]
    ok &= verdict(not bad, f"{len(main)} rows, {len(counted)} counted: counted, spread, diff and differs follow from the solves in the row"
                  + (f"; wrong for {[(r['solution'], r['D']) for r in bad][:5]}" if bad else ""))
    off = [r for r in main if (int(r["solution"]), float(r["D"])) in stored and r["h_paper"] != str(stored[int(r["solution"]), float(r["D"])][0])]
    ok &= verdict(not off, f"the stored periods are those of {PAPER} at {PAPER_AT} ({sum(bool(r['h_paper']) for r in main)} rows have one)")
    have = {(int(r["solution"]), r["D"]) for r in main}
    found = {k: sum(x[0] == k for x in have) for k in COUNTS}
    ok &= verdict(found == COUNTS, f"rows per solution {found}, listed states from D 3.2 to 8 {COUNTS}")
    said = []
    for r in controls:
        diff = float(r["h"]) - float(r["h_row"]) if r["h"] else math.nan
        said.append(float(r["residual"] or "inf") <= (DD_BAR if r["program"] == "double-double" else RESBAR) and abs(diff) > AGREE * float(r["h_row"]))
    ran = {(r["control"], r["program"]) for r in controls}
    ok &= verdict(bool(said) and all(said) and ran == {(c[0], p) for c in CONTROL for p in ("float64", "double-double")},
                  f"controls: {sum(said)} of {len(said)} wrong starts solve and are reported as different")
    # no counted solve ends where it started
    left = []
    for r in counted:
        h = float(r["h_state"])
        up, down = float(r["h_a_up"]), float(r["h_a_down"])
        if MUT == "keep" and not left:
            up, down = h * (1 + MOVE), h * (1 - MOVE)
        left.append(abs(up - h * (1 + MOVE)) > MOVE / 2 * h and abs(down - h * (1 - MOVE)) > MOVE / 2 * h)
    ok &= verdict(bool(left) and all(left), f"{sum(left)} of {len(left)} counted periods left both moved starts by more than half the move")
    open_ = {(r["solution"], r["D"], r["h_flow"], r["diff"]) for r in best(main) if r["counted"] == "yes" and r["differs"] in ("yes", "no stored value")}
    looked = {(r["solution"], r["D"], r["h_flow"], r["diff"]) for r in differing}
    ok &= verdict(open_ == looked, f"flow_check_differ.csv has a row for each of the {len(open_)} states that differ or have no stored value"
                  + (f"; not matched: {sorted(k[:2] for k in open_ ^ looked)[:5]}" if open_ != looked else ""))
    return 0 if ok else 1


def best(main):
    """One row per state: the double-double row if it counts, else the float64 row if that counts, else the double-double one."""
    of = {}
    for r in sorted(main, key=lambda r: (r["counted"] == "yes", r["program"] == "double-double")):
        of[int(r["solution"]), float(r["D"])] = r
    return [of[k] for k in sorted(of)]


def summary(main):
    """solution -> states, counted, median and largest |diff|, states that differ."""
    out = {}
    for k in sorted({int(r["solution"]) for r in main}):
        mine = [r for r in main if int(r["solution"]) == k]
        diffs = sorted((abs(float(r["diff"])), float(r["D"])) for r in mine if r["counted"] == "yes" and r["h_paper"])
        sizes = [d for d, _ in diffs]
        median = (sizes[(len(sizes) - 1) // 2] + sizes[len(sizes) // 2]) / 2 if sizes else math.nan
        out[k] = {"rows": len(mine), "counted": sum(r["counted"] == "yes" for r in mine), "compared": len(diffs), "median": median, "largest": sizes[-1] if sizes else math.nan,
                  "at_D": diffs[-1][1] if diffs else math.nan, "differ": sum(r["differs"] == "yes" for r in mine),
                  "no_error": sum(r["differs"] == "no stored error" for r in mine), "no_value": sum(r["differs"] == "no stored value" for r in mine)}
    return out


def report():
    main = rows_of(MAIN)
    for title, rows in (("best of the two programs", best(main)), ("float64 alone", [r for r in main if r["program"] == "float64"]),
                        ("double-double alone", [r for r in main if r["program"] == "double-double"])):
        print(title)
        for k, v in summary(rows).items():
            print(f"  solution {k}: {v['counted']} of {v['rows']} states counted, {v['compared']} with a stored value; |h flow - h stored| median"
                  f" {v['median']:.2e}, largest {v['largest']:.2e} at D {v['at_D']:g}; {v['differ']} differ by more than the two errors,"
                  f" {v['no_error']} have no stored error, {v['no_value']} no stored value")
    both = {}
    for r in main:
        if r["counted"] == "yes":
            both.setdefault((int(r["solution"]), float(r["D"])), {})[r["program"]] = Decimal(r["h_flow"])
    gaps = sorted((float(abs(v["float64"] - v["double-double"])), k) for k, v in both.items() if len(v) == 2)
    if gaps:
        print(f"both programs count {len(gaps)} states: they differ by at most {gaps[-1][0]:.2e} in h, at solution {gaps[-1][1][0]} D {gaps[-1][1][1]:g}")
    print("the counted states")
    for program in ("float64", "double-double"):
        counted = [r for r in main if r["program"] == program and r["counted"] == "yes"]
        if not counted:
            continue
        updown = max(abs(Decimal(r["h_a_up"]) - Decimal(r["h_a_down"])) for r in counted)
        finer = max(abs(Decimal(r["h_b_up"]) - Decimal(r["h_a_up"])) for r in counted)
        residual = max(float(r[f"res_{t}"]) for r in counted for t in ("a_up", "a_down", "b_up"))
        seconds = sorted(int(r["seconds"]) for r in counted)
        print(f"  {program}: {len(counted)} rows; largest |up - down| {float(updown):.2e}, largest |second grid - first| {float(finer):.2e}, largest residual"
              f" {residual:.1e}; seconds of the three solves median {seconds[len(seconds) // 2]}, largest {seconds[-1]}")
    for k in sorted({int(r["solution"]) for r in main}):
        mine = [r for r in best(main) if int(r["solution"]) == k]
        yes = [float(r["D"]) for r in mine if r["counted"] == "yes"]
        no = [r["D"] for r in mine if r["counted"] != "yes"]
        print(f"  solution {k}: counted from D {min(yes):g} to {max(yes):g}; not counted at D {', '.join(no) if no else 'none'}" if yes
              else f"  solution {k}: none counted")
    print("moved starts")
    rows = rows_of(STARTS)
    # double-double: against the unchanged solve of the same grid; float64: against the state's h
    unchanged = {(int(r["solution"]), float(r["D"])): float(r["h_a_up"]) for r in rows_of(MAIN) if r["program"] == "double-double" and r["h_a_up"]}
    for program, k, D in sorted({(r["program"], int(r["solution"]), float(r["D"])) for r in rows}):
        mine = [r for r in rows if (r["program"], int(r["solution"]), float(r["D"])) == (program, k, D)]
        for title, of in (("h moved by 0.1 % or not at all", [r for r in mine if r["start"] in ("up", "down", "kept")]),
                          ("H bumped or scaled", [r for r in mine if r["start"] not in ("up", "down", "kept")])):
            dd = program == "double-double"
            back = [float(r["h"]) - unchanged[k, D] if dd else float(r["h_minus_state"]) for r in of if r["status"] in ("converged", "floor")]
            lost = [f"{r['start']} {r['status']}" for r in of if r["status"] not in ("converged", "floor")]
            span = f"h - {'h of the unchanged start' if dd else 'h stored'} {min(back):+.1e} to {max(back):+.1e}" if back else "none"
            if of:
                print(f"  {program}, solution {k} D {D:g}, {title}: {len(back)} of {len(of)} solve, {span}" + (f"; not: {', '.join(lost)}" if lost else ""))
    return 0


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    from data_graphs import INK, INK_SOFT, Svg, axes, caption, footnote, marker
    from solution_colors import ramp
    main = best(rows_of(MAIN))
    ks = sorted({int(r["solution"]) for r in main if r["counted"] == "yes"})
    color = ramp(ks if len(ks) > 1 else ks + [ks[0] + 1])
    shape = {"float64": "circle", "double-double": "square"}
    svg = Svg(960)
    top = caption(svg, 16, 26, "The second program's periods against the stored ones",
                  "Half periods h. A mark: |h flow - h stored| at a state whose three solves agree. A colored line: the stored error of h."
                  " A mark under the dashed line is within the second program's own error.")
    x = 20
    for k in ks:
        marker(svg, "circle", x + 6, top - 8, color[k], f"solution {k}")
        svg.text(x + 16, top - 4, f"solution {k}", size=12, fill=INK)
        x += 105
    for program, form in shape.items():
        if not any(r["program"] == program and r["counted"] == "yes" for r in main):
            continue
        marker(svg, form, x + 6, top - 8, INK_SOFT, program)
        svg.text(x + 16, top - 4, program, size=12, fill=INK)
        x += 120
    marked = [r for r in main if r["counted"] == "yes" and r["h_paper"] and float(r["diff"])]
    values = [abs(float(r["diff"])) for r in marked]
    errors = [float(r["h_paper_err"]) for r in main if r["h_paper_err"] and int(r["solution"]) in ks]
    lo, hi = 10.0 ** math.floor(math.log10(min(values + errors))), 10.0 ** math.ceil(math.log10(max(values + errors)))
    X, Y = axes(svg, 90, top + 14, 840, 420, (3.0, 8.2), (lo, hi, "log"), "space-time dimension D", "difference of h",
                xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"1e{round(math.log10(v))}" if abs(math.log10(v) - 3 * round(math.log10(v) / 3)) < 1e-6 else "")
    floor = float(DD_LEAST_ERR)
    svg.add(f'<line x1="{X(3.0):.1f}" y1="{Y(floor):.1f}" x2="{X(8.2):.1f}" y2="{Y(floor):.1f}" stroke="{INK_SOFT}" stroke-width="1.2" stroke-dasharray="6 4"/>')
    svg.text(X(8.2) - 4, Y(floor) + 13, "1e-11, least error of the second program", size=11, fill=INK_SOFT, anchor="end")
    for k in ks:
        line = sorted((float(r["D"]), float(r["h_paper_err"])) for r in main if int(r["solution"]) == k and r["h_paper_err"])
        d = "".join(("L" if i else "M") + f"{X(a):.1f} {Y(b):.1f}" for i, (a, b) in enumerate(line))
        svg.add(f'<path d="{d}" fill="none" stroke="{color[k]}" stroke-width="1.6"/>')
    for r in marked:
        k = int(r["solution"])
        marker(svg, shape[r["program"]], X(float(r["D"])), Y(abs(float(r["diff"]))), color[k],
               f"solution {k}, D {r['D']}, {r['program']}: difference {float(r['diff']):.2e}, spread of the three solves {r['spread']}")
    left = [r for r in main if r["counted"] != "yes"]
    alone = [r for r in main if r["counted"] == "yes" and not r["h_paper"]]
    height = top + 14 + 420 + 50
    end = footnote(svg, ["solver/newmath/flow_check.csv, #1326"], None,
                   [f"No mark: {len(left)} of {len(main)} states without three solves that agree, {len(alone)} without a stored value", "numerical evidence"],
                   height, "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(end)
    if "check" in KW:
        with open(SVG, encoding="utf-8") as fh:
            same = fh.read() == (text if MUT is None else text.replace("<circle", "<ellipse", 1))
        print("flow_check.svg matches the CSV" if same else "flow_check.svg is out of date")
        return 0 if same else 1
    write(SVG, text)
    return 0


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    cmd = args.pop(0)
    if cmd == "solve":
        sys.exit(solve(*args[:5], args[5:]))
    if cmd == "run":
        sys.exit(run(*args))
    if cmd == "dd":
        sys.exit(dd(*args))
    if cmd == "table":
        sys.exit(table(*args))
    if cmd == "walk":
        sys.exit(walk(*args))
    if cmd == "ddcontrol":
        sys.exit(ddcontrol(*args))
    if cmd == "bump":
        sys.exit(bump(*args))
    if cmd == "stopped":
        sys.exit(stopped(*args))
    if cmd == "finer":
        sys.exit(finer(*args))
    if cmd == "differ":
        sys.exit(differ(*args))
    if cmd == "check":
        sys.exit(check())
    if cmd == "summary":
        sys.exit(report())
    if cmd == "plot":
        sys.exit(plot())
    sys.exit(f"unknown command {cmd}")
