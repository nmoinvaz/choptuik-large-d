#!/usr/bin/env python3
"""Newton's method from random starts for discretely self-similar solutions (notes/RANDOM_SEARCH_D4.md, #1326).

The solver is the crate solver/newmath/flow_random (cargo build --release there). A start is a random blend of stored
solutions of the flow program, drawn from its seed alone. Run from the repository's root:

  python3 solver/newmath/random_search4.py library RAW LIB          the stored solutions of RAW sampled into LIB/library.npz
  python3 solver/newmath/random_search4.py walk RAW LIB OUT [--to=12]   solutions 1 to 6 walked in D on the search grid; 1 if a
                                                                                period moves by 1e-4 or more from the given one
  python3 solver/newmath/random_search4.py run LIB OUT --name=NAME --target=D --seeds=A:B [--sign=plus] [--exclude=3]
                                                 [--procs=8] [--until=YYYY-MM-DDTHH:MM] (UTC)
                                                                                one line per start in OUT/NAME/results.csv;
                                                 -amp in NAME scales each stored field by h over its own h;
                                                 -fine in NAME drops Levenberg-Marquardt's coarser grid, -k30 gives
                                                 that grid 30 terms of the series in place of 20
  python3 solver/newmath/random_search4.py confirm LIB OUT [--procs=8]         converged states again, h moved both ways,
                                                                                on two finer grids
  python3 solver/newmath/random_search4.py known LIB OUT [--coarse|--k30] [--sign=plus] [--tmax=1800]
                                                 each known solution, its half period moved by 0.1 %
  python3 solver/newmath/random_search4.py near OUT                 the walked D 12 solutions, h moved by 0.1 %
  python3 solver/newmath/random_search4.py basin LIB OUT [--coarse] [--changes=0.01,0.05,0.15]
                                                 starts from each known solution's own field, h and the change off by
                                                 set amounts
  python3 solver/newmath/random_search4.py accept STATE [--sign=plus]          the acceptance test; exits 1 on rejection
  python3 solver/newmath/random_search4.py plant STATE OUT          STATE with H changed so that its residual is about 1e-6
  python3 solver/newmath/random_search4.py table OUT                from OUT: solver/newmath/random_search4.csv (the
                                                 starts), random_search4_counts.csv and random_search4_checks.csv
  python3 solver/newmath/random_search4.py check [--lib=LIB] [--mutate=seeds|counts|class]
                                                 each stored start drawn again from its seed, and the counts; 1 on a mismatch
  --bin=PROGRAM names the built solver (default solver/newmath/flow_random/target/release/flow_random).

RAW is a folder that holds the folders I1326-flow-low-mm5, I1326-flow-mm5, I1326-flow6-mm5, I1326-flow7-mm5 and
I1326-flowcheck-win2 of the second raw-data repository. Float64 and the solver's double-double; no np.longdouble.
Needs numpy.
"""
import csv
import glob
import hashlib
import io
import math
import os
import re
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

# a start's last digits, and so its hash, depend on the number of BLAS threads
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STARTS = os.path.join(HERE, "random_search4.csv")
COUNTS = os.path.join(HERE, "random_search4_counts.csv")
CHECKS = os.path.join(HERE, "random_search4_checks.csv")
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")
BIN = KW.get("bin", os.path.join(HERE, "flow_random", "target", "release", "flow_random"))

# the search grid, and the two finer grids that confirm a state
GRID = ["n0=14", "nn=18", "nf=14", "jn=4", "wn=0.3", "wf=0.4", "x1=0.2", "xs=0.4", "k=30", "fine=1.0"]
FINER = {"G2": ["n0=20", "nn=24", "nf=18", "k=40", "fine=0.7"], "G3": ["n0=24", "nn=28", "nf=20", "k=50", "fine=0.45"]}
PIECE = 0.2  # largest length of a piece

# half periods of the known solutions 1 to 6
KNOWN = {4: [1.7227262011139110, 3.8481542612571, 5.6624861727211, 7.5057595259359, 9.344083214, 11.1958627415036],
         12: [d / 2 for d in (2.389189, 2.902559, 3.396246, 3.881117, 4.361442, 4.839179)]}

# the stored solutions: (number, D, path under RAW). A path with {w} is walked in D from the entry before it.
FC = "I1326-flowcheck-win2/dd3/s{}_D{}.up24.sol"
F6 = "I1326-flow6-mm5"
ENTRIES = (
    [(1, 4, "I1326-flow-low-mm5/sol/s1_4_G2.txt")] + [(1, d, "{w}") for d in (4.5, 5, 5.5, 6, 6.5, 7, 7.5, 8)]
    + [(2, d, FC.format(2, t)) for d, t in ((4, "4"), (4.53125, "4.53125"), (5.03125, "5.03125"), (5.53125, "5.53125"), (5.93125, "5.93125"))]
    + [(2, d, "{w}") for d in (6.5, 7, 7.5, 8)]
    + [(3, d, FC.format(3, t)) for d, t in ((4, "4"), (4.5, "4.5"), (5, "5"), (5.6, "5.6"), (6, "6"), (6.4, "6.4"), (7, "7"), (7.6, "7.6"), (7.9, "7.9"))]
    + [(4, 4, "I1326-flow-mm5/sol/s4_4_G2.txt"), (4, 4.5, "I1326-flow-mm5/sol/s4_4.5_G2.txt"), (4, 5, "I1326-flow-mm5/sol/s4_5_G2.txt")]
    + [(4, d, F6 + "/s4flow/g2_%s.txt" % d) for d in (5.5, 6, 6.5, 7, 7.5, 8)]
    + [(5, 4, "I1326-flow-low-mm5/sol/s5_4_G2.txt"), (5, 4.5, "I1326-flow-low-mm5/sol/s5_4.5_G2.txt"), (5, 5, "I1326-flow-low-mm5/sol/s5_5_G2.txt"),
       (5, 5.6, "I1326-flow-mm5/sol/s5_5.6_G2.txt"), (5, 6, "I1326-flow-mm5/sol/s5_6_G2.txt"), (5, 6.5, "I1326-flow-mm5/sol/s5_6.5_G2.txt"),
       (5, 7, "I1326-flow-mm5/sol/s5_7_G2.txt"), (5, 7.5, "I1326-flow-mm5/sol/s5_7.5_G2.txt")]
    + [(6, 4, F6 + "/sol/s6_4_G3.txt"), (6, 4.5, F6 + "/sol/s6_4.5_G3.txt"), (6, 5, F6 + "/sol/s6_5_G3.txt"), (6, 5.5, F6 + "/walk/s6_5.5.txt"),
       (6, 6, F6 + "/sol/s6_6_G2.txt"), (6, 6.5, F6 + "/walk/s6_6.5.txt"), (6, 7, F6 + "/sol/s6_7_G2.txt"), (6, 7.5, F6 + "/walk/s6_7.5.txt"),
       (6, 8, F6 + "/walk/s6_8.txt")]
    + [(7, d, "I1326-flow7-mm5/sol/s7_%s_G1.txt" % d) for d in (6, 7, 8.0496)]
)
SAMPLES = 384
# Levenberg-Marquardt ahead of Newton on the search grid. COARSE first runs it on a coarser grid. Its 20 terms of the series
# at the cone are too few at D 12; K30 is the same grid with the search grid's 30
LM = ["lm=200"]
COARSE = LM + ["lmn0=10", "lmnn=12", "lmnf=10", "lmk=20"]
K30 = COARSE[:-1] + ["lmk=30"]
DEGREES = 3  # the change of a start: polynomials in X of degree 0 to 2. Degrees 3 and 4 collapse half of the starts at once


def run_solver(args, timeout=None):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1")
    p = subprocess.run([BIN] + args, capture_output=True, text=True, env=env, timeout=timeout)
    return p.returncode, p.stdout, p.stderr


def result(text):
    """the key=value pairs of the solver's last RESULT or RES line"""
    lines = [l for l in text.splitlines() if l.startswith(("RESULT", "RES "))]
    return dict(p.split("=", 1) for p in lines[-1].split()[1:]) if lines else {}


def header(path):
    with open(path, encoding="utf-8") as f:
        t = f.read().split(None, 8)
    return float(t[2]), float(t[4]), int(t[6])  # D - 2, h, pieces


def walk(raw, lib, out):
    """solutions 1 to 6 from their stored state of largest D up to --to (12), on the search grid"""
    to = float(KW.get("to", 12))
    folder = os.path.join(out, "walk_%g" % to)
    os.makedirs(folder, exist_ok=True)

    def one(n):
        d, path = [(d, p) for m, d, p in ENTRIES if m == n][-1]
        start = os.path.join(lib, "walk", "s%d_%s.txt" % (n, d)) if path == "{w}" else os.path.join(raw, path)
        largest = float(KW.get("step", 0.5))
        step, h, status = largest, header(start)[1], "none"
        while d < to - 1e-9 and step > 0.04:
            d1 = min(to, round(d + step, 5))
            state = os.path.join(folder, "s%d_%s.txt" % (n, d1))
            _, text, _ = run_solver(["solve", start, state, "d=%s" % d1, "tmax=900"] + GRID)
            r = result(text)
            status = r.get("status", "crash")
            print("walk s%d D %s: %s h %s, %s s" % (n, d1, status, r.get("h"), r.get("t")), flush=True)
            # a change of h faster than this is a jump to another solution's branch
            if status == "converged" and abs(float(r["h"]) / h - 1) > 0.2 * (d1 - d) + 1e-3:
                status = "jumped"
            if status == "converged":
                d, start, h = d1, state, float(r["h"])
                step = min(largest, 2 * step)
            else:
                step /= 2
        want = KNOWN[int(to)][n - 1] if to == int(to) and int(to) in KNOWN else float("nan")
        return [n, d, "%.12f" % h, "%.7f" % want, "%.2e" % (2 * (h - want)), status]

    with ThreadPoolExecutor(int(KW.get("procs", 8))) as pool:
        rows = list(pool.map(one, [int(v) for v in KW.get("only", "3,1,2,4,5,6").split(",")]))
    table_path = os.path.join(folder, "walk.csv")
    if os.path.exists(table_path):
        done = {r[0] for r in rows}
        rows += [[int(r["solution"]), float(r["D"]), r["h"], r["h_known"], r["period_error"], r["status"]]
                 for r in read_rows(table_path) if int(r["solution"]) not in done]
    with open(table_path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["solution", "D", "h", "h_known", "period_error", "status"])
        w.writerows(sorted(rows))
    bad = sum(not (r[1] == to and abs(float(r[4])) < 1e-4) for r in rows)
    for r in sorted(rows):
        print("solution %s at D %s: h %s, period off by %s" % (r[0], r[1], r[2], r[4]))
    print("%d of %d hold their period at D %g" % (len(rows) - bad, len(rows), to))
    return bad


def library(raw, lib):
    os.makedirs(os.path.join(lib, "walk"), exist_ok=True)
    os.makedirs(os.path.join(lib, "sample"), exist_ok=True)
    paths, last = [], {}
    for n, d, p in ENTRIES:
        if p == "{w}":
            out = os.path.join(lib, "walk", "s%d_%s.txt" % (n, d))
            d0 = next(v for m, v, _ in reversed(paths) if m == n)
            start = last[n]
            for i in range(1, math.ceil((d - d0) / 0.2 - 1e-9) + 1):
                to = min(d, round(d0 + 0.2 * i, 5))
                step = out if to == d else os.path.join(lib, "walk", "s%d_%s.txt" % (n, to))
                if not os.path.exists(step):
                    code, text, err = run_solver(["solve", start, step, "d=%s" % to, "tmax=900"] + GRID)
                    r = result(text)
                    print("walk s%d D %s: %s h %s" % (n, to, r.get("status"), r.get("h")), flush=True)
                    if r.get("status") != "converged":
                        os.replace(step, step + ".failed") if os.path.exists(step) else None
                        sys.exit("walk failed " + err)
                start = step
            path = out
        else:
            path = os.path.join(raw, p)
        last[n] = path
        paths.append((n, d, path))

    def one(e):
        n, d, path = e
        out = os.path.join(lib, "sample", "s%d_%s.txt" % (n, d))
        if not os.path.exists(out):
            code, _, err = run_solver(["sample", path, out, "n=%d" % SAMPLES] + [g for g in GRID if not g.startswith("fine")])
            if code:
                sys.exit("sample %s: %s" % (path, err))
        return out

    with ThreadPoolExecutor(int(KW.get("procs", 8))) as pool:
        samples = list(pool.map(one, paths))
    store = {}
    x = None
    for (n, d, _), out in zip(paths, samples):
        with open(out, encoding="utf-8") as f:
            head = f.readline().split()
            x = np.array(f.readline().split(), float)
            a = np.array([l.split() for l in f], float)
        if not abs(float(head[0]) + 2 - d) < 1e-9:
            sys.exit("%s: D %s, wanted %s" % (out, float(head[0]) + 2, d))
        key = "s%d_%s" % (n, d)
        store[key + "_h"] = float(head[1])
        store[key] = a[:, 1:]
        store[key + "_p0"] = a[:, 0]
        print("library %s: h %.6f, largest |H| %.3f" % (key, float(head[1]), np.abs(a[:, 1:]).max()))
    store["x"] = x
    np.savez_compressed(os.path.join(lib, "library.npz"), **store)
    print("%d entries" % len(paths))


def odd_series(values):
    """coefficients c_k, k odd, of H(s) = Re sum c_k exp(i pi k s / h), from equal samples over [0, h)"""
    full = np.concatenate([values, -values])
    n = len(values)
    c = np.fft.rfft(full, axis=0) / n
    return c[1:n:2]


def at(c, h, s):
    k = np.arange(len(c)) * 2 + 1
    e = np.exp(1j * math.pi * np.outer(s, k) / h)
    return (e @ c).real


class Library:
    def __init__(self, lib):
        z = np.load(os.path.join(lib, "library.npz"))
        self.x = z["x"]
        self.entries = {}
        for n, d, _ in ENTRIES:
            key = "s%d_%s" % (n, d)
            h = float(z[key + "_h"])
            c = odd_series(z[key])
            # the clock at which the field's rate at the center goes through zero upward
            p = odd_series(z[key + "_p0"][:, None])
            t = np.linspace(0, 2 * h, 4001)
            v = at(p, h, t)[:, 0]
            i = np.flatnonzero((v[:-1] <= 0) & (v[1:] > 0))[0]
            zero = t[i] - v[i] * (t[i + 1] - t[i]) / (v[i + 1] - v[i])
            self.entries[(n, d)] = (h, c, zero)


def draw(seed, target, sign, exclude):
    """what a seed fixes before any stored value is read"""
    rng = np.random.default_rng([seed, int(round(100 * target)), 1 if sign == "plus" else 0])
    h = rng.uniform(0.5, 12.0)
    keys = [(n, d) for n, d, _ in ENTRIES if n not in exclude]
    numbers = sorted({n for n, _ in keys})
    members = []
    for _ in range(int(rng.integers(1, 4))):
        n = int(rng.choice(numbers))
        ds = [d for m, d in keys if m == n]
        members.append((n, ds[int(rng.integers(len(ds)))]))
    w = rng.dirichlet(np.ones(len(members)))
    shift = rng.uniform(0, 2)
    eps = rng.uniform(0.01, 0.3)
    noise = rng.standard_normal((2, DEGREES, 4))
    return h, members, w, shift, eps, noise


def describe(members, w):
    return "+".join("%.3f*s%d@%s" % (a, n, d) for a, (n, d) in zip(w, members))


def make_start(lib, seed, target, sign, exclude, path, h_fix=None, members_fix=None, eps_fix=None, moved=1.0, amp=False):
    """write the start of a seed and return its table entries; moved changes the half period in the file alone"""
    h, members, w, shift, eps, noise = draw(seed, target, sign, exclude)
    if h_fix is not None:
        h, members, w, shift, eps = h_fix, members_fix, np.ones(1), 0.0, eps_fix
    pieces = max(4, math.ceil(h / PIECE))
    x = lib.x
    t = h * np.arange(pieces) / pieces
    s = t / h
    sig = s * s * (3 - 2 * s)
    flip = 1.0 if sign == "plus" else -1.0

    def blend(times):
        total = 0.0
        for a, key in zip(w, members):
            hi, c, zero = lib.entries[key]
            total = total + a * (h / hi if amp else 1.0) * at(c, hi, zero + shift * h + times)
        return total

    u = (1 - sig)[:, None] * blend(t) + flip * sig[:, None] * blend(t - h)
    m1 = len(x)
    k = u.shape[1] - m1 - 1
    # a smooth change: Chebyshev polynomials of 2X - 1, times the first harmonics that keep the closing sign
    shifted = []
    for p in range(DEGREES):
        c = np.polynomial.chebyshev.cheb2poly(np.eye(DEGREES)[p])
        q = np.polynomial.Polynomial(c)(np.polynomial.Polynomial([-1.0, 2.0])).coef
        shifted.append(np.pad(q, (0, DEGREES - len(q))))
    powers = np.arange(DEGREES)
    at_points = x[:, None] ** powers
    in_series = np.array([(powers * 0.4) ** j / math.factorial(j) for j in range(k + 1)])
    basis = np.vstack([at_points, in_series])  # unknowns x powers of X
    harmonics = np.arange(4) * 2 + (0 if sign == "plus" else 1)
    phase = math.pi * np.outer(s, harmonics)
    coef = np.array(shifted).T  # powers x chebyshev
    delta = (np.cos(phase) @ noise[0].T + np.sin(phase) @ noise[1].T) @ coef.T @ basis.T
    delta *= eps * np.abs(u).max() / np.abs(delta[:, :m1]).max()
    u = u + delta
    text = io.StringIO()
    text.write("flow 1\n%r 0e0\n%r 0e0 %d\n" % (float(target - 2), float(h * moved), pieces))
    text.write("14 18 14 4 3e-1 4e-1 2e-1 4e-1 30\n")
    for row in u:
        text.write("28 %d\n" % len(row))
        text.write("".join("%.12e 0e0\n" % v for v in row))
    text = text.getvalue()
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    return {"h0": "%.12f" % h, "eps": "%.4f" % eps, "members": describe(members, w),
            "hash": hashlib.sha256(text.encode()).hexdigest()[:16]}


def classify(r, target, sign):
    if r.get("status") != "converged":
        return r.get("status", "crash")
    h, sub, half = float(r["h"]), int(r["sub"]), int(r["half"])
    known = KNOWN.get(target, [])
    if sign == "plus":
        # with the sign kept, a sign changing solution of half period h_k returns first after 2 h_k
        bases = [(h / q, q) for q in sorted({2 * sub, max(half, 1), 2}, reverse=True)]
    else:
        bases = [(h / sub, sub)]
    for base, q in bases:
        for i, hk in enumerate(known):
            if abs(base - hk) < 2e-3:
                times = q // 2 if sign == "plus" else q
                return "known%d" % (i + 1) + ("x%d" % times if times > 1 else "")
    return "candidate"


FIELDS = ["run", "target", "sign", "exclude", "seed", "h0", "eps", "members", "hash", "status", "h", "it", "res", "step",
          "field", "sub", "half", "seconds", "class"]


def run(lib_dir, out):
    lib = Library(lib_dir)
    name, target, sign = KW["name"], float(KW.get("target", 4)), KW.get("sign", "minus")
    target = int(target) if target == int(target) else target
    exclude = tuple(int(v) for v in KW.get("exclude", "").split(",") if v)
    a, b = (int(v) for v in KW["seeds"].split(":"))
    folder = os.path.join(out, name)
    os.makedirs(os.path.join(folder, "sol"), exist_ok=True)
    os.makedirs(os.path.join(folder, "start"), exist_ok=True)
    table = os.path.join(folder, "results.csv")
    amp = "amp" in name.split("-")
    stages = LM if "fine" in name.split("-") else K30 if "k30" in name.split("-") else COARSE
    done = set()
    if os.path.exists(table):
        with open(table, encoding="utf-8") as f:
            done = {int(r["seed"]) for r in csv.DictReader(f)}
    else:
        with open(table, "w", encoding="utf-8", newline="") as f:
            csv.writer(f, lineterminator="\n").writerow(FIELDS)
    until = None
    if "until" in KW:
        until = time.mktime(time.strptime(KW["until"], "%Y-%m-%dT%H:%M")) - time.timezone
    stop = os.path.join(out, "stop")

    def one(seed):
        if seed in done or os.path.exists(stop) or (until and time.time() > until):
            return
        # one scratch start and one scratch state per worker, overwritten; only a converged state keeps a file of its own
        slot = threading.current_thread().name.replace(":", "_")
        start = os.path.join(folder, "start", slot + ".start")
        sol = os.path.join(folder, "start", slot + ".state")
        row = make_start(lib, seed, target, sign, exclude, start, amp=amp)
        t0 = time.time()
        try:
            limit = float(KW.get("tmax", 300))
            args = ["solve", start, sol, "sign=" + sign, "it=" + KW.get("it", "40"), "tmax=%g" % limit]
            code, text, err = run_solver(args + GRID + stages, timeout=3 * limit)
            r = result(text)
            if not r:
                r = {"status": "crash"}
                with open(os.path.join(folder, "crash_%d.log" % seed), "w", encoding="utf-8") as f:
                    f.write(text + err)
        except subprocess.TimeoutExpired:
            r = {"status": "time"}
        row.update(run=name, target=target, sign=sign, exclude=" ".join(map(str, exclude)), seed=seed, seconds="%.1f" % (time.time() - t0))
        for key in ("status", "h", "it", "res", "step", "field", "sub", "half"):
            row[key] = r.get(key, "")
        row["class"] = classify(r, target, sign)
        if r.get("status") == "converged":
            os.replace(sol, os.path.join(folder, "sol", "%d.txt" % seed))
        line = io.StringIO()
        csv.DictWriter(line, FIELDS, lineterminator="\n").writerow(row)
        with open(table, "a", encoding="utf-8", newline="") as f:
            f.write(line.getvalue())

    with ThreadPoolExecutor(int(KW.get("procs", 8))) as pool:
        list(pool.map(one, range(a, b)))
    rows = read_rows(table)
    count = {}
    for r in rows:
        count[r["class"]] = count.get(r["class"], 0) + 1
    print("%s: %d starts %s" % (name, len(rows), dict(sorted(count.items()))))


def read_rows(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def accept(state, sign="minus", residual=1e-8, correction=1e-5):
    code, text, err = run_solver(["res", state, "sign=" + sign])
    r = result(text)
    if not r:
        print("reject: the state cannot be read: " + err.strip()[-200:])
        return False
    ok = float(r["residual"]) <= residual and float(r["correction"]) <= correction and float(r["field"]) > 0.02
    print("%s: residual %s (bar %.0e), correction %s (bar %.0e), field %s" % ("accept" if ok else "reject", r["residual"], residual, r["correction"], correction, r["field"]))
    return ok


def plant(state, out):
    """change H at the points of the first piece by a smooth bump until the residual is near 1e-6"""
    with open(state, encoding="utf-8") as f:
        lines = f.read().split("\n")
    first = 4  # the first piece's header line
    mm = int(lines[first].split()[1])
    size = 2e-7
    for _ in range(8):
        new = list(lines)
        for i in range(mm - 31):
            hi, lo = new[first + 1 + i].split()
            z = i / (mm - 32)
            new[first + 1 + i] = "%.17e %s" % (float(hi) + size * math.sin(math.pi * z) ** 2, lo)
        with open(out, "w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(new))
        _, text, _ = run_solver(["res", out])
        res = float(result(text)["residual"])
        if 5e-7 < res < 2e-6:
            break
        size *= 1e-6 / res
    print("planted: residual %.2e with H changed by %.2e" % (res, size))


def known(lib_dir, out):
    """each known solution at D 4 from its library entry, h moved by 0.1 % both ways; with --sign=plus over twice the time"""
    lib = Library(lib_dir)
    sign = KW.get("sign", "minus")
    chain = "coarse" if "coarse" in KW else "k30" if "k30" in KW else "fine"
    folder = os.path.join(out, "known_" + sign + ("" if chain == "coarse" else "_" + chain))
    stages = {"coarse": COARSE, "k30": K30, "fine": LM}[chain]
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, "known.csv")
    if not os.path.exists(path):
        with open(path, "w", encoding="utf-8", newline="") as f:
            csv.writer(f, lineterminator="\n").writerow(
                ["solution", "sign", "moved", "h_known", "h", "period_error", "status", "res", "sub", "half", "seconds"])
    done = {(int(r["solution"]), float(r["moved"])) for r in read_rows(path)}
    only = [int(v) for v in KW.get("only", "1,2,3,4,5,6").split(",")]
    jobs = [(n, f) for n in only for f in (1.001, 0.999) if (n, f) not in done]

    def one(job):
        n, factor = job
        hk = KNOWN[4][n - 1] * (2 if sign == "plus" else 1)
        tag = os.path.join(folder, "s%d_%s" % (n, factor))
        make_start(lib, n, 4, sign, (), tag + ".start", h_fix=hk, members_fix=[(n, 4)], eps_fix=1e-9, moved=factor)
        args = ["solve", tag + ".start", tag + ".txt", "sign=" + sign, "it=30", "tmax=%s" % KW.get("tmax", "1800")]
        code, text, err = run_solver(args + stages + GRID + ["hmax=30"])
        with open(tag + ".log", "w", encoding="utf-8") as f:
            f.write(text + err)
        r = result(text)
        gap = 2 * (float(r.get("h", "nan")) - hk)
        with open(path, "a", encoding="utf-8", newline="") as f:
            csv.writer(f, lineterminator="\n").writerow([n, sign, factor, "%.12f" % hk, r.get("h"), "%.2e" % gap,
                                                          r.get("status"), r.get("res"), r.get("sub"), r.get("half"), r.get("t")])
        print("solution %d x %s: %s h %s, period off by %.2e, sub %s half %s, %s s"
              % (n, factor, r.get("status"), r.get("h"), gap, r.get("sub"), r.get("half"), r.get("t")), flush=True)

    with ThreadPoolExecutor(int(KW.get("procs", 8))) as pool:
        list(pool.map(one, jobs))
    rows = read_rows(path)
    bad = sum(not (r["status"] == "converged" and abs(float(r["period_error"])) < 2e-4) for r in rows)
    print("%d of %d starts return" % (len(rows) - bad, len(rows)))
    return bad


def basin(lib_dir, out):
    """how far from each known solution a start may lie: its own field at D 4, h and the smooth change off by set amounts"""
    lib = Library(lib_dir)
    folder = os.path.join(out, "basin" if "coarse" in KW else "basin_fine")
    stages = COARSE if "coarse" in KW else LM
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, "basin.csv")
    if not os.path.exists(path):
        with open(path, "w", encoding="utf-8", newline="") as f:
            csv.writer(f, lineterminator="\n").writerow(["solution", "h_factor", "change", "status", "h", "class", "res", "seconds"])
    done = {(int(r["solution"]), float(r["h_factor"]), float(r["change"])) for r in read_rows(path)}
    changes = [float(v) for v in KW.get("changes", "0.01,0.05,0.15").split(",")]
    jobs = [(n, f, e) for e in changes for f in (1.0, 1.03, 1.1) for n in range(1, 7) if (n, f, e) not in done]

    def one(job):
        n, factor, eps = job
        tag = os.path.join(folder, "s%d_%g_%g" % (n, factor, eps))
        seed = 100 * n + int(round(100 * factor))
        make_start(lib, seed, 4, "minus", (), tag + ".start", h_fix=KNOWN[4][n - 1] * factor, members_fix=[(n, 4)], eps_fix=eps)
        try:
            _, text, _ = run_solver(["solve", tag + ".start", tag + ".txt", "it=40", "tmax=%s" % KW.get("tmax", "300")] + GRID + stages, timeout=3000)
        except subprocess.TimeoutExpired:
            text = ""
        r = result(text) or {"status": "time"}
        print("solution %d h x %g change %g: %s h %s, %s s" % (n, factor, eps, r["status"], r.get("h"), r.get("t")), flush=True)
        with open(path, "a", encoding="utf-8", newline="") as f:
            csv.writer(f, lineterminator="\n").writerow(
                [n, factor, eps, r["status"], r.get("h", ""), classify(r, 4, "minus"), r.get("res", ""), r.get("t", "")])

    with ThreadPoolExecutor(int(KW.get("procs", 8))) as pool:
        list(pool.map(one, jobs))
    rows = read_rows(path)
    for n in range(1, 7):
        mine = [r for r in rows if int(r["solution"]) == n]
        print("solution %d: %d of %d starts reach it" % (n, sum(r["class"] == "known%d" % n for r in mine), len(mine)))


def near(out):
    """the walked solutions at D 12, h moved by 0.1 %, through each chain of the search and through Newton alone"""
    folder = os.path.join(out, "near_12")
    os.makedirs(folder, exist_ok=True)
    chains = {"newton": [], "lm": LM, "coarse": COARSE, "k30": K30}
    jobs = [(n, c) for n in (1, 2, 3, 5) for c in chains]

    def one(job):
        n, chain = job
        tag = os.path.join(folder, "s%d_%s" % (n, chain))
        moved(os.path.join(out, "walk_12", "s%d_12.0.txt" % n), tag + ".start", 1.001)
        _, text, _ = run_solver(["solve", tag + ".start", tag + ".txt", "it=40", "tmax=300"] + GRID + chains[chain], timeout=900)
        r = result(text) or {"status": "time"}
        return [n, chain, r["status"], r.get("h", ""), "%.7f" % KNOWN[12][n - 1], r.get("res", "")]

    with ThreadPoolExecutor(int(KW.get("procs", 8))) as pool:
        rows = list(pool.map(one, jobs))
    with open(os.path.join(folder, "near.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["solution", "chain", "status", "h", "h_known", "res"])
        w.writerows(rows)
    for r in rows:
        print("solution %d, %s: %s h %s (given %s), residual %s" % tuple(r))


def moved(state, out, factor):
    """the same state with the half period times factor"""
    with open(state, encoding="utf-8") as f:
        lines = f.read().split("\n")
    hi, lo, pieces = lines[2].split()
    lines[2] = "%.17e %s %s" % (float(hi) * factor, lo, pieces)
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines))


def drift(state, sign):
    """how far h moves per unit of residual"""
    _, text, _ = run_solver(["drift", state, "sign=" + sign], timeout=3000)
    m = re.search(r"per_residual=(\S+) condensed=(\S+)", text)
    return (m.group(1), m.group(2)) if m else ("", "")


def confirm(lib_dir, out):
    """every converged candidate and one state of each known class, from h moved 0.1 % both ways on two finer grids"""
    picks, seen = [], {}
    for table in sorted(glob.glob(os.path.join(out, "*", "results.csv"))):
        for r in read_rows(table):
            if r["status"] != "converged":
                continue
            kind = (r["target"], r["sign"], r["class"])
            seen[kind] = seen.get(kind, 0) + 1
            if r["class"] == "candidate" or seen[kind] == 1:
                picks.append((os.path.join(os.path.dirname(table), "sol", r["seed"] + ".txt"), r))
    folder = os.path.join(out, "confirm")
    os.makedirs(folder, exist_ok=True)

    def one(job):
        (state, r), factor = job
        tag = os.path.join(folder, "%s_%s_%s" % (r["run"], r["seed"], factor))
        row = {"run": r["run"], "seed": r["seed"], "target": r["target"], "sign": r["sign"], "class": r["class"], "h": r["h"],
               "moved": factor}
        prev = tag + "_start.txt"
        moved(state, prev, factor)
        for g, keys in FINER.items():
            name = tag + "_" + g + ".txt"
            try:
                _, text, _ = run_solver(["solve", prev, name, "sign=" + r["sign"], "it=40", "tmax=1500", "hmax=30"] + keys,
                                        timeout=4500)
            except subprocess.TimeoutExpired:
                text = ""
            v = result(text)
            row[g + "_status"], row[g + "_h"], row[g + "_res"] = v.get("status", "time"), v.get("h", ""), v.get("res", "")
            if v.get("status") != "converged":
                break
            prev = name
        ok = all(row.get(g + "_status") == "converged" and abs(float(row[g + "_h"]) - float(r["h"])) < 1e-3 for g in FINER)
        if ok:
            row["drift"], row["drift_condensed"] = drift(prev, r["sign"])
        row["verdict"] = "holds" if ok else "rejected"
        print("%s seed %s %s h %s from x %s: %s" % (r["run"], r["seed"], r["class"], r["h"], factor, row["verdict"]),
              flush=True)
        return row

    with ThreadPoolExecutor(int(KW.get("procs", 8))) as pool:
        rows = list(pool.map(one, [(pick, f) for pick in picks for f in (1.001, 0.999)]))
    fields = ["run", "seed", "target", "sign", "class", "h", "moved", "G2_status", "G2_h", "G2_res", "G3_status", "G3_h",
              "G3_res", "drift", "drift_condensed", "verdict"]
    with open(os.path.join(folder, "confirm.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)
    print("%d starts hold, %d rejected" % (sum(r["verdict"] == "holds" for r in rows), sum(r["verdict"] != "holds" for r in rows)))


def counts(rows):
    out = {}
    for r in rows:
        key = (r["run"], r["target"], r["sign"])
        out.setdefault(key, {})
        out[key][r["class"]] = out[key].get(r["class"], 0) + 1
    lines = [["run", "target", "sign", "starts", "class", "count"]]
    for key, c in out.items():
        total = sum(c.values())
        for k in sorted(c):
            lines.append([*key, str(total), k, str(c[k])])
    return lines


def table(out):
    """the starts of every run, their counts, and the checks: the known solutions and the confirmations"""
    checks = [["check", "solution", "sign", "moved", "h", "status", "res", "detail"]]
    for path in sorted(glob.glob(os.path.join(out, "known_*", "known.csv"))):
        for r in read_rows(path):
            chain = os.path.basename(os.path.dirname(path)).split("_")[2:] or ["coarse"]
            checks.append(["known " + chain[0], r["solution"], r["sign"], r["moved"], r["h"], r["status"], r["res"],
                           "period off by " + r["period_error"]])
    for path in sorted(glob.glob(os.path.join(out, "basin*", "basin.csv"))):
        for r in read_rows(path):
            checks.append(["basin" if "_fine" in path else "basin coarse", r["solution"], "minus", r["h_factor"], r["h"], r["status"], r["res"],
                           "change %s, %s" % (r["change"], r["class"])])
    for path in sorted(glob.glob(os.path.join(out, "near_12", "near.csv"))):
        for r in read_rows(path):
            checks.append(["near D 12 " + r["chain"], r["solution"], "minus", "1.001", r["h"], r["status"], r["res"],
                           "half the given period " + r["h_known"]])
    for path in sorted(glob.glob(os.path.join(out, "walk_*", "walk.csv"))):
        for r in read_rows(path):
            checks.append(["walk", r["solution"], "minus", "", r["h"], r["status"], "",
                           "D %s, period off by %s" % (r["D"], r["period_error"])])
    for path in sorted(glob.glob(os.path.join(out, "confirm", "confirm.csv"))):
        for r in read_rows(path):
            for g in FINER:
                detail = "%s, seed %s of run %s" % (r["class"], r["seed"], r["run"])
                if g == "G3" and r["drift"]:
                    detail += ", h per unit residual %s (condensed solve %s)" % (r["drift"], r["drift_condensed"])
                checks.append(["confirm " + g, r["class"], r["sign"], r["moved"], r[g + "_h"], r[g + "_status"], r[g + "_res"],
                               detail])
    with open(CHECKS, "w", encoding="utf-8", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(checks)
    rows = []
    for path in sorted(glob.glob(os.path.join(out, "*", "results.csv"))):
        rows += sorted(read_rows(path), key=lambda r: int(r["seed"]))
    with open(STARTS, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with open(COUNTS, "w", encoding="utf-8", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(counts(rows))
    print("%d starts" % len(rows))


def check():
    rows = read_rows(STARTS)
    bad = []
    lib = Library(KW["lib"]) if "lib" in KW else None
    tmp = os.path.join(os.environ.get("TEMP", "/tmp"), "random_search4_check_%d.txt" % os.getpid())
    for i, r in enumerate(rows):
        seed = int(r["seed"]) + (1 if MUT == "seeds" else 0)
        target = float(r["target"])
        exclude = tuple(int(v) for v in r["exclude"].split())
        h, members, w, _, eps, _ = draw(seed, target, r["sign"], exclude)
        if ("%.12f" % h, "%.4f" % eps, describe(members, w)) != (r["h0"], r["eps"], r["members"]):
            bad.append("%s seed %s: the start differs from its seed's" % (r["run"], r["seed"]))
        elif lib is not None and i % int(KW.get("every", 97)) == 0:
            t = int(target) if target == int(target) else target
            if make_start(lib, seed, t, r["sign"], exclude, tmp, amp="amp" in r["run"].split("-"))["hash"] != r["hash"]:
                bad.append("%s seed %s: the hash differs" % (r["run"], r["seed"]))
    stored = read_rows(COUNTS)
    fresh = counts(rows)
    if MUT == "counts":
        fresh[1][5] = str(int(fresh[1][5]) + 1)
    if [list(r.values()) for r in stored] != fresh[1:]:
        bad.append("random_search4_counts.csv differs from the counts of random_search4.csv")
    for r in rows:
        v = dict(r)
        if MUT == "class" and v["status"] == "converged":
            v["h"] = str(float(v["h"]) + 0.01)
        t = float(v["target"])
        if classify(v, int(t) if t == int(t) else t, v["sign"]) != r["class"]:
            bad.append("%s seed %s: class %s does not follow from h" % (r["run"], r["seed"], r["class"]))
    for line in bad[:10]:
        print(line)
    print("%d starts, %d mismatches" % (len(rows), len(bad)))
    return 1 if bad else 0


def main():
    cmd = ARGS[0]
    if cmd == "library":
        library(ARGS[1], ARGS[2])
    elif cmd == "walk":
        sys.exit(1 if walk(ARGS[1], ARGS[2], ARGS[3]) else 0)
    elif cmd == "near":
        near(ARGS[1])
    elif cmd == "basin":
        basin(ARGS[1], ARGS[2])
    elif cmd == "run":
        run(ARGS[1], ARGS[2])
    elif cmd == "confirm":
        confirm(ARGS[1], ARGS[2])
    elif cmd == "known":
        sys.exit(1 if known(ARGS[1], ARGS[2]) else 0)
    elif cmd == "accept":
        sys.exit(0 if accept(ARGS[1], KW.get("sign", "minus")) else 1)
    elif cmd == "plant":
        plant(ARGS[1], ARGS[2])
    elif cmd == "table":
        table(ARGS[1])
    elif cmd == "check":
        sys.exit(check())
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
