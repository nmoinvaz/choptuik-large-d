#!/usr/bin/env python3
"""tune_three.py: reach a DSS solution of D = 4 in a collapse by tuning a few numbers of smooth data (#1331; notes/TUNE_THREE.md).

Run from the repository's root as `python3 solver/newmath/tune_three.py CMD ...` with the flow_cascade binary built.  --raw=DIR is the
folder I1331-cascade_dd-dh610 of the raw-data repository (pol/s1.txt, s2.txt, .txt.fr, .mono) and --out=DIR the folder for the runs.

The data at the start are H(X) = (1 + p1) (H*(X) + eps S(X)) + p2 B2(X) + p3 B3(X) + a v(X), with H* the stored solution on one
null slice, S a fixed shape (--shape: gC_W, a Gaussian at X = 0.C of width 0.W, or cosK), B2 and B3 two more Gaussians (--knobs), and v the end-point mode (it only moves where the
collapse ends, as the overall width of the data does).  Newton's method on the tuned numbers and a makes the chosen mode amplitudes vanish at a clock T, which
is then moved out stage by stage.

  prep   --raw=DIR --out=DIR                    mode matrices and left vectors at every piece of the half period, both solutions
  solve  NAME [--from=NAME2]: the start is NAME2's last stage, and the stages up to its clock are left out
  solve  NAME --sol=2 --shape=S --eps=E --nk=3 [--knobs=strength,g4_15,g5_20] [--modes=0,1,2] --T=24,48,..
                                                nk tuned numbers (the first of the knobs, strength or a Gaussian, B2, B3) cancel
                                                the modes given;
                                                T counts pieces, 24 to a half period.  Writes OUT/NAME.json
  ramp   NAME --from=NAME2[,NAME3] --T=6 --to=E1,E2 [--step=D]
                                                the solve at T carried from the sources' eps to larger ones; writes OUT/NAME_E.json
                                                at each E and OUT/NAME_last.json at every size solved
  --clock=motion reads the amplitudes where the difference has no part along the motion, not at the nearest point (the earlier runs did)
  curve  NAME [--smax=S]                        one run of the last solved data, writes OUT/NAME.curve.csv (distance against clock)
  rates  NAME --csv=FILE [--sets=..]            the three rates at which small changes of a tuned run's data grow;
                                                (data/tune_three_rates.csv,
                                                data/tune_three_rates_tri.csv); --mutate=mode compares each with another mode's rate
  precision NAME --d=D1,D2 --csv=FILE           the clock of leaving with the first number moved off by each D
                                                (data/tune_three_precision.csv)
  spacing --csv=FILE --out=DIR [--mutate=mode]  checks the precision table against the fastest mode's rate
  leave  NAME ... --csv=FILE                    the three growing modes along each tuned run, and the rate at which it leaves
                                                (data/tune_three_leave.csv); --mutate=mode compares with another mode's rate
  best   NAME --csv=FILE [--offsets=..]         whether some other value of one or two numbers stays longer than the tuned one
                                                (data/tune_three_best_one.csv, data/tune_three_best_two.csv,
                                                data/tune_three_best5_one.csv, data/tune_three_best5_two.csv)
  full   NAME --shape=S --eps=E1,.. --p=E:p;E:p --csv=FILE
                                                Newton on all numbers with the response measured at every step, and its singular
                                                values (data/tune_three_gauss.csv)
  shapes NAME ... --runs=FILE --csv=FILE        which three shapes can be the tuned ones, to first order (data/tune_three_shapes.csv);
                                                --mutate=mode cancels a decaying mode in place of the third
  summary NAME ... --csv=FILE                   each run's distance from the solution at the start and the clock at which it leaves
  table  NAME:LABEL ... --out=DIR --csv=FILE    gathers the curves into FILE (data/tune_three_distance.csv,
                                                data/tune_three_same.csv)
"""
import csv
import itertools
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, getcontext

import mpmath as mp
import numpy as np

getcontext().prec = 40
HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("CASCADE_DD_BIN", os.path.join(HERE, "flow_cascade/target/release/flow_cascade"))
PIECES = 24
PROCS = int(os.environ.get("TUNE_PROCS", "5"))
SOLS = {1: dict(h=1.7227262011139106, aim=1, phys=[0], nkeep=4), 2: dict(h=3.848154261257079, aim=3, phys=[0, 1, 2], nkeep=6)}
# name: (centre, width) of a Gaussian in X
BUMPS = {f"g{c}_{w}": (f"0.{c}", f"0.{w}") for c in "012345678" for w in ("10", "15", "20", "25", "30", "50")}
KNOBS = "strength,g4_15,g5_20"


CLOCK = "nearest"  # the clock at which the amplitudes of solution 2 are read; --clock=motion for the other one


def opt(args, name, default=None):
    for a in args:
        if a.startswith("--" + name + "="):
            return a.split("=", 1)[1]
    return default


def env():
    return dict(os.environ, RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")


class State:
    """the pieces of a stored solution: grid number, unknowns and the values as hi + lo rounded to f64"""

    def __init__(self, path):
        t = open(path).read().split()
        self.spec = t[2:16]
        n, i = int(t[6]), 16
        self.grid, self.u = [], []
        for _ in range(n):
            j, mm = int(t[i]), int(t[i + 1])
            self.grid.append(j)
            self.u.append(np.array(t[i + 2 : i + 2 + 2 * mm], float).reshape(mm, 2).sum(1))
            i += 2 + 2 * mm


def nodes(j):
    """the points of X on grid j of the stored solutions"""
    keys = "d=4 n0=28 nn=36 nf=26 jn=4 wn=0.3 wf=0.4 x1=0.2 xs=0.4 k=64".split()
    p = subprocess.run([BIN, "grid", f"j={j}", *keys], capture_output=True, text=True, check=True, env=env())
    t = p.stdout.split("\n", 1)[1].split()
    return [mp.mpf(v) for v in t[2:]]


def shape_function(name):
    """gC_W, a Gaussian at X = 0.C of width 0.W, cosK for cos(K X), or a first shape with others added at weights, as in g0_10+-0.4*g4_50"""
    if "+" in name:
        first, *rest = name.split("+")
        terms = [(mp.mpf(1), shape_function(first))] + [(mp.mpf(w), shape_function(n)) for w, n in (r.split("*") for r in rest)]
        return lambda X: sum(w * f(X) for w, f in terms)
    if name.startswith("cos"):
        return lambda X: mp.cos(int(name[3:]) * X)
    c, w = (mp.mpf(v) for v in BUMPS[name])
    return lambda X: mp.exp(-(((X - c) / w) ** 2))


def shape_vector(f, x, mm):
    """values of f at the points, then the coefficients of f in (ln X / 0.4)^k"""
    with mp.workdps(40):
        b = [c * mp.mpf("0.4") ** k for k, c in enumerate(mp.taylor(lambda y: f(mp.e**y), 0, mm - len(x) - 1))]
        return np.array([float(f(v)) for v in x] + [float(c) for c in b])


def cmd_prep(args):
    raw, out = opt(args, "raw"), opt(args, "out")
    for k, c in SOLS.items():
        d = os.path.join(out, f"s{k}")
        os.makedirs(d, exist_ok=True)
        state = os.path.join(raw, "pol", f"s{k}.txt")
        e = dict(os.environ, RAYON_NUM_THREADS=str(PROCS))
        subprocess.run(["nice", "-n", "10", BIN, "modes", state, os.path.join(d, "m.mono"), "pieces=1"], check=True, env=e)
        r = subprocess.run(
            [sys.executable, os.path.join(HERE, "cascade_dd.py"), "modes", os.path.join(d, "m"), os.path.join(d, "modes.npz"), f"--h={c['h']}", f"--nkeep={c['nkeep']}"],
            capture_output=True,
            text=True,
        )
        print(r.stdout, end="")
        z = np.load(os.path.join(d, "modes.npz"))
        st = State(state)
        mult, w = z["mult"], z["l"].copy()
        maps = [np.fromfile(os.path.join(d, f"m.mono.j{j}")).reshape(len(st.u[(j + 1) % PIECES]), len(st.u[j])) for j in range(PIECES)]
        P = np.eye(len(st.u[0]))
        for M in maps:
            P = M @ P
        ev, V = np.linalg.eig(P.T)
        i0 = int(np.argmin(np.abs(ev + 1)))  # the motion along the solution: H(s + h) = -H(s)
        n = np.real(V[:, i0])
        print(f"solution {k}: multiplier of the motion along the solution {ev[i0].real:.12f}")
        left, motion = {}, {}
        for j in range(PIECES - 1, -1, -1):
            w, n = w @ maps[j], n @ maps[j]
            left[str(j)] = w / (-mult[:, None])
            motion[f"n{j}"] = n
        err = [float(np.abs(left["0"][i] - z["l"][i]).max() / np.abs(z["l"][i]).max()) for i in range(len(mult))]
        print(f"solution {k}: left vectors carried once round the half period come back to " + " ".join(f"{v:.1e}" for v in err))
        left["0"] = z["l"]
        np.savez(os.path.join(d, "left.npz"), **left, **motion)
        for j in range(PIECES):
            os.remove(os.path.join(d, f"m.mono.j{j}"))
    return 0


def inverse(M):
    """the inverse of a float matrix in Decimal, so that numbers go to coordinates and back without moving: the fastest mode needs the
    numbers to more digits than a float holds"""
    n = len(M)
    a = [[Decimal(float(v)) for v in row] + [Decimal(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        k = max(range(c, n), key=lambda i: abs(a[i][c]))
        a[c], a[k] = a[k], a[c]
        a[c] = [v / a[c][c] for v in a[c]]
        for i in range(n):
            if i != c:
                a[i] = [v - a[i][c] * w for v, w in zip(a[i], a[c])]
    return [row[n:] for row in a]


class Case:
    def __init__(self, raw, out, name, sol, shape, eps, nk, modes, knobs=KNOBS):
        self.out, self.name, self.sol, self.shape, self.eps, self.nk, self.modes, self.knobs = out, name, sol, shape, eps, nk, modes, knobs.split(",")
        c = SOLS[sol]
        d = os.path.join(out, f"s{sol}")
        self.state = os.path.join(raw, "pol", f"s{sol}.txt")
        self.st = State(self.state)
        z = np.load(os.path.join(d, "modes.npz"))
        self.mult, self.h = z["mult"], c["h"]
        self.left = np.load(os.path.join(d, "left.npz"))
        self.rows = list(modes) + [c["aim"]]
        u = self.st.u[0]
        x = nodes(self.st.grid[0])
        self.dir = os.path.join(out, name)
        os.makedirs(self.dir, exist_ok=True)
        if shape.startswith("sol+"):  # the solution itself plus a bump: at the size -1 the data are the bump alone
            w, bump = shape[4:].split("*")
            S = u + float(w) * shape_vector(shape_function(bump), x, len(u))
        else:
            S = shape_vector(shape_function(shape), x, len(u))
        first = u + float(eps) * S if self.knobs[0] == "strength" else shape_vector(shape_function(self.knobs[0]), x, len(u))
        cols = [S, first, *(shape_vector(shape_function(b), x, len(u)) for b in self.knobs[1:]), z["v"][c["aim"]]]
        self.cols = [0, *range(1, 1 + nk), 4]
        self.vec = os.path.join(self.dir, "vec")
        np.concatenate([cols[i] for i in self.cols]).tofile(self.vec)
        self.runs, self.slope = 0, {}
        d = np.array([cols[i][: len(u)] for i in self.cols])
        if self.knobs[0] == "strength":
            d[1] = u  # to first order
        A = z["l"][self.rows] @ d.T
        A0 = z["l"][self.rows] @ (float(eps) * S)
        self.linear = [Decimal(float(v)) for v in np.linalg.solve(A[:, 1:], -A0)]
        # Newton works on the amplitudes the numbers give at the start to first order, one coordinate to a mode
        self.to_coords, self.to_numbers = A[:, 1:], inverse(A[:, 1:])

    def coords(self, p):
        return [sum(Decimal(float(m)) * v for m, v in zip(row, p)) for row in self.to_coords]

    def numbers(self, c):
        return [sum(m * v for m, v in zip(row, c)) for row in self.to_numbers]

    def lvec(self, J, tag):
        path = os.path.join(self.dir, f"{tag}.lvec")
        np.ascontiguousarray(self.left[str(J)][self.rows]).tofile(path)
        return path

    def flow(self, p, smax, tag, extra=(), phase=1):
        coef = ",".join([str(self.eps)] + [str(v) for v in p])
        cmd = ["nice", "-n", "10", BIN, "run", self.state, f"vec={self.vec}", f"coef={coef}", f"smax={smax}", f"out={self.dir}/{tag}", f"phase={phase}", *extra]
        r = subprocess.run(cmd, capture_output=True, text=True, env=env())
        end = [ln for ln in r.stdout.splitlines() if ln.startswith("END")]
        if r.returncode or not end:
            raise RuntimeError(r.stderr[-500:])
        return end[-1]

    def amplitudes(self, c, T, tag):
        """for the numbers at the coordinates c, the amplitudes where the run is nearest to the solution at the clock T h/24, as they would be at the start, or None if
        the run ends before"""
        n, J = divmod(T, PIECES)
        self.runs += 1
        keys = [f"lvec={self.lvec(J, tag)}", f"read={T}", f"at={PIECES}", "theta=1e30", "thetad=1e30", "nmin=1000000"]
        if CLOCK == "motion" and self.sol == 2:  # the clock at which the difference has no part along the motion, which can be far from the nearest point
            nvec = os.path.join(self.dir, f"{tag}.nvec")
            np.ascontiguousarray(self.left[f"n{J}"]).tofile(nvec)
            keys.append(f"nvec={nvec}")
        # the stored time steps are at the edge of stability: near solution 1, and for data far from solution 2, the reading is noisy or a run
        # goes wrong at them without stopping, so they are halved; a run that ends early is repeated with steps half as long again
        for refine in (2, 4):
            self.flow(self.numbers(c), T * self.h / PIECES + 1.5, tag, [*keys, f"refine={refine}"], phase=2)
            for ln in open(f"{self.dir}/{tag}.phase"):
                f = ln.split()
                if f and f[0] == "read":
                    return np.array([float(f[5 + i]) / (-self.mult[k]) ** n for i, k in enumerate(self.rows)])
        return None

    def jacobian(self, p, a, T, pool):
        # the others move the first mode only through the data's distance from the solution, a hundredth as much: probe them further
        d = [(1e-5 if j == 0 else 1e-3) / self.growth(T)[0] for j in range(len(p))]

        def one(j):
            q = list(p)
            q[j] += Decimal(d[j])
            return self.amplitudes(q, T, f"jac{j}")

        cols = list(pool.map(one, range(len(p))))
        if any(c is None for c in cols):
            return None
        return np.array([(c - a) / h for c, h in zip(cols, d)]).T

    def growth(self, T):
        """the size at the clock of stage T of a unit amplitude at the start, for each row"""
        return np.array([abs(self.mult[k]) ** (T / PIECES) for k in self.rows])

    def fastest(self, p, J, T, tol, tag="base"):
        """p with its first number moved until the first mode's amplitude at the stage is zero, and the amplitudes there, or None;
        J[0][0] is kept up to date by the secant through the last two readings"""
        g0 = self.growth(T)[0]
        a = self.amplitudes(p, T, tag)
        reach = 0.005  # the longest step in the stage amplitude: it grows while the secant's prediction holds
        best, since = np.inf, 0
        for _ in range(40):
            if a is None or abs(a[0] * g0) > 1:
                return None
            if abs(a[0] * g0) < tol:
                return p, a
            best, since = (abs(a[0] * g0), 0) if abs(a[0] * g0) < 0.7 * best else (best, since + 1)
            if since > 8:  # the reading jumps over zero
                return None
            u = np.clip(a[0] * g0, -reach, reach)
            dp = -u / g0 / J[0][0]
            q = [p[0] + Decimal(float(dp)), *p[1:]]
            b = self.amplitudes(q, T, tag)
            if b is None:
                reach /= 4
                continue
            miss = abs((b[0] - a[0]) * g0 + u) / abs(u)
            reach = reach * 3 if miss < 0.25 else max(reach / 3, 0.001) if miss > 0.75 else reach
            if abs(b[0] - a[0]) * g0 > 2 * tol:
                slope = (b[0] - a[0]) / float(q[0] - p[0])
                if 0.05 < slope / J[0][0] < 20:  # one bad reading must not turn the search round
                    J[0][0] = slope
            p, a = q, b
        return None

    def reduced(self, p, a, J, T, pool, tol, act):
        """the response of the modes act to their numbers with the fastest mode held at zero, and how the first number has to
        move with them, or None.  Measured on that surface and not taken from J, whose terms cancel there to one part in a thousand"""
        d = min(1e-5 / self.growth(T)[min(1, len(p) - 1)], 1e-6)

        def one(j):
            q = list(p)
            q[j] += Decimal(d)
            q[0] += Decimal(float(d * self.slope.get(j, -J[0][j] / J[0][0])))
            z = self.fastest(q, J.copy(), T, tol, f"red{j}")
            if z is None:
                return None
            ds = float(z[0][j] - p[j])
            return (z[1] - a)[act] / ds, float(z[0][0] - p[0]) / ds

        cols = list(pool.map(one, act))
        if any(c is None for c in cols):
            return None
        self.slope.update({j: v for j, (_, v) in zip(act, cols)})
        return np.array([c for c, _ in cols]).T, np.array([v for _, v in cols])

    def solve(self, p, T, pool, tol, log):
        """Newton at the stage T on the slower modes whose amplitude is above tol there, with the fastest one brought to zero at
        every point by the first number: returns the numbers and the largest slower amplitude, or None.  The iterates p are
        coordinates (coords, numbers); a mode that the stage does not see keeps its coordinate from earlier stages"""
        g, tol0, p = self.growth(T), tol * 1e-5, self.coords(p)
        a = self.amplitudes(p, T, "base")
        if a is None:
            log(f"T {T}: the run ends before the stage")
            return None
        J = self.jacobian(p, a, T, pool)
        if J is None:
            log(f"T {T}: a probe ends before the stage")
            return None
        z = self.fastest(p, J, T, tol0)
        if z is None:
            log(f"T {T}: the fastest mode does not come to zero")
            return None
        p, a = z
        S, act, fresh = None, [], False
        for it in range(40):
            res = float(np.abs(a * g)[1:].max())
            log(f"T {T} it {it} largest slow amplitude at the stage {res:.3e}  p " + " ".join(f"{float(v):+.9e}" for v in self.numbers(p)))
            if res < tol:
                return self.numbers(p), res
            above = [j for j in range(1, len(p)) if abs(a[j] * g[j]) > tol]
            if S is None or not set(above) <= set(act):
                act = sorted(set(act) | set(above))  # dropping one lets two modes undo each other in turn
                r = self.reduced(p, a, J, T, pool, tol0, act)
                if r is None:
                    log(f"T {T}: no response on the surface of the fastest mode")
                    return None
                (S, tangent), fresh = r, True
            slow = np.linalg.solve(S, -a[act])
            for damp in [1.0, 0.5, 0.25, 0.1, 0.03, 0.01]:
                s = damp * slow
                q = list(p)
                q[0] += Decimal(float(tangent @ s))
                for j, v in zip(act, s):
                    q[j] += Decimal(float(v))
                z = self.fastest(q, J, T, tol0)
                if z is not None and np.abs(z[1] * g)[act].max() < (1 - 0.3 * damp) * res:
                    break
            else:
                if fresh:
                    log(f"T {T}: no step lowers the amplitudes")
                    return None
                S = None
                continue
            q, b = z
            s, y = np.array([float(q[j] - p[j]) for j in act]), b[act] - a[act]
            if np.abs(b * g)[1:].max() > 0.25 * res:
                S = None
            else:
                S = S + np.outer(y - S @ s, s) / (s @ s)
                tangent = tangent + (float(q[0] - p[0]) - tangent @ s) * s / (s @ s)
            p, a, fresh = q, b, False
        return None


def load_case(raw, out, name):
    d = json.load(open(os.path.join(out, name + ".json")))
    c = Case(raw, out, name, d["sol"], d["shape"], Decimal(d["eps"]), d["nk"], d["modes"], d["all_knobs"])
    return c, d


def cmd_solve(args):
    name = args[0]
    raw, out = opt(args, "raw"), opt(args, "out")
    sol, nk = int(opt(args, "sol", "2")), int(opt(args, "nk", "3"))
    shape, eps = opt(args, "shape", "g1_15"), Decimal(opt(args, "eps"))
    modes = [int(v) for v in opt(args, "modes", ",".join(str(m) for m in SOLS[sol]["phys"][:nk])).split(",")]
    tol = float(opt(args, "tol", "5e-4"))
    src = opt(args, "from")
    knobs = opt(args, "knobs", KNOBS)
    case = Case(raw, out, name, sol, shape, eps, nk, modes, knobs)
    solved = 0
    if src:
        d = json.load(open(os.path.join(out, src + ".json")))
        p, solved = [Decimal(v) for v in d["stages"][-1]["p"]], d["stages"][-1]["T"]
    else:
        p = case.linear
    p = [Decimal(v) for v in opt(args, "p0").split(",")] if opt(args, "p0") else p

    def log(s):
        print(s, flush=True)

    stages = d["stages"] if src == name else []
    todo, done = [int(v) for v in opt(args, "T").split(",") if int(v) > solved], solved
    with ThreadPoolExecutor(PROCS) as pool:
        while todo:
            T = todo[0]
            r = case.solve(p, T, pool, tol, log)
            if r is None:
                if T - done < 2:
                    break
                todo.insert(0, done + (T - done) // 2)
                continue
            todo.pop(0)
            done = T
            p, res = r
            stages.append(dict(T=T, p=[str(v) for v in p], residual=res, runs=case.runs))
            json.dump(dict(sol=sol, shape=shape, eps=str(eps), nk=nk, modes=modes, knobs=case.knobs[:nk] + ["end point"], all_knobs=knobs, stages=stages), open(os.path.join(out, name + ".json"), "w"), indent=1)
    print(f"{name}: {len(stages)} stages solved, {case.runs} runs")
    return 0 if stages else 1


def cmd_ramp(args):
    """carry the solve at one clock from a small size of the shape to larger ones, each start drawn through the last three"""
    name, raw, out = args[0], opt(args, "raw"), opt(args, "out")
    srcs = [json.load(open(os.path.join(out, v + ".json"))) for v in opt(args, "from").split(",")]
    src = srcs[-1]
    sol, shape, nk, modes = src["sol"], src["shape"], src["nk"], src["modes"]
    T, knobs = int(opt(args, "T")), src["all_knobs"]
    marks = [Decimal(v) for v in opt(args, "to").split(",")]
    done = [(Decimal(0), [Decimal(0)] * (nk + 1))]
    done += [(Decimal(d["eps"]), [Decimal(v) for v in next(s for s in d["stages"] if s["T"] == T)["p"]]) for d in srcs]
    step, runs = Decimal(opt(args, "step", str(done[-1][0] - done[-2][0]))), 0
    tol = float(opt(args, "tol", "1e-4"))

    def keep(label, eps, p, res):
        stage = dict(T=T, p=[str(v) for v in p], residual=res, runs=runs)
        d = dict(sol=sol, shape=shape, eps=str(eps), nk=nk, modes=modes, knobs=knobs.split(",")[:nk] + ["end point"], all_knobs=knobs, stages=[stage])
        json.dump(d, open(os.path.join(out, f"{name}_{label}.json"), "w"), indent=1)

    with ThreadPoolExecutor(PROCS) as pool:
        while marks:
            last = done[-3:]
            eps = last[-1][0] + step
            if (eps - marks[0]) * step > 0:
                eps = marks[0]
            weight = [math.prod((eps - e) / (a - e) for e, _ in last if e != a) for a, _ in last]
            guess = [sum(w * p[i] for w, (_, p) in zip(weight, last)) for i in range(nk + 1)]
            case = Case(raw, out, name, sol, shape, eps, nk, modes, knobs)
            log = []
            r = case.solve(guess, T, pool, tol, log.append)
            runs += case.runs
            print(f"eps {eps} runs {case.runs} " + (log[-1] if log else ""), flush=True)
            if r is None:
                step /= 2
                if abs(step) < Decimal("0.002"):
                    break
                continue
            done.append((eps, r[0]))
            keep("last", eps, *r)
            if case.runs <= 12:
                step *= Decimal("1.5")
            if eps == marks[0]:
                marks.pop(0)
                keep(eps, eps, *r)
    print(f"{name}: reached eps {done[-1][0]}, {runs} runs")
    return 0 if not marks else 1


def cmd_curve(args):
    name = args[0]
    case, d = load_case(opt(args, "raw"), opt(args, "out"), name)
    st = d["stages"][-1]
    smax = float(opt(args, "smax", "30"))
    print(case.flow([Decimal(v) for v in st["p"]], smax, "curve", ["refine=2"]))
    size = np.abs(case.st.u[0][: len(nodes(case.st.grid[0]))]).max()
    with open(os.path.join(case.out, name + ".curve.csv"), "w") as f:
        f.write("clock,shift,distance,distance_same_clock\n")
        for ln in open(os.path.join(case.dir, "curve.phase")):
            c, _, s, a, b = ln.split()
            f.write(f"{float(c):.6f},{float(s):.9e},{float(a) / size:.6e},{float(b) / size:.6e}\n")
    return 0


def cmd_precision(args):
    """the clock at which the last solved data leave the solution, with the first number as solved and moved off by each of --d"""
    name = args[0]
    case, d = load_case(opt(args, "raw"), opt(args, "out"), name)
    p = [Decimal(v) for v in d["stages"][-1]["p"]]
    smax, level = float(opt(args, "smax", "30")), float(opt(args, "level", "0.1"))
    size = np.abs(case.st.u[0][: len(nodes(case.st.grid[0]))]).max()

    def leave(item):
        i, nudge = item
        case.flow([p[0] + nudge, *p[1:]], smax, f"nudge{i}", ["refine=2"])
        for ln in open(os.path.join(case.dir, f"nudge{i}.phase")):
            c, _, _, dist, _ = ln.split()
            if float(dist) / size > level:
                return float(c)
        return None

    nudges = [Decimal(v) for v in opt(args, "d").split(",")]
    with ThreadPoolExecutor(PROCS) as pool, open(opt(args, "csv"), "w") as f:
        f.write("case,moved,level,clock\n")
        for nudge, s in zip(nudges, pool.map(leave, enumerate(nudges))):
            f.write(f"{name},{nudge},{level},{'' if s is None else f'{s:.6f}'}\n")
            print(f"{name} first number moved by {nudge}: leaves at clock {'never' if s is None else f'{s:.4f}'}", flush=True)
    return 0


def cmd_spacing(args):
    """each factor in what the first number is moved by should change the clock of leaving by its logarithm over the fastest mode's rate:
    exit 1 where the table --csv is more than 0.01 from that"""
    rows = [r for r in csv.DictReader(open(opt(args, "csv"))) if float(r["moved"])]
    z = np.load(os.path.join(opt(args, "out"), "s2", "modes.npz"))
    mode = 1 if opt(args, "mutate") == "mode" else 0
    rate = math.log(abs(z["mult"][mode])) / SOLS[2]["h"]
    worst = 0.0
    for a, b in zip(rows, rows[1:]):
        got, want = float(b["clock"]) - float(a["clock"]), math.log(float(a["moved"]) / float(b["moved"])) / rate
        worst = max(worst, abs(got - want))
        print(f"moved by {a['moved']} then {b['moved']}: later by {got:.4f}, expected {want:.4f}")
    print(f"largest difference {worst:.4f}")
    return 0 if worst < 0.01 else 1


def mode_readings(case, p, T, tag):
    """the parts along the three growing modes, signed, of the run with the numbers p at the stage T, or None if it ends before"""
    J, modes = T % PIECES, SOLS[2]["phys"]
    lvec, nvec = (os.path.join(case.dir, f"{tag}.{e}") for e in ("lvec", "nvec"))
    np.ascontiguousarray(case.left[str(J)][modes]).tofile(lvec)
    np.ascontiguousarray(case.left[f"n{J}"]).tofile(nvec)
    keys = [f"lvec={lvec}", f"nvec={nvec}", f"read={T}", f"at={PIECES}", "theta=1e30", "thetad=1e30", "nmin=1000000", "refine=2"]
    case.flow(p, T * case.h / PIECES + 1.5, tag, keys, phase=2)
    for ln in open(f"{case.dir}/{tag}.phase"):
        f = ln.split()
        if f and f[0] == "read":
            return [float(f[5 + i]) for i in modes]
    return None


RATE_SETS = "24:1e-14:1e-12:1e-10,24:1e-15:1e-13:1e-11,24:1e-13:1e-11:1e-9,36:1e-15:1e-13:1e-11,12:1e-14:1e-12:1e-10"


def half_period_factors(case, p, T, sizes):
    """moves the data with the numbers p a little in three ways, reads the parts of the change along the three growing modes at the stage T
    and half a period later, and returns the factors of the linear map from one reading to the other, the largest first.  Each move is chosen
    to be mostly one mode, the fastest taken out of the slower two with the earlier reading"""
    stages = (T, T + PIECES)

    def read(item):
        tag, move, T = item
        q = [v + Decimal(sum(float(case.to_numbers[j][m]) * s for m, s in enumerate(move))) for j, v in enumerate(p)]
        got = mode_readings(case, q, T, f"{tag}_{T}")
        if got is None:
            raise RuntimeError(f"{tag}: the run ends before the stage {T}")
        return np.array(got)

    moves = [[sizes[m] if k == m else 0.0 for k in range(3)] for m in range(3)]
    with ThreadPoolExecutor(PROCS) as pool:
        base = list(pool.map(read, [("rest", [0.0, 0.0, 0.0], s) for s in stages]))
        fast = list(pool.map(read, [("move0", moves[0], s) for s in stages]))
        first = list(pool.map(read, [(f"try{m}", moves[m], T) for m in (1, 2)]))
        for m, got in zip((1, 2), first):
            moves[m][0] = -sizes[0] * (got[0] - base[0][0]) / (fast[0][0] - base[0][0])
        slow = [list(pool.map(read, [(f"move{m}", moves[m], s) for s in stages])) for m in (1, 2)]
    early, late = (np.array([got[i] - base[i] for got in (fast, *slow)]).T for i in (0, 1))
    return sorted(np.linalg.eigvals(late @ np.linalg.inv(early)), key=abs, reverse=True)


def cmd_rates(args):
    """the rates at which small changes of the last solved data of NAME grow, for several stages and sizes of the move (--sets, each
    STAGE:D0:D1:D2), written to --csv.  Exit 1 if the middle rate of a mode over the sets is more than 2 % from the mode's own"""
    name, wrong = args[0], opt(args, "mutate") == "mode"
    case, d = load_case(opt(args, "raw"), opt(args, "out"), name)
    p = [Decimal(v) for v in d["stages"][-1]["p"]]
    rows = [[], [], []]
    known = [math.log(abs(case.mult[m])) / case.h for m in ((1, 2, 0) if wrong else (0, 1, 2))]
    with open(opt(args, "csv"), "w") as f:
        f.write("case,stage,move0,move1,move2,mode,factor,rate,rate_of_mode\n")
        for one in opt(args, "sets", RATE_SETS).split(","):
            T, *sizes = one.split(":")
            for m, factor in enumerate(half_period_factors(case, p, int(T), [float(v) for v in sizes])):
                rate = math.log(abs(factor)) / case.h
                rows[m].append(rate)
                f.write(f"{name},{T},{','.join(sizes)},{m},{factor.real:.6e},{rate:.5f},{known[m]:.5f}\n")
            f.flush()
    ok = True
    for m, got in enumerate(rows):
        middle = float(np.median(got))
        ok &= abs(middle / known[m] - 1) < 0.02
        print(f"mode {m}: middle rate {middle:.5f}, from {min(got):.5f} to {max(got):.5f}; the mode's own {known[m]:.5f}", flush=True)
    return 0 if ok else 1


def cmd_summary(args):
    """one row a run: how far its data are from the solution at the start, and the clock at which the run leaves it (--level, 0.1)"""
    raw, out, level = opt(args, "raw"), opt(args, "out"), float(opt(args, "level", "0.1"))
    with open(opt(args, "csv"), "w") as f:
        f.write("case,solution,tuned,data_largest,data_rms,field_start,least,came,left,half_periods,solved_to\n")
        for name in args:
            if name.startswith("--"):
                continue
            case, d = load_case(raw, out, name)
            p = [float(v) for v in d["stages"][-1]["p"]]
            u, m = case.st.u[0], len(nodes(case.st.grid[0]))
            V = np.fromfile(case.vec).reshape(len(case.cols), len(u))
            data = u + float(d["eps"]) * V[0] + sum(q * v for q, v in zip(p, V[1:]))
            diff = (data - u)[:m]
            rows = [(float(c), float(dist)) for c, _, dist, _ in (ln.split(",") for ln in list(open(os.path.join(out, name + ".curve.csv")))[1:])]
            came = next((i for i, r in enumerate(rows) if r[1] < level), None)
            left = None if came is None else next((i for i in range(came, len(rows)) if rows[i][1] > level), None)
            cells = ["" if came is None else f"{rows[came][0]:.4f}", "" if left is None else f"{rows[left][0]:.4f}"]
            cells.append("" if left is None else f"{(rows[left][0] - rows[came][0]) / case.h:.3f}")
            f.write(f"{name},{d['sol']},{len(p)},{np.abs(diff).max() / np.abs(u[:m]).max():.4e},{np.sqrt((diff**2).mean() / (u[:m] ** 2).mean()):.4e},{rows[0][1]:.4e},{min(r[1] for r in rows):.4e},{','.join(cells)},{d['stages'][-1]['T']}\n")
    return 0


def curve_rows(case, numbers, tag, smax):
    """clock and distance to the solution along the run of the data with these numbers"""
    case.flow(numbers, smax, tag, ["refine=2"])
    size = np.abs(case.st.u[0][: len(nodes(case.st.grid[0]))]).max()
    return [(float(ln.split()[0]), float(ln.split()[3]) / size) for ln in open(os.path.join(case.dir, tag + ".phase"))]


def leaving(rows, level=0.1):
    """the first clock at which the run is farther than level, after it was nearer"""
    came = next(i for i, r in enumerate(rows) if r[1] < level)
    return next((r[0] for r in rows[came:] if r[1] > level), None)


def all_modes(raw, out, name):
    """the run NAME as a case that reads all three growing modes: its data, with the numbers it does not tune held at zero"""
    d = json.load(open(os.path.join(out, name + ".json")))
    p = [Decimal(v) for v in d["stages"][-1]["p"]]
    case = Case(raw, out, name, d["sol"], d["shape"], Decimal(d["eps"]), 3, [0, 1, 2], d["all_knobs"])
    return case, d, p[:-1] + [Decimal(0)] * (4 - len(p)) + p[-1:]


def slope(x, y):
    return float(np.polyfit(x, np.log(np.abs(y)), 1)[0]) if len(x) > 2 else float("nan")


def cmd_leave(args):
    """the three growing modes' amplitudes along the runs NAME.., stage by stage up to where they are 0.1, written to --csv, and the rates
    of the first mode the run does not tune and of the run's distance.  Exit 1 if that mode's rate is not within 10 % of its own
    (--mutate=mode takes another mode's)"""
    raw, out, wrong = opt(args, "raw"), opt(args, "out"), opt(args, "mutate") == "mode"
    ok = True
    with open(opt(args, "csv"), "w") as f:
        f.write("case,tuned,stage,clock,mode0,mode1,mode2,distance\n")
        for name in (a for a in args if not a.startswith("--")):
            case, d, numbers = all_modes(raw, out, name)
            nk, c = d["nk"], case.coords(numbers)
            dist = curve_rows(case, numbers, "leave", 30)
            rows = []
            for T in range(1, 2000):
                a = case.amplitudes(c, T, "leave")
                if a is None:
                    if rows or T > PIECES:
                        break
                    continue  # the first clocks can be too early to have a nearest point
                s, a = T * case.h / PIECES, (a * case.growth(T))[:3]
                near = min(dist, key=lambda r: abs(r[0] - s))[1]
                rows.append((T, s, *a, near))
                f.write(f"{name},{nk},{T},{s:.6f},{a[0]:.6e},{a[1]:.6e},{a[2]:.6e},{near:.6e}\n")
                f.flush()
                if near > 0.1:
                    break
            own = math.log(abs(case.mult[(nk + 1) % 3 if wrong else nk])) / case.h
            # the stretch in which the mode is still small but has outgrown the rest: the last decade before it is 0.05
            use = [r for r in rows if 0.005 < abs(r[2 + nk]) < 0.05]
            got = slope([r[1] for r in use], [r[2 + nk] for r in use])
            good = abs(got / own - 1) < 0.1
            ok &= good
            far = [r for r in dist if 0.02 < r[1] < 0.1 and r[0] <= leaving(dist)]
            print(
                f"{name}: {nk} tuned, leaves at s {leaving(dist):.4f}; mode {nk} grows at {got:.4f} over {len(use)} stages (its own {own:.4f}: {'yes' if good else 'NO'}); "
                f"the distance from 0.02 to 0.1 grows at {slope([r[0] for r in far], [r[1] for r in far]):.4f}",
                flush=True,
            )
    return 0 if ok else 1


def cmd_best(args):
    """whether some other value of the numbers of NAME stays longer: the coordinate of the last mode tuned is moved by --offsets times the
    amplitude of the first mode not tuned, the faster one brought to zero again, and the run followed; written to --csv.  Exit 1 if a value
    stays more than a quarter of a half period longer than the tuned one"""
    name = args[0]
    case, d = load_case(opt(args, "raw"), opt(args, "out"), name)
    st, nk = d["stages"][-1], d["nk"]
    p, T = [Decimal(v) for v in st["p"]], st["T"]
    full, _, numbers = all_modes(opt(args, "raw"), opt(args, "out"), name)
    ref = full.amplitudes(full.coords(numbers), T, "ref")[nk]
    case = Case(opt(args, "raw"), opt(args, "out"), name, d["sol"], d["shape"], Decimal(d["eps"]), nk, d["modes"], d["all_knobs"])
    c = case.coords(p)
    with ThreadPoolExecutor(PROCS) as pool:
        J = case.jacobian(c, case.amplitudes(c, T, "base"), T, pool)
    offsets = [0.0] + [float(v) for v in opt(args, "offsets", "-4,-2,-1,-0.5,-0.25,0.25,0.5,1,2,4").split(",")]

    def one(item):
        k, off = item
        q = list(c)
        q[nk - 1] += Decimal(float(off * ref))
        if nk == 2:
            z = case.fastest(q, J.copy(), T, 5e-9, f"best{k}")
            if z is None:
                return None
            q = z[0]
        numbers = case.numbers(q)
        return numbers, leaving(curve_rows(case, numbers, f"best{k}", float(opt(args, "smax", "8"))))

    with ThreadPoolExecutor(PROCS) as pool:
        got = list(pool.map(one, enumerate(offsets)))
    with open(opt(args, "csv"), "w") as f:
        f.write("case,tuned,offset,numbers,left,half_periods\n")
        for off, g in zip(offsets, got):
            if g is None:
                f.write(f"{name},{nk},{off},,,\n")
                continue
            f.write(f"{name},{nk},{off},{' '.join(f'{float(v):.9e}' for v in g[0])},{g[1]:.4f},{g[1] / case.h:.3f}\n")
    left = {off: g[1] for off, g in zip(offsets, got) if g is not None}
    top = max(left, key=left.get)
    print(f"{name}: {nk} tuned, the tuned value leaves at s {left[0.0]:.4f}; the longest of {len(left)} values is {left[top]:.4f} at offset {top}")
    return 0 if left[top] - left[0.0] < case.h / 4 else 1


def cmd_full(args):
    """Newton on all the numbers at once at the stage --T, with the response measured afresh at every step, for the sizes --eps in turn,
    starting from --p and then from the line through the last two solutions.  Writes the residual and the response's largest and smallest
    singular values (the identity, for data near the solution) to --csv.  Exit 1 if a size is not solved"""
    name = args[0]
    raw, out, T, tol = opt(args, "raw"), opt(args, "out"), int(opt(args, "T", "6")), float(opt(args, "tol", "5e-4"))
    sizes = opt(args, "eps").split(",")
    done = []  # (eps, numbers)
    for one in opt(args, "p").split(";"):
        e, p = one.split(":")
        done.append((Decimal(e), [Decimal(v) for v in p.split(",")]))
    with open(opt(args, "csv"), "w") as f, ThreadPoolExecutor(PROCS) as pool:
        f.write("eps,stage,step,largest_amplitude,response_largest,response_smallest,numbers\n")
        for eps in map(Decimal, sizes):
            case = Case(raw, out, name, 2, opt(args, "shape"), eps, 3, [0, 1, 2], opt(args, "knobs", KNOBS))
            (e1, p1), (e2, p2) = done[-2], done[-1]
            guess = p2 if e1 == e2 else [b + (b - a) * (eps - e2) / (e2 - e1) for a, b in zip(p1, p2)]
            c, g = case.coords(guess), case.growth(T)
            a = case.amplitudes(c, T, "base")
            for it in range(25):
                if a is None:
                    break
                res = float(np.abs(a * g).max())

                def probe(j):
                    q = list(c)
                    q[j] += Decimal(1e-6 / g[0] if j == 0 else 1e-5 / g[0])
                    b = case.amplitudes(q, T, f"full{j}")
                    return None if b is None else (b - a) / float(q[j] - c[j])

                cols = list(pool.map(probe, range(4)))
                if any(v is None for v in cols):
                    break
                J = np.array(cols).T
                sv = np.linalg.svd(J, compute_uv=False)
                f.write(f"{eps},{T},{it},{res:.6e},{sv[0]:.4e},{sv[-1]:.4e},{' '.join(f'{float(v):.9e}' for v in case.numbers(c))}\n")
                f.flush()
                print(f"eps {eps} step {it} largest amplitude {res:.3e} response singular values {sv[0]:.3e} .. {sv[-1]:.3e}", flush=True)
                if res < tol:
                    break
                step, moved = np.linalg.solve(J, -a), False
                for damp in (1.0, 0.5, 0.25, 0.1, 0.03, 0.01, 0.003):
                    q = [v + Decimal(float(damp * s)) for v, s in zip(c, step)]
                    b = case.amplitudes(q, T, "base")
                    if b is not None and np.abs(b * g).max() < (1 - 0.3 * damp) * res:
                        c, a, moved = q, b, True
                        break
                if not moved:
                    break
            if a is None or float(np.abs(a * g).max()) >= tol:
                print(f"{name}: eps {eps} not solved", flush=True)
                return 1
            done.append((eps, case.numbers(c)))
    print(f"{name}: solved to eps {done[-1][0]}", flush=True)
    return 0


def cmd_shapes(args):
    """which three shapes can be the tuned ones, to first order: for every three of the strength and the Gaussians, the amplitudes that
    cancel the three growing modes and the end-point mode of H* + eps g0_10, and how far off the data are then.  Writes to --csv the counts
    over all triples and one row for each solved run NAME.. of three numbers, its solved distance read from --runs
    (data/tune_three_runs.csv).  Exit 1 if an amplitude of such a run, as
    solved, differs from its first-order value by more than 20 % (--mutate=mode cancels a decaying mode in place of the third)"""
    out, E = opt(args, "out"), float(opt(args, "eps", "0.0585"))
    z = np.load(os.path.join(out, "s2", "modes.npz"))
    st = State(os.path.join(opt(args, "raw"), "pol", "s2.txt"))
    u, x = st.u[0], nodes(st.grid[0])
    m, top = len(x), np.abs(u[: len(x)]).max()
    rows = [0, 1, 4 if opt(args, "mutate") == "mode" else 2, SOLS[2]["aim"]]
    L, v = z["l"][rows], z["v"][SOLS[2]["aim"]]
    shape = {"strength": u, **{n: shape_vector(shape_function(n), x, len(u)) for n in BUMPS}}
    data = E * shape["g0_10"]

    def first_order(names):
        V = np.array([*(shape[n] for n in names), v]).T
        p = np.linalg.solve(L @ V, -L @ data)
        return np.abs(data + V @ p)[:m].max() / top, p

    got = {t: first_order(t)[0] for t in itertools.combinations([n for n in shape if n != "g0_10"], 3)}
    every = np.array(list(got.values()))
    ok = True
    with open(opt(args, "csv"), "w") as f:
        f.write("row,shapes,triples,below_0.05,below_0.1,above_1,median_off,off_first_order,off_solved,numbers_first_order,numbers_solved\n")
        f.write(f"all,,{len(every)},{(every < 0.05).sum()},{(every < 0.1).sum()},{(every > 1).sum()},{np.median(every):.4e},,,,\n")
        runs = {r["case"]: r for r in csv.DictReader(open(opt(args, "runs")))}
        for name in (a for a in args if not a.startswith("--")):
            d = json.load(open(os.path.join(out, name + ".json")))
            names, q = d["knobs"][:-1], [float(a) for a in d["stages"][-1]["p"]]
            first, p = first_order(names)
            ok &= bool(np.abs(np.array(q[:3]) / p[:3] - 1).max() < 0.2)
            both = ",".join(" ".join(f"{a:.6e}" for a in r) for r in (p, q))
            f.write(f"{name},{' '.join(names)},,,,,,{first:.4e},{float(runs[name]['data_largest']):.4e},{both}\n")
    print(open(opt(args, "csv")).read(), end="")
    return 0 if ok else 1


def cmd_table(args):
    """gather runs' curves into one file: each NAME:LABEL is a run and the number of numbers it tunes"""
    out, path = opt(args, "out"), opt(args, "csv")
    with open(path, "w") as f:
        f.write("case,tuned,clock,distance\n")
        for a in args:
            if a.startswith("--"):
                continue
            name, label = a.split(":")
            for row in list(open(os.path.join(out, name + ".curve.csv")))[1:]:
                c, _, dist, _ = row.split(",")
                f.write(f"{name},{label},{c},{dist}\n")
    return 0


def cmd_join(args):
    """one file from several of `full`'s, each LABEL:FILE given a first column saying which clock it was read at (data/tune_three_gauss.csv)"""
    head = None
    with open(opt(args, "csv"), "w") as f:
        for a in (a for a in args if not a.startswith("--")):
            label, path = a.split(":", 1)
            lines = open(path).read().splitlines()
            if head is None:
                head = lines[0]
                f.write("clock," + head + "\n")
            if lines[0] != head:
                print(f"{path}: other columns")
                return 1
            f.writelines(f"{label},{ln}\n" for ln in lines[1:])
    return 0


def main():
    c = dict(prep=cmd_prep, solve=cmd_solve, ramp=cmd_ramp, curve=cmd_curve, rates=cmd_rates, precision=cmd_precision, spacing=cmd_spacing, table=cmd_table, summary=cmd_summary, leave=cmd_leave, best=cmd_best, full=cmd_full, shapes=cmd_shapes, join=cmd_join).get(sys.argv[1] if len(sys.argv) > 1 else "")
    if not c:
        print(__doc__)
        return 2
    global CLOCK
    CLOCK = opt(sys.argv, "clock", CLOCK)
    return c(sys.argv[2:])


if __name__ == "__main__":
    sys.exit(main())
