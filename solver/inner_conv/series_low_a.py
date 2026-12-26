#!/usr/bin/env python3
"""series_low_a.py: echoing solutions of D = infinity followed to low D, with a second map parameter at every point (#1326).

    series_low_a.py walk OUT SOL D... --seed=DIR --exe=EXE --above=D:Delta,... [--a=] [--da=0.002] [--M=49] [--J=300] [--dJ=40] [--Jmax=1000]
                    [--aim=1e-7] [--threads=1] [--free=3.2] [--slope=0] [--atD=] [--seta=] [--setJ=] [--setM=] [--afit] [--also=DIR] [--leadM=33 (0: none)] [--cap=a] [--ustar=ustar.json]
    series_low_a.py ascan OUT SOL D STATE --J=J --a=a1,a2,... --ref=a:J --csv=CSV [--exe=EXE] [--M=33] [--threads=1] [--walk=OUT,...] [--check] [--mutate=miss]
    series_low_a.py ustar OUT STATE...                                  -2 Re u_* of each state, into OUT/ustar.json
    series_low_a.py rows SOL OUT... --csv=CSV [--above=D:Delta,...] [--check] [--mutate=jump|step|loo|low]

EXE is ladder_newton_n.cpp built with -DDDNUM (branch wip/i1326-lowd-speed, ae7351cab).  At each D the solver runs at (M, J), (M + 8, J) and
(M + 8, J + dJ) with dJ at least 15% of J, each from the one before, and at (M + 8, J + dJ) with a - da.  --cap bounds a.  With --afit the a of D is a_of(D), the fit
through BEST_A; without it --slope raises a by that much for each unit of D walked down, from --seta at --atD (a larger a needs fewer powers at lower D).
A row needs four misses below 1e-6: the M step, the J step, the a step, and the polynomial through the 8 nearest other points (leave one out).  A new
point must also be within 1e-3 of the cubic in x = 1/(D - 2) through the four points above it (--above gives the solved ones; solutions cross, so a small
residual does not show the branch).  A J or M step of 1e-6 or more redoes the point at a larger J or M + 8; a failed solve or a miss of the cubic halves
the step in D, and a step below 0.2 ends the walk.  An a step of 1e-6 or more redoes the point at a larger J.  --seed holds the states s<SOL>_D<D>_M*.txt that start it, one for each D.  --seta, --setJ and --setM
replace the a, J and M a resumed walk would take up.  --also holds states that replace the guesses' states of their D (the same solution walked up in a).  A state of D already in OUT/states starts that D, the one with most powers; any other D is led in at M = --leadM (lead).  Only the states of
the value of each point are kept.

rows writes the points that count as rows of kind low into CSV (solver/inner_conv/data/nodes_eight.csv, nodes_nine.csv), keeping its other rows; --check
compares instead.  It tests each point against the cubic and by leaving it out (of its 8 nearest points; the lowest, which is extrapolated, of its 6), and
exits 1 if one misses the cubic.  With --check, --mutate=jump moves one Delta by 1e-2, step gives one point an M step of 2e-6, loo moves one Delta by 3e-6
and low the lowest Delta by 5e-6; each must exit 1.  The sizes of the coefficients around
0.7 J and at J are printed at each solve and put in the a tables; they reject nothing, but large last coefficients with a failed J step lower a by 0.002.
"""
import ctypes
import ctypes.wintypes as wt
import glob
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from decimal import Decimal

import numpy as np

import ladder_n as L
from conv_v import revar

HEAD = "solution,D,kind,Delta,M,J,a,M_step,J_step,seconds"


def x_of(D):
    return 1 / (float(D) - 2)


def powers_kept(a0, a):
    """the powers of a series in u/(u + a0) that survive re-expansion to a in float64: to a larger a the terms of power k cancel from (2a/a0 - 1)^k"""
    return 1 << 30 if a <= a0 else int(math.log(1e10) / math.log(2 * a / a0 - 1)) + 1


def load(path, M, J, a, keep=1 << 30):
    """a state as (w, Y, Z) at this M, J and a, from its powers below keep and below powers_kept"""
    M0, J0, a0, w, Y, Z = L.read(path)
    if a != a0:
        keep = min(keep, powers_kept(a0, a))
        Y, Z = revar(Y[:keep], a0, a, J), revar(Z[:keep], a0, a, J)
    Y, Z = L.fit(Y, M, J), L.fit(Z, M, J)
    Y[keep:], Z[keep:] = 0, 0
    return w, Y, Z


def lagrange(xs, x):
    return [np.prod([(x - b) / (u - b) for b in xs if b != u]) for u in xs]


def state_a(path):
    with open(path) as f: return float(f.readline().split()[2])


def close_in_a(path, a):
    """whether a state keeps at least 120 powers when re-expanded to a"""
    return powers_kept(state_a(path), a) >= 120


def predict(known, x, M, J, a):
    """the polynomial in x through up to four states of known {x: path}: the nearest to x that are close in a, or the nearest one if none is"""
    near = sorted(known, key=lambda u: abs(u - x))
    near = [u for u in near if close_in_a(known[u], a)][:4] or near[:1]
    keep = min(powers_kept(state_a(known[u]), a) for u in near)          # one cut for all, or the high powers do not combine
    states = [load(known[u], M, J, a, keep) for u in near]
    return tuple(sum(c * s[n] for c, s in zip(lagrange(near, x), states)) for n in range(3))


def cubic(points, D):
    """the cubic in x through the four points of [(D, Delta)] above D that are nearest to it, at D"""
    near = sorted((p for p in points if float(p[0]) > float(D)), key=lambda p: float(p[0]))[:4]
    xs = [x_of(p[0]) for p in near]
    return float(sum(c * p[1] for c, p in zip(lagrange(xs, x_of(D)), near)))


# the best a of walks at low D, (solution, D, a): 9 from data/nodes_nine_a.csv; 5 and 6 from their walkers (#1326), 6 at D 14 a lower bound
BEST_A = [(9, 31, 0.047), (5, 20, 0.065), (5, 13.5, 0.07), (6, 14, 0.075)]


def a_fit():
    """(c0, c1, c2, rms) of the least-squares a = c0 + c1 x + c2 x^2 in x = 1/(D - 2) through BEST_A"""
    x, a = [x_of(str(D)) for _, D, _ in BEST_A], [v for _, _, v in BEST_A]
    c = np.polyfit(x, a, 2)
    return float(c[2]), float(c[1]), float(c[0]), float(np.sqrt(np.mean((np.polyval(c, x) - a) ** 2)))


FRACTION = 0.95          # of -2 Re u_*: at 0.88 solution 8 at D 25 is 6e-2 off at M 33 J 340, at 0.95 within 5e-3


def u_line(got):
    """(k0, k1) of -2 Re u_* = k0 + k1 x, x = 1/(D - 2), by least squares through the mean estimate of each state in ustar.json"""
    k = np.polyfit([x_of(key.split()[1]) for key in got], [v[2] for v in got.values()], 1)
    return float(k[1]), float(k[0])


def a_of(D, got=None):
    """the fit at D, held at its largest value below the D where it turns down; with got (ustar.json), no more than FRACTION of -2 Re u_* there,
    since a singularity is outside |v| = 1 only for a below -2 Re u_*"""
    c0, c1, c2, _ = a_fit()
    x = min(x_of(D), -c1 / (2 * c2))
    a = c0 + c1 * x + c2 * x * x
    if got:
        k0, k1 = u_line(got)
        a = min(a, FRACTION * (k0 + k1 * x_of(D)))
    return round(a, 4)


def coef_sizes(path):
    """the largest |Y| or |Z| over the 31 powers around 0.7 J and over the last 31"""
    M, J, a, w, Y, Z = L.read(path)
    size = lambda lo, hi: float(max(np.abs(Y[lo:hi]).max(), np.abs(Z[lo:hi]).max()))
    j = int(0.7 * J)
    return size(j - 15, j + 16), size(J - 30, J + 1)


def diverged(sizes):
    """whether the last coefficients are large and undecayed.  With a failed J step it means a too large; alone it means nothing, since good series
    can grow where |v| at the points used is small"""
    return sizes[1] > 1e-2 and sizes[1] > sizes[0] / 10


def leave_one_out(points, D, value, k=8):
    """value less the polynomial in x through the k points of [(D, Delta)] other than D that are nearest to it, at D"""
    near = sorted((p for p in points if p[0] != D), key=lambda p: abs(x_of(p[0]) - x_of(D)))[:k]
    return value - float(sum(c * p[1] for c, p in zip(lagrange([x_of(p[0]) for p in near], x_of(D)), near)))


def u_star(path):
    """|u_*|, its angle in degrees and -2 Re u_* of the nearest singularity, from a three-term fit c_m = p c_(m-1) + q c_(m-2) of the first harmonic's
    coefficients in t = u/a, over three windows of m: an estimate, no better than the spread of the three"""
    M, J, a, w, Y, Z = L.read(path)
    c = [Y[0, 0]] + [sum(Y[j, 0] * ((-1) ** (m - j) * math.comb(m - 1, j - 1)) for j in range(1, m + 1)) for m in range(1, 51)]
    out = []
    for lo, hi in ((20, 35), (28, 43), (36, 51)):
        A = np.array([[c[m - 1], c[m - 2]] for m in range(lo, hi)]); b = np.array(c[lo:hi]); g = 1 / np.abs(b)
        pq = np.linalg.lstsq(A * g[:, None], b * g, rcond=None)[0]
        u = a / max(np.roots([1, -pq[0], -pq[1]]), key=abs)
        out.append((abs(u), math.degrees(math.atan2(u.imag, u.real)), -2 * u.real))
    return out


def ustar(out, states):
    """prints u_star of each state and writes OUT/ustar.json, which the header of the a tables quotes"""
    got = {}
    for p in states:
        m = re.search(r"s(\d+)_D([0-9.]+)_M\d+_J\d+", p)
        est = u_star(p)
        v = [e[2] for e in est]
        got[f"{m[1]} {m[2]}"] = [min(v), max(v), sum(v) / len(v)]
        print(f"solution {m[1]} D {m[2]}: " + "  ".join(f"|u| {e[0]:.4f} at {e[1]:+.0f} deg, -2 Re u {e[2]:.4f}" for e in est))
    with open(f"{out}/ustar.json", "w") as f: json.dump(got, f, indent=0)
    return 0


def a_header(out, sol):
    """the comment lines of data/nodes_eight_a.csv and data/nodes_nine_a.csv"""
    c0, c1, c2, rms = a_fit()
    lines = [f"# best a of the map v = u/(u + a) against D, x = 1/(D - 2): a = {c0:.5f} + {c1:.4f} x + {c2:.3f} x^2, rms {rms:.1e},",
             "# least squares through " + ", ".join(f"{v} (solution {s}, D {D:g})" for s, D, v in BEST_A) + "; the last is a lower bound."]
    if os.path.exists(f"{out}/ustar.json"):
        with open(f"{out}/ustar.json") as f: got = json.load(f)
        k0, k1 = u_line(got)
        lines.append(f"# a walk takes min(that, {FRACTION} (-2 Re u_*)) with the line -2 Re u_* = {k0:.4f} + {k1:.3f} x through the means of the states below.")
        lines.append("# coef_ratio: the largest coefficient over the last 31 powers over that around 0.7 J; ustar: the mean -2 Re u_* of the state itself.")
        lines.append("# second estimate -2 Re u_* of the nearest singularity (range of three fit windows), solution D: " +
                     ", ".join(f"{k} {v[0]:.3f}-{v[1]:.3f}" for k, v in sorted(got.items(), key=lambda t: (t[0].split()[0], -float(t[0].split()[1])))))
    if int(sol) == 9:
        lines += ["# nodes_nine.csv D 19: its M_step is M 81 less M 73 at J 1200, its J_step J 1600 less J 1380, and the a step at J 1600 is 5.2e-13.",
                  "# As the lowest row it is left out of the 6 nearest rows, not 8, since it is extrapolated: 3.2e-7 (weights add to 149), 1.1e-6 with 7",
                  "# (341), 2.0e-6 with 8 (717)."]
    return lines


def low_priority_run(cmd):
    """the solver at below-normal priority, with its peak working set (Windows)"""
    class PMC(ctypes.Structure):
        _fields_ = [("cb", wt.DWORD), ("faults", wt.DWORD)] + [(n, ctypes.c_size_t) for n in ("peak_ws", "ws", "qpp", "qp", "qpnp", "qnp", "pf", "peak_pf")]
    with tempfile.TemporaryFile("w+") as so:
        p = subprocess.Popen(cmd, stdout=so, stderr=subprocess.STDOUT, creationflags=getattr(subprocess, "BELOW_NORMAL_PRIORITY_CLASS", 0))
        p.wait()
        m = PMC(); m.cb = ctypes.sizeof(m)
        if os.name == "nt":
            f = ctypes.windll.psapi.GetProcessMemoryInfo; f.argtypes = [wt.HANDLE, ctypes.c_void_p, wt.DWORD]; f(int(p._handle), ctypes.byref(m), m.cb)
        so.seek(0)
        return p.returncode, so.read(), m.peak_ws


class Walk:
    tol = "1e-6"                                                         # on the Newton step; the step after one below it moves 4e-12 at most

    def __init__(self, out, sol, exe, threads):
        self.out, self.sol, self.exe, self.threads = out, sol, exe, threads
        os.makedirs(f"{out}/states", exist_ok=True)
        self.solved = {}

    def solve(self, D, M, J, a, guess):
        """(state path or None, record)"""
        key = (D, M, J, round(a, 6))
        if key in self.solved: return self.solved[key]
        dst = f"{self.out}/states/s{self.sol}_D{D}_M{M}_J{J}_a{round(a, 6):g}.txt"
        L.write(dst + ".in", M, J, round(a, 6), guess[0], guess[1], guess[2])
        t = time.time()
        rc, text, peak = low_priority_run([self.exe, dst + ".in", dst + ".part", str(Decimal(D) - 2), "0", str(self.threads), "20", self.tol])
        sec = time.time() - t
        os.remove(dst + ".in")
        with open(f"{self.out}/solver.log", "a") as f: f.write(f"== solution {self.sol} D {D} M {M} J {J} a {a:g}: exit {rc}, {sec:.0f} s\n{text}")
        rec = dict(M=M, J=J, a=round(a, 6), seconds=round(sec, 1), peak_MB=peak >> 20, steps=len(re.findall(r"^it ", text, re.M)), exit=rc)
        if rc:
            self.solved[key] = (None, rec)
            return None, rec
        os.replace(dst + ".part", dst)
        _, _, _, w, Y, _ = L.read(dst)
        c07, cJ = coef_sizes(dst)
        rec.update(Delta=2 * math.pi / w, omega=w, A=abs(complex(Y[0, 0])), c07=c07, cJ=cJ)
        print(f"solution {self.sol} D {D} M {M} J {J} a {a:g}: coefficients {c07:.1e} at 0.7 J, {cJ:.1e} at J, ratio {cJ / c07:.2g}", flush=True)
        self.solved[key] = (dst, rec)
        return dst, rec

    def drop(self, D, keep=()):
        """removes the states of D but the ones kept"""
        for p in glob.glob(f"{self.out}/states/s{self.sol}_D{D}_M*"):
            if p.replace("\\", "/") not in [k.replace("\\", "/") for k in keep]: os.remove(p)
        self.solved = {k: v for k, v in self.solved.items() if k[0] != D}


def predicted(points, D, k=8):
    """Delta at D from the polynomial through the k points of [(D, Delta)] above D that are nearest to it"""
    near = sorted((p for p in points if float(p[0]) > float(D)), key=lambda p: float(p[0]))[:k]
    return float(sum(c * p[1] for c, p in zip(lagrange([x_of(p[0]) for p in near], x_of(D)), near)))


def lead(W, known, points, D, a, M=33, J=340):
    """a state at D and a to start the point from, or None: a solve at small M at the smallest a of the two nearest states, so that neither is
    re-expanded upward, and then a walked up at D"""
    x = x_of(D)
    a0 = min([a] + [state_a(known[u]) for u in sorted(known, key=lambda u: abs(u - x))[:2]])
    n = math.ceil((a - a0) / 0.0022)
    src = None
    for i in range(n + 1):
        ai = round(a0 + (a - a0) * i / max(n, 1), 6)
        guess = load(src, M, J, ai) if src else (2 * math.pi / predicted(points, D),) + predict(known, x, M, J, ai)[1:]
        src, rec = W.solve(D, M, J, ai, guess)
        print(f"solution {W.sol} D {D}: lead at M {M} J {J} a {ai:g}: " + (f"Delta {rec['Delta']:.6f}" if src else f"no solve, exit {rec['exit']}") + f", {rec['seconds']:.0f} s", flush=True)
        if not src: return None
    return src


def walk(out, sol, Ds, seed, exe, above, a, da, M, J, dJ, Jmax, aim, threads, free, slope=0, reset={}):
    W = Walk(out, sol, exe, threads)
    log = f"{out}/walk.jsonl"
    known = {}
    for p in sorted(glob.glob(f"{seed}/s{sol}_D*_M*.txt")):
        x = x_of(re.search(r"_D([0-9.]+)_M", p)[1])
        if x in known: raise SystemExit(f"--seed holds two states at one D: {p}")
        known[x] = p
    points = [(D, float(v)) for D, v in (p.split(":") for p in above.split(","))]
    count = 0
    if os.path.exists(log):
        with open(log) as f:
            for r in map(json.loads, f):
                if r["solution"] != sol or not r["counts"]: continue
                known[x_of(r["D"])] = f"{out}/states/{r['state']}"
                points.append((r["D"], float(r["Delta"])))
                a, M, J = r["a_next"], r["M"] - 8, r["J_next"] - (0 if "loo" in r else dJ)
                count += 1
    if "ustar" in reset:
        with open(reset["ustar"]) as f: reset["got"] = json.load(f)
    also = glob.glob(f"{reset['also']}/s{sol}_D*_M*.txt") if "also" in reset else []
    for q in sorted(also, key=state_a): known[x_of(re.search(r"_D([0-9.]+)_M", q)[1])] = q      # guesses only; the largest a of each D
    a, J, M = float(reset.get("seta", a)), int(reset.get("setJ", J)), int(reset.get("setM", M))
    todo = [D for D in Ds if not any(D == p[0] for p in points)]
    t_point = time.time()
    lowered, retry = 0, None                                             # how often a was lowered at this D
    while todo:
        D = todo[0]
        if shutil.disk_usage(out).free < free * 2 ** 30:
            print(f"solution {sol}: stopped before D {D}, under {free} GB free", flush=True)
            return 3
        x = x_of(D)
        last = min((p[0] for p in points), key=float)
        a_D = a_of(D, reset.get("got")) if "afit" in reset else round(float(reset["seta"]) + slope * (float(reset["atD"]) - float(D)) if "atD" in reset else a + slope * (float(last) - float(D)), 6)
        if retry != D: lowered, retry = 0, D
        a_D = round(min(a_D, float(reset.get("cap", 1))) - 0.002 * lowered, 4)
        own = [p for p in glob.glob(f"{out}/states/s{sol}_D{D}_M*_J*.txt") if close_in_a(p, a_D) and "_J340_" not in p]
        leadM = int(reset.get("leadM", 33))                             # 0: no lead-in, for states already close in a
        src = None if own or not leadM else lead(W, known, points, D, a_D, leadM)
        if own:
            guess0 = load(max(own, key=lambda p: int(re.search(r"_J(\d+)", p)[1])), M, J, a_D)
        else:
            guess0 = load(src, M, J, a_D) if src else None if leadM else (2 * math.pi / predicted(points, D),) + predict({u: q for u, q in known.items() if state_a(q) >= 0.97 * a_D}, x, M, J, a_D)[1:]
        recs, states, why = [], [], None if guess0 else "the lead-in at small M failed"
        dJ_n = max(dJ, 20 * math.ceil(0.15 * J / 20))                   # the J step is over at least 15% of J
        for n, (Mn, Jn) in enumerate(((M, J), (M + 8, J), (M + 8, J + dJ_n)) if guess0 else ()):
            path, rec = W.solve(D, Mn, Jn, a_D, load(states[-1], Mn, Jn, a_D) if n else guess0)
            recs.append(rec)
            if path is None:
                why = f"no solve at M {Mn} J {Jn}, exit {rec['exit']}"
                break
            if abs(rec["Delta"] - predicted(points, D)) > 0.05:          # another root; more J would only polish it
                why = f"Delta {rec['Delta']:.6f} at M {Mn} J {Jn} is another root, {predicted(points, D):.6f} expected"
                break
            states.append(path)
        if why is None:
            d0, d1, d = (r["Delta"] for r in recs)
            Ms, Js = d1 - d0, d - d1
            branch = d - cubic(points, D)
            if abs(Js) >= 1e-6 and diverged(coef_sizes(states[2])) and lowered < 3:
                print(f"solution {sol} D {D}: J step {Js:+.1e} with large last coefficients at a {a_D:g}, a lowered", flush=True)
                lowered += 1
                continue
            if abs(Js) >= 1e-6 and J + dJ_n + dJ <= Jmax:
                print(f"solution {sol} D {D}: J step {Js:+.1e} at J {J + dJ_n}, again", flush=True)
                J += dJ_n
                continue
            if abs(Ms) >= 1e-6 and M + 8 <= 73:
                print(f"solution {sol} D {D}: M step {Ms:+.1e} at M {M + 8}, again", flush=True)
                M += 8
                continue
            if abs(branch) > 1e-3: why = f"Delta {d:.6f} misses the cubic through the points above by {branch:+.1e}"
        if why is None:                                                  # the same point at a smaller map parameter, inside the window
            a2 = round(a_D - da, 6)
            path2, rec2 = W.solve(D, M + 8, J + dJ_n, a2, load(states[2], M + 8, J + dJ_n, a2))
            if path2 is None: why = f"no solve at a {a2:g}, exit {rec2['exit']}"
            elif abs(rec2["Delta"] - d) >= 1e-6 and J + dJ_n + dJ <= Jmax:      # the window in a widens with J
                print(f"solution {sol} D {D}: a step {rec2['Delta'] - d:+.1e} at J {J + dJ_n}, again", flush=True)
                J += dJ_n
                continue
        if why is not None:
            mid = f"{2 + 2 / (x + x_of(last)):.6g}"                      # half way in x
            print(f"solution {sol} D {D}: not taken, {why}", flush=True)
            with open(f"{out}/rejected.jsonl", "a") as f: f.write(json.dumps(dict(solution=sol, D=D, a=a_D, M=M + 8, J=J + dJ, why=why, solves=recs)) + "\n")
            W.drop(D)
            if float(last) - float(mid) < 0.2:
                print(f"solution {sol}: stopped before D {D}, the last point is D {last}", flush=True)
                return 2
            todo = [mid] + todo
            continue
        As = rec2["Delta"] - d
        value, state = recs[2], states[2]
        loo = leave_one_out(points, D, d)                                # from above only; rows() redoes it with the points below
        tail = coef_sizes(state)
        counts = abs(Ms) < 1e-6 and abs(Js) < 1e-6 and abs(As) < 1e-6
        J_next = J + (40 if abs(Js) > aim else 0)
        r = dict(solution=sol, D=D, Delta=f"{value['Delta']:.12f}", M=M + 8, J=J + dJ_n, a=a_D, a_other=a2, M_step=Ms, J_step=Js, a_step=As, branch=branch,
                 loo=loo, tail=tail, counts=counts, a_next=a_D, J_next=J_next, state=os.path.basename(state), seconds=value["seconds"], point_seconds=round(time.time() - t_point, 1),
                 peak_MB=max(v["peak_MB"] for v in recs + [rec2]), steps=[v["steps"] for v in recs + [rec2]], utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()))
        with open(log, "a") as f: f.write(json.dumps(r) + "\n")
        print(f"solution {sol} D {D}: Delta {r['Delta']}  M {M + 8} step {Ms:+.1e}  J {J + dJ_n} step {Js:+.1e}  a {a_D:g} step {As:+.1e}  cubic {branch:+.1e}  loo {loo:+.1e}  "
              f"{r['point_seconds']:.0f} s{'' if counts else '  does NOT count'}", flush=True)
        t_point = time.time()
        W.drop(D, keep=[state])
        todo.pop(0)
        known[x] = state
        points.append((D, value["Delta"]))
        a, J = a_D, J_next
        count += 1
        if not counts:
            print(f"solution {sol}: stopped after D {D}, a step is 1e-6 or more", flush=True)
            return 2
    return 0


def rows(sol, outs, path, solved, check, mutate):
    pts = {}
    for out in outs:
        with open(f"{out}/walk.jsonl") as f:
            for r in map(json.loads, f):
                if r["solution"] == sol:
                    pts[r["D"]] = r
    pts = sorted(pts.values(), key=lambda r: -float(r["D"]))
    if mutate == "jump": pts[-1]["Delta"] = f"{float(pts[-1]['Delta']) + 1e-2:.12f}"
    if mutate == "step": pts[0]["M_step"] = 2e-6                        # a point that counts, or the mutation changes nothing
    if mutate == "loo": pts[len(pts) // 2]["Delta"] = f"{float(pts[len(pts) // 2]['Delta']) + 3e-6:.12f}"
    if mutate == "low": pts[-1]["Delta"] = f"{float(pts[-1]['Delta']) + 5e-6:.12f}"
    with open(path, encoding="utf-8", newline="") as f: old = f.read().replace("\r\n", "\n").rstrip("\n").split("\n")
    other = [l for l in old[1:] if l.split(",")[2] != "low"]
    above = [(l.split(",")[1], float(l.split(",")[3])) for l in other if l.split(",")[1] != "inf"]
    above += [(D, float(v)) for D, v in (p.split(":") for p in solved.split(",") if p)]
    new, bad = [], []
    every = above + [(r["D"], float(r["Delta"])) for r in pts]
    for r in pts:
        miss = float(r["Delta"]) - cubic(above, r["D"])
        good = abs(r["M_step"]) < 1e-6 and abs(r["J_step"]) < 1e-6 and abs(r["a_step"]) < 1e-6
        if not abs(miss) <= 1e-3: bad.append((r["D"], miss))
        above.append((r["D"], float(r["Delta"])))
        k = 6 if r is pts[-1] else 8                                     # the lowest row is extrapolated, where 8 points weigh errors 5 times more
        loo = leave_one_out(every, r["D"], float(r["Delta"]), k)
        if not abs(loo) < 1e-6: print(f"solution {sol} D {r['D']}: leaving it out, the polynomial through the {k} nearest misses it by {loo:+.1e}")
        if good and abs(loo) < 1e-6:
            new.append(f"{sol},{r['D']},low,{r['Delta']},{r['M']},{r['J']},{r['a']:g},{abs(r['M_step']):.1e},{abs(r['J_step']):.1e},{r['seconds']:.0f}")
    text = "\n".join([old[0]] + other + new) + "\n"
    for D, miss in bad: print(f"solution {sol} D {D}: misses the cubic through the points above by {miss:+.1e}")
    if check:
        same = text == "\n".join(old) + "\n"
        print(f"{path}: {'as made from the walks' if same else 'DIFFERS from the walks'}")
    else:
        same = True
        if not bad and not mutate:
            with open(path, "w", encoding="utf-8", newline="\n") as f: f.write(text)
    ok = same and not bad
    print(("PASS" if ok else "FAIL") + f": {len(new)} low rows of solution {sol}" + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1


def state_columns(path):
    """the ustar and coef_ratio columns of the a tables"""
    c07, cJ = coef_sizes(path)
    return f"{sum(e[2] for e in u_star(path)) / 3:.4f},{cJ / c07:.2g}"


def ascan(out, sol, D, state, J, values, ref, path, exe, M, threads, check, mutate, walks=()):
    """makes data/nodes_eight_a.csv and data/nodes_nine_a.csv: how far Delta at a fixed J misses the converged value, against a: the solve of ref = a:J from STATE, then each a from its neighbor nearer the reference.
    The rows solution,D,M,J,a,Delta,miss of CSV are made from OUT/ascan.jsonl; STATE none solves nothing, and --check also writes nothing and compares."""
    log, a_ref, J_ref = f"{out}/ascan.jsonl", float(ref.split(":")[0]), int(ref.split(":")[1])
    if not check and state != "none":
        W = Walk(out, sol, exe, threads)

        def one(a, J, src):
            got, rec = W.solve(D, M, J, a, load(src, M, J, a))
            with open(log, "a", encoding="utf-8") as f: f.write(json.dumps(dict(solution=sol, D=D, ref=[a_ref, J_ref], utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()), state=got, **rec)) + "\n")
            print(f"solution {sol} D {D} M {M} J {J} a {a:g}: " + (f"Delta {rec['Delta']:.9f}" if got else f"no solve, exit {rec['exit']}") + f"  {rec['steps']} steps {rec['seconds']:.0f} s", flush=True)
            return got

        first = one(a_ref, J_ref, state)
        if not first: return 1
        for side in (sorted((v for v in values if v <= a_ref), reverse=True), sorted(v for v in values if v > a_ref)):
            src = first
            for a in side: src = one(a, J, src) or src
    with open(log, encoding="utf-8") as f:
        recs = {(r["D"], r["M"], r["J"], r["a"]): r for r in map(json.loads, f) if r["solution"] == sol and "Delta" in r}
    text = []
    for r in sorted(recs.values(), key=lambda r: (-float(r["D"]), r["M"], r["J"], r["a"])):
        base = recs[(r["D"], r["M"], r["ref"][1], r["ref"][0])]
        miss = r["Delta"] - base["Delta"] + (1e-6 if mutate == "miss" else 0)
        text.append(f"{sol},{r['D']},{r['M']},{r['J']},{r['a']:g},{r['Delta']:.12f},{miss:+.2e},{state_columns(r['state'])}")
    for w in walks:                                                      # the points of the walks, no miss
        with open(f"{w}/walk.jsonl", encoding="utf-8") as f:
            for r in sorted((v for v in map(json.loads, f) if v["solution"] == sol), key=lambda v: -float(v["D"])):
                text.append(f"{sol},{r['D']},{r['M']},{r['J']},{r['a']:g},{r['Delta']},,{state_columns(w + '/states/' + r['state'])}")
    text = "\n".join(a_header(out, sol) + ["solution,D,M,J,a,Delta,miss,ustar,coef_ratio"] + text) + "\n"
    old = open(path, encoding="utf-8").read() if os.path.exists(path) else ""
    if not check and not mutate:
        with open(path, "w", encoding="utf-8", newline="\n") as f: f.write(text)
        old = text
    print(("PASS" if old == text else "FAIL") + f": {path} {'as' if old == text else 'differs from what is'} made from {log}" + (f" (mutation {mutate})" if mutate else ""))
    return 0 if old == text else 1


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if args and args[0] == "walk":
        sys.exit(walk(os.path.abspath(args[1]), int(args[2]), args[3:], kw["seed"], os.path.abspath(kw["exe"]), kw["above"], float(kw["a"]), float(kw.get("da", 0.002)),
                      int(kw.get("M", 49)), int(kw.get("J", 300)), int(kw.get("dJ", 40)), int(kw.get("Jmax", 1000)), float(kw.get("aim", 1e-7)),
                      int(kw.get("threads", 1)), float(kw.get("free", 3.2)), float(kw.get("slope", 0)), {k: v for k, v in kw.items() if k in ("afit", "also", "cap", "leadM", "ustar", "atD", "seta", "setJ", "setM")}))
    if args and args[0] == "ustar":
        sys.exit(ustar(os.path.abspath(args[1]), args[2:]))
    if args and args[0] == "ascan":
        sys.exit(ascan(os.path.abspath(args[1]), int(args[2]), args[3], args[4], int(kw["J"]), [float(v) for v in kw["a"].split(",") if v], kw["ref"], kw["csv"],
                       os.path.abspath(kw.get("exe", "")), int(kw.get("M", 33)), int(kw.get("threads", 1)), "check" in kw, kw.get("mutate", ""),
                       [w for w in kw.get("walk", "").split(",") if w]))
    if args and args[0] == "rows":
        sys.exit(rows(int(args[1]), args[2:], kw["csv"], kw.get("above", ""), "check" in kw, kw.get("mutate", "")))
    sys.exit(__doc__)
