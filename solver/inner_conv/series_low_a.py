#!/usr/bin/env python3
"""series_low_a.py: echoing solutions of D = infinity followed to low D, with a second map parameter at every point (#1326).

    series_low_a.py walk OUT SOL D... --seed=DIR --exe=EXE --above=D:Delta,... [--a=] [--da=0.002] [--M=49] [--J=300] [--dJ=40] [--Jmax=1000]
                    [--aim=1e-7] [--threads=1] [--free=3.2] [--slope=0] [--atD=] [--seta=] [--setJ=] [--setM=]
    series_low_a.py ascan OUT SOL D STATE --J=J --a=a1,a2,... --ref=a:J --csv=CSV [--exe=EXE] [--M=33] [--threads=1] [--check] [--mutate=miss]
    series_low_a.py rows SOL OUT... --csv=CSV [--above=D:Delta,...] [--check] [--mutate=jump|step]

EXE is ladder_newton_n.cpp built with -DDDNUM (branch wip/i1326-lowd-speed, ae7351cab).  At each D the solver runs at (M, J), (M + 8, J) and
(M + 8, J + dJ), each from the one before, and at (M + 8, J + dJ) with a + da.  The point counts when the M step, the J step and the a step each move Delta
by less than 1e-6 and Delta is within 1e-3 of the cubic in x = 1/(D - 2) through the four nearest points above it (--above gives the solved ones; solutions
cross, so a small residual does not show the branch).  At every second point the J step is measured at a + da as well, and the a with the smaller J step
is used from then on; the second a is above at one such point and below at the next.  --slope raises a by that much for each unit of D walked down (a larger a needs fewer powers at lower D); with --atD the first a of D is --seta + slope (atD - D).
--seta, --setJ and --setM replace the a, J and M a resumed walk would take up.  A state of D already in OUT/states starts that D, the one with most powers.  A J or M step of 1e-6 or more redoes the point at J + dJ or M + 8; a failed solve or a miss of the cubic halves the step in D, and a step below 0.2 ends the walk.  --seed holds the states s<SOL>_D<D>_M*.txt that start it,
one for each D.  Only the states of the value of each point are kept.

rows writes the points that count as rows of kind low into CSV (solver/inner_conv/data/nodes_eight.csv, nodes_nine.csv), keeping its other rows; --check
compares instead.  It tests each point against the cubic again and exits 1 if one misses; --mutate=jump moves one Delta by 1e-2, and step gives one point
an M step of 2e-6 (with --check, exit 1).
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
    """whether a state keeps at least 150 powers when re-expanded to a"""
    return powers_kept(state_a(path), a) >= 150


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
        rc, text, peak = low_priority_run([self.exe, dst + ".in", dst + ".part", str(Decimal(D) - 2), "0", str(self.threads), "20", "1e-12"])
        sec = time.time() - t
        os.remove(dst + ".in")
        with open(f"{self.out}/solver.log", "a") as f: f.write(f"== solution {self.sol} D {D} M {M} J {J} a {a:g}: exit {rc}, {sec:.0f} s\n{text}")
        rec = dict(M=M, J=J, a=round(a, 6), seconds=round(sec, 1), peak_MB=peak >> 20, steps=len(re.findall(r"^it ", text, re.M)), exit=rc)
        if rc:
            self.solved[key] = (None, rec)
            return None, rec
        os.replace(dst + ".part", dst)
        _, _, _, w, Y, _ = L.read(dst)
        rec.update(Delta=2 * math.pi / w, omega=w, A=abs(complex(Y[0, 0])))
        self.solved[key] = (dst, rec)
        return dst, rec

    def drop(self, D, keep=()):
        """removes the states of D but the ones kept"""
        for p in glob.glob(f"{self.out}/states/s{self.sol}_D{D}_M*"):
            if p.replace("\\", "/") not in [k.replace("\\", "/") for k in keep]: os.remove(p)
        self.solved = {k: v for k, v in self.solved.items() if k[0] != D}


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
                a, M, J = r["a_next"], r["M"] - 8, r["J_next"] - dJ
                count += 1
    a, J, M = float(reset.get("seta", a)), int(reset.get("setJ", J)), int(reset.get("setM", M))
    todo = [D for D in Ds if not any(D == p[0] for p in points)]
    t_point = time.time()
    while todo:
        D = todo[0]
        if shutil.disk_usage(out).free < free * 2 ** 30:
            print(f"solution {sol}: stopped before D {D}, under {free} GB free", flush=True)
            return 3
        x = x_of(D)
        last = min((p[0] for p in points), key=float)
        a_D = round(float(reset["seta"]) + slope * (float(reset["atD"]) - float(D)) if "atD" in reset else a + slope * (float(last) - float(D)), 6)
        own = [p for p in glob.glob(f"{out}/states/s{sol}_D{D}_M*_J*.txt") if close_in_a(p, a_D)]
        if own:
            guess0 = load(max(own, key=lambda p: int(re.search(r"_J(\d+)", p)[1])), M, J, a_D)
        else:                                                            # omega from the cubic in Delta, which is good to about 1e-5
            guess0 = (2 * math.pi / cubic(points, D),) + predict(known, x, M, J, a_D)[1:]
        recs, states, why = [], [], None
        for n, (Mn, Jn) in enumerate(((M, J), (M + 8, J), (M + 8, J + dJ))):
            path, rec = W.solve(D, Mn, Jn, a_D, load(states[-1], Mn, Jn, a_D) if n else guess0)
            recs.append(rec)
            if path is None:
                why = f"no solve at M {Mn} J {Jn}, exit {rec['exit']}"
                break
            states.append(path)
        if why is None:
            d0, d1, d = (r["Delta"] for r in recs)
            Ms, Js = d1 - d0, d - d1
            branch = d - cubic(points, D)
            if abs(Js) >= 1e-6 and J + 2 * dJ <= Jmax:
                print(f"solution {sol} D {D}: J step {Js:+.1e} at J {J + dJ}, again", flush=True)
                J += dJ
                continue
            if abs(Ms) >= 1e-6 and M + 8 <= 73:
                print(f"solution {sol} D {D}: M step {Ms:+.1e} at M {M + 8}, again", flush=True)
                M += 8
                continue
            if abs(branch) > 1e-3: why = f"Delta {d:.6f} misses the cubic through the points above by {branch:+.1e}"
        if why is None:                                                  # the same point at a second map parameter
            a2 = round(a_D + (da if (count // 2) % 2 == 0 else -da), 6)
            path2, rec2 = W.solve(D, M + 8, J + dJ, a2, load(states[2], M + 8, J + dJ, a2))
            if path2 is None: why = f"no solve at a {a2:g}, exit {rec2['exit']}"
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
        value, state, a_used, Ju, other = recs[2], states[2], a_D, Js, a2
        if count % 2 == 0:                                               # which a has the smaller J step
            path1, rec1 = W.solve(D, M + 8, J, a2, load(states[1], M + 8, J, a2))
            if path1 is not None and abs(rec2["Delta"] - rec1["Delta"]) < abs(Js):
                value, state, a_used, Ju, other = rec2, path2, a2, rec2["Delta"] - rec1["Delta"], a_D
                As = d - rec2["Delta"]
        counts = abs(Ms) < 1e-6 and abs(Ju) < 1e-6 and abs(As) < 1e-6
        J_next = J + dJ + (dJ if abs(Ju) > aim and J + 2 * dJ <= Jmax else 0)
        r = dict(solution=sol, D=D, Delta=f"{value['Delta']:.12f}", M=M + 8, J=J + dJ, a=a_used, a_other=other, M_step=Ms, J_step=Ju, a_step=As, branch=branch,
                 counts=counts, a_next=a_used, J_next=J_next, state=os.path.basename(state), seconds=value["seconds"], point_seconds=round(time.time() - t_point, 1),
                 peak_MB=max(v["peak_MB"] for v in recs + [rec2]), steps=[v["steps"] for v in recs + [rec2]], utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()))
        with open(log, "a") as f: f.write(json.dumps(r) + "\n")
        print(f"solution {sol} D {D}: Delta {r['Delta']}  M {M + 8} step {Ms:+.1e}  J {J + dJ} step {Ju:+.1e}  a {a_used:g} step {As:+.1e}  cubic {branch:+.1e}  "
              f"{r['point_seconds']:.0f} s{'' if counts else '  does NOT count'}", flush=True)
        t_point = time.time()
        W.drop(D, keep=[state])
        todo.pop(0)
        known[x] = state
        points.append((D, value["Delta"]))
        a, J = a_used, J_next - dJ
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
                if r["solution"] == sol: pts[r["D"]] = r
    pts = sorted(pts.values(), key=lambda r: -float(r["D"]))
    if mutate == "jump": pts[-1]["Delta"] = f"{float(pts[-1]['Delta']) + 1e-2:.12f}"
    if mutate == "step": pts[-1]["M_step"] = 2e-6
    with open(path, encoding="utf-8", newline="") as f: old = f.read().replace("\r\n", "\n").rstrip("\n").split("\n")
    other = [l for l in old[1:] if l.split(",")[2] != "low"]
    above = [(l.split(",")[1], float(l.split(",")[3])) for l in other if l.split(",")[1] != "inf"]
    above += [(D, float(v)) for D, v in (p.split(":") for p in solved.split(",") if p)]
    new, bad = [], []
    for r in pts:
        miss = float(r["Delta"]) - cubic(above, r["D"])
        good = abs(r["M_step"]) < 1e-6 and abs(r["J_step"]) < 1e-6 and abs(r["a_step"]) < 1e-6
        if not abs(miss) <= 1e-3: bad.append((r["D"], miss))
        above.append((r["D"], float(r["Delta"])))
        if good:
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


def ascan(out, sol, D, state, J, values, ref, path, exe, M, threads, check, mutate):
    """makes data/nodes_eight_a.csv and data/nodes_nine_a.csv: how far Delta at a fixed J misses the converged value, against a: the solve of ref = a:J from STATE, then each a from its neighbor nearer the reference.
    The rows solution,D,M,J,a,Delta,miss of CSV are made from OUT/ascan.jsonl; --check solves nothing and compares CSV with the records."""
    log, a_ref, J_ref = f"{out}/ascan.jsonl", float(ref.split(":")[0]), int(ref.split(":")[1])
    if not check:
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
        text.append(f"{sol},{r['D']},{r['M']},{r['J']},{r['a']:g},{r['Delta']:.12f},{miss:+.2e}")
    text = "\n".join(["solution,D,M,J,a,Delta,miss"] + text) + "\n"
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
                      int(kw.get("threads", 1)), float(kw.get("free", 3.2)), float(kw.get("slope", 0)), {k: v for k, v in kw.items() if k in ("atD", "seta", "setJ", "setM")}))
    if args and args[0] == "ascan":
        sys.exit(ascan(os.path.abspath(args[1]), int(args[2]), args[3], args[4], int(kw["J"]), [float(v) for v in kw["a"].split(",") if v], kw["ref"], kw["csv"],
                       os.path.abspath(kw.get("exe", "")), int(kw.get("M", 33)), int(kw.get("threads", 1)), "check" in kw, kw.get("mutate", "")))
    if args and args[0] == "rows":
        sys.exit(rows(int(args[1]), args[2:], kw["csv"], kw.get("above", ""), "check" in kw, kw.get("mutate", "")))
    sys.exit(__doc__)
