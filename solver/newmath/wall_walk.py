#!/usr/bin/env python3
"""wall_walk.py SOL GRID OUTDIR STATE... -- TARGET...: walk flow states of solution SOL up in D (#1326).

STATE files are solved flow states (D = line 2 + 2); the NSTATES highest are the predictor's (default 3). A step in D
starts at STEP0 (default 0.1), doubles after a solve up to MAXSTEP (0.2) and halves when predict refuses or the solve
stalls, and the walk stops below MINSTEP (0.03). Writes OUTDIR/s<SOL>_<D>_<GRID>.txt and a line per solve in
OUTDIR/walk_s<SOL>_<GRID>.log. Environment:
  FLOW_BIN   the program              SOLVE    extra keys of the solve, e.g. "it=30 max=1.0"
  CMIN       the predict's cmin (-1.5)   KILL  1 (default) stops a solve whose first residual is above 1e3 or that falls
                                            by less than 20 % over three steps after the sixth; 0 lets it run
  FLOOR      residual that counts as solved (1e-22)
  NSTATES    states in the start       SPACING  least gap in D between two states of the start (default 0)
A solve counts as solved when it prints SOLVED or its residual reaches FLOOR (1e-22), where the arithmetic stops.
"""
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("FLOW_BIN", os.path.join(HERE, "flow_period", "target", "release", "flow_period"))
MAXSTEP = float(os.environ.get("MAXSTEP", "0.2"))
MINSTEP = float(os.environ.get("MINSTEP", "0.03"))
STEP = [float(os.environ.get("STEP0", "0.1"))]
SOLVE = os.environ.get("SOLVE", "").split()
KILL = os.environ.get("KILL", "1") == "1"
NSTATES = int(os.environ.get("NSTATES", "3"))
SPACING = float(os.environ.get("SPACING", "0"))
IT = re.compile(r"\s+it (\d+) residual (\S+)")
FLOOR = float(os.environ.get("FLOOR", "1e-22"))


def dof(path):
    return float(open(path).read().split("\n")[1].split()[0]) + 2


def name(sol, d, grid, out):
    return f"{out}/s{sol}_{d:g}_{grid}.txt"


def run(args, log, watch=False):
    t = time.time()
    with open(log, "a") as lf:
        lf.write("$ " + " ".join(args) + "\n")
        lf.flush()
        p = subprocess.Popen(args, stdout=lf, stderr=subprocess.STDOUT)
        while p.poll() is None:
            time.sleep(5)
            if watch and KILL and bad(log):
                p.kill()
                p.wait()
                lf.write("# killed: residual not falling\n")
                return 1, time.time() - t
    return p.returncode, time.time() - t


def bad(log):
    r = [float(m[2]) for m in map(IT.match, open(log).read().split("$")[-1].split("\n")) if m]
    if r and r[0] > 1e3:
        return True
    return len(r) > 5 and r[-1] > 0.8 * r[-4] and r[-1] > 1e-9


def solved(log, d):
    tail = open(log).read().split("$")[-1].split("\n")
    for line in reversed(tail):
        if line.startswith("SOLVED D "):
            return abs(float(line.split()[2]) - d) < 1e-6
        if line.startswith("NOT SOLVED D "):
            r = [float(m[2]) for m in map(IT.match, tail) if m]
            return abs(float(line.split()[3]) - d) < 1e-6 and bool(r) and min(r) < FLOOR
    return False


def start(chain):
    """the NSTATES highest states, each at least SPACING below the one after it"""
    use = [chain[-1]]
    for c in reversed(chain[:-1]):
        if len(use) == NSTATES:
            break
        if dof(use[0]) - dof(c) >= SPACING - 1e-9:
            use.insert(0, c)
    return use


def main():
    sol, grid, out = sys.argv[1:4]
    rest = sys.argv[4:]
    i = rest.index("--")
    states, targets = rest[:i], [float(x) for x in rest[i + 1:]]
    os.makedirs(out, exist_ok=True)
    log = f"{out}/walk_s{sol}_{grid}.log"
    chain = sorted(states, key=dof)
    for tgt in targets:
        while dof(chain[-1]) < tgt - 1e-9:
            cur = dof(chain[-1])
            step = min(STEP[0], tgt - cur)
            while True:
                d = cur + step
                if abs(d - tgt) < 1e-9 or step >= tgt - cur - 1e-9:
                    d = tgt
                dst = name(sol, d, grid, out)
                pre = dst + ".pre"
                rc, _ = run([BIN, "predict", pre] + start(chain) + [f"d={d!r}", "cmin=" + os.environ.get("CMIN", "-1.5")], log)
                if rc == 0:
                    rc, dt = run([BIN, "solve", pre, dst] + SOLVE, log, True)
                    with open(log, "a") as lf:
                        lf.write(f"# D {d} rc {rc} {dt:.0f} s {time.strftime('%H:%M', time.gmtime())} UTC\n")
                    if solved(log, d):
                        chain.append(dst)
                        STEP[0] = min(MAXSTEP, step * 2)
                        break
                step /= 2
                STEP[0] = min(STEP[0], step)
                if step < MINSTEP:
                    with open(log, "a") as lf:
                        lf.write(f"# STOP at D {cur}: step below {MINSTEP}\n")
                    sys.exit(2)
    print("done", chain[-1])


main()
