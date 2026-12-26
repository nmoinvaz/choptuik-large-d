#!/usr/bin/env python3
"""The sixth echoing solution (#1326) solved at a list of D, one after the other, with ladder_reduce.py on its own quotients.

    python3 sixth_walk.py OUTDIR --states 'GLOB[,GLOB]' --grid D1,D2,... [--M 32 --kf 7 --check_kf 9 --deg 4
        --kc 260 --ks 500 --threads 2 --jump 3e-3 --mid 6 --cap 7200 --mutate none|jump] [--allow_unraw]
    python3 sixth_walk.py --prep STATE.npz OUT.npz --M 48
    python3 sixth_walk.py --guess D OUT.npz --states 'GLOB[,GLOB]' --M 48 [--deg 4]

The D of --grid are taken in their order, up or down. A state on --M points is the guess's source: the guess is the polynomial
in 1/(D - 2) through the --deg + 1 nearest of them, and every solved D joins them. At each D: the stages of --kf with the tail
held by the quotients of the nearest state (ladder_start.py index, its own quotients, never another solution's), then the last
stage again on the solved state's own quotients, then --check_kf (two more free harmonics). OUTDIR/walk.jsonl has one row per
D: the last Delta, the change from the own quotients (tie) and from the two harmonics (kf), the guess and its miss.

A D that does not solve is put off and the D halfway in 1/(D - 2) to the nearest state is solved first, up to --mid times in a
row (kept as a row too). Exit 1 when a D cannot be reached, exit 2 where |Delta - guess| is over --jump: a false root or
another solution. --mutate=jump adds 1 to the first guess, which must exit 2. A check or re-tie whose residual starts under the
solver's tolerance never computes s and so checks nothing: it is run again with --shift=1e-4.

The table hp/data/points_1326s6.csv is written from these states and those of sixth_grid.py. Other solvers' states of D 46, 50
and 74, and a second chain's of D 40, serve as checks only. --drop leaves out the rows below D 45, which the center series
does not confirm, and --misses raises each error to the distance from that series (sixth_vs_series.py, run on a table made
without --drop or --misses at --bar=1,
so that D 40's distance is kept too). The same line with --check in place of --csv checks it, and with --mutate=bump --bump=1e-2 must fail:

    python3 fourth_solution_low.py table RAW/I1326-1326s6 --solution=6 --cols=8 --line=Delta --error=largest --bar=1e-3 \
        --also=RAW/I1326-1326s6/prior/t5_grid6_D50.npz,RAW/I1326-1326s6/prior/m64_6_50.npz,RAW/I1326-1326s6/prior/m48_6_74f_point.npz,RAW/I1326-1326s6/prior/D46_m48.npz,RAW/I1326-1326s6/prior/D74_m32.npz,RAW/I1326-1326s6/check/ties260/D40k11.npz \\
        --drop=35,36.122449,37.323944,40 --misses=data/points_1326s6_series.csv --csv=data/points_1326s6.csv

--prep writes a state resampled to --M points in tau with the Moebius parameter of the horizon series set to 0: with 8, a
good state's residual on 48 points is of order 1 (notes/ECHO_LADDER.md section 9). --guess writes the polynomial in
1/(D - 2) through the --deg + 1 states nearest to D, each brought to --M points first: a start for sixth_grid.py.
"""
import argparse
import glob
import json
import math
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402

import second_full as sf  # noqa: E402
from fourth_low_walk import ENV  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402


def prep(src, out, M):
    from form_s import resample_s
    from octo_corrector import load_o, save_o
    z, meta = load_o(src)
    if int(meta["M"]) != M:
        z = resample_s(z, int(meta["M"]), M, len(meta["nodes"]))
    save_o(out, z, dict(meta, M=M, hmob=0.0, solved=False))


def paths_of(globs):
    return [os.path.abspath(p) for g in globs.split(",") for p in sorted(glob.glob(os.path.expanduser(g)))]


def guess_state(D_str, out, globs, M, deg):
    from form_s import resample_s
    from octo_corrector import load_o, save_o
    from second_walk import plain
    D = mp.mpf(D_str)
    states = list({p["D"]: p for p in map(sf.read, paths_of(globs))}.values())
    near = sorted(states, key=lambda p: abs(1 / (p["D"] - 2) - 1 / (D - 2)))[:deg + 1]
    sts = []
    for p in near:
        z, meta = load_o(p["path"])
        K = len(meta["nodes"])
        if int(meta["M"]) != M:
            z, meta = resample_s(z, int(meta["M"]), M, K), dict(meta, M=M)
        sts.append((z, meta))
    z = plain(sts, D_str, M, len(sts[0][1]["nodes"]))
    save_o(out, z, dict(sts[0][1], D=float(D), D_str=D_str, hmob=0.0 if M > 32 else sts[0][1]["hmob"], solved=False))
    print(f"guess at D {D_str} from D {' '.join(name_of(p['D']) for p in near)}: Delta {mp.nstr(mp.fsum(mp.mpf(float(q[-1])) for q in z), 20)}")


def run(script, argv, log, cap):
    """exit code of hp/script, or "cap" """
    with open(log, "a") as f:
        f.write(f"$ {script} {' '.join(argv)}\n")
        f.flush()
        try:
            return subprocess.run([sys.executable, "-u", os.path.join(HERE, script), *argv], stdout=f, stderr=subprocess.STDOUT,
                                  env=dict(os.environ, **ENV), timeout=cap).returncode
        except subprocess.TimeoutExpired:
            return "cap"


def name_of(D):
    return mp.nstr(D, 10, strip_zeros=True).removesuffix(".0")


def unstepped(log):
    """how many points of log's solves ended with s exactly 0: |F| was under the tolerance before any step, so s was never computed"""
    with open(log) as f:
        return f.read().count("|s| 0.0e+00")


def last_record(path):
    with open(path + ".jsonl") as f:
        return json.loads(f.read().splitlines()[-1])


def set_aside(folder, Ds):
    """a failed D's files keep their content under a .failedN name"""
    n = len(glob.glob(os.path.join(folder, f"D{Ds}.failed*.log")))
    for pattern in (f"D{Ds}.log", f"D{Ds}.npz*", f"D{Ds}_*", f"D{Ds}own*", f"D{Ds}k*", f"D{Ds}.*.json"):
        for p in glob.glob(os.path.join(folder, pattern)):
            if ".failed" not in os.path.basename(p):
                os.rename(p, os.path.join(folder, os.path.basename(p).replace(f"D{Ds}", f"D{Ds}.failed{n}", 1)))


def point(D, states, a, mutate):
    """the walk's row at D, and the solved state's path or None"""
    Ds, t0 = name_of(D), time.time()
    near = sorted(states, key=lambda p: abs(1 / (p["D"] - 2) - 1 / (D - 2)))[:a.deg + 1]
    with mp.workdps(60):
        guess = sf.lagrange(near, D) + (1 if mutate == "jump" else 0)
    at = lambda s: os.path.join(a.outdir, s)          # noqa: E731
    log, ks = at(f"D{Ds}.log"), max(a.ks, math.ceil(1.5 * float(D)) + 20)
    options = [f"--D={Ds}", f"--M={a.M}", f"--ks={ks}", f"--kc={a.kc}", "--approach=held", f"--threads={a.threads}", "--show=1"]
    row = dict(D=Ds, M=a.M, kc=a.kc, ks=ks, states=[name_of(p["D"]) for p in near], guess=mp.nstr(guess, 20), passed=False)

    def quotients(state, tag):
        out = at(f"D{Ds}.{tag}.json")
        rc = run("ladder_start.py", ["index", at("index_guess.npz"), out, f"--states=6:{state}", "--n=6"], log, a.cap)
        return out if rc == 0 else None

    def solve(argv, out):
        before = unstepped(log) if os.path.exists(log) else 0
        rc = run("ladder_reduce.py", argv, log, a.cap)
        if rc == 0 and argv[0] != "walk" and unstepped(log) > before:     # such a solve checks nothing: move it off and solve back
            rc = run("ladder_reduce.py", [*argv, "--shift=1e-4"], log, a.cap)
        return rc == 0 and os.path.exists(out)

    q = quotients(near[0]["path"], "from")
    first = at(f"D{Ds}.npz")
    ok = q is not None and solve(["walk", a.outdir, "--states=" + ",".join(p["path"] for p in near), f"--deg={len(near) - 1}",
                                  f"--kf={a.kf}", f"--tail={a.kf.split(',')[0]}", f"--quot={q}", *options], first)
    best, kf = first, int(a.kf.split(",")[-1])
    if ok:
        walked = mp.mpf(last_record(first)["Delta"])
        row.update(walk=mp.nstr(walked, 36), miss=float(walked - guess))
        q = quotients(first, "own")
        own = at(f"D{Ds}own.npz")
        ok = q is not None and solve([first, own, f"--kf={kf}", f"--tail={kf}", f"--quot={q}", *options], own)
        if ok:
            best = own
            row.update(tie=float(mp.mpf(last_record(own)["Delta"]) - walked))
    if ok and a.check_kf:
        more = at(f"D{Ds}k{a.check_kf}.npz")
        was = mp.mpf(last_record(best)["Delta"])
        if solve([best, more, f"--kf={a.check_kf}", f"--tail={kf}", f"--quot={q}", *options], more):
            best, kf = more, a.check_kf
            row.update(more=float(mp.mpf(last_record(more)["Delta"]) - was))
        else:
            row.update(more_failed=True)
    if ok:
        r = last_record(best)
        row.update(Delta=r["Delta"], A=r["A"], h3_h1=r["h"]["3"] / r["h"]["1"], F=r["F"], passed=True)
    row.update(kf=kf, seconds=round(time.time() - t0))
    return row, best if ok else None


def walk(a):
    path = os.path.join(a.outdir, "walk.jsonl")
    require_raw(path, allow=a.allow_unraw)
    os.makedirs(a.outdir, exist_ok=True)
    states = list({p["D"]: p for p in map(sf.read, paths_of(a.states))}.values())
    states = [p for p in states if int(p["meta"]["M"]) == a.M]
    if not states:
        raise SystemExit(f"STOP: no state on {a.M} points")
    mutate = a.mutate
    for target in a.grid.split(","):
        stack = [mp.mpf(target)]
        while stack:
            D = stack[-1]
            row, state = point(D, states, a, mutate)
            mutate = "none"
            with open(path, "a") as f:
                f.write(json.dumps(row) + "\n")
            print(f"D {row['D']}: {'PASS' if row['passed'] else 'FAIL'} Delta {row.get('Delta')} miss {row.get('miss')} tie {row.get('tie')} "
                  f"kf {row['kf']} change {row.get('more')} A {row.get('A')}, {row['seconds']} s", flush=True)
            if state:
                if abs(row["miss"]) > a.jump:
                    print(f"STOP at D {row['D']}: Delta is {row['miss']:+.2e} from the guess, over {a.jump:g}", flush=True)
                    return 2
                states = [p for p in states if p["D"] != D] + [sf.read(state)]
                stack.pop()
                continue
            set_aside(a.outdir, name_of(D))
            if len(stack) > a.mid:
                print(f"STOP: D {target} not reached, D {name_of(D)} does not solve", flush=True)
                return 1
            with mp.workdps(30):
                from_D = min((p["D"] for p in states), key=lambda d: abs(1 / (d - 2) - 1 / (D - 2)))
                stack.append(mp.mpf(mp.nstr(2 + 2 / (1 / (from_D - 2) + 1 / (D - 2)), 8)))
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir", nargs="?")
    ap.add_argument("--prep", nargs=2)
    ap.add_argument("--guess", nargs=2)
    ap.add_argument("--states")
    ap.add_argument("--grid")
    for name, value in (("M", 32), ("check_kf", 9), ("deg", 4), ("kc", 260), ("ks", 500), ("threads", 2), ("mid", 6)):
        ap.add_argument(f"--{name}", type=int, default=value)
    ap.add_argument("--kf", default="7")
    ap.add_argument("--jump", type=float, default=3e-3)
    ap.add_argument("--cap", type=float, default=7200.0)
    ap.add_argument("--mutate", default="none", choices=["none", "jump"])
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    mp.mp.dps = 60
    if a.prep:
        prep(*a.prep, a.M)
        return 0
    if a.guess:
        guess_state(*a.guess, a.states, a.M, a.deg)
        return 0
    return walk(a)


if __name__ == "__main__":
    sys.exit(main())
