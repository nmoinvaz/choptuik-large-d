#!/usr/bin/env python3
"""The third or fourth echoing solution walked up in D from its solved states, one D at a time (#1326).

    python3 up_walk.py OUTDIR --name sol3 --inputs IN.json --states 'GLOB[,GLOB]' --D 1500,2000,3000 [--threads 2 --deg 3
        --kc 220 --harm 5,7,9,11 --h13 none|first|full --cap_h 16 --floor 10 --mutate none|miss] [--allow_unraw]

IN.json is second_seed.py's `inputs` of the solution's D = infinity zero. The states are solved ones with the same
harmonics free (release_ls_h11 states). Each D is made as the second solution's walk was (I1326-mm5 walk_own.sh):
second_walk.py starts from the D = infinity field plus the corrections of the nearest deg + 1 solved states in 1/(D - 2),
form_s.py jump solves it with harmonics 5 to 13 held, and form_s.py release_ls frees --harm in one run. Harmonic 13 stays
held unless --h13 is given: `first` reads its first step from release_ls and stops there (the row's h13_step), `full`
goes on while that step is under 1e-8. A point that fails is made again from the D halfway to the last solved one in
1/(D - 2), then the walk stops, exit 2.

The miss is the solved Delta less the start's polynomial. The walk stops, exit 3, after a point whose miss is over --floor
times the spread (the polynomial's change from one degree less). --mutate=miss multiplies the first miss by 1e6, and the
walk must then exit 3. One line per solved point in OUTDIR/walk.jsonl; a restart reads its states back.
"""
import argparse
import glob
import json
import math
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402

from raw_out import FLAG, HELP, require_raw  # noqa: E402

ENV = dict(HP_EXACT_RECIP="1", HP_EXACT_DMAT="1", HP_HORIZON_RELAXED="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
           PYTHONUTF8="1")
REL = ("--kmax 13 --jac qq --res od --tol 1e-44 --tol_h 1e-24 --ddelta 1e-14 --it_in 20 --own 1 --outer 8 "
       "--inner_chord 0").split()


def sh(script, argv, log, deadline):
    """run one of this directory's scripts, appending to log; the return code, or 'cap'"""
    left = deadline - time.time()
    if left <= 0:
        return "cap"
    try:
        with open(log, "a") as f:
            return subprocess.run([sys.executable, "-u", os.path.join(HERE, script), *argv], stdout=f,
                                  stderr=subprocess.STDOUT, env=dict(os.environ, **ENV), timeout=left).returncode
    except subprocess.TimeoutExpired:
        return "cap"


def read(path):
    from octo_corrector import load_o
    z, m = load_o(path)
    return dict(path=path, D=float(m["D_str"]), D_str=m["D_str"], z=z, meta=m)


def delta_of(st):
    from octo_corrector import delta_digits
    return mp.mpf(delta_digits(st["z"], 40))


def nearest(states, D, k):
    """the k states nearest D in 1/(D - 2), those with the most free harmonics first on ties"""
    t = 1 / (D - 2)
    return sorted(states, key=lambda s: abs(1 / (s["D"] - 2) - t))[:k]


def extrapolate(states, D, deg):
    """Delta at D from the polynomial in 1/(D - 2) through the deg + 1 nearest states"""
    with mp.workdps(40):
        sts = nearest(states, D, deg + 1)
        xs = [1 / (mp.mpf(s["D_str"]) - 2) for s in sts]
        x = 1 / (mp.mpf(D) - 2)
        ds = [delta_of(s) for s in sts]
        return mp.fsum(d * mp.fprod((x - b) / (a - b) for b in xs if b is not a) for a, d in zip(xs, ds))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--states", required=True)
    ap.add_argument("--D", required=True)
    ap.add_argument("--harm", default="5,7,9,11")
    ap.add_argument("--h13", default="none", choices=["none", "first", "full"])
    ap.add_argument("--name", required=True, help="the solution's label in the rows")
    for name, value in (("threads", 2), ("deg", 3), ("kc", 220)):
        ap.add_argument(f"--{name}", type=int, default=value)
    for name, value in (("cap_h", 16.0), ("floor", 10.0)):
        ap.add_argument(f"--{name}", type=float, default=value)
    ap.add_argument("--mutate", default="none", choices=["none", "miss"])
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    walk = os.path.join(a.outdir, "walk.jsonl")
    require_raw(walk, allow=a.allow_unraw)
    os.makedirs(a.outdir, exist_ok=True)
    deadline = time.time() + a.cap_h * 3600
    commit = subprocess.run(["git", "-C", HERE, "rev-parse", "--short=8", "HEAD"], capture_output=True, text=True).stdout.strip()
    paths = [os.path.abspath(p) for g in a.states.split(",") for p in sorted(glob.glob(os.path.expanduser(g)))]
    states = [read(p) for p in paths]
    for r in (json.loads(x) for x in open(walk)) if os.path.exists(walk) else []:
        if r.get("state") and os.path.exists(r["state"]):
            states.append(read(r["state"]))
    mutate = a.mutate
    unraw = [FLAG] if a.allow_unraw else []
    todo = [float(x) for x in a.D.split(",")]
    harms = [int(x) for x in a.harm.split(",")]

    def say(msg):
        print(f"{time.strftime('%F %T', time.gmtime())} {msg}", flush=True)

    def point(D):
        """solve one D: the row, or None"""
        nonlocal mutate
        tag = f"D{D:g}"
        P = os.path.join(a.outdir, tag)
        n = 1
        while os.path.exists(P):
            P = os.path.join(a.outdir, f"{tag}_try{n}")
            n += 1
        os.makedirs(P)
        log = os.path.join(P, "run.log")
        t0 = time.time()
        sec = {}
        use = nearest(states, D, a.deg + 1)
        forecast = extrapolate(states, D, a.deg)
        lower = extrapolate(states, D, a.deg - 1) if a.deg > 0 else forecast
        spread = abs(forecast - lower)
        guess = os.path.join(P, "guess.npz")
        rc = sh("second_walk.py", [a.inputs, guess, f"--D={D:g}", "--states=" + ",".join(s["path"] for s in use),
                                   f"--deg={len(use) - 1}"], log, deadline)
        if rc != 0:
            say(f"D {D:g}: no start (rc {rc})")
            return None
        ks = math.ceil(1.5 * (D - 2)) + 20
        mob = max(8.0, (D - 2) / 400.0)
        t = time.time()
        rc = sh("form_s.py", ["jump", P, "--D", f"{D:g}", "--states_s", guess, "--deg", "0", "--held", "1", "--mob", f"{mob:g}",
                              "--ks", str(ks), "--kc", str(a.kc), "--delta", "fit", "--tol", "1e-26", "--it_max", "20", "--own",
                              "1", "--jac", "qq", "--res", "od", "--threads", str(a.threads), "--disc", "0", "--ham", "0",
                              "--commit", commit, *unraw], os.path.join(P, "jump.log"), deadline)
        sec["held"] = round(time.time() - t)
        DF = f"{D:.4f}"
        held = os.path.join(P, f"jump_s_D{DF}.npz")
        if rc != 0 or not re.search(r"^  converged", open(os.path.join(P, "jump.log")).read(), re.M):
            say(f"D {D:g}: the held solve did not converge (rc {rc})")
            return None
        t = time.time()
        R = os.path.join(P, "rls")
        rc = sh("form_s.py", ["release_ls", held, R, "--harm", a.harm, *REL, "--threads", str(a.threads), "--commit", commit,
                              *unraw], os.path.join(P, "rls.log"), deadline)
        sec["release"] = round(time.time() - t)
        text = open(os.path.join(P, "rls.log")).read()
        for h in harms:
            if not re.search(rf"^  h{h} outer .*: released", text, re.M):
                say(f"D {D:g}: harmonic {h} is not released (rc {rc})")
                return None
        cur = os.path.join(R, f"release_ls_h{harms[-1]}_D{DF}.npz")
        st = read(cur)
        steps = {}
        for r in (json.loads(x) for x in open(os.path.join(R, "release_ls.jsonl"))):
            if r.get("accepted"):
                steps[str(r["harm"])] = steps.get(str(r["harm"]), 0.0) + r["dDelta_full"]
        row = dict(solution=a.name, D=D, D_str=st["D_str"], M=int(st["meta"]["M"]), kf=harms[-1], ks=ks, kc=a.kc, mob=mob,
                   Delta=mp.nstr(delta_of(st), 30), held_Delta=mp.nstr(delta_of(read(held)), 30), steps=steps, F=st["meta"].get("F"),
                   forecast=mp.nstr(forecast, 20), spread=mp.nstr(spread, 3), h13_first_order=st["meta"].get("full_dDelta_first_order"),
                   state=cur, stage_seconds=sec, threads=a.threads, commit=commit, utc=time.strftime("%F %T", time.gmtime()))
        if a.h13 != "none":
            t = time.time()
            Q = os.path.join(P, "h13")
            os.makedirs(Q)
            lg = os.path.join(Q, "rls.log")
            with open(lg, "w") as f:
                pr = subprocess.Popen([sys.executable, "-u", os.path.join(HERE, "form_s.py"), "release_ls", cur, Q, "--harm", "13", *REL,
                                       "--threads", str(a.threads), "--commit", commit, *unraw], stdout=f, stderr=subprocess.STDOUT,
                                      env=dict(os.environ, **ENV))
            step = None
            while pr.poll() is None and time.time() < deadline:
                m = re.search(r"harmonic-13 step ([0-9.e+-]+)", open(lg).read())
                if m:
                    step = float(m.group(1))
                    if a.h13 == "first" or step >= 1e-8:
                        pr.terminate()
                        break
                time.sleep(10)
            pr.wait()
            row["h13_step"] = step
            sec["h13"] = round(time.time() - t)
            if a.h13 == "full" and re.search(r"^  h13 outer .*: released", open(lg).read(), re.M):
                row["h13_Delta"] = mp.nstr(delta_of(read(os.path.join(Q, f"release_ls_h13_D{DF}.npz"))), 30)
        row["seconds"] = round(time.time() - t0)
        miss = mp.mpf(row["Delta"]) - forecast
        if mutate == "miss":
            miss, mutate = miss * 10**6, "none"
        row["miss"] = mp.nstr(miss, 4)
        row["miss_over_spread"] = mp.nstr(abs(miss) / spread, 4) if spread else None
        with open(walk, "a") as f:
            f.write(json.dumps(row) + "\n")
        states.append(st)
        say(f"D {D:g}: Delta {row['Delta']}, miss {row['miss']} (spread {row['spread']}), {row['seconds']} s")
        row["_stop"] = bool(spread) and abs(miss) > a.floor * spread
        return row

    done = [s["D"] for s in states]
    for D in todo:
        r = point(D)
        if r is None:
            last = min(done, key=lambda d: abs(d - D))
            mid = round(2 + 2 / (1 / (last - 2) + 1 / (D - 2)), 1)
            say(f"D {D:g}: tried again from D {mid:g}")
            if point(mid) is None:
                say(f"STOP: no step to D {mid:g} either")
                sys.exit(2)
            r = point(D)
            if r is None:
                say(f"STOP: D {D:g} fails twice")
                sys.exit(2)
        done.append(D)
        if r["_stop"]:
            say(f"STOP: the miss at D {D:g} is over {a.floor:g} spreads")
            sys.exit(3)
    say("end: all points solved")


if __name__ == "__main__":
    main()
