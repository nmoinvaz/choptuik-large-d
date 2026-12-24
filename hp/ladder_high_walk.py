#!/usr/bin/env python3
"""Walk one echoing solution up in D with ladder_reduce.py, one D at a time, each D with its own horizon length (#1326).

    python3 ladder_high_walk.py OUTDIR --states=S1.npz,S2.npz,... --D=170:504,200:504 [--kf=5,7] [--deg=2] [--threads=4]
            [--mutate=left] [--tail=5 --quot=Q.json] [--kc=260] [--top=23]

--D lists D:ks. Each D starts from the polynomial in 1/(D - 2) through the deg + 1 nearest of the given and the already
solved states, and its log is OUTDIR/D{D}.log. A D whose start is not near the solution is ended at once: the largest
first gain after "directions taken again" below --min_gain (1e17), or |s| at the first point above --max_s (1e-14). The
walk ends at the first D that is not solved, with exit code 1.
"""
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def main(argv):
    o = dict(states="", D="", kf="5,7", deg="2", threads="4", mutate="none", tail="0", quot="", kc="0", top="0", min_gain="1e17",
             max_s="1e-14")
    pos = []
    for a in argv:
        if a.startswith("--"):
            key, v = a[2:].split("=", 1)
            if key not in o:
                raise SystemExit(f"unknown option --{key}")
            o[key] = v
        else:
            pos.append(a)
    folder = os.path.abspath(pos[0])
    os.makedirs(folder, exist_ok=True)
    states = [os.path.abspath(p) for p in o["states"].split(",")]
    for item in o["D"].split(","):
        D, ks = item.split(":")
        cmd = [sys.executable, "-u", os.path.join(HERE, "ladder_reduce.py"), "walk", folder, "--states=" + ",".join(states),
               f"--D={D}", f"--ks={ks}", "--near=1e-10", "--approach=held", "--dt=0.05", "--dt_max=0.2"]
        cmd += [f"--{k}={o[k]}" for k in ("kf", "deg", "threads", "mutate")]
        if o["tail"] != "0":
            cmd += [f"--tail={o['tail']}", f"--quot={os.path.abspath(o['quot'])}"]
        cmd += [f"--{k}={o[k]}" for k in ("kc", "top") if o[k] != "0"]
        t0, again, far = time.time(), False, ""
        with open(os.path.join(folder, f"D{D}.log"), "a") as log:
            log.write("cmd " + " ".join(cmd) + "\n")
            p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            for line in p.stdout:
                log.write(line)
                log.flush()
                gains = re.search(r"directions taken again.*gains ([0-9.e+]+)", line)
                if gains:
                    again = float(gains.group(1)) >= float(o["min_gain"])
                    last = float(gains.group(1))
                first = re.search(r"\|t\| 0\.000000: \|s\| ([0-9.e+-]+)", line)
                if first and float(first.group(1)) > float(o["max_s"]):
                    far = f"|s| {first.group(1)} at the first point"
                if first and not again:
                    far = f"first gain {last:.0e}"
                if far:
                    p.kill()
                    break
            rc = p.wait()
            end = f"STOP: the start is not near the solution: {far}" if far else f"rc {rc}"
            log.write(end + "\n")
        print(f"D {D}, ks {ks}: {end}, {time.time() - t0:.0f} s", flush=True)
        if rc or far:
            return 1
        states.append(os.path.join(folder, f"D{D}.npz"))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
