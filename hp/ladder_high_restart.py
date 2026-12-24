#!/usr/bin/env python3
"""Restart the last state of each D of a walked solution shifted off it: it must come back to its own Delta (#1326).

    python3 ladder_high_restart.py OUTDIR --states=S1.npz,... --quot=Q.json [--shift=0.01] [--tol=1e-9] [--threads=4] [--mutate=left]

Each state is solved again by ladder_reduce.py with --shift along every column of V, its own kf and ks, and --ref set to the
Delta of its row; OUTDIR/D{D}.log holds the run. A state with harmonic 7 free is restarted with --tail=7, so the tie above
starts from its own h7, and one with harmonics to 5 with --tail=5, as it was solved. {D} in --quot stands for the state's D.
--mutate=left gives ladder_reduce.py wrong left directions, and the restart must fail. Exit 1 when a state does not come back.
"""
import json
import os
import re
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def main(argv):
    o = dict(states="", quot="", shift="0.01", tol="1e-9", threads="4", mutate="none")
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
    failed = 0
    for path in o["states"].split(","):
        meta = json.loads(np.load(path, allow_pickle=True)["meta"].item())
        with open(path + ".jsonl") as fh:
            row = json.loads(fh.read().splitlines()[-1])
        D, kf = f"{float(meta['D_str']):g}", row["kf"]  # the file names drop the trailing .0
        cmd = [sys.executable, "-u", os.path.join(HERE, "ladder_reduce.py"), os.path.abspath(path),
               os.path.join(folder, f"D{D}.npz"), f"--D={meta['D_str']}", f"--kf={kf}", f"--ks={row['ks']}", "--near=1e-10", "--approach=held",
               "--dt=0.05", "--dt_max=0.2", f"--tail={7 if kf >= 7 else 5}", f"--quot={os.path.abspath(o['quot'].replace('{D}', D))}",
               f"--shift={o['shift']}", f"--ref={row['Delta']}", f"--ref_tol={o['tol']}", f"--threads={o['threads']}",
               f"--mutate={o['mutate']}"]
        t0, back = time.time(), ""
        with open(os.path.join(folder, f"D{D}.log"), "a") as log:
            log.write("cmd " + " ".join(cmd) + "\n")
            p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            for line in p.stdout:
                log.write(line)
                log.flush()
                got = re.search(r"against \S+: off by (\S+): (ok|FAIL)", line)
                if got:
                    back = f"off by {got.group(1)}: {got.group(2)}"
            rc = p.wait()
            log.write(f"rc {rc}\n")
        failed += rc != 0
        print(f"D {D}, kf {kf}, shift {o['shift']}: rc {rc}, {back or 'not solved'}, {time.time() - t0:.0f} s", flush=True)
    print(f"{failed} states did not come back")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
