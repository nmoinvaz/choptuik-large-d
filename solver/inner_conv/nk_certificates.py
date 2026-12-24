#!/usr/bin/env python3
"""nk_certificates.py: run nk_point.py / nk_cert.py with a header and an exit line in the log, and collect the logs into
data/nk_certificates.csv (#361). The CSV is written only by `write`; this script is the maker of that file.

    nk_certificates.py run LOGFILE SOLUTION D -- SCRIPT ARGS...    run `python SCRIPT ARGS...` here, log with a header and the exit code
    nk_certificates.py write LOGDIR [--csv=data/nk_certificates.csv]   one row per LOGDIR/*.log: R, Z, C, r, Delta and its half-width, as printed

Columns: solution, D, rho, J, M, Jc, Mc, M2, R, Z, C, r, Delta, half_width, exit, command, log. R, Z, C, r are the numbers the log prints (R, Z,
|X' F''|, r), Delta is the middle of its ball and half_width the radius of the ball [Delta +/- half_width] in which the zero is the only one
(a rigorous enclosure when exit is 0). A run that does not close has its numbers and the exit code 1. Delta is empty when the log has none.
The row of inf130.json is the center of the mode count (proof/A_all_modes.md). The logs inf_*.log are the four runs and the three controls of proof/A_all.md section 5
(nk_cert.py). The other logs were made with nk_point.py: first_inf130.log after its weighted norms were enclosed (8cf68f039), first_run*.log and second_*.log before, at 072dea2d;
those are in I361-sprite-z2/logs of the raw-data repository."""
import glob
import os
import re
import subprocess
import sys

COLS = "solution,D,rho,J,M,Jc,Mc,M2,R,Z,C,r,Delta,half_width,exit,command,log".split(",")


def run(log, solution, D, cmd):
    here = os.path.dirname(os.path.abspath(__file__)); full = [sys.executable] + cmd; head = f"# solution={solution} D={D} command={' '.join(cmd)}\n"
    with open(log, "w") as h:
        h.write(head); h.flush(); p = subprocess.run(full, cwd=here, stdout=h, stderr=subprocess.STDOUT)
        h.write(f"# exit={p.returncode}\n")
    return p.returncode


def parse(path):
    t = open(path).read(); head = re.match(r"# solution=(\S+) D=(\S+) command=(.*)", t); ex = re.findall(r"# exit=(\d+)", t)
    cmd = re.sub(r"/(?:home|Users)/[^/ ]+", "~", head.group(3)); arg = lambda k, d="": (re.search(rf"--{k}=(\S+)", cmd) or [None, d])[1]; pos = [v for v in cmd.split()[1:] if not v.startswith("--")]; i = 2 if cmd.startswith("nk_point") else 1
    J, M = int(pos[i]), int(pos[i + 1]); first = lambda pat, flags=0: (re.findall(pat, t, flags) or [None])[-1]
    R = first(r"; R ([0-9.e+-]+)"); Z = first(r"Z = ([0-9.e+-]+)\n"); C = first(r"\|X' F''\| (?:<= )?([0-9.e+-]+)[ ;]"); r = first(r"; r ([0-9.e+-]+):")
    m = re.search(r"Delta = \[?([0-9.]+)(?: \+/- ([0-9.e+-]+)\])?", t); D, hw = (m.group(1), m.group(2) or "") if m else ("", "")
    return dict(solution=head.group(1), D=head.group(2), rho=arg("rho", "41/1024"), J=J, M=M, Jc=arg("Jc", J), Mc=arg("Mc", M), M2=arg("M2", M + (58 if i == 2 else 48)), R=R or "", Z=Z or "", C=C or "",
                r=r or "", Delta=D, half_width=hw, exit=ex[-1] if ex else "", command=cmd, log=os.path.basename(path))


def write(logdir, csv):
    rows = [parse(p) for p in sorted(glob.glob(os.path.join(logdir, "*.log"))) if open(p).read(2) == "# "]
    with open(csv, "w") as h:
        h.write(",".join(COLS) + "\n")
        for x in rows: h.write(",".join(('"%s"' % x[c]) if "," in str(x[c]) or c == "command" else str(x[c]) for c in COLS) + "\n")
    print(f"{len(rows)} rows -> {csv}")


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and "=" in v)
    if a[0] == "run":
        i = sys.argv.index("--"); sys.exit(run(a[1], a[2], a[3], sys.argv[i + 1:]))
    elif a[0] == "write": write(a[1], kw.get("csv", os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "nk_certificates.csv")))
    else: sys.exit(__doc__)
