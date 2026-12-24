#!/usr/bin/env python3
"""Walk one echoing solution up in D with ladder_reduce.py, one D at a time, each D with its own horizon length (#1326).

    python3 ladder_high_walk.py OUTDIR --states=S1.npz,S2.npz,... --D=170:504,200:504 [--kf=5,7] [--deg=2] [--threads=4]
            [--mutate=left] [--tail=5 --quot=Q.json [--qstates=S.npz,...]] [--kc=260] [--top=23]

{D} in --quot stands for the D solved. --D lists D:ks or D:ks:kf, the last with "+" between the stages (5+7), in place of --kf at that D. With --qstates the tail's
quotients (q7 = r7/r5 over r5/r3 and so on, r_n = harmonic n of p1 over harmonic n - 2) are the solution's own as far as it
has been solved: q_n from these states and the solved ones with harmonic n free, by the polynomial in 1/(D - 2) through the
three nearest D; the quotients above are --quot's. The table used is OUTDIR/quot_D{D}.json. Each D starts from the
polynomial in 1/(D - 2) through the deg + 1 nearest of the given and the already solved states, and its log is
OUTDIR/D{D}.log. A solved state takes the place of a given one at its D, and two given ones at one D are refused. A D whose start is not near the solution is ended at once: the largest first gain after "directions taken
again" below --min_gain (1e17), or |s| at the first point above --max_s (1e-14). The walk ends at the first D that is not
solved, with exit code 1.
"""
import json
import os
import re
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def quotients(path):
    """D and {n: (r_n/r_{n-2}) / ...} of a stored state, for the odd n from 7 to the most harmonics it has free"""
    z = np.load(path, allow_pickle=True)
    meta = json.loads(z["meta"].item())
    M = int(meta["M"])
    p, th = z["zh"][:M], np.pi * np.arange(M) / M
    c = {n: complex(p @ np.cos(n * th), p @ np.sin(n * th)) for n in range(3, int(meta["kfreeze"]) + 1, 2)}
    q = {n: (c[n] / c[n - 2]) / (c[n - 2] / c[n - 4]) for n in c if n >= 7}
    return float(meta["D_str"]), q


def d_of(path):
    return float(json.loads(np.load(path, allow_pickle=True)["meta"].item())["D_str"])


def added(states, new):
    """states with new in place of a state at the same D: two states at one D break the polynomial through them"""
    out = [s for s in states if d_of(s) != d_of(new)] + [new]
    if len({d_of(s) for s in out}) != len(out):
        raise SystemExit("two of the given states are at the same D")
    return out


def quot_table(sources, table, D, out):
    """table with each quotient the solved states have replaced by theirs at D"""
    at = {}
    for path in sources:
        d, q = quotients(path)
        for n, v in q.items():
            at.setdefault(n, {})[d] = v  # a later source at the same D replaces an earlier one
    t = lambda d: 1.0 / (d - 2.0)
    with open(table) as fh:
        got = json.load(fh)["quotients"]
    used, note = {}, []
    for n, have in sorted(at.items()):
        use = sorted(have, key=lambda d: abs(t(d) - t(float(D))))[:3]
        q = 0j
        for a in use:
            q += complex(np.prod([(t(float(D)) - t(b)) / (t(a) - t(b)) for b in use if b != a])) * have[a]
        got[str(n)], used[n] = [q.real, q.imag], use
        note.append(f"quotient {n} {q.real:.5f}{q.imag:+.5f}i from D " + " ".join(f"{d:g}" for d in use))
    with open(out, "w") as fh:
        json.dump(dict(quotients=got, D=D, from_D=used), fh)
    return "; ".join(note)


def main(argv):
    o = dict(states="", D="", kf="5,7", deg="2", threads="4", mutate="none", tail="0", quot="", kc="0", top="0", min_gain="1e17",
             max_s="1e-14", qstates="")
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
    qstates = [os.path.abspath(p) for p in o["qstates"].split(",") if p]
    if len({d_of(p) for p in states}) != len(states):
        raise SystemExit("two of the given states are at the same D")
    for item in o["D"].split(","):
        D, ks, kf = (item.split(":") + [""])[:3]
        kf = kf.replace("+", ",") or o["kf"]
        cmd = [sys.executable, "-u", os.path.join(HERE, "ladder_reduce.py"), "walk", folder, "--states=" + ",".join(states),
               f"--D={D}", f"--ks={ks}", "--near=1e-10", "--approach=held", "--dt=0.05", "--dt_max=0.2"]
        cmd += [f"--kf={kf}"] + [f"--{k}={o[k]}" for k in ("deg", "threads", "mutate")]
        note = ""
        if o["tail"] != "0":
            quot = os.path.abspath(o["quot"].replace("{D}", D))
            if qstates:
                out = os.path.join(folder, f"quot_D{D}.json")
                note = quot_table(qstates, quot, D, out)
                quot = out
            cmd += [f"--tail={o['tail']}", f"--quot={quot}"]
        cmd += [f"--{k}={o[k]}" for k in ("kc", "top") if o[k] != "0"]
        t0, again, far = time.time(), False, ""
        with open(os.path.join(folder, f"D{D}.log"), "a") as log:
            log.write("cmd " + " ".join(cmd) + "\n" + note + "\n")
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
        print(f"D {D}, ks {ks}, kf {kf}: {end}, {time.time() - t0:.0f} s. {note}", flush=True)
        if rc or far:
            return 1
        states = added(states, os.path.join(folder, f"D{D}.npz"))
        if qstates:
            qstates.append(states[-1])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
