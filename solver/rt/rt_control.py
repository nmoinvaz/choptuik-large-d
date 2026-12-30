#!/usr/bin/env python3
"""rt_control.py: controls on what counts as a solved point of the shooting solver of RT's equations (#1326).

    rt_control.py scaled SOLVED.rts OUT.rts --exe=PATH --ref=DELTA [--scale=1.05] [--iter=10] [--noise=...] [--tol=1e-8] [--mutate=ref]
    rt_control.py state STATE.rts --exe=PATH [--mutate=nobar]

scaled: every field of a solved state is multiplied by --scale (mu is kept) and solved again.  It counts only when the solve ends SOLVED with the
constraint below 1e-6 and Delta within 1e-6 of --ref, the period of the unscaled solve.  state: a state counts only when its constraint is below 1e-6.
A state that does not count prints a FAIL line and exits 1.  --mutate: ref moves --ref by 1e-5, so a solve that returns does not count; nobar drops
the limit on the constraint, so a state with a large one counts.
"""
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt_shoot import read, write                                        # noqa: E402

BAR = 1e-6


def scaled(kw, src, dst):
    head, parts = read(src)
    s = float(kw.get("scale", 1.05))
    mu = parts[:, -1].copy()
    parts = parts * s
    parts[:, -1] = mu
    start = dst + ".start"
    write(start, head["D"], head["M"], head["nodes"], parts)
    r = subprocess.run([kw["exe"], "newton", start, dst, f"--kc={max(120, 2 * head['M'])}", "--ks=320", f"--weak={2 * head['M'] + 32}", "--fast=1",
                        f"--iter={kw.get('iter', 10)}", f"--noise={kw.get('noise', '1e-12,1e-19,1e-26')}", "--tau_c=1e-9", "--pass=1e-4", f"--tol={kw.get('tol', '1e-8')}"], capture_output=True, text=True)
    with open(dst + ".log", "w") as f: f.write(r.stdout + r.stderr)
    ref = float(kw["ref"]) + (1e-5 if kw.get("mutate") == "ref" else 0)
    m = re.search(r"^SOLVED.*? Delta ([0-9.]+) M \d+; constraint ([0-9.e+-]+)", r.stdout, re.M)
    if r.returncode or not m:
        print(f"FAIL: the start scaled by {s} is not counted: the solve exits {r.returncode} without SOLVED")
        return 1
    off, c = float(m[1]) - ref, float(m[2])
    if not (c < BAR and abs(off) < BAR):
        print(f"FAIL: the start scaled by {s} is not counted: Delta {m[1]} is {off:+.1e} from {ref:.12f}, constraint {c:.1e}")
        return 1
    print(f"the start scaled by {s} counts: Delta {m[1]}, {off:+.1e} from {ref:.12f}, constraint {c:.1e}")
    return 0


def state(kw, src):
    head, _ = read(src)
    r = subprocess.run([kw["exe"], "resid", src, f"--kc={max(120, 2 * head['M'])}", "--ks=320"], capture_output=True, text=True)
    m = re.search(r"constraint ([0-9.e+-]+), top quarter", r.stdout)
    if r.returncode or not m:
        print(f"FAIL: rtshoot resid exits {r.returncode} on {src}")
        return 1
    c = float(m[1])
    if kw.get("mutate") != "nobar" and not c < BAR:
        print(f"FAIL: {src} is refused: constraint {c:.1e}, the limit is {BAR:.0e}")
        return 1
    print(f"{src} counts: constraint {c:.1e}")
    return 0


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if "exe" not in kw or (args[:1], len(args)) not in ((["scaled"], 3), (["state"], 2)): sys.exit(__doc__)
    kw["exe"] = os.path.abspath(kw["exe"])
    sys.exit(scaled(kw, *args[1:]) if args[0] == "scaled" else state(kw, args[1]))
