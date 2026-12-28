#!/usr/bin/env python3
"""check_ladder_limit.py: the largest step ladder takes comes from its integer words (#1326).

    check_ladder_limit.py STATE [--threads=4] [--mutate=small] [--exe=EXE]

STATE is a solved state at infinity.  One coefficient of its last power is moved by a large number.  Nothing else depends on it to first
order, so the first Newton step moves it back and has an entry of that size.  Moved by 1e70, the solver must say with 4 integer words
(LADDER_WORDS=5,4) that this is too large for them, exit 1 and write nothing.  With 8 (5,8) it must take the step, report its entry and go
on to a second one.  Moved by 1e112, 6 integer words (9,6) must refuse and 7 (10,7) must go on.  --mutate=small divides both numbers by
1e20: then no run can show what it has to, and the check exits 1.

Needs cargo, unless --exe names a built solver.  From the clone of choptuik-large-d-raw2 beside this repository, gunzipped first:

    gunzip -c ../choptuik-large-d-raw2/I1326-k500-mm5/floor/s50_4.txt.gz > s50.txt
    python3 solver/inner_conv/check_ladder_limit.py s50.txt
"""
import os
import re
import subprocess
import sys
import tempfile
from decimal import Decimal

from check_ladder_dd import build, read


def main(state, threads, mutate, exe):
    M, J, a, t = read(state)
    n = 4 * ((M + 1) // 2)
    t = t[:1 + n * (J + 1)]
    ok = True
    with tempfile.TemporaryDirectory() as d:
        if not exe:
            exe = f"{d}/ladder"
            build(exe)
        for moved, few, enough in (("1e70", "5,4", "5,8"), ("1e112", "9,6", "10,7")):
            by = Decimal(moved) / (10**20 if mutate == "small" else 1)
            u = [*t]
            u[1 + n * J] = str(Decimal(u[1 + n * J]) + by)
            with open(f"{d}/in", "w") as f:
                f.write(f"{M} {J} {a}\n" + "\n".join(u) + "\n")
            for words in (few, enough):
                out = f"{d}/{words}.txt"
                r = subprocess.run([exe, f"{d}/in", out, "0", "0", threads, "2", "1e-20"], capture_output=True, text=True,
                                   env={**os.environ, "LADDER_NUM": "fixed", "LADDER_WORDS": words})
                steps = [float(s) for s in re.findall(r"^it 0 .*?  step (\S+)", r.stdout, re.M)]
                said = "too large for" in r.stdout
                if words == few:
                    good = said and r.returncode == 1 and not os.path.exists(out)
                else:
                    good = not said and bool(steps) and steps[0] > float(moved) / 10 and bool(re.search(r"^it 1 ", r.stdout, re.M))
                ok &= good
                lines = [x for x in r.stdout.splitlines() if "too large" in x or x.startswith("it 0 ")]
                print(f"{words}, moved by {by:.0e}: exit {r.returncode}, {'as it must' if good else 'WRONG'}; "
                      f"{(lines or r.stdout.splitlines() or [r.stderr])[0][:130]}")
    return ok


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    opt = dict(x[2:].split("=", 1) for x in sys.argv[1:] if x.startswith("--"))
    if len(args) != 1:
        sys.exit(__doc__)
    sys.exit(not main(args[0], opt.get("threads", "4"), opt.get("mutate"), opt.get("exe")))
