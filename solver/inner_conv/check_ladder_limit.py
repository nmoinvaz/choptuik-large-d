#!/usr/bin/env python3
"""check_ladder_limit.py: the largest step ladder takes comes from its integer words (#1326).

    check_ladder_limit.py STATE [--threads=4] [--mutate=small] [--exe=EXE]

STATE is a solved state at infinity.  One coefficient of its last power is moved by 1e70.  Nothing else depends on it to first order, so
the first Newton step moves it back and has an entry of 1e70.  With 4 integer words (LADDER_WORDS=5,4) the solver must say that this is too
large for them, exit 1 and write nothing.  With 8 (5,8) it must take the step, report an entry above 1e60 and go on to a second one.  --mutate=small moves the
coefficient by 1e50 instead: neither run can show what it has to, and the check exits 1.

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
    t[1 + n * J] = str(Decimal(t[1 + n * J]) + Decimal("1e50" if mutate == "small" else "1e70"))
    with tempfile.TemporaryDirectory() as d:
        with open(f"{d}/in", "w") as f:
            f.write(f"{M} {J} {a}\n" + "\n".join(t) + "\n")
        if not exe:
            exe = f"{d}/ladder"
            build(exe)
        ok = True
        for words in ("5,4", "5,8"):
            r = subprocess.run([exe, f"{d}/in", f"{d}/{words}.txt", "0", "0", threads, "2", "1e-20"], capture_output=True, text=True,
                               env={**os.environ, "LADDER_NUM": "fixed", "LADDER_WORDS": words})
            steps = [float(s) for s in re.findall(r"^it 0 .*?  step (\S+)", r.stdout, re.M)]
            said = "too large for" in r.stdout
            if words == "5,4":
                good = said and r.returncode == 1 and not os.path.exists(f"{d}/{words}.txt")
            else:
                good = not said and bool(steps) and steps[0] > 1e60 and bool(re.search(r"^it 1 ", r.stdout, re.M))
            ok &= good
            lines = [x for x in r.stdout.splitlines() if "too large" in x or x.startswith("it 0 ")]
            print(f"{words}: exit {r.returncode}, {'as it must' if good else 'WRONG'}; {(lines or r.stdout.splitlines() or [r.stderr])[0][:150]}")
        return ok


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    opt = dict(x[2:].split("=", 1) for x in sys.argv[1:] if x.startswith("--"))
    if len(args) != 1:
        sys.exit(__doc__)
    sys.exit(not main(args[0], opt.get("threads", "4"), opt.get("mutate"), opt.get("exe")))
