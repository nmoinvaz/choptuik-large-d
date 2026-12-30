#!/usr/bin/env python3
"""check_ladder_elimination.py: a large particular part does not make ladder eliminate in every row (#1326).

    check_ladder_elimination.py STATE [--threads=4] [--mutate=regrown_0|regrown_max|answer] [--exe=EXE]

STATE is a solved state at infinity.  The first coefficient of every power from J//2 + 5 up is moved by 1e40.  No two of these
powers multiply below J, so the first Newton step moves them back, and its particular part is past 2^124, the room of 3 integer words
(LADDER_WORDS=4,3), in all those rows.  The solve must come back to STATE's omega and A, and its first step must take at most 40
eliminations.  --mutate=regrown_0 builds the solver that asks for an elimination in every row once the part is past its room: it takes
hundreds, and the check exits 1.  --mutate=regrown_max builds one that never asks again for the particular part: it must still end at
the right answer, or say "too large for" and write nothing.  --mutate=answer moves the omega it is compared with by 1e-9, and the check
exits 1.

Needs cargo, unless --exe names a built solver.  From the clone of choptuik-large-d-raw2 beside this repository, gunzipped first:

    gunzip -c ../choptuik-large-d-raw2/I1326-k500-mm5/floor/s50_4.txt.gz > s50.txt
    python3 solver/inner_conv/check_ladder_elimination.py s50.txt
"""
import os
import re
import resource
import subprocess
import sys
import tempfile
from decimal import Decimal

from check_ladder_dd import build, read


def cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def main(state, threads, mutate, exe):
    M, J, a, t = read(state)
    n = 4 * ((M + 1) // 2)
    t = t[:1 + n * (J + 1)]
    u = [*t]
    for k in range(J // 2 + 5, J + 1):
        u[1 + n * k] = str(Decimal(u[1 + n * k]) + Decimal("1e40"))
    want = [Decimal(t[0]) + (Decimal("1e-9") if mutate == "answer" else 0), Decimal(t[1])]
    with tempfile.TemporaryDirectory() as d:
        if not exe:
            exe = f"{d}/ladder"
            build(exe, *([f"mutate_{mutate}"] if mutate and mutate.startswith("regrown") else []))
        with open(f"{d}/in", "w") as f:
            f.write(f"{M} {J} {a}\n" + "\n".join(u) + "\n")
        before = cpu()
        r = subprocess.run([exe, f"{d}/in", f"{d}/out", "0", "0", threads, "6", "1e-12"], capture_output=True, text=True,
                           env={**os.environ, "LADDER_NUM": "fixed", "LADDER_WORDS": "4,3"})
        used = cpu() - before
        counts = [int(x) for x in re.findall(r"^it \d+ .*?  (\d+) eliminations", r.stdout, re.M)]
        print("\n".join(x[:200] for x in r.stdout.splitlines()))
        if mutate == "regrown_max" and r.returncode == 1 and "too large for" in r.stdout:
            good = not os.path.exists(f"{d}/out")
            print(f"exit 1, too large for its integer words, {'nothing written' if good else 'WRONG: a state written'}")
            return good
        if r.returncode or not counts:
            print(f"WRONG: exit {r.returncode} {r.stderr[:200]}")
            return False
        got = [Decimal(x) for x in read(f"{d}/out")[3][:2]]
    off = max(abs(g - w) / abs(w) for g, w in zip(got, want))
    few, right = counts[0] <= 40, off < Decimal("1e-12")
    print(f"eliminations {counts}, {'as it must' if few else 'WRONG: more than 40 in the first step'}; omega and A off by "
          f"{off:.1e}, {'as it must' if right else 'WRONG'}; {used:.0f} s of CPU time")
    return few and right


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    opt = dict(x[2:].split("=", 1) for x in sys.argv[1:] if x.startswith("--"))
    if len(args) != 1:
        sys.exit(__doc__)
    sys.exit(not main(args[0], opt.get("threads", "4"), opt.get("mutate"), opt.get("exe")))
