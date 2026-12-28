#!/usr/bin/env python3
"""check_ladder_f64.py: ladder's steps with float64 parts (f64=1) against its double-double ones (#1326, #1336).

    check_ladder_f64.py STATE D [--J=J] [--off=1e-4] [--threads=2] [--limit=1e-12] [--mutate=accept|product] [--ref=EXE]

One build solves twice from the same start, STATE with every coefficient off by up to --off of itself, at STATE's M and a and at --J powers
(STATE's; the added powers start at zero): once with double-double parts only, once with f64=1.  It passes if both exit 0, omega and every
coefficient agree to --limit of the largest coefficient of its power, and f64=1 took float64 steps and then one or two double-double ones.
accept (LADDER_FAULT=3 at tol 1e-6) lets a float64 step end the run, product (LADDER_FAULT=4) leaves one product out of the float64 parts;
each must exit 1.  accept shows in the steps, not in the state: at D 16, M 33 a float64 step below 1e-6 leaves every coefficient right to
1e-15.  With product the solve does not converge.  The two solves share everything but the parts' number type and the order of their sums.

--ref=EXE solves with f64=1 once more, with another program that takes ladder's arguments, and that state must agree too.

Needs cargo.  From the clone of choptuik-large-d-raw beside this repository, gunzipped first:

    gunzip -c ../choptuik-large-d-raw/I1326-series-low-macm3/states/s3_D16_M33_J170.txt.gz > s3_16.txt
    python3 solver/inner_conv/check_ladder_f64.py s3_16.txt 16
"""
import os
import random
import re
import subprocess
import sys
import tempfile
from decimal import Decimal

from check_ladder_dd import build, read


def apart(x, y, n, J):
    """omega's difference, and the coefficients' as a part of their power's largest"""
    dw, worst = abs(float(Decimal(x[0]) - Decimal(y[0]))), 0.0
    for k in range(J + 1):
        u, v = x[1 + n * k:1 + n * (k + 1)], y[1 + n * k:1 + n * (k + 1)]
        big = max(abs(Decimal(s)) for s in u)
        if big: worst = max(worst, float(max(abs(Decimal(p) - Decimal(q)) for p, q in zip(u, v)) / big))
    return dw, worst


def main(state, D, J, off, threads, limit, mutate, ref):
    M, J0, a, t = read(state)
    n, J = 4 * ((M + 1) // 2), J or J0
    fault = {"accept": "3", "product": "4"}.get(mutate, "0")
    with tempfile.TemporaryDirectory() as d:
        r = random.Random(1)
        start = [repr(float(s) * (1 + off * r.uniform(-1, 1))) if off else s for s in t[:1 + n * (min(J, J0) + 1)]] + ["0"] * (n * max(0, J - J0))
        with open(f"{d}/in", "w") as f: f.write(f"{M} {J} {a}\n" + "\n".join(start) + "\n")
        build(f"{d}/ladder")
        runs = [("f64=0", f"{d}/ladder", "0", "0"), ("f64=1", f"{d}/ladder", "1", fault)]
        if ref: runs.append((f"f64=1 by {os.path.basename(ref)}", ref, "1", "0"))
        got, seconds, few = [], [], True
        for i, (name, exe, f64, broken) in enumerate(runs):
            r = subprocess.run([exe, f"{d}/in", f"{d}/{i}.txt", str(Decimal(D) - 2), "0", threads, "20", "1e-6" if mutate == "accept" else "1e-12", f64],
                               capture_output=True, text=True, env={**os.environ, "LADDER_NUM": "dd", "LADDER_FAULT": broken})
            steps = [(float(s), "float64" in x) for x in r.stdout.splitlines() for s in re.findall(r"([0-9.]+) s  A", x)]
            cheap = sum(c for _, c in steps)
            seconds.append(sum(s for s, _ in steps))
            print(f"{name}: exit {r.returncode}, {cheap} float64 and {len(steps) - cheap} double-double steps, {seconds[-1]:.1f} s; {(r.stdout.splitlines() or [r.stderr])[-1]}")
            if r.returncode: return False
            got.append(read(f"{d}/{i}.txt")[3])
            if f64 == "1": few = few and 0 < cheap and 1 <= len(steps) - cheap <= 2 and not steps[-1][1]
    dw, worst = apart(got[0], got[1], n, J)
    print(f"D {D} M {M} J {J}: omega differs by {dw:.1e}, the coefficients by {worst:.1e} of their power's largest; limit {limit:g}; "
          f"time {100 * (seconds[1] / seconds[0] - 1):+.0f} %")
    ok = few and dw < limit and worst < limit
    if ref:
        dw, worst = apart(got[2], got[1], n, J)
        print(f"against {os.path.basename(ref)}: omega differs by {dw:.1e}, the coefficients by {worst:.1e}; time {100 * (seconds[1] / seconds[2] - 1):+.0f} %")
        ok = ok and dw < limit and worst < limit
    return ok


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if len(args) != 2 or kw.get("mutate") not in (None, "accept", "product"): sys.exit(__doc__)
    ok = main(args[0], args[1], int(kw.get("J", 0)), float(kw.get("off", 1e-4)), kw.get("threads", "2"), float(kw.get("limit", 1e-12)), kw.get("mutate"), kw.get("ref"))
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
