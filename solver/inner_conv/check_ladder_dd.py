#!/usr/bin/env python3
"""check_ladder_dd.py: ladder_newton_n.cpp's double-double build against its fixed-point build (#1326).

    check_ladder_dd.py STATE D [--J=J] [--threads=2] [--mutate=product|elimination|equation|sum|nan]

Both builds solve from the same start, STATE with every coefficient off by up to 1e-4 of itself, at STATE's M and a and at --J powers (STATE's).  They pass if both exit 0 and
omega and every coefficient of Y and Z agree to 1e-12 of the largest coefficient of its power.  The two share the equations, the elimination and
mpfr; the number type, its products and its sums differ.  The mutations change the double-double build only, and each must exit 1:
product (LADDER_FAULT=1, one product off by 1e-6), elimination (LADDER_FAULT=2), equation (-DMUTATE, the sign of one 1/n term) and
sum (-DMUTSUM, `dot` without its error terms, so that it is float64's).

A second start has power k of STATE larger by BLOW^k, so that Newton blows up.  The double-double build must exit 1 on it and write nothing; the
mutation nan (-DMUTNAN, maxima that skip NaN) calls it solved, and the check exits 1.

From the clone of choptuik-large-d-raw beside this repository, gunzipped first:

    gunzip -c ../choptuik-large-d-raw/I1326-series-low-macm3/states/s3_D16_M33_J170.txt.gz > s3_16.txt
    python3 solver/inner_conv/check_ladder_dd.py s3_16.txt 16
"""
import os
import platform
import random
import re
import subprocess
import sys
import tempfile
from decimal import Decimal

BLOW = 64
HERE = os.path.dirname(os.path.abspath(__file__))


def build(out, *flags):
    cc = ["clang++", "-mcpu=native", "-I/opt/homebrew/include", "-L/opt/homebrew/lib"] if platform.system() == "Darwin" else ["g++", "-march=native"]
    link = os.environ.get("MPFR", "-lmpfr").split()                    # Fedora without mpfr-devel: MPFR="-Iinc /usr/lib64/libmpfr.so.6"
    subprocess.run([*cc, "-O3", "-std=c++17", *flags, f"{HERE}/ladder_newton_n.cpp", *link, "-lgmp", "-lpthread", "-o", out], check=True)


def read(path):
    with open(path) as f: t = f.read().split()
    return int(t[0]), int(t[1]), t[2], t[3:]


def main(state, D, J, threads, mutate):
    M, J0, a, t = read(state)
    n = 4 * ((M + 1) // 2)
    J = J or J0
    flags = {"equation": ["-DMUTATE"], "sum": ["-DMUTSUM"], "nan": ["-DMUTNAN"]}.get(mutate, [])
    env = {"product": {"LADDER_FAULT": "1"}, "elimination": {"LADDER_FAULT": "2"}}.get(mutate, {})
    with tempfile.TemporaryDirectory() as d:
        off = random.Random(1)
        start = [repr(float(s) * (1 + 1e-4 * off.uniform(-1, 1))) for s in t[:1 + n * (min(J, J0) + 1)]] + ["0"] * (n * max(0, J - J0))
        with open(f"{d}/in", "w") as f: f.write(f"{M} {J} {a}\n" + "\n".join(start) + "\n")
        build(f"{d}/fx")
        build(f"{d}/dd", "-DDDNUM", *flags)
        got = {}
        for k in ("fx", "dd"):
            r = subprocess.run([f"{d}/{k}", f"{d}/in", f"{d}/{k}.txt", str(Decimal(D) - 2), "0", threads, "20"], capture_output=True, text=True,
                               env={**os.environ, **(env if k == "dd" else {})})
            sec = [float(s) for s in re.findall(r"([0-9.]+) s  A", r.stdout)]
            print(f"{k}: exit {r.returncode}, {len(sec)} steps, {sum(sec) / max(1, len(sec)):.2f} s each; {(r.stdout.splitlines() or [r.stderr])[-1]}")
            if r.returncode: return False
            got[k] = read(f"{d}/{k}.txt")
        far = [t[0]] + [str(Decimal(s) * Decimal(BLOW) ** ((i - 1) // n)) for i, s in enumerate(t[1:1 + n * (J0 + 1)], 1)]
        with open(f"{d}/far", "w") as f: f.write(f"{M} {J0} {a}\n" + "\n".join(far) + "\n")
        r = subprocess.run([f"{d}/dd", f"{d}/far", f"{d}/far.txt", str(Decimal(D) - 2), "0", threads, "20"], capture_output=True, text=True)
        blown = r.returncode == 1 and not os.path.exists(f"{d}/far.txt")
        for s in r.stdout.splitlines()[-3:]: print(f"blown up: {s[:150]}")
        print(f"blown up: exit {r.returncode}, {'nothing written' if blown else 'must exit 1 and write nothing'}")
    x, y = got["fx"][3], got["dd"][3]
    dw = abs(Decimal(x[0]) - Decimal(y[0]))
    worst = 0.0
    for k in range(J + 1):
        u, v = x[1 + n * k:1 + n * (k + 1)], y[1 + n * k:1 + n * (k + 1)]
        big = max(abs(Decimal(s)) for s in u)
        if big: worst = max(worst, float(max(abs(Decimal(p) - Decimal(q)) for p, q in zip(u, v)) / big))
    print(f"D {D} M {M} J {J}: omega differs by {float(dw):.1e}, the coefficients by {worst:.1e} of their power's largest; limit 1e-12")
    return float(dw) < 1e-12 and worst < 1e-12 and blown


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if len(args) != 2 or kw.get("mutate") not in (None, "product", "elimination", "equation", "sum", "nan"): sys.exit(__doc__)
    ok = main(args[0], args[1], int(kw.get("J", 0)), kw.get("threads", "2"), kw.get("mutate"))
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
