#!/usr/bin/env python3
"""check_ladder_dd.py: ladder's double-double solve against its octo-double one (#1326, #1336).

    check_ladder_dd.py STATE D [--J=J] [--threads=2] [--mutate=product|elimination|equation|sum|nan] [--ref=EXE] [--num=dd|od|big|fixed]

Both solve from the same start, STATE with every coefficient off by up to 1e-4 of itself, at STATE's M and a and at --J powers (STATE's).  They pass if both exit 0 and
omega and every coefficient of Y and Z agree to 1e-12 of the largest coefficient of its power.  The two share the equations, the elimination and
multidouble; the number type, its products and its sums differ.  The mutations change the double-double solve only, and each must exit 1:
product (LADDER_FAULT=1, one product off by 1e-6), elimination (LADDER_FAULT=2), equation (feature mutate_equation, the sign of one 1/n term) and
sum (feature mutate_sum, the lane sums without their error terms, so that they are float64's).

A second start has power k of STATE larger by BLOW^k, so that Newton blows up.  The double-double solve must exit 1 on it and write nothing; the
mutation nan (feature mutate_nan, maxima that skip NaN) calls it solved, and the check exits 1.

--ref=EXE takes another program with ladder's arguments as the reference.  --num (dd) is the number type of the solve under test: --num=big
checks the 320-bit Big<5> solve and --num=fixed the fixed-point one, where product, elimination and equation must exit 1 as well.  sum
changes only the double-double solve, and fixed point has no NaN for nan to skip.

Needs cargo.  From the clone of choptuik-large-d-raw beside this repository, gunzipped first:

    gunzip -c ../choptuik-large-d-raw/I1326-series-low-macm3/states/s3_D16_M33_J170.txt.gz > s3_16.txt
    python3 solver/inner_conv/check_ladder_dd.py s3_16.txt 16
"""
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
from decimal import Decimal

BLOW = 64
CRATE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ladder")


def build(out, *features):
    subprocess.run(["cargo", "build", "--release", "--locked", "--quiet", "--bin", "ladder", "--manifest-path", f"{CRATE}/Cargo.toml", "--target-dir",
                    f"{CRATE}/target/check", *(["--features", ",".join(features)] if features else [])], check=True,
                   env={**os.environ, "RUSTFLAGS": "-C target-cpu=native"})
    shutil.copy(f"{CRATE}/target/check/release/ladder", out)


def read(path):
    with open(path) as f: t = f.read().split()
    return int(t[0]), int(t[1]), t[2], t[3:]


def main(state, D, J, threads, mutate, ref, num):
    M, J0, a, t = read(state)
    n = 4 * ((M + 1) // 2)
    J = J or J0
    features = {"equation": ["mutate_equation"], "sum": ["mutate_sum"], "nan": ["mutate_nan"]}.get(mutate, [])
    fault = {"product": {"LADDER_FAULT": "1"}, "elimination": {"LADDER_FAULT": "2"}}.get(mutate, {})
    with tempfile.TemporaryDirectory() as d:
        off = random.Random(1)
        start = [repr(float(s) * (1 + 1e-4 * off.uniform(-1, 1))) for s in t[:1 + n * (min(J, J0) + 1)]] + ["0"] * (n * max(0, J - J0))
        with open(f"{d}/in", "w") as f: f.write(f"{M} {J} {a}\n" + "\n".join(start) + "\n")
        if not ref: build(f"{d}/ref")
        build(f"{d}/test", *features)
        runs = {"ref": (ref or f"{d}/ref", "od", {}), "test": (f"{d}/test", num, fault)}
        got = {}
        for k, (exe, number, env) in runs.items():
            r = subprocess.run([exe, f"{d}/in", f"{d}/{k}.txt", str(Decimal(D) - 2), "0", threads, "20"], capture_output=True, text=True,
                               env={**os.environ, "LADDER_NUM": number, **env})
            sec = [float(s) for s in re.findall(r"([0-9.]+) s  A", r.stdout)]
            name = os.path.basename(ref) if k == "ref" and ref else number
            print(f"{k} ({name}): exit {r.returncode}, {len(sec)} steps, {sum(sec) / max(1, len(sec)):.2f} s each; {(r.stdout.splitlines() or [r.stderr])[-1]}")
            if r.returncode: return False
            got[k] = read(f"{d}/{k}.txt")
        far = [t[0]] + [str(Decimal(s) * Decimal(BLOW) ** ((i - 1) // n)) for i, s in enumerate(t[1:1 + n * (J0 + 1)], 1)]
        with open(f"{d}/far", "w") as f: f.write(f"{M} {J0} {a}\n" + "\n".join(far) + "\n")
        r = subprocess.run([f"{d}/test", f"{d}/far", f"{d}/far.txt", str(Decimal(D) - 2), "0", threads, "20"], capture_output=True, text=True,
                           env={**os.environ, "LADDER_NUM": num})
        blown = r.returncode == 1 and not os.path.exists(f"{d}/far.txt")
        for s in r.stdout.splitlines()[-3:]: print(f"blown up: {s[:150]}")
        print(f"blown up: exit {r.returncode}, {'nothing written' if blown else 'must exit 1 and write nothing'}")
    x, y = got["ref"][3], got["test"][3]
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
    ok = main(args[0], args[1], int(kw.get("J", 0)), kw.get("threads", "2"), kw.get("mutate"), kw.get("ref"), kw.get("num", "dd"))
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
