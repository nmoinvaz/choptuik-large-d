#!/usr/bin/env python3
"""one_strength_slope.py slope EXPONENT.txt [OUT]: the slope of ln s_leave on ln |p - p*| between the farthest and the nearest run of each
side, from the table that one_strength_exponent.py fit prints (#1331; notes/WHICH_SOLUTION.md).  Two points are not a fit and carry no
error bar: a near run is the bracket's own end, so its |p - p*| is known only to within itself.
one_strength_slope.py selftest [--mutate=swap]: a planted table with s_leave = k |p - p*|^1.1 returns 1.1; --mutate=swap puts the
axes the other way round, which returns 1/1.1 and must fail (exit 1)."""
import math
import sys

import one_strength as OS


def slopes(lines, swap=False):
    d = {}
    for l in lines:
        r = l.split()
        if len(r) >= 3 and r[0].endswith(".npz"):
            d.setdefault(r[0].split("_")[-1][:-4], []).append((float(r[1]), float(r[2])))
    out = {}
    for k, v in d.items():
        if len(v) < 2:
            continue
        (a, sa), (b, sb) = max(v), min(v)
        num, den = (math.log(a / b), math.log(sa / sb)) if swap else (math.log(sa / sb), math.log(a / b))
        out[k] = (num / den, a, b, sa, sb, math.log10(a / b))
    return out


def fmt(k, v):
    return "side %s: slope %.3f between |p-p*| %.3e and %.3e (s_leave %.3e to %.3e), %.2f decades" % ((k,) + v)


def selftest(kw):
    rows = [f"r/x_{k}.npz {dp:.3e} {3e-3 * dp ** 1.1:.3e} 1e-5 1e-6" for k in ("lo", "hi") for dp in (4e-14, 3e-17)]
    got = slopes(rows, swap=kw.get("mutate") == "swap")
    ok = all(abs(v[0] / 1.1 - 1) < 1e-3 for v in got.values()) and len(got) == 2
    print("planted 1.1: " + " ".join("%s %.4f" % (k, v[0]) for k, v in got.items()) + (" PASS" if ok else " FAIL"))
    return 0 if ok else 1


def main(argv):
    kw, A = OS.args(argv)
    if A[0] == "selftest":
        return selftest(kw)
    if A[0] == "slope":
        text = "\n".join(fmt(k, v) for k, v in slopes(open(A[1]).read().splitlines()).items()) + "\n"
        if len(A) > 2:
            open(A[2], "w").write(text)
        print(text, end="")
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
