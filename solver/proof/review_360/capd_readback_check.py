#!/usr/bin/env python3
"""Does the log say what the saved set holds? (#360, item 5.) Own readers, exact fractions; nothing from capd_flow/.

    capd_readback_check.py <logs dir> <sets dir> <tag> [--mutate=boxlo|jachi]

capd_flow saves the exact set of its last stop (`box_point.set`, `box_c1.set`, base 8, exact) and prints the decimals of
the hull in the log, rounded outward. The hull of the set is rebuilt here from its parts and compared with the log:
    state  x + C r0 + B r, divided by the component's scale (1 for P, KV for V, KC for c and w; the `scales` line),
    column D + Cj R0j + Bj Rj (the C1 set's matrix), divided by its row's scale.
The two are different enclosures of one set. CAPD prints the intersection of the plain interval image with the
doubleton before its new representation (C0DoubletonSet.hpp and C1DoubletonSet.hpp, `move`), and saves the new
representation, whose hull is wider. So each log interval must overlap the rebuilt hull, and lie inside it up to 1e-3 of
its half-width; a log interval may be narrower, and that is no error. --mutate=boxshift moves one BOX interval by three
half-widths of its hull and --mutate=jacwide widens one JAC interval to three half-widths. Each must exit 3. Exit 0 when
all 51 BOX and 408 JAC intervals of both runs pass, 3 otherwise.
"""
import re
import sys
from fractions import Fraction

NC = 25
DIM = 2 * NC + 1


def opt(k, d=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{k}="):
            return a.split("=", 1)[1]
    return d


def oct_num(s):
    m = re.fullmatch(r"(-?)(\d+)\.?(\d*)(?:e([+-]?\d+))?", s)
    sign, ip, fp, ex = m.groups()
    v = Fraction(int(ip + fp, 8), 8 ** len(fp)) * Fraction(8) ** int(ex or 0)
    return -v if sign else v


def read_set(fn):
    sc, vec, mat = None, {}, {}
    for ln in open(fn):
        t = ln.split()
        if not t or t[0] == "#":
            continue
        if t[0] == "scales":
            sc = (Fraction(t[1]), Fraction(t[2]))
        elif t[0] in ("x", "r", "r0"):
            vec.setdefault(t[0], {})[int(t[1])] = (oct_num(t[2]), oct_num(t[3]))
        elif t[0] in ("B", "C", "D", "Cj", "R0j", "Bj", "Rj"):
            mat.setdefault(t[0], {})[int(t[1]), int(t[2])] = (oct_num(t[3]), oct_num(t[4]))
    return sc, vec, mat


def imul(a, b):
    p = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
    return min(p), max(p)


def scale_of(i, sc):
    k = i // 2
    if i == 2 * NC:
        return Fraction(1)
    return Fraction(1) if k < 8 else sc[0] if k < 16 else sc[1]


def hull_state(vec, mat, sc):
    out = []
    for i in range(DIM):
        lo, hi = vec["x"][i]
        for j in range(DIM):
            for M_, v in (("C", vec["r0"]), ("B", vec["r"])):
                a = mat[M_].get((i, j), (Fraction(int(i == j)),) * 2 if M_ == "B" else (Fraction(0),) * 2)
                if a == (0, 0):
                    continue
                p = imul(a, v[j])
                lo, hi = lo + p[0], hi + p[1]
        s = scale_of(i, sc)
        out.append((lo / s, hi / s))
    return out


def hull_jac(vec, mat, sc, cols):
    out = {}
    for i in range(DIM):
        for k in range(cols):
            lo, hi = mat["D"].get((i, k), (Fraction(0),) * 2)
            for j in range(DIM):
                a = mat["Cj"].get((i, j))
                b = mat["R0j"].get((j, k))
                if a and b and a != (0, 0) and b != (0, 0):
                    p = imul(a, b)
                    lo, hi = lo + p[0], hi + p[1]
            for j in range(DIM):
                aij = mat["Bj"].get((i, j), (Fraction(int(i == j)),) * 2) if mat.get("Bj") else (Fraction(int(i == j)),) * 2
                b = mat.get("Rj", {}).get((j, k))
                if b and aij != (0, 0) and b != (0, 0):
                    p = imul(aij, b)
                    lo, hi = lo + p[0], hi + p[1]
            s = scale_of(i, sc)
            out[i, k] = (lo / s, hi / s)
    return out


def read_log(fn, tag):
    box, jac = {}, {}
    for ln in open(fn):
        t = ln.split()
        if len(t) == 5 and t[0] == "BOX" and t[1] == tag:
            box[int(t[2])] = (Fraction(t[3]), Fraction(t[4]))
        elif len(t) == 6 and t[0] == "JAC" and t[1] == tag:
            jac[int(t[2]), int(t[3])] = (Fraction(t[4]), Fraction(t[5]))
    return box, jac


def judge(name, mine, logv, mut):
    """the number of intervals that miss the rebuilt hull or stick out of it by more than 1e-3 of its half-width"""
    bad, apart, narrow, out = 0, 0, Fraction(1), Fraction(0)
    for key in sorted(mine):
        lo, hi = mine[key]
        llo, lhi = logv[key]
        half = max((hi - lo) / 2, Fraction(1, 10 ** 60))
        if key == (0 if name == "BOX" else (0, 0)):
            if mut == "boxshift" and name == "BOX":
                llo, lhi = llo + 3 * half, lhi + 3 * half
            if mut == "jacwide" and name == "JAC":
                llo, lhi = lo - 2 * half, hi + 2 * half
        apart += lhi < lo or hi < llo
        d = max(lo - llo, lhi - hi) / half
        out = max(out, d)
        bad += lhi < lo or hi < llo or d > Fraction(1, 1000)
        narrow = min(narrow, (lhi - llo) / (2 * half))
    print(f"{name}: {len(mine)} intervals; disjoint from the rebuilt hull {apart}; sticking out by more than 1e-3 of its "
          f"half-width {bad - apart} (at most {float(out):.1e}); narrowest log interval {float(narrow):.2e} of its hull")
    return bad


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    logs, sets, tag = args
    mut = opt("mutate")
    bad = 0
    for run in ("box_point", "box_c1"):
        sc, vec, mat = read_set(f"{sets}/{run}.set")
        box, jac = read_log(f"{logs}/{run}.log", tag)
        print(f"{run}: scales {sc[0]}, {sc[1]}")
        bad += judge("BOX", dict(enumerate(hull_state(vec, mat, sc))), box, mut)
        if run == "box_c1":
            bad += judge("JAC", hull_jac(vec, mat, sc, 8), jac, mut)
    ok = not bad
    print(f"READBACK ({tag}){'' if not mut else ' [mutation ' + mut + ']'}: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
