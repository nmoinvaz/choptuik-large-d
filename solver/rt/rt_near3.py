#!/usr/bin/env python3
"""Which law does Delta follow as D goes to 3, and where does it end? (#1195, #1328)  notes/LOW_D_LIMIT.md 5.2

    python3 solver/rt/rt_near3.py fit [-o solver/rt/data/rt_near3.csv] [--values=solver/rt/data/rt_values.csv] [--mutate=noise]
    python3 solver/rt/rt_near3.py forecast [--at=1:3.0005,2:3.0003]
    python3 solver/rt/rt_near3.py planted [--mutate=shift]

With s = sqrt(D - 3), a law is a list of functions of s. For n = 5 to 10 its first n functions are put through n solved points and must
predict a point they do not contain: the lowest one, from the n points above it. The miss is the test, and no error of the points enters it
(they are good to 1e-13 and better). Then the law through the lowest n points gives Delta at s = 0.

A law's score is the geometric mean of its misses at n = 7, 8, 9, since a single miss can be small by a change of sign. A law is kept when
its score is within KEEP times the best one's. The range of the kept laws' limits at n = 7, 8, 9 is a spread over laws and points, not
an error bar.

planted runs the same code on made values at the same D, with known limits, and exits 1 unless
  A  analytic in s:            the powers of s score best and every kept law's limit is right to 1e-3
  B  with terms s^k ln s:      a law with a logarithm scores best, the powers of s are not kept, the kept range widened by WIDE holds the truth
  C  in powers of s^0.62:      the powers of s are not kept, the kept range widened by WIDE holds the truth
--mutate=shift moves the truth's limit by 0.2 and must fail. fit runs planted first. --mutate=noise adds 1e-6 of alternating sign to the points
before the fit; the scores then no longer tell the laws apart, and it must exit 1 (the best law's score must be 30 times below the powers of s).
"""
import csv
import os
import sys

from mpmath import cos, exp, lu_solve, log, matrix, mp, mpf, sqrt

HERE = os.path.dirname(os.path.abspath(__file__))
KEEP, WIDE = 30, 3
NS = (5, 6, 7, 8, 9, 10)


def term(k, j=0):
    return lambda s: s ** k * log(s) ** j


def triangle(n):
    out, k = [(0, 0)], 1
    while len(out) < n:
        out += [(k, j) for j in range(k, -1, -1)]
        k += 1
    return [term(*p) for p in out[:n]]


def pairs(a):
    """1, s, s^a, s^2, s^(1+a), ..."""
    return lambda n: ([term(0)] + [f for k in range(1, n) for f in (term(k), term(k - 1 + mpf(a)))])[:n]


def powers(a):
    return lambda n: [term(mpf(a) * k) for k in range(n)]


LAWS = {
    "powers of D - 3": powers("2"),
    "powers of s": powers("1"),
    "powers of s^0.9": powers("0.9"),
    "powers of s^0.8": powers("0.8"),
    "powers of s^0.7": powers("0.7"),
    "powers of s^0.6": powers("0.6"),
    "powers of s^0.5": powers("0.5"),
    "s^k and s^(k + 1/4)": pairs("1.25"),
    "s^k and s^(k + 1/2)": pairs("1.5"),
    "powers of s, one s ln s": lambda n: [term(0), term(1, 1), term(1)] + [term(k) for k in range(2, n - 1)],
    "s^k and s^k ln s": lambda n: ([term(0)] + [f for k in range(1, n) for f in (term(k), term(k, 1))])[:n],
    "s^k (ln s)^j, j <= k": triangle,
}


def points(path, sol):
    best = {}
    for r in csv.DictReader(open(path, newline="")):
        if r["solution"] == sol:
            D, v = mpf(r["D_solved"]), (int(r["M"]), mpf(r["Delta"]))
            if D not in best or v[0] > best[D][0]:
                best[D] = v
    return sorted((sqrt(D - 3), v[1]) for D, v in best.items())


def through(P, fs):
    """the coefficients of the law through the points, each function scaled to its size at the highest one"""
    top = P[-1][0]
    scale = [f(top) for f in fs]
    A = matrix(len(P), len(fs))
    for i, (s, _) in enumerate(P):
        for j, f in enumerate(fs):
            A[i, j] = f(s) / scale[j]
    c = lu_solve(A, matrix([d for _, d in P]))
    return lambda s: sum(c[j] * f(s) / scale[j] for j, f in enumerate(fs)), c[0]


def study(P):
    """{law: ([miss at each n], [limit at each n], score)}, and the laws kept"""
    out = {}
    for name, law in LAWS.items():
        miss, lim = [], []
        for n in NS:
            miss.append(through(P[1:n + 1], law(n))[0](P[0][0]) - P[0][1])
            lim.append(through(P[:n], law(n))[1])
        i = NS.index(7)
        out[name] = miss, lim, exp(sum(log(abs(m)) for m in miss[i:i + 3]) / 3)
    best = min(v[2] for v in out.values())
    return out, [k for k, v in out.items() if v[2] <= KEEP * best]


def limits(res, kept):
    i = NS.index(7)
    v = [x for k in kept for x in res[k][1][i:i + 3]]
    return min(v), max(v)


def planted(mutate, P):
    S = [s for s, _ in P]
    off = mpf("0.2") if mutate == "shift" else 0
    truths = [("A", mpf(2), lambda s: 2 + exp(-3 * s) - 1 + s / (1 + 4 * s)),
              ("B", mpf("2.3"), lambda s: mpf("2.3") + 3 * s * log(s) * exp(-2 * s) + 5 * s + 4 * s ** 2 * cos(3 * s)),
              ("C", mpf("2.4"), lambda s: mpf("2.4") - 3 * s ** mpf("0.62") + 9 * s ** mpf("1.24") - 4 * s ** mpf("1.86") * exp(-s))]
    ok = True
    for name, truth, f in truths:
        res, kept = study([(s, f(s)) for s in S])
        lo, hi = limits(res, kept)
        best = min(res, key=lambda k: res[k][2])
        half = (hi - lo) / 2
        inside = abs(truth + off - (lo + hi) / 2) <= WIDE * max(half, mpf("1e-3") if name == "A" else 0)
        good = inside and (best == "powers of s" if name == "A" else "powers of s" not in kept and (name == "C" or "ln" in best))
        ok &= good
        print(f"planted {name}: truth {mp.nstr(truth + off, 5)}, best law '{best}', kept {len(kept)}, limits {mp.nstr(lo, 7)} to {mp.nstr(hi, 7)}: {'ok' if good else 'FAIL'}")
    return ok


def main(argv):
    mp.dps = 50
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "") for a in argv if a.startswith("--"))
    path = o.get("values", os.path.join(HERE, "data", "rt_values.csv"))
    P = {k: points(path, k) for k in "12"}
    cmd = next((a for a in argv if not a.startswith("-")), "")
    if cmd == "planted":
        return 0 if all([planted(o.get("mutate"), P[k]) for k in "12"]) else 1
    if cmd == "forecast":
        for item in o.get("at", "1:3.0005,2:3.0003").split(","):
            sol, D = item.split(":")
            res, kept = study(P[sol])
            v = sorted((through(P[sol][:9], LAWS[k](9))[0](sqrt(mpf(D) - 3)), k) for k in kept)
            print(f"solution {sol}, D {D}, from the 9 points down to D {mp.nstr(3 + P[sol][0][0] ** 2, 12)}: {mp.nstr(v[0][0], 12)} ({v[0][1]}) to {mp.nstr(v[-1][0], 12)} ({v[-1][1]})")
        return 0
    if cmd != "fit":
        sys.exit(__doc__)
    if not all([planted(None, P[k]) for k in "12"]):
        return 1
    rows, bad = [], 0
    for sol in "12":
        Q = [(s, d + (mpf("1e-6") * (-1) ** i if o.get("mutate") == "noise" else 0)) for i, (s, d) in enumerate(P[sol])]
        res, kept = study(Q)
        lo, hi = limits(res, kept)
        print(f"\nsolution {sol}: lowest points D {', '.join(mp.nstr(3 + s * s, 10) for s, _ in Q[:3])}; miss at n = 7, 8, 9, then the limits")
        for k, (miss, lim, score) in sorted(res.items(), key=lambda t: t[1][2]):
            i = NS.index(7)
            print(f"  {k:26s} {'kept' if k in kept else '    '}  " + "  ".join(f"{mp.nstr(m, 2):>8s}" for m in miss[i:i + 3]) + "   " + " ".join(f"{mp.nstr(v, 5):>7s}" for v in lim[i:i + 3]))
            rows += [dict(solution=sol, law=k, points=n, lowest_D=mp.nstr(3 + Q[0][0] ** 2, 13), miss=mp.nstr(m, 3), limit=mp.nstr(v, 8), kept=int(k in kept))
                     for n, m, v in zip(NS, miss, lim)]
        told = res["powers of s"][2] > KEEP * min(v[2] for v in res.values())
        bad += not told
        print(f"  kept laws end at {mp.nstr(lo, 5)} to {mp.nstr(hi, 5)}; powers of s and of D - 3 {'ruled out as they stand' if told else 'NOT told apart: FAIL'}")
    out = argv[argv.index("-o") + 1] if "-o" in argv else None
    if out and not o.get("mutate"):
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(f"{len(rows)} rows in {out}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
