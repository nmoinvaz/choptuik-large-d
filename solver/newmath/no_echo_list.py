#!/usr/bin/env python3
"""no_echo_list.py [--infinity=FILE.csv] [--by_D=FILE.csv] [--count=100] [--procs=4] [--mutate=drop|index|one|phase]: the smooth solutions without an echo, numbered from the smallest drift rate r.

phi = r ln(-t) + f(x). Number 1 is the flat cosmology, r^2 = n/(n + 1), n = D - 2.
--infinity  r_j at D = infinity, j = 1 to --count: the j-th zero in x = r^2 of the late coefficient g_J (no_echo_infinity.py), from two orders J that must agree to 1e-9.
            The first ones come from a scan of the sign, the others start at the rule r^2 = 2j - 5/2 + 1.82052/r. Checks: g_J changes sign between any two neighbors
            of the list and nowhere twice on a grid of step 0.1 up to number 11; the values stored in no_echo_infinity.csv come out to 1e-12.
--by_D      the first --members=8 at finite D in ball arithmetic (no_echo_rule.py): from a scan of each (k, k + 1) in N up to D = 22, from the rule of
            no_echo_rule.py above. Number 1 is written in closed form, since at odd D its N is whole and the scan cannot see it. Checks: the scan
            finds it at the other D, the two agree at D = 22, the float64 values of no_echo_plane.csv come out to 1e-6, r grows
            with the number, r^2 < n.
A list of sign changes is numerical evidence: a pair of zeros closer than the grid would be missed. With --infinity, --mutate=drop spoils
the recursion and --mutate=index leaves one solution out; with --by_D, --mutate=one leaves one out at D = 5 and
--mutate=phase starts at the wrong place of the rule. All must fail."""
import csv
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from flint import arb, ctx

import no_echo_infinity as inf
import no_echo_rule as rule

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
B = 1.82052
LOW_D = [3.1, 3.2, 3.35, 3.5, 3.75, 4, 4.5, 5, 6, 7, 8, 10, 12, 16, 22]
HIGH_D = [22, 30, 42, 62, 102, 202, 502]


def late(x, J):
    ctx.prec = 1500 + 3 * J
    return inf.members(arb(x), J).mid()


def scan(J, top):
    """the zeros of g_J in (1.05, top), from its sign on a grid of step 0.1"""
    xs = [1.05 + 0.1 * i for i in range(int((top - 1.05) / 0.1) + 1)]
    v = [late(x, J) > 0 for x in xs]
    return [(a + b) / 2 for a, b, p, q in zip(xs, xs[1:], v, v[1:]) if p != q]


def zero(job):
    start, J = job
    ctx.prec = 1500 + 3 * J
    a, b = arb(start) - arb("0.01"), arb(start) + arb("0.01")
    fa, fb = late(a, J), late(b, J)
    for _ in range(40):
        c = (b - fb * (b - a) / (fb - fa)).mid()
        a, fa, d, b = b, fb, abs(c - b), c
        fb = late(b, J)
        if d < arb("1e-24"):
            return b.str(20, radius=False)
    return "nan"


def side(job):
    return bool(late(*job) > 0)


def law(j):
    x = 2.0 * j - 2.5
    for _ in range(60):
        x = 2 * j - 2.5 + B / math.sqrt(x)
    return x


def infinity(pool, count):
    start = scan(200, law(11) + 1.0)
    bad = len(start) != 10
    print(f"sign changes of g_200 on the grid: {len(start)}, numbers 2 to 11  {'FAIL' if bad else 'OK'}", flush=True)
    start += [law(j) for j in range(12, count + 1)]
    orders = [max(160, 5 * j + 60) for j in range(2, count + 1)]
    one = list(pool.map(zero, zip(start, orders)))
    two = list(pool.map(zero, zip(start, [J + 40 for J in orders])))
    x = [1.0] + [float(v) for v in two]
    if kw.get("mutate") == "index":
        del x[30], one[29], two[29]
    apart = max(abs(float(p) - float(q)) for p, q in zip(one, two))
    ends = [(a + b) / 2 for a, b in zip(x[1:], x[2:])]
    s = list(pool.map(side, [(e, max(160, 5 * i + 80)) for i, e in enumerate(ends, 2)]))
    alternate = all(p != q for p, q in zip(s, s[1:]))
    near = max(abs(v - law(j)) for j, v in enumerate(x[1:], 2))
    known = {int(r["index"]): float(r["value"]) for r in csv.DictReader(open(Path(__file__).parent / "no_echo_infinity.csv")) if r["list"] == "members"}
    off = max(abs(x[j - 1] - v) for j, v in known.items() if j <= len(x))
    ok = [apart < 1e-9, alternate, off < 1e-12 * 200, near < 0.35, len(x) == count]
    print(f"two orders agree to {apart:.1e}; signs alternate {alternate}; stored values off by {off:.1e}; farthest from the rule {near:.3f}; {len(x)} solutions  {'OK' if all(ok) else 'FAIL'}")
    rows = [[1, "", "1", "1"]] + [[j, J + 40, v, f"{math.sqrt(float(v)):.12f}"] for j, (J, v) in enumerate(zip(orders, two), 2)]
    return bad + (not all(ok)), rows


def low(job):
    """the zeros in (k, k + 1) from the sign of the ball-arithmetic function on a grid that is fine at both ends: near D = 3 they sit just above whole N"""
    D, k = job
    ctx.prec = 600
    n = arb(str(D)) - 2
    ts = [1e-4, 1e-3, 0.01, 0.04, 0.1, 0.25, 0.4, 0.55, 0.7, 0.85, 0.96, 0.99, 0.999]
    xs = [arb(k) + arb(str(t)) for t in ts if k + t > (D - 2) / 2 + 1e-3]
    v = [gap(n, x) for x in xs]
    out = []
    for a, b, fa, fb in zip(xs, xs[1:], v, v[1:]):
        if not fa * fb < 0:
            continue
        for _ in range(60):
            c = (b - fb * (b - a) / (fb - fa)).mid()
            fc = gap(n, c)
            if fc * fb < 0:
                a, fa = b, fb
            else:
                fa = fa / 2
            d = abs(c - b)
            b, fb = c, fc
            if d < arb("1e-13") or fc == 0:
                break
        out.append(float(b))
    return D, out


def gap(n, N):
    """rule.gap with the two solutions compared at 0.3 of the cone series' radius of convergence, which shrinks at small n"""
    N = N.mid()
    Q = 1 - n / (2 * N)
    g = rule.cone(n, Q, max(260, int(3 * float(N))))
    R = min(math.exp(-float(abs(c).log()) / k) for k, c in enumerate(g) if k >= len(g) // 2 and c != 0)
    x = arb(min(0.3 * R, 0.3 * float(1 - Q)))
    f = rule.center(n, Q)
    u = arb(6)
    F = arb(0)
    for c in reversed(f):
        F = F / u + c
    F = F.mid()
    worst = 0.0
    while u > (1 + x) * (1 + arb("1e-60")):
        h = min((u - 1) * arb("0.18"), u - 1 - x, key=float).mid()
        F, e = rule.step(n, Q, u.mid(), F, -h)
        u = (u - h).mid()
        worst = max(worst, float((e / (u - 1) ** N).upper()))
    G = arb(0)
    y = (u - 1).mid()
    for c in reversed(g):
        G = G * y + c.mid()
    v = ((F - G) / y ** N * (N * arb.pi()).sin()).mid()
    last = float((abs(g[-1]) * y ** (len(g) - 1) / y ** N).upper())
    if max(last, worst) > 1e-9 * abs(float(v)) and abs(float(v)) > 1e-9:
        raise SystemExit(f"n {float(n):g}, N {float(N):.6f}: the series' last terms are too large, {last:.1e} and {worst:.1e} against {float(v):.1e}")
    return v


def high(job):
    D, j = job
    ctx.prec = 600
    n = arb(D - 2)
    want = n / 2 + j - 1.25 + (0.5 if kw.get("mutate") == "phase" else 0)
    for _ in range(60):
        Q = 1 - n / (2 * want)
        want = (n / 2 + j - 1.25 + (0.5 if kw.get("mutate") == "phase" else 0) + rule.B0 * (1 - Q / 2) / (n * Q).sqrt()).mid()
    N = rule.member(n, want)
    return D, j, math.nan if N is None else float(N)


def by_D(pool, count):
    F = {D: [] for D in LOW_D}
    for D, N in pool.map(low, [(D, k) for D in LOW_D for k in range(max(1, math.floor((D - 2) / 2)), math.floor((D - 2) / 2) + count + 1)]):
        F[D] += N
    flat = [min(abs(v - (D - 1) / 2) for v in N) for D, N in F.items() if (D - 1) / 2 % 1]
    bad = not max(flat) < 1e-10
    print(f"the scan finds the flat cosmology at the {len(flat)} dimensions where its N is not whole, off by {max(flat):.1e}  {'FAIL' if bad else 'OK'}")
    F = {D: [(D - 1) / 2] + sorted(v for v in N if abs(v - (D - 1) / 2) > 1e-9)[: count - 1] for D, N in F.items()}
    top = {D: [(D - 1) / 2] for D in HIGH_D}
    for D, j, N in pool.map(high, [(D, j) for D in HIGH_D for j in range(2, count + 1)]):
        top[D].append(N)
    both = max(abs(a - b) for a, b in zip(F[22], top[22]))
    bad += not both < 1e-9
    print(f"D 22, scan and rule start apart by {both:.1e}  {'OK' if both < 1e-9 else 'FAIL'}")
    known = {}
    for r in csv.DictReader(open(Path(__file__).parent / "no_echo_plane.csv")):
        known.setdefault(float(r["D"]), []).append(float(r["N"]))
    for D, N in known.items():
        if (D - 1) / 2 % 1 == 0:
            N.insert(0, (D - 1) / 2)
    if kw.get("mutate") == "one":
        del F[5][2]
    off = max(abs(a - b) for D, N in known.items() if D in F for a, b in zip(F[D], N))
    bad += not off < 1e-6
    print(f"against the float64 values of no_echo_plane.csv at {sum(D in F for D in known)} dimensions: apart by {off:.1e}  {'OK' if off < 1e-6 else 'FAIL'}")
    rows = []
    for D, N in {**top, **F}.items():
        n = D - 2
        r = [math.sqrt(n - n * n / (2 * v)) for v in N]
        ok = len(r) == count and all(a < b for a, b in zip(r, r[1:])) and r[-1] ** 2 < n and abs(r[0] ** 2 - n / (n + 1)) < 1e-9
        bad += not ok
        rows += [[f"{D:g}", j, f"{v:.12g}", f"{q:.12g}"] for j, (v, q) in enumerate(zip(N, r), 1)]
        print(f"D {D:g}: N {' '.join(f'{v:.6f}' for v in N)}\n     r {' '.join(f'{v:.6f}' for v in r)}  {'OK' if ok else 'FAIL'}", flush=True)
    return bad, sorted(rows, key=lambda v: (float(v[0]), v[1]))


if __name__ == "__main__":
    bad = 0
    with ProcessPoolExecutor(int(kw.get("procs", 4))) as pool:
        for name, run, count, head in (("infinity", infinity, int(kw.get("count", 100)), ["number", "order_J", "r2", "r"]), ("by_D", by_D, int(kw.get("members", 8)), ["D", "number", "N", "r"])):
            if name in kw:
                b, rows = run(pool, count)
                bad += b
                if kw[name] != "1" and "mutate" not in kw:
                    with open(kw[name], "w", newline="") as h:
                        csv.writer(h, lineterminator="\n").writerows([head] + rows)
    print("PASS" if not bad else "FAIL")
    sys.exit(bad > 0)
