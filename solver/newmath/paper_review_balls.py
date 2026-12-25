#!/usr/bin/env python3
"""Referee's second program for Proposition C.1 of paper/echofree (dimensions 7 to 1002), in ball arithmetic (FLINT).

Written from the text of the paper, before opening solver/newmath/no_echo_whole_D.py.  For an integer n >= 5 and
J = ceil(2.3 n) + 40 it encloses a_1 .. a_J of the limit recursion, checks a_J != 0, and proves by induction that
|a_j/a_{j-1} - (4 j/n - 1)| <= 3 for every j > J:

  A) J < j < 2J   q * |rest_j / a_{j-1}| from the majorant v_i;
  B) j >= 2J      the products are labelled by the position of a largest index m and the ordered pair (p, s), p, s <= m.
                  Raising m and j by one is one to one on labels, and lowers the bound; labels that enter later have
                  max(p, s) = m and are summed as geometric series.

  python3 solver/newmath/paper_review_balls.py LO HI [--out FILE] [--step K]
  python3 solver/newmath/paper_review_balls.py 4 4          D = 6 must be refused (a_J = 0), exit 1
  python3 solver/newmath/paper_review_balls.py 50 50 --mutate sign|coef|short   must exit 1
"""
import argparse
import math
import sys
import time
from fractions import Fraction

from flint import arb, arb_mat, ctx

ap = argparse.ArgumentParser()
ap.add_argument("lo", type=int)
ap.add_argument("hi", type=int)
ap.add_argument("--step", type=int, default=1)
ap.add_argument("--out", default="")
ap.add_argument("--mutate", default="", choices=["", "sign", "coef", "short"])
args = ap.parse_args()


def dot(u, v):
    return (arb_mat(1, len(u), u) * arb_mat(len(v), 1, v))[0, 0]


def series(n, J, prec):
    """t[i] = a_i (t[1] = 2), i = 1..J, as balls."""
    ctx.prec = prec
    t = [arb(0), arb(2), arb(4) / n - 1]
    a1 = arb(1)
    s2 = [arb(0), arb(0), arb(4)]                    # [T^2]_m
    for j in range(3, J + 1):
        prev = t[j - 1]
        s2.append(dot(t[1:j], t[j - 1:0:-1]))        # [T^2]_j
        t3 = dot(t[1:j], s2[j:1:-1])                 # [T^3]_{j+1}
        cub = t3 * (j + 1) / 3 - s2[j]
        aj = -prev + cub / n
        if args.mutate == "sign":
            aj = prev + cub / n
        t.append(aj)
    return t


def exact(n, jmax):
    """a_1 .. a_jmax from (w+psi)^2 psi' = n((1+w) psi - w), coefficient by coefficient, no rewriting."""
    a = [Fraction(0), Fraction(1)]
    for j in range(2, jmax + 1):
        T = [Fraction(0), 1 + a[1]] + a[2:]
        s = sum(T[p] * T[r] * (j + 1 - p - r) * a[j + 1 - p - r]
                for p in range(1, j) for r in range(1, j + 1 - p) if 1 <= j + 1 - p - r <= j - 1)
        a.append(s / n - a[j - 1])
    return a


def low(x):
    return arb(x.lower())


def upp(x):
    return arb(x.upper())


def prove(n):
    J = -(-23 * n // 10) + 40
    if args.mutate == "short":
        J = n + 5
    t = series(n, J, 4 * n + 300)
    for j, x in enumerate(exact(n, 14)):            # the same coefficients from the differential equation, in fractions
        if j > 1 and j <= J and not (t[j] * x.denominator - x.numerator).contains(0):
            return dict(n=n, ok=False, why="recursion")
    if t[J].contains(0):
        return dict(n=n, ok=False, why="a_J not separated from 0")
    sign = 1 if t[J] > 0 else -1
    ctx.prec = 160
    q = arb(1) / n
    at = [abs(+x) for x in t]
    c4 = 4 if args.mutate != "coef" else 1
    l = lambda i: q * c4 * i - 4
    u = lambda i: q * 4 * i + 2
    M = 2 * J + 5
    # part A
    v = list(at)
    for i in range(J + 1, M + 1):
        v.append(v[-1] * l(i))
    s2 = [arb(0), arb(0)]
    for m in range(2, 2 * J + 1):
        s2.append(dot(v[1:m], v[m - 1:0:-1]))
    boundA = arb(0)
    for j in range(J + 1, 2 * J):
        t3 = dot(v[1:j], s2[j:1:-1])
        rest = (t3 - 12 * v[j - 1]) * (j + 1) / 3 - (s2[j] - 4 * v[j - 1])
        boundA = boundA.max(upp(q * rest / v[j - 1]))
    # part B: mu nondecreasing below the ratios
    mu = [arb(0)] * (M + 1)
    run = low(l(M))
    for i in range(M, J // 2, -1):
        lb = low(t[i] / t[i - 1]) if i <= J else low(l(i))
        run = run.min(lb)
        mu[i] = run
    j = 2 * J
    mmin = (j + 1 + 2) // 3
    if not mu[mmin + 1] > 0:
        return dict(n=n, ok=False, why="mu not positive")
    for i in range(mmin, J + 1):                    # used in the ratios of the late labels
        if not t[i] / t[i - 1] < u(i):
            return dict(n=n, ok=False, why="ratio above 4qj+2 before J")
    # P[m] = prod_{i=m+1}^{j-1} 1/mu_i
    P = arb(1)
    av = list(at)                                   # upper bounds of |a_i| beyond J
    for i in range(J + 1, M + 1):
        av.append(av[-1] * u(i))
    # |a_m| P for m > J cancels against a_{j-1}: use |a_m/a_{j-1}| <= prod 1/mu for every m
    tot = arb(0)
    for m in range(j - 2, mmin - 1, -1):
        P = P / mu[m + 1]
        r = j + 1 - m
        lo = max(1, r - m)
        seg = at[lo:r - lo + 1]
        tot += dot(seg, seg[::-1]) * P
    old = q * tot * (j + 1)                         # 3 positions times (j+1)/3
    # new labels: {p, m, m} at j = p + 2m - 1 > 2J, weight 6 (3 if p = m), first entry m0(p), then a geometric series
    mun = lambda i: l(i) if i > J else mu[i]
    amax = lambda i: av[i]
    K = 3 * J + 10
    while len(av) <= 2 * J + 2:
        av.append(av[-1] * u(len(av)))
    # prefix products of mu
    pre = {}
    base = mmin - 2
    acc = arb(1)
    pre[base] = acc
    top = 3 * (2 * J // 3 + 40)
    for i in range(base + 1, top + 2 * J + 5):
        acc = acc * mun(i)
        pre[i] = acc

    def E(p, m):
        jj = p + 2 * m - 1
        return q * 2 * (jj + 1) * amax(p) * amax(m) * pre[m] / pre[jj - 1]

    new = arb(0)
    worst1 = arb(0)
    pstar = (2 * J + 1) // 3 + 2
    for p in range(1, pstar + 1):
        m0 = max(p, (2 * J + 1 - p) // 2 + 1)
        jj = p + 2 * m0 - 1
        assert jj > 2 * J
        # ratio of successive m: (jj+3)/(jj+1) u_{m+1} mu_{m+1}/(mu_jj mu_jj+1), for m >= m0
        # u_{m+1} mu_{m+1} <= u_{m+1}^2 ; sup over m >= m0 of u_{m+1}^2/(l_{2m+p-1} l_{2m+p}); both are of the form
        # (linear)/(linear), decreasing in m because u(m+1)/l(2m+p-1) has numerator (4q)(-4+4q(p-1)) - 2*4q*(2+4q) < 0
        rat = arb(jj + 3) / (jj + 1) * u(m0 + 1) ** 2 / (l(jj) * l(jj + 1))
        dec = 4 * q * (4 * q * p - 4) - 8 * q * (4 * q + 2)
        if not dec < 0:
            # increasing towards the limit 1/4: use the larger of the two
            rat = rat.max(arb(jj + 3) / (jj + 1) / 4)
        worst1 = worst1.max(upp(rat))
        if not rat < 1:
            return dict(n=n, ok=False, why="ratio in m")
        new += E(p, m0) / (1 - rat)
    # p > pstar: m0 = p. e_p = E(p,p) falls geometrically: ratio (j+4)/(j+1) u_{p+1}^2 mu_{p+1}/(mu_{3p-1}mu_{3p}mu_{3p+1})
    p = pstar
    jj = 3 * p - 1
    ratp = arb(jj + 4) / (jj + 1) * u(p + 1) ** 3 / (l(jj) * l(jj + 1) * l(jj + 2))
    ratp = ratp.max(arb(jj + 4) / (jj + 1) * arb(4) / 27)
    ratm = arb(jj + 3) / (jj + 1) * u(p + 1) ** 2 / (l(jj) * l(jj + 1))
    ratm = ratm.max(arb(jj + 3) / (jj + 1) / 4)
    if not (ratp < 1 and ratm < 1):
        return dict(n=n, ok=False, why="ratio in p")
    new += E(p, p) * ratp / (1 - ratp) / (1 - ratm)
    B = upp(old + new)
    ok = bool(boundA < 3) and bool(B < 3)
    return dict(n=n, ok=ok, J=J, sign=sign, A=float(boundA), old=float(upp(old)), new=float(upp(new)), B=float(B),
                rj=float(t[J] / t[J - 1]), why="")


bad = 0
fh = open(args.out, "a") if args.out else None
mxA = mxB = 0
for n in range(args.lo, args.hi + 1, args.step):
    t0 = time.time()
    d = prove(n)
    exp = 1 if n % 4 in (0, 3) else -1
    if not d["ok"]:
        bad += 1
        line = f"{n},FAIL,{d.get('why') or 'bound over 3'},{d.get('A')},{d.get('B')}"
    else:
        if d["sign"] != exp:
            bad += 1
        mxA, mxB = max(mxA, d["A"]), max(mxB, d["B"])
        line = f"{n},{d['J']},{d['sign']:+d},{'as in the paper' if d['sign']==exp else 'WRONG SIGN'},{d['A']:.6f},{d['old']:.6f},{d['new']:.3e},{d['B']:.6f},{time.time()-t0:.1f}"
    print(line, flush=True)
    if fh:
        fh.write(line + "\n")
        fh.flush()
print(f"max first case {mxA:.4f}, max other two {mxB:.4f}, failures {bad}")
sys.exit(1 if bad else 0)
