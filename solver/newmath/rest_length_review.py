#!/usr/bin/env python3
"""The tails' part of the relation for a rest, derived a second time (notes/REST_LENGTH_REVIEW.md, section 1; #1326).

It shares no code with rest_length.py.  The factor by which a wave e^(k chi) passes one exact reversal is compared with an
integration of the master equation of notes/REST_WAVE.md section 1.  The alternating sum of the later reversals' tails is
compared with its powers |V|^lambda.  Theta is printed for five D, and the size of the tails' part in units of a push.

    rest_length_review.py [--mutate=line|power]   exit 1 when a comparison fails.  line: the bound 3/2 of the factor taken
        as 1.6.  power: lambda without its half turn
"""

import math
import sys

import mpmath as mp
from scipy.integrate import solve_ivp

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")


def geometry(D):
    """n, a = w0/2 and the two exponents of the next reversal's tail in U and V"""
    n = D - 2
    a = math.atanh(1 / math.sqrt(n + 1))
    return n, a, math.exp(-a) - math.sqrt(n) / 4, math.exp(a) + math.sqrt(n) / 4


def passes(k):
    """what e^(k chi) is multiplied by from before a reversal to after it, in Psi"""
    c = 1.6 if MUT == "line" else 1.5
    return math.exp(math.lgamma(1 + k) + math.lgamma(k) - 2 * math.lgamma(0.5 + k)) * (k - c) / (k + c)


def integrated(k, L=9.0):
    def potential(x):
        ch, sh, A = math.cosh(x), math.sinh(x), math.atan(math.sinh(x))
        g, g1, g2 = 1 + sh * A, ch * A + sh / ch, sh * A + 1 + 1 / ch**2
        return 1 / (4 * ch * ch) - 2 * (0.5 / ch**2 + g2 / g - (g1 / g) ** 2)

    f = solve_ivp(lambda x, y: [y[1], (k * k + potential(x)) * y[0]], [-L, L], [1, k], rtol=1e-11, atol=1e-13)
    return (f.y[0, -1] + f.y[1, -1] / k) / 2 * math.exp(-2 * k * L)


def theta(D):
    _, a, alpha, beta = geometry(D)
    out = 1.0
    for m in range(1, 40):
        k = alpha * math.exp(-a * (2 * m - 1)) + beta * math.exp(a * (2 * m - 1))
        if k > 1e6:
            return out
        out /= passes(k)


def main():
    bad = 0
    print("Theta:", "  ".join(f"D {D:g}: {theta(D):.4f}" for D in (3.5, 4, 4.5, 5, 6)))
    for k in (2.0, 3.0, 4.5, 6.0):
        a, b = passes(k), integrated(k)
        bad |= abs(a / b - 1) > 1e-5
        print(f"factor at k {k}: closed {a:.6f}, integrated {b:.6f}")
    mp.mp.dps = 200
    n, a, _, beta = geometry(4.0)
    w0 = 2 * a
    for k, h in ((3, 5.662486790), (4, 7.505759503)):
        d = mp.mpf(n * h / 2)
        M = int(d / w0) + 1
        index = lambda q: (d + 1j * mp.pi * (2 * q + (0 if MUT == "power" else 1))) / w0  # noqa: B023, E731
        for v in (0.05, 0.1):
            total = mp.mpf(0)
            for j in range(-45, 45):
                x = beta * v * mp.exp(j * mp.mpf(w0))
                total += (-1) ** j * mp.exp(-j * d) * (mp.exp(-x) - sum((-x) ** i / mp.factorial(i) for i in range(M)))
            powers = sum(mp.re(mp.gamma(-index(q)) * (beta * mp.mpf(v)) ** index(q)) for q in range(-12, 12)) / w0
            bad |= abs(total / powers - 1) > 1e-4
            print(f"solution {k}, |V| {v}: sum {mp.nstr(total, 8)}, powers {mp.nstr(powers, 8)}")
    for D, h, wait in ((4.0, 3.848154261, 2.11864), (4.0, 5.662486790, 3.57461), (5.0, 4.270789110, 2.59801)):
        n, a, _, beta = geometry(D)
        d, U = n * h / 2, n * h * math.exp(a) - 2 * math.sqrt(n) * (wait + math.log(2) / n)
        size = 4 * theta(D) / (math.sqrt(2) * n * n) * math.exp(-2 * d + math.sqrt(n) * U / 4) * (2 * math.sqrt(n) * beta) ** (d / 2 / a)
        print(f"D {D:g}, h {h:.6f}: size of the tails' part in units of a push {size:.5g}")
    print("FAIL" if bad else "pass")
    return int(bad)


if __name__ == "__main__":
    sys.exit(main())
