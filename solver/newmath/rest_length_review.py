#!/usr/bin/env python3
"""The tails' part of the relation for a rest, derived a second time (notes/REST_LENGTH_REVIEW.md, section 1; #1326).

It shares no code with rest_length.py.  The factor by which a wave e^(k chi) passes one exact reversal is compared with an
integration of the master equation of notes/REST_WAVE.md section 1.  The alternating sum of the later reversals' tails is
compared with its powers |V|^lambda.  Theta is printed for five D, and the size of the tails' part in units of a push.

    rest_length_review.py [--mutate=line|power]   exit 1 when a comparison fails.  line: the bound 3/2 of the factor taken
        as 1.6.  power: lambda without its half turn
    rest_length_review.py factor [D F ...] [--mutate=place|line]   the factor that the core's wave takes at the reversals, for
        each pair D F, as size and turns; without pairs a table over D and F.  Exit 1 when a check fails.  place: the
        reversals' lines taken at the rest's own rapidity instead of half a boost before it

The factor of the core's wave (`core_factor`).  A steady self-similar core of rate F has the tail dy ~ (r/T)^g with
    (F^2 - 1) g^2 + n F^2 g + 2 n F^2 = 0
(notes/PERIOD_CLOSURE.md section 4 for a steady rate).  On the plane X = sqrt(n) ln r, t = sqrt(2n)|phi|, where
ln T = -t/(sqrt(n) F) at the center, Psi = r^(n/2) dy is then one plane wave exp(m (t cosh q + X sinh q)),
    m cosh q = g/(sqrt(n) F),   m sinh q = (n/2 + g)/sqrt(n),   m^2 = 2 - n/4,
with a complex rapidity q.  On its way back from a later rest to the light cone of an earlier one it passes the reversals
at the rapidities -w0/2, -3 w0/2, ..., w0 = 2 artanh(1/s), and takes at each the inverse of `passes`:
    factor = prod over i >= 0 of 1/passes(m cosh(q + w0/2 + i w0)).
The root g with Im q < 0 counts: the part |v|^lambda, lambda = mu + i pi/w0, holds exp(-(pi/w0) Im q) of it, and the
conjugate wave is smaller by exp(2 (pi/w0) Im q).  The steady rate is an assumption; F changes during a rest.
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


LINE = 1.6 if MUT == "line" else 1.5


def passes(k):
    """what e^(k chi) is multiplied by from before a reversal to after it, in Psi"""
    c = LINE
    return math.exp(math.lgamma(1 + k) + math.lgamma(k) - 2 * math.lgamma(0.5 + k)) * (k - c) / (k + c)


def core_rapidity(D, F):
    """m and the complex rapidity of the tail of a steady core of rate F, and how far cosh^2 - sinh^2 is from 1"""
    n = D - 2
    g = mp.polyroots([F * F - 1, n * F * F, 2 * n * F * F])
    if abs(mp.im(g[0])) < 1e-12:
        sys.exit(f"D {D:g}, F {F:g}: the tail does not oscillate, and there is no such factor")
    m = mp.sqrt(2 - mp.mpf(n) / 4)
    for root in g:
        cosh, sinh = root / (mp.sqrt(n) * F) / m, (mp.mpf(n) / 2 + root) / mp.sqrt(n) / m
        q = mp.log(cosh + sinh)
        if mp.im(q) < 0:
            return m, q, float(abs(cosh**2 - sinh**2 - 1))


def core_factor(D, F):
    """the factor as a complex number, its size and its angle those of the docstring"""
    _, a, _, _ = geometry(D)
    m, q, _ = core_rapidity(D, F)
    out = mp.mpc(1)
    for i in range(60):
        k = m * mp.cosh(q + (0 if MUT == "place" else a) + 2 * a * i)
        out /= mp.exp(mp.loggamma(1 + k) + mp.loggamma(k) - 2 * mp.loggamma(0.5 + k)) * (k - LINE) / (k + LINE)
        if abs(k) > 1e9:
            return complex(out)


# size and turns at D 4, computed for the review by the product of rest_length.py (`between`), a separate program
KNOWN = {1.6: (0.533, 0.213), 1.8: (0.571, 0.242), 2.0: (0.602, 0.263), 2.3: (0.642, 0.286)}


def factor(pairs):
    size_turns = lambda z: (abs(z), math.atan2(z.imag, z.real) / 2 / math.pi)  # noqa: E731
    mp.mp.dps = 30
    bad = 0
    for F, known in KNOWN.items():
        got = size_turns(core_factor(4.0, F))
        bad |= abs(got[0] - known[0]) > 1e-3 or abs(got[1] - known[1]) > 1e-3
        print(f"check D 4 F {F:g}: {got[0]:.4f} at {got[1]:+.4f} of a turn, for {known[0]:.3f} at {known[1]:+.3f}")
    wave = max(core_rapidity(D, F)[2] for D in (3.5, 4.0, 5.0) for F in (1.6, 2.0, 2.3))
    bad |= wave > 1e-12
    print(f"check: the tail solves the wave equation within {wave:.0e}")
    for D, F in pairs or [(D, F) for D in (3.5, 4.0, 4.5, 5.0) for F in (1.6, 1.8, 2.0, 2.2, 2.4)]:
        print("D {:g} F {:g}: {:.4f} at {:+.4f} of a turn".format(D, F, *size_turns(core_factor(D, F))))
    print("FAIL" if bad else "pass")
    return int(bad)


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
    words = [a for a in sys.argv[1:] if not a.startswith("--")]
    if words[:1] == ["factor"] and len(words) % 2 == 1:
        sys.exit(factor(list(zip(map(float, words[1::2]), map(float, words[2::2])))))
    sys.exit(main() if not words else __doc__)
