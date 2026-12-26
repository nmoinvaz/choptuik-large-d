"""The tail's own factor of notes/LADDER_LAW.md at the first order in alpha^2, and the resonance that rules it (needs
python-flint).  Step 3 takes the tail's equation as linear.  Here its first nonlinear term is kept.

table [omega ...]    rho in ln(factor) = alpha^2 rho + O(alpha^4), alpha^2 = (1 - k)/(1 + k), as A -> 0 at fixed omega:
    from the third order in A of the equations' own recursion in powers of u = 2 S/omega^2, less the part that `late`
    of ladder_law_tail.py already has; at two numbers of powers and on the straight line at S = 0; and the resonance's
    part: data/ladder_law_resonance.csv
check [--mutate=ratio|cubic|size]
    three waves with (momentum) k1 + k2 + k3 = 1 and k1^2 + k2^2 + k3^2 = 1 at k = (2/3, 2/3, -1/3), where
    k1 k2/|k3| = 4/3 is stationary; and rho against (27/16) sqrt(pi omega/3) exp(i(omega ln(4/3) + pi/4)) for large
    omega: exit 1 when one fails, and each mutation must fail
"""

import csv
import os
import sys

import numpy as np
from flint import acb, acb_poly, arb, ctx
from mpmath import mp

import ladder_law as law
import ladder_law_tail as tail

HERE = os.path.dirname(os.path.abspath(__file__))
OPT = dict(x[2:].partition("=")[::2] for x in sys.argv if x.startswith("--"))
MUT, TABLE = OPT.get("mutate"), f"{HERE}/data/ladder_law_resonance.csv"


def third(w, Js):
    """Y = A Y1 + A^3 Y3 with Y1(S = 0) = 2 cos(theta) and Y3(S = 0) = 0.  For each J: Y3 over Y1 in the first harmonic
    of the power u^(J + 1), and conj(Y1)/Y1 there"""
    J = max(Js)
    ctx.prec, ctx.cap = 600, J + 2
    iw, half, quarter = acb(0, 1) * arb(w), acb(arb(1) / 2), acb(arb(1) / 4)
    Y, Z = [acb(1)], []
    for j in range(J + 1):
        Z.append((1 + 2 * j + iw) * Y[j])
        Y.append((2 + 2 * j + iw) * Z[j] / (2 * (j + 1)))
    y, z = acb_poly(Y), acb_poly(Z)
    yb, zb = (acb_poly([c.conjugate() for c in p.coeffs()]) for p in (y, z))
    dy, dyb = y.derivative(), yb.derivative()
    c2, c0 = (y * y).integral() * quarter, (2 * y * yb).integral() * quarter  # ln c = int Y^2/4 du, by harmonics
    s1 = c0 * z + c2 * zb
    s2 = 2 * (c0 * dy + c2 * dyb) + 3 * y * y * yb * half * (0 if MUT == "cubic" else 1)
    V = [acb(0)]
    for j in range(J + 1):
        q = (1 + 2 * j + iw) * V[j] - s1[j]
        V.append(((2 + 2 * j + iw) * q - s2[j]) / (2 * (j + 1)))
    return [(complex(V[j + 1] / Y[j + 1]), complex(Y[j + 1].conjugate() / Y[j + 1])) for j in Js]


def rho(w, places=(0.1, 0.05)):
    """rho from the powers that read the solution near S = 0.1 and 0.05, and on their straight line at S = 0"""
    Js, out = [int(w * w / 4 / S) for S in places], []
    for J, (r, turn) in zip(Js, third(w, Js)):
        f = []
        for e in (1e-3, 2e-3, 4e-3):  # ln of the tail's part less ln A, at three small A^2 = e omega^2
            k = law.brentq(lambda k: law.power(k) - e / 2, 1e-4, 0.9999999999, xtol=1e-15)
            q, S = plain(k, w, J)
            f.append((q - 0.5 * np.log(e * w * w), e * w * w, S))
        d = [(b[0] - a[0]) / (b[1] - a[1]) for a, b in zip(f, f[1:])]
        m = [(a[1] + b[1]) / 2 for a, b in zip(f, f[1:])]
        slope = d[0] - (d[1] - d[0]) / (m[1] - m[0]) * m[0]
        mixed = turn / (8j * w)  # the harmonic 2 of the swing times the harmonic -1
        out.append((J, f[0][2], (r - mixed - slope) * w * w / 2))  # alpha^2 = 2 A^2/omega^2 for small A
    (_, a, x), (_, b, y) = out
    return out, y - (x - y) / (a - b) * b


def plain(k, w, J, N=8001):
    """`late` of ladder_law_tail.py for the powers of u itself, and the S where they read the solution"""
    B, S0, y, act = tail.action(float(k))
    x = np.linspace(-3, 3, N)
    S = w * w / (8 * B * J) * np.exp(x)
    T = w * w / (8 * B * S)
    q = -w * w * np.interp(np.log(S), y, act) - T + (0.5 + 1j * w) * np.log(T) - 2 * B * S0
    q = np.where(2 * B * S > 0.45 * w, -1e9, q - (J + 1) * np.log(2 * S / w**2))
    m = q.real.max()
    size = np.log(w / np.sqrt(2 * np.pi)) - complex(mp.loggamma(1 + 1j * mp.mpf(w))) + 1j * w * np.log(2)
    return np.log(np.trapezoid(np.exp(q - m), x)) + m + size, S[q.real.argmax()]


def resonance(w):
    """the part of rho from the three waves (2/3, 2/3, -1/3): the pole's residue at its stationary point"""
    size = 27 / 16 * (2 if MUT == "size" else 1)
    return size * np.sqrt(np.pi * w / 3) * np.exp(1j * (w * np.log(3 / 2 if MUT == "ratio" else 4 / 3) + np.pi / 4))


def table(ws):
    rows = []
    for w in ws:
        (a, b), r = rho(w)
        f = resonance(w)
        z = [w, a[0], b[0], *(f"{x:.4f}" for q in (a[2], b[2], r, f) for x in (q.real, q.imag))]
        rows.append(z + [f"{abs(r - f):.4f}"])
        print(*rows[-1], flush=True)
    head = "omega J1 J2 re_at_J1 im_at_J1 re_at_J2 im_at_J2 re_rho im_rho re_resonance im_resonance miss".split()
    with open(TABLE, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([head] + rows)


def check():
    bad = 0

    def ok(name, x, limit):
        nonlocal bad
        bad += not x < limit
        print(f"{'ok  ' if x < limit else 'FAIL'} {name}: {x:.2e} (limit {limit:g})", flush=True)

    k = np.array([2, 2, -1]) / 3
    ok("momentum and energy of the three waves", abs(k.sum() - 1) + abs((k**2).sum() - 1), 1e-12)
    # on the surface k1 + k2 + k3 = 1 = k1^2 + k2^2 + k3^2 with k1 - k2 = d: k1 k2/k3 = -p, p = k1 + k2, 4p - 3p^2 = d^2
    p = lambda d: (2 + np.sqrt(4 - 3 * d * d)) / 3
    h = 1e-3
    ok("slope of ln(k1 k2/|k3|) there", abs(np.log(p(h) / p(-h))) / 2 / h, 1e-9)
    ok("its second derivative against -3/8", abs(np.log(p(h) * p(-h) / p(0) ** 2) / h**2 + 3 / 8), 1e-5)
    for w in (24.0, 28.0):
        x = rho(w)[1]
        ok(f"rho less the resonance at omega {w:g}, over sqrt(omega)", abs(x - resonance(w)) / np.sqrt(w), 0.3)
    print("PASS" if not bad else f"{bad} FAILED")
    return bad > 0


if __name__ == "__main__":
    v = [x for x in sys.argv[1:] if not x.startswith("--")]
    if v[:1] == ["table"]:
        table(
            [float(x) for x in v[1:]] or [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 24, 28, 32, 40]
        )
    elif v[:1] == ["check"]:
        sys.exit(check())
    else:
        sys.exit(__doc__)
