"""The tail's own factor of notes/LADDER_LAW.md at the first order in alpha^2, and the resonance that rules it (needs
python-flint).  Step 3 takes the tail's equation as linear.  Here its first nonlinear term is kept.

table [omega ...]    rho in ln(factor) = alpha^2 rho + O(alpha^4), alpha^2 = (1 - k)/(1 + k), as A -> 0 at fixed omega:
    from the third order in A of the equations' own recursion in powers of u = 2 S/omega^2, less the part that `late`
    of ladder_law_tail.py already has, on the straight line at S = 0 through five numbers of powers; beside it the
    resonance's whole part and its leading term: data/ladder_law_resonance.csv
fits                 what free fits to rho give for the resonance's size, turn and phase: ladder_law_resonance_fits.csv
small                the whole equations' factor at small alpha against alpha^2 rho: data/ladder_law_small_alpha.csv
check [--mutate=ratio|cubic|size]
    three waves with (momentum) k1 + k2 + k3 = 1 and k1^2 + k2^2 + k3^2 = 1 at k = (2/3, 2/3, -1/3), where
    k1 k2/|k3| = 4/3 is stationary; and rho less the resonance's whole part must not depend on omega: exit 1 when one
    fails, and each mutation must fail
"""

import csv
import os
import sys

import numpy as np
from flint import acb, acb_poly, arb, ctx
from mpmath import mp
from scipy.optimize import minimize_scalar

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


def rho(w, places=(0.1, 0.075, 0.05, 0.0375, 0.025)):
    """rho on the straight line at S = 0 through the powers that read the solution near these S, and its scatter"""
    Js, out = [int(w * w / 4 / S) for S in places], []
    for J, (r, turn) in zip(Js, third(w, Js)):
        f = []
        for e in (1e-3, 2e-3, 4e-3):  # ln of the tail's part less ln A, at three small A^2 = e omega^2
            k = law.brentq(lambda k: law.power(k) - e / 2, 1e-4, 0.9999999999, xtol=1e-15)
            q, S = plain(k, w, J)
            f.append((q - 0.5 * np.log(e * w * w), e * w * w))
        turn_free = lambda x: x.real + 1j * ((x.imag + np.pi) % (2 * np.pi) - np.pi)
        d = [turn_free(b[0] - a[0]) / (b[1] - a[1]) for a, b in zip(f, f[1:])]
        m = [(a[1] + b[1]) / 2 for a, b in zip(f, f[1:])]
        slope = d[0] - (d[1] - d[0]) / (m[1] - m[0]) * m[0]
        # the harmonic 2 of the swing at S times the harmonic -1
        mixed = turn / (8j * w) * (1 - np.exp(-2 * S)) / (2 * S)
        out.append((S, (r - mixed - slope) * w * w / 2))  # alpha^2 = 2 A^2/omega^2 for small A
    S, x = (np.array(q) for q in zip(*out))
    line = np.polyfit(S, x, 1)
    return line[1], np.abs(np.polyval(line, S) - x).max()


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
    """The part of rho from the pole's residue on the surface where three waves join.  With q = 3 (k1 + k2)/4 = e^-t it
    is an integral of e^(-i omega t) from the stationary point t = 0 on, turned to t = -i x^2/omega.  Returns its
    leading term for large omega too"""
    ratio, size = 3 / 2 if MUT == "ratio" else 4 / 3, 27 / 16 * (2 if MUT == "size" else 1)
    lead = size * np.sqrt(np.pi * w / 3) * np.exp(1j * (w * np.log(ratio) + np.pi / 4))
    x, weight = np.polynomial.legendre.leggauss(200)
    x = 3.5 * (x + 1)
    t = -1j * x * x / w
    h = np.exp(t / 2) / (np.exp(-t) - 0.75) ** 2 / np.sqrt((1 - np.exp(-t)) / t) / 16
    return lead * 2 / np.sqrt(np.pi) * 3.5 * (weight @ (np.exp(-x * x) * h)), lead


def table(ws):
    rows = []
    for w in ws:
        (r, scatter), (whole, lead) = rho(w), resonance(w)
        z = [w, *(f"{x:.4f}" for q in (r, whole, lead, r - whole) for x in (q.real, q.imag))]
        rows.append(z + [f"{abs(r / lead):.4f}", f"{abs(r / whole):.4f}", f"{scatter:.4f}"])
        print(*rows[-1], flush=True)
    head = "omega re_rho im_rho re_resonance im_resonance re_leading im_leading re_rest im_rest"
    head += " size_over_leading size_over_resonance scatter"
    with open(TABLE, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([head.split()] + rows)


def fits():
    """free fits of rho over all omega and over the upper half: size and turn of rho itself; the same of rho less its
    mean distance from the resonance; and rho = c resonance + d with the turn left free"""
    R = [{k: float(x) for k, x in r.items()} for r in csv.DictReader(open(TABLE))]
    w = np.array([r["omega"] for r in R])
    z, f, lead = (np.array([r["re_" + k] + 1j * r["im_" + k] for r in R]) for k in ("rho", "resonance", "leading"))
    rows = []
    for name, lo in (("all", w[0]), ("upper half", w[len(w) // 2])):
        i = w >= lo
        d = (z - f)[w >= 8].mean()
        for what, y in (("rho", z), ("rho less the constant", z - d), ("the resonance's whole part", f)):
            c, c0 = np.polyfit(np.sqrt(w[i]), abs(y[i]), 1)
            r, p = np.polyfit(w[i], np.unwrap(np.angle(y))[i], 1)
            rows.append([what, name, f"{c:.4f}", f"{c0:.4f}", f"{r:.5f}", f"{p:.4f}"])

        def miss(r):
            M = np.column_stack([f[i] * np.exp(1j * r * w[i]), np.ones(i.sum())])
            s = np.linalg.lstsq(M, z[i], rcond=None)[0]
            return np.abs(M @ s - z[i]).std() + np.abs(M @ s - z[i]).mean(), s

        r = minimize_scalar(lambda r: miss(r)[0], bounds=(-0.02, 0.02), method="bounded", options={"xatol": 1e-8}).x
        s = miss(r)[1]
        rows.append(["c times the whole part, and a constant", name, f"{abs(s[0]) * 27 / 16 * np.sqrt(np.pi / 3):.4f}"])
        rows[-1] += [f"{s[1]:.4f}", f"{np.log(4 / 3) + r:.5f}", f"{np.pi / 4 + np.angle(s[0]):.4f}"]
    rows.append(
        ["the formula", "", f"{27 / 16 * np.sqrt(np.pi / 3):.4f}", "", f"{np.log(4 / 3):.5f}", f"{np.pi / 4:.4f}"]
    )
    with open(TABLE.replace(".csv", "_fits.csv"), "w", newline="") as o:
        csv.writer(o, lineterminator="\n").writerows(["fitted range c c0 turn phase".split()] + rows)
    for r in rows:
        print(*r, sep="  ")


def small():
    """ln of the tail's own factor in the whole equations, from data/ladder_law_fixed_unmixed.csv, less the linear
    equations' own value at the same powers, against alpha^2 rho; and the same with e^S for the linear equations"""
    P = {float(r["omega"]): complex(float(r["re_rho"]), float(r["im_rho"])) for r in csv.DictReader(open(TABLE))}
    rows, seen, turn_free = [], {}, lambda x: x.real + 1j * ((x.imag + np.pi) % (2 * np.pi) - np.pi)
    for r in csv.DictReader(open(f"{HERE}/data/ladder_law_fixed_unmixed.csv")):
        w, J, a, k = float(r["omega"]), int(r["J"]), float(r["a"]), float(r["k"])
        if w not in P or k < 0.499:
            continue
        if (w, J) not in seen:
            z = law.brentq(lambda k: law.power(k) - 1e-6 / 2, 1e-4, 0.99999999999)
            seen[w, J] = turn_free(np.log(1e-3 * w * complex(tail.linear_g(w, a, J))) - tail.late(z, w, a, J))
        x, c = complex(float(r["ln_unmixed"]), 2 * np.pi * float(r["turns_unmixed"])), (1 - k) / (1 + k)
        y, z = x - seen[w, J], x - float(r["S"])
        v = [y.real / c, y.imag / c, abs(y / c / P[w] - 1), abs(z / c / P[w] - 1)]
        rows.append([w, J, r["S"], f"{k:.2f}", f"{c:.4f}", *(f"{q:.4f}" for q in v)])
        print(*rows[-1])
    with open(f"{HERE}/data/ladder_law_small_alpha.csv", "w", newline="") as f:
        head = "omega J S k alpha2 re_ln_factor_over_alpha2 im_ln_factor_over_alpha2 miss miss_with_eS".split()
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
    rest = np.array([rho(w)[0] - resonance(w)[0] for w in (8.0, 11.0, 14.0, 17.0, 20.0)])
    print("     rho less the resonance at omega 8, 11, 14, 17, 20:", " ".join(f"{x:.3f}" for x in rest))
    ok("its distance from its mean", abs(rest - rest.mean()).max(), 0.15)
    print("PASS" if not bad else f"{bad} FAILED")
    return bad > 0


if __name__ == "__main__":
    v = [x for x in sys.argv[1:] if not x.startswith("--")]
    if v[:1] == ["table"]:
        table([float(x) for x in v[1:]] or range(2, 29, 2))
    elif v[:1] == ["fits"]:
        fits()
    elif v[:1] == ["small"]:
        small()
    elif v[:1] == ["check"]:
        sys.exit(check())
    else:
        sys.exit(__doc__)
