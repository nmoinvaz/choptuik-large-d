#!/usr/bin/env python3
"""The second form of the law of the echoing solutions at D = infinity: the zigzag at s = -s0 against the tail
s -> infinity (notes/LADDER_LAW.md).  S = omega^2 s, C = L/(2 pi) with L the length of a period, L2 = <F^2>/2, k the
shape number.

    E(k)  = int_{-S0}^{S} C^2/(4 S^2) dS + Cinf^2/(4 S)  as S -> infinity, the path passing above 0
            (Im E = -pi L2/omega^2)
    phase = L2 - 1/2 + (arg Gamma(1 + i omega) + omega ln(2 artanh k/omega^2))/pi  =  2 n + p(l)
    size  = omega^2 Re E + pi omega/2  =  q(l),   l = ln(2 omega/artanh k)
p and q are polynomials in l; everything else has no free number.

    states DIR ...                data/ladder_law_states.csv and data/ladder_law_shapes.csv (the center's harmonics)
        from the states DIR/nN.txt of ladder_climb.py
    table                         phase - 2 n, size and l of each state
    forms [--first=1] [--last=9] [--to=60] [--write]
        three forms with six free constants each, and two rivals, fitted to solutions first..last;
        data/ladder_law_forms_forecast.csv without --last, else every n up to --to in a file of its own:
        data/ladder_law_forms_forecast_2_9.csv, data/ladder_law_forms_forecast_2_14.csv,
        data/ladder_law_forms_forecast_2_20.csv
    score [2_9|2_14|2_20]         the committed forecasts against data/ladder_law_rungs.csv, with the last steps in M
        and J; a row counts when both are below a tenth of the difference between the two smallest misses:
        data/ladder_law_scores_2_9.csv, data/ladder_law_scores_2_14.csv, data/ladder_law_scores_2_20.csv
    amplitude [--first=2] [--last=9] [--to=25] [--write]
        the zigzag form with one amplitude for both zigzags, four constants: data/ladder_law_amplitude_2_9.csv,
        data/ladder_law_amplitude_2_16.csv
    next [--first=15] [--last=30] [--to=100] [--write]
        both forms with a remainder in powers of ln omega, fitted to the later solutions only, against quadratics and
        cubics fitted to the same: data/ladder_law_next_forecast_15_30.csv; with --last above 30 also the remainder in
        powers of ln k: data/ladder_law_next_forecast_15_50.csv; with --linear a remainder in 1, ln omega, omega at 75
        and 100 alone: data/ladder_law_next_forecast_15_50_linear.csv
    marks [--of=15_50]            the forecasts from 2 to 20 at 30, 40 and 50 against the marks fixed before 21 was
        solved (half the distance between the zigzag and the tail form): data/ladder_law_marks.csv; with --of the
        later forecast at 75 and 100: data/ladder_law_marks_15_30.csv, data/ladder_law_marks_15_50.csv
    verdict                       the deciding rows of both marks at 30, 40, 50, 75 and 100 beside the plain quadratics
        fitted to the same solutions, each forecast minus solved: data/ladder_law_verdict.csv
    remainders [--first=2] [--last=9] [--to=60] [--write]
        the forecasts of the zigzag and the tail form with each way to write the remainder, and the misses of the
        committed ones: data/ladder_law_remainders_2_20.csv
    bases [--first=2] [--last=9]  each form with each way to write its remainder, and with a condition made wrong on
        purpose: omega minus solved, to data/ladder_law_bases.csv
    scalings                      simple scalings y = c0 + c1 n fitted to solutions 3 and up: the largest miss in steps
    held DIR W J A1,A2,... --exe=FILE [--m=9]
        g of held solves at omega = W against the tail's jump in leading order (no free number), rows of
        data/ladder_law_held.csv
    across STATE J A1:A2:STEP --exe=FILE [--m=17] [--scale=0.75 | --size=40]
        g over the tail's part at the state's omega with other A: rows of data/ladder_law_two_parts.csv
    fixed FILE W J M SIZE k1,k2,... --exe=FILE
        the same at omega = W and fixed shapes, with the scale that gives ln|g| = SIZE at small A: rows of FILE
    offlist [FILES]
        ln K of the source at -S0 from rows of `fixed` with k <= 0.05, ln|g/tail| less the size condition, and the
        rule written before the runs: data/ladder_law_off_list.csv
    settle STATE L1,L2,... J1,J2,... --exe=FILE --m=M [--path=J,M] [--threads=1] [--dd]
        ln K of the source at -S0 at the omega of a solved state and at l = L, with J1, J2, ... powers: A is held and
        moved from the solution's in steps of 2%, with --path in a smaller solve: rows of data/ladder_law_settle.csv;
        --dd solves in double-doubles on the way, --final=FILE is a solver for the last solve, in octo-double
    reread FILES                  data/ladder_law_settle.csv again from the kept solves (settle --keep=DIR)
    parts FILES                   the tail's own factor and K next to solutions, from kept solves on both sides of
        them: data/ladder_law_parts.csv and data/ladder_law_parts_at_solutions.csv
    digits STATES --exe=FILE      the decimal digits that a held solve loses: data/ladder_law_held_digits.csv
    settled [--plant=constant|inverse|power]
        the rule written before those runs, on three readings of ln K; --plant tries it on a known law
    weight                        a mixture of both partners with a free weight: data/ladder_law_weight.csv
    partner                       how far g over the tail's part turns from one omega to the next at a held shape,
        against the zigzag's part at S1: data/ladder_law_partner.csv
    check [--mutate=gamma|path|action|partner|power|turn|sign]
        the tail's jump against the late terms of its series and against the linear equations, Im E against the power,
        the interpolations, and the two measurements of `across` and `partner`; exit 1 when one fails, and each
        mutation must fail
"""

import csv
import functools
import glob
import os
import sys

import numpy as np
from mpmath import mp
from scipy.integrate import cumulative_simpson
from scipy.optimize import fsolve

import ladder_law as law

HERE = os.path.dirname(os.path.abspath(__file__))
STATES = f"{HERE}/data/ladder_law_states.csv"
FORMS = f"{HERE}/data/ladder_law_forms_forecast.csv"
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv if a.startswith("--"))
CACHE = {}


def tail(k):
    """E(k), S0 in the unit omega = 1"""
    if k in CACHE:
        return CACHE[k]
    a, B = law.shape(k)
    s0 = mp.atanh(B / a) / (2 * B)
    c2 = lambda s: (law.period(B * mp.coth(2 * B * (s + s0)), B) / (2 * mp.pi)) ** 2 / (4 * s * s)
    r, X = s0 / 2, 30 / B
    e = (
        mp.quad(c2, [-s0, -0.99 * s0, -0.8 * s0, -r])
        + mp.quad(lambda t: c2(r * mp.expj(t)) * 1j * r * mp.expj(t), [mp.pi, mp.pi / 2, 0])
        + mp.quad(c2, [r, 1.5 * s0, 5 * s0, 20 * s0, 1 / B, 5 / B, X])
        + 1 / (8 * B * X)
    )
    CACHE[k] = complex(e), float(s0)
    return CACHE[k]


LK = (np.log(0.02), np.log(0.3))
CHEB = {}


def smooth(name, f):
    """f(k) by Chebyshev interpolation in ln k on 0.02 < k < 0.3 (error below 1e-9, see check), for the root searches"""
    if name not in CHEB:
        CHEB[name] = np.polynomial.Chebyshev.interpolate(
            np.vectorize(lambda y: float(f(float(np.exp(y))))), 28, domain=LK
        )
    return lambda k: float(CHEB[name](np.log(k)))


reE = smooth("reE", lambda k: tail(k)[0].real)
power = smooth("power", law.power)
reP, imP, lnr, ths = (
    smooth(q, lambda k, i=i: (law.action(k)[0].real, law.action(k)[0].imag, law.action(k)[1], law.action(k)[2])[i])
    for i, q in enumerate(("reP", "imP", "lnr", "ths"))
)


def zigzag(k, w):
    k, w = float(k), float(w)
    return np.array([w * w * reP(k) - w * ths(k), w * w * imP(k) - w * lnr(k)])


def ell(k, w):
    return np.log(2 * w / np.arctanh(k))


def conditions(k, w):
    k, w = float(k), float(w)
    g = float(mp.im(mp.loggamma(1 + 1j * mp.mpf(w))))
    return np.array(
        [w * w * power(k) - 0.5 + (g + w * np.log(2 * np.arctanh(k) / w**2)) / np.pi, w * w * reE(k) + np.pi * w / 2]
    )


@functools.lru_cache(64)
def action(k):
    """B, S0, and the integral of (C^2 - C_inf^2)/(4 S) d ln S from S to infinity on a grid of ln S"""
    b, B = map(float, law.shape(k))
    S0, y = float(np.arctanh(B / b) / (2 * B)), np.linspace(np.log(1e-5), np.log(60 / B), 20001)
    f = (law.closed(np.exp(y) + S0, B) - 1 / (2 * B)) / (4 * np.exp(y))
    c = cumulative_simpson(f, x=y, initial=0)
    return B, S0, y, c[-1] - c


def jump(k, w, S):
    """ln of the tail's jump at S > 0, taken from phi to Y = kappa t, with the solver's angle -omega ln|t|"""
    B, S0, y, act = action(float(k))
    T = w * w / (8 * B * S)
    turn = -1j if OPT.get("mutate") == "turn" else 1j
    size = np.log(w / np.sqrt(2 * np.pi)) - complex(mp.loggamma(1 + 1j * mp.mpf(w))) + 1j * w * np.log(2)
    return size - w * w * np.interp(np.log(S), y, act) - T + (0.5 + turn * w) * np.log(T) - 2 * B * S0


def turns_over_tail(k, w, partner=False):
    """turns of the source at -S0, or of the zigzag at S1, over the tail's part of g: the two conditions are written for
    the angle +omega ln|t|, and the solver's g has the other one (`jump`)"""
    c = conditions(k, w)[0] / 2 - (zigzag(k, w)[1] / 2 / np.pi if partner else 0)
    return -c if OPT.get("mutate") == "sign" else c


def late(k, w, a, J, N=6000, at=False, top=np.inf):
    """ln of the tail's part of g, the first harmonic of Y at the power v^(J + 1), with no free number: the integral of
    its jump over u > 0, up to S = top.  The jump is step 3 of LADDER_LAW.md taken from phi to Y = kappa t, which is one
    more power of x = omega^2/(8 B S) there, and continued by the action.  At small A the exact series gives this
    times e^S.  `at`: also the S where the integral has its peak.  J may be a list."""
    B = action(float(k))[0]
    x = np.linspace(-14, 9, N)
    S = w * w * a * np.exp(x) / 2
    q = jump(k, w, S) - np.log1p(np.exp(x))
    if OPT.get("mutate") == "power":
        q = q - 2 * np.log(w / (8 * B * S))
    q = np.where((2 * B * S > 0.45 * w) | (S > top), -1e9, q)
    out, peak = [], []
    for j in np.atleast_1d(J):
        p = q + (j + 1) * np.log1p(np.exp(-x))
        m = p.real.max()
        out.append(np.log(np.trapezoid(np.exp(p - m), x)) + m)
        peak.append(S[p.real.argmax()])
    if np.ndim(J) == 0:
        out, peak = out[0], peak[0]
    return (np.array(out), np.array(peak)) if at else out


THETA = 2 * np.pi * np.arange(256) / 256


@functools.lru_cache(None)
def rapidity(k):
    """a and B at S = 0, and the rapidity at the angles THETA there, for a period 2 pi and omega = 1"""
    from scipy.integrate import solve_ivp

    b, B = map(float, law.shape(k))
    f = lambda t, y: [y[1], -B * np.sinh(2 * y[0])]
    return b, B, solve_ivp(f, [0, 2 * np.pi], [0, np.sqrt(b - B)], rtol=1e-12, atol=1e-13, t_eval=THETA).y[0]


def swing(k, w, S):
    """The part of a disturbance's exponent that changes over a period, omega C/(2S) times the integral of c - C over
    the angle, for the closed form of step 1: there tanh(phi) falls like exp(-2 B S) at each angle, and c follows"""
    b, B, p = rapidity(k)
    S0, th, fall = np.arctanh(B / b) / (2 * B), np.tanh(p), np.exp(-2 * B * S)
    F = lambda b, p: np.sqrt(np.maximum(b - B * np.cosh(2 * p), 0))
    end = F(B / np.tanh(2 * B * (S + S0)), np.arctanh(fall * th))
    ok = end > 1e-3 * end.max()
    c = np.interp(THETA, THETA[ok], (fall * (1 - th**2) / (1 - (fall * th) ** 2) * F(b, p))[ok] / end[ok])
    m = np.fft.fftfreq(len(c), 1 / len(c))
    f = np.where(m == 0, 0, np.fft.fft(c) / np.where(m == 0, 1, 1j * m))
    return w * c.mean() / (2 * S) * np.fft.ifft(f).real


def unmixed(row, k, w, S):
    """the first harmonic of a power's row of harmonics 1, 3, ... after its exponent's swing is divided out"""
    y = 2 * (np.exp(1j * np.outer(THETA, 2 * np.arange(len(row)) + 1)) @ row).real
    P = swing(k, w, S) * {"swing": -1, "noswing": 0}.get(OPT.get("mutate"), 1)
    return (np.exp(-P - 1j * THETA) * y).mean()


def linear_g(w, a, J):
    """g for A = 1 in the linear equations, from their own recursion in powers of v"""
    Y, Z = [1 + 0j], []
    for k in range(J + 1):
        Z.append((1 + 2 * k + 1j * w) * Y[k] - (2 * (k - 1) * Y[k - 1] if k else 0))
        b = (2 + 2 * k + 1j * w) * Z[k] - (2 * (k - 1) * Z[k - 1] if k else 0)
        Y.append((a * b / 2 + 2 * k * Y[k] - ((k - 1) * Y[k - 1] if k else 0)) / (k + 1))
    return Y[-1]


def held(out, w, J, As):
    import ladder_climb as lc
    import subprocess

    if not lc.EXE:
        raise SystemExit("give the solver as --exe=FILE; ladder_n.py says how to build it")
    M = int(OPT.get("m", 9))
    K = (M + 1) // 2
    a = float(np.exp((8 - np.pi * w / 2 - lc.math.lgamma(J + 1)) / J) / 2)
    rows = []
    Y, Z = np.zeros((J + 1, K), complex), np.zeros((J + 1, K), complex)
    Y[0, 0] = As[0]
    for A in As:
        q = A / abs(Y[0, 0])
        Y, Z = Y * q, Z * q
        lc.write(f"{out}/held.in", M, J, a, w, Y, Z)
        t = subprocess.run(
            ["nice", "-n", "10", lc.EXE, f"{out}/held.in", f"{out}/held.out", "0", "1", "1", "40", "1e-20"],
            capture_output=True,
            text=True,
        )
        if t.returncode:
            raise SystemExit(t.stdout[-400:])
        Y, Z = lc.read(f"{out}/held.out")[4:]
        g = [complex(*map(float, x.split()[1:])) for x in t.stdout.splitlines() if x.startswith("g ")][-1]
        L = float((np.abs(Y[0]) ** 2).sum() / 2)
        k = law.brentq(lambda k: law.power(k) - L / w**2, 1e-4, 0.99999999)
        r = np.log(g) - late(k, w, a, J)
        d = r
        rows.append(
            [
                w,
                J,
                M,
                A,
                f"{L:.4f}",
                f"{k:.4f}",
                f"{np.log(abs(g)):.3f}",
                f"{np.angle(g):.3f}",
                f"{d.real:.3f}",
                f"{(d.imag + np.pi) % (2 * np.pi) - np.pi:.3f}",
            ]
        )
        print(*rows[-1], sep="  ", flush=True)
    p = f"{HERE}/data/ladder_law_held.csv"
    old = [r for r in csv.reader(open(p))][1:] if os.path.exists(p) else []
    old = [r for r in old if (float(r[0]), int(r[1])) != (w, J)]
    with open(p, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(
            [
                [
                    "omega",
                    "J",
                    "M",
                    "A",
                    "half_mean_F2",
                    "k",
                    "ln_abs_g",
                    "arg_g",
                    "ln_abs_g_minus_formula",
                    "arg_g_minus_formula",
                ]
            ]
            + old
            + rows
        )


def across(start, J, As):
    """The amplitude g of the jump at the frequency of a solved state while A is held at other values, over the tail's
    part (`late`). Below the solution's A the tail part should lead and the ratio stay; above it the zigzag at -S0
    leads, and the ratio's logarithm should follow omega^2 E(k) + pi omega/2 in size and pi times the phase
    condition in phase."""
    import subprocess

    import ladder_climb as lc

    m0, j0, a0, w, Y, Z = lc.read(start)
    M = int(OPT.get("m", 17))
    a = a0 * float(OPT.get("scale", 0.75))
    if "size" in OPT:  # the scale that gives ln|g| about this size where the tail leads
        k = law.brentq(lambda k: law.power(k) - (np.abs(Y[0]) ** 2).sum() / 2 / w**2, 1e-3, 0.99999)
        a = law.brentq(lambda x: late(k, w, np.exp(x), J).real - float(OPT["size"]), -9, 0, xtol=1e-3)
        a = float(np.exp(a))
    Y, Z = (lc.fit(lc.revar(F, a0, a, J), M, J) for F in (Y, Z))
    path = f"{HERE}/data/ladder_law_two_parts.csv"
    rows = {}
    if os.path.exists(path):
        rows = {(r["omega"], r["J"], r["M"], r["A"]): list(r.values()) for r in csv.DictReader(open(path))}
    tmp = OPT.get("tmp", ".")
    for A in As:
        q = A / abs(Y[0, 0])
        lc.write(f"{tmp}/across.in", M, J, a, w, Y * q, Z * q)
        t = subprocess.run(
            [
                "nice",
                "-n",
                "10",
                lc.EXE,
                f"{tmp}/across.in",
                f"{tmp}/across.out",
                "0",
                "1",
                OPT.get("threads", "2"),
                "20",
                "1e-14",
            ],
            capture_output=True,
            text=True,
        )
        if t.returncode:
            print(f"A {A:.3f}: {t.stdout.split(chr(10))[-2]}")
            break
        Y, Z = lc.read(f"{tmp}/across.out")[4:]
        g = [complex(*map(float, x.split()[1:])) for x in t.stdout.splitlines() if x.startswith("g ")][-1]
        L = float((np.abs(Y[0]) ** 2).sum() / 2)
        k = law.brentq(lambda k: law.power(k) - L / w**2, 1e-3, 0.99999)
        d, c = np.log(g) - late(k, w, a, J), conditions(k, w)
        r = [f"{w:.6f}", str(J), str(M), f"{A:.3f}", f"{k:.6f}", f"{np.log(abs(g)):.3f}", f"{d.real:.4f}"]
        r += [f"{d.imag / 2 / np.pi % 1:.5f}", f"{c[1]:.4f}", f"{c[0] / 2:.5f}"]
        rows[tuple(r[:4])] = r
        print(*r, sep="  ", flush=True)
    head = "omega J M A k ln_abs_g ln_abs_g_over_tail turns_of_g_over_tail size_condition half_phase_condition".split()
    with open(path, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(
            [head] + sorted(rows.values(), key=lambda r: [float(x) for x in r])
        )


def fixed(path, w, J, M, size, ks):
    """g at fixed shape numbers k and one omega, over the tail's part.  The ratio tends to its value at S = 0 like 1/J.
    The scale a is set so that ln|g| is about `size` in the linear regime."""
    import subprocess
    import tempfile

    import ladder_climb as lc

    K, out = (M + 1) // 2, tempfile.mkdtemp()
    k1 = law.brentq(lambda k: law.power(k) - 0.05**2 / 2 / w**2, 1e-4, 0.99999999)
    a = law.brentq(lambda x: late(k1, w, np.exp(x), J).real - size, -9, 0, xtol=1e-3)
    a = float(np.exp(a))
    Y, Z = np.zeros((J + 1, K), complex), np.zeros((J + 1, K), complex)
    Y[0, 0] = 0.05

    def at(A, Y, Z):
        q = A / abs(Y[0, 0])
        lc.write(f"{out}/in", M, J, a, w, Y * q, Z * q)
        t = subprocess.run(
            ["nice", "-n", "10", lc.EXE, f"{out}/in", f"{out}/out", "0", "1", OPT.get("threads", "1"), "30", "1e-14"],
            capture_output=True,
            text=True,
            env={**os.environ, "LADDER_NUM": "dd" if "dd" in OPT else "od"},
        )
        if t.returncode:
            raise SystemExit(t.stdout[-300:])
        g = [complex(*map(float, x.split()[1:])) for x in t.stdout.splitlines() if x.startswith("g ")][-1]
        return *lc.read(f"{out}/out")[4:], g

    def shape(Y):
        L = float((np.abs(Y[0]) ** 2).sum() / 2)
        return L / abs(Y[0, 0]) ** 2, law.brentq(lambda k: law.power(k) - L / w**2, 1e-4, 0.99999999)

    Y, Z, g = at(0.05, Y, Z)
    A, turns = 0.05, 0
    new = not os.path.exists(path)
    with open(path, "a") as f:
        if new:
            f.write(
                "omega,J,M,a,S,k,A,ln_abs_g,ln_ratio,turns_of_ratio,ln_zigzag_over_tail,turns_of_zigzag_over_tail,"
                "ln_unmixed,turns_unmixed\n"
            )
        for k in ks:
            L = law.power(k) * w * w
            to = np.sqrt(L / shape(Y)[0])
            for B in np.linspace(A, to, max(2, int(np.ceil((to - A) * 6 / w)) + 1))[1:]:
                Y, Z, g = at(B, Y, Z)
            A = np.sqrt(L / shape(Y)[0])
            Y, Z, g = at(A, Y, Z)
            q = shape(Y)[1]
            d = np.log(g) - late(q, w, a, J)
            t = d.imag / 2 / np.pi
            turns = t + round(turns - t)
            z, c = zigzag(q, w), conditions(q, w)
            S = late(q, w, a, J, at=True)[1]
            f.write(f"{w},{J},{M},{a:.6f},{S:.5f},{q:.5f},{A:.5f},{np.log(abs(g)):.2f},{d.real:.5f},{turns:.5f},")
            u = np.log(unmixed(np.array([g]), q, w, S)) - late(q, w, a, J)
            f.write(f"{z[0] + c[1]:.4f},{turns_over_tail(q, w, True):.4f},{u.real:.5f},")
            f.write(f"{t + (u.imag / 2 / np.pi - t + 0.5) % 1 - 0.5 + turns - t:.5f}\n")
            f.flush()


SETTLE = OPT.get("table", f"{HERE}/data/ladder_law_settle.csv")


def reading(Y, a, w):
    """rows of data/ladder_law_settle.csv from the powers 0 to J + 1 of a held solve"""
    J, M = len(Y) - 2, 2 * Y.shape[1] - 1
    k = law.brentq(lambda k: law.power(k) - (np.abs(Y[0]) ** 2).sum() / 2 / w**2, 1e-4, 0.99999)
    c = conditions(k, w)
    js = np.array([j for j in range(J, J - 200, -5) if j > 0 and abs(Y[j + 1, 0]) > np.exp(20)])
    t, S = late(k, w, a, js, at=True, top=3 * action(k)[1])
    d = np.log(Y[js + 1, 0]) - t
    u = np.array([np.log(unmixed(Y[j + 1], k, w, s)) for j, s in zip(js, S)]) - t
    new = not os.path.exists(SETTLE)
    turn = lambda x: f"{(x.imag / 2 / np.pi - turns_over_tail(k, w)) % 1:.4f}"
    with open(SETTLE, "a", newline="") as f:
        o = csv.writer(f, lineterminator="\n")
        if new:
            head = "omega l J M a power S_over_S0 ln_abs_g size_condition ln_K turns_of_K unmixed turns_unmixed"
            o.writerow(head.split())
        for j, x, z, s in zip(js, d, u, S):
            row = [f"{w:.6f}", f"{ell(k, w):.5f}", J, M, f"{a:.6f}", j, f"{s / action(k)[1]:.4f}"]
            row += [f"{np.log(abs(Y[j + 1, 0])):.3f}", f"{c[1]:.4f}", f"{x.real - c[1]:.4f}", turn(x)]
            o.writerow(row + [f"{z.real - c[1]:.4f}", turn(z)])
            if j in (js[0], js[-1]):
                print(*row, flush=True)


def settle(state, targets, Js):
    """ln K = ln|g/tail| less the size condition, where the source leads.  The map for J powers is a = 0.8 of the
    largest that keeps the zigzag outside the unit disc, or less, so that ln|g| stays near 75, for the words of the
    solver.  The powers below J read the same solution at larger S, as long as they are above e^20."""
    if len(targets) > 1:
        for target in targets:
            state = settle(state, [target], Js)
        return state
    import subprocess
    import tempfile

    import ladder_climb as lc

    a, w, Y, Z = lc.read(state)[2:] if isinstance(state, str) else state
    M, tmp, target = int(OPT["m"]), tempfile.mkdtemp(), targets[0]
    k1 = float(np.tanh(2 * w * np.exp(-target)))
    B, S0 = action(k1)[:2]
    top, size = 0.8 * 4 * S0 / w**2, max(conditions(k1, w)[1] + 4, 0)

    def scale(J):
        f = lambda x: late(k1, w, np.exp(x), J, top=3 * S0).real + size - 75
        return top if f(np.log(top)) < 0 else float(np.exp(law.brentq(f, -10, np.log(top), xtol=1e-3)))

    def at(A, Y, Z, J, a, M, exe=None):
        q = A / abs(Y[0, 0])
        lc.write(f"{tmp}/in", M, J, a, w, Y * q, Z * q)
        run = [
            "nice",
            "-n",
            "10",
            exe or lc.EXE,
            f"{tmp}/in",
            f"{tmp}/out",
            "0",
            "1",
            OPT.get("threads", "1"),
            "30",
            "1e-14" if exe else OPT.get("tol", "1e-14"),
        ]
        env = {**os.environ, "LADDER_NUM": "dd" if "dd" in OPT and not exe else "od"}
        t = subprocess.run(run, capture_output=True, text=True, env=env)
        if t.returncode:
            print(t.stdout[-1500:], flush=True)
            return None
        g = [complex(*map(float, x.split()[1:])) for x in t.stdout.splitlines() if x.startswith("g ")][-1]
        return *lc.read(f"{tmp}/out")[4:], g

    def ratio(Y):
        return float((np.abs(Y[0]) ** 2).sum() / 2) / abs(Y[0, 0]) ** 2

    j, m = (int(x) for x in OPT.get("path", f"{Js[0]},{M}").split(","))  # powers and harmonics on the way to l
    new, step = scale(j), 1.02
    Y, Z = (lc.fit(lc.revar(F, a, new, j), m, j) for F in (Y, Z))
    if (o := at(abs(Y[0, 0]), Y, Z, j, new, m)) is None:
        sys.exit("the first held solve failed")
    Y, Z, _ = o
    a = new
    while abs(d := np.log(np.sqrt(law.power(k1) * w * w / ratio(Y)) / abs(Y[0, 0]))) > 1e-7:
        A = abs(Y[0, 0]) * float(np.exp(np.clip(d, -np.log(step), np.log(step))))
        if (o := at(A, Y, Z, j, a, m)) is None:
            step = np.sqrt(step)
            if step < 1.002:
                sys.exit(f"stopped at A {abs(Y[0, 0]):.4f}")
            continue
        Y, Z, g = o
        print(f"  A {abs(Y[0, 0]):.5f}  ln|g| {np.log(abs(g)):.2f}", flush=True)
    for J in Js:
        new = scale(J)
        Y, Z = (lc.fit(lc.revar(F, a, new, J), M, J) for F in (Y, Z))
        if "final" in OPT and (o := at(abs(Y[0, 0]), Y, Z, J, new, M)):  # a start that the fixed point can hold
            Y, Z, _ = o
        if (o := at(abs(Y[0, 0]), Y, Z, J, new, M, OPT.get("final"))) is None:
            sys.exit(f"the held solve with {J} powers failed")
        Y, Z, g = o
        a = new
        rows = np.vstack([Y, np.r_[g, np.zeros(Y.shape[1] - 1)]])
        if "keep" in OPT:
            name = f"{OPT['keep']}/held_w{w:.2f}_l{target}_J{J}_M{M}"
            np.savez_compressed(name, Y=rows, a=a, w=w)
            os.replace(f"{tmp}/out", name + ".txt")
        reading(rows, a, w)
    return a, w, Y, Z


def digits(states):
    """What an error of 1e-30 in every equation does to a held solve, from one Newton step with and without it, over
    the size of g: the decimal digits that a build must carry for ln g to be right at all.  g is printed by its size
    to two digits only."""
    import re
    import subprocess

    import ladder_climb as lc

    path = f"{HERE}/data/ladder_law_held_digits.csv"
    head = "omega l M J error step_without step_with_error size_of_g digits_lost".split()
    rows = [list(r.values()) for r in csv.DictReader(open(path))] if os.path.exists(path) else []
    for f in states:
        M, J, a, w, Y, Z = lc.read(f)
        k = law.brentq(lambda k: law.power(k) - (np.abs(Y[0]) ** 2).sum() / 2 / w**2, 1e-4, 0.99999)
        big, size = [], 0
        for e in ("0", "1e-30"):
            run = ["nice", "-n", "10", lc.EXE, f, "/dev/null", "0", "1", OPT.get("threads", "1"), "1", "1e-20"]
            t = subprocess.run(run, capture_output=True, text=True, env={**os.environ, "LADDER_NOISE": e}).stdout
            big.append(float(re.search(r"step (\S+)", t)[1]))
            size = abs([complex(*map(float, x.split()[1:])) for x in t.splitlines() if x.startswith("g ")][-1])
        row = [f"{w:.6f}", f"{ell(k, w):.4f}", str(M), str(J), "1e-30", f"{big[0]:.1e}", f"{big[1]:.1e}", f"{size:.1e}"]
        rows = [r for r in rows if r[:4] != row[:4]] + [row + [f"{np.log10(big[1] / size) + 30:.1f}"]]
        print(*rows[-1], flush=True)
        with open(path, "w", newline="") as o:
            csv.writer(o, lineterminator="\n").writerows([head] + sorted(rows, key=lambda r: [float(x) for x in r[:4]]))


def parts(paths):
    """The two parts of g apart, from held solves just below and just above a solution's l at its omega.  Below it the
    ratio g/tail is the tail's own factor.  Its line in alpha^2 through the nearest two or three gives the
    factor at the solution, and there g = 0 gives the source: K = -factor / exp(size + i pi phase condition).  Above it
    K is read from g/tail less that line, and its own line in l must meet the first value.  The columns `apart` are the
    same with K, held fixed, also taken out of the shapes below the solution, repeated until K stands: at small omega
    the source is not yet small there.  The mean over the powers removes what is left of the swing (`unmixed`)."""
    turn, D, G = lambda x: (x + 0.5) % 1 - 0.5, states(), {}
    for f in paths:
        z = np.load(f)
        Y, a, w = z["Y"], float(z["a"]), float(z["w"])
        J, n = len(Y) - 2, min(D, key=lambda n: abs(D[n]["w"] - w))
        if abs(D[n]["w"] - w) > 1e-6:
            continue
        k = law.brentq(lambda k: law.power(k) - (np.abs(Y[0]) ** 2).sum() / 2 / w**2, 1e-4, 0.99999)
        js = np.array([j for j in range(J, J - 150, -5) if abs(Y[j + 1, 0]) > np.exp(20)])
        t, S = late(k, w, a, js, at=True, top=3 * action(k)[1])
        u = np.exp(np.array([np.log(unmixed(Y[j + 1], k, w, x)) for j, x in zip(js, S)]) - t)
        G.setdefault(n, []).append(
            (
                (1 - k) / (1 + k),
                ell(k, w),
                (turns_over_tail(k, w), conditions(k, w)[1]),
                u,
                S / action(k)[1],
                J,
                2 * Y.shape[1] - 1,
            )
        )
    head = "solution omega l alpha2 J M part ln_size turns spread_ln spread_turns S_over_S0_from to".split()
    out = [head]
    head = (
        "solution omega l alpha2 ln_factor turns_of_factor size_condition ln_K turns_of_K ln_K_above turns_of_K_above "
        "ln_factor_apart turns_of_factor_apart ln_K_apart turns_of_K_apart "
        "turns_of_factor_if_K_is_minus_i"
    )
    sums = [head.split()]

    def mean(x):
        turns = np.unwrap(x.imag) / 2 / np.pi
        return x.real.mean(), turns.mean(), x.real.std(), turns.std()

    for n, L in sorted(G.items()):
        d = D[n]
        l0, a0 = ell(d["k"], d["w"]), (1 - d["k"]) / (1 + d["k"])
        c0 = turns_over_tail(d["k"], d["w"]), conditions(d["k"], d["w"])[1]
        low = sorted(x for x in L if x[1] < l0)[-3:]
        turned = lambda c: np.exp(c[1] + 2j * np.pi * c[0])

        def through(K):
            T = [mean(np.log(x[3] - K * turned(x[2]))) for x in low]
            t = [
                np.polyfit([x[0] for x in low], v, 1)
                for v in ([q[0] for q in T], np.unwrap([q[1] for q in T], period=1))
            ]
            return t, [np.polyval(c, a0) for c in t]

        line = through(0)[0] if len(low) > 1 else None
        for x in sorted(L, key=lambda x: x[1]):
            y, part = np.log(x[3]), "tail"
            if x[1] > l0:
                if line is None:
                    continue
                tau = np.exp(np.polyval(line[0], x[0]) + 2j * np.pi * np.polyval(line[1], x[0]))
                y, part = np.log(x[3] - tau) - x[2][1] - 2j * np.pi * x[2][0], "source"
            m = mean(y)
            out.append(
                [n, f"{d['w']:.6f}", f"{x[1]:.4f}", f"{x[0]:.4f}", x[5], x[6], part, f"{m[0]:.4f}", f"{turn(m[1]):.4f}"]
            )
            out[-1] += [f"{m[2]:.4f}", f"{m[3]:.4f}", f"{x[4][0]:.3f}", f"{x[4][-1]:.3f}"]
            print(*out[-1])
        if line is None:
            continue
        q = [np.polyval(c, a0) for c in line]
        row = [n, f"{d['w']:.6f}", f"{l0:.4f}", f"{a0:.4f}", f"{q[0]:.4f}", f"{turn(q[1]):.4f}", f"{c0[1]:.4f}"]
        row += [f"{q[0] - c0[1]:.4f}", f"{turn(0.5 + q[1] - c0[0]):.4f}"]
        up = [o for o in out[1:] if o[0] == n and o[6] == "source" and float(o[2]) < l0 + 0.5]
        if len(up) > 1:
            t = np.unwrap([float(o[8]) for o in up], period=1)
            row += [
                f"{np.polyval(np.polyfit([float(o[2]) for o in up], v, 1), l0):.4f}"
                for v in ([float(o[7]) for o in up], t)
            ]
        row += [""] * (len(sums[0]) - 5 - len(row))
        K = 0
        for _ in range(60):
            p = through(K)[1]
            K = -np.exp(p[0] + 2j * np.pi * p[1]) / turned(c0)
        off = abs(through(K)[1][0] - p[0]) < 1e-6
        row += (
            [f"{p[0]:.4f}", f"{turn(p[1]):.4f}", f"{np.log(abs(K)):.4f}", f"{np.angle(K) / 2 / np.pi:.4f}"]
            if off
            else [""] * 4
        )
        sums.append(row + [f"{turn(c0[0] - 0.75):.4f}"])
        print("   ", *sums[-1])
    for name, x in (("ladder_law_parts", out), ("ladder_law_parts_at_solutions", sums)):
        with open(f"{HERE}/data/{name}.csv", "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(x)


def settled():
    """the rule written before the runs, on three readings of ln K: means of `unmixed` over one period pi/omega of ln S
    about 0.5 S0 and 0.3 S0, the same of ln_K, and means of three powers at the places S of the rule's first version.
    --plant=constant, inverse or power puts a known law in the place of the measured values"""
    plant = {
        "constant": lambda w: 4,
        "inverse": lambda w: 6 - 20 / w,
        "power": lambda w: 2 * np.log(w),
    }.get(OPT.get("plant"))
    G = {}
    for r in csv.DictReader(open(SETTLE)):
        w, x = float(r["omega"]), np.log(float(r["S_over_S0"]))
        y = plant(w) + 0.1 * np.cos(2 * w * x) if plant else float(r["ln_K"])
        z = plant(w) if plant else float(r["unmixed"])
        G.setdefault((round(w), int(r["M"])), []).append((x, y, z))
    free, period, three = {}, {}, {}
    places = {8: (0.55, 0.495, 0.44), 10: (0.55, 0.5, 0.45), 12: (0.55, 0.505, 0.46), 0.3: (0.34, 0.305, 0.27)}
    for (w, M), v in sorted(G.items()):
        x, y, z = np.array(sorted(v)).T
        for at in (0.5, 0.3):
            i = np.digitize(x, np.log(at) + np.pi / w * np.linspace(-0.5, 0.5, 9))
            m = [y[i == q].mean() for q in range(1, 9) if (i == q).any()]
            if len(m) < 6 or (at == 0.3 and w > 8):
                continue
            period.setdefault(w, []).append(np.mean(m))
            u = [z[i == q].mean() for q in range(1, 9) if (i == q).any()]
            free.setdefault(w, []).append(np.mean(u))
            n = [y[abs(x - np.log(q)).argmin()] for q in places[w if at == 0.5 else at]]
            three.setdefault(w, []).append(np.mean(n))
            print(f"omega {w}  M {M}  about {at} S0, {len(m)} of 8 parts of the period: ", end="")
            print(f"unmixed {np.mean(u):.3f} from {min(u):.2f} to {max(u):.2f}, ", end="")
            print(f"ln K {np.mean(m):.3f} from {min(m):.2f} to {max(m):.2f}, three powers {np.mean(n):.3f}")
    for name, mean in (("unmixed", free), ("mean over a period", period), ("three powers", three)):
        if not all(w in mean for w in (8, 10, 12)) or len(mean[8]) < 3:
            sys.exit("not all runs are there")
        e, d1, d2 = np.ptp(mean[8]), mean[10][0] - mean[8][0], mean[12][0] - mean[10][0]
        print(f"{name}: error {e:.3f}, 8 to 10 {d1:+.3f}, 10 to 12 {d2:+.3f}, ratio {d2 / d1:.2f}: ", end="")
        if e > max(abs(d2) / 3, 0.07):
            print("undecided, the reading is too coarse")
        elif abs(d2) <= 0.2:
            print("settled")
        elif 0 < d2 / d1 <= 0.7:
            print("settles, but not yet at the solutions of the list")
        elif 0.7 < d2 / d1 <= 0.85:
            print("like a power of omega")
        else:
            print("does not settle")


def partner():
    """Which partner is it: how far g/tail turns between two omega at one shape, against how far the part of the zigzag
    at S1 over the tail's part turns.  From data/ladder_law_fixed_unmixed.csv, at the most powers.  Returns the turns
    and their distances from the zigzag's for k from 0.3 to 0.8."""
    G, rows = {}, []
    for r in csv.DictReader(open(f"{HERE}/data/ladder_law_fixed_unmixed.csv")):
        key, J = (round(float(r["k"]), 2), float(r["omega"])), int(r["J"])
        if key not in G or J > G[key][0]:
            G[key] = [J] + [
                float(r[q]) for q in ("turns_unmixed", "turns_of_zigzag_over_tail", "ln_unmixed", "ln_zigzag_over_tail")
            ]
    ws = sorted({w for _, w in G})
    for k in sorted({k for k, _ in G}, reverse=True):
        for a, b in zip(ws, ws[1:]):
            if (k, a) in G and (k, b) in G:
                x, y = G[k, a], G[k, b]
                rows.append([k, a, b, y[1] - x[1], y[2] - x[2], y[3], y[4]])
                print("  ".join(f"{v:8.3f}" for v in rows[-1]))
    with open(f"{HERE}/data/ladder_law_partner.csv", "w", newline="") as f:
        head = "k from_omega to_omega turns_of_g_over_tail turns_of_zigzag_over_tail ln_g_over_tail ln_zigzag_over_tail"
        csv.writer(f, lineterminator="\n").writerows([head.split()] + [[f"{v:.4f}" for v in r] for r in rows])
    return np.array([(abs(r[3]), abs(r[3] - r[4])) for r in rows if 0.29 < r[0] < 0.81 and r[2] < 17])


def offlist(paths):
    """A row counts where S < 0.5, as in `partner`: beyond that the integral over the jump has lost its peak.
    The rule: the distance between the curves ln K(l) of two omega must not change with l by more than 0.5 and by more
    than twice the change from J 160 to 240."""
    keep = f"{HERE}/data/ladder_law_off_list.csv"
    if paths:
        rows = []
        for r in (r for p in paths for r in csv.DictReader(open(p)) if float(r["k"]) < 0.051):
            k, w = float(r["k"]), float(r["omega"])
            ok = float(r["S"]) < 0.5
            z = [f"{ell(k, w):.4f}", r["S"], r["ln_abs_g"], r["ln_ratio"]]
            rows.append([w, r["J"], r["M"], r["k"], *z, f"{float(r['ln_ratio']) - conditions(k, w)[1]:.3f}", int(ok)])
        with open(keep, "w", newline="") as f:
            head = "omega,J,M,k,l,S,ln_abs_g,ln_abs_g_over_tail,ln_K,counts".split(",")
            csv.writer(f, lineterminator="\n").writerows([head] + sorted(rows, key=lambda r: (r[0], int(r[1]), r[4])))
    G = {}
    for r in csv.DictReader(open(keep)):
        if r["counts"] == "1" and r["M"] == "17":
            G.setdefault((float(r["omega"]), int(r["J"])), []).append((float(r["l"]), float(r["ln_K"])))
    at = lambda q, x: np.interp(x, *zip(*sorted(G[q])))
    for q, v in sorted(G.items()):
        print(q, " ".join(f"{x:.2f}:{y:.2f}" for x, y in sorted(v)))
    change = [abs(at((w, 240), x) - y) for (w, J), v in G.items() if J == 160 and (w, 240) in G for x, y in v]
    ws = sorted({w for w, J in G if J == 240})
    for i, a in enumerate(ws):
        for b in ws[i + 1 :]:
            lo, hi = (f(g(x for x, _ in G[w, 240]) for w in (a, b)) for f, g in ((max, min), (min, max)))
            if hi > lo:
                x = np.linspace(lo, hi, 41)
                d = at((b, 240), x) - at((a, 240), x)
                print(f"omega {a:g} and {b:g}: l {lo:.2f} to {hi:.2f}, the distance changes by {np.ptp(d):.2f}")
            else:
                print(f"omega {a:g} and {b:g}: no common l")
    print(f"largest change from J 160 to 240: {max(change):.2f}" if change else "no change with J known")


def weight():
    """One partner that is a mixture: remainder of the zigzag plus lam times (tail - zigzag) as a polynomial in ln omega
    or ln k, lam free.  A real mixture would give the same lam for both variables, every degree, window and condition"""
    D, rows = states(), []
    for part in (0, 1):
        for name, x in (("ln omega", lambda d: np.log(d["w"])), ("ln k", lambda d: np.log(d["k"]))):
            for lo, hi in ((10, 40), (10, 50), (15, 50)):
                I = [n for n in sorted(D) if lo <= n <= hi]
                c = np.array([conditions(D[n]["k"], D[n]["w"]) for n in I])
                z = np.array([zigzag(D[n]["k"], D[n]["w"]) for n in I])
                t = np.pi * (c[:, 0] - 2 * np.array(I)) if part == 0 else -c[:, 1]
                z = z[:, 1] - 2 * np.pi * np.array(I) if part == 0 else z[:, 0]
                X = np.array([x(D[n]) for n in I])
                X = 2 * (X - X.min()) / np.ptp(X) - 1
                for deg in (2, 3, 4):
                    B = np.column_stack([X**i for i in range(deg + 1)] + [(z - t) / abs(z - t).max()])
                    u = np.linalg.lstsq(B, z, rcond=None)[0]
                    r = [
                        np.sqrt(np.mean((y - C @ np.linalg.lstsq(C, y, rcond=None)[0]) ** 2))
                        for y, C in ((z, B), (z, B[:, :-1]), (t, B[:, :-1]))
                    ]
                    rows.append(
                        [("phase", "size")[part], name, lo, hi, deg, f"{u[-1] / abs(z - t).max():.2f}"]
                        + [f"{q:.1e}" for q in r]
                    )
    with open(f"{HERE}/data/ladder_law_weight.csv", "w", newline="") as f:
        head = "condition variable first last degree weight_of_tail rms_mixture rms_zigzag rms_tail".split()
        csv.writer(f, lineterminator="\n").writerows([head] + rows)
    for r in rows:
        print(*r)


def states():
    return {
        int(r["solution"]): dict(
            M=int(r["M"]),
            J=int(r["J"]),
            w=float(r["omega"]),
            A=float(r["A"]),
            L=float(r["half_mean_F2"]),
            k=float(r["k"]),
        )
        for r in csv.DictReader(open(STATES))
    }


def write_states(dirs):
    import ladder_climb as lc

    rows, sh = {}, {}
    for d in dirs:
        for p in glob.glob(f"{d}/n*.txt"):
            b = os.path.basename(p)[1:-4]
            if b.isdigit():
                M, J, a, w, Y, Z = lc.read(p)
                L, k, s0 = lc.quantities(w, Y[0])
                rows[int(b)] = [
                    int(b),
                    M,
                    J,
                    f"{a:.8f}",
                    repr(float(w)),
                    repr(float(2 * np.pi / w)),
                    repr(float(abs(Y[0, 0]))),
                    repr(float(L)),
                    repr(float(k)),
                ]
                h = (Y[0] / Y[0, 0]).real * abs(Y[0, 0]) * np.sqrt(2) / w
                sh[int(b)] = [[int(b), 2 * i + 1, f"{v:.10f}"] for i, v in enumerate(h) if abs(v) > 1e-9]
    with open(STATES, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(
            [["solution", "M", "J", "a", "omega", "Delta", "A", "half_mean_F2", "k"]] + [rows[n] for n in sorted(rows)]
        )
    with open(STATES.replace("states", "shapes"), "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(
            [["solution", "harmonic", "kappa_t_over_omega_cosine_coefficient"]] + [r for n in sorted(sh) for r in sh[n]]
        )


def logs(d):
    return lambda k, w: [np.log(w) ** i for i in range(d + 1)]


def in_shape(k, w):
    return [1, np.log(k), np.log(k) ** 2]


def linear(k, w):
    return [1, np.log(w), w]


def by_root(D, ns, targets, deg):
    x = np.sqrt(np.array(ns) + 1.0)
    P = [np.polyfit(x, [D[n][q] ** 2 for n in ns], deg) for q in ("w", "A")]
    return {n: [np.sqrt(np.polyval(p, np.sqrt(n + 1.0))) for p in P] for n in targets}


def solve(cond, basis, D, ns, targets, tail_like=None):
    """fit the remainders of cond at ns in the given basis, then solve for (k, omega) at each target"""
    tail_like = cond is conditions if tail_like is None else tail_like
    step = 2 if tail_like else 2 * np.pi
    at = 0 if tail_like else 1
    shift = lambda n: np.eye(2)[at] * step * n
    U = np.array([basis(D[n]["k"], D[n]["w"]) for n in ns])
    C = np.linalg.lstsq(U, np.array([cond(D[n]["k"], D[n]["w"]) - shift(n) for n in ns]), rcond=None)[0]
    R = np.polyfit(
        [D[n]["k"] for n in ns], [D[n]["A"] ** 2 / D[n]["w"] ** 2 / law.harmonics(D[n]["k"])[0] ** 2 for n in ns], 2
    )
    out = {}
    m = max(ns)
    z = np.array([D[m]["k"], D[m]["w"]])
    for n in range(m + 1, max(targets) + 1):
        z, _, ok, _ = fsolve(
            lambda q: cond(*q) - shift(n) - np.array(basis(*q)) @ C, z * [0.98, 1 + 0.4 / n], full_output=True
        )
        if ok != 1:
            raise SystemExit(f"no root near n = {n}")
        if n in targets:
            out[n] = (z[1], np.sqrt(np.polyval(R, z[0])) * law.harmonics(z[0])[0] * z[1], z[0])
    return out, C


def amplitude(D, ns, targets, deg=2, off=False):
    """The zigzag form with one function for both zigzags: ln K(l) = c1 l + c2 l^2 (+ a constant that drops out), c
    complex, at l_m = ln(omega^2/(B |S_m|)) - i arg.
    Then gR + i gI = ln K(l_1) - ln K(l_0): two real numbers per degree; off frees a constant phase, which must come out
    as 0."""

    def rows(k, w):
        a, B = map(float, law.shape(k))
        s0 = float(np.arctanh(k)) / (2 * B)
        l0 = np.log(w * w / (B * s0))
        l1 = l0 - np.log(complex(s0, -np.pi / (2 * B)) / s0)
        d = [l1**p - l0**p for p in range(1, deg + 1)]
        return np.array(
            [
                [f for z in d for f in (z.real, -z.imag)] + [0] * off,
                [f for z in d for f in (z.imag, z.real)] + [1] * off,
            ]
        )

    at = lambda k, w, n: zigzag(k, w) - [0, 2 * np.pi * n]
    ns = list(ns)
    x = np.linalg.lstsq(
        np.concatenate([rows(D[n]["k"], D[n]["w"]) for n in ns]),
        np.concatenate([at(D[n]["k"], D[n]["w"], n) for n in ns]),
        rcond=None,
    )[0]
    R = np.polyfit(
        [D[n]["k"] for n in ns], [D[n]["A"] ** 2 / D[n]["w"] ** 2 / law.harmonics(D[n]["k"])[0] ** 2 for n in ns], 2
    )
    out = {}
    z = np.array([D[max(ns)]["k"], D[max(ns)]["w"]])
    for n in range(max(ns) + 1, max(targets) + 1):
        z, _, ok, _ = fsolve(lambda q: at(*q, n) - rows(*q) @ x, z * [0.98, 1 + 0.4 / n], full_output=True)
        if ok != 1:
            raise SystemExit(f"no root near n = {n}")
        if n in targets:
            out[n] = (z[1], np.sqrt(np.polyval(R, z[0])) * law.harmonics(z[0])[0] * z[1], z[0])
    return out, x


def plain(D, ns, targets, deg):
    x = lambda n: np.sqrt(np.asarray(n) + 1.0)
    v = {q: np.polyfit(x(list(ns)), [D[n][q] ** 2 for n in ns], deg) for q in "wA"}
    return {n: (np.sqrt(np.polyval(v["w"], x(n))), np.sqrt(np.polyval(v["A"], x(n))), np.nan) for n in targets}


lin = lambda k, w: [1, ell(k, w)]
quad = lambda k, w: [1, ell(k, w), ell(k, w) ** 2]
zz = lambda k, w: [1, np.log(w), lnr(k)]
REMAINDERS = {
    "1, l, l^2": quad,
    "1, ln w, ln|s1/s0|": zz,
    "1, ln w, l": lambda k, w: [1, np.log(w), ell(k, w)],
    "1, 1/w, 1/w^2": lambda k, w: [1, 1 / w, 1 / w**2],
    "1, l": lin,
}


def forms(D, ns, targets):
    """three forms with six free constants each, and two with four; the ratio of A to the shape's first harmonic
    adds three to each form of the law, for A only"""
    return {
        "tail, 6": solve(conditions, quad, D, ns, targets)[0],
        "zigzag, 6": solve(zigzag, zz, D, ns, targets)[0],
        "plain, 6": plain(D, ns, targets, 2),
        "tail, 4": solve(conditions, lin, D, ns, targets)[0],
        "plain, 8": plain(D, ns, targets, 3),
    }


if __name__ == "__main__":
    import warnings

    warnings.simplefilter("ignore")
    np.seterr(all="ignore")
    v = [a for a in sys.argv[1:] if not a.startswith("--")]
    cmd = v[0] if v else ""
    if cmd == "states":
        write_states(v[1:])
    elif cmd == "table":
        print("  n   M    omega      k         phase - 2 n     size     l")
        for n, d in states().items():
            p, q = conditions(d["k"], d["w"])
            print(
                f"{n:3d}  {d['M']:2d}  {d['w']:.6f}  {d['k']:.6f}  {p - 2 * n:+.5f}  {q:+.5f}  "
                f"{ell(d['k'], d['w']):.4f}"
            )
    elif cmd == "forms":
        D, last, to = states(), int(OPT.get("last", 9)), int(OPT.get("to", 60))
        T = (
            [n for n in (10, 12, 15, 20, 25, 30, 40, 50, 60) if last < n <= to]
            if "last" not in OPT
            else list(range(last + 1, to + 1))
        )
        F = forms(D, [n for n in range(int(OPT.get("first", 1)), last + 1) if n in D], T)
        for n in T:
            for f, o in F.items():
                print(
                    f"{n:3d}  {f:10s} omega {o[n][0]:.5f}  A {o[n][1]:.5f}  k {o[n][2]:.5f}"
                    + (
                        f"   minus solved {o[n][0] - D[n]['w']:+.5f} {o[n][1] - D[n]['A']:+.5f} "
                        f"{o[n][2] - D[n]['k']:+.6f}"
                        if n in D
                        else ""
                    )
                )
        if "write" in OPT:
            path = FORMS if "last" not in OPT else FORMS.replace(".csv", f"_{OPT.get('first', 1)}_{last}.csv")
            head = ["solution", f"form_and_free_constants_fitted_to_{OPT.get('first', 1)}_to_{last}", "omega", "A", "k"]
            rows = [[n, g.replace(",", "")] + [f"{x:.6f}" for x in o[n]] for n in T for g, o in F.items()]
            if os.path.exists(path):
                old = {(r[0], r[1]): r[2:4] for r in csv.reader(open(path))}
                off = [
                    abs(float(x) - float(y))
                    for r in rows
                    if (str(r[0]), r[1]) in old
                    for x, y in zip(r[2:4], old[str(r[0]), r[1]])
                ]
                print(f"{os.path.basename(path)} is a committed forecast and stays; largest difference {max(off):.1e}")
                sys.exit(int(max(off) > 1e-4))
            with open(path, "w", newline="") as f:
                csv.writer(f, lineterminator="\n").writerows([head] + rows)
    elif cmd == "score":
        R = {}
        F = {}
        fit = v[1] if len(v) > 1 else "2_9"
        for r in csv.DictReader(open(f"{HERE}/data/ladder_law_rungs.csv")):
            R.setdefault(int(r["solution"]), {})[int(r["J"]), int(r["M"])] = (float(r["omega"]), float(r["A"]))
        for f in (FORMS.replace(".csv", f"_{fit}.csv"), f"{HERE}/data/ladder_law_amplitude_{fit}.csv"):
            for r in csv.reader(open(f)) if os.path.exists(f) else ():
                F.setdefault(r[1], {})[r[0]] = [float(x) for x in r[2:5]] if r[0].isdigit() else 0
        F = {f: {int(n): x for n, x in o.items()} for f, o in F.items() if "solution" not in o}
        main = [f for f in F if f in ("zigzag 6", "tail 6", "plain 6", "plain 8")]
        out = [
            ["solution", "J", "M", "omega", "last_step_in_M", "step_in_J", "best_two_misses_apart", "counts"]
            + [f"omega_{f.replace(' ', '_')}_minus_solved" for f in F]
            + [f"A_{f.replace(' ', '_')}_minus_solved" for f in F]
        ]
        for n in sorted(R):
            if not all(n in o for o in F.values()):
                continue
            q = R[n]
            J = max(j for j, m in q if m == max(m for _, m in q))
            Ms = sorted(m for j, m in q if j == J)
            w, A = q[J, Ms[-1]]
            dM = w - q[J, Ms[-2]][0] if len(Ms) > 1 else np.nan
            up = [(m, jj) for jj, m in q if jj > J and (J, m) in q]
            dn = [(m, jj) for jj, m in q if jj < J and (J, m) in q]
            dJ = (
                (lambda m, jj: q[jj, m][0] - q[J, m][0])(*max(up))
                if up
                else (lambda m, jj: q[J, m][0] - q[jj, m][0])(*max(dn))
                if dn
                else np.nan
            )
            at = sorted(abs(F[f][n][0] - w) for f in main)
            gap = at[1] - at[0]
            ok = abs(dM) < gap / 10 and abs(dJ) < gap / 10
            out.append(
                [n, J, Ms[-1], f"{w:.8f}", f"{dM:+.1e}", f"{dJ:+.1e}", f"{gap:.1e}", "yes" if ok else "no"]
                + [f"{F[f][n][0] - w:+.5f}" for f in F]
                + [f"{F[f][n][1] - A:+.5f}" for f in F]
            )
        for r in out:
            print(
                "  ".join(f"{str(x).replace('omega_', '').replace('_minus_solved', ''):>11s}" for x in r[: 8 + len(F)])
            )
        with open(f"{HERE}/data/ladder_law_scores_{fit}.csv", "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(out)
    elif cmd == "amplitude":
        D, a, b = states(), int(OPT.get("first", 2)), int(OPT.get("last", 9))
        T = range(b + 1, int(OPT.get("to", 25)) + 1)
        o, x = amplitude(D, range(a, b + 1), T)
        f, y = amplitude(D, range(a, b + 1), T, off=True)
        print("constants", x.round(4), "  with a free phase", y.round(4))
        for n in T:
            print(
                f"{n:3d}  omega {o[n][0]:.6f}  A {o[n][1]:.6f}  k {o[n][2]:.6f}"
                + (
                    f"   minus solved {o[n][0] - D[n]['w']:+.5f} {o[n][1] - D[n]['A']:+.5f} {o[n][2] - D[n]['k']:+.6f}"
                    if n in D
                    else ""
                )
            )
        if "write" in OPT:
            with open(f"{HERE}/data/ladder_law_amplitude_{a}_{b}.csv", "w", newline="") as f:
                csv.writer(f, lineterminator="\n").writerows(
                    [["solution", f"form_and_free_constants_fitted_to_{a}_to_{b}", "omega", "A", "k"]]
                    + [[n, "one amplitude 4"] + [f"{q:.6f}" for q in o[n]] for n in T]
                )
    elif cmd == "next":
        D, a, b, lin = states(), int(OPT.get("first", 15)), int(OPT.get("last", 30)), "linear" in OPT
        ns, T = list(range(a, b + 1)), list(range(b + 1, int(OPT.get("to", 100)) + 1))
        T, rows = [75, 100] if lin else T, []
        for f, cond in (("zigzag", zigzag), ("tail", conditions)):
            kinds = [(f"{f} {2 * d + 2}", logs(d), "ln omega") for d in (2, 3)]
            kinds += [(f"{f} by shape 6", in_shape, "ln k")] if b > 30 else []
            for name, basis, x in [(f"{f} with omega 6", linear, "ln omega, and omega")] if lin else kinds:
                o, C = solve(cond, basis, D, ns, T)
                rows += [[n, name] + [f"{x:.6f}" for x in o[n]] for n in T]
                first = "size, then phase" if f == "zigzag" else "phase, then size"
                U = np.array([basis(D[n]["k"], D[n]["w"]) for n in ns])
                turn = np.array([(2 * n, 0) if f == "tail" else (0, 2 * np.pi * n) for n in ns])
                rms = np.sqrt(np.mean((np.array([cond(D[n]["k"], D[n]["w"]) for n in ns]) - turn - U @ C) ** 2, 0))
                print(f"{name}: {first}, by powers of {x}:", np.array2string(C.T, precision=4), "rms of the fit", rms)
        for d in () if lin else (2, 3):
            o = by_root(D, ns, T, d)
            rows += [
                [n, f"{'quadratics' if d == 2 else 'cubics'} {2 * d + 2}", *(f"{x:.6f}" for x in o[n]), ""] for n in T
            ]
        path = f"{HERE}/data/ladder_law_next_forecast_{a}_{b}{'_linear' * lin}.csv"
        if "write" in OPT and not os.path.exists(path):
            head = ["solution", f"form_and_free_constants_fitted_to_{a}_to_{b}", "omega", "A", "k"]
            with open(path, "w", newline="") as f:
                csv.writer(f, lineterminator="\n").writerows([head] + sorted(rows, key=lambda r: r[0]))
        for r in list(csv.reader(open(path)))[1:] if os.path.exists(path) else rows:
            n = int(r[0])
            q = f"   minus solved {float(r[2]) - D[n]['w']:+.6f} {float(r[3]) - D[n]['A']:+.6f}" if n in D else ""
            if q or lin or n % 10 == 0:
                print(f"{n:3d}  {r[1]:19s} omega {float(r[2]):.5f}  A {float(r[3]):.5f}{q}")
    elif cmd == "marks":
        # half the distance of the two forms with the same number of constants, in the forecast named by --of
        of = OPT.get("of", "2_20")
        first = of == "2_20"
        path, at, sizes = (
            (f"{HERE}/data/ladder_law_forms_forecast_2_20.csv", (30, 40, 50), ("6",))
            if first
            else (
                f"{HERE}/data/ladder_law_next_forecast_{of}.csv",
                (75, 100),
                (("6", "8") if of == "15_30" else ("6", "8", "by shape 6")),
            )
        )
        F, D, rows = {}, states(), []
        for r in csv.DictReader(open(path)):
            name = next(v for k, v in r.items() if k.startswith("form"))
            F[int(r["solution"]), name] = float(r["omega"]), float(r["A"])
        for n in at:
            fs = [f for m, f in F if m == n]
            for c in sizes:
                z, t = (np.array(F[n, f"{f} {c}"]) for f in ("zigzag", "tail"))
                half = abs(z - t) / 2
                if n not in D:
                    if not first:
                        print(f"{n} with {c} constants: marks {half[0]:.6f} in omega, {half[1]:.6f} in A, not solved")
                    continue
                q = D[n]["w"], abs(D[n]["A"])
                z, t = z - q, t - q
                ok = [
                    " and ".join(v for v, m, h in zip(("omega", "A"), x, half) if abs(m) < h) or "none" for x in (z, t)
                ]
                near = [min(fs, key=lambda f: abs(F[n, f][i] - q[i])) for i in (0, 1)]
                rows.append([n, *([] if first else [c]), *(f"{x:.6f}" for x in (*q, *half, *z, *t)), *ok, *near])
        head = (
            "omega A mark_omega mark_A zigzag_omega_minus_solved zigzag_A_minus_solved tail_omega_minus_solved "
            "tail_A_minus_solved zigzag_inside tail_inside nearest_in_omega nearest_in_A"
        ).split()
        if rows:
            rows.insert(0, ["solution", *([] if first else ["constants"]), *head])
            with open(f"{HERE}/data/ladder_law_marks{'' if first else '_' + of}.csv", "w", newline="") as f:
                csv.writer(f, lineterminator="\n").writerows(rows)
        for r in rows:
            print(*r)
    elif cmd == "verdict":
        rows = []
        for path, at, c, plain in (
            ("forms_forecast_2_20", (30, 40, 50), "6", "plain 6"),
            ("next_forecast_15_50", (75, 100), "by shape 6", "quadratics 6"),
        ):
            F, D = {}, states()
            for r in csv.reader(open(f"{HERE}/data/ladder_law_{path}.csv")):
                if r[0] != "solution":
                    F[int(r[0]), r[1]] = np.array([float(r[2]), float(r[3])])
            for n in (n for n in at if n in D):
                q = np.array([D[n]["w"], abs(D[n]["A"])])
                z, t, u = (F[n, f] - q for f in (f"zigzag {c}", f"tail {c}", plain))
                h = abs(z - t) / 2
                ok = ["yes" if all(abs(x) < h) else "no" for x in (z, t)]
                rows.append(
                    [
                        n,
                        " to ".join(path.split("_")[-2:]),
                        *(f"{x:+.6f}" for x in (*z, *t, *u)),
                        *(f"{x:.6f}" for x in h),
                        *ok,
                    ]
                )
        head = (
            "solution fitted_to zigzag_omega zigzag_A tail_omega tail_A quadratics_omega quadratics_A mark_omega mark_A"
        )
        with open(f"{HERE}/data/ladder_law_verdict.csv", "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([(head + " zigzag_passes tail_passes").split(), *rows])
        for r in rows:
            print(*r)
    elif cmd == "remainders":
        D, a, b = states(), int(OPT.get("first", 2)), int(OPT.get("last", 9))
        T, rows, miss = list(range(b + 1, int(OPT.get("to", 60)) + 1)), [], {}
        for c, cond in (("zigzag", zigzag), ("tail", conditions)):
            for r, basis in REMAINDERS.items():
                try:
                    o = solve(cond, basis, D, [n for n in range(a, b + 1) if n in D], T)[0]
                except SystemExit as e:
                    print(f"{c:7s} {r:20s} {e}")
                    continue
                rows += [[n, c, r] + [f"{x:.6f}" for x in o[n]] for n in T]
                print(f"{c:7s} {r:20s} " + "  ".join(f"{n}: {o[n][0]:.5f}" for n in T if n % 10 == 0 or n == b + 1))
        path = f"{HERE}/data/ladder_law_remainders_{a}_{b}.csv"
        if "write" in OPT and not os.path.exists(path):
            with open(path, "w", newline="") as f:
                csv.writer(f, lineterminator="\n").writerows(
                    [["solution", "form", f"remainder_fitted_to_{a}_to_{b}", "omega", "A", "k"]] + rows
                )
        for r in csv.reader(open(path)) if os.path.exists(path) else ():
            if r[0].isdigit() and int(r[0]) in D:
                miss.setdefault((r[1], r[2]), {})[int(r[0])] = float(r[3]) - D[int(r[0])]["w"]
        for (c, r), o in miss.items():
            print(f"committed {c:7s} {r:20s} minus solved " + " ".join(f"{n}: {x:+.5f}" for n, x in o.items()))
    elif cmd == "bases":
        D, last = states(), int(OPT.get("last", 9))
        ns = range(int(OPT.get("first", 2)), last + 1)
        T = [n for n in D if n > last]
        B = REMAINDERS
        wrong = {
            "zigzag, size + 1% of w^2": lambda k, w: zigzag(k, w) + [0.01 * w * w, 0],
            "zigzag, no ln|s1/s0|": lambda k, w: zigzag(k, w) + [0, w * lnr(k)],
            "zigzag, no term in w": lambda k, w: zigzag(k, w) + [w * ths(k), w * lnr(k)],
            "tail, no arg Gamma": lambda k, w: (
                conditions(k, w) - [float(mp.im(mp.loggamma(1 + 1j * mp.mpf(w)))) / np.pi, 0]
            ),
        }
        print(f"{'condition':26s} {'remainder':20s} " + " ".join(f"{n:>8d}" for n in T))
        rows = [["condition", "remainder_fitted_to_%d_to_%d" % (ns[0], last)] + [f"omega_minus_solved_{n}" for n in T]]
        for c, cond in {"zigzag": zigzag, "tail": conditions, **wrong}.items():
            for b, basis in B.items():
                if c in wrong and b not in ("1, l, l^2", "1, ln w, ln|s1/s0|"):
                    continue
                try:
                    o = solve(cond, basis, D, ns, T, tail_like=c.startswith("tail"))[0]
                    print(f"{c:26s} {b:20s} " + " ".join(f"{o[n][0] - D[n]['w']:+.5f}" for n in T), flush=True)
                    rows.append([c, b] + [f"{o[n][0] - D[n]['w']:+.5f}" for n in T])
                except SystemExit as e:
                    print(f"{c:26s} {b:20s} {e}")
        with open(f"{HERE}/data/ladder_law_bases.csv", "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(rows)
    elif cmd == "held":
        held(v[1], float(v[2]), int(v[3]), list(map(float, v[4].split(","))))
    elif cmd == "fixed":
        fixed(v[1], float(v[2]), int(v[3]), int(v[4]), float(v[5]), list(map(float, v[6].split(","))))
    elif cmd == "reread":
        if os.path.exists(SETTLE):
            os.remove(SETTLE)
        for p in v[1:]:
            x = np.load(p)
            reading(x["Y"], float(x["a"]), float(x["w"]))
    elif cmd == "settle":
        settle(v[1], list(map(float, v[2].split(","))), list(map(int, v[3].split(","))))
    elif cmd == "parts":
        parts(v[1:])
    elif cmd == "digits":
        digits(v[1:])
    elif cmd == "settled":
        settled()
    elif cmd == "offlist":
        offlist(v[1:])
    elif cmd == "weight":
        weight()
    elif cmd == "partner":
        partner()
    elif cmd == "across":
        a, b, d = map(float, v[3].split(":"))
        across(v[1], int(v[2]), np.arange(a, b + d / 2, d))
    elif cmd == "scalings":
        D = {n: d for n, d in states().items() if n >= 3}
        n = np.array(sorted(D))
        g = lambda f: np.array([f(D[m]) for m in n])
        ln = lambda d: np.log(np.e * d["w"] / 2 / np.arctanh(d["k"]))
        for name, y, step in (
            ("omega^2", g(lambda d: d["w"] ** 2), None),
            ("A^2", g(lambda d: d["A"] ** 2), None),
            ("1/Delta^2", g(lambda d: (d["w"] / 2 / np.pi) ** 2), None),
            ("omega^3", g(lambda d: d["w"] ** 3), None),
            ("A^2 ln A", g(lambda d: d["A"] ** 2 * np.log(d["A"])), None),
            ("<F^2>/2", g(lambda d: d["L"]), None),
            ("<F^2>/2, step 1", g(lambda d: d["L"]), 1),
            ("<F^2>/2, step 2", g(lambda d: d["L"]), 2),
            ("<F^2>/2 - (omega/pi) ln(e omega/(2 artanh k)), step 2", g(lambda d: d["L"] - d["w"] / np.pi * ln(d)), 2),
            ("zigzag phase gI + 2 pi n, step 2 pi", g(lambda d: zigzag(d["k"], d["w"])[1]), 2 * np.pi),
        ):
            c = np.polyfit(n, y, 1) if step is None else (step, np.mean(y - step * n))
            r = (y - np.polyval(c, n)) / c[0]
            h = n >= n[-1] - 2
            print(
                f"{name:55s} step {c[0]:8.4f}{' fitted' if step is None else ' fixed '}  largest miss "
                f"{abs(r).max():7.4f} steps   last local step {(y[-1] - y[-2]):8.4f}  the one before "
                f"{(y[-2] - y[-3]):8.4f}"
            )
    elif cmd == "check":
        bad = 0
        mut = OPT.get("mutate", "")

        def ok(name, v, lim):
            global bad
            b = not v < lim
            bad += b
            print("FAIL" if b else "ok  ", f"{name}: {v:.2e} (limit {lim:g})")

        mp.dps = 30
        for w in (4, 10):
            # (-iw/2)_m ((1-iw)/2)_m/m! against Gamma(m - 1/2 - iw)/(2^(1+iw) sqrt(pi) Gamma(-iw)), extrapolated in 1/m
            z = mp.mpc(0, w)
            G = mp.gamma(z if mut == "gamma" else -z)
            f = lambda m: (
                mp.rf(-z / 2, m)
                * mp.rf((1 - z) / 2, m)
                / mp.factorial(m)
                / (mp.gamma(m - mp.mpf(1) / 2 - z) / (2 ** (1 + z) * mp.sqrt(mp.pi) * G))
            )
            ms = [200, 400, 800, 1600]
            t = [f(m) for m in ms]
            for j in range(1, 4):
                t = [(2**j * b - a) / (2**j - 1) for a, b in zip(t, t[1:])]
            ok(f"late terms of the tail over its jump, omega {w}", float(abs(t[0] - 1)), 1e-5)
            x = mp.mpf(3) * w
            a = -z / 2
            F = [
                mp.exp(a * (mp.log(x) + q * mp.pi * 1j))
                * mp.hyperu(a, mp.mpf(1) / 2, mp.mpc(-x, q * mp.mpf(10) ** -25))
                for q in (1, -1)
            ]  # the Borel sums on both sides of x > 0
            e = (
                2j
                * mp.pi
                * mp.exp(a * mp.log(x) - x)
                * mp.hyperu(mp.mpf(1) / 2 - a, mp.mpf(1) / 2, x)
                * 1
                / (2 ** (1 + z) * mp.sqrt(mp.pi) * G)
            )
            ok(
                f"jump of the tail between the two sides, omega {w}",
                float(min(abs((F[0] - F[1]) / e - 1), abs((F[1] - F[0]) / e - 1))),
                1e-10,
            )
        mp.dps = 15
        for k in (0.03, 0.1, 0.25):
            e = tail(k)[0]
            ok(
                f"Im E + pi L2/omega^2, k {k}",
                abs((e.conjugate() if mut == "path" else e).imag + np.pi * law.power(k)),
                1e-6,
            )
            ok(f"interpolated Re E, k {k}", abs(reE(k) - e.real), 1e-9)
        for w, a, J in ((4.0, 0.00667, 300), (9.0, 0.0042, 447), (12.0, 0.00667, 300)):  # the linear case, S < 0.2
            k = law.brentq(lambda k: law.power(k) - 5e-5 / w**2, 1e-5, 1 - 1e-9)  # A = 0.01
            t, S = late(k, w, a, J, at=True)
            d = np.log(0.01 * linear_g(w, a, J)) - t - S
            ok(f"the tail's part times e^S against the linear equations, omega {w:g}, size", abs(d.real), 0.02)
            ok("    turns", abs((d.imag / 2 / np.pi + 0.5) % 1 - 0.5), 0.02)
        for k, w, S in ((0.05, 8.0, 0.1), (0.3, 12.0, 0.2)):  # the source's own phase must not know the tail's Gamma
            own = jump(k, w, S).imag / 2 / np.pi + turns_over_tail(k, w)
            own -= (w * w * power(k) - 0.5) / 2 + w * np.log(action(k)[1] / S) / 2 / np.pi
            ok(f"turns of the tail's jump and of the source over it against the source's own, k {k}", abs(own), 1e-6)
        for k in (0.05,):
            w = 1e4
            ok(
                "arg Gamma(1 + iw) against w ln w - w + pi/4",
                abs(float(mp.im(mp.loggamma(1 + 1j * mp.mpf(w)))) - (w * np.log(w) - w + np.pi / 4)),
                1e-4,
            )
        # the two parts apart (`across`): below A = 7.03 the tail's part leads, above it the other one
        T = [list(map(float, r.values())) for r in csv.DictReader(open(f"{HERE}/data/ladder_law_two_parts.csv"))]
        size = lambda k, w: w * w * reE(k) * (0.8 if mut == "action" else 1) + np.pi * w / 2
        lo = np.array([(r[7] + 0.5) % 1 - 0.5 for r in T if r[3] < 7])
        hi = np.array([(size(r[4], r[0]), r[6]) for r in T if r[3] > 7.1])
        ok("turns of g/tail where the tail leads", abs(lo).max(), 0.1)
        ok(
            "slope of ln|g/tail| against the size condition where the other part leads, less 1",
            abs(np.polyfit(*hi.T, 1)[0] - 1),
            0.1,
        )
        import contextlib
        import io

        with contextlib.redirect_stdout(io.StringIO()):
            off = partner()
        near, far = off.T if mut != "partner" else off.T[::-1]
        ok("turn of g/tail over its distance from the zigzag's, shapes 0.3 to 0.8, omega to 16", (near / far).max(), 1)
        print("PASS" if not bad else f"{bad} FAILED")
        sys.exit(bad > 0)
    else:
        print(__doc__)
