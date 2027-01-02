#!/usr/bin/env python3
"""The near part K(omega, k) and the far part tau(omega, alpha^2) of the misfit at D = infinity, read from held solves with
the whole integral over S, and the periods that follow from them (#1326, notes/NEAR_PART.md).

Late powers of Y are an integral over S > 0 of the jump of Y.  In each odd harmonic nu the jump is the far part's
leading form (`jump` of ladder_law_tail.py) times one complex number z_nu and the order-one factor of a perturbation of the
solved center, exp(LA(S) + G(S, theta)) (`mode`).  This program does that integral with both factors inside it and takes
the numbers z_1, z_3, ... from the harmonics of one power by least squares.  z = z_1 = tau + K exp(size + 2 pi i phase).

    held FILE ... [--write] [--add]   z of each held solve: data/near_part_held.csv.  FILE is an NPZ of ladder_law_tail.py settle
        or a state of tailfac.py with its states.csv.  --add keeps the rows that are in the table
    tangent STATES LOGS [--write] the same for the tangents at the solutions, -dz/dl and -dz/dn / (2 pi i), both tau up
        to the slopes of K and tau: data/near_part_tangent.csv.  STATES is a folder with nN.txt, LOGS one with
        nN_J<J>.log, the logs of I1326-arms-dh370 in the second raw-data repository
    fit [--form=A|B|C|flat] [--degree=1|2] [--drop=OMEGA,...] [--low=OMEGA] [--high=OMEGA]
        K and tau as smooth functions through the rows of near_part_held.csv: coefficients, rms and the worst row
    balance [--n=N,...] [--drop=OMEGA,...] [--mutate=flat|far|label] [--write]
        the solutions as zeros of tau + K exp(...), the median of five such fits, against the solved ones; exit 1 when one
        misses by more than 0.02 of the step between solutions.  --write: data/near_part_balance.csv.  flat: K without
        its dependence on the shape.  far: tau held at its value for alpha^2 = 0.89.  label: the numbers moved by a half
    forecast --n=N,... --to=NAME  the same zeros without the solved values: data/near_part_forecast_NAME.csv
    score [--of=NAME]             data/near_part_forecast.csv (written by 67ef40ea7, before the comparison), or the one of
        NAME, against the solved ones, with the bar of `balance`
    controls [--write]            the misses of `balance` at the 14 forecast numbers with each mutation: data/near_part_controls.csv;
        exit 1 when a mutation stays inside the bar
    solutions [--write]           K and tau at solutions 8 to 100 from the tangents, with the slopes of the five fits taken
        off, beside the held fits up to 36: data/near_part_solutions.csv
    forms [--write]               plain forms of K in omega and k fitted to the held rows, and their misses at the solutions,
        which they have not seen: data/near_part_forms.csv, with K at each held row in data/near_part_K.csv
    third [--mutate=plant]        the weight of a part from the zigzag at S1 = -S0 + i pi/(2B), with the amplitude K times
        one constant, beside both parts.  plant: a part of a third of tau is added, and must be found
    check NPZ [--mutate=swing|conj|real|leading]
        linear: at small A the far part alone is left, z = 1.  flat: z of a held solve is one number over its powers.
        swing: G left out.  conj: G of the harmonic -nu.  real: the two factors taken at the real peak of the integral.
        leading: without the next order in 1/omega.  Exit 1 when one fails
"""

import csv
import math
import os
import re
import sys

ARGS = sys.argv[1:]
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in ARGS if a.startswith("--"))
sys.argv = sys.argv[:1]
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "proof")]

import numpy as np  # noqa: E402
from scipy.integrate import cumulative_simpson  # noqa: E402
from scipy.optimize import brentq, fsolve, least_squares  # noqa: E402
from scipy.special import ellipk  # noqa: E402

import ladder_law as law  # noqa: E402
import ladder_law_tail as tail  # noqa: E402

DATA = f"{HERE}/data"
MUT = OPT.get("mutate", "")
N = 256
THETA = 2 * np.pi * np.arange(N) / N
MODES = np.fft.fftfreq(N, 1 / N)
INVERSE = np.where(MODES == 0, 0, 1 / (1j * np.where(MODES == 0, 1, MODES)))
FLIP = (-np.arange(N)) % N
TOP, TAPER = 4.5, 1.6  # the integral over S ends smoothly between TAPER times its peak and TOP S0
GRID, POINTS = 500, 900
MOST = 21  # the highest harmonic nu that is an unknown

turn = lambda x: (x + 0.5) % 1 - 0.5
primitive = lambda f: np.fft.ifft(INVERSE * np.fft.fft(f, axis=-1), axis=-1)


class Center:
    """the center of a solve, from its powers 0..J of Y in v = u/(u + a): c = d(length)/dt at each S and angle"""

    def __init__(self, Y, a, w):
        self.a, self.w = a, w
        self.k = brentq(lambda k: law.power(k) - (np.abs(Y[0]) ** 2).sum() / 2 / w**2, 1e-5, 0.9999999)
        self.S0 = min(tail.action(self.k)[1], 0.5)  # at small A the closed form's S0 is far beyond the S that are read
        J, K = len(Y) - 1, Y.shape[1]
        y = 2 * (Y @ np.exp(1j * np.outer(THETA, 2 * np.arange(K) + 1)).T).real
        keep = np.abs(MODES) <= 2 * K
        low = lambda f: np.fft.ifft(np.fft.fft(f) * keep).real
        c, E = np.zeros((J + 2, N)), np.zeros((J + 1, N))
        c[0] = 1
        for k in range(J + 1):
            E[k] = low((y[: k + 1] * y[k::-1]).sum(0)) / 2
            cE = low((c[: k + 1] * E[k::-1]).sum(0))
            c[k + 1] = (a * cE / 2 + 2 * k * c[k] - (k - 1) * (c[k - 1] if k else 0)) / (k + 1)
        self.c, self.size, self.store = c[: J + 1], np.log(np.abs(c[: J + 1]).max(1) + 1e-300), {}

    def exact(self, S):
        """c at the angles omega ln|t|; the series is cut where its terms are smallest, since it diverges off a solution"""
        u = 2 * S / self.w**2
        lv, n = np.log(u / (u + self.a)), np.arange(len(self.c))
        cut = (self.size + n * lv[:, None]).argmin(1)
        W = np.exp(np.maximum(n * lv[:, None], -700))
        W[n > cut[:, None]] = 0
        return (W @ self.c)[:, FLIP]


def closed_length(k, S):
    """C(S) of the closed form"""
    B, S0 = tail.action(k)[:2]
    return np.sqrt(2 / (np.pi**2 * B)) * ellipk(-1 / np.expm1(4 * B * (S + S0)))


def next_order(w, S, nu):
    """ln of what the order-one factor e^S leaves out for the linear equations, where the jump of Y is exactly
    x^(1/2 - b) U(1/2 - b, 3/2, x) times its leading form, x = w^2/(4 S), b = -i nu w/2 (Kummer's function, step 3 of
    LADDER_LAW.md with one derivative more).  It is i S/w and smaller; the center's own part of this order is left out"""
    a, x = 0.5 + 0.5j * nu * w, w * w / (4 * S)
    term, total, last = np.ones(len(S), complex), np.ones(len(S), complex), np.full(len(S), np.inf)
    on = np.ones(len(S), bool)
    for n in range(40):
        term = term * (a + n) * (a - 0.5 + n) / (-(n + 1) * x)
        on &= np.abs(term) < last
        last = np.abs(term)
        total = total + np.where(on, term, 0)
    return np.conj(np.log(total)) - nu * nu * S


def mode(center, S, nu):
    """LA(S) and G(S, theta) of the solver's harmonic e^(i nu theta): the jump is the far part's leading form times
    exp(LA + G + i nu theta).  The formulas are those of `mode_factor` in sqrtlaw.py (notes/SQRTLAW.md) for any nu"""
    w, d, seen = center.w, center.S0 * 1e-3, {}

    def c(x):
        key = round(float((x - S)[0] / d))
        if key not in seen:
            seen[key] = center.exact(x)
        return seen[key]

    D = lambda f, x: (-f(x + 2 * d) + 8 * f(x + d) - 8 * f(x - d) + f(x - 2 * d)) / (12 * d)
    col = lambda f: f[:, None]
    C = lambda x: c(x).mean(1)
    g = lambda x: primitive(c(x) - col(C(x))).real
    m1 = lambda x: ((c(x) - col(C(x))) * D(g, x)).mean(1) / (2 * x)
    rg = lambda x: col(C(x) / (2 * x)) * g(x)
    v1 = lambda x: D(rg, x) + col(m1(x)) - col(1j * nu / x)
    t = lambda x: -v1(x) * col(x / C(x))
    h = lambda x: primitive(c(x) * t(x) + 2 * col(x) * v1(x) + 1j * nu)
    I = ((c(S) * t(S) ** 2).mean(1) + (c(S) * D(h, S)).mean(1)) / C(S)
    total = lambda f: cumulative_simpson(f, x=S, initial=0) + f[0] * S[0]
    LA = 2 * np.log(C(S)) - w * total(m1(S)) - total(I.real) + 1j * total(I.imag)
    LA = LA + w * w * total((C(S) ** 2 - closed_length(center.k, S) ** 2) / (4 * S**2))
    G = (-w * rg(S) - (h(S) if MUT == "conj" else np.conj(h(S))))[:, FLIP]
    return LA, -G if MUT == "conj" else 0 * G if MUT == "swing" else G


def read(center, rows, js, a):
    """S/S0 of each power's peak and z from the harmonics rows[j + 1] of Y; a is the scale of the solve's own v"""
    w, S0, K = center.w, center.S0, rows.shape[1]
    nus = range(1, min(2 * K, MOST + 1), 2)
    at = np.linspace(0.008, TOP, GRID) * S0
    x = np.log(2 * np.geomspace(0.02, TOP, POINTS) * S0 / (w * w * a))
    S = w * w * a * np.exp(x) / 2
    q = tail.jump(center.k, w, S) - np.log1p(np.exp(x))
    line = lambda f: np.interp(S, at, f.real) + 1j * np.interp(S, at, f.imag)
    factors = {}
    for nu in nus:
        if nu not in center.store:
            LA, G = mode(center, at, nu)
            LA = LA + (0 if MUT == "leading" else next_order(w, at, nu))
            center.store[nu] = LA, np.fft.fft(np.exp(G), axis=1) / N
        LA, F = center.store[nu]
        log = line(LA) - 1j * (nu - 1) * w * np.log(S / S0)
        factors[nu] = log, [[line(F[:, (s * m - nu) % N]) for m in range(1, 2 * K, 2)] for s in (1, -1)]
    peaks, out = [], []
    for j in js:
        p = q + (j + 1) * np.log1p(np.exp(-x))
        i = int(p.real.argmax())
        peaks.append(S[i] / S0)
        start = np.log(TAPER * S[i])
        s = np.clip((np.log(S) - start) / (np.log(TOP * S0) - start), 1e-9, 1 - 1e-9)
        window = 1 / (1 + np.exp(np.clip(1 / (1 - s) - 1 / s, -700, 700)))
        M = np.zeros((2 * K, 2 * len(nus)))
        for col, nu in enumerate(nus):
            log, (up, down) = factors[nu]
            if MUT == "real":
                e, up, down = np.exp(p - p[i].real + log[i]), [f[i] for f in up], [f[i] for f in down]
            else:
                e = np.exp(p - p[i].real + log - (log[i].real if nu > 1 else 0)) * window
            U, V = (np.array([np.trapezoid(e * f, x) for f in fs]) for fs in (up, down))
            for part, unit in enumerate((1, 1j)):
                v = unit * U + np.conj(unit * V)
                M[::2, 2 * col + part], M[1::2, 2 * col + part] = v.real, v.imag
        r = rows[j + 1] * np.exp(-p[i].real)
        y = np.empty(2 * K)
        y[::2], y[1::2] = r.real, r.imag
        scale = np.abs(M).max(0)
        z = np.linalg.lstsq(M / scale, y, rcond=1e-13)[0] / scale
        out.append(z[0] + 1j * z[1])
    return np.array(peaks), np.array(out)


def middle(z):
    """the median of ln z over the powers, and the scatter about it (1.48 times the median distance)"""
    l = np.log(z)
    l = l.real + 1j * np.unwrap(l.imag)
    m = np.median(l.real) + 1j * np.median(l.imag)
    return m, 1.4826 * np.median(np.abs(l.real - m.real)), 1.4826 * np.median(np.abs(l.imag - m.imag)) / 2 / np.pi


def write(name, rows):
    with open(f"{DATA}/{name}.csv", "w", newline="") as f:
        o = csv.DictWriter(f, rows[0], lineterminator="\n")
        o.writeheader()
        o.writerows(rows)


def table(name):
    with open(f"{DATA}/{name}.csv") as f:
        return list(csv.DictReader(f))


def powers(Y, a, center, floor=6.0, top=1.1, most=16):
    """up to `most` powers j with ln|Y_(j+1)| above floor that read S below top S0"""
    w, J = center.w, len(Y) - 2
    js = np.array([j for j in range(J, 40, -1) if np.log(abs(Y[j + 1, 0]) + 1e-300) > floor])
    S = tail.late(center.k, w, a, js, at=True, top=3 * center.S0)[1]
    js = js[S < top * center.S0]
    return js[np.unique(np.linspace(0, len(js) - 1, most).astype(int))] if len(js) else js


def solve_of(path):
    """Y at the powers 0..J + 1, the scale a and omega: from an NPZ of ladder_law_tail.py, or from a state
    w<omega>_a<alpha2>_J<J>_M<M>.txt.gz of tailfac.py with the last power's first harmonic in states.csv beside it"""
    if path.endswith(".npz"):
        z = np.load(path)
        return z["Y"], float(z["a"]), float(z["w"])
    import gzip

    with gzip.open(path, "rt") as f:
        t = f.read().split()
    M, J, a, w = int(t[0]), int(t[1]), float(t[2]), float(t[3])
    x = np.array(t[4:], float).reshape(J + 1, 2, (M + 1) // 2, 2)[:, 0]
    name = re.match(r"w(.+)_a(.+)_J(\d+)_M(\d+)\.txt\.gz", os.path.basename(path)).groups()
    with open(os.path.join(os.path.dirname(path), "states.csv")) as f:
        g = [r for r in csv.DictReader(f) if (r["omega"], r["alpha2"], r["J"], r["M"]) == name][-1]
    last = np.zeros(x.shape[1], complex)
    last[0] = complex(float(g["re_g"]), float(g["im_g"]))
    return np.vstack([x[:, :, 0] + 1j * x[:, :, 1], last]), a, w


def held_row(path):
    Y, a, w = solve_of(path)
    center = Center(Y[:-1], a, w)
    js = powers(Y, a, center)
    if len(js) < 5:
        return None
    s, v = read(center, Y, js, a)
    s, v = s[s < 1.3], v[s < 1.3]  # of the lowest powers the integral can have its peak at the end of the range
    m, pm, pm_turns = middle(v)
    k = center.k
    size, phase = tail.conditions(k, w)[1], tail.turns_over_tail(k, w)
    f = lambda x: f"{x:.6f}"
    return dict(
        omega=f(w), l=f(tail.ell(k, w)), k=f"{k:.8f}", alpha2=f((1 - k) / (1 + k)), J=len(Y) - 2, M=2 * Y.shape[1] - 1,
        S_over_S0_from=f"{s.min():.3f}", to=f"{s.max():.3f}", powers=len(s), ln_z=f"{m.real:.5f}",
        turns_z=f"{turn(m.imag / 2 / np.pi):.5f}", scatter_ln=f"{pm:.5f}", scatter_turns=f"{pm_turns:.5f}", size_condition=f(size),
        phase=f(phase), ln_K_far_left_in=f"{m.real - size:.5f}", turns_K_far_left_in=f"{turn(m.imag / 2 / np.pi - phase):.5f}",
    )  # fmt: skip


def held(paths):
    from multiprocessing import Pool

    with Pool(int(OPT.get("jobs", 2))) as pool:
        rows = [r for r in pool.imap(held_row, paths) if r]
    if "add" in OPT:
        name = lambda r: tuple(str(r[c]) for c in ("omega", "l", "J", "M"))
        rows += [r for r in table("near_part_held") if name(r) not in set(map(name, rows))]
    rows.sort(key=lambda r: (float(r["omega"]), float(r["l"]), int(r["M"]), int(r["J"])))
    for r in rows:
        print(*r.values())
    if "write" in OPT:
        write("near_part_held", rows)


def slopes(k, w):
    """rows l = size condition, n = phase; columns d/dk, d/domega"""
    cond = lambda k, w: np.array([tail.conditions(k, w)[1], tail.conditions(k, w)[0] / 2])
    hk, hw = 1e-3 * k, 1e-3 * w
    return np.array([(cond(k + hk, w) - cond(k - hk, w)) / 2 / hk, (cond(k, w + hw) - cond(k, w - hw)) / 2 / hw]).T


def tangent_row(job):
    from mpmath import mp

    path, log = job
    n, J = map(int, re.match(r"n(\d+)_J(\d+)\.log", os.path.basename(log)).groups())
    import ladder_climb as lc

    _, _, a, w, Y, _ = lc.read(path)
    center = Center(Y, a, w)
    if os.path.exists(f"{log}.scale"):
        a = float(open(f"{log}.scale").read())
    mp.dps = 60
    text = open(log).read()
    g = {m[1]: [mp.mpf(x) for x in m.groups()[1:]] for m in re.finditer(r"^tangent (\w+) (\S+) (\S+) (\S+)", text, re.M)}
    unit = max(abs(v[0]) + abs(v[1]) for v in g.values())
    K = max(len(m[1].split()) for m in re.finditer(r"^row \w+ \d+ (.*)$", text, re.M)) // 2
    rows = {name: np.zeros((J + 2, K), complex) for name in g}
    have = set()
    for name, v in g.items():
        rows[name][J + 1, 0] = complex(v[0] / unit, v[1] / unit)
    for m in re.finditer(r"^row (\w+) (\d+) (.*)$", text, re.M):
        x = np.array(m[3].split(), float).reshape(-1, 2) / float(unit)
        rows[m[1]][int(m[2]), : len(x)] = x[:, 0] + 1j * x[:, 1]
        have.add(int(m[2]) - 1)
    js = np.array([J] + sorted(have, reverse=True))
    size = np.array([math.log(abs(rows["A"][j + 1, 0]) + 1e-300) for j in js]) + float(mp.log(unit))
    S = tail.late(center.k, w, a, js, at=True, top=3 * center.S0)[1]
    js = js[(size > 6) & (S < 1.45 * center.S0)][:10]
    dz = {}
    for name in g:
        s, dz[name] = read(center, rows[name], js, a)
    k, h = center.k, 1e-4 * center.k
    dpower = (law.power(k + h) - law.power(k - h)) / 2 / h
    dk_dA, dk_dw = float(g["A"][2]) / w**2 / dpower, (float(g["omega"][2]) / w**2 - 2 * law.power(k) / w) / dpower
    zk = dz["A"] / dk_dA
    zw = dz["omega"] - dk_dw * zk
    inverse = np.linalg.inv(slopes(k, w))
    f = lambda x: f"{x:.6f}"
    out = dict(solution=n, omega=f(w), l=f(tail.ell(k, w)), k=f"{k:.8f}", J=J, powers=len(js), S_over_S0_from=f"{s.min():.3f}", to=f"{s.max():.3f}")
    for name, i, unit_ in (("l", 0, 1), ("n", 1, 2j * np.pi)):
        m, pm, pm_turns = middle(-(zk * inverse[0, i] + zw * inverse[1, i]) / unit_ * float(unit))
        out |= {f"ln_{name}": f"{m.real:.5f}", f"turns_{name}": f"{turn(m.imag / 2 / np.pi):.5f}"}
        out |= {f"scatter_ln_{name}": f"{pm:.5f}", f"scatter_turns_{name}": f"{pm_turns:.5f}"}
    return out


def tangent(states, logs):
    from multiprocessing import Pool

    files = sorted(f for f in os.listdir(logs) if re.match(r"n\d+_J\d+\.log$", f))
    jobs = [(f"{states}/{f.split('_')[0]}.txt", f"{logs}/{f}") for f in files]
    with Pool(int(OPT.get("jobs", 2))) as pool:
        rows = sorted(pool.map(tangent_row, jobs, chunksize=1), key=lambda r: (r["solution"], r["J"]))
    for r in rows:
        print(*r.values())
    if "write" in OPT:
        write("near_part_tangent", rows)


W0, A0 = 7.0, 0.89
NEAR = {
    "A": lambda w, k: [1, np.log(w / W0), 1 / w - 1 / W0, k, k * np.log(w / W0)],
    "B": lambda w, k: [1, np.log(w / W0), np.log(w / W0) ** 2, k, k * np.log(w / W0)],
    "C": lambda w, k: [1, np.log(w / W0), 1 / w - 1 / W0, k, k * np.log(w / W0), k * k],
    "flat": lambda w, k: [1, np.log(w / W0), 1 / w - 1 / W0],
}
BAR = 0.02  # of the step between neighboring solutions
FITS = (("A", 2), ("B", 2), ("C", 2), ("A", 1), ("B", 1))


def far_terms(w, a, degree):
    L, x = np.log(w / W0), a - A0
    return [L**i * x**j for j in range(degree + 1) for i in range(2 if j == 2 else 3)]


class Parts:
    """K and tau as smooth functions: ln K linear in the terms NEAR[form], ln tau a polynomial in ln omega and alpha^2"""

    def __init__(self, rows, form, degree):
        self.form, self.degree = form, degree
        w, k, a, size, phase, ln, t = (np.array([float(r[c]) for r in rows]) for c in
                                       ("omega", "k", "alpha2", "size_condition", "phase", "ln_z", "turns_z"))  # fmt: skip
        z, E = ln + 2j * np.pi * t, size + 2j * np.pi * phase
        near = np.array([NEAR[form](*p) for p in zip(w, k)])
        far = np.array([far_terms(*p, degree) for p in zip(w, a)])
        self.split = near.shape[1]

        def miss(x):
            c = x[::2] + 1j * x[1::2]
            one, two = far @ c[self.split :], near @ c[: self.split] + E
            big = np.maximum(np.maximum(one.real, two.real), z.real)
            d = np.exp(one - big) + np.exp(two - big) - np.exp(z - big)  # relative to the largest of the three
            return np.r_[d.real, d.imag] / 0.01

        c = np.zeros(self.split + far.shape[1], complex)
        c[:2] = 3.85 - 0.48j * np.pi, 2.3
        c[self.split : self.split + 2], c[self.split + 3] = (-4.05 - 0.11j * np.pi, -1 - 1j * np.pi), -9 - 1.5j
        x = np.empty(2 * len(c))
        x[::2], x[1::2] = c.real, c.imag
        f = least_squares(miss, x, x_scale="jac", max_nfev=5000)
        r = miss(f.x) * 0.01
        self.c, size_ = f.x[::2] + 1j * f.x[1::2], np.hypot(*r.reshape(2, -1))
        self.rms, self.worst, self.rows = float(np.sqrt(np.mean(r**2))), (float(size_.max()), rows[int(size_.argmax())]), len(rows)

    def ln_K(self, w, k):
        return complex(np.dot(NEAR[self.form](w, k), self.c[: self.split]))

    def ln_tau(self, w, a):
        return complex(np.dot(far_terms(w, A0 if MUT == "far" else a, self.degree), self.c[self.split :]))

    def solution(self, n):
        """omega and k of the n-th zero: equal sizes, and angles that differ by half a turn"""
        n = n + 0.5 if MUT == "label" else n

        def miss(v):
            k, w = float(np.exp(v[0])), float(v[1])
            c, d = tail.conditions(k, w), self.ln_K(w, k) - self.ln_tau(w, (1 - k) / (1 + k))
            return [d.real + c[1], c[0] / 2 + d.imag / 2 / np.pi - n + 1.5]

        v, _, ok, why = fsolve(miss, [np.log(0.22 / np.sqrt(n)), np.sqrt(2.2 * n + 17)], full_output=True)
        return (float(v[1]), float(np.exp(v[0]))) if ok == 1 else (np.nan, np.nan)


def chosen():
    """one row for each omega and shape: the most harmonics, then the most powers; 17 harmonics only below omega 5"""
    best = {}
    for r in table("near_part_held"):
        w, l, M = float(r["omega"]), float(r["l"]), int(r["M"])
        if (w > 5 and M < 21) or (l > 6.3 and M < 29) or float(r["alpha2"]) < 0.8:
            continue
        if any(abs(w - float(x)) < 0.02 for x in OPT.get("drop", "").split(",") if x):
            continue
        if not float(OPT.get("low", 0)) <= w <= float(OPT.get("high", 99)):
            continue
        key = round(w, 3), round(l, 3)
        if key not in best or (M, int(r["J"])) > (int(best[key]["M"]), int(best[key]["J"])):
            best[key] = r
    return list(best.values())


def solved():
    return {int(r["solution"]): (float(r["omega"]), float(r["k"])) for r in table("ladder_law_states")}


def five_fits():
    rows = chosen()
    fits = [Parts(rows, "flat" if MUT == "flat" else f, d) for f, d in FITS]
    w = [float(r["omega"]) for r in rows]
    print(f"{len(rows)} held rows, omega {min(w):.3f} to {max(w):.3f}; rms of the fits " + " ".join(f"{f.rms:.4f}" for f in fits))
    return rows, fits


def numbers(default):
    return [int(x) for x in OPT.get("n", default).split(",")]


def zeros(fits, ns):
    out = []
    for n in ns:
        v = np.array([f.solution(n) for f in fits])
        w, k = np.median(v, 0)
        out.append(dict(
            number=n, omega=f"{w:.5f}", omega_from=f"{v[:, 0].min():.5f}", omega_to=f"{v[:, 0].max():.5f}",
            Delta=f"{2 * np.pi / w:.6f}", k=f"{k:.6f}", fits=len(fits),
        ))  # fmt: skip
    return out


def against_solved(rows):
    """the rows of `zeros` with the solved values beside them, and the largest miss in steps"""
    true, worst = solved(), 0.0
    near = sorted(true)
    for r in rows:
        n, w = int(r["number"]), float(r["omega"])
        i = near.index(n)
        a, b = near[max(i - 1, 0)], near[min(i + 1, len(near) - 1)]
        step = (true[b][0] - true[a][0]) / (b - a)
        r |= dict(omega_solved=f"{true[n][0]:.5f}", k_solved=f"{true[n][1]:.6f}", miss_in_steps=f"{(w - true[n][0]) / step:+.4f}")
        r["period_miss_percent"] = f"{100 * (true[n][0] / w - 1):+.4f}"
        worst = max(worst, abs(float(r["miss_in_steps"])))
        print(*r.values())
    print(f"largest miss {worst:.4f} of a step between solutions (bar {BAR}): {'pass' if worst < BAR else 'FAIL'}")
    return int(not worst < BAR)


def balance():
    out = zeros(five_fits()[1], numbers("3,4,5,6,7,8,9,10,11,12,13,14,15,16,18,20,22,24,26,28,30,33"))
    bad = against_solved(out)
    if "write" in OPT:
        write("near_part_balance", out)
    return bad


def controls():
    global MUT
    ns = [int(r["number"]) for r in table("near_part_forecast")]
    rows = {n: dict(number=n) for n in ns}
    bad = 0
    for MUT in ("", "flat", "far", "label"):
        out = zeros(five_fits()[1], ns)
        inside = not against_solved(out)
        bad |= inside == bool(MUT)
        for r in out:
            rows[r["number"]][MUT or "true"] = r["miss_in_steps"]
    if "write" in OPT:
        write("near_part_controls", list(rows.values()))
    print("FAIL" if bad else "pass: every mutation misses the bar and the true fit does not")
    return int(bad)


def solutions():
    _, fits = five_fits()
    true, seen, out = solved(), {}, []
    for r in table("near_part_tangent"):
        seen.setdefault(int(r["solution"]), []).append(r)
    for n, rows in seen.items():
        w, k = true[n]
        alpha2 = lambda k: (1 - k) / (1 + k)
        ratio = lambda f, w, k: f.ln_K(w, k) - f.ln_tau(w, alpha2(k))
        inverse, h = np.linalg.inv(slopes(k, w)), 1e-3
        terms = []
        for f in fits:
            grad = [(ratio(f, w, k * (1 + h)) - ratio(f, w, k * (1 - h))) / (2 * h * k)]
            grad += [(ratio(f, w * (1 + h), k) - ratio(f, w * (1 - h), k)) / (2 * h * w)]
            terms.append([np.log(1 + grad @ inverse[:, 0]), np.log(1 + grad @ inverse[:, 1] / (2j * np.pi))])
        terms = np.median(np.real(terms), 0) + 1j * np.median(np.imag(terms), 0)
        r = max(rows, key=lambda r: int(r["powers"]) * 10000 + int(r["J"]))  # the most powers, then the highest J
        v = [float(r[f"ln_{c}"]) + 2j * np.pi * float(r[f"turns_{c}"]) - t for c, t in zip("ln", terms)]
        tau, c = sum(v) / 2, tail.conditions(k, w)
        held_ = [f.ln_tau(w, alpha2(k)) for f in fits] if w < 10 else []
        row = dict(
            solution=n, omega=f"{w:.6f}", l=f"{tail.ell(k, w):.4f}", k=f"{k:.6f}", J=r["J"], ln_tau=f"{tau.real:.4f}",
            turns_tau=f"{tau.imag / 2 / np.pi:.4f}", ln_K=f"{tau.real - c[1]:.4f}", turns_K=f"{turn(tau.imag / 2 / np.pi + 0.5 - c[0] / 2):.4f}",
            l_less_n_ln=f"{(v[0] - v[1]).real:+.4f}", l_less_n_turns=f"{(v[0] - v[1]).imag / 2 / np.pi:+.4f}",
            ln_tau_held=f"{np.median(np.real(held_)):.4f}" if held_ else "",
            turns_tau_held=f"{np.median(np.imag(held_)) / 2 / np.pi:.4f}" if held_ else "",
        )  # fmt: skip
        out.append(row)
        print(*row.values())
    if "write" in OPT:
        write("near_part_solutions", out)
    return 0


FORMS = {
    "omega alone, p = 3/2": lambda w, k: (1.5 * np.log(w), [w**0, 1 / w]),
    "omega alone, p = 2": lambda w, k: (2 * np.log(w), [w**0, 1 / w**2]),
    "p ln w": lambda w, k: (0 * w, [w**0, np.log(w)]),
    "p ln w, k/w": lambda w, k: (0 * w, [w**0, np.log(w), k / w]),
    "p ln w, k, k/w": lambda w, k: (0 * w, [w**0, np.log(w), k, k / w]),
    "p ln w, l": lambda w, k: (0 * w, [w**0, np.log(w), np.log(2 * w / np.arctanh(k))]),
    "p ln w, l, l ln w": lambda w, k: (0 * w, [w**0, np.log(w), np.log(2 * w / np.arctanh(k)), np.log(2 * w / np.arctanh(k)) * np.log(w)]),
}
ANGLES = {
    "constant": lambda w, k: (0 * w, [w**0]),
    "k": lambda w, k: (0 * w, [w**0, k]),
    "1/w^2, k": lambda w, k: (0 * w, [w**0, 1 / w**2, k]),
    "1/w^2, l": lambda w, k: (0 * w, [w**0, 1 / w**2, np.log(2 * w / np.arctanh(k))]),
}


def near_rows(rows, fits):
    """omega, k, ln|K| and its angle in turns at each held row where the far part is at most 0.4 of the near one"""
    out = []
    for r in rows:
        w, k, a = (float(r[c]) for c in ("omega", "k", "alpha2"))
        E, z = (float(r[x]) + 2j * np.pi * float(r[y]) for x, y in (("size_condition", "phase"), ("ln_z", "turns_z")))
        v = [f.ln_tau(w, a) for f in fits]
        tau = np.median(np.real(v)) + 1j * np.median(np.imag(v))
        K = np.log(1 - np.exp(tau - z)) + z - E
        if tau.real - E.real - K.real < math.log(0.4):
            out.append((w, k, K.real, (K.imag / 2 / np.pi + 0.9) % 1 - 0.9))
    return np.array(out)


def forms():
    import la

    rows, fits = five_fits()
    P = near_rows(rows, fits)
    S = [[float(r[c]) for c in ("solution", "omega", "k", "ln_K", "turns_K")] for r in table("near_part_solutions")]
    S = np.array(S)
    out = []
    for what, col, tried in (("ln|K|", 2, FORMS), ("turns of K", 3, ANGLES)):
        for name, form in tried.items():
            known, basis = form(P[:, 0], P[:, 1])
            A = np.array(basis).T
            scale = np.abs(A).max(0)
            c = la.lstsq(A / scale, P[:, col] - known, cov=False).x / scale
            left = P[:, col] - known - A @ c
            known, basis = form(S[:, 1], S[:, 2])
            miss = np.array(basis).T @ c + known - S[:, col + 1]
            out.append({"of": what, "form": name, "constants": " ".join(f"{v:.4f}" for v in c), "rows": len(P),
                        "rms": f"{np.sqrt(np.mean(left**2)):.4f}"} | {f"miss_at_{int(n)}": f"{m:+.4f}" for n, m in zip(S[:, 0], miss)})  # fmt: skip
            print(*out[-1].values(), sep="  ")
    if "write" in OPT:
        write("near_part_forms", out)
        ell = lambda w, k: np.log(2 * w / np.arctanh(k))
        order = P[np.lexsort((P[:, 1], P[:, 0]))]
        write("near_part_K", [dict(omega=f"{w:.6f}", l=f"{ell(w, k):.4f}", k=f"{k:.6f}", ln_K=f"{a:.4f}", turns_K=f"{b:.4f}") for w, k, a, b in order])
    return 0


def third():
    rows = chosen()
    w, k, a, size, phase, ln, t = (np.array([float(r[c]) for r in rows]) for c in
                                   ("omega", "k", "alpha2", "size_condition", "phase", "ln_z", "turns_z"))  # fmt: skip
    z = np.exp(ln + 2j * np.pi * t)
    zigzag = np.array([tail.zigzag(*p) for p in zip(k, w)])
    bad = 0
    for form, degree in FITS[:3]:
        f = Parts(rows, form, degree)
        tau = np.exp([f.ln_tau(*p) for p in zip(w, a)])
        near = np.exp(np.array([f.ln_K(*p) for p in zip(w, k)]))
        source, other = near * np.exp(size + 2j * np.pi * phase), near * np.exp(size + zigzag[:, 0] + 1j * (2 * np.pi * phase - zigzag[:, 1]))
        big = np.maximum(np.maximum(abs(tau), abs(source)), abs(z))
        at = int(np.argmin(abs(w - 7.9626) + abs(a - 0.8957)))  # the share of tau is given here
        unit = abs(other[at] / tau[at])
        y = (z - tau - source) / big + (other / unit / 3 / big if MUT == "plant" else 0)
        terms = [np.array([NEAR[form](*p) for p in zip(w, k)]) * source[:, None], np.array([far_terms(*p, degree) for p in zip(w, a)]) * tau[:, None]]
        A = np.hstack([*terms, (other / unit)[:, None]]) / big[:, None]
        R, Y = np.block([[A.real, -A.imag], [A.imag, A.real]]), np.r_[y.real, y.imag]
        scale, n = np.abs(R).max(0), A.shape[1]
        x = np.linalg.lstsq(R / scale, Y, rcond=1e-12)[0]
        spread = np.sqrt(np.diag(np.linalg.pinv((R / scale).T @ (R / scale))) * np.sum((Y - R @ (x / scale)) ** 2) / (len(Y) - 2 * n))
        share = (x[n - 1] + 1j * x[2 * n - 1]) / scale[n - 1]
        error = spread[n - 1] / scale[n - 1]
        bad |= abs(share) > 0.15
        print(f"{form}: the part from S1 is {abs(share):.3f} of tau at omega {w[at]:.3f}, alpha^2 {a[at]:.3f} (error of the fit {error:.3f}), "
              f"its amplitude {abs(share) / unit:.1e} of K; bar 0.15")  # fmt: skip
    return int(bad)


def check(path):
    """z = 1 for the linear equations, and z of a held solve one number over its powers"""
    bad = 0
    w, a, J, A = 6.0, 0.012, 130, 1e-3
    Y = np.zeros((J + 2, 9), complex)
    y, z = [1 + 0j], []
    for k in range(J + 1):
        z.append((1 + 2 * k + 1j * w) * y[k] - (2 * (k - 1) * y[k - 1] if k else 0))
        b = (2 + 2 * k + 1j * w) * z[k] - (2 * (k - 1) * z[k - 1] if k else 0)
        y.append((a * b / 2 + 2 * k * y[k] - ((k - 1) * y[k - 1] if k else 0)) / (k + 1))
    Y[:, 0] = A * w * np.array(y)
    center = Center(Y[:-1], a, w)
    js = np.array([j for j in range(J, J - 40, -8)])
    s, v = read(center, Y, js, a)
    miss = np.abs(v - 1).max()
    bad |= miss > 2e-3
    print(f"linear equations: S/S0 {s.min():.3f} to {s.max():.3f}, z off 1 by at most {miss:.1e} (bound 2e-3)")
    z = np.load(path)
    Y, a, w = z["Y"], float(z["a"]), float(z["w"])
    center = Center(Y[:-1], a, w)
    js = powers(Y, a, center)
    s, v = read(center, Y, js, a)
    m, pm, pm_turns = middle(v)
    l = np.log(v)
    wide = float(np.percentile(np.abs(l.real - m.real), 80))
    bad |= wide > 0.025
    print(f"held solve: S/S0 {s.min():.2f} to {s.max():.2f}, ln|z| {m.real:.4f}, four fifths of {len(js)} powers within {wide:.4f} (bound 0.025)")
    print("FAIL" if bad else "pass")
    return int(bad)


def main():
    a = [x for x in ARGS if not x.startswith("--")]
    if a[:1] == ["held"] and len(a) > 1:
        return held(a[1:])
    if a[:1] == ["tangent"] and len(a) == 3:
        return tangent(a[1], a[2])
    if a == ["fit"]:
        f = Parts(chosen(), OPT.get("form", "A"), int(OPT.get("degree", 2)))
        print(f"{f.rows} rows, rms {f.rms:.4f}, worst {f.worst[0]:.4f} at omega {f.worst[1]['omega']} l {f.worst[1]['l']}")
        print("K  ", np.round(f.c[: f.split], 4), "\ntau", np.round(f.c[f.split :], 4))
        return 0
    if a == ["balance"] and MUT in ("", "flat", "far", "label"):
        return balance()
    if a == ["forecast"] and {"n", "to"} <= OPT.keys():
        rows = zeros(five_fits()[1], numbers(""))
        for r in rows:
            print(*r.values())
        return write(f"near_part_forecast_{OPT['to']}", rows)
    if a == ["score"]:
        return against_solved(table("near_part_forecast" + (f"_{OPT['of']}" if "of" in OPT else "")))
    if a == ["controls"]:
        return controls()
    if a == ["solutions"]:
        return solutions()
    if a == ["forms"]:
        return forms()
    if a == ["third"] and MUT in ("", "plant"):
        return third()
    if a[:1] == ["check"] and len(a) == 2 and MUT in ("", "swing", "conj", "real", "leading"):
        return check(a[1])
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
