#!/usr/bin/env python3
"""Is the gain of the loop one? C of notes/REST_LENGTH.md at many D and solutions, without and with the core's wave passing the later reversals (#1326).

Run from the repository's root as `python3 solver/newmath/rest_gain.py CMD`. A CMD exits 1 when a bar is missed, and each --mutate= must exit 1.

  list                                               the states read, one per line
  one  DIR K D PATH [--mutate=mass|period]           C of one state, both readings, one json line on stdout. PATH is relative to DIR
  table ROWS                                         rest_gain.csv from the rows of the normal run and the mass run in ROWS, and the tables and the score of the forecast
  check DIR ROWS [--mutate=plant|line|place|flowshift]         D 4 solution 4 against the stored values of rest_length.py, the factor against the review's, the planted case
                                                     (plant: the scale not carried into the slope; line, place: the review's controls), the controls mass, period
                                                     (ROWS holds their runs), quarter (C times i) and the flow-state reader against the .rts rows (flowshift: its L constant moved by 0.1)

A: the steady self-similar core of the center's rate, read along ln(r/T) = 0.6 and 1.0 (rest_length.py `table`, for any D from the center's path of the state).
Flow-solver states (.txt, solutions 5 and 6) are read by `FlowRest` for reading A only; it needs the flow_period binary (FLOW_PERIOD_BIN).
S: the solved leftover field along curves of depth 0.3, 0.4, 0.5 (rest_length.py `solved`). DIR is the directory of the second raw repository."""
import csv
import json
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")
CSV = os.path.join(HERE, "rest_gain.csv")
FIELDS = ["D", "solution", "reading", "size", "turns", "spread", "h", "state"]

argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import rest_length as rl  # noqa: E402
sys.argv = argv
import rest_length_review as rr  # noqa: E402
rw, pc = rl.rw, rl.pc
WINDOWS = ((0.1, 0.5), (0.05, 0.3), (0.2, 0.5), (0.3, 0.6), (0.1, 0.7))
FACTORS = {}


def core_factor(D, F, m2=None):
    """the review's factor (rest_length_review.core_factor), with m^2 = m2 for the control that takes another mass"""
    if m2 is None:
        return rr.core_factor(D, F)
    import mpmath as mp
    n, a = D - 2, rr.geometry(D)[1]
    m = mp.sqrt(m2)
    g = mp.polyroots([F * F - 1, n * F * F, 2 * n * F * F])
    for root in g:
        ch, sh = root / (mp.sqrt(n) * F) / m, (mp.mpf(n) / 2 + root) / mp.sqrt(n) / m
        q = mp.log(ch + sh)
        if mp.im(q) < 0:
            break
    out = mp.mpc(1)
    for i in range(60):
        k = m * mp.cosh(q + a + 2 * a * i)
        out /= mp.exp(mp.loggamma(1 + k) + mp.loggamma(k) - 2 * mp.loggamma(0.5 + k)) * (k - rr.LINE) / (k + rr.LINE)
        if abs(k) > 1e9:
            break
    return complex(out)


def factor_at(D, F, m2=None):
    """the factor at one F; the oscillating tail needs F^2 (8 - n) > 8, below it the factor is that at the edge"""
    n = D - 2
    lo = math.sqrt(8 / (8 - n)) + 0.005 if n < 8 else 1.0
    try:
        return core_factor(D, max(F, lo), m2)
    except SystemExit:
        return core_factor(D, lo + 0.05, m2)


def factor_grid(D, m2=None):
    """the factor on a grid of F for D, as a function of F for the integral (complex, interpolated in size and turns)"""
    key = (round(D, 6), m2)
    if key not in FACTORS:
        Fs = np.linspace(1.15, 3.2, 42)
        v = np.array([factor_at(D, F, m2) for F in Fs])
        FACTORS[key] = (Fs, np.log(np.abs(v)), np.unwrap(np.angle(v)))
    Fs, lg, ph = FACTORS[key]
    return lambda F: np.exp(np.interp(F, Fs, lg) + 1j * np.interp(F, Fs, ph))

S4LOW, LOW4, QUIET, HID, W2 = ("I1326-s4low-win2/walk/", "I1326-low4-mm5/s4walk/", "I1326-quiet-mm5/", "I1335-hidring-macm3/states/rt/", "I1335-waves2-surface/s3states/")
REPOS = {"raw": "choptuik-large-d-raw", "raw2": "choptuik-large-d-raw2", "raw3": "choptuik-large-d-raw3"}
LOWD, MODES = "raw:I1326-lowd-mm5/rt/rtwalk/", "raw:I1328-modes-"
STATES = [(4, 3.5, S4LOW + "M160/3.5.rts"), (4, 3.7, S4LOW + "M160/3.7.rts"), (4, 3.9, LOW4 + "fine128b/3.9.rts"), (4, 4.0, QUIET + "s4_D4_M192.rts"),
          (4, 4.1, LOW4 + "fine128b/4.1.rts"), (4, 4.3, LOW4 + "fine128b/4.3.rts"), (4, 4.5, LOW4 + "fine128b/4.5.rts"), (4, 4.7, LOW4 + "M128/4.7.rts"),
          (4, 5.0, LOW4 + "M128/5.rts"), (4, 5.0, "I1326-fourth-checks-mm5/s4/fine128/5.rts"),
          (3, 3.5, HID + "s3_3.5.rts"), (3, 3.5, LOWD + "M192_oldnodes/3.5.rts"), (3, 3.7, LOWD + "M192_oldnodes/3.7.rts"), (3, 3.9, HID + "s3_3.9.rts"),
          (3, 3.9, LOWD + "s3/M96/3.9.rts"), (3, 4.0, QUIET + "s3_D4_M128.rts"), (3, 4.1, W2 + "s3_D4.1.rts"), (3, 4.1, LOWD + "s3/fine96/4.1.rts"),
          (3, 4.5, W2 + "s3_D4.5.rts"), (3, 4.5, "I1326-third96-mm5/4.5.rts"), (3, 4.7, W2 + "s3_D4.7.rts"), (3, 4.7, "I1326-third96-mm5/s3/fine96/4.7.rts"),
          (3, 5.0, W2 + "s3_D5.rts"), (3, 5.0, "I1326-third96-mm5/s3/fine96/5.rts"),
          (2, 4.0, QUIET + "s2_D4_M96.rts"), (2, 5.0, "I1326-whole-d-dh170/at/s2_D5_M96.rts"),
          (1, 3.5, "I1326-split-mm5/in/3.5.rts"), (1, 3.7, MODES + "sprite3/highm15_D3.7000_M256_o96.rts"), (1, 3.9, HID + "D3.9.rts"),
          (1, 4.0, QUIET + "s1_D4_M48.rts"), (1, 4.0, MODES + "dh170/st/d4_M96.rts"), (1, 5.0, MODES + "sprite3/f_m64_D5.0000_o48.rts")]
FL, FL6, FL3 = ("raw2:I1326-flow-low-mm5/sol/", "raw2:I1326-flow6-mm5/", "raw2:I1326-five_low-dh370/sol/")
# flow-solver states (.txt), the center's path from FlowRest: the conversion is tested on the first three, whose .rts rows are above
FLOWSTATES = [(3, 4.0, FL + "s3_4_G2.txt"), (3, 4.0, FL + "s3_4_G3.txt"), (4, 4.5, FL + "w4_4.5.txt"), (4, 4.7, FL + "w4_4.7.txt"),
              (5, 3.5, FL3 + "w5_3.5_G2.txt"), (5, 3.7, FL3 + "w5_3.7_G2.txt"), (5, 3.9, FL3 + "w5_3.9_G2.txt"), (5, 4.0, FL + "s5_4_G2.txt"), (5, 4.1, FL + "w5_4.1.txt"),
              (5, 4.3, FL + "s5_4.3_G2.txt"), (5, 4.5, FL + "s5_4.5_G2.txt"), (5, 4.7, FL + "w5_4.7.txt"),
              (6, 3.85, "raw3:I1326-sixdown-dh170/sol/s6_3.85_G1.txt"), (6, 3.9, "raw3:I1326-sixdown-dh170/sol/s6_3.9_G1.txt"), (6, 4.0, FL6 + "sol/s6_4_G2.txt"),
              (6, 4.1, FL6 + "walk/s6_4.1.txt"), (6, 4.3, FL6 + "walk/s6_4.3.txt"), (6, 4.5, FL6 + "sol/s6_4.5_G2.txt"), (6, 4.7, FL6 + "walk/s6_4.7.txt")]


def resolve(root, path, cache):
    """the path of a state relative to DIR (the folder that holds the clones): raw: is the first data repository, whose clone on this machine is old, so a
    file it lacks is read from its origin/main with git show into `cache`"""
    repo, _, rest = path.partition(":") if ":" in path else ("raw2", "", path)
    base = os.path.join(root, REPOS[repo])
    if os.path.exists(os.path.join(base, rest)):
        return os.path.join(base, rest)
    out = os.path.join(cache, rest.replace("/", "_"))
    if not os.path.exists(out):
        os.makedirs(cache, exist_ok=True)
        with open(out, "wb") as f:
            subprocess.run(["git", "-C", base, "show", "origin/main:" + rest], stdout=f, check=True)
    return out


FLOWBIN = os.environ.get("FLOW_PERIOD_BIN", os.path.join(HERE, "flow_period", "target", "release", "flow_period"))


class FlowRest:
    """the center's rest of a flow solution (solver/newmath/flow_period, a .txt file) in the form steady() reads: n, s, h, D and `path` = (f, L, F), with
    f = sqrt2 |phi| at the center rising, L = ln(time left) less `fixed`, F = -df/dL. The clock x is the flow's s = -ln R. Time left: T e^s = int_0^inf 2 e^(-y) / g1(s + y) dy
    (du/ds = 2R/g1, flow_period.py center). phi on the cone at each piece from the ray's H, (n/2) int_0^1 H X^(n/2-1) dX. `fixed` = ln R + up sqrt2 phi_cone + h s/2
    at the largest cone gradient, as rest_length.center has it (on the cone X = -T)."""
    NX = 8192

    def cone_phi(self, X, H, b, xs, x1):
        """phi at X = 1 of the ray, (n/2) int_0^1 H X^(n/2 - 1) dX: the nodes to the last one (spline), then the series in ln X"""
        from scipy.interpolate import CubicSpline
        a = self.n / 2
        sp = CubicSpline(X, H)
        v = np.linspace(0, X[-1] ** a, 40001)  # v = X^a, so that X^(a - 1) dX = dv / a
        y = sp(v ** (1 / a))
        first = (v[1] - v[0]) / 3 * (y[0] + y[-1] + 4 * y[1:-1:2].sum() + 2 * y[2:-1:2].sum()) / a
        u, wgt = np.polynomial.legendre.leggauss(24)
        lo = math.log(X[-1])
        yy = lo / 2 * (1 - u)
        ser = sum(bk * (yy / xs) ** k for k, bk in enumerate(b))
        second = (-lo / 2) * np.sum(wgt * ser * np.exp(a * yy))
        return a * (first + second)

    def __init__(self, path):
        from scipy.interpolate import make_interp_spline
        head = open(path).read(400).split("\n")
        self.D, self.h, S = float(head[1].split()[0]) + 2, float(head[2].split()[0]), int(head[2].split()[2])
        self.n, self.k = self.D - 2, None
        self.s, h, n = math.sqrt(self.n + 1), self.h, self.NX
        lines = open(path).read().split("\n")
        K = int(lines[3].split()[8])
        spec = lines[3].split()
        H1, at, grids = [], 4, {}
        for _ in range(S):
            jj, count = (int(v) for v in lines[at].split())
            if jj not in grids:
                g = subprocess.run([FLOWBIN, "grid", f"d={self.D!r}", f"j={jj}"] + [f"{a}={b}" for a, b in zip(("n0", "nn", "nf", "jn", "wn", "wf", "x1", "xs", "k"), spec)],
                                   capture_output=True, text=True, check=True).stdout.split("\n")
                grids[jj] = np.array([float(v) for v in g[2:] if v])
            X = grids[jj]
            v = np.array([float(lines[at + 1 + i].split()[0]) for i in range(count)])
            assert len(X) + K + 1 == count
            H1.append(self.cone_phi(X, v[:len(X)], v[len(X):], float(spec[7]), float(spec[6])))
            at += count + 1
        H1 = np.array(H1)
        t = np.array([[float(v) for v in r.split()] for r in subprocess.run([FLOWBIN, "track", path], capture_output=True, text=True, check=True).stdout.split("\n") if r])
        sg, p, g1 = t[:, 0], t[:, 1], t[:, 2]
        x = np.arange(n) * h / n
        ext = lambda f, sg_: make_interp_spline(np.r_[sg - h, sg, sg + h, 2 * h], np.r_[sg_ * f, f, sg_ * f, f[0]], k=5)  # noqa: E731
        a = ext(2 / g1, 1)(x)
        k = np.fft.fftfreq(n, 1 / n) * 2 * math.pi / h
        Te = np.fft.ifft(np.fft.fft(a) / (1 - 1j * k)).real
        F = -math.sqrt(2) * ext(p, -1)(x) * Te
        lnT = np.log(Te) - x
        dlnT = np.gradient(lnT, x)
        df = F * dlnT
        I = np.r_[0, np.cumsum(0.5 * (df[1:] + df[:-1]) * np.diff(x))]
        Ih = I[-1] + 0.5 * (df[-1] + (-df[0])) * (h / n)
        f = I - Ih / 2
        Hs = np.r_[H1, -H1]
        m = len(Hs)
        c = np.fft.fft(Hs) / m
        w = np.fft.fftfreq(m, 1 / m) * math.pi / h
        cone = lambda sv: math.sqrt(2) * (np.exp(1j * np.outer(np.atleast_1d(sv), w)) @ c).real  # noqa: E731
        K2 = 6
        S_ = np.concatenate([x + j * h for j in range(-1, K2)])
        sgn = np.concatenate([np.full(n, (-1.0) ** j) for j in range(-1, K2)])
        lnTx = np.concatenate([lnT - j * h for j in range(-1, K2)])
        fx, Fx = sgn * np.tile(f, K2 + 1), sgn * np.tile(F, K2 + 1)
        cn = cone(S_)
        g = np.gradient(cn, S_)
        win = np.where((S_ > 0.4 * h) & (S_ < 1.6 * h))[0]
        i = win[np.argmax(np.abs(g[win]))]
        up = np.sign(g[i])
        fixed = -S_[i] + up * cn[i] + h * self.s / 2 + (0.1 if MUT == "flowshift" else 0.0)
        L, ff = lnTx - fixed, up * fx
        Fr = -np.gradient(ff, L)
        ends = np.where(np.diff(np.sign(Fr)) != 0)[0]
        aa, bb = min(((u + 1, v) for u, v in zip(ends, ends[1:]) if ff[v] > ff[u]), key=lambda ab: abs(L[ab[0]] + self.s * ff[ab[1]] - h / 2))
        self.H1 = H1
        self.path = ff[aa:bb + 1], L[aa:bb + 1], Fr[aa:bb + 1]
        self.fixed, self.up, self.cone_at = fixed, up, (S_[i], cn[i])


def turns(v):
    return float(np.angle(v) / 2 / math.pi)


def pars(R):
    """mass (the control replaces m^2 by 2)"""
    return (2.0 if MUT == "mass" else None), 0


def path_of(R):
    """the center's rest as rest_length.center gives it: half period, size, field f, ln(time left) L, rate F"""
    f, L, F = R.path
    return dict(h=R.h * (1.05 if MUT == "period" else 1), A=float(f[-1]), f=f, L=L, F=F)


def steady(R, z):
    """left over right side for the steady core of the center's rate, at ln(r/T) = z, any D"""
    from scipy.interpolate import RectBivariateSpline
    n, s, h, D = R.n, R.s, path_of(R)["h"], R.D
    c = path_of(R)
    key = round(D, 6)
    if key not in TAILS:
        a, b = np.round(np.arange(1.1, 8, 0.02), 2), np.linspace(-0.6, 4, 231)
        TAILS[key] = RectBivariateSpline(a, b, np.array([rw.phi_tail(n, np.full(b.size, v), b) for v in a]))
    share, x = (c["L"][0] - c["L"]) / (c["L"][0] - c["L"][-1]), np.linspace(0.04, 0.7, 160)
    L, f, F = (np.interp(x, share, c[u]) for u in "LfF")
    rn = math.sqrt(n)
    X, T = rn * (L + z), rn * f + h * rn / 2 * s
    i = (X < 0) & (X * X > 1.02 * T * T + 1)
    y, y1 = TAILS[key].ev(np.clip(F[i], 1.1, 7.9), z), TAILS[key].ev(np.clip(F[i], 1.1, 7.9), z, dy=1)
    y, y1 = y * PLANT, y1 * (1 if MUT == 'plant' else PLANT)
    E = np.exp(rn * X[i] / 2)
    mass, q = pars(R)
    cum = rl.flux(D, h, X[i], T[i], y * E, (y1 / rn + y * rn / 2) * E, mass, q)
    tgt = rl.target(D, h)
    inside = np.sum(np.diff(np.r_[0, cum]) * factor_grid(D, 2.0 if MUT == "mass" else None)(F[i])) / tgt
    return cum[-1] / tgt, inside, c


def mean_rate(c, lo, hi):
    """the mean of F over the share lo to hi of the rest"""
    share = (c["L"][0] - c["L"]) / (c["L"][0] - c["L"][-1])
    x = np.linspace(lo, hi, 400)
    return float(np.mean(np.interp(x, share, c["F"])))


TAILS = {}
PLANT = 1.0


def solved(R):
    mass, q = pars(R)
    h, out = R.h * (1.05 if MUT == "period" else 1), []
    fac = 1 / rl.target(R.D, h)
    for depth in (0.3, 0.4, 0.5):
        near, t, got = [min(R.nodes, key=lambda v, p=p: abs(v - depth - p)) for p in (-0.02, 0, 0.02)], np.linspace(-2 * np.pi, 4 * np.pi, 6001), []
        for x in near:
            X, T, y, g = R.line(x, t)
            a, b = R.dist(X, T)
            i = (a > 1) & (b > 1) & (X < 0) & (X * X > T * T) & (np.gradient(g) > 0)
            got.append((X[i], T[i], R.left(y[i], a[i], b[i]) * np.exp(math.sqrt(R.n) * X[i] / 2)))
        T = np.linspace(max(g[1].min() for g in got) + 0.05, min(g[1].max() for g in got) - 0.05, 500)
        X, P = (np.array([np.interp(T, g[1], g[i]) for g in got]) for i in (0, 2))
        out.append(rl.flux(R.D, h, X[1], T, P[1], (P[2] - P[0]) / (X[2] - X[0]), mass, q)[-1] * fac)
    return out


def one(directory, k, D, full, path):
    flow = full.endswith(".txt")
    R = FlowRest(full) if flow else rw.Rest(directory, (k, D), full)
    assert abs(R.D - D) < 1e-6
    rows = []
    st = [steady(R, z) for z in (0.6, 1.0)]
    A, A2, c = [v[0] for v in st], [v[1] for v in st], st[0][2]
    for name, v in (("A", A), ("A2", A2)) + (() if flow else (("S", solved(R)),)):
        m = complex(np.mean(v))
        rows.append(dict(D=D, solution=k, reading=name, size=abs(m), turns=turns(m), spread=float(max(map(abs, v)) / min(map(abs, v)) - 1), h=R.h, state=path,
                         F={f"{a}-{b}": mean_rate(c, a, b) for a, b in WINDOWS}))
    return rows


CONTROLS = ("mass", "period")
PREVIEW = (4.0, 4.5, 5.0)
D4 = 0.602 * np.exp(2j * math.pi * 0.263)
BAR = dict(size=(0.59, 0.03), turns=(0.04, 0.03))
CSV_FIELDS = ["D", "solution", "state", "primary", "reading", "how", "window", "size", "turns", "spread", "h"]


def read_rows(rows, mut=""):
    out = []
    for f in sorted(os.listdir(rows)):
        if f.endswith(".jsonl") and (f.endswith("_" + mut + ".jsonl") if mut else not any(f.endswith("_" + c + ".jsonl") for c in CONTROLS)):
            out += [json.loads(line) for line in open(os.path.join(rows, f)) if line.strip()]
    return out


def unit(r):
    return r["size"] * np.exp(2j * math.pi * r["turns"])


def variants(rows):
    """every way C is taken, as dicts of the csv; `how`: none; factor (the review's factor at the mean F of the window, applied to C); d4 (the factor
    of D 4 at F 2, 0.602 at +0.263 of a turn, at every D); mass2 (C and factor with m^2 = 2); otherF (the mean F of the other solution at the same D);
    inside (the factor inside the integral at the F of each moment: reading A2 of `one`)"""
    N = read_rows(rows)
    M = {(r["solution"], r["D"], r["reading"], r["state"]): r for r in read_rows(rows, "mass")}
    first = {}
    for k, D, path in STATES + FLOWSTATES:
        first.setdefault((k, D), path)
    Fof = {(r["solution"], r["D"]): r["F"] for r in N if r["state"] == first.get((r["solution"], r["D"]))}
    out = []

    def add(r, how, window, z):
        out.append(dict(D=r["D"], solution=r["solution"], state=r["state"], primary=int(first[(r["solution"], r["D"])] == r["state"]), reading=r["reading"],
                        how=how, window=window, size=abs(z), turns=float(np.angle(z) / 2 / math.pi), spread=r["spread"], h=r["h"]))

    for r in sorted(N, key=lambda r: (r["D"], r["solution"], r["reading"], r["state"])):
        if r["reading"] == "A2":
            add(dict(r, reading="A"), "inside", "moment", unit(r))
            continue
        C, D = unit(r), r["D"]
        add(r, "none", "", C)
        for w, F in r["F"].items():
            add(r, "factor", w, C * factor_at(D, F))
        F0 = r["F"]["0.1-0.5"]
        add(r, "d4", "", C * D4)
        m = M.get((r["solution"], D, r["reading"], r["state"]))
        if m:
            add(r, "mass2", "0.1-0.5", unit(m) * factor_at(D, F0, 2.0))
        other = Fof.get((7 - r["solution"], D))
        if other and r["solution"] in (3, 4):
            add(r, "otherF", "0.1-0.5", C * factor_at(D, other["0.1-0.5"]))
    return out


def table(rows):
    V = variants(rows)
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, CSV_FIELDS, lineterminator="\n")
        w.writeheader()
        for r in V:
            w.writerow({k: (f"{r[k]:.5g}" if isinstance(r[k], float) and k != "h" else r[k]) for k in CSV_FIELDS})
    return V


def pick(V, k, reading, how, window=""):
    return {v["D"]: v for v in V if v["primary"] and v["solution"] == k and v["reading"] == reading and v["how"] == how and v["window"] == window}


def report(V):
    """the columns as tables, and the score of the forecast at the D that were not in the preview"""
    for k in (4, 3):
        for reading in ("A", "S"):
            cols = [("C", pick(V, k, reading, "none")), ("x factor", pick(V, k, reading, "factor", "0.1-0.5")), ("D 4 factor", pick(V, k, reading, "d4")),
                    ("mass 2", pick(V, k, reading, "mass2", "0.1-0.5")), ("other F", pick(V, k, reading, "otherF", "0.1-0.5"))]
            if reading == "A":
                cols.append(("inside", pick(V, k, reading, "inside", "moment")))
            print(f"\nsolution {k}, reading {reading}: size at turns\n\n| D | " + " | ".join(c for c, _ in cols) + " |\n|" + "---|" * (len(cols) + 1))
            for D in sorted(cols[0][1]):
                print(f"| {D:g} | " + " | ".join(f"{d[D]['size']:.3f} at {d[D]['turns']:+.3f}" if D in d else "" for _, d in cols) + " |")
    print("\nscore of the forecast 0.59 +- 0.03 at +0.04 +- 0.03 of a turn, D not in the preview, solution 4 reading A and S")
    print("\n| reading | column | sizes hit | turns hit | size range over D | turns range over D |\n|---|---|---|---|---|---|")
    for reading in ("A", "S"):
        for name, how, window in (("x factor, window 0.1-0.5", "factor", "0.1-0.5"), ("none", "none", ""), ("D 4 factor", "d4", ""), ("mass 2", "mass2", "0.1-0.5"),
                                  ("other F", "otherF", "0.1-0.5"), ("inside", "inside", "moment")) + tuple((f"x factor, window {w}", "factor", w) for w in ("0.05-0.3", "0.2-0.5", "0.3-0.6", "0.1-0.7")):
            d = pick(V, 4, reading, how, window)
            if not d or (reading == "S" and how == "inside"):
                continue
            test = [D for D in sorted(d) if D not in PREVIEW]
            hit = lambda q: sum(abs(d[D][q] - BAR[q][0]) <= BAR[q][1] for D in test)  # noqa: E731
            rng = lambda q: max(d[D][q] for D in d) - min(d[D][q] for D in d)  # noqa: E731
            print(f"| {reading} | {name} | {hit('size')} of {len(test)} | {hit('turns')} of {len(test)} | {rng('size'):.3f} | {rng('turns'):.3f} |")
    print("\nC without the factor, reading A, as one exponential in D: the line through ln|C| at two D, tested at the others (signed % off)")
    print("\n| solution | D used | slope of ln\\|C\\| | off at the other D |\n|---|---|---|---|")
    for k, (a, b) in ((4, (3.7, 4.3)), (3, (3.7, 4.5))):
        d = pick(V, k, "A", "none")
        sl = (math.log(d[b]["size"]) - math.log(d[a]["size"])) / (b - a)
        print(f"| {k} | {a:g} and {b:g} | {sl:.4f} | " + ", ".join(f"{D:g}: {100 * (math.exp(math.log(d[a]['size']) + sl * (D - a)) / d[D]['size'] - 1):+.1f}%" for D in sorted(d) if D not in (a, b)) + " |")
    return V


FORECAST56 = {5: (3.5, 3.7, 3.9, 4.1, 4.3, 4.5, 4.7), 6: (3.9, 4.1, 4.3, 4.5, 4.7)}


def report56(V):
    """solutions 5 and 6 against the forecast (size 0.59 +- 0.03, a smaller range over D than solution 4, the angle closer to 0 than solution 4's), reading A"""
    cols = {k: pick(V, k, "A", "factor", "0.1-0.5") for k in (3, 4, 5, 6)}
    ins = {k: pick(V, k, "A", "inside", "moment") for k in (3, 4, 5, 6)}
    for name, c in (("with the factor (window 0.1-0.5)", cols), ("with the factor inside the integral", ins)):
        Ds = sorted(set().union(*c.values()))
        print(f"\n{name}, reading A: size at turns, solutions 3 to 6\n\n| D | 3 | 4 | 5 | 6 |\n|---|---|---|---|---|")
        for D in Ds:
            print(f"| {D:g} | " + " | ".join(f"{c[k][D]['size']:.3f} at {c[k][D]['turns']:+.3f}" if D in c[k] else "" for k in (3, 4, 5, 6)) + " |")
    print(f"\ninside column, range of the size over D 3.5 to 4.7 and the largest angle: " + ", ".join(
        f"s{k} {max(v['size'] for D, v in ins[k].items() if 3.5 <= D <= 4.7) - min(v['size'] for D, v in ins[k].items() if 3.5 <= D <= 4.7):.3f} / {max(abs(v['turns']) for D, v in ins[k].items() if 3.5 <= D <= 4.7):.3f}" for k in (3, 4, 5, 6)))
    print("\nsize range over D 3.5 to 4.7 (solution 3, 4, 5, 6 each over its own D there), and the slope of the size against D by least squares\n")
    print("| solution | D | size hits of 0.59 +- 0.03 | size range | size slope per unit D | angle at the first and last D | angle closer to 0 than solution 4 |\n|---|---|---|---|---|---|---|")
    for k in (3, 4, 5, 6):
        d = {D: v for D, v in cols[k].items() if 3.5 <= D <= 4.7}
        x = sorted(d)
        z = [d[D]["size"] for D in x]
        slope = np.polyfit(x, z, 1)[0]
        test = [D for D in FORECAST56.get(k, ()) if D in d]
        hits = sum(abs(d[D]["size"] - BAR["size"][0]) <= BAR["size"][1] for D in test)
        closer = [D for D in test if D in cols[4] and abs(d[D]["turns"]) < abs(cols[4][D]["turns"])]
        print(f"| {k} | {x[0]:g} to {x[-1]:g} | " + (f"{hits} of {len(test)}" if test else "") + f" | {max(z) - min(z):.3f} | {slope:+.3f} | {d[x[0]]['turns']:+.3f}, {d[x[-1]]['turns']:+.3f} | "
              + (f"{len(closer)} of {len([D for D in test if D in cols[4]])}" if k in (5, 6) else "") + " |")
    print("\nthe other columns, solutions 5 and 6: size at turns\n\n| solution | D | no factor | D 4 factor | inside |\n|---|---|---|---|---|")
    for k in (5, 6):
        a, b, c = (pick(V, k, "A", h, w) for h, w in (("none", ""), ("d4", ""), ("inside", "moment")))
        for D in sorted(a):
            print(f"| {k} | {D:g} | " + " | ".join(f"{q[D]['size']:.3f} at {q[D]['turns']:+.3f}" for q in (a, b, c)) + " |")
    return V


HCSV = os.path.join(HERE, "rest_gain_hslope.csv")


def hslope(V):
    """slope of ln(size) against the half period h between solutions k and k + 1 at one D, for the inside column and for C without the factor (reading A)"""
    cols = {"inside": ("inside", "moment"), "none": ("none", ""), "factor": ("factor", "0.1-0.5")}
    rows = []
    for name, (how, w) in cols.items():
        P = {k: pick(V, k, "A", how, w) for k in (3, 4, 5, 6)}
        for D in sorted(set().union(*P.values())):
            for k in (3, 4, 5):
                if D in P[k] and D in P[k + 1]:
                    a, b = P[k][D], P[k + 1][D]
                    rows.append(dict(column=name, D=D, pair=f"{k}-{k + 1}", h0=a["h"], h1=b["h"], size0=a["size"], size1=b["size"],
                                     slope=(math.log(b["size"]) - math.log(a["size"])) / (b["h"] - a["h"])))
    with open(HCSV, "w", newline="") as f:
        w = csv.DictWriter(f, ["column", "D", "pair", "h0", "h1", "size0", "size1", "slope"], lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})
    for name in cols:
        print(f"\nslope of ln(size) against h between neighbouring solutions, column {name}\n\n| D | 3-4 | 4-5 | 5-6 | 4-5 against 5-6 |\n|---|---|---|---|---|")
        for D in sorted({r["D"] for r in rows if r["column"] == name}):
            g = {r["pair"]: r["slope"] for r in rows if r["column"] == name and r["D"] == D}
            rel = f"{100 * (g['5-6'] - g['4-5']) / abs((g['5-6'] + g['4-5']) / 2):+.0f}%" if "4-5" in g and "5-6" in g else ""
            print(f"| {D:g} | " + " | ".join(f"{g[q]:+.4f}" if q in g else "" for q in ("3-4", "4-5", "5-6")) + f" | {rel} |")


def flow_checks(directory, rows):
    """the flow-state reader against the .rts reader on the states that have both; size within 3 % and 0.01 of a turn of the stored row"""
    N = {(r["solution"], r["D"], r["reading"], r["state"]): r for r in read_rows(rows)}
    first = {}
    for k, D, path in STATES:
        first.setdefault((k, D), path)
    bad = 0
    for k, D, path in FLOWSTATES[:4]:
        if (k, D) not in first:
            continue
        r = N[(k, D, "A", first[(k, D)])]
        f = [q for q in one("/", k, D, resolve(directory, path, "/tmp/rest_gain_states"), path) if q["reading"] == "A"][0]
        ds, dt = 100 * (f["size"] / r["size"] - 1), f["turns"] - r["turns"]
        ok = abs(ds) < 3 and abs(dt) < 0.01
        print(f"flow state against .rts, solution {k} D {D:g}: size {ds:+.1f}%, angle {dt:+.4f} of a turn (bars 3 % and 0.01): {'pass' if ok else 'FAIL'}")
        bad |= not ok
    return bad


def check(directory, rows):
    bad = 0
    N = {(r["solution"], r["D"], r["reading"], r["state"]): r for r in read_rows(rows)}
    r = N[(4, 4.0, "A", "I1326-quiet-mm5/s4_D4_M192.rts")]
    ok = abs(r["size"] / 0.958 - 1) < 0.02 and abs(r["turns"] + 0.239) < 0.01
    print(f"D 4 solution 4, steady tail: {r['size']:.3f} at {r['turns']:+.3f}, stored 0.958 at -0.239 (bars 2 % and 0.01 of a turn): {'pass' if ok else 'FAIL'}")
    bad |= not ok
    for F, known in rr.KNOWN.items():
        z = factor_at(4.0, F)
        ok = abs(abs(z) - known[0]) < 1e-3 and abs(np.angle(z) / 2 / math.pi - known[1]) < 1e-3
        print(f"factor at D 4 F {F:g}: {abs(z):.4f} at {np.angle(z) / 2 / math.pi:+.4f}, review {known[0]:.3f} at {known[1]:+.3f} (bar 1e-3): {'pass' if ok else 'FAIL'}")
        bad |= not ok
    global PLANT
    R4 = rw.Rest("/", (4, 4.0), resolve(directory, STATES[3][2], "/tmp/rest_gain_states"))
    base = steady(R4, 0.6)[0]
    PLANT = 0.5 * np.exp(1j * math.pi / 5)
    got = steady(R4, 0.6)[0]
    PLANT = 1.0
    off = abs(got / (0.5 * np.exp(1j * math.pi / 5) * base) - 1)
    ok = off < 1e-9
    print(f"planted: a leftover scaled by 0.5 e^(i pi/5) gives that scale times C, off by {off:.1e} (bar 1e-9): {'pass' if ok else 'FAIL'}")
    bad |= not ok
    N = {(r["solution"], r["D"], r["reading"], r["state"]): r for r in read_rows(rows)}
    for mut, text in (("mass", "phase moves by more than 0.05 of a turn"), ("period", "size moves by more than 5 %")):
        C = {(r["solution"], r["D"], r["reading"], r["state"]): r for r in read_rows(rows, mut)}
        line = [(k, 100 * (C[k]["size"] / N[k]["size"] - 1), C[k]["turns"] - N[k]["turns"]) for k in sorted(C) if k in N and k[2] == "A" and k[0] in (3, 4) and k[1] in (3.5, 4.0, 4.5)]
        if not line:
            print(f"control {mut}: no rows"); bad = 1; continue
        fires = {"mass": lambda ds, dt: abs(dt) > 0.05, "period": lambda ds, dt: abs(ds) > 5}[mut]
        ok = all(fires(ds, dt) for _, ds, dt in line)
        print(f"control {mut} ({text}): " + "; ".join(f"s{k[0]} D{k[1]:g} {ds:+.1f}% {dt:+.3f}" for k, ds, dt in line) + f": {'fires' if ok else 'DOES NOT FIRE'}")
        bad |= not ok
    bad |= flow_checks(directory, rows)
    V = variants(rows)
    d = pick(V, 4, "A", "factor", "0.1-0.5")
    test = [D for D in sorted(d) if D not in PREVIEW]
    hits = [sum(abs(((d[D]["turns"] + shift + 0.5) % 1) - 0.5 - BAR["turns"][0]) <= BAR["turns"][1] for D in test) for shift in (0, 0.25)]
    ok = hits[0] > 0 and hits[1] == 0
    print(f"control quarter (C times i, the phase of the target a quarter of a turn off): the angle bar is hit at {hits[0]} of {len(test)} D, turned by a quarter {hits[1]}: {'fires' if ok else 'DOES NOT FIRE'}")
    bad |= not ok
    print("FAIL" if bad else "pass")
    return int(bad)


def main():
    if ARGS[0] == "list":
        for k, D, p in STATES + FLOWSTATES:
            print(k, D, p)
        return 0
    if ARGS[0] == "one":
        directory, k, D, path = ARGS[1], int(ARGS[2]), float(ARGS[3]), ARGS[4]
        for r in one("/", k, D, resolve(directory, path, KW.get("cache", "/tmp/rest_gain_states")), path):
            print(json.dumps(r))
        return 0
    if ARGS[0] == "table":
        V = report56(report(table(ARGS[1])))
        hslope(V)
        return 0
    if ARGS[0] == "check":
        return check(ARGS[1], ARGS[2])
    raise SystemExit("unknown command")


if __name__ == "__main__":
    sys.exit(main())
