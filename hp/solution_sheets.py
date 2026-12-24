#!/usr/bin/env python3
"""Are two echoing solutions sheets of one function of complex D? (#1326, #1236)

The reader, the plants and two methods that share nothing but the reader and the plants.
In e = 1/(D - 2), two sheets of a square-root branch point e* have s = Delta_i + Delta_j and p = (Delta_i - Delta_j)^2
regular at e*.

M1 (mpmath): a quadratic (Shafer) approximant P f^2 + Q f + R = 0, P, Q, R of one degree, fitted to one solution alone;
its second root -Q/P - f is read at the other solution's D.
M2 (python-flint): the poles of [m/m] rational approximants of each solution, and of s and p, at the sparse D set.

    python3 solution_sheets.py accuracy                        # leave-one-out accuracy of every row used
    python3 solution_sheets.py plants  --method=1 [--out=F]    # the planted tests of one method
    python3 solution_sheets.py real    --method=1 [--out=F]    # the stored rows
    python3 solution_sheets.py table DIR                       # hp/data/solution_sheets.csv from the four outputs
    python3 solution_sheets.py check                           # the stored table against the pass criteria
    --mutate=NAME (noise, sheet, ident) is a control that must make plants or check exit 1.

The pass criteria are in notes/SOLUTION_SHEETS.md.
"""
import csv
import os
import sys

import mpmath as mp

import dd_parts

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
DPS = 60


def rows(name):
    with open(os.path.join(DATA, name), newline="") as f:
        return list(csv.DictReader(f))


def e_of(D):
    """e = 1/(D - 2) from an exact D (a Fraction or a decimal string)."""
    return 1 / (mp.mpf(D.numerator) / D.denominator - 2) if hasattr(D, "numerator") else 1 / (mp.mpf(D) - 2)


def read_first():
    """Solution 1: (e, D as float, Delta, stored err), sorted by e."""
    out = []
    for r in rows("delta_all.csv"):
        D = dd_parts.D_exact(r)
        out.append((e_of(D), float(D), dd_parts.total(r), mp.mpf(r["err"] or "1e-15")))
    return sorted(out)


def read_second():
    """Solution 2: the last stage of each D from D 240 up, the low-D table below. {D: (Delta, A)}."""
    best = {}
    for r in rows("second_solution.csv"):
        if r["solution"] != "second":
            continue
        key = (int(r["M"]), int(r["released"]))
        if r["D"] not in best or key > best[r["D"]][0]:
            best[r["D"]] = (key, mp.mpf(r["Delta"]), mp.mpf(r["A"]))
    out = {float(D): (v[1], v[2]) for D, v in best.items()}
    for r in rows("second_solution_low.csv"):
        out.setdefault(float(r["D"]), (mp.mpf(r["Delta"]), mp.mpf(r["A"])))
    return out


def read_third():
    """Solution 3: harmonics to 11 free and 13 held, the one set made the same way at all 23 D. {D: (Delta, A, size of
    the omitted harmonic where stored)}."""
    return {float(r["D"]): (mp.mpf(r["Delta"]), mp.mpf(r["A"]), mp.mpf(r["error"]) if r["error"][:1].isdigit() else mp.mpf(0))
            for r in rows("third_solution.csv") if r["solution"] == "third" and r["released"] == "11"}


def lagrange(xs, ys, x):
    s = 0
    for i, xi in enumerate(xs):
        t = ys[i]
        for j, xj in enumerate(xs):
            if j != i:
                t *= (x - xj) / (xi - xj)
        s += t
    return s


def neighbours(first, x, k, skip=None):
    """k rows of solution 1 around e = x, k/2 on each side where there are that many, no two on one side closer than
    a third of the gap around x (rows in a tight cluster would make the interpolation extrapolate)."""
    lo, hi = 0, len(first)
    while lo < hi:
        mid = (lo + hi) // 2
        if first[mid][0] < x:
            lo = mid + 1
        else:
            hi = mid
    left = [i for i in range(lo - 1, -1, -1) if i != skip]
    right = [i for i in range(lo, len(first)) if i != skip]
    gap = max(abs(first[side[0]][0] - x) for side in (left, right) if side)

    def walk(side):
        last = None
        for i in side:
            if last is None or abs(first[i][0] - last) >= gap / 3:
                last = first[i][0]
                yield i
    sides = [walk(left), walk(right)]
    idx, turn = [], 0
    while len(idx) < k and sides:
        i = next(sides[turn % len(sides)], None)
        if i is None:
            sides.pop(turn % len(sides))
            continue
        idx.append(i)
        turn += 1
    return [first[i] for i in idx]


def first_at(first, x, k=10):
    nb = neighbours(first, x, k)
    return lagrange([r[0] for r in nb], [r[2] for r in nb], x)


def poly_lsq(xs, ys, deg, x0, h):
    A = mp.matrix([[mp.chebyt(k, (x - x0) / h) for k in range(deg + 1)] for x in xs])
    c, _ = mp.qr_solve(A, mp.matrix(ys))
    return lambda x: mp.fsum(c[k] * mp.chebyt(k, (x - x0) / h) for k in range(deg + 1))


def loo_table(table):
    """Leave-one-out accuracy of a sparse table {D: (value, ...)}: a polynomial in e through the other points, of the
    degree with the smallest median miss over the interior points. Returns {D: (sigma, miss, degree)}."""
    Ds = sorted(table, reverse=True)
    es = [e_of(str(D)) for D in Ds]
    ys = [table[D][0] for D in Ds]
    x0, h = (es[0] + es[-1]) / 2, (es[-1] - es[0]) / 2
    best = None
    for deg in range(5, min(15, len(Ds) - 3)):
        miss = [abs(poly_lsq(es[:i] + es[i + 1:], ys[:i] + ys[i + 1:], deg, x0, h)(es[i]) - ys[i])
                for i in range(len(Ds))]
        med = sorted(miss[1:-1])[len(miss[1:-1]) // 2]
        if best is None or med < best[0]:
            best = (med, deg, miss)
    med, deg, miss = best
    out = {}
    for i, D in enumerate(Ds):
        m = miss[i]
        if i in (0, len(Ds) - 1):                                     # an end point's miss is an extrapolation
            m = miss[1 if i == 0 else len(Ds) - 2]
        out[D] = (max(m, med), miss[i], deg)
    return out


def loo_first(first, D_targets=None):
    """Leave-one-out miss of each row of solution 1 against 8 neighbours."""
    out = []
    for i, (x, D, y, err) in enumerate(first):
        nb = neighbours(first, x, 8, skip=i)
        out.append(abs(lagrange([r[0] for r in nb], [r[2] for r in nb], x) - y))
    return out


def accuracy():
    with mp.workdps(DPS):
        first = read_first()
        miss = loo_first(first)
        for lo, hi in ((3, 4), (4, 6), (6, 12), (12, 36), (36, 74), (74, 300), (300, 1e6)):
            s = sorted(miss[i] for i, r in enumerate(first) if lo <= r[1] < hi)
            if s:
                print(f"solution 1, D {lo} to {hi}: {len(s)} rows, leave-one-out miss median "
                      f"{mp.nstr(s[len(s) // 2], 3)}, 90% {mp.nstr(s[9 * len(s) // 10], 3)}")
        for name, t in (("2", read_second()), ("3", read_third())):
            a = loo_table(t)
            print(f"solution {name}: {len(t)} rows, degree {next(iter(a.values()))[2]}")
            for D in sorted(t):
                extra = f" omitted harmonic {mp.nstr(t[D][2], 3)}" if name == "3" else ""
                print(f"  D {D:g}: sigma {mp.nstr(a[D][0], 3)} miss {mp.nstr(a[D][1], 3)}{extra}")


# Rows with their accuracy, and the plants. Both methods take their data from here.

E_PAIRS = {"12": (1, 2), "13": (1, 3), "23": (2, 3)}
# Delta_1(0) - Delta_j(0) and its fall per unit e: the planted difference has the real limit and crossing
DIFF = {2: ("0.14787", "6.52"), 3: ("0.25860", "11.51")}
PLANTS = {"a_fold": "-0.0547", "a_03": "-0.03+0.05i", "a_04": "0.02+0.03i", "a_11": "0.05+0.10i",
          "a_32": "0.10+0.30i", "a_85": "0.30+0.80i"}
NOISE_X = {"noise": mp.mpf("1e6")}


class Table:
    """One solution: e, D, value and sigma of each row, sorted by e."""

    def __init__(self, rows_):
        rows_ = sorted(rows_)
        self.e = [r[0] for r in rows_]
        self.D = [r[1] for r in rows_]
        self.y = [r[2] for r in rows_]
        self.s = [r[3] for r in rows_]


def sigma_first(first):
    """Solution 1's sigma: the stored err, at least 1e-15, at least the median leave-one-out miss of the 41 rows
    around it."""
    miss = loo_first(first)
    out = []
    for i, r in enumerate(first):
        near = sorted(miss[max(0, i - 20):i + 21])
        out.append(max(r[3], near[len(near) // 2], mp.mpf("1e-15")))
    return out


def real_tables():
    first = read_first()
    sig = sigma_first(first)
    t = {1: Table([(r[0], r[1], r[2], s) for r, s in zip(first, sig)])}
    for n, table in ((2, read_second()), (3, read_third())):
        a = loo_table(table)
        t[n] = Table([(e_of(str(D)), D, table[D][0], a[D][0]) for D in table])
    return t


def formula():
    """Delta_1 from the stored cut formula (#1206), as a function of e: the plants' shared part, with the real
    function's own singularities."""
    import json
    with open(os.path.join(DATA, "delta_formula.json")) as f:
        F = json.load(f)
    c = [mp.mpf(x) for x in F["c"]]
    ns = mp.mpf(F["n_s"])

    def value(e):
        u = (2 / e - (1 + ns)) / (1 - ns)
        x = 2 * (u - mp.sqrt(u * u - 1)) - 1
        b1 = b2 = 0
        for ck in reversed(c[1:]):
            b1, b2 = 2 * x * b1 - b2 + ck, b1
        return c[0] + x * b1 - b2
    return value


def branch(estar, e):
    """sqrt(q), q = 1 at e = 0, with the planted branch point(s): a conjugate pair, or one real point."""
    z = mp.mpc(*estar) if isinstance(estar, tuple) else estar
    if mp.im(z) == 0:
        return mp.sqrt(mp.re(1 - e / z) / (1 + 2 * e))
    return mp.sqrt(mp.re((1 - e / z) * (1 - e / mp.conj(z)))) / (1 + e / abs(z))


def parse_z(text):
    if "i" not in text:
        return mp.mpf(text)
    cut = max(text.rfind("+"), text.rfind("-"))
    return mp.mpc(mp.mpf(text[:cut]), mp.mpf(text[cut:-1]))


def other_function(e, j, estar=None):
    """A function with the cut e >= 1 and a pole at -0.055 that is unrelated to solution 1; with estar, two-valued at
    another place."""
    lim, d1 = (mp.mpf(x) for x in DIFF[j])
    f = mp.mpf("1.643893745125357513722869") - lim + (mp.mpf("10.375") + d1) * e / (1 + 14 * e) \
        + mp.mpf("0.2") * (1 - mp.sqrt(1 - e)) + mp.mpf("0.004") / (1 + e / mp.mpf("0.055"))  - mp.mpf("0.004")
    if estar is not None:
        f += (lim - d1 * e) * (branch(estar, e) - 1) / 2
    return f


def simple(e):
    """A plain shared part, rational in w: the limit, the slope, a pole at -0.056 and the cut e >= 1."""
    return mp.mpf("1.643893745125357513722869") + mp.mpf("10.375") * e / (1 + 18 * e) + mp.mpf("0.2") * (1 - mp.sqrt(1 - e))


def planted(real, kind, pair, base="formula", mutate=None, seed=1):
    """The real tables with planted values at the real D values and the real sigmas.
    kind: a key of PLANTS (two sheets), "b" (unrelated, the same cut at D = 3), "c" (branch points at other places)."""
    import random
    i, j = E_PAIRS[pair]
    F = formula() if base == "formula" else simple

    def diff(e, k):
        a, b = (mp.mpf(x) for x in DIFF[k])
        return a - b * e

    def value(n, e):
        if kind in PLANTS:
            r = branch(parse_z(PLANTS[kind]), e)
            if pair != "23":
                return F(e) + (diff(e, j) if mutate != "sheet" else diff(e, j) * mp.mpf("1.02")) * (
                    (r - 1) / 2 if n == 1 else -(r + 1) / 2)
            mid = F(e) - (diff(e, 2) + diff(e, 3)) / 2
            half = (diff(e, 3) - diff(e, 2)) / 2
            return mid + (half * r if n == 2 else -half * r)
        if kind == "b":
            if pair != "23":
                return F(e) if n == 1 else other_function(e, j)
            return other_function(e, 2) if n == 2 else other_function(e, 3) + e * e
        z = {1: mp.mpc("0.02", "0.04"), 2: mp.mpc("-0.04", "0.03"), 3: mp.mpc("0.06", "0.05")}
        if n == 1:
            a, b = (mp.mpf(x) for x in DIFF[j])
            return F(e) + (a - b * e) * (branch(z[1], e) - 1) / 2
        return other_function(e, n, z[n])

    rng = random.Random(seed + 100 * int(pair))
    out = dict(real)
    for n in (i, j):
        t = real[n]
        y = [value(n, e) + NOISE_X.get(mutate, 1) * s * mp.mpf(rng.gauss(0, 1)) for e, s in zip(t.e, t.s)]
        out[n] = Table(list(zip(t.e, t.D, y, t.s)))
    return out


def value_at(table, D, e):
    """A table's value at another table's D: the row there, or the 10-point interpolation of a dense table."""
    for k, Dk in enumerate(table.D):
        if abs(Dk - D) < 1e-9 * D:
            return table.y[k], table.s[k]
    if len(table.e) < 100:
        return None, None
    rows_ = [(x, 0, y) for x, y in zip(table.e, table.y)]
    return first_at(rows_, e), None


# Method 1: quadratic approximants, mpmath only.

# degree triples (P, Q, R): equal degrees, and (k, m + k, 2 m + k), which fits s and p = polynomials when k = 0
DENSE_DEGREES = [("equal", n, (n, n, n)) for n in range(6, 21, 2)] + \
    [(f"k{k}", m, (k, m + k, 2 * m + k)) for k in (0, 2) for m in range(8, 29, 4)]
DENSE_WINDOWS = ("1", "0.2", "0.05")
SPARSE_WINDOWS = ("1", "0.015")
LEFT = ("0.1", "0.054")                                     # where the left cut starts, at e = -a
ACCEPT, MATCH = 3, mp.mpf("0.01")


def w_of(e, a=None):
    """The map that takes the plane cut along e >= 1, and with a also along e <= -a, to the unit disc."""
    if a is None:
        r = mp.sqrt(1 - e)
        return (1 - r) / (1 + r)
    r, r0 = mp.sqrt((e + a) / (1 - e)), mp.sqrt(a)
    return (r - r0) / (r + r0)


def e_of_w(w, a=None):
    if a is None:
        return 4 * w / (1 + w) ** 2
    u = a * ((1 + w) / (1 - w)) ** 2
    return (u - a) / (1 + u)


def thin(w, count=180):
    """Rows of a dense table: those nearest to Chebyshev nodes in w and to nodes even in log w."""
    if len(w) <= 80:
        return list(range(len(w)))
    lo, hi = w[0], w[-1]
    nodes = [lo + (hi - lo) * (1 - mp.cos(mp.pi * k / (count // 2))) / 2 for k in range(count // 2 + 1)]
    nodes += [lo * (hi / lo) ** (mp.mpf(k) / (count // 2)) for k in range(count // 2 + 1)]
    wf = [float(x) for x in w]
    return sorted({min(range(len(wf)), key=lambda i: abs(wf[i] - float(x))) for x in nodes})


def smallest_vector(cols):
    """The unit vector x that makes |sum x_k col_k| smallest, by inverse iteration on the normal matrix."""
    m = len(cols)
    G = mp.matrix(m, m)
    for a in range(m):
        for b in range(a, m):
            G[a, b] = G[b, a] = mp.fdot(cols[a], cols[b])
    shift = max(G[a, a] for a in range(m)) * mp.mpf(10) ** (-mp.mp.dps + 12)
    for a in range(m):
        G[a, a] += shift
    L = mp.cholesky(G)
    x = [mp.mpf(1)] * m
    for _ in range(5):
        for a in range(m):
            x[a] = (x[a] - mp.fdot((L[a, k], x[k]) for k in range(a))) / L[a, a]
        for a in reversed(range(m)):
            x[a] = (x[a] - mp.fdot((L[k, a], x[k]) for k in range(a + 1, m))) / L[a, a]
        norm = mp.sqrt(mp.fdot(x, x))
        x = [v / norm for v in x]
    return x


class Quadratic:
    """P g^2 + Q g + R = 0 in t = 2 w / wmax - 1, g = (f - f0) / fs, fitted with weights 1 / (sigma |dF/dg| / fs)."""

    def __init__(self, w, f, sig, n, a=None, degrees=None):
        degrees = degrees or (n, n, n)
        self.wmax, self.n, self.a = w[-1], max(degrees), a
        self.f0 = (max(f) + min(f)) / 2
        self.fs = (max(f) - min(f)) / 2
        g = [(v - self.f0) / self.fs for v in f]
        T = [self.basis(x) for x in w]
        slope = [mp.mpf(1)] * len(w)
        for _ in range(3):
            weight = [self.fs / (s * d) for s, d in zip(sig, slope)]
            cols = [[T[i][k] * g[i] ** power * weight[i] for i in range(len(w))]
                    for power, deg in zip((2, 1, 0), degrees) for k in range(deg + 1)]
            c = smallest_vector(cols)
            parts, at = [], 0
            for deg in degrees:
                parts.append(c[at:at + deg + 1] + [mp.mpf(0)] * (self.n - deg))
                at += deg + 1
            self.P, self.Q, self.R = parts
            res, slope = [], []
            for i in range(len(w)):
                P, Q, R = (mp.fdot(p, T[i]) for p in (self.P, self.Q, self.R))
                d = abs(2 * P * g[i] + Q) + mp.mpf("1e-40")
                res.append((P * g[i] ** 2 + Q * g[i] + R) * self.fs / (d * sig[i]))
                slope.append(d)
        self.wrms = mp.sqrt(mp.fdot(res, res) / len(res))

    def basis(self, w):
        t = 2 * w / self.wmax - 1
        out = [mp.mpf(1), t]
        for _ in range(self.n - 1):
            out.append(2 * t * out[-1] - out[-2])
        return out[:self.n + 1]

    def other(self, w, f1):
        """The second root at w, the first being f1."""
        T = self.basis(w)
        P, Q = mp.fdot(self.P, T), mp.fdot(self.Q, T)
        return self.f0 + self.fs * (-Q / P - (f1 - self.f0) / self.fs)

    def branch_points(self):
        """Zeros of Q^2 - 4 P R in e, the upper half plane's, |e| <= 1.5, nearest first."""
        def mono(c):
            out, prev, cur = [mp.mpf(0)] * (self.n + 1), [mp.mpf(1)], [mp.mpf(0), mp.mpf(1)]
            for k, ck in enumerate(c):
                for d, v in enumerate(prev):
                    out[d] += ck * v
                nxt = [mp.mpf(0)] + [2 * v for v in cur]
                for d, v in enumerate(prev):
                    nxt[d] -= v
                prev, cur = cur, nxt
            return out
        P, Q, R = mono(self.P), mono(self.Q), mono(self.R)
        disc = [mp.mpf(0)] * (2 * self.n + 1)
        for a in range(self.n + 1):
            for b in range(self.n + 1):
                disc[a + b] += Q[a] * Q[b] - 4 * P[a] * R[b]
        while disc and disc[-1] == 0:
            disc.pop()
        with mp.workdps(30):
            roots = mp.polyroots(disc[::-1], maxsteps=400, extraprec=300, cleanup=False)
        out = []
        for t in roots:
            w = (t + 1) * self.wmax / 2
            if abs(w) < 1 and mp.im(w) >= -mp.mpf("1e-12"):
                e = e_of_w(w, self.a)
                if abs(e) <= 1.5:
                    out.append(complex(float(mp.re(e)), abs(float(mp.im(e)))))
        return sorted(out, key=abs)


def windows_of(table, a=None):
    """(name, rows kept, degrees) for one source table."""
    w = [w_of(e, a) for e in table.e]
    dense = len(w) > 80
    out = []
    for name in DENSE_WINDOWS if dense else SPARSE_WINDOWS:
        inside = [i for i, e in enumerate(table.e) if e <= mp.mpf(name)]
        keep = [inside[k] for k in thin([w[i] for i in inside])]
        degrees = DENSE_DEGREES if dense else [("equal", n, (n, n, n)) for n in range(1, min(7, (len(keep) - 2) // 3))]
        out.append((name, keep, degrees))
    return w, out


def method1(tables, src, dst, a=None, roots=True):
    """Fit solution src alone and forecast solution dst: one result per window and degree."""
    A, a, b = a, tables[src], tables[dst]
    targets = []
    for D, e, y in zip(b.D, b.e, b.y):
        f1, _ = value_at(a, D, e)
        if f1 is None:
            for k, Dk in enumerate(a.D):
                if abs(Dk - D) < 1e-9 * D:
                    f1 = a.y[k]
        if f1 is not None:
            targets.append((w_of(e, A), f1, y))
    w, windows = windows_of(a, A)
    base = mp.sqrt(mp.fsum((f1 - y) ** 2 for _, f1, y in targets) / len(targets))
    for name, keep, degrees in windows:
        for family, n, triple in degrees:
            q = Quadratic([w[i] for i in keep], [a.y[i] for i in keep], [a.s[i] for i in keep], None, A, triple)
            miss = [q.other(x, f1) - y for x, f1, y in targets]
            R = mp.sqrt(mp.fdot(miss, miss) / len(miss)) / base
            zeros = q.branch_points() if roots and q.wrms <= ACCEPT else []
            yield {"method": "1", "source": src, "target": dst, "left": mp.nstr(A, 3), "window": name,
                   "family": family, "degree": n, "rows": len(keep), "targets": len(targets), "wrms": float(q.wrms),
                   "R": float(R), "zeros": zeros}


def stable_points(fits, radius=0.03, need=5):
    """Branch points that recur: zeros within radius |z| of one another from at least `need` accepted fits of at least
    3 degrees, double zeros (two of one fit that close) left out. Returns (point, fits, degrees), the most seen first."""
    pts = []
    for k, f in enumerate(fits):
        for i, z in enumerate(f["zeros"]):
            if not any(j != i and abs(z - y) < radius * abs(z) for j, y in enumerate(f["zeros"])):
                pts.append((z, k, (f["family"], f["degree"])))
    out = []
    while pts:
        def support(z):
            return {k for y, k, _ in pts if abs(y - z) < radius * abs(z)}
        best = max(pts, key=lambda t: len(support(t[0])))[0]
        members = [t for t in pts if abs(t[0] - best) < radius * abs(best)]
        fitted, degrees = {t[1] for t in members}, {t[2] for t in members}
        if len(fitted) < need or len(degrees) < 3:
            break
        centre = complex(sorted(t[0].real for t in members)[len(members) // 2],
                         sorted(t[0].imag for t in members)[len(members) // 2])
        out.append((centre, len(fitted), len(degrees)))
        pts = [t for t in pts if abs(t[0] - best) >= 3 * radius * abs(best)]
    return out


if __name__ == "__main__":
    if sys.argv[1:2] == ["accuracy"]:
        accuracy()
