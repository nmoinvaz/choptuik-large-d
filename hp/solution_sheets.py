#!/usr/bin/env python3
"""Are the echoing solutions two sheets of one function of complex D? (#1326, #1236)

If two solutions are sheets of one function joined at a complex e* (e = 1/(D - 2)), each Delta_i has a square-root
branch point there and s = Delta_1 + Delta_2 and p = (Delta_1 - Delta_2)^2 are regular. This looks for such points from
the stored rows: quadratic (Shafer) approximants (method 1, mpmath), poles of rational approximants (method 2,
python-flint) and the polynomial degree of Delta_i - Delta_j on the real rows. Every rule is calibrated on planted
tables with the real D values and errors. notes/SOLUTION_SHEETS.md has the verdict.

Run from the repository root, four processes, each command under 10 minutes; RUNS is any directory for the outputs:

    python3 hp/solution_sheets.py check [--mutate=sheet|noise|branch|smooth]      # the mutations must exit 1
    python3 hp/solution_sheets.py accuracy --out=RUNS/accuracy.csv                # leave-one-out errors of the rows
    python3 hp/solution_sheets.py plants --grid=G --floor=F --out=RUNS/plants_G_F.csv
        # G strong, far, weak, weaker, near, named, echo, each with F 0 and F 1e-14; G echo with F 1e-10 too;
        # and G sparse with F 0
    python3 hp/solution_sheets.py real --out=RUNS/real.csv
    python3 hp/solution_sheets.py plants --grid=G --floor=F --shape=bare --out=RUNS/plants_G_bare_F.csv
        # G near and strong: plants with no pole at -|e*|
    python3 hp/solution_sheets.py plants --grid=G --floor=F --pair=13 --out=RUNS/plants_G_13_F.csv
        # G near and strong: the jump of solutions 1 and 3
    python3 hp/solution_sheets.py difference --pair=P --out=RUNS/difference_P.csv   # P: 12, 13, 23
    python3 hp/solution_sheets.py table --runs=RUNS                               # writes hp/data/solution_sheets.csv
    python3 hp/solution_sheets.py score                                           # the note's numbers from that file
"""
import cmath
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


def D_key(row):
    """A solution 2 or 3 row's D, read at its decimal: the double that keys the tables."""
    return float(dd_parts.D_exact(row, "direct"))


def read_second():
    """Solution 2: the last stage of each D from D 240 up, the low-D table below. {D: (Delta, A)}."""
    best = {}
    for r in rows("second_solution.csv"):
        if r["solution"] != "second":
            continue
        key = (int(r["M"]), int(r["released"]))
        D = D_key(r)
        if D not in best or key > best[D][0]:
            best[D] = (key, mp.mpf(r["Delta"]), mp.mpf(r["A"]))
    out = {D: (v[1], v[2]) for D, v in best.items()}
    for r in (r for r in rows("second_solution_low.csv") if r["A"]):
        out.setdefault(D_key(r), (mp.mpf(r["Delta"]), mp.mpf(r["A"])))
    return out


def read_third():
    """Solution 3: harmonics to 11 free and 13 held, the one set made the same way at all 23 D. {D: (Delta, A, size of
    the omitted harmonic where stored)}."""
    return {D_key(r): (mp.mpf(r["Delta"]), mp.mpf(r["A"]), mp.mpf(r["error"]) if r["error"][:1].isdigit() else mp.mpf(0))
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


def accuracy(path=None):
    """The leave-one-out errors of the three solutions' rows and the stored sizes of solution 3's omitted harmonic,
    printed and, with path, written as CSV."""
    records = []

    def add(function, lo, hi, values, degree=""):
        s = sorted(values)
        records.append({"table": "accuracy", "function": function, "kind": "D %g to %g" % (lo, hi), "rows": len(s),
                        "degree": degree, "median": mp.nstr(s[len(s) // 2], 3), "p90": mp.nstr(s[9 * len(s) // 10], 3),
                        "max": mp.nstr(s[-1], 3)})
        print("solution %s, %s: %d rows, %s median %s, 90%% %s, max %s" %
              (function, records[-1]["kind"], len(s), "stored size" if "omitted" in function else "leave-one-out",
               records[-1]["median"], records[-1]["p90"], records[-1]["max"]))

    with mp.workdps(DPS):
        first = read_first()
        miss = loo_first(first)
        for lo, hi in ((3, 4), (4, 6), (6, 12), (12, 36), (36, 74), (74, 300), (300, 1e6)):
            values = [miss[i] for i, r in enumerate(first) if lo <= r[1] < hi]
            if values:
                add("1", lo, hi, values)
        for name, t in (("2", read_second()), ("3", read_third())):
            a = loo_table(t)
            degree = next(iter(a.values()))[2]
            for lo, hi in ((36, 74), (74, 170), (170, 1e4)):
                values = [a[D][0] for D in t if lo <= D < hi]
                if values:
                    add(name, lo, hi, values, degree)
            if name == "3":
                add("3 omitted harmonic", 47, 1291, [abs(t[D][2]) for D in t if t[D][2]])   # "open" rows store none
    if path:
        write_csv(path, records)


# Rows with their accuracy, and the plants. Both methods take their data from here.

E_PAIRS = {"12": (1, 2), "13": (1, 3), "23": (2, 3)}
# Delta_1(0) - Delta_j(0) and its fall per unit e: the planted difference has the real limit and crossing
DIFF = {2: ("0.14787", "6.52"), 3: ("0.25860", "11.51")}
PLANTS = {"a_fold": "-0.0547", "a_03": "-0.03+0.05i", "a_04": "0.02+0.03i", "a_11": "0.05+0.10i",
          "a_32": "0.10+0.30i", "a_85": "0.30+0.80i"}
NOISE_X = {"noise": 10 ** 6, "exact": 0}           # factors on the Gaussian noise of a plant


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


def branch(estar, e, bare=False):
    """sqrt(q), q = 1 at e = 0, with the planted branch point(s): a conjugate pair, or one real point. A pair is
    divided by 1 + e/|e*|, which puts a pole at -|e*| and keeps the growth down; bare leaves only the branch points."""
    z = mp.mpc(*estar) if isinstance(estar, tuple) else estar
    if mp.im(z) == 0:
        return mp.sqrt(mp.re(1 - e / z) / (1 + 2 * e))
    return mp.sqrt(mp.re((1 - e / z) * (1 - e / mp.conj(z)))) / (1 if bare else 1 + e / abs(z))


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


def planted(real, kind, pair, base="formula", mutate=None, seed=1, factor=1, bare=False):
    """The real tables with planted values at the real D values and the real sigmas.
    kind: a key of PLANTS or a branch point as text (two sheets, their difference times factor), "b" (unrelated, the
    same cut at D = 3), "c" (branch points at other places)."""
    import random
    i, j = E_PAIRS[pair]
    F = formula() if base == "formula" else simple

    def diff(e, k):
        a, b = (mp.mpf(x) for x in DIFF[k])
        return a - b * e

    def value(n, e):
        if kind not in ("b", "c"):
            r = branch(parse_z(PLANTS.get(kind, kind)), e, bare)
            if pair != "23":
                d = diff(e, j) * mp.mpf(factor) * (mp.mpf("1.02") if mutate == "sheet" else 1)
                return F(e) + d * ((r - 1) / 2 if n == 1 else -(r + 1) / 2)
            mid = F(e) - (diff(e, 2) + diff(e, 3)) / 2
            half = (diff(e, 3) - diff(e, 2)) * mp.mpf(factor) / 2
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


OFF_AXIS = 0.1                                              # a point is off the real axis if |Im e| >= OFF_AXIS |e|


def stable_points(fits, radius=0.05, need=5):
    """Branch points off the real axis that recur: zeros within radius |z| of one another from at least `need` accepted
    fits of at least 3 degrees, double zeros (two of one fit that close) left out. Returns (point, fits, degrees), the
    most seen first."""
    fits = [dict(f, zeros=[z for z in f["zeros"] if z.imag >= OFF_AXIS * abs(z)]) for f in fits]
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


# Method 2: rational approximants and their poles, python-flint only. It shares the reader and the plants with method 1
# and nothing else; its map, fit, poles and recurrence rule are its own.

M2_DEGREES = range(8, 37, 2)
M2_SPARSE = range(2, 9)
M2_BITS = 900


def fl(x):
    """An mpmath number as an arb, all digits kept."""
    import flint
    return flint.arb(mp.nstr(x, 60))


def rational(z, f, sig, m, n_iter=3):
    """[m/m] in z by weighted linear least squares on P - f Q with Q's constant Chebyshev coefficient 1, the weight
    1 / (sigma |Q|) taken from the last pass. z, f, sig are arbs. Returns (poles, residues, wrms)."""
    import flint
    lo, hi = min(z, key=float), max(z, key=float)
    mid, half = (hi + lo) / 2, (hi - lo) / 2
    f0 = sum(f, flint.arb(0)).mid() / len(f)
    g = [v - f0 for v in f]
    T = []
    for x in z:
        t = (x - mid) / half
        row = [flint.arb(1), t]
        for _ in range(m - 1):
            row.append((2 * t * row[-1] - row[-2]).mid())
        T.append(row)
    Q = [flint.arb(1)] * len(z)
    for _ in range(n_iter):
        w = [1 / (s * abs(q)) for s, q in zip(sig, Q)]
        A = flint.arb_mat([[(w[i] * T[i][k]).mid() for k in range(m + 1)]
                           + [(-w[i] * g[i] * T[i][k]).mid() for k in range(1, m + 1)] for i in range(len(z))])
        b = flint.arb_mat([[(w[i] * g[i]).mid()] for i in range(len(z))])
        At = A.transpose()
        c = (At * A).mid().solve((At * b).mid(), algorithm="approx")
        p = [c[k, 0] for k in range(m + 1)]
        q = [flint.arb(1)] + [c[m + 1 + k, 0] for k in range(m)]
        P = [sum((a * b_ for a, b_ in zip(p, row)), flint.arb(0)).mid() for row in T]
        Q = [sum((a * b_ for a, b_ in zip(q, row)), flint.arb(0)).mid() for row in T]
    wrms = (sum((((P[i] / Q[i] - g[i]) / sig[i]) ** 2 for i in range(len(z))), flint.arb(0)) / len(z)).sqrt()

    def mono(c):
        x = flint.arb_poly([0, 1])
        prev, cur, out = flint.arb_poly([1]), x, flint.arb_poly([c[0]]) + c[1] * x
        for k in range(2, len(c)):
            prev, cur = cur, 2 * x * cur - prev
            out += c[k] * cur
        return out
    Pm, Qm = mono(p), mono(q)
    Qc = flint.acb_poly([flint.acb(Qm[k].mid()) for k in range(Qm.degree() + 1)])
    Pc = flint.acb_poly([flint.acb(Pm[k].mid()) for k in range(Pm.degree() + 1)])
    roots = Qc.roots(tol=flint.arb("1e-20"), maxprec=8 * M2_BITS)
    dQ = Qc.derivative()
    poles = [mid + half * r for r in roots]
    residues = [abs(Pc(r) / dQ(r) * half) for r in roots]
    return poles, residues, float(wrms)


def poles_of(e, f, sig, degrees, a, windows):
    """The poles in e, upper half plane, |e| <= 1.5, of every accepted approximant of one function:
    [(window, degree, wrms, [poles])]."""
    import flint
    old = flint.ctx.prec
    flint.ctx.prec = M2_BITS
    try:
        ea = [fl(x) for x in e]
        fa, sa = [fl(x) for x in f], [fl(x) for x in sig]
        a_ = flint.arb(a)
        z = [(((x + a_) / (1 - x)).sqrt() - a_.sqrt()) / (((x + a_) / (1 - x)).sqrt() + a_.sqrt()) for x in ea]
        z = [x.mid() for x in z]
        scale = sorted(sa, key=float)[len(sa) // 2]
        out = []
        for name, emax in windows:
            keep = [i for i, x in enumerate(e) if x <= mp.mpf(emax)]
            if len(keep) > 90:
                lo, hi = float(z[keep[0]]), float(z[keep[-1]])
                import math
                nodes = [lo + (hi - lo) * (1 - math.cos(math.pi * k / 89)) / 2 for k in range(90)]
                nodes += [lo * (hi / lo) ** (k / 89) for k in range(90)]
                zf = [float(z[i]) for i in keep]
                keep = [keep[j] for j in sorted({min(range(len(zf)), key=lambda j: abs(zf[j] - x)) for x in nodes})]
            for m in degrees:
                if 2 * m + 3 > len(keep):
                    continue
                try:
                    poles, residues, wrms = rational([z[i] for i in keep], [fa[i] for i in keep],
                                                     [sa[i] for i in keep], m)
                except (ValueError, ZeroDivisionError):
                    continue
                if not wrms <= ACCEPT:
                    continue
                found = []
                for x, r in zip(poles, residues):
                    if abs(x) < 1 and x.imag > 0 and r > 1000 * scale:
                        u = a_ * ((1 + x) / (1 - x)) ** 2
                        v = (u - a_) / (1 + u)
                        v = complex(float(v.real.mid()), float(v.imag.mid()))
                        if abs(v) <= 1.5:
                            found.append(v)
                out.append((name, m, wrms, found))
        return out
    finally:
        flint.ctx.prec = old


def recurring(fits, radius=0.10, need=3):
    """Poles off the real axis (|Im e| >= 0.1 |e|) within radius |z| of one another at `need` or more degrees of one
    window. Returns (point, degrees), most degrees first."""
    pts = [(z, name, m) for name, m, _, zs in fits for z in zs if z.imag >= 0.1 * abs(z)]
    out = []
    while pts:
        def support(z, name):
            return {m for y, n, m in pts if n == name and abs(y - z) < radius * abs(z)}
        best = max(pts, key=lambda t: len(support(t[0], t[1])))
        count = len(support(best[0], best[1]))
        if count < need:
            break
        members = [t[0] for t in pts if t[1] == best[1] and abs(t[0] - best[0]) < radius * abs(best[0])]
        centre = complex(sorted(y.real for y in members)[len(members) // 2],
                         sorted(y.imag for y in members)[len(members) // 2])
        out.append((centre, count))
        pts = [t for t in pts if abs(t[0] - best[0]) >= 2 * radius * abs(best[0])]
    return out


def agreed(first, second, radius=0.10):
    """Method 2's points: poles that recur with both left ends, within radius |z| of each other. A singularity of the
    function does not move with the map; an artifact of one does. Returns (point, degrees), most degrees first, the
    degrees being the smaller of the two counts."""
    out = []
    for z, n in first:
        near = [(y, m) for y, m in second if abs(y - z) < radius * abs(z)]
        if near:
            y, m = max(near, key=lambda t: t[1])
            out.append(((z + y) / 2, min(n, m)))
    return sorted(out, key=lambda t: -t[1])


def detect(tables, src, method, dst=None):
    """The off-axis points of one table by one method: (point, support), the best supported first."""
    dst = dst or (2 if src == 1 else 1)
    t = tables[src]
    if method == "1":
        out = []
        for left in LEFT:
            fits = list(method1(tables, src, dst, a=mp.mpf(left)))
            for z, n, d in stable_points(fits):
                if not any(abs(z - y) < 0.1 * abs(z) for y, _ in out):
                    out.append((z, n))
        return sorted(out, key=lambda x: -x[1])
    dense = len(t.e) > 80
    windows = [("1", "1"), ("0.2", "0.2")] if dense else [("1", "1"), ("0.015", "0.015")]
    found = [recurring(poles_of(t.e, t.y, t.s, M2_DEGREES if dense else M2_SPARSE, left, windows)) for left in LEFT]
    return agreed(*found)


# The planted grids. strong and weak test solution 1's table (|e*|, angle in degrees, the factor on the real difference
# Delta_1 - Delta_2); sparse tests whether solution 2's table and p = (Delta_1 - Delta_2)^2, 25 rows each, see anything.
ANGLES = (20, 60, 90, 130, 160)


def point_text(radius, angle):
    z = radius * complex(mp.cos(mp.radians(angle)), mp.sin(mp.radians(angle)))
    return "%.4f%+.4fi" % (z.real, z.imag)


def show(z):
    return "%.4f%+.4fi" % (z.real, z.imag)


GRIDS = ("strong", "far", "weak", "weaker", "near", "named", "echo", "sparse")


def grid(name):
    """[(kind, factor, sources)]"""
    if name == "strong":
        out = [(point_text(r, a), "1", ("1",)) for r in (0.05, 0.1, 0.2) for a in ANGLES]
        return out + [(k, "1", ("1",)) for k in ("-0.0547", "-0.2", "b", "c")]
    if name == "far":
        return [(point_text(r, a), "1", ("1",)) for r in (0.3, 0.45) for a in ANGLES]
    if name in ("weak", "weaker"):
        factors = ("1e-2",) if name == "weak" else ("1e-4", "1e-6")
        return [(point_text(r, a), f, ("1",)) for f in factors for r in (0.1, 0.3) for a in ANGLES]
    if name == "named":                                      # the branch points the pass criteria named
        return [(k, "1", ("1",)) for k in PLANTS.values()] + [("b", "1", ("1",)), ("c", "1", ("1",))]
    if name == "echo":                                # planted where the first real run had its two points
        return [(k, "1", ("1",)) for k in ("0.0272+0.0057i", "0.0142+0.0019i")]
    if name == "near":                                       # around the real crossing of solutions 1 and 2, e = 0.0236
        return [(point_text(r, a), "1", ("1",)) for r in (0.01, 0.02) for a in ANGLES]
    if name == "sparse":
        return [(point_text(r, a), "1", ("2", "p")) for r in (0.01, 0.02, 0.03, 0.06) for a in (45, 90, 135)]
    sys.exit("grids: " + ", ".join(GRIDS))


def pair_tables(tables, source):
    """For source "s12", "p13", ...: that function on the D of the pair's second solution where both are known."""
    what, i, j = source[0], int(source[1]), int(source[2])
    out = []
    for e, D, y, sig in zip(tables[j].e, tables[j].D, tables[j].y, tables[j].s):
        f, sf = value_at(tables[i], D, e)
        if f is None:
            continue
        sig = mp.sqrt((sf or 0) ** 2 + sig ** 2)
        if what == "s":
            out.append((e, D, f + y, sig))
        else:
            out.append((e, D, (f - y) ** 2, 2 * abs(f - y) * sig))
    return Table(out)


# A point must also survive noise added to the rows at this level, above solution 1's stated errors at D > 12.
FLOORS = ("0", "1e-14")


def perturbed(table, floor, seed=7):
    """The table with Gaussian noise of size floor added and no row's sigma below it."""
    import random
    if floor == "0":
        return table
    rng, f = random.Random(seed), mp.mpf(floor)
    return Table([(e, D, y + f * mp.mpf(rng.gauss(0, 1)), max(sig, f))
                  for e, D, y, sig in zip(table.e, table.D, table.y, table.s)])


def plant_case(job):
    kind, factor, source, method, floor, shape, pair = job
    mp.mp.dps = 80
    tables = planted(real_tables(), kind, pair, factor=factor, bare=shape == "bare")
    tables = {n: perturbed(t, floor) for n, t in tables.items()}
    if source == "p":
        tables[2], n = pair_tables(tables, "p12"), 2
    else:
        n = int(source)
    found = detect(tables, n, method)
    target = None if kind == "b" else kind
    if kind == "c":
        target = "-0.04+0.03i" if source == "2" else "0.02+0.04i"
    miss = ""
    if target is not None and found:
        z = complex(parse_z(target))
        miss = "%.3f" % min(abs(y - z) / abs(z) for y, _ in found)
    return {"pair": pair, "kind": kind, "shape": shape, "factor": factor, "function": source, "method": method, "floor": floor, "miss": miss,
            "found": int(bool(miss) and float(miss) <= 0.10), "points": ";".join(show(z) for z, _ in found),
            "support": ";".join(str(n_) for _, n_ in found)}


def write_csv(path, records):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def pool_map(function, jobs):
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=4) as pool:
        yield from pool.map(function, jobs)


def run_plants(name, path, floor="0", shape="pole", pair="12"):
    """pair is the pair whose jump is planted; "13" is for the sources "1" of the strong and near grids."""
    jobs = [(kind, factor, source, method, floor, shape, pair) for kind, factor, sources in grid(name)
            for source in sources for method in ("1", "2")]
    records = []
    for r in pool_map(plant_case, jobs):
        records.append(dict(table="plant-" + name, **r))
        print(r["method"], r["function"], r["factor"], r["kind"], r["miss"], r["points"], r["support"], flush=True)
        write_csv(path, records)


# The real tables.

def real_case(job):
    mp.mp.dps = 80
    real = real_tables()
    floor = job[-1]
    real = {n: perturbed(t, floor) for n, t in real.items()}
    if job[0] == "fit1":
        _, src, dst, left, _ = job
        out = []
        for f in method1(real, src, dst, a=mp.mpf(left)):
            zeros = [z for z in f["zeros"] if z.imag >= OFF_AXIS * abs(z)]
            out.append({"table": "real", "floor": floor, "pair": "%d%d" % (min(src, dst), max(src, dst)), "method": "1",
                        "function": str(src),
                        "target": str(dst), "left": left, "window": f["window"], "family": f["family"],
                        "degree": f["degree"], "rows": f["rows"], "targets": f["targets"], "wrms": "%.3g" % f["wrms"],
                        "R": "%.3g" % f["R"] if f["targets"] else "", "points": ";".join(show(z) for z in zeros)})
        return out
    _, source, left, _ = job
    if source in ("1", "2", "3"):
        t, pair = real[int(source)], ""
    else:
        t, pair = pair_tables(real, source), source[1:]
    dense = len(t.e) > 80
    windows = [("1", "1"), ("0.2", "0.2")] if dense else [("1", "1"), ("0.015", "0.015")]
    degrees = M2_DEGREES if dense else M2_SPARSE
    fits = poles_of(t.e, t.y, t.s, degrees, left, windows)
    return [{"table": "real", "floor": floor, "pair": pair, "method": "2", "function": source, "target": "", "left": left, "window": name,
             "family": "pade", "degree": m, "rows": len(t.e), "targets": "", "wrms": "%.3g" % wrms, "R": "",
             "points": ";".join(show(z) for z in zs if z.imag >= OFF_AXIS * abs(z))} for name, m, wrms, zs in fits]


def verdict_points(records):
    """The recurring off-axis points of each function by each method and floor, from the rows of the real run."""
    out = {}
    for method, function, floor in sorted({(r["method"], r["function"], r["floor"]) for r in records}):
        found = []
        for left in LEFT:
            mine = [r for r in records
                    if (r["method"], r["function"], r["floor"], r["left"]) == (method, function, floor, left)]
            if method == "1":
                mine = [r for r in mine if r["target"] == min(x["target"] for x in mine)]  # one fit serves both targets
            zs = [[complex(parse_z(t)) for t in r["points"].split(";") if t] for r in mine]
            if method == "1":
                fits = [{"zeros": z, "family": r["family"], "degree": int(r["degree"])} for r, z in zip(mine, zs)]
                found.append([(z, n) for z, n, _ in stable_points(fits)])
            else:
                found.append(recurring([(r["window"], int(r["degree"]), 0, z) for r, z in zip(mine, zs)]))
        if method == "1":
            points = []
            for z, n in found[0] + found[1]:
                if not any(abs(z - y) < 0.1 * abs(z) for y, _ in points):
                    points.append((z, n))
            points.sort(key=lambda t: -t[1])
        else:
            points = agreed(*found)
        out[method, function, floor] = points
    return out


def run_real(path):
    jobs = [("fit1", i, j, left, floor) for floor in FLOORS
            for i, j in ((1, 2), (2, 1), (1, 3), (3, 1), (2, 3), (3, 2)) for left in LEFT]
    jobs += [("fit2", source, left, floor) for floor in FLOORS
             for source in ("1", "2", "3", "s12", "p12", "s13", "p13", "s23", "p23") for left in LEFT]
    records = [r for out in pool_map(real_case, jobs) for r in out]
    write_csv(path, records)


# The difference test. Two sheets that are joined at e* have Delta_i - Delta_j = sqrt(p), singular at e*; a polynomial
# that fits the difference on the real rows bounds how close to them such a point can be, as far as plants show.

DIFF_RADII = (0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.1)
DIFF_ANGLES = (10, 45, 90, 135, 170)
EXTRA = 2                                                    # degrees a plant is given beyond the real difference's


def difference_rows(tables, pair):
    """(e, Delta_i - Delta_j, sigma) on the D of solution j's rows where solution i is known."""
    i, j = E_PAIRS[pair]
    out = []
    for e, D, y, sig in zip(tables[j].e, tables[j].D, tables[j].y, tables[j].s):
        f, sf = value_at(tables[i], D, e)
        if f is not None:
            out.append((e, f - y, mp.sqrt((sf or 0) ** 2 + sig ** 2)))
    return out


def polynomial_wrms(rows_, n):
    """rms of residual / sigma of the weighted least-squares polynomial of degree n."""
    es = [r[0] for r in rows_]
    lo, hi = min(es), max(es)
    A, b = mp.matrix(len(rows_), n + 1), mp.matrix(len(rows_), 1)
    for k, (e, d, sig) in enumerate(rows_):
        t = (2 * e - hi - lo) / (hi - lo)
        v = [mp.mpf(1), t]
        for _ in range(n - 1):
            v.append(2 * t * v[-1] - v[-2])
        for c in range(n + 1):
            A[k, c] = v[c] / sig
        b[k] = d / sig
    r = A * mp.lu_solve(A.T * A, A.T * b) - b
    return float(mp.sqrt(mp.fdot(r, r) / len(rows_)))


def first_degree(rows_, stop=None):
    """(degree, wrms) of the first polynomial degree from 2 with wrms <= ACCEPT, with 3 rows to spare; else the best."""
    best = None
    for n in range(2, min(len(rows_) - 3, stop or len(rows_)) + 1):
        w = polynomial_wrms(rows_, n)
        if w <= ACCEPT:
            return n, w
        if best is None or w < best[1]:
            best = (n, w)
    return None, best[1]


def difference_case(job):
    pair, kind, factor, shape, real_degree = job
    mp.mp.dps = 60
    rows_ = difference_rows(planted(real_tables(), kind, pair, factor=factor, bare=shape == "bare"), pair)
    degree, wrms = first_degree(rows_, real_degree + EXTRA)
    return {"table": "difference-plant", "pair": pair, "kind": kind, "shape": shape, "factor": factor, "rows": len(rows_),
            "degree": "" if degree is None else degree, "wrms": "%.3g" % wrms, "excluded": int(degree is None)}


def run_difference(path, pair_name):
    mp.mp.dps = 60
    real = real_tables()
    records, jobs = [], []
    for pair in (pair_name,):
        rows_ = difference_rows(real, pair)
        degree, wrms = first_degree(rows_)
        records.append({"table": "difference-real", "pair": pair, "kind": "", "shape": "", "factor": "", "rows": len(rows_),
                        "degree": degree, "wrms": "%.3g" % wrms, "excluded": ""})
        print(pair, "real: rows", len(rows_), "e from %.3g to %.3g" % (min(r[0] for r in rows_),
              max(r[0] for r in rows_)), "degree", degree, "wrms %.2g" % wrms, flush=True)
        kinds = [point_text(r, a) for r in DIFF_RADII for a in DIFF_ANGLES]
        jobs += [(pair, k, f, shape, degree) for k in kinds for f in ("1", "1e-2", "1e-4") for shape in ("pole", "bare")]
        jobs += [(pair, "b", "1", "pole", degree)]
    records += list(pool_map(difference_case, jobs))
    write_csv(path, records)


def run_table(directory, path=None):
    """Put the runs' CSVs of one directory into data/solution_sheets.csv."""
    names = ["accuracy.csv", "real.csv"] + ["difference_%s.csv" % p for p in E_PAIRS] + ["plants_%s_%s.csv" % (g, f) for g in GRIDS[:-1] for f in FLOORS] \
        + ["plants_%s_%s_%s.csv" % (g, v, f) for g in ("near", "strong") for v in ("bare", "13") for f in FLOORS] \
        + ["plants_sparse_0.csv", "plants_echo_1e-10.csv"]
    records = []
    for name in names:
        with open(os.path.join(directory, name), newline="") as f:
            records += list(csv.DictReader(f))
    columns = ["table", "pair", "method", "floor", "function", "target", "kind", "shape", "factor", "left", "window", "family",
               "degree", "rows", "targets", "wrms", "R", "miss", "found", "excluded", "points", "support", "median",
               "p90", "max"]
    with open(path or os.path.join(DATA, "solution_sheets.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns, restval="", lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    print(len(records), "rows")


def run_score(path=None):
    """The numbers of the note, from data/solution_sheets.csv."""
    with open(path or os.path.join(DATA, "solution_sheets.csv"), newline="") as f:
        records = list(csv.DictReader(f))
    real = [r for r in records if r["table"] == "real"]
    points = verdict_points(real)
    print("real rows: recurring points, without and with added noise")
    for method, function in sorted({(k[0], k[1]) for k in points}):
        sets = [points[method, function, floor] for floor in FLOORS]
        both = [show(z) for z, _ in sets[0] if any(abs(z - y) < 0.1 * abs(z) for y, _ in sets[1])]
        if any(sets):
            print("  method", method, "function", function, *("floor %s: %s;" % (fl, " ".join(
                "%s(%d)" % (show(z), n) for z, n in pts[:4]) or "none") for fl, pts in zip(FLOORS, sets)),
                "in both:", " ".join(both) or "none")
        else:
            print("  method", method, "function", function, "none")
    print("forecast of the other solution, accepted fits without added noise: R = 1 means no information")
    for direction in ("12", "21", "13", "31", "23", "32"):
        mine = [r for r in real if r["method"] == "1" and r["floor"] == "0" and r["function"] + r["target"] == direction]
        good = sorted(float(r["R"]) for r in mine if r["R"] and float(r["wrms"]) <= ACCEPT)
        print("  %s targets %s fits %d R min %.3g median %.3g" %
              (direction, mine[0]["targets"], len(good), good[0], good[len(good) // 2]))
    plants = [r for r in records if r["table"].startswith("plant-")]
    runs = {}                                 # (method, function, factor, kind) -> one row per floor and shape
    for r in plants:
        runs.setdefault((r["pair"] or "12", r["method"], r["function"], r["factor"], r["kind"]), []).append(r)

    def zs(text):
        return [complex(parse_z(t)) for t in text.split(";") if t]

    print("planted: found = within 10% of |e*| in every run of that plant (floors, and bare shape where run)")
    region, false = {}, {}
    for (pair, method, function, factor, kind), mine in sorted(runs.items()):
        found = all(r["found"] == "1" for r in mine)
        # a false point: recurs without and with noise, in one shape, away from every planted branch point
        truth = [complex(parse_z(PLANTS.get(kind, kind)))] if kind not in ("b", "c") else \
            ([complex(0.02, 0.04)] if kind == "c" else [])
        wrong = []
        for shape in sorted({r["shape"] or "pole" for r in mine}):
            sets = [zs(r["points"]) for r in mine if (r["shape"] or "pole") == shape]
            wrong += [z for z in sets[0] if all(any(abs(z - y) < 0.1 * abs(z) for y in other) for other in sets[1:])
                      and len(sets) > 1 and not any(min(abs(z - t), abs(z - t.conjugate())) < 0.1 * abs(t)
                                                    for t in truth)]
        if len(mine) > len({r["shape"] or "pole" for r in mine}):       # one run cannot show that a point recurs
            n = false.setdefault((pair, method, function), [0, 0])
            n[0] += bool(wrong)
            n[1] += 1
        if wrong:
            print("  false point: pair %s method %s function %s factor %s %s: %s" %
                  (pair, method, function, factor, kind, " ".join(show(z) for z in wrong)))
        if kind in ("b", "c"):
            print("  control %s pair %s method %s function %s: points %s" % (kind, pair, method, function, " | ".join(
                "%s %s: %s" % (r["shape"] or "pole", r["floor"], r["points"] or "none") for r in mine)))
        elif "i" not in PLANTS.get(kind, kind):
            print("  real e* %s pair %s method %s function %s: %s" %
                  (kind, pair, method, function, "found" if found else "-"))
        else:
            z = complex(parse_z(PLANTS.get(kind, kind)))
            key = (pair, method, function, factor, round(abs(z), 3))
            region.setdefault(key, []).append((round(cmath.phase(z) * 180 / cmath.pi), found, len(mine)))
    for (pair, method, function, factor, radius), angles in sorted(region.items()):
        print("  pair %s method %s function %s factor %-4s |e*| %-5g found at %-24s not at %-20s runs %d" %
              (pair, method, function, factor, radius,
               ",".join(str(a) for a, f, _ in sorted(angles) if f) or "none",
               ",".join(str(a) for a, f, _ in sorted(angles) if not f) or "none", max(n for _, _, n in angles)))
    for (pair, method, function), (bad, total) in sorted(false.items()):
        print("  pair %s method %s function %s: false points in %d of %d plants" %
              (pair, method, function, bad, total))
    print("difference test")
    for r in records:
        if r["table"] == "difference-real":
            print("  pair", r["pair"], "real difference: degree", r["degree"], "wrms", r["wrms"], "rows", r["rows"])
    for pair in E_PAIRS:
        for factor in ("1", "1e-2", "1e-4"):
            mine = [r for r in records if r["table"] == "difference-plant" and r["pair"] == pair
                    and r["factor"] == factor and r["kind"] != "b"]
            for shape in ("pole", "bare", "both"):
                table = {}
                for r in mine:
                    z = complex(parse_z(r["kind"]))
                    ok = table.setdefault(round(abs(z), 3), {})
                    if shape in ("both", r["shape"]):
                        ok[r["kind"]] = min(ok.get(r["kind"], 1), int(r["excluded"]))
                print("  pair %s factor %-4s %-4s excluded angles of %d per radius: %s" % (pair, factor, shape,
                      len(DIFF_ANGLES), ", ".join("%g: %d" % (k, sum(v.values())) for k, v in sorted(table.items()))))
        b = [r for r in records if r["table"] == "difference-plant" and r["pair"] == pair and r["kind"] == "b"]
        print("  pair %s unrelated functions excluded (smooth difference fits if 0): %s" % (pair, b[0]["excluded"]))


# Checks. Each can fail: --mutate=sheet, noise, branch or smooth must give exit 1.

def check(mutate=None):
    mp.mp.dps = 80
    real = real_tables()
    bad = []

    exact = planted(real, "0.05+0.10i", "12", base="simple", mutate="exact")
    if mutate == "sheet":
        t = exact[2]
        exact[2] = Table([(e, D, y + mp.mpf("1e-3"), s) for e, D, y, s in zip(t.e, t.D, t.y, t.s)])
    best = min(f["R"] for f in method1(exact, 1, 2, roots=False))
    print("second root on a noise-free plant: best R = %.2g (must be below 1e-6)" % best)
    if not best < 1e-6:
        bad.append("second root")

    z = complex(0.02, 0.03)
    tables = planted(real, "0.02+0.03i", "12", mutate="noise" if mutate == "noise" else None)
    for method in ("1", "2"):
        found = detect(tables, 1, method)
        near = min((abs(y - z) / abs(z) for y, _ in found), default=None)
        print("method %s, planted 0.02+0.03i: nearest found point %s of |e*| away (must be within 0.1)" %
              (method, "none" if near is None else "%.3f" % near))
        if near is None or near > 0.1:
            bad.append("method %s planted" % method)

    tables = planted(real, "0.02+0.03i" if mutate == "branch" else "b", "12")
    for method in ("1", "2"):
        found = detect(tables, 1, method)
        print("method %s, unrelated functions: %d points (must be 0)" % (method, len(found)))
        if found:
            bad.append("method %s control" % method)

    mp.mp.dps = 60
    degree, _ = first_degree(difference_rows(real, "12"))
    tables = planted(real, "b" if mutate == "smooth" else "0.0272+0.0057i", "12", bare=True)
    plant_degree, wrms = first_degree(difference_rows(tables, "12"), degree + EXTRA)
    print("difference test: real degree %s, planted join fits at degree %s (must be none up to %d)" %
          (degree, plant_degree, degree + EXTRA))
    if plant_degree is not None:
        bad.append("difference test")

    print("FAIL: " + ", ".join(bad) if bad else "all checks pass")
    return 1 if bad else 0


if __name__ == "__main__":
    command = sys.argv[1] if len(sys.argv) > 1 else ""
    options = dict(a[2:].split("=", 1) for a in sys.argv[2:])
    if command == "accuracy":
        accuracy(options.get("out"))
    elif command == "plants":
        run_plants(options["grid"], options["out"], options.get("floor", "0"), options.get("shape", "pole"),
                   options.get("pair", "12"))
    elif command == "real":
        run_real(options["out"])
    elif command == "difference":
        run_difference(options["out"], options["pair"])
    elif command == "table":
        run_table(options["runs"], options.get("out"))
    elif command == "score":
        run_score(options.get("table"))
    elif command == "check":
        sys.exit(check(options.get("mutate")))
    else:
        sys.exit("commands: accuracy [--out=F]; plants --grid=G --out=F [--floor=1e-14] [--shape=bare]; real --out=F; "
                 "difference --pair=12|13|23 --out=F; table --runs=DIR; score; check [--mutate=sheet|noise|branch|smooth]")
