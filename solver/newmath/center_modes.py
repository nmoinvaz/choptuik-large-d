#!/usr/bin/env python3
"""Decaying modes of a steady self-similar core against the beat after a reversal (notes/CENTER_MODES.md, #1326).

n = D - 2, F the rate of the center, tau = -ln T with T the proper time left at the center, z = ln(r/T) at fixed field.
A mode is a disturbance e^(lambda tau) of the core of constant F that is regular at the center and has no wave coming in.
At large z the core tends to a static one through powers e^(g z), and the disturbance is there a forced part, driven by
the change of F, and two waves e^(gamma z): an outgoing and an incoming one,

    (F^2 - 1) gamma^2 + (n F^2 - 2 lambda) gamma + 2 n F^2 - lambda^2 = 0 .

The forced part and the outgoing wave are series in the powers of the core, as in Frobenius' method. The disturbance is
integrated from the center to zm, and Delta(lambda) = det(outgoing, disturbance - forced) is zero exactly where nothing
comes in. Zeros are counted with the argument principle, with the poles of the series at their resonances added back.

    center_modes.py check [--mutate=series|shift|forced|incoming|count|window]  the method against known answers
    center_modes.py modes D F [--left=-6]       every complex mode of one core with Re lambda > left, 0.03 < Im < 12
    center_modes.py write [--procs N]           center_modes.csv: the modes at the rates of the turns, about an hour
    center_modes.py fit [--mutate=planted]      the least damped complex mode against the beat, from center_modes.csv
    center_modes.py plot [--check]              center_modes.svg, from center_modes.csv

A command exits 1 when a bar is missed and 2 when an input is missing; each --mutate= must exit 1. Numpy and scipy,
float64. The modes are numerical: windows are varied, but nothing is enclosed."""
import csv
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
OUT, SVG = os.path.join(HERE, "center_modes.csv"), os.path.join(HERE, "center_modes.svg")
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
ORDER, MATCH = 12, 2.0  # order of the series in the powers of the core, and the largest place zm of the matching
BOTTOM, TOP, LEFT = 0.03, 12.0, -6.0  # the box of the search: BOTTOM < Im lambda < TOP, Re lambda > LEFT
# D: measured time between the first two turns; F at the first turn, midway, at the second (top stored solution; D 5.4
# has none there, so its beat and F are the quoted ones)
BEAT = {3.8: 0.62, 4.0: 0.74, 4.5: 1.04, 5.0: 1.39, 5.4: 1.71}


def rates_of_core(n, F):
    """the two powers g of the tail of the steady core"""
    return np.roots([F * F - 1, n * F * F, 2 * n * F * F]).astype(complex)


def segment(n, F):
    m = math.sqrt((2 - n / 4) * n * (F * F - 1))
    return n / 2 - m, n / 2 + m


def waves(n, F, lam):
    """(outgoing, incoming) gamma, continued from large Re lambda with the cut on the real segment"""
    d = complex(lam) - n / 2
    m = math.sqrt(n * (2 - n / 4) * (F * F - 1))
    S = np.sqrt(d - m) * np.sqrt(d + m)
    base = lam - n * F * F / 2
    return (base - F * S) / (F * F - 1), (base + F * S) / (F * F - 1)


def conv(X, Y, j, k):
    return np.sum(X[:j + 1, :k + 1] * Y[j::-1, k::-1])


def orders(K):
    return [(j, s - j) for s in range(1, K + 1) for j in range(s + 1)]


def value(X, z):
    return np.polynomial.polynomial.polyval2d(z[0], z[1], X)


class Core:
    """the steady core of rate F: p - 1, m - 1, y - 1 as series sum X[j, k] z1^j z2^k with z1' = g1 z1, z2' = g2 z2"""

    def __init__(self, n, F, K=ORDER):
        self.n, self.F, self.K = n, F, K
        g1, g2 = self.g = rates_of_core(n, F)
        P, M, Y = (np.zeros((K + 1, K + 1), complex) for _ in range(3))
        mu = np.add.outer(g1 * np.arange(K + 1), g2 * np.arange(K + 1))
        dP, dM = P.copy(), M.copy()
        for j, k in orders(K):
            g = mu[j, k]
            a11, a12 = (1 / F - 1) * g - (1 - F) - n / 2, -(1 + F) + n / 2
            if j + k == 1:
                P[j, k], M[j, k], N = 1.0, -a11 / a12, 0
            else:
                N = conv(P, M, j, k)
                r1 = -conv(M, dP, j, k) / F + conv(Y, P, j, k)
                r2 = -conv(P, dM, j, k) / F - conv(Y, M, j, k)
                A = [[a11, a12], [(1 - F) - n / 2, (1 / F + 1) * g + (1 + F) + n / 2]]
                P[j, k], M[j, k] = np.linalg.solve(np.array(A), [r1 + N, r2 - N])
            Y[j, k] = (1 - F) * P[j, k] + (1 + F) * M[j, k] + N
            dP[j, k], dM[j, k] = g * P[j, k], g * M[j, k]
        if MUT == "series":
            P[2, 0] *= 1.01
        self.mu, self.P, self.M, self.Y, self.dP, self.dM = mu, P, M, Y, dP, dM

    def disturbance(self, lam, gam, forced):
        """(p1, m1) = e^(gam z) sum (a, b) z1^j z2^k: a wave (gam one of the two), or with gam = 0 the forced part"""
        n, F, mu, P, M, Y, dP, dM = self.n, self.F, self.mu, self.P, self.M, self.Y, self.dP, self.dM
        a, b, c, N, a1, b1 = (np.zeros((self.K + 1, self.K + 1), complex) for _ in range(6))
        if not forced:
            a[0, 0] = n / 2 * (lam - n) + n * (F + 1)
            b[0, 0] = -(lam - n) * ((1 / F - 1) * gam + lam / F - n / 2) + n * (F - 1)
            N[0, 0] = (F - 1) * a[0, 0] - (F + 1) * b[0, 0]
            c[0, 0] = n * N[0, 0] / (lam - n)
            a1[0, 0], b1[0, 0] = (gam + lam) * a[0, 0], (gam + lam) * b[0, 0]
        for j, k in orders(self.K):
            g = mu[j, k] + gam
            r1 = -conv(M, a1, j, k) / F - conv(dP, b, j, k) / F + conv(P, c, j, k) + conv(Y, a, j, k)
            r2 = -conv(P, b1, j, k) / F - conv(dM, a, j, k) / F - conv(M, c, j, k) - conv(Y, b, j, k)
            low = -conv(a, M, j, k) - conv(b, P, j, k)
            if forced:
                r1 += (dP[j, k] + conv(M, dP, j, k)) / F ** 2
                r2 += (dM[j, k] + conv(P, dM, j, k)) / F ** 2
                low += (P[j, k] - M[j, k]) * (1.01 if MUT == "forced" else 1)
            r3 = n * low + conv(Y, N + c, j, k)
            A = [[(1 / F - 1) * g + lam / F - n / 2, n / 2, -1],
                 [-n / 2, (1 / F + 1) * g + lam / F + n / 2, 1],
                 [-n * (F - 1), n * (F + 1), lam - n]]
            a[j, k], b[j, k], c[j, k] = np.linalg.solve(np.array(A), [r1, r2, r3])
            N[j, k] = (F - 1) * a[j, k] - (F + 1) * b[j, k] + low
            a1[j, k], b1[j, k] = (g + lam) * a[j, k], (g + lam) * b[j, k]
        return a, b

    def place(self, p, m):
        """(z1, z2) of the tail at which the core has p and m"""
        A = [[self.P[1, 0], self.P[0, 1]], [self.M[1, 0], self.M[0, 1]]]
        z = np.linalg.solve(np.array(A), [p - 1, m - 1])
        for _ in range(40):
            here = np.array([value(self.P, z), value(self.M, z)])
            J = np.empty((2, 2), complex)
            for i in range(2):
                d = z.copy()
                d[i] += 1e-7
                J[:, i] = (np.array([value(self.P, d), value(self.M, d)]) - here) / 1e-7
            step = np.linalg.solve(J, here - [p - 1, m - 1])
            z = z - step
            if np.max(np.abs(step)) < 1e-14 * np.max(np.abs(z)):
                break
        return z


def integrate(n, F, lam, zm, z0=-9.0, rtol=1e-12):
    """(p, m, E, p1, m1, E1) at zm from the regular center, the change of F being 1"""
    def rhs(z, s):
        p, m, E, p1, m1, E1 = s
        y, v = (n - 1) * np.expm1(E), np.exp(E)
        y1, P, Q, P1, Q1 = (n - 1) * v * E1, (p + m) / 2, (p - m) / 2, (p1 + m1) / 2, (p1 - m1) / 2
        A, B = (y - 1) * P, (y + n - 1) * Q
        A1, B1 = y1 * P + (y - 1) * P1, y1 * Q + (y + n - 1) * Q1
        u, w = (A + B) / (m / F - 1), (B - A) / (p / F + 1)
        u1 = (A1 + B1 - m / F * lam * p1 - (m1 / F - m / F ** 2) * u) / (m / F - 1)
        w1 = (B1 - A1 - p / F * lam * m1 - (p1 / F - p / F ** 2) * w) / (p / F + 1)
        return np.array([u, w, p * m - y, u1, w1, p1 * m + p * m1 - y1])

    e = math.exp(z0)
    a = e * e / (n + 1)
    s0 = np.array([F * (e + a), F * (e - a), F * F * a, e + a * (1 + lam), e - a * (1 + lam), 2 * F * a], complex)
    sol = solve_ivp(rhs, (z0, zm), s0, method="DOP853", rtol=rtol, atol=1e-18)
    assert sol.success, sol.message
    return sol.y[:, -1]


def match(n, F):
    """where to match. The incoming wave falls against the outgoing one as e^((in - out) z) on the left of the box, and
    must stay far above rounding there"""
    out, inn = waves(n, F, LEFT)
    return min(MATCH, max(1.0, 14 / abs(inn - out)))


class Delta:
    """Delta(lambda) of one core; sheet 1 takes the other root, which is the continuation through the cut"""

    def __init__(self, n, F, sheet=0, K=ORDER, zm=None, z0=-9.0, rtol=1e-12):
        self.core, self.sheet, self.zm, self.z0, self.rtol, self.seen = Core(n, F, K), sheet, zm or match(n, F), z0, rtol, {}

    def parts(self, lam):
        """(disturbance - forced) and the outgoing wave, both (p1, m1) at zm"""
        C = self.core
        s = integrate(C.n, C.F, lam, self.zm, self.z0, self.rtol)
        z = C.place(s[0], s[1])
        out = waves(C.n, C.F, lam)[self.sheet]
        a, b = C.disturbance(lam, 0, True)
        rest = np.array([s[3] - value(a, z), s[4] - value(b, z)])
        a, b = C.disturbance(lam, out, False)
        return rest, np.array([value(a, z), value(b, z)])

    def __call__(self, lam):
        if lam not in self.seen:
            rest, wave = self.parts(lam)
            self.seen[lam] = wave[0] * rest[1] - wave[1] * rest[0]
        return self.seen[lam]

    def resonances(self, box):
        """where the series may have a pole: the forced part's power, or the outgoing one's, meets an incoming wave"""
        C = self.core
        n, F, out = C.n, C.F, []
        for j, k in orders(C.K):
            mu = j * C.g[0] + k * C.g[1]
            far = [-mu + s * F * np.sqrt(mu * mu + n * mu + 2 * n) for s in (1, -1)]
            near = [n / 2 + s * np.sqrt((mu * (F * F - 1) / (2 * F)) ** 2 + n * (2 - n / 4) * (F * F - 1)) for s in (1, -1)]
            for lam, forced in [(x, True) for x in far] + [(x, False) for x in near]:
                if not (box[0] < lam.real < box[1] and box[2] < lam.imag < box[3]):
                    continue
                g = waves(n, F, lam)
                miss = g[1 - self.sheet] - mu - (0 if forced else g[self.sheet])
                if abs(miss) < 1e-8 * (1 + abs(mu)) and all(abs(lam - x) > 1e-9 for x in out):
                    out.append(lam)
        return out

    def poles(self, box):
        """[(pole, order)] in the box; a resonance whose residue vanishes has order 0 and is left out. The probes are far
        closer than any zero that a search could tell from the pole"""
        out = []
        for x in self.resonances(box):
            grow = abs(self(x + 1e-8 * np.exp(0.7j))) / abs(self(x + 1e-5 * np.exp(0.7j)))
            if grow > 3:
                out.append((x, max(1, round(math.log(grow) / math.log(1000)))))
        return out


def winding(f, box):
    """turns of the phase of f around the box (left, right, bottom, top), with steps refined until the phase moves < 0.8"""
    c = [box[0] + 1j * box[2], box[1] + 1j * box[2], box[1] + 1j * box[3], box[0] + 1j * box[3]]
    total = 0.0
    for a, b in zip(c, c[1:] + c[:1]):
        pts = [a + (b - a) * t for t in np.linspace(0, 1, max(3, int(abs(b - a) / 0.5) + 2))]
        vals = [f(x) for x in pts]
        i = 0
        while i < len(pts) - 1:
            d = np.angle(vals[i + 1] / vals[i])
            if abs(d) > 0.8 and abs(pts[i + 1] - pts[i]) > 1e-5:
                mid = (pts[i] + pts[i + 1]) / 2
                pts.insert(i + 1, mid)
                vals.insert(i + 1, f(mid))
                continue
            total += d
            i += 1
    return total / (2 * np.pi)


def secant(f, a, b):
    fa, fb = f(a), f(b)
    for _ in range(40):
        if fb == fa:
            break
        a, fa, b = b, fb, b - fb * (b - a) / (fb - fa)
        fb = f(b)
        if abs(b - a) < 1e-9:
            return b
    return None


def zeros(D_, box):
    """every zero of Delta in the box: the poles are multiplied out, then the box is halved until each part holds one"""
    poles = [] if MUT == "count" else D_.poles(box)

    def clean(x):
        return D_(x) * np.prod([(x - p) ** o for p, o in poles])

    return halve(clean, box)


def halve(f, box):
    count = winding(f, box)
    assert abs(count - round(count)) < 0.05 and count > -0.5, f"winding {count:.2f} in {box}"
    count = round(count)
    if count == 0:
        return []
    wide, high = box[1] - box[0], box[3] - box[2]
    if count == 1 and max(wide, high) < 2.5:
        mid = complex((box[0] + box[1]) / 2, (box[2] + box[3]) / 2)
        x = secant(f, mid, mid + 0.04 + 0.03j)
        if x is not None and box[0] < x.real < box[1] and box[2] < x.imag < box[3]:
            return [x]
    if max(wide, high) < 2e-3:
        raise RuntimeError(f"count {count} in {box}")
    cut = 0.4871  # off the middle, so that a symmetric pair does not sit on the edge
    if wide >= high:
        x = box[0] + cut * wide
        halves = (box[0], x, box[2], box[3]), (x, box[1], box[2], box[3])
    else:
        y = box[2] + cut * high
        halves = (box[0], box[1], box[2], y), (box[0], box[1], y, box[3])
    found = halve(f, halves[0]) + halve(f, halves[1])
    assert len(found) == count, f"{len(found)} zeros found of {count} in {box}"
    return found


def modes(n, F, left=LEFT, sheet=0, **window):
    """complex modes with Re lambda > left and BOTTOM < Im lambda < TOP, least damped first"""
    D_ = Delta(n, F, sheet, **window)
    right = segment(n, F)[1] + 1.0
    return sorted(zeros(D_, (left, right, BOTTOM, TOP)), key=lambda x: -x.real)


def verdict(ok, line):
    print(("ok   " if ok else "FAIL ") + line)
    return bool(ok)


def check():
    n, F, ok = 2.0, 3.0, True
    C = Core(n, F)
    s, t = integrate(n, F, 1.0, 2.0), integrate(n, F, 1.0, 3.0)
    z = C.place(s[0], s[1]) * np.exp(C.g)
    miss = max(abs(value(C.P, z) + 1 - t[0]), abs(value(C.M, z) + 1 - t[1]))
    ok &= verdict(miss < 1e-10, f"1. the series of the core from z = 2 against the integration to z = 3: {miss:.1e} (bar 1e-10)")

    lam = 1.05 if MUT == "shift" else 1.0
    for zm in (1.0, 2.0, 3.0):
        D_ = Delta(n, F, zm=zm)
        rest, _ = D_.parts(lam)
        size = np.abs(integrate(n, F, lam, zm)[3:5]).max()
        rel = np.abs(rest).max() / size
        ok &= verdict(rel < 1e-5, f"2. time shift, lambda = {lam}: disturbance less forced part at z = {zm:g} over the disturbance {rel:.1e} (bar 1e-5)")

    # where Re lambda > n/2 the incoming wave is the larger one far out, so plain integration reads it with no series
    for lam in (3 + 4j, 4 + 6j):
        D_ = Delta(n, F, K=16)
        rest, wave = D_.parts(lam)
        inner = waves(n, F, lam)[1]
        a, b = D_.core.disturbance(lam, inner, False)
        s = integrate(n, F, lam, MATCH)
        Z = D_.core.place(s[0], s[1])
        series = np.linalg.solve(np.array([wave, [value(a, Z), value(b, Z)]]).T, rest)[1] * np.exp(-inner * MATCH) * (1.001 if MUT == "incoming" else 1)
        h = np.array([n / 2 * (lam - n) + n * (F + 1), -(lam - n) * ((1 / F - 1) * inner + lam / F - n / 2) + n * (F - 1)])
        misses = [np.abs(integrate(n, F, lam, x)[3] / h[0] * np.exp(-inner * x) / series - 1) for x in (6.0, 8.0, 10.0)]
        ok &= verdict(misses[2] < 2e-5 and misses[0] > misses[1] > misses[2],
                      f"3. incoming wave at lambda = {lam}: series against plain integration to z = 6, 8, 10: {' '.join(f'{x:.1e}' for x in misses)} (bar: falls, under 2e-5)")

    try:
        left = [x for x in modes(n, F, left=-6.0) if x.real < -3.9]
        mirror = zeros(Delta(n, F, 1), (n + 3.9, n + 6.0, BOTTOM, TOP))
    except (RuntimeError, AssertionError) as e:
        return verdict(False, f"4. count and search: {e}")
    pairs = [min((abs(n - x.conjugate() - y) for y in mirror), default=9) for x in left]
    ok &= verdict(len(left) >= 3 and len(mirror) == len(left) and max(pairs, default=9) < 1e-6,
                  f"4. count and search: {len(left)} zeros left of -3.9 on the first sheet, {len(mirror)} mirrored on the second (bar: 3 or more, equal, n - conj within 1e-6)")

    base = min(left, key=lambda x: -x.real)
    moved = []
    for window in (dict(zm=1.5), dict(zm=3.0), dict(K=8 if MUT != "window" else 2), dict(K=16), dict(z0=-11.0), dict(rtol=1e-10)):
        x = secant(Delta(n, F, **window), base + 0.01, base + 0.008 + 0.01j)
        moved.append(9.0 if x is None else abs(x - base))
    ok &= verdict(max(moved) < 1e-6, f"5. the zero {base:.5f} under zm 1.5 and 3, order 8 and 16, start -11, tolerance 1e-10: moves {max(moved):.1e} (bar 1e-6)")
    return ok


def turn_rates():
    """{D: (F at the first turn, midway to the second, at the second)} of the top stored solution"""
    argv, sys.argv = sys.argv, sys.argv[:1]
    import center_ringing as R
    sys.argv = argv
    out = {}
    for D in BEAT:
        if D not in {d for d, _ in R.S}:
            out[D] = (1.7, 1.7, 1.7)
            continue
        S = R.S[D, max(R.solutions(D))]
        z, t = R.start(S)[0], [x for x, _ in R.turns(S)][:2]
        out[D] = tuple(float(abs(S(z + x)[0])) for x in (t[0], (t[0] + t[1]) / 2, t[1]))
    return out


def measured():
    """{D: (frequency pi/beat, swing over the swing before)}; the swings of the top stored solution"""
    argv, sys.argv = sys.argv, sys.argv[:1]
    import center_ringing as R
    sys.argv = argv
    out = {}
    for D, s in BEAT.items():
        ratio = float("nan")
        if D in {d for d, _ in R.S}:
            ratio = R.pairs(R.S[D, max(R.solutions(D))])[0][2]
        out[D] = (math.pi / s, ratio)
    return out


def one(job):
    D, where, F, sheet = job
    try:
        return job, modes(D - 2, F, sheet=sheet), ""
    except (RuntimeError, AssertionError) as e:
        return job, [], str(e)


def write(procs):
    F = turn_rates()
    jobs = [(D, w, F[D][i], 0) for D in BEAT for i, w in enumerate(("first", "mid", "second")) if D != 5.4 or w == "mid"]
    jobs += [(D, "range", x, 0) for D in (4.0, 5.0) for x in (1.7, 2.5, 3.5)]
    jobs += [(D, "mid", F[D][1], 1) for D in BEAT]
    failed = 0
    rows = []
    for D, (w, ratio) in measured().items():
        rows.append(("beat", D, "", "", "", w, "" if math.isnan(ratio) else ratio))
    with ProcessPoolExecutor(procs) as pool:
        for (D, where, x, sheet), found, error in pool.map(one, jobs):
            lo, hi = segment(D - 2, x)
            failed += bool(error)
            if not error:
                rows.append(("segment" if not sheet else "segment2", D, where, x, "", lo, hi))
            rows += [("mode" if not sheet else "mode2", D, where, x, i, z.real, z.imag) for i, z in enumerate(found)]
            print(f"D {D:g} {where:<6} sheet {sheet + 1} F {x:.3f}: {error or f'{len(found)} modes, first {found[:2]}'}", flush=True)
            with open(OUT, "w", newline="") as out:
                w_ = csv.writer(out, lineterminator="\n")
                w_.writerow(("quantity", "D", "where", "F", "index", "re_or_omega", "im_or_ratio"))
                w_.writerows([[f"{v:.9g}" if isinstance(v, float) else v for v in r] for r in rows])
    return verdict(not failed, f"{len(jobs) - failed} of {len(jobs)} cores counted")


def read():
    if not os.path.exists(OUT):
        print("center_modes.csv is missing: run write")
        sys.exit(2)
    with open(OUT) as f:
        rows = list(csv.DictReader(f))
    beat = {float(r["D"]): (float(r["re_or_omega"]), float(r["im_or_ratio"] or "nan")) for r in rows if r["quantity"] == "beat"}
    found = {}
    for r in rows:
        if r["quantity"] == "segment":
            found.setdefault((float(r["D"]), r["where"], float(r["F"])), [])
        if r["quantity"] == "mode":
            found[float(r["D"]), r["where"], float(r["F"])].append(complex(float(r["re_or_omega"]), float(r["im_or_ratio"])))
    return beat, found


def fit():
    beat, found = read()
    print("   D    F at    F      beat w  swing ratio | least damped mode  w/beat-1  swing ratio | nearest frequency of any mode  its swing ratio")
    ok_any, fits = True, 0
    for (D, where, F), z in sorted(found.items()):
        w, ratio = beat[D]
        if MUT == "planted":
            z = z + [complex(math.log(ratio if ratio == ratio else 0.2) * w / math.pi, 1.02 * w)]
            z.sort(key=lambda x: -x.real)
        if not z:
            print(f"   {D:<4g} {where:<7} {F:<6.3f} {w:<7.3f} {ratio:<11.3f} | no complex mode with Re lambda > {LEFT:g}")
            continue
        first, near = z[0], min(z, key=lambda x: abs(x.imag / w - 1))

        def swing(x):
            return math.exp(x.real * math.pi / x.imag)

        print(f"   {D:<4g} {where:<7} {F:<6.3f} {w:<7.3f} {ratio:<11.3f} | {first.real:7.3f} {first.imag:6.3f}  {100 * (first.imag / w - 1):+7.1f} %  {swing(first):.2g}"
              f"{'':6}| {near.real:7.3f} {near.imag:6.3f} {100 * (near.imag / w - 1):+7.1f} %  {swing(near):.2g}")
        if where != "range":
            fits += abs(first.imag / w - 1) <= 0.10 and (ratio != ratio or 0.5 <= swing(first) / ratio <= 2)
    ok_any = verdict(fits == 0, f"the least damped complex mode has the beat's frequency within 10 % and its swing ratio within a factor 2 in {fits} cases (bar 0: the idea is refuted)")
    return ok_any


def plot(check_only):
    import data_graphs as G
    beat, found = read()
    svg = G.Svg(900)
    svg.text(20, 26, "The beat of the center after a reversal is no decaying mode of a steady core", size=16, fill=G.INK, weight="bold")
    svg.text(20, 46, "mode: a disturbance e^(λτ), regular at the center, with no wave coming in; core taken at the F midway between the first two turns")
    colors = (G.SERIES[0], G.SERIES[1], G.SERIES[-1])
    panels = (("how fast it oscillates", "frequency (radians per unit of τ)", (0, 12)), ("how fast it dies", "swing over the swing before", (1e-4, 1, "log")))
    for i, (title, unit, span) in enumerate(panels):
        x, y, w, h = 70 + i * 450, 112, 360, 300
        sx, sy = G.axes(svg, x, y, w, h, (3.6, 5.6), span, "dimension D", unit, xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        svg.text(x, y - 12, title, size=13, fill=G.INK, weight="bold")
        for D, (omega, ratio) in sorted(beat.items()):
            v = omega if i == 0 else ratio
            if v == v:
                G.marker(svg, "circle", sx(D), sy(v), colors[0], f"beat, D {D:g}: {v:.3g}")
            mid = next(z for (d, where, _), z in found.items() if d == D and where == "mid")
            for j, z in enumerate(mid[:3]):
                v = z.imag if i == 0 else math.exp(z.real * math.pi / z.imag)
                if span[0] <= v <= span[1]:
                    G.marker(svg, "circle" if j == 0 else "diamond", sx(D) + 6 * (j + 1), sy(v), colors[1 if j == 0 else 2], f"mode, D {D:g}: {z.real:.3f} {z.imag:+.3f}i")
    G.legend(svg, 880, 72, [("measured beat", colors[0]), ("least damped complex mode (circle)", colors[1]), ("next two modes (diamond)", colors[2])])
    height = G.footnote(svg, ["center_modes.py write and plot, float64", "D 5.4 has no stored solution: its beat is the quoted one, with no swing ratio"], "", [], 452)
    text = svg.finish(height)
    if check_only:
        same = os.path.exists(SVG) and open(SVG).read() == text
        return verdict(same, "center_modes.svg is as drawn from center_modes.csv")
    with open(SVG, "w") as f:
        f.write(text)
    return True


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if args[:1] == ["check"]:
        return check()
    if args[:1] == ["modes"] and len(args) == 3:
        D, F = float(args[1]), float(args[2])
        for z in modes(D - 2, F, left=float(opt.get("left", LEFT))):
            print(f"{z.real:.8f} {z.imag:.8f}  swing ratio {math.exp(z.real * math.pi / z.imag):.3g}")
        return True
    if args[:1] == ["write"]:
        procs = int(sys.argv[sys.argv.index("--procs") + 1]) if "--procs" in sys.argv else 1
        return write(procs)
    if args[:1] == ["fit"]:
        return fit()
    if args[:1] == ["plot"]:
        return plot("--check" in sys.argv)
    print(__doc__)
    sys.exit(2)


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
