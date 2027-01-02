#!/usr/bin/env python3
"""Does smoothness on the past light cone fix how the center's rate climbs before a reversal? (notes/CENTER_CLIMB.md, #1326)

Notation as in notes/FLIP_WAVE.md: n = D - 2, s = sqrt(D-1), w0 = 2 artanh(1/s), h half a period, tau = -ln(time left), F the center's rate, a and b the center's times at which a light ray leaves and
returns. The field is that of center_exact.py: the center's course integrated outward without an approximation. Outside, the small field beside the exact reversal (Kol) must hold no wave
v^lambda_q, lambda_q = (n h/2 + i pi (2q+1))/w0, q = 0, 1, 2, ... The amount is the flux against the weight of flip_wave.py at each power along a curve b - a = const, less the closed form of the
tails, over the sum of the absolute parts of that flux. `all` is the root of the sum of the squares over the powers.

Run from the repository's root as `python3 solver/newmath/center_climb.py CMD`. A CMD exits 1 when a bar is missed. One process, float64.

  measure [D,k ...]                the measure at solved solutions, at wrong climbs and with wrong ingredients; rows `measure` of center_climb.csv. About three minutes for each solution
  check [--mutate=mass|none|speed]  the measure of solution 4 at D 4 again, and its bars. mass: mass 2 in the weight. none: no reversals in it. speed: a reversal 10 % too fast. One minute
  climb [--share=0.1]              only the climb and the reversal free, the rest of the course from solution 6 at D 4, started from a climb that is stretched both ways; rows `climb`
  planted [D,k] [--mutate=mass]    a course made up here, integrated outward, searched from a start 10 % off; rows `planted`. mass: the search with mass 2. Five minutes, like each search
  free D,k ... [--from=constant]   everything free, from the calculated fall of PERIOD_TILT.md and a crude reversal (rows `fall`); rows `free`.
                                   --from=constant: from the constant rate of PERIOD_FROM_ENDS.md. --delta, --M: the first distance of the poles and the number of harmonics.
                                   --stage=inner|outer: only the first part, on the curves of --first=5,6,7 with four powers (rows `inner`), or only what follows
  valley D,k                       the same search next to the solved course; rows `valley`
  plot [--check]                   center_climb.svg from the table"""
import csv
import math
import os
import sys

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")
argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import flip_wave as fw  # noqa: E402
sys.argv = argv
ce, rl = fw.ce, fw.rl
OUT = os.path.join(HERE, "center_climb.csv")
HEAD = "part", "D", "solution", "curve", "case", "name", "value"
POWERS = tuple(int(v) for v in KW["powers"].split(",")) if "powers" in KW else range(8)


# the weights on a table

def lagrange(m):
    return np.array([(-1)**j * math.comb(m - 1, j) for j in range(m)], float)


def power(n, h, q):
    return complex(n * h / 2, math.pi * (2 * q + 1)) / (2 * math.atanh(1 / math.sqrt(n + 1)))


class Table:
    """the weights v^(-lambda_q) (1 + O(U v)) of flip_wave.Weight for several q, on even steps of ln(U v) and of ln U on its shifted line, read by local polynomials"""

    def __init__(t, n, h, lo, hi, powers, dy=0.01, pad=3, **kw):
        t.y, t.dy, t.G, t.lam = np.arange(math.log(lo) - 0.3, math.log(hi) + 0.3, dy), dy, [], np.array([power(n, h, q) for q in powers])
        for lam in t.lam:
            t.W = W = fw.Weight(n, h, math.exp(t.y[-1]), rtol=1e-10, lam=complex(lam), **kw)
            N, rows = W.N, []
            for y in t.y:
                g, H = W.modes(math.exp(y))
                p = np.zeros((3, N * pad), complex)
                for i, f in enumerate((g, H, W.ik * g)):
                    p[i, :N // 2], p[i, -(N // 2):] = f[:N // 2], f[-(N // 2):]
                rows.append(np.fft.ifft(p, axis=1) * N * pad)
            t.G.append(np.array(rows).transpose(1, 0, 2))
        t.N, t.G, t.dx, W.sol = N * pad, np.array(t.G), W.w0 / N / pad, None

    def at(t, U, v, my=10, mx=16, wide=1.6):
        """phi, U d phi/dU and v d phi/dv, rows by power"""
        W, lU, lR = t.W, np.log(U), np.log(U * v)
        by = np.maximum(1, np.ceil(3 * np.abs(lR.imag) / (my - 1) / t.dy)).astype(int)
        jy = np.rint((lR.real - t.y[0]) / t.dy - (my - 1) / 2 * by).astype(int)[:, None] + by[:, None] * np.arange(my)
        unit = np.sqrt(W.d**2 + np.abs(U * v))                                   # of chi against ln U
        far = np.abs((lU.real - np.log(W.d + unit) + W.a + W.w0 / 2) % W.w0 - W.w0 / 2) * unit
        bx = np.maximum(1, np.rint(np.minimum(wide, 0.4 + 0.5 * far) / unit / ((mx - 1) / 2 * t.dx))).astype(int)
        jx = np.rint((lU.real - W.x0) / t.dx - (mx - 1) / 2 * bx).astype(int)[:, None] + bx[:, None] * np.arange(mx)
        if jy.min() < 0 or jy.max() >= len(t.y):
            raise ValueError("the curve leaves the table")
        cy, cx = lagrange(my) / (lR[:, None] - t.y[0] - jy * t.dy), lagrange(mx) / (lU[:, None] - W.x0 - jx * t.dx - 1j * W.off)
        g, H, slope = np.einsum("qcpij,pi,pj->cqp", t.G[:, :, jy[:, :, None], jx[:, None, :] % t.N], cy / cy.sum(1)[:, None], cx / cx.sum(1)[:, None], optimize=True)
        f = np.exp(-t.lam[:, None] * np.log(v))
        return g * f, (slope + H + t.lam[:, None] * g) * f, H * f


TABLES = {}


def table(n, h, lo, hi, powers=POWERS, **kw):
    """the last two are kept"""
    key = (n, round(h, 11), round(lo, 1), round(hi, 1), tuple(powers), tuple(sorted(kw.items())))
    if key not in TABLES:
        while len(TABLES) > 1:
            TABLES.pop(next(iter(TABLES)))
        TABLES[key] = Table(n, h, round(lo, 1), round(hi, 1), powers, **kw)
    return TABLES[key]


def tails(D, h, q):
    """what the tails of all later reversals leave at the power lambda_q, for the weight normed as v^(-lambda): closed form of rest_length.target"""
    import mpmath as mp
    n, lam, th = D - 2, mp.mpc(power(D - 2, h, q)), math.atanh(math.sqrt(D - 1) / 3)
    norm = mp.mpf(math.sqrt(2 - n / 4) / 2)**(-lam) / mp.gamma(1 - lam)
    return complex(8 * rl.between(D, th).real * mp.exp(-n * h + lam * (th + math.atanh(1 / math.sqrt(D - 1)))) / norm)


# the center

class Made:
    """a center like center_exact.Center from samples of its field over the period, with the light cone at a given place"""

    def __init__(q, c, w, fixed=None, top=7.1, tol=1e-9, out=0.05):
        q.n, q.sq, q.h, q.up, q.t0, q.A, q.w = c.n, c.sq, c.h, c.up, c.t0, c.A, w
        q.fixed = c.fixed if fixed is None else fixed
        q.field = ce.Field(c.n, 2 * c.h, w, top=top, out=out, tol=tol)


def since(c, t):
    """time from the nearest reversal"""
    return (t - c.t0 + c.h / 2) % c.h - c.h / 2


def warped(c, shift):
    """samples of phi(tau + shift(time from the reversal))"""
    t = c.field.s
    return c.up * ce.Center.at(c, t + shift(since(c, t))) / math.sqrt(2)


def step(x, a, b):
    """0 below a, 1 above b, smooth"""
    u = np.clip((x - a) / (b - a), 2e-3, 1 - 2e-3)
    return 1 / (1 + np.exp(1 / u - 1 / (1 - u)))


class Curve(fw.Curve):
    """flip_wave.Curve, read with one set of weights for all points"""

    def __init__(q, c, k, floor=1e-9):
        super().__init__(c, k, floor)

    def read(q, s, nodes=22):
        s = np.atleast_1d(s).astype(complex)
        t = np.pi * (np.arange(nodes) + 0.5) / nodes
        x = s.real[:, None] + 0.8 * q.far(s.real)[:, None] * np.cos(t)
        gap = s[:, None] - x
        hit = np.abs(gap) < 1e-13
        row = np.where(hit.any(1)[:, None], hit, (-1.0)**np.arange(nodes) * np.sin(t) / np.where(hit, 1, gap))
        row = row / row.sum(1)[:, None]
        E = np.exp(1j * x[:, :, None] * q.w)
        up, down = np.einsum("ij,ijm->im", row, E), np.einsum("ij,ijm->im", np.conj(row), E)
        sig, sigk, ln, lk, y, yk = (up @ q.f.T + np.conj(down @ q.f.T)).T / 2
        sigs, _, ls, _, ys, _ = (up @ (1j * q.w * q.f).T + np.conj(down @ (1j * q.w * q.f).T)).T / 2
        return np.array([sig, ln - s, y]), np.array([sigs, ls - 1, ys]), np.array([sigk, lk, yk])


class Other(Curve):
    """a Curve that takes off an exact reversal of another speed, c = speed x s, through the same point of the curve"""
    speed = 1.1

    def small(q, s, before=None, other=None):
        o, n, sq, c = super().small(s, before, other), q.c.n, q.c.sq, q.c.sq * q.speed
        S, L = q.read(q.c.t0 + q.c.h + q.k / 2 + np.linspace(-1, 1, 401))[0][:2].real
        ref = S[np.argmin(-sq * S - L)]
        (sig, ln, y), *slopes = q.read(s)
        chi = np.arccosh(np.exp(-c * sig + (c - sq) * ref - ln + q.c.fixed - q.h / 2) / 2 + 0j)
        chi = np.where(np.imag(chi) < 0 if before is None else before, -chi, chi)
        t, u = np.tanh(chi), 1 / np.cosh(chi)**2
        D, size = y - n * n / (sq * sq - t * t) + n - 1, o["P"] / o["dy"]
        for name, (sig1, l1, y1) in zip("sk", slopes):
            D1 = y1 + 2 * n * n * u / (sq * sq - t * t)**2 * (c * sig1 + l1)
            o["P" + name] = (o["P" + name] - size * o["dy" + name]) / o["dy"] * D + size * D1
        o["P"], o["dy"] = size * D, D
        return o


# the measure

COUNT, HIGH = 500, 0.5


def span(curves):
    R = np.concatenate([np.abs(o["U"] * o["v"]) for o in (x.small(x.path(x.middle(), 200)[0]) for x in curves)])
    return 0.85 * R.min(), 1.15 * R.max()


def loop(x, t):
    """the parts of the flux of the small field on the curve x against the weights of the table, rows by power"""
    s, ds = x.path(x.middle(), COUNT, HIGH)
    o = x.small(s)
    p, pU, pv = t.at(o["U"], o["v"])
    det = o["Us"] * o["vk"] - o["Uk"] * o["vs"]
    return fw.crossing(o, p, pU / o["U"], pv / o["v"], (o["Ps"] * o["vk"] - o["Pk"] * o["vs"]) / det, (o["Pk"] * o["Us"] - o["Ps"] * o["Uk"]) / det) * ds


def sums(D, c, ks, t=None, powers=POWERS, kind=Curve, **kw):
    """the flux less the tails, and the sum of its absolute parts, curves by powers; and the table"""
    xs = [kind(c, k) for k in ks]
    t = t or table(c.n, c.h, *span(xs), powers, **kw)
    J = [loop(x, t) for x in xs]
    return np.array([v.sum(1) for v in J]) - [tails(D, c.h, q) for q in powers], np.array([np.abs(v).sum(1) for v in J]), t


def climbs():
    """wrong climbs: the field at the center at another time. x: time from the reversal"""
    def wide(x):
        return step(x, -3.5, -2.5) * (1 - step(x, 0, 1))

    def bump(x):
        return step(x, -3.3, -2.3) * (1 - step(x, -1, 0))
    return {"stretched +5 %": lambda x: 0.05 * x * wide(x), "stretched -5 %": lambda x: -0.05 * x * wide(x), "shifted +0.1": lambda x: 0.1 * bump(x), "shifted -0.1": lambda x: -0.1 * bump(x),
            "shifted +0.1 near -1.2": lambda x: 0.1 * np.exp(-((x + 1.2) / 0.6)**2), "shifted -0.1 near -1.2": lambda x: -0.1 * np.exp(-((x + 1.2) / 0.6)**2)}


def rows():
    return list(csv.DictReader(open(OUT))) if os.path.exists(OUT) else []


def store(part, key, new):
    """replace the rows of one part and one solution"""
    old = [r for r in rows() if (r["part"], r["D"], r["solution"]) != (part, *map(str, key))]
    old += [dict(zip(HEAD, map(str, (part, *key, *r)))) for r in new]
    old.sort(key=lambda r: (r["part"], float(r["D"]), r["solution"]))
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, HEAD, lineterminator="\n")
        w.writeheader()
        w.writerows(old)


def measure():
    for D, k in [(float(a), int(b)) for a, b in (v.split(",") for v in ARGS[1:])] or [(4.0, 4), (4.0, 5), (4.0, 6)]:
        c, ks, out = ce.Center(D, k), (5.0, 6.0, 7.0), []

        def say(case, I, L):
            for a, i, ll in zip(ks, I, L):
                r = np.abs(i) / ll
                out.extend([(f"{a:g}", case, f"q {q}", f"{v:.5f}") for q, v in enumerate(r)] + [(f"{a:g}", case, "all", f"{np.sqrt(np.sum(r**2)):.5f}")])
                print(f"D {D:g}, solution {k}, curve {a:g}, {case}: all {out[-1][-1]}; " + " ".join(f"{v:.4f}" for v in r), flush=True)
        I, L, t = sums(D, c, ks)
        say("solved", I, L)
        for name, shift in climbs().items():
            say(name, sums(D, Made(c, warped(c, shift)), ks, t)[0], L)
        say("reversal's speed +10 %", sums(D, c, ks, t, kind=Other)[0], L)
        say("mass 2", sums(D, c, ks, m2=2.0)[0], L)
        store("measure", (f"{D:g}", k), out)
    return 0


def check():
    """solution 4 at D 4, curve 7, against center_climb.csv, and the bars of the note"""
    c, V = ce.Center(4.0, 4), {(r["case"], r["name"]): float(r["value"]) for r in rows() if (r["part"], r["D"], r["solution"], r["curve"]) == ("measure", "4", "4", "7")}
    kw = {"mass": dict(m2=2.0), "none": dict(on=0.0), "speed": dict(kind=Other)}.get(MUT, {})
    I, L, t = sums(4.0, c, (7.0,), **kw)
    size = lambda I: float(np.sqrt(np.sum(np.abs(I / L)**2)))                     # noqa: E731
    here = size(I)
    ok = ce.verdict(here < 0.01, f"the solved course leaves {here:.4f} (bar 0.01)")
    ok &= ce.verdict(abs(here - V["solved", "all"]) < 1e-3, f"stored {V['solved', 'all']:.4f} (bar 0.001)")
    far = {name: size(sums(4.0, Made(c, warped(c, shift)), (7.0,), t, **{a: b for a, b in kw.items() if a == "kind"})[0]) for name, shift in climbs().items()}
    wide = min(v for a, v in far.items() if "near" not in a)
    ok &= ce.verdict(wide > 8 * here, f"a climb stretched by 5 % or shifted by 0.1 leaves {wide:.3f} or more (bar 8 times the solved one)")
    print("   " + ", ".join(f"{a}: {v:.3f}" for a, v in far.items()))
    return 0 if ok else 1


# the search

def rate(D, p, x):
    """F from h, v, delta, C', C'', a_1, b_1, a_3, b_3, ...: a pole pair at i delta from the reversal with the known strength 1/s, the first cut beside it (CENTER_POLE.md, section 2) less its part in
    the harmonics that follow, and these harmonics"""
    h, delta, C, M, k = p[0], p[2], p[3:5], (len(p) - 5) // 2, math.pi / p[0]
    x, grid = np.asarray(x, float), np.linspace(-h / 2, h / 2, 400, endpoint=False)

    def parts(x):
        z = k * (x + 1j * delta)
        g = k / np.sin(z) * ((1 - np.exp(2j * z)) / (-2j * k))**(2 * (D - 2) / (D - 1))
        m = np.outer(x, (2 * np.arange(M) + 1) * k)
        return (k / np.sin(z)).real, np.c_[g.real, g.imag], np.hstack([np.cos(m), np.sin(m)])
    _, G, E = parts(grid)
    pole, g, e = parts(x)
    return 2 / math.sqrt(D - 1) * pole + (g - e @ (E.T @ G) / 200) @ C + e @ np.r_[p[5::2], p[6::2]]


class Course:
    """a center from its rate: p[0] = h, p[1] = v, the place of the center against the cone; the rest is for `rate`"""
    at = ce.Center.at

    def __init__(q, D, p, top=9.1, rate=rate, field=True):
        from scipy.optimize import brentq
        q.D, q.n, q.sq, q.p, q.h, q.v, q.up = D, D - 2, math.sqrt(D - 1), np.array(p, float), p[0], p[1], 1.0
        q.N = min(v for j in range(5, 14) for v in (2**j, 3 * 2**(j - 1), 5 * 2**(j - 2)) if v >= 2 * 1.2 * 23 * q.h / math.pi / p[2])
        f = np.fft.rfft(rate(D, p, (2 * q.h * np.arange(q.N) / q.N + q.h / 2) % (2 * q.h) - q.h / 2))
        m = np.arange(len(f))
        f[1:] /= 1j * np.pi * m[1:] / q.h
        f[::2], f[-1] = 0, 0
        q.w = np.fft.irfft(f, q.N) / math.sqrt(2)
        q.t0 = brentq(lambda x: q.at([x], 1)[0], -min(p[2], 0.3), min(p[2], 0.3), xtol=1e-14)
        q.A = -q.at([q.t0])[0]
        q.fixed = -q.t0 + q.sq * q.A - q.h / 2 - q.v
        if field:
            q.field = ce.Field(q.n, 2 * q.h, q.w, top=top, out=0.05)

    def marks(q):
        """what is told of a course. climb: the rate at the times before the reversal"""
        x = np.linspace(q.t0 + 0.02 * q.h, q.t0 + 0.98 * q.h, 3000)
        F = q.at(x, 1)
        i = np.argmax(F[:900])
        j = i + np.argmin(F[i:])
        slope = q.at([q.t0], 2)[0]
        out = dict(h=q.h, v=q.v, slope=slope, L=math.sqrt(slope), A=q.A, peak=F[i], least=F[j], when=q.t0 + q.h - x[j], last=F[j:].max())
        out["slope of arcoth F"] = slopes(q)
        out.update({f"F {t:+g}": abs(q.at([q.t0 + t], 1)[0]) for t in BEFORE})
        return out


BEFORE = -2.5, -2.0, -1.5, -1.0, -0.75, -0.5, -0.25, 0.25, 0.5, 1.0, 2.0


def solved(D, k):
    """the marks of a solved course, without v"""
    cd, = ce.near("center_data")
    c = cd.solved()[D, k]

    class S:
        h, v, sq = c.h, math.nan, math.sqrt(D - 1)
        at = staticmethod(lambda x, order=0: c(np.asarray(x, float), order - 1))
    S.t0, S.A = 0.0, math.nan
    return Course.marks(S), c


def slopes(c, lo=0.25, hi=0.6):
    """the slope of arcoth F over this part of a rest"""
    x = np.linspace(lo * c.h, hi * c.h, 200)
    return np.polyfit(x, np.arctanh(1 / c.at(c.t0 + x, 1)), 1)[0]


def told(m):
    return f"h {m['h']:.4f}, v {m['v']:.3f}, least rate {m['least']:.3f} at {m['when']:.2f} before, {m['F -1']:.3f} at 1, {m['F -0.5']:.3f} at 0.5, largest {m['last']:.2f} and {m['peak']:.2f}, L {m['L']:.3f}"


def units(D, p, rate=rate):
    """a step of each number that moves F by 0.1 rms; 0.1 for h, 0.05 for v"""
    x, u = np.linspace(-p[0] / 2, p[0] / 2, 400), np.r_[0.1, 0.05, np.ones(len(p) - 2)]
    f = rate(D, p, x)
    for j in range(2, len(p)):
        q = p.copy()
        q[j] += 1e-4
        u[j] = 1e-5 / np.sqrt(np.mean((rate(D, q, x) - f)**2))
    return u


def left(D, p, ks, powers, goal=None, t=None, rate=rate, far=False):
    """far: for q = 0 the logarithm of the flux over the tails, times 0.4, which is nearly linear far from a solution; 0.4 is the share of the tails in the flux there"""
    c = Course(D, p, max(ks) + 0.1, rate)
    I, L, t = sums(D, c, ks, t, powers, **({"m2": 2.0} if MUT == "mass" and goal is not None else {}))
    z = I / L
    if far:
        z[:, 0] = 0.4 * np.log(1 + I[:, 0] / tails(D, c.h, 0))
    d = ((z if goal is None else z - goal) / math.sqrt(len(ks))).ravel()
    return np.r_[d.real, d.imag], z, c, t


def search(D, p, ks, powers=POWERS, free=None, goal=None, steps=12, trust=3.0, floor=2e-4, rate=rate, far=False):
    """least squares of Levenberg and Marquardt in the units above; the damping falls to `floor`. The numbers, what is left, the singular values and their directions"""
    p, free, mu, slow = np.array(p, float), np.arange(len(p)) if free is None else np.asarray(free), None, 0
    r, z, c, t = left(D, p, ks, powers, goal, rate=rate, far=far)
    for turn in range(steps):
        unit, J, miss = units(D, p, rate), [], np.linalg.norm(r)
        for j in free:
            q = p.copy()
            q[j] += 0.03 * unit[j]
            J.append((left(D, q, ks, powers, goal, None if j == 0 else t, rate, far)[0] - r) / 0.03)
        U, s, V = np.linalg.svd(np.array(J).T, full_matrices=False)
        mu, out = mu or max(floor, miss / trust), dict(s=s, V=V, unit=unit)
        print(f"  {turn}: left {miss:.5f}; {told(c.marks())}", flush=True)
        for _ in range(6):
            d = -(V.T @ ((U.T @ r) * s / (s**2 + mu**2)))
            d *= min(1, trust / np.abs(d).max())
            q = p.copy()
            q[free] += d * unit[free]
            try:
                new = left(D, q, ks, powers, goal, None if 0 in free else t, rate, far)
            except (ValueError, RuntimeError, IndexError):
                new = (np.array([np.inf]),)
            if np.linalg.norm(new[0]) < miss * (1 - 1e-4):
                break
            mu *= 4
        else:
            break
        p, (r, z, c, t), mu = q, new, max(floor, mu / 4)
        slow = slow + 1 if miss - np.linalg.norm(r) < 0.01 * miss else 0
        if slow > 2 or np.abs(d).max() < 0.02:
            break
    out.update(p=p, c=c, z=z, left=np.linalg.norm(r))
    print(f"  end: left {out['left']:.5f}; {told(c.marks())}", flush=True)
    return out


PLACE = {(4.0, 4): 1.1829, (4.0, 5): 1.2001, (4.0, 6): 1.2035, (5.0, 5): 0.5657, (5.0, 6): 0.5741, (3.5, 4): 1.9474, (4.5, 5): 0.8098}      # v of the solved courses, CENTER_EXACT.md
CURVE, FIRST = (7.0, 8.0, 9.0), tuple(float(v) for v in KW.get("first", "5,6,7").split(","))       # a wrong start of a long rest is carried by the inner curves first, where a small change grows less


def record(part, D, k, case, out, near=True):
    """the marks of a course, and what the measure leaves, as rows"""
    m = out["c"].marks()
    new = [("", case, a, f"{b:.5g}") for a, b in m.items()] + [("", case, "left", f"{out['left']:.5f}")]
    new += [("", case, f"singular value {i}", f"{v:.2g}") for i, v in enumerate(out["s"])] + [("", case, f"number {i}", f"{v:.8g}") for i, v in enumerate(out["p"])]
    add(part, D, k, case, new)
    return m


def add(part, D, k, case, new):
    """replace the rows of one case"""
    key = part, f"{D:g}", str(k), case
    old = [r for r in rows() if (r["part"], r["D"], r["solution"], r["case"]) != key]
    old += [dict(zip(HEAD, (part, f"{D:g}", str(k), *r))) for r in new]
    old.sort(key=lambda r: (r["part"], float(r["D"]), r["solution"]))
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, HEAD, lineterminator="\n")
        w.writeheader()
        w.writerows(old)


def family(D, c, M):
    """the numbers with which `rate` comes closest to the course c, v left out, and the rms miss"""
    from scipy.optimize import least_squares
    x = np.linspace(-c.h / 2, c.h / 2, 801)

    def rest(u, full=False):
        p = np.r_[c.h, 0, u[1], np.zeros(2 + 2 * M)]
        f = rate(D, p, x)
        B = np.array([rate(D, p + np.eye(len(p))[j], x) - f for j in range(3, len(p))]).T
        q, *_ = np.linalg.lstsq(B, c(x + u[0]) - f, rcond=None)
        miss = c(x + u[0]) - f - B @ q
        return (np.r_[p[:3], q], np.sqrt(np.mean(miss**2))) if full else miss
    return rest(least_squares(rest, [0, 0.15 * (D - 3)]).x, True)


def start(D, k, M, delta, flat=False):
    """flat: a constant rate, with its h and F from the closed form of PERIOD_FROM_ENDS.md and nothing of a slope. Else from the calculated fall of PERIOD_TILT.md alone: arcoth F = y0 + b t with its h, b, T and X, a crude reversal of the known strength at both ends, and the field's zero half way between
    them. Then `placed`"""
    from scipy.optimize import brentq
    s, V = math.sqrt(D - 1), {(r["case"], r["name"]): float(r["value"]) for r in rows() if (r["part"], r["D"], r["solution"]) == ("fall", f"{D:g}", str(k))}
    if flat:
        h, F0 = V["constant rate", "h"], V["constant rate", "F"]
        b, T, X, y0 = 1e-6, h * s / 2, s * F0 * h / 2, math.atanh(1 / F0)
    else:
        h, b, T, X = (V["period_tilt.csv", a] for a in "hbTX")
        y0 = math.atanh(1 / max(3 / s, 1.15 * math.sqrt(8 / (10 - D))))
    zero = (math.asinh(math.sinh(y0) * math.exp(b * (h * s / 2 - T))) - y0) / b
    x = np.linspace(0, h, 2001)

    def made(begin):
        fall = 1 / np.tanh(np.maximum(y0 + b * (x + begin), 0.3))
        return np.tanh(x / delta) * np.tanh((h - x) / delta) * (fall + 1 / s / (h - x + delta) + 0.5 / s / (x + delta))

    def half(begin):
        S = np.r_[0, np.cumsum(made(begin)[1:] + made(begin)[:-1]) * x[1] / 2]
        return np.interp(zero - begin, x, S) - S[-1] / 2
    begin = brentq(half, zero - 0.9 * h, zero - 0.1 * h)
    F, p = made(begin), np.r_[h, 0, delta, np.zeros(2 + 2 * M)]
    p[1] = -X - begin + s * np.sum(F) * x[1] / 2 - h / 2
    f = rate(D, p, x[1:-1:5])
    B = np.array([rate(D, p + np.eye(len(p))[j], x[1:-1:5]) - f for j in range(5, len(p))]).T
    p[5:] = np.linalg.lstsq(B, F[1:-1:5] - f, rcond=None)[0]
    return placed(D, p)


def placed(D, p):
    """v at which the field beside the exact reversal is least, rms on the curve b - a = 5: the center reverses where the exact reversal meets it"""
    from scipy.optimize import minimize_scalar
    c = Course(D, p, 5.1)
    base = c.fixed + c.v

    def small(v):
        c.fixed = base - v
        x = Curve(c, 5.0)
        s, ds = x.path(x.middle(), COUNT, HIGH)
        return float(np.sum(np.abs(ds) * np.abs(x.small(s)["dy"])**2))
    v = np.linspace(-0.5, 4, 46)
    i = int(np.argmin([small(u) for u in v]))
    p = np.array(p)
    p[1] = minimize_scalar(small, bounds=(v[max(i - 1, 0)], v[min(i + 1, 45)]), method="bounded").x
    return p


def against(D, k, m):
    o, _ = solved(D, k)
    print(f"  slope of arcoth F from 0.25 to 0.6 of the rest: {m['slope of arcoth F']:.3f}, solved {o['slope of arcoth F']:.3f}", flush=True)
    names = "h", "least", "F -2", "F -1", "F -0.5", "F +1", "last", "L"
    print("  against the solved course, in %: " + ", ".join(f"{a} {100 * (m[a] / o[a] - 1):+.1f}" for a in names), flush=True)


def free():
    """everything free"""
    M, delta, flat = int(KW.get("M", 3)), float(KW.get("delta", 0.2)), KW.get("from") == "constant"
    source = "constant rate" if flat else "fall"
    for D, k in [(float(a), int(b)) for a, b in (v.split(",") for v in ARGS[1:])]:
        case = f"from the {source}, delta {delta:g}, M {M}"
        print(f"D {D:g}, solution {k}: {case}, {5 + 2 * M} numbers", flush=True)
        if KW.get("stage") != "outer":
            out = search(D, start(D, k, M, delta, flat), FIRST, POWERS[:4], steps=9, far=True)
            record("inner", D, k, case, out)
        if KW.get("stage") != "inner":
            out = search(D, stored("inner", D, k, case)[0].p, CURVE)
            against(D, k, record("free", D, k, case, out))
    return 0


def valley():
    """the same family from the solved course"""
    M = int(KW.get("M", 3))
    for D, k in [(float(a), int(b)) for a, b in (v.split(",") for v in ARGS[1:])]:
        p, miss = family(D, solved(D, k)[1], M)
        p[1] = PLACE[D, k]
        print(f"D {D:g}, solution {k}: from the solved course, which the {len(p)} numbers meet within {miss:.3f} rms", flush=True)
        out = search(D, p, CURVE)
        against(D, k, record("valley", D, k, f"from the solved course, M {M}", out))
    return 0


def planted():
    """a course that is no solution, and its measure as the goal"""
    D, k = (float(ARGS[1].split(",")[0]), int(ARGS[1].split(",")[1])) if ARGS[1:] else (4.0, 4)
    p, _ = family(D, solved(D, k)[1], 3)
    p[1] = PLACE[D, k]
    truth = p.copy()
    truth[:3] += -0.2, 0.06, 0.05 * p[2]
    truth[3:] *= 1 + 0.1 * np.sin(2.1 * np.arange(len(p) - 3))
    _, goal, c, _ = left(D, truth, CURVE, POWERS)
    begin = truth.copy()
    begin[:3] *= 1.03, 1.08, 1.1
    begin[3:] *= 1 + 0.1 * np.cos(1.7 * np.arange(len(p) - 3))
    want = c.marks()
    print(f"planted: {told(want)}", flush=True)
    out = search(D, begin, CURVE, goal=goal, floor=1e-5, steps=15)
    m = record("planted", D, k, "found", out)
    add("planted", D, k, "planted", [("", "planted", a, f"{b:.5g}") for a, b in want.items()])
    far = max(abs(m[a] / want[a] - 1) for a in ("h", "least", "F -2", "F -1", "F -0.5"))
    return 0 if ce.verdict(far < 0.01, f"half period, least rate and climb of the planted course come back within {100 * far:.2f} % (bar 1 %), L within {100 * abs(m['L'] / want['L'] - 1):.1f} %") else 1


def climb():
    """p = h, v, delta, C', C'', the place of the poles, and four numbers of a cubic, from 2.75 before to 0.75 after the reversal; the rest is solution 6 at D 4"""
    from scipy.optimize import least_squares
    from scipy.special import erf
    D, k = 4.0, 6
    _, c = solved(D, k)
    share = float(KW.get("share", 0.1))

    def inner(p, x):
        z = math.pi / c.h * (x - p[5] + 1j * p[2])
        pole = math.pi / c.h / np.sin(z)
        g = pole * ((1 - np.exp(2j * z)) / (-2j * math.pi / c.h))**(2 * (D - 2) / (D - 1))
        return 2 / math.sqrt(D - 1) * pole.real + p[3] * g.real + p[4] * g.imag + np.vander(x / 2, 4, increasing=True) @ p[6:]

    def part(D, p, x):
        x = np.asarray(x, float)
        turn = np.rint(x / c.h)
        x = x - turn * c.h
        W = (erf((x + 2.75) / 0.4) - erf((x - 0.75) / 0.25)) / 2
        return (-1.0)**turn * ((1 - W) * c(x) + W * inner(p, x))
    x, ok = np.linspace(-3, 1, 400), True
    w = 1 / (0.3 + np.abs(x))
    for name, size in ((f"stretched {100 * share:+.0f} %", 1 + share), (f"stretched {-100 * share:+.0f} %", 1 - share)):
        u = least_squares(lambda u: w * (inner(np.r_[c.h, 0, u], x) - c(x / size)), np.r_[0.16, 0, 0, 0.012, 1.5, 0, 0, 0]).x
        for v_free in (0, 1):
            p = np.r_[c.h, PLACE[D, k], u]
            print(f"climb {name}, v {'free' if v_free else 'held'}", flush=True)
            out = search(D, p, CURVE, free=range(2 - v_free, len(p)), rate=part)
            m = record("climb", D, k, f"{name}, v {'free' if v_free else 'held'}", out)
            against(D, k, m)
    return 0 if ok else 1


def stored(part, D, k, begins):
    """the course of a stored case, and its marks"""
    N = {r["name"]: float(r["value"]) for r in rows() if (r["part"], r["D"], r["solution"]) == (part, f"{D:g}", str(k)) and r["case"].startswith(begins)}
    c = Course(D, [N[f"number {i}"] for i in range(sum(a.startswith("number") for a in N))], field=False)
    return c, N


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as G
    svg, D, k, all_ = G.Svg(1000), 4.0, 4, rows()
    GRAY, BLUE, ORANGE, GREEN = "#7a7668", G.SERIES[0], G.SERIES[1], G.SERIES[2]
    svg.text(16, 28, "A field that is smooth on the past light cone fixes the fall of the center's rate and its climb, but not how sharp the reversal is", size=15, fill=G.INK, weight="bold")
    svg.text(16, 48, "Everything from the dimension alone, D = 4, solution 4. No solved course goes into the searches; the gray curve is there to compare.", size=12)
    # the course
    m, real = solved(D, k)
    o = [("the solved solution", GRAY, 5, lambda x: real(x), m["L"])]
    for part, begins, name, color in (("free", "from the fall, delta 0.2, M 3", "found from a calculated fall", BLUE), ("free", "from the constant", "found from a constant rate", ORANGE)):
        c, N = stored(part, D, k, begins)
        o.append((name, color, 2.2, lambda x, c=c: c.at(c.t0 + x, 1), N["L"]))
    X, Y = G.axes(svg, 70, 100, 520, 330, (0, 8), (0, 5), "time after a reversal, −ln(time left)", "rate of the field at the center, F", lambda v: f"{v:g}", lambda v: f"{v:g}")
    svg.text(70, 86, "The course of the center from one reversal to the next", size=13, fill=G.INK, weight="bold")
    for i, (name, color, wide, F, L) in enumerate(o):
        x = np.linspace(0, m["h"], 1201)
        y = np.abs(F(x))
        svg.add(f'<polyline points="{" ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in zip(x, y))}" fill="none" stroke="{color}" stroke-width="{wide}" opacity="{0.55 if i == 0 else 1}"/>')
        svg.line(250, 122 + 20 * i, 278, 122 + 20 * i, color, wide)
        svg.text(286, 126 + 20 * i, f"{name}, L = {L:.2f}", size=12, fill=G.INK)
    c = start(D, k, 3, 0.2, True)
    x = np.linspace(0, c[0], 1201)
    y = np.abs(rate(D, c, x))
    svg.add(f'<polyline points="{" ".join(f"{X(a):.1f},{Y(min(b, 5)):.1f}" for a, b in zip(x, y))}" fill="none" stroke="{ORANGE}" stroke-width="1.3" stroke-dasharray="4 4"/>')
    svg.line(250, 182, 278, 182, ORANGE, 1.3)
    svg.text(286, 186, "dashed: where the orange one began", size=12, fill=G.INK)
    # the measure
    svg.text(680, 86, "The wave that must be absent outside", size=13, fill=G.INK, weight="bold")
    X, Y = G.axes(svg, 680, 100, 290, 330, (4.8, 7.2), (0.003, 1, "log"), "curve b − a, farther out to the right", "share of it in the flux", lambda v: f"{v:g}", lambda v: f"{v:g}")
    V = {(r["case"], float(r["curve"])): float(r["value"]) for r in all_ if (r["part"], r["D"], r["solution"], r["name"]) == ("measure", "4", "4", "all")}
    for case, color, name, dy in (("reversal's speed +10 %", G.SERIES[7], "reversal 10 % too fast", -8), ("stretched +5 %", G.SERIES[3], "climb 5 % longer", -10), ("shifted +0.1", G.SERIES[6], "climb 0.1 later", 16), ("solved", GRAY, "solved course", 16)):
        pts = [(X(a), Y(V[case, a])) for a in (5.0, 6.0, 7.0)]
        svg.add(f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in pts)}" fill="none" stroke="{color}" stroke-width="2"/>')
        for a, b in pts:
            svg.add(f'<circle cx="{a:.1f}" cy="{b:.1f}" r="5" fill="{color}" stroke="{G.SURFACE}" stroke-width="1"/>')
        svg.text(pts[0][0] + 6, pts[0][1] + dy, name, size=12, fill=G.INK)
    # the misses
    top = 520
    svg.text(70, top, "How far the found courses are from the solved ones", size=13, fill=G.INK, weight="bold")
    names = ("h", "half period"), ("least", "least rate"), ("F -2", "rate 2 before"), ("F -1", "rate 1 before"), ("F -0.5", "rate 0.5 before"), ("L", "L")
    cases = []
    for r in all_:
        q = r["part"], r["D"], r["solution"], r["case"]
        if r["part"] == "free" and q not in cases:
            cases.append(q)
    colors = {"4": BLUE, "4.5": GREEN, "5": G.SERIES[3], "3.5": G.SERIES[6]}
    lo, hi = -32, 16
    X = G.Axis(lo, hi, 200, 970)
    for v in range(-30, 20, 5):
        svg.line(X(v), top + 16, X(v), top + 16 + 30 * len(names), G.GRID if v else G.INK_SOFT)
        svg.text(X(v), top + 32 + 30 * len(names), f"{v:+d} %" if v else "0", size=11, anchor="middle")
    for i, (a, name) in enumerate(names):
        y = top + 34 + 30 * i
        svg.text(188, y + 4, name, size=12, fill=G.INK, anchor="end")
        for j, q in enumerate(cases):
            N = {r["name"]: float(r["value"]) for r in all_ if (r["part"], r["D"], r["solution"], r["case"]) == q}
            if N["left"] > GOOD:
                continue
            v = 100 * (N[a] / solved(float(q[1]), int(q[2]))[0][a] - 1)
            svg.add(f'<circle cx="{X(max(lo, min(hi, v))):.1f}" cy="{y + 2 * ((j % 5) - 2):.1f}" r="5" fill="{colors.get(q[1], GRAY)}" fill-opacity="0.8" stroke="{G.SURFACE}" stroke-width="1"><title>D {q[1]}, solution {q[2]}, {G.esc(q[3])}: {v:+.1f} %</title></circle>')
    used = [d for d in ("3.5", "4", "4.5", "5") if any(q[1] == d for q in cases)]
    for j, d in enumerate(used):
        svg.add(f'<circle cx="{720 + 62 * j}" cy="{top - 4}" r="5" fill="{colors[d]}"/>')
        svg.text(728 + 62 * j, top, f"D {d}", size=12, fill=G.INK)
    end = G.footnote(svg, ["center_climb.csv, solution_harmonics.csv, center_data_harmonics.csv; notes/CENTER_CLIMB.md"], None, ["L: time left at the reversal over the length of the reversal. Each dot is one search that leaves less than " + f"{100 * GOOD:g} %"], top + 50 + 30 * len(names))
    out = svg.finish(end)
    path = OUT.replace(".csv", ".svg")
    if "check" in KW:
        return 0 if ce.verdict(open(path, encoding="utf-8").read() == out, "the picture is that of the table") else 1
    open(path, "w", encoding="utf-8").write(out)
    return 0


GOOD = 0.005                                                                     # a search that leaves more has not arrived


if __name__ == "__main__":
    named = {"measure": measure, "check": check, "climb": climb, "planted": planted, "free": free, "valley": valley, "plot": plot}
    sys.exit(named[ARGS[0]]() if ARGS and ARGS[0] in named else __doc__)
