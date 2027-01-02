#!/usr/bin/env python3
"""Does smoothness on the past light cone fix how the center's rate climbs before a reversal? (notes/CENTER_CLIMB.md, #1326)

Notation as in notes/FLIP_WAVE.md: n = D - 2, s = sqrt(D-1), w0 = 2 artanh(1/s), h half a period, tau = -ln(time left), F the center's rate, a and b the center's times at which a light ray leaves and
returns. The field is that of center_exact.py: the center's course integrated outward without an approximation. Outside, the small field beside the exact reversal (Kol) must hold no wave
v^lambda_q, lambda_q = (n h/2 + i pi (2q+1))/w0, q = 0, 1, 2, ... The amount is the flux against the weight of flip_wave.py at each power along a curve b - a = const, less the closed form of the
tails, over the sum of the absolute parts of that flux. `all` is the root of the sum of the squares over the powers.

Run from the repository's root as `python3 solver/newmath/center_climb.py CMD`. A CMD exits 1 when a bar is missed. One process, float64.

  measure [D,k ...]                the measure at solved solutions, at wrong climbs and with wrong ingredients; rows `measure` of center_climb.csv. About three minutes for each solution
  --keep=DIR                       a folder outside the repository that keeps the tables of the weights between runs"""
import csv
import hashlib
import math
import os
import pickle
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
POWERS = range(8)


# the weights on a table

def lagrange(m):
    return np.array([(-1)**j * math.comb(m - 1, j) for j in range(m)], float)


def power(n, h, q):
    return complex(n * h / 2, math.pi * (2 * q + 1)) / (2 * math.atanh(1 / math.sqrt(n + 1)))


class Table:
    """the weights v^(-lambda_q) (1 + O(U v)) of flip_wave.Weight for several q, on even steps of ln(U v) and of ln U on its shifted line, read by local polynomials"""

    def __init__(t, n, h, lo, hi, powers, dy=0.01, pad=4, **kw):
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


def table(n, h, lo, hi, powers=POWERS, **kw):
    """from --keep=DIR when it is there"""
    lo, hi = round(lo, 1), round(hi, 1)
    if "keep" not in KW:
        return Table(n, h, lo, hi, powers, **kw)
    path = os.path.join(KW["keep"], hashlib.md5(repr((n, round(h, 10), lo, hi, list(powers), sorted(kw.items()))).encode()).hexdigest()[:12] + ".pkl")
    if not os.path.exists(path):
        with open(path, "wb") as f:
            pickle.dump(Table(n, h, lo, hi, powers, **kw), f)
    return pickle.load(open(path, "rb"))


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


class Other(fw.Curve):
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

def span(curves):
    R = np.concatenate([np.abs(o["U"] * o["v"]) for o in (x.small(x.path(x.middle(), 200)[0]) for x in curves)])
    return 0.93 * R.min(), 1.07 * R.max()


def loop(x, t, count=600):
    """the parts of the flux of the small field on the curve x against the weights of the table, rows by power"""
    s, ds = x.path(x.middle(), count)
    o = x.small(s)
    p, pU, pv = t.at(o["U"], o["v"])
    det = o["Us"] * o["vk"] - o["Uk"] * o["vs"]
    return fw.crossing(o, p, pU / o["U"], pv / o["v"], (o["Ps"] * o["vk"] - o["Pk"] * o["vs"]) / det, (o["Pk"] * o["Us"] - o["Ps"] * o["Uk"]) / det) * ds


def sums(D, c, ks, t=None, powers=POWERS, kind=fw.Curve, **kw):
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


if __name__ == "__main__":
    named = {"measure": measure}
    sys.exit(named[ARGS[0]]() if ARGS and ARGS[0] in named else __doc__)
