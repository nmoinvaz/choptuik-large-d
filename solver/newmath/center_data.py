#!/usr/bin/env python3
"""Does the rate of the field at the center obey an equation of its own between two reversals? The data (notes/CENTER_DATA.md, #1326).

F = sqrt2 |d phi/d ln T| at the center, T the proper time left, tau = -ln T counted from the field's reversal, ' = d/d tau, h half a period, eta = arcoth F.

    center_data.py write DIR              center_data_harmonics.csv and center_data_held.csv from stored states. DIR holds track/ (output of `flow_period track`), rts/ (states of
                                          solver/rt) and held/ (.npz of `rest_held.py`), named s5_3.4_G3 for solution 5 at D 3.4. Needs scipy and the readers of center_pole.py
    center_data.py surface [--mutate=plant|noise]   is F' a function of F, is F'' a function of F and F'? Passes when both are refuted. plant: F'' replaced by a function of F and F';
                                          noise: errors 100 times as large
    center_data.py line [--mutate=rate]   between the two ends eta' is flat: power q in eta' ~ sinh(eta)^q and the angles at the two ends. rate: the same for a flat F'
    center_data.py planted [--mutate=ends]          the same reading of q on made-up rests with a known q and the measured ends, within 0.15. ends: ends four times as strong
    center_data.py ends                   F and eta' after a reversal and before the next one, solution by solution, and the rate at which eta' leaves its level
    center_data.py course [--mutate=plain|bare]     solution 6 from 3 to 5 at D 4, and the same at other D, against the curve of equal share. plain: F in place of eta;
                                          bare: no ends. Writes nothing
    center_data.py seven                  the forecast for solution 7 at D 4, into center_data.csv with the rows of `line`
    center_data.py plot [--check]         center_data.svg and center_data_law.svg

A command exits 1 when a bar is missed, and each --mutate= must exit 1. Numpy, float64, a few seconds. Harmonics: F = sum over odd n of cos_part cos(n x) + sin_part sin(n x),
x = pi tau/h, tau = 0 at a reversal."""
import csv
import glob
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
import data_graphs as G  # noqa: E402
from solution_colors import ramp  # noqa: E402
HARMONICS, HELD, OUT = (os.path.join(HERE, "center_data" + s) for s in ("_harmonics.csv", "_held.csv", ".csv"))
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
LEVELS = (2.6, 2.2, 2.0, 1.8)
GRID = 4096
# solution and D of the stored states; the second file of a pair is another grid (G) or the other program (M), compared and not stored. D 4 is in solution_harmonics.csv
STATES = ["s3_3.4_M192 s3_3.4_M128", "s4_3.4_M192 s4_3.4_G2", "s5_3.4_G3 s5_3.4_G2", "s3_3.5_M192 s3_3.5_G1", "s4_3.5_M160 s4_3.5_G1", "s6_3.8_G2 s6_3.8_G1",
          "s3_4.5_G1 s3_4.5_M96", "s4_4.5_G2", "s5_4.5_G2", "s6_4.5_G3 s6_4.5_G2", "s7_4.7668_G2 s7_4.7668_W", "s3_5_G1 s3_5_M96", "s4_5_G2", "s5_5_G3 s5_5_G2",
          "s6_5_G3 s6_5_G2", "s7_5_G3 s7_5_G2", "s3_6_G1 s3_6_M96", "s4_6_G2", "s5_6_G2", "s6_6_G2", "s7_6_G3 s7_6_G2", "s4_7_G2", "s5_7_G3 s5_7_G2", "s6_7_G2 s6_7_G1",
          "s7_7_G3 s7_7_G2",
          "s3_4_G3 s3_4_M128", "s4_4_G2 s4_4_M192", "s5_4_G3 s5_4_G2", "s6_4_G3 s6_4_G2"]


def verdict(ok, text):
    print(("ok   " if ok else "FAIL ") + text)
    return bool(ok)


class Rate:
    """F as a sum of odd harmonics, turned so that tau = 0 is a reversal after which F is positive"""

    def __init__(self, D, k, h, c, turn=True):
        self.D, self.k, self.h, self.c, self.w = D, k, h, np.asarray(c, complex), np.pi * (2 * np.arange(len(c)) + 1) / h
        if turn:
            t = np.linspace(0, 2 * h, GRID, endpoint=False)
            f = self(t)
            x = t[np.where((np.roll(f, 1) <= 0) & (f > 0))[0][0]]
            for _ in range(30):
                x -= self(x)[0] / self(x, 1)[0]
            self.c = self.c * np.exp(1j * self.w * x)

    def __call__(self, tau, d=0):
        tau = np.atleast_1d(np.asarray(tau, float))
        a = self.c * (1j * self.w) ** d
        return np.concatenate([(np.exp(1j * np.outer(t, self.w)) @ a).real for t in np.array_split(tau, 1 + tau.size // 2048)])

    def angle(self, tau):
        """eta and eta'"""
        F = self(tau)
        return np.arctanh(1 / F), -self(tau, 1) / (F * F - 1)

    def marks(self):
        """tau of the largest F after the reversal, of the least F and of the largest F before the next reversal"""
        t = np.linspace(0, self.h, 8001)
        F = self(t)
        i, j = np.argmax(F[:3200]), 4800 + np.argmax(F[4800:])
        return t[i], t[i + np.argmin(F[i:j])], t[j]

    def at(self, v):
        """tau at which the falling F passes v"""
        a, m, _ = self.marks()
        t = np.linspace(a, m, 4001)
        F = self(t)
        return float(np.interp(-v, -F, t)) if F.min() < v < F.max() else None


def rows(name):
    with open(os.path.join(HERE, name), newline="", encoding="utf-8") as f:
        return list(csv.DictReader(v for v in f if v[0] != "#"))


def solved():
    """{(D, solution): Rate}, D 4 from solution_harmonics.csv, the others from center_data_harmonics.csv"""
    c, h = {}, {}
    for r in rows("solution_harmonics.csv"):
        if r["function"] == "center":
            p, n = float(r["period"]), int(r["n"])
            h[4.0, int(r["solution"])] = p / 2
            c.setdefault((4.0, int(r["solution"])), {})[n] = (float(r["cos_part"]) - 1j * float(r["sin_part"])) * 1j * n * 2 * math.pi / p * math.sqrt(2)
    for r in rows("center_data_harmonics.csv"):
        s = float(r["D"]), int(r["solution"])
        h[s] = float(r["half_period"])
        c.setdefault(s, {})[int(r["n"])] = float(r["cos_part"]) - 1j * float(r["sin_part"])
    return {s: Rate(*s, h[s], [v.get(n, 0) for n in range(1, max(v) + 1, 2)], turn=s[0] == 4) for s, v in c.items()}


# from stored states

def from_grid(F, h, D, k, tol):
    """F on GRID even steps of half a period"""
    c = (np.fft.rfft(np.r_[F, -F]) / GRID)[1::2]
    top = np.maximum.accumulate(np.abs(c)[::-1])[::-1]
    return Rate(D, k, h, c[:max(3, int(np.argmax(top < tol * top[0])) or len(c))])


def spline(x, f, h, sign, m=40):
    from scipy.interpolate import make_interp_spline
    return make_interp_spline(np.r_[x[-m:] - h, x, x[:m] + h], np.r_[sign * f[-m:], f, sign * f[:m]], k=7)


def on_center_clock(s, left_rate, h):
    """clock s at even steps of tau = s - ln(T/R), from d(T/R)/ds = T/R - left_rate, and the function ln(T/R)"""
    n = 4 * GRID
    x = np.arange(n) * h / n
    left = np.fft.ifft(np.fft.fft(spline(s, left_rate, h, 1, 25)(x)) / (1 - 2j * np.pi / h * np.fft.fftfreq(n, 1 / n))).real
    ln = spline(x, np.log(left), h, 1)
    t = np.arange(GRID) * h / GRID
    u, slope = t.copy(), ln.derivative()
    for _ in range(60):
        u -= np.clip((u - ln(u % h) - t) / (1 - slope(u % h)), -0.2, 0.2)
    return u % h, np.where(np.round((u - u % h) / h) % 2 == 0, 1, -1), ln


def read(path, tol=1e-9):
    name = os.path.basename(path).rsplit(".", 1)[0]
    k, D = int(name[1]), float(name.split("_")[1])
    if path.endswith(".rts"):
        sys.path.insert(0, HERE)
        argv, sys.argv = sys.argv, sys.argv[:1]
        import center_pole
        sys.argv = argv
        _, h, F, u, _ = center_pole.center(path)
        return from_grid(spline(u[0] - u, F, h, -1)(np.arange(GRID) * h / GRID), h, D, k, tol)
    lines = open(path).read().split("\n")
    h = float(lines[0].split()[2])
    s, slope, g1, _ = np.array([[float(v) for v in r.split()] for r in lines[1:] if r]).T
    keep = np.r_[True, np.diff(s) > 1e-9]
    v, sign, ln = on_center_clock(s[keep], 2 / g1[keep], h)
    return from_grid(math.sqrt(2) * spline(s[keep], slope[keep], h, -1)(v) * np.exp(ln(v)) * sign, h, D, k, tol)


def write():
    out = ["solution,D,half_period,n,cos_part,sin_part"]
    for names in STATES:
        R = [read(next(p for p in (os.path.join(ARGS[1], d, n + e) for d, e in (("track", ".track"), ("rts", ".rts"))) if os.path.exists(p))) for n in names.split()]
        a = R[0]
        out += [] if a.D == 4 else [f"{a.k},{a.D:g},{a.h:.12f},{2 * i + 1},{c.real:.11f},{-c.imag:.11f}" for i, c in enumerate(a.c)]
        if len(R) > 1:
            x = np.linspace(0.1, 0.9, 1601)
            top = [np.abs(a(x * a.h, d) - R[1](x * R[1].h, d)).max() for d in range(4)]
            print(f"{names}: half periods {a.h - R[1].h:+.1e}, largest difference of F, F', F'', F''' " + " ".join(f"{v:.0e}" for v in top))
    head = "# F = sqrt2 dphi/d(-ln T) at the center, T the proper time left: the sum over n of cos_part cos(n x) + sin_part sin(n x), x = pi tau/half_period, tau = 0 at a reversal\n"
    with open(HARMONICS, "w", encoding="utf-8") as f:
        f.write(head + "\n".join(out) + "\n")
    out = ["h,A,level,F1,F2"]
    for p in sorted(glob.glob(os.path.join(ARGS[1], "held", "*.npz"))):
        z = np.load(p)
        h = float(z["h"])
        v, sign, _ = on_center_clock(z["clock"], z["rate"], h)
        P = from_grid(spline(z["clock"], z["center"], h, -1, 25)(v) * sign, h, 4.0, 0, 1e-12)
        c = P.c * 1j * P.w * math.sqrt(2)
        top = np.maximum.accumulate(np.abs(c)[::-1])[::-1]
        F = Rate(4.0, 0, h, c[:np.argmax(top < 1e-7 * top[0])])     # the spectrum reaches its floor at 5e-8
        out += [f"{h:.9f},{float(z['A']):.9f},{v},{F(t, 1)[0]:.5f},{F(t, 2)[0]:.4f}" for v in LEVELS for t in [F.at(v)] if t]
    with open(HELD, "w", encoding="utf-8") as f:
        f.write("# The center of fields at D 4 whose half period h and size A are held (rest_held.py): F' and F'' where the falling F passes a level\n" + "\n".join(out) + "\n")


# the questions

def jet(R, v):
    t = R.at(v)
    return R(t, 1)[0], R(t, 2)[0]


def falling(R):
    """F, F' and F'' between the largest and the least rate, F rising"""
    a, m, _ = R.marks()
    t = np.linspace(a, m, 2001)[::-1]
    return R(t), R(t, 1), R(t, 2)


def surface():
    S, ok = solved(), True
    a, b = (jet(S[4.0, k], 2.0)[0] for k in (3, 6))
    ok &= verdict(a / b > 1.3, f"(a) D 4, F = 2, falling: F' {a:.3f} in solution 3 and {b:.3f} in solution 6")
    held = [{k: float(v) for k, v in r.items()} for r in rows("center_data_held.csv")]
    for v in LEVELS:
        x, y = np.array([(r["F1"], r["F2"]) for r in held if r["level"] == v]).T
        err = max(max(abs(r["F2"] - jet(S[4.0, k], v)[1]) for r in held if r["level"] == v and abs(r["h"] - S[4.0, k].h) < 1e-6 and abs(r["A"] - size) < 1e-4)
                  for k, size in ((2, 4.1034483), (4, 7.6902419)) if v > 1.7 and S[4.0, k].at(v))
        M = np.vander((x - x.mean()) / x.std(), 4)
        q = np.linalg.lstsq(M, y, rcond=None)[0]
        if MUT == "plant":
            y = M @ q + 1e-3 * np.sin(1e4 * x)
        if MUT == "noise":
            err *= 100
        off = np.abs(y - M @ np.linalg.lstsq(M, y, rcond=None)[0])
        i, j = np.triu_indices(len(x), 1)
        near = np.abs(x[i] - x[j]) < 0.005
        d = np.where(near, np.abs(y[i] - y[j]), 0)
        m = int(np.argmax(d))
        ok &= verdict(off.max() > 10 * err, f"(b) F = {v}: {len(x)} held fields, F'' off one cubic of F' by {np.sqrt((off**2).mean()):.3f} rms, {off.max():.3f} at most, "
                      f"F'' from {y.min():.2f} to {y.max():.2f}, error {err:.4f}; the same F' within 0.005 and F'' {y[i[m]]:.3f} and {y[j[m]]:.3f}")
    for D in (4.0, 4.5, 5.0, 6.0):
        K = [k for d, k in sorted(S) if d == D and k > 2]
        for a, b in zip(K, K[1:]):
            A, B = (falling(S[D, k]) for k in (a, b))
            v = np.linspace(max(A[0][0], B[0][0]) + 0.03, min(A[0][-1], B[0][-1]) - 0.1, 161)
            A, B = (np.array([np.interp(v, q[0], c) for c in q[1:]]).T for q in (A, B))
            i = np.where(np.diff(np.sign(A[:, 0] - B[:, 0])) != 0)[0]
            if len(i):
                print(f"    D {D:g}, solutions {a} and {b} have the same F' at F " + ", ".join(f"{v[j]:.2f} with F'' {A[j, 1]:.2f} and {B[j, 1]:.2f}" for j in i))
    print("    the solutions alone, one left out, F'' from the others by a polynomial in F' at the same F, against a straight line in 1/h^2:")
    for left, others in ((5, (3, 4, 6)), (6, (3, 4, 5))):
        e = []
        for v in (3.0, 2.6, 2.3, 2.0, 1.8, 1.6):
            J = {k: jet(S[4.0, k], v) for k in (*others, left)}
            poly = sum(J[a][1] * np.prod([(J[left][0] - J[b][0]) / (J[a][0] - J[b][0]) for b in others if b != a]) for a in others)
            line = np.polyval(np.polyfit([S[4.0, a].h ** -2 for a in others], [J[a][1] for a in others], 1), S[4.0, left].h ** -2)
            e.append(f"F {v}: {J[left][1]:+.3f}, {poly:+.3f}, {line:+.3f}")
        print(f"    solution {left}: " + "; ".join(e))
    return ok


def powers(R, rate=False):
    """q of eta' ~ sinh(eta)^q and the line eta = start + b tau over windows that keep clear of both ends, as (q, start, b h) per window"""
    out = []
    for a in (3.0, 3.5, 4.0):
        for z in (4.0, 4.5, 5.0):
            if R.h - z - a > 0.9:
                t = np.linspace(a, R.h - z, 200)
                e, e1 = R.angle(t)
                if rate:
                    out.append((np.polyfit(np.log(np.sinh(e)), np.log(-R(t, 1)), 1)[0], 0, 0))
                else:
                    b, start = np.polyfit(t, e, 1)
                    out.append((np.polyfit(np.log(np.sinh(e)), np.log(e1), 1)[0], start, b * R.h))
    return np.array(out)


def line(show=True):
    S, ok, out = solved(), True, []
    for (D, k), R in sorted(S.items()):
        if k < 3 or R.h < 8.8:
            continue
        P = powers(R, MUT == "rate")
        q, start, turn = P.mean(0)
        true = q if MUT else 2 * q - powers(Planted(S[4.0, 6], R.h, q))[:, 0].mean()
        out.append((D, k, R.h, q, P[:, 0].min(), P[:, 0].max(), true, start, turn, start + turn))
        if show:
            print(f"D {D:g}, solution {k}, h {R.h:.3f}: q {q:+.2f} ({P[:, 0].min():+.2f} to {P[:, 0].max():+.2f}, {len(P)} windows), {true:+.2f} less the error at a planted q, eta from {start:.3f} to {start + turn:.3f} (2 arcoth s = {2 * math.atanh(1 / math.sqrt(D - 1)):.3f}), "
                  f"F' = -b (F^2 - 1)^{1 - true / 2:.2f}")
    if show:
        print("F''/F'^2 over 2F/(F^2 - 1), at 0.15, 0.2, 0.3, 0.4 and 0.5 of the time between two reversals")
        for s in ((4.0, 3), (4.0, 4), (4.0, 5), (4.0, 6), (5.0, 7), (6.0, 7)):
            R, t = S[s], S[s].h * np.array([0.15, 0.2, 0.3, 0.4, 0.5])
            F = R(t)
            print(f"  D {s[0]:g}, solution {s[1]}: " + " ".join(f"{v:5.2f}" for v in R(t, 2) / R(t, 1) ** 2 * (F * F - 1) / 2 / F))
    at = {(r[0], r[1]): r for r in out}
    ok &= verdict(abs(at[4.0, 6][3]) < 0.15, f"D 4, solution 6: q {at[4.0, 6][3]:+.2f} (bar 0.15), so arcoth F grows evenly")
    return (ok, out) if not show else ok


class Planted:
    """eta' = b sinh(eta)^q between the two measured ends of solution 6 at D 4, for a rest of another length"""

    def __init__(self, L, h, q, size=1.0):
        t, cut = np.linspace(1, h - 1, 6001), 0.45 * L.h
        level = L.angle(cut)[1][0]
        near = np.where(t < cut, L.angle(np.minimum(t, cut))[1] - level, 0) + np.where(h - t < L.h - cut, L.angle(np.maximum(L.h - h + t, cut))[1] - level, 0)
        e, e1, b = [0.3], [], 0.0988 / math.sinh(0.7) ** q
        for v in near:
            e1.append(b * math.sinh(max(e[-1], 0.01)) ** q + size * v)
            e.append(e[-1] + e1[-1] * (t[1] - t[0]))
        self.h, self.t, self.e, self.e1 = h, t, np.array(e[:-1]), np.array(e1)

    def angle(self, t):
        return np.interp(t, self.t, self.e), np.interp(t, self.t, self.e1)


def planted():
    L, ok = solved()[4.0, 6], True
    for h in (9.2, 10.2, 11.6):
        for q in (-0.5, -0.25, 0.0, 0.25, 0.5):
            P = powers(Planted(L, h, q, 4.0 if MUT == "ends" else 1.0))[:, 0]
            ok &= verdict(abs(P.mean() - q) < 0.15, f"planted q {q:+.2f}, h {h}: read {P.mean():+.2f} ({P.min():+.2f} to {P.max():+.2f})")
    return ok


def ends():
    S = solved()
    for name, tau, side in (("after a reversal", (0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2), 1), ("before the next one", (0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 2.5, 3), -1)):
        print(f"D 4, {name}; tau " + " ".join(f"{t:7g}" for t in tau))
        t = np.array(tau)
        for k in (3, 4, 5, 6):
            R = S[4.0, k]
            x = t if side > 0 else R.h - t
            level = R.angle(0.45 * R.h)[1][0]
            print(f"  solution {k}: F     " + " ".join(f"{v:7.3f}" for v in R(x)) + "\n" + f"     eta' - {level:.3f} " + " ".join(f"{v:7.3f}" for v in R.angle(x)[1] - level))
        s = math.sqrt(3)
        T, turn = np.exp(-side * t), math.cos(0.163)                 # two poles of strength 1/s at ln T = +-0.163 i
        pair = 2 / s * T * (T - turn) / (T * T - 2 * T * turn + 1)
        print("  a pole pair (isotropic collapse): F " + " ".join(f"{v:7.3f}" for v in np.abs(pair)))
    print("the ring after a reversal: first trough and next crest of eta' less its level, the time between them, against half a turn and the decay of a wave on the static region")
    for (D, k), R in sorted(S.items()):
        if (D, k) in ((3.8, 6), (4.0, 5), (4.0, 6), (4.5, 6), (5.0, 7)):
            t = np.linspace(0.5, R.h - 2, 4001)
            e1, level, n = R.angle(t)[1], R.angle(0.45 * R.h)[1][0], D - 2
            i = np.where((e1[1:-1] < e1[:-2]) & (e1[1:-1] < e1[2:]))[0][0] + 1
            i = [i, i + np.where((e1[i + 1:-1] > e1[i:-2]) & (e1[i + 1:-1] > e1[i + 2:]))[0][0] + 1]
            lo, hi = e1[i] - level
            turn = math.pi / math.sqrt(2 * n - n * n / 4)
            print(f"  D {D:g}, solution {k}: {lo:+.3f} at {t[i[0]]:.2f}, {hi:+.3f} at {t[i[1]]:.2f}: {t[i[1]] - t[i[0]]:.2f} apart, ratio {-hi / lo:.2f}; static {turn:.2f}, {math.exp(-n * turn / 2):.2f}")
    print("how fast eta' leaves its level before a reversal: d ln|eta''|/d tau where eta' is 3/4, 1/2 and 1/4 of its level, against 2(s - 1)")
    for (D, k), R in sorted(S.items()):
        if (D, k) in ((3.4, 5), (4.0, 5), (4.0, 6), (4.5, 6), (5.0, 7), (6.0, 7)):
            t = np.linspace(0.45 * R.h, R.marks()[1] + 0.5, 4001)
            e1 = R.angle(t)[1]
            e2 = np.gradient(e1, t)
            rate = np.gradient(np.log(np.abs(np.where(e2 < 0, e2, np.nan))), t)
            at = [rate[np.where(e1 > f * e1[0])[0][-1]] for f in (0.75, 0.5, 0.25)]
            print(f"  D {D:g}, solution {k}: " + " ".join(f"{v:.2f}" for v in at) + f"; {2 * (math.sqrt(D - 1) - 1):.2f}")
    return True


def carry(values, hs, h):
    """through the given solutions as a polynomial in 1/h"""
    return sum(v * np.prod([(1 / h - 1 / b) / (1 / a - 1 / b) for b in hs if b != a]) for v, a in zip(values, hs))


def equal_share(T, h, x):
    return 1 / carry([1 / t(x * t.h) for t in T], [t.h for t in T], h)


# a variable y(F), dy/dF and F(y): which one grows evenly?
GROWS = {
    "arcoth F": (lambda F: np.arctanh(1 / F), lambda F: -1 / (F * F - 1), lambda y: 1 / np.tanh(y)),
    "1/F": (lambda F: 1 / F, lambda F: -1 / F**2, lambda y: 1 / y),
    "ln F": (np.log, lambda F: 1 / F, np.exp),
    "F": (lambda F: F, lambda F: 1 + 0 * F, lambda y: y),
    "ln (F - 1)": (lambda F: np.log(F - 1), lambda F: 1 / (F - 1), lambda y: 1 + np.exp(y)),
    "(F^2 - 1)^(-1/2)": (lambda F: (F * F - 1) ** -0.5, lambda F: -F * (F * F - 1) ** -1.5, lambda y: np.sqrt(1 + 1 / y**2)),
}


def course(T, h, x, grows="arcoth F", bare=False, edge=1.0, cut=0.45):
    """F of a solution of half period h from those in T. In the first and the last unit of tau 1/F at the same tau is carried on. Between them eta' = b + after(tau) + before(h - tau),
    the two measured on the last of T as eta' less its value at `cut`, and b makes the ends meet. grows: another variable in place of eta"""
    L, hs = T[-1], [t.h for t in T]
    y, by_F, back = GROWS[grows]
    slope = lambda t: by_F(L(t)) * L(t, 1)  # noqa: E731
    first, last = (lambda t: 1 / carry([1 / u(t) for u in T], hs, h)), (lambda t: 1 / carry([1 / u(u.h - t) for u in T], hs, h))  # noqa: E731
    t = np.linspace(edge, h - edge, 3001)
    level = slope(cut * L.h)[0]
    push = np.where(t < cut * L.h, slope(np.minimum(t, cut * L.h)) - level, 0) + np.where(h - t < (1 - cut) * L.h, slope(np.maximum(L.h - h + t, cut * L.h)) - level, 0)
    sums = np.r_[0, np.cumsum(push[1:] + push[:-1]) * (t[1] - t[0]) / 2] * (not bare)
    a, z = y(first(edge))[0], y(last(edge))[0]
    v = a + sums + (z - a - sums[-1]) * (t - edge) / (h - 2 * edge)
    tau = x * h
    return np.where(tau < edge, first(np.minimum(tau, edge)), np.where(tau > h - edge, last(np.minimum(h - tau, edge)), back(np.interp(tau, t, v))))


TRIES = [(4.0, (3, 4, 5), 6), (4.0, (3, 4), 5), (3.4, (3, 4), 5), (4.5, (3, 4, 5), 6), (4.5, (3, 4), 5), (5.0, (4, 5, 6), 7), (5.0, (3, 4, 5), 6), (6.0, (4, 5, 6), 7), (7.0, (5, 6), 7)]


def misses(S, D, known, k, **how):
    R = S[D, k]
    x = np.linspace(1 / R.h, 1 - 1 / R.h, 401)
    T = [S[D, j] for j in known]
    e, r = course(T, R.h, x, **how) - R(x * R.h), equal_share(T, R.h, x) - R(x * R.h)
    return [f(v) for v in (e, r) for f in (lambda v: np.abs(v).max(), lambda v: np.sqrt((v**2).mean()))]


def forecast():
    S, ok = solved(), True
    how = dict(grows="F" if MUT == "plain" else "arcoth F", bare=MUT == "bare")
    for D, known, k in TRIES:
        a, b, c, d = misses(S, D, known, k, **how)
        text = f"D {D:g}, solution {k} from {' '.join(map(str, known))}, one unit of tau off each reversal: F off by {a:.4f} at most, {b:.4f} rms; curve of equal share {c:.4f}, {d:.4f}"
        ok &= verdict(a < 0.03 and a < c / 2, text + " (bars 0.03 and half of the other)") if (D, k) == (4.0, 6) else print("    " + text) is None
    a, b, _, _ = misses(S, 4.0, (3, 4, 5), 6, bare=True)
    print(f"    D 4, solution 6, without the two ends: {a:.4f} at most, {b:.4f} rms")
    R, T, x = S[4.0, 6], [S[4.0, k] for k in (3, 4, 5)], np.linspace(0.1, 0.9, 321)
    print(f"    D 4, solution 6, with the half period of an equal step: {np.abs(course(T, 2 * T[2].h - T[1].h, x) - R(x * R.h)).max():.4f} at most from 0.1 to 0.9 of the time")
    x = np.linspace(0.3, 0.9, 321)
    print("    D 4, solution 6, from 0.3 to 0.9 of the time only: " + ", ".join(f"{n} {np.abs(f - R(x * R.h)).max():.4f} at most" for n, f in (("course", course(T, R.h, x)), ("equal share", equal_share(T, R.h, x)))))
    print("another variable that grows evenly between the same ends, F off at most and rms:")
    for D, known, k in ((3.4, (3, 4), 5), *TRIES[:2], TRIES[3], TRIES[5]):
        print(f"  D {D:g}, solution {k}: " + "; ".join(f"{v} {a:.4f}, {b:.4f}" for v in GROWS for a, b in [misses(S, D, known, k, grows=v)[:2]]))
    return ok


def seven():
    S = solved()
    T, h = [S[4.0, k] for k in (4, 5, 6)], 13.059
    x = np.round(np.arange(0.05, 0.951, 0.05), 2)
    F, G = course(T, h, x), equal_share(T, h, x)
    fine = np.linspace(0.3, 0.95, 2601)
    f = course(T, h, fine)
    i = int(np.argmin(f))
    print(f"solution 7 at D 4 with half a period {h}: least rate {f[i]:.4f} at {fine[i]:.3f}; with 13.047 {course(T, 13.047, fine).min():.4f}")
    _, L = line(show=False)
    out = ["kind,D,solution,h,x,name,value"]
    for r in L:
        out += [f"line,{r[0]:g},{r[1]},{r[2]:.6f},,{n},{v:.4f}" for n, v in zip(("q", "q_low", "q_high", "q_corrected", "eta_start", "b_h", "eta_end"), r[3:])]
    out += [f"forecast,4,7,{h},{a:.2f},{n},{v:.4f}" for n, c in (("rate", F), ("rate_equal_share", G)) for a, v in zip(x, c)]
    out += [f"forecast,4,7,{h},{fine[i]:.3f},least_rate,{f[i]:.4f}"]
    with open(OUT, "w", encoding="utf-8") as g:
        g.write("\n".join(out) + "\n")
    print(" ".join(f"{a:.2f}:{v:.3f}/{w:.3f}" for a, v, w in zip(x, F, G)))
    return True


def frame(svg, x, y, w, h, xr, yr, xname, yname):
    return G.axes(svg, x, y, w, h, xr, yr, xname, yname, lambda v: f"{v:g}", lambda v: f"{v:g}")


def curve(svg, X, Y, x, y, color, width=2, dash=""):
    """the part inside the frame"""
    pts, run = [], []
    for u, v in zip(x, y):
        inside = Y.lo <= v <= Y.hi and X.lo <= u <= X.hi
        if inside:
            run.append(f"{X(u):.1f},{Y(v):.1f}")
        if run and not inside:
            pts.append(run)
            run = []
    for r in pts + [run]:
        if len(r) > 1:
            svg.add(f'<polyline points="{" ".join(r)}" fill="none" stroke="{color}" stroke-width="{width}"{dash and f" stroke-dasharray={chr(34)}{dash}{chr(34)}"}/>')


def first_picture(S, color):
    svg = G.Svg(860)
    top = G.caption(svg, 16, 26, "At the center arcoth F grows evenly once the oscillation after a reversal has died out, most clearly in solution 6",
                    "Four dimensions. F: how fast the field at the center changes per unit of time, the time counted as -ln of the time left. Each curve runs from one reversal to the next.") + 14
    X, Y = frame(svg, 60, top, 340, 300, (0, 12), (0, 5), "time since the reversal", "rate F of the field at the center")
    U, V = frame(svg, 490, top, 340, 300, (0, 12), (-0.4, 0.4), "time since the reversal", "growth of arcoth F per unit of time")
    G.legend(svg, 400, top + 18, [(f"solution {k}" if k == 3 else str(k), color[k]) for k in (3, 4, 5, 6)])
    for k in (3, 4, 5, 6):
        R = S[4.0, k]
        t = np.linspace(0.005, R.h - 0.005, 1600)
        curve(svg, X, Y, t, R(t), color[k])
        t = t[R(t) > 1.05]
        curve(svg, U, V, t, R.angle(t)[1], color[k])
    G.callout(svg, U(5), V(S[4.0, 6].angle(5)[1][0]), "even growth, solution 6", dx=10, dy=-46)
    G.callout(svg, U(1.08), V(0.035), "oscillation", dx=14, dy=70)
    return svg.finish(G.footnote(svg, ["solution_harmonics.csv; notes/CENTER_DATA.md"], None, [], top + 352))


def second_picture(S, color):
    svg = G.Svg(860)
    top = G.caption(svg, 16, 26, "No equation F'' = f(F, F') holds at the center. Even growth of arcoth F with measured ends still forecasts solution 6 from 3 to 5",
                    "Four dimensions. Left: the moment when the falling rate F passes 2. Such an equation would put all dots on one curve. Right: what the forecast misses.") + 14
    X, Y = frame(svg, 70, top, 330, 300, (-0.9, -0.25), (-0.2, 1.8), "F'", "F''")
    for r in rows("center_data_held.csv"):
        if float(r["level"]) == 2:
            svg.add(f'<circle cx="{X(float(r["F1"])):.1f}" cy="{Y(float(r["F2"])):.1f}" r="4" fill="{G.SERIES[9]}" stroke="{G.SURFACE}" stroke-width="1"/>')
    for k in (2, 3, 4, 5, 6):
        a, b = jet(S[4.0, k], 2.0)
        G.marker(svg, "circle", X(a), Y(b), color[k], f"solution {k}")
        svg.text(X(a) + (0 if k > 2 else 10), Y(b) + (20 if k in (3, 5) else -11), str(k), size=12, fill=G.INK, anchor="middle")
    svg.text(394, top + 18, "gray: 65 fields with the period held off a solution", size=11, anchor="end")
    svg.text(394, top + 34, "numbers: the solutions", size=11, anchor="end")
    R = S[4.0, 6]
    x = np.linspace(1 / R.h, 1 - 1 / R.h, 800)
    T = [S[4.0, k] for k in (3, 4, 5)]
    U, V = frame(svg, 500, top, 330, 300, (0, 1), (-0.1, 0.1), "part of the time between two reversals", "forecast of F less the solved F")
    curve(svg, U, V, x, equal_share(T, R.h, x) - R(x * R.h), G.SERIES[1])
    curve(svg, U, V, x, course(T, R.h, x) - R(x * R.h), G.SERIES[0], 2.5)
    G.legend(svg, 826, top + 18, [("even growth with measured ends", G.SERIES[0])])
    G.legend(svg, 826, top + 34, [("same part of the time carried on", G.SERIES[1])])
    return svg.finish(G.footnote(svg, ["center_data_held.csv, solution_harmonics.csv; notes/CENTER_DATA.md"], None, ["the first and the last unit of time are carried on and not shown on the right"], top + 352))


def plot():
    color, S, ok = ramp(range(1, 7)), solved(), True
    for name, make in (("center_data.svg", first_picture), ("center_data_law.svg", second_picture)):
        text, path = make(S, color), os.path.join(HERE, name)
        if "--check" in sys.argv:
            ok &= verdict(open(path, encoding="utf-8").read() == text, f"{name} is that of the tables")
        else:
            open(path, "w", encoding="utf-8").write(text)
    return ok


if __name__ == "__main__":
    todo = {"write": write, "surface": surface, "line": line, "planted": planted, "ends": ends, "course": forecast, "seven": seven, "plot": plot}.get(ARGS[0] if ARGS else "")
    good = todo() if todo else sys.exit(__doc__)
    sys.exit(good is not None and not good)
