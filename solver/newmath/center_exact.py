#!/usr/bin/env python3
"""The center of a discretely self-similar collapse without an approximation, and the two sides of the relation for a rest (notes/CENTER_EXACT.md, #1326).

The field equations are integrated from the regular center outward in null coordinates, with the center's field over a whole period as the only input. Notation as in
notes/REST_GAIN_REVIEW.md: T the proper time left at the center, tau = -ln T, F the center's rate, z = ln(r/T) with T read where the center has the same field.

Run from the repository's root as `python3 solver/newmath/center_exact.py CMD`. A CMD exits 1 when a bar is missed.

  steady [--mutate=source]     a constant rate against phi_tail of rest_wave.py, a slow drift against the second function of rest_gain_held.py. source: n/2 of the wave equation 1 % too large
  check  [--mutate=cone|drift|push|loop]  from the stored courses: the gains and the two sides of center_exact.csv again, within 2e-3, and the verdicts of the note. cone: the center placed 0.05 off
                               against the light cone. drift: the change of the rate left out. push: the size of each push 20 % too large.
                               loop: the finite part of the flux to the light cone with the wrong sign. Two minutes
  table                        center_exact.csv from the stored courses, and the note's tables as markdown. The rows `solved` are kept
  solved DIR                   y - 1 from the center against the solved field at ln(r/T) = 0.6, 1 and 1.5, and v from both; rows `solved`. DIR holds NAME.txt of flow_period with
                               NAME.trk and NAME.met, the outputs of its commands track and metric, NAME = s4_5 for solution 4 at D 5
  course DIR                   center_exact_course.csv from NAME.txt and NAME.trk
  push   DIR                   center_exact_push.csv from DIR/rNAME (the solution, its first piece at the center's reversal) and DIR/NAME_pP (the field closed up to a push of X^P), .txt, .met, and NAME_pP.log
  plot   [--check]             center_exact.svg

center_exact_course.csv: the field at the center, phi = sum of cos_part cos(n x) + sin_part sin(n x), x = 2 pi tau/period, as in solution_harmonics.csv, which holds D 4. Float64."""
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


# the field equations from the center outward

class Field:
    """ds^2 = -f du dv + r^2 dOmega_n, u = -e^(-a), v = -e^(-b), on the grid s = (a + b)/2 (period P) and k = b - a, from the center's field phi = slope s + w(s).
    r = e^(-s) R. Fourier in s, DOP853 in k. Stored up to k = top and at `far`: sigma = sqrt2 phi, l = ln r and y, each with its s- and k-derivative"""

    def __init__(self, n, P, w, slope=0.0, top=12.0, far=None, out=0.025, tol=1e-10, k0=0.01):
        N = len(w)
        self.n, self.P, self.N, self.slope, self.s, self.w = n, P, N, slope, P * np.arange(N) / N, w
        m = np.arange(N // 2 + 1)
        self.iw = 2j * np.pi * m / P * np.exp(-36 * (m / (N / 2)) ** 24)
        self.iw[-1] = 0
        self.n2 = n / 2 * (1.01 if MUT == "source" else 1)
        self.k = np.r_[k0, np.arange(out, min(top, 6) + out / 2, out), np.arange(6.05, min(top, 14) + 0.01, 0.05), np.arange(14.1, top + 0.01, 0.1), [far] if far else []]
        from scipy.integrate import solve_ivp
        o = solve_ivp(self.rhs, (k0, self.k[-1]), self.start(w, k0), method="DOP853", t_eval=self.k, rtol=tol, atol=tol * 1e-2, first_step=k0 / 10)
        if not o.success:
            raise RuntimeError(o.message)
        self.evals = o.nfev
        self.keep(o.y.T.reshape(len(self.k), 6, N))

    def d(self, x):
        return np.fft.irfft(self.iw * np.fft.rfft(x, axis=-1), self.N, axis=-1)

    def start(self, w, k0, order=8):
        """the regular power series in k"""
        n, N = self.n, self.N
        R, L, p = (np.zeros((order + 2, N)) for _ in range(3))      # coefficients of k^i
        R[1], p[0] = 0.5, w

        def mul(a, b):
            out = np.zeros((order + 2, N))
            for i in range(order + 2):
                out[i:] += a[i] * b[:order + 2 - i]
            return out

        def dk(a):
            out = np.zeros_like(a)
            out[:-1] = np.arange(1, order + 2)[:, None] * a[1:]
            return out

        def sums():
            Rs, ps, Ls = self.d(R), self.d(p), self.d(L)
            ps[0] += self.slope
            Rk, pk, e, term = dk(R), dk(p), np.zeros_like(L), np.zeros_like(L)
            term[0] = 1
            for i in range(1, order + 2):                            # e^L
                e, term = e + term, mul(term, L) / i
            q = (mul(Rs - R, Rs - R) / 4 - mul(Rk, Rk)) + e / 4
            a = mul(R, (self.d(Rs) - 2 * Rs + R) / 4 - dk(Rk)) + (n - 1) * q
            two = mul(mul(R, R), 2 * n * (mul(ps, ps) / 4 - mul(pk, pk)) + self.d(Ls) / 4 - dk(dk(L))) - n * (n - 1) * q
            pp = mul(R, self.d(self.d(p)) / 4 - dk(pk)) + self.n2 * (mul(ps, Rs - R) / 2 - 2 * mul(pk, Rk))
            return a, two, pp
        for m in range(2, order + 1, 2):
            a, two, pp = (v[i] for v, i in zip(sums(), (m, m, m - 1)))
            # a = (m+1)(m+2n-2)/2 rho - (n-1)/4 l, two = (m(m-1) + n(n-1))/4 l - n(n-1)(m+1) rho
            A, B, C, E = (m + 1) * (m + 2 * n - 2) / 2, -(n - 1) / 4, -n * (n - 1) * (m + 1), (m * (m - 1) + n * (n - 1)) / 4
            R[m + 1], L[m] = (E * a - B * two) / (A * E - B * C), (A * two - C * a) / (A * E - B * C)
            p[m] = pp / ((m * (m - 1)) / 2 + self.n2 * m)
        x = k0 ** np.arange(order + 2)
        x1 = np.r_[0, np.arange(1, order + 2) * x[:-1]]
        return np.concatenate([x @ R, x1 @ R, x @ p, x1 @ p, x @ L, x1 @ L])

    def second(self, Y):
        R, Rk, p, pk, L, Lk = Y
        n = self.n
        Rs, ps = self.d(R), self.d(p)
        Rss, pss, Lss = self.d(Rs), self.d(ps), self.d(self.d(L))
        ps = ps + self.slope
        h = (Rs - R) / 2
        A, B, pa, pb = h - Rk, h + Rk, ps / 2 - pk, ps / 2 + pk
        q = (n - 1) * (A * B + np.exp(L) / 4) / R
        return (Rss - 2 * Rs + R) / 4 + q, pss / 4 + self.n2 * (A * pb + B * pa) / R, Lss / 4 - n * q / R + 2 * n * pa * pb

    def rhs(self, k, Y):
        Y = Y.reshape(6, self.N)
        a, b, c = self.second(Y)
        return np.concatenate([Y[1], a, Y[3], b, Y[5], c])

    def keep(self, Y):
        R, Rk, p, pk, L, Lk = np.moveaxis(Y, 1, 0)
        sec = [self.second(y) for y in Y]
        Rkk, Lkk = (np.array([v[i] for v in sec]) for i in (0, 2))
        Rs = self.d(R)
        h, hk, hs = (Rs - R) / 2, (self.d(Rk) - Rk) / 2, (self.d(Rs) - Rs) / 2
        Rsk = self.d(Rk)
        g = -4 * (h * h - Rk * Rk) * np.exp(-L)                     # |grad r|^2
        gk = -4 * (2 * h * hk - 2 * Rk * Rkk) * np.exp(-L) - g * Lk
        gs = -4 * (2 * h * hs - 2 * Rk * Rsk) * np.exp(-L) - g * self.d(L)
        n, r2 = self.n, math.sqrt(2)
        self.y = (n - 1) * (1 / g - 1), -(n - 1) * gs / g**2, -(n - 1) * gk / g**2
        self.sig = r2 * (p + self.slope * self.s), r2 * (self.d(p) + self.slope), r2 * pk
        self.l = np.log(R) - self.s, Rs / R - 1, Rk / R
        # the equation that is not used: r_bb - r_b (ln f)_b + 2 r phi_b^2 = 0, with ln f less 2 s
        Rss, Lb = self.d(Rs), self.d(L) / 2 + Lk - 1
        rbb = (Rss - 2 * Rs + R) / 4 + (Rsk - Rk) + Rkk
        self.miss = (rbb - (h + Rk) * Lb + 2 * R * (self.d(p) / 2 + self.slope / 2 + pk) ** 2) / R


def steady():
    """a constant rate against phi_tail of rest_wave.py, and a slow drift against the second function of rest_gain_held.drifting_core"""
    rw, rg = near("rest_wave", "rest_gain_held")
    zs, far, off = np.array([-0.5, 0.0, 0.3, 0.6, 1.0, 1.5, 2.2]), 0.0, 0.0
    for n, F in ((2.0, 2.0), (2.0, 1.5), (2.5, 1.6), (3.0, 1.45)):
        y = curves(slices(Field(n, 1.0, np.zeros(8), slope=F / math.sqrt(2), top=10), [0.0]), zs)[0]
        miss = np.abs(y - rw.phi_tail(n, np.full(len(zs), F), zs)).max()
        P, size, N = 160.0, 0.2, 64
        f = Field(n, P, -size * P / (2 * np.pi * math.sqrt(2)) * np.cos(2 * np.pi * np.arange(N) / N), slope=F / math.sqrt(2), top=14)
        up, down = curves(slices(f, [0.0, P / 2]), zs)                       # the same rate with the drift +- 2 pi size/P
        term = (up - down) / (4 * np.pi * size / P)
        z, _, y1 = rg.drifting_core(n, np.array([F]))
        want = np.interp(zs, z, y1[:, 0])
        far, off = max(far, miss), max(off, np.abs(term - want).max() / np.abs(want).max())
        print(f"D {n + 2:g}, F {F}: the steady tail off by {miss:.1e}; drift term {np.round(term, 4)}, known {np.round(want, 4)}")
    return 0 if verdict(far < 1e-4 and off < 1e-3, f"steady tail within {far:.1e} (bar 1e-4), drift term within {100 * off:.2f} % of its size (bar 0.1 %)") else 1


def verdict(ok, text):
    print(("pass: " if ok else "FAIL: ") + text)
    return bool(ok)


# a center: its field over the period and one rest of it

def near(*names):
    """modules of this folder, which read the command line when they are loaded"""
    keep, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, HERE)
    out = [__import__(v) for v in names]
    sys.argv = keep
    return out


COURSES = os.path.join(HERE, "center_exact_course.csv")


def harmonics(D, k):
    """half period and (n, cos part, sin part) of the field at the center against tau = -ln T"""
    path, pick = (os.path.join(HERE, "solution_harmonics.csv"), lambda r: r["function"] == "center") if D == 4 else (COURSES, lambda r: float(r["D"]) == D)
    R = [r for r in csv.DictReader(v for v in open(path) if v[0] != "#") if r["solution"] == str(k) and pick(r)]
    return float(R[0]["period"]) / 2, np.array([(int(r["n"]), float(r["cos_part"]), float(r["sin_part"])) for r in R]).T


def read_track(path):
    """half period and odd harmonics of the field at the center against tau = -ln T, 0 where it passes zero upward, from `flow_period track` (clock s, dphi/dX at the center, gbar on the cone)"""
    from scipy.interpolate import make_interp_spline
    from scipy.optimize import brentq
    h = float(open(path.replace(".trk", ".txt")).read().split("\n")[2].split()[0])
    s, p, g, _ = np.loadtxt(path).T
    N = 16384
    x, k = np.arange(2 * N) * h / N, np.fft.rfftfreq(2 * N, 1 / (2 * N)) * math.pi / h
    wide = np.concatenate([s + j * h for j in range(-1, 4)])
    per = lambda f, sign: make_interp_spline(wide, np.concatenate([sign ** abs(j) * f for j in range(-1, 4)]), k=7)  # noqa: E731
    left = np.fft.irfft(np.fft.rfft(per(2 / g, 1)(x)) / (1 - 1j * k), 2 * N)                # T e^s
    c = np.fft.rfft(per(2 * p / g, -1)(x))
    c[1::2] /= 1j * k[1::2]
    c[::2] = 0
    w = 2 * math.pi / (2 * h)
    tau = x - np.log(left)
    series = lambda f, t: make_interp_spline(np.concatenate([tau + 2 * j * h for j in (-1, 0, 1)]), np.tile(f, 3), k=7)(t)  # noqa: E731
    phi = np.fft.irfft(c, 2 * N)
    i = next(j for j in range(1, 2 * N) if phi[j - 1] < 0 <= phi[j])
    zero = brentq(lambda t: float(series(phi, t)), tau[i - 1], tau[i])
    c = np.fft.rfft(series(phi, (zero + x - tau[0]) % (2 * h) + tau[0])) / N
    n = np.arange(1, 1200, 2)
    size = np.abs(c[n])
    floor = max(1e-11, 20 * np.median(size[-60:]))                  # a coarse state leaves noise on the high harmonics
    n = n[: np.argmax(size < floor)]
    return h, (n, c[n].real, -c[n].imag), w


class Center:
    """the center of solution k over its period, its wave, and the rest whose middle is next to the plane's origin. The last stored layer, k = far, is the light cone"""

    def __init__(self, D, k, top=12.0, far=100.0, fine=2.6, course=None, **kw):
        self.D, self.solution, self.n, self.sq = D, k, D - 2, math.sqrt(D - 1)
        self.h, (m, a, b) = course or harmonics(D, k)
        M = fine * m[-1]
        N = min(v for q in range(4, 14) for v in (2**q, 3 * 2 ** (q - 1), 5 * 2 ** (q - 2)) if v >= M)
        t = np.outer(2 * np.pi * np.arange(N) / N, m)
        self.w = np.cos(t) @ a + np.sin(t) @ b
        self.field = Field(self.n, 2 * self.h, self.w, top=top, far=far, **kw)
        self.rest()

    def at(self, t, order=0):
        """sqrt2 phi at the center and its derivatives in tau, signed so that it rises in the rest"""
        m = np.arange(len(self.w) // 2)
        c = np.fft.rfft(self.w)[:-1] * (1j * np.pi * m / self.h) ** order * np.where(m > 0, 2, 1) / len(self.w)
        return self.up * math.sqrt(2) * (np.exp(1j * np.pi / self.h * np.outer(t, m)) @ c).real

    def rest(self):
        from scipy.optimize import brentq
        F, h, self.up = self.field, self.h, 1.0
        g, last = F.sig[1][-1] / F.l[1][-1], slice(None, F.N // 2)   # of half a period of the last layer
        up = -np.sign(g[np.argmax(np.abs(g[last]))])
        i = flat(np.abs(g[last]))
        self.fixed = np.median((F.l[0][-1] + up * F.sig[0][-1])[i]) + h * self.sq / 2
        self.up, self.cone_rate = up, np.median(np.abs(g[i]))
        t = np.linspace(-far_turns(h, F.k[-1]), 6 * h, 40001)
        r = self.at(t, 1)
        ends = [brentq(lambda u: float(self.at([u], 1)[0]), t[j], t[j + 1], xtol=1e-13) for j in np.where(np.diff(np.sign(r)) != 0)[0]]
        size = self.at(ends)
        self.t0, self.A = min(((a, v) for a, u, v in zip(ends, size, size[1:]) if v > u), key=lambda p: abs(-p[0] - self.fixed + self.sq * p[1] - h / 2))
        self.v = -self.t0 - self.fixed + self.sq * self.A - h / 2

    def slices(self, x):
        """`slices` at the shares x of the rest"""
        return slices(self.field, self.t0 + self.h * np.asarray(x))


def slices(F, t):
    """along the surfaces of the field that the center has at the times t: z = ln(r/T), y - 1 and dy/dz, rows by time"""
    t = np.asarray(t, float)
    s, m, slope, lin = t.copy(), np.arange(F.N // 2), 0.0, math.sqrt(2) * F.slope
    norm, out, want = np.where(m > 0, 2, 1) / F.N, [], None
    for j in range(len(F.k) - (F.k[-1] > 50)):
        def read(s, V):
            E = np.exp(2j * np.pi / F.P * np.outer(s, m))
            return [(E @ (np.fft.rfft(v[j])[:-1] * norm)).real for v in V]
        flat = F.sig[0] - lin * F.s, F.sig[1]
        if want is None:
            want = math.sqrt(2) * (np.exp(2j * np.pi / F.P * np.outer(t, m)) @ (np.fft.rfft(F.w)[:-1] * norm)).real + lin * t
        s = s - slope * (F.k[j] - F.k[max(j - 1, 0)])
        for _ in range(8):
            a, b = read(s, flat)
            step = (a + lin * s - want) / b
            s = s - step
            if np.abs(step).max() < 1e-12:
                break
        sk, ss, lg, ls, lk, y, ys, yk = read(s, (F.sig[2], F.sig[1], F.l[0] + F.s, F.l[1], F.l[2], *F.y))
        slope = sk / ss
        out.append((lg - s + t, y - 1, (yk - ys * slope) / (lk - ls * slope)))
    return [np.array(v).T for v in zip(*out)]


def flat(rate):
    """the places on the light cone where the field is at rest, up to 1e-3 of its largest rate; there ln r + sigma is constant"""
    top = np.sort(rate)[-max(3, len(rate) // 50)]
    i = np.argmin(np.abs(rate - top))
    good = rate > top - 1e-3
    a = b = i
    while a > 0 and good[a - 1]:
        a -= 1
    while b < len(rate) - 1 and good[b + 1]:
        b += 1
    return np.arange(a, b + 1)


def far_turns(h, far):
    """how far back the rest next to the origin can lie: the last layer is far/2 behind the center's time"""
    return far / 2 + 6 * h


def curves(cut, zs, slope=False):
    """y - 1, or dy/dz, on every slice at the depths zs (one row per slice)"""
    from scipy.interpolate import CubicHermiteSpline
    got = []
    for a, b, c in zip(*cut):
        row = []
        for z in np.atleast_1d(zs):
            j = np.argmax(a > z)
            row.append(CubicHermiteSpline(a[j - 1:j + 1], b[j - 1:j + 1], c[j - 1:j + 1])(z, int(slope)) if j else np.nan)
        got.append(row)
    return np.array(got, float)


def curve(cut, z):
    """y - 1 and dy/dz at ln(r/T) = z on every slice"""
    return np.array([curves(cut, z)[:, 0], curves(cut, z, True)[:, 0]])


# the relation for a rest: its left side, the wave of the core, over its right side, the tails of the later reversals

SHARE = np.round(np.arange(0, 0.8501, 0.01), 2)


def course_of(c, name):
    """a Center as the plain record that the readings below take"""
    x = c.t0 + c.h * SHARE
    return dict(name=name, n=c.n, h=c.h, A=c.A, v=c.v, f=c.at(x), L=c.v - c.sq * c.A + c.h / 2 - c.h * SHARE, F=c.at(x, 1))


def passed(D, q):
    """product over i >= 0 of 1/passes(m cosh(q + w0/2 + i w0)), the factor of rest_length_review.core_factor at any complex rapidity q"""
    from scipy.special import loggamma
    w0, m, out = 2 * math.atanh(1 / math.sqrt(D - 1)), math.sqrt(2 - (D - 2) / 4), np.ones(np.shape(q), complex)
    for i in range(40):
        k = m * np.cosh(q + w0 / 2 + i * w0)
        big = np.abs(k) > 1e5
        j = np.where(big, 2e5, k)
        out = out * np.where(big, 1 + 3.25 / k, np.exp(2 * loggamma(0.5 + j) - loggamma(1 + j) - loggamma(j)) * (j + 1.5) / (j - 1.5))
        if np.abs(k).min() > 1e7:
            break
    return out


def roots(n, F):
    return np.roots([F * F - 1, n * F * F, 2 * n * F * F])


FAR = {}


def far_tail(n):
    """g, c and b of the tail far out, y - 1 = Re[e^(gz) (c + F' (b0 + b1 z + b2 z^2))], as functions of the rate, read from ln(r/T) = 2.4 to 4.4"""
    if n not in FAR:
        from scipy.interpolate import CubicSpline
        rates = np.r_[np.arange(math.sqrt(8 / (8 - n)) + 0.03, 2.0, 0.03), np.arange(2.0, 7.01, 0.1)]
        z, y, y1 = near("rest_gain_held")[0].drifting_core(n, rates, z1=4.6)
        i, rows = (z >= 2.4) & (z <= 4.4) & (np.arange(len(z)) % 5 == 0), []
        for j, F in enumerate(rates):
            g = next(q for q in roots(n, F) if q.imag >= 0)
            e = np.exp(g * z[i])
            fit = lambda q, k: np.linalg.lstsq(np.array([v for a in range(k) for v in ((e * z[i] ** a).real, -(e * z[i] ** a).imag)]).T / np.abs(e)[:, None], q / np.abs(e), rcond=None)[0]  # noqa: B023, E731
            c, b = fit(y[i, j], 1), fit(y1[i, j], 3)
            rows.append(np.r_[g, c[0] + 1j * c[1], b[::2] + 1j * b[1::2]])
        FAR[n] = CubicSpline(rates, np.array(rows))
    return FAR[n]


class Reading:
    """C(a, b) + K(b): the sum along ln(r/T) = z, and the flux at fixed field from its end to the light cone, as a loop around the cone. The wave is the tail far out with its drift
    term, carried inward as the linear wave it is there. The factor of the later reversals is inside the test function, sum of c_j e^((lam+j) eta) J_(-lam-j)(m rho)"""

    def __init__(self, c):
        import mpmath as mp
        from scipy.interpolate import CubicSpline
        rl, = near("rest_length")
        n = self.n = c["n"]
        self.c, self.rn, self.sq, self.m = c, math.sqrt(n), math.sqrt(n + 1), math.sqrt(2 - n / 4)
        self.lam = complex(n * c["h"] / 2, math.pi) / (2 * math.atanh(1 / self.sq))
        self.to, self.tail = rl.target(n + 2, c["h"]), far_tail(n)
        self.drift = 0.0 if MUT == "drift" else 1.0
        self.f, self.L, self.F = (CubicSpline(SHARE, c[u] + (0.05 if MUT == "cone" and u == "L" else 0)) for u in "fLF")
        q = [np.log(g / (self.rn * F) / self.m + (n / 2 + g) / self.rn / self.m + 0j) for F in np.linspace(max(1.28, math.sqrt(8 / (8 - n)) + 0.04), 3.6, 50) for g in roots(n, F)]
        q, self.js = np.array([v for v in q if v.imag < 0]), np.arange(-3, 4)
        M, P = np.exp(np.outer(q, self.js)), passed(n + 2, q)
        self.cj = np.linalg.lstsq(M, P, rcond=1e-10)[0]
        self.miss = np.abs(M @ self.cj / P - 1).max()
        self.start = [complex(mp.rgamma(1 - mp.mpc(self.lam + j))) for j in self.js]

    def place(self, x, z):
        return self.rn * (self.L(x) + z), self.rn * self.f(x) + self.c["h"] * self.rn / 2 * self.sq

    def wave(self, x, z):
        """y - 1 and dy/dz, complex z allowed"""
        g, c, *b = self.tail(self.F(x)).T
        v, out = -self.drift * self.F(x, 1) / self.L(x, 1), 0
        for G, C, B in ((g, c, b), (np.conj(g), np.conj(c), np.conj(b))):
            p = C + v * (B[0] + B[1] * z + B[2] * z * z)
            out = out + np.array([np.exp(G * z) * p, np.exp(G * z) * (G * p + v * (B[1] + 2 * B[2] * z))]) / 2
        return out

    def psi(self, x, z, e=1e-3):
        X = self.place(x, z)[0]
        y, E = self.wave(x, z), np.exp(self.rn * X / 2)
        a, b, c, d = (self.wave(x + k * e, X / self.rn - self.L(x + k * e))[0] for k in (-2, -1, 1, 2))
        return y[0] * E, (y[1] / self.rn + y[0] * self.rn / 2) * E, (a - 8 * b + 8 * c - d) / 12 / e / (self.rn * self.f(x, 1)) * E

    def test(self, far, log_far, other):
        """the test function and its X- and T-derivative at far = -X - T, other = T - X"""
        out = np.zeros((3, len(far)), complex)
        for j, c, r in zip(self.js, self.cj, self.start):
            lam, w = self.lam + j, far * other + 0j
            a, E, dE = np.full_like(w, r), np.full_like(w, r), np.zeros_like(w)
            for k in range(1, 220):
                a = -a * self.m**2 / 4 / (k * (k - lam))
                E, dE = E + a * w**k, dE + k * a * w ** (k - 1)
                if k > 20 and np.abs(a * w**k).max() < 1e-17 * np.abs(E).min():
                    break
            pre = c * np.exp(-lam * (math.log(self.m / 2) + log_far))
            a, b = pre * (-lam / far * E + other * dE), pre * far * dE
            out += np.array([pre * E, -a - b, b - a])
        return out

    def made(self, x, z):
        """what the sum gains per share of the rest"""
        X, T = self.place(x, z)
        (P, PX, PT), (J, JX, JT) = self.psi(x, z), self.test(-X - T, np.log(-X - T), T - X)
        return -((P * JX - J * PX) * self.rn * self.f(x, 1) + (P * JT - J * PT) * self.rn * self.L(x, 1)) / self.to

    def C(self, a, b, z, n=80):
        u, w = np.polynomial.legendre.leggauss(n)
        return np.sum(self.made((a + b) / 2 + (b - a) / 2 * u, z) * w) * (b - a) / 2

    def K(self, x, z, N=400):
        X, T = self.place(x, z)
        V, a = -X - T, (np.arange(N) + 0.5) * 2 * np.pi / N
        far = V * np.exp(1j * a)
        (P, _, PT), (J, _, JT) = self.psi(np.full(N, x), (-far - T) / self.rn - self.L(x)), self.test(far, math.log(V) + 1j * a, far + 2 * T)
        return np.sum(-(P * JT - J * PT) * 1j * far) * 2 * np.pi / N / self.to / (np.exp(-2j * np.pi * self.lam) - (-1 if MUT == "loop" else 1))

    def closed(self, z=1.0, cut=0.55, start=0.05):
        return self.C(start, cut, z) + self.K(cut, z)


def as_now(c, cut=0.7, depths=(0.6, 1.0), wave=None):
    """gain_of of story_oscillator.py for any course: steady tail with its drift term, the factor at the rate of each moment, the sum left open at both ends.
    wave(x, z) puts another y - 1 and dy/dz in"""
    from scipy.interpolate import CubicSpline
    so, rl = near("story_oscillator", "rest_length")
    n, x, out = c["n"], np.linspace(0.05, cut, 160), []
    _, tail, E2, factor = so.tools(n + 2)
    f, L, F = (CubicSpline(SHARE, c[u] + (0.05 if MUT == "cone" and u == "L" else 0))(x) for u in "fLF")
    v, rn = np.gradient(F, -L) * (0 if MUT == "drift" else 1), math.sqrt(n)
    for z in depths:
        X, T = rn * (L + z), rn * f + c["h"] * rn / 2 * math.sqrt(n + 1)
        i, Q = (X < 0) & (X * X > 1.02 * T * T + 1), np.clip(F, 1.2, 7.9)
        y, y1 = wave(x, z) if wave else (tail.ev(Q, z) - v * E2.ev(Q, z), tail.ev(Q, z, dy=1) - v * E2.ev(Q, z, dy=1))
        E = np.exp(rn * X / 2)
        run = rl.flux(n + 2, c["h"], X[i], T[i], (y * E)[i], ((y1 / rn + y * rn / 2) * E)[i])
        out.append(np.sum(np.diff(np.r_[0, run]) * factor(F[i])) / rl.target(n + 2, c["h"]))
    return complex(np.mean(out))


# the two sides apart: a push X^P of H on the ray of the center's reversal, whose misfit is known

def misfit(c, P):
    """misfit of a push X^P of the size 1 over the closed form of the later reversals' tails. On the region at rest the push gives y - 1 = sqrt2 n^2 2P/((P+n)(2P+n)) X^P on its ray, and its flux
    against the pure power at the light cone is in closed form (by hand); the closed form of the tails is that of rest_held.tails_part, for any D"""
    rl, = near("rest_length")
    n, s, h = c["n"], math.sqrt(c["n"] + 1), c["h"]
    w0, th, m, d = 2 * math.atanh(1 / s), math.atanh(s / 3), math.sqrt(2 - n / 4), n * h / 2
    chi, lam = (n * c["wait"] + math.log(2)) / (s + 1), complex(d, math.pi) / w0
    push = P ** (lam - 1) * 2 * P * P / ((P + n) * (2 * P + n)) * (1 + n / 2 / P) ** lam * math.exp(-m * m * math.sqrt(n) * (2 * d - 2 * chi) / (2 * P + n))
    tails = 4 * rl.between(n + 2, th).real * math.exp(-2 * d + (s + 1) * (d - chi) / 2) * np.exp(lam * math.log(m * n * math.exp(th) / (s - 1))) / (math.sqrt(2) * n * n)
    return push / tails


READINGS = {"now": lambda c: as_now(c), "now, cut 0.6": lambda c: as_now(c, 0.6), "closed, z 0.5": lambda c: Reading(c).closed(0.5), "closed": lambda c: Reading(c).closed(), "closed, z 1.5": lambda c: Reading(c).closed(1.5)}


def sides(base, pushed):
    """for each reading: its gain at the solution, the change of it with the push over the known misfit (the left side alone), and the quotient, which is the right side over its closed form"""
    known, out = pushed["size"] * (1.2 if MUT == "push" else 1) * misfit(base, pushed["P"]), {}
    for name, read in READINGS.items():
        gain = read(base)
        left = (read(pushed) - gain) / known
        left = left if left.real > 0 else -left                     # the sign of the push is that of the field on its ray
        out[name] = gain, left, gain / left
    return out


# states of flow_period

def read_field(base):
    """the record of a field from base.txt and base.met, without the integration above: the center, its time left and the light cone ray by ray. wait: clock from the first piece to the next
    reversal on the light cone"""
    from scipy.interpolate import CubicSpline, make_interp_spline
    fr, = near("flow_rings")
    head = open(base + ".txt").read(400).split("\n")
    n, h = float(head[1].split()[0]), float(head[2].split()[0])
    sq, rows = math.sqrt(n + 1), {}
    for piece in fr.read_dump(base + ".met"):
        m, o = piece["m"], np.argsort(piece["x"])
        for r in piece["steps"]:
            if r[0] < h * (1 - 1e-12):
                rows[r[0]] = r[1], r[2], make_interp_spline(piece["x"][o], r[2:2 + m][o], k=5).integrate(0, 1)
    s = np.array(sorted(rows))
    g1, p0, across = np.array([rows[v] for v in s]).T
    wide = np.concatenate([s + j * h for j in range(-3, 5)])
    spline = lambda v, sign: make_interp_spline(wide, np.concatenate([sign ** abs(j) * v for j in range(-3, 5)]), k=5)  # noqa: E731
    G, P, S = spline(g1, 1), spline(p0, -1), spline(across, -1)
    M = 16384
    x, k = np.arange(2 * M) * h / M, np.fft.fftfreq(2 * M, 1 / (2 * M)) * math.pi / h
    c = np.fft.fft(2 * P(x) / G(x))
    c[1:] /= 1j * k[1:]
    c[0] = 0
    ring = lambda v: CubicSpline(np.append(x, 2 * h), np.append(v, v[0]), bc_type="periodic")  # noqa: E731
    left, phi = ring(np.fft.ifft(np.fft.fft(2 / G(x)) / (1 - 1j * k)).real), ring(np.fft.ifft(c).real)
    cone = lambda t, d=0: phi(t % (2 * h), d) + S((t + h) % (2 * h) - h, d)  # noqa: E731
    from scipy.optimize import brentq
    t = np.linspace(0, h, 4001)
    i = np.where(np.diff(np.sign(P(t))) != 0)[0][0]
    first = brentq(P, t[i], t[i + 1])
    up, r2 = -float(np.sign(phi(first))), math.sqrt(2)
    u = first + np.linspace(0, h, 8001)
    f, T, F = up * r2 * phi(u % (2 * h)), left(u % (2 * h)) * np.exp(-u), up * r2 * P((u + h) % (2 * h) - h) * left(u % (2 * h))
    t = np.linspace(-3 * h, 4 * h, 56001)
    g, best = np.gradient(up * r2 * cone(t), t), None
    for a in range(0, 56000, 8000):                                  # one half period after the other; the rest next to the plane's origin counts
        if g[a:a + 8000].max() > 0.5:
            i = a + flat(g[a:a + 8000])
            fixed = np.median(-t[i] + up * r2 * cone(t[i])) + h * sq / 2
            off = abs(math.log(T[0]) - fixed + sq * f[-1] - h / 2)
            if best is None or off < best[0]:
                best = off, 0, fixed
    L = np.log(T) - best[2]
    share, at = (L[0] - L) / h, lambda v: CubicSpline((L[0] - L) / h, v)(SHARE)
    share[-1] = 1
    w = np.linspace(1e-6, 1.6 * h, 80001)
    v = cone(w, 1)
    return dict(n=n, h=h, A=float(f[-1]), v=float(L[0] + sq * f[-1] - h / 2), f=at(f), L=at(L), F=at(F), wait=float(w[np.argmax((v * np.sign(v[0]) * r2 < 1 / sq) & (w > 0.05 * h))]))


STATES = [(3.5, 4), (3.7, 4), (3.7, 5), (4.0, 3), (4.0, 4), (4.0, 5), (4.0, 6), (4.5, 4), (4.5, 5), (4.5, 6), (5.0, 4), (5.0, 5), (5.0, 6), (5.0, 7)]
OUT, PUSHES, SVG = (os.path.join(HERE, f) for f in ("center_exact.csv", "center_exact_push.csv", "center_exact.svg"))
VALUES = "h", "A", "v", "wait"


def solved(directory):
    """the field that the center alone gives against the solved one"""
    fr, = near("flow_rings")
    from scipy.interpolate import CubicSpline
    rows, worst = [], 0.0
    for D, k in STATES:
        base = os.path.join(directory, f"s{k}_{D:g}")
        c, known = Center(D, k), read_field(base)
        n, h, S = c.n, c.h, []
        # the clock of the state against the center's time: both have the same field at the center
        pieces = fr.read_dump(base + ".met")
        s = np.array([r[0] for q in pieces for r in q["steps"]])
        g1, p0 = (np.array([r[i] for q in pieces for r in q["steps"]]) for i in (1, 2))
        M = 8192
        x, w = np.arange(M) * h / M, np.fft.fftfreq(M, 1 / M) * 2 * math.pi / h
        o = np.unique(s, return_index=True)[1]
        wide = lambda v, sign: CubicSpline(np.concatenate([s[o] + j * h for j in range(-1, 3)]), np.concatenate([sign ** abs(j) * v[o] for j in range(-1, 3)]))  # noqa: B023, E731
        left = np.fft.ifft(np.fft.fft(wide(2 / g1, 1)(x)) / (1 - 1j * w)).real
        L = CubicSpline(np.append(x, h), np.append(left, left[0]), bc_type="periodic")
        zero = wide(p0, -1).roots()
        zero = zero[(zero >= 0) & (zero < h)][0]
        move = c.t0 - (zero - math.log(L(zero)))
        t = np.linspace(c.t0, c.t0 + h, 6001)
        back, lo, hi = CubicSpline(c.at(t), t), *c.at([c.t0, c.t0 + h])
        up = np.sign(c.at([c.t0 + 1e-2], 1)[0]) * np.sign(wide(p0, -1)(zero + 1e-2))
        ray, zs = np.exp(np.linspace(-9, -0.21, 900)), (0.6, 1.0, 1.5)
        for q in pieces:
            o, m = np.argsort(q["x"]), q["m"]
            for r in q["steps"][::3]:
                p, G, gb = (r[2 + i * m:2 + (i + 1) * m][o] for i in range(3))
                drop, y = CubicSpline(q["x"][o], p).antiderivative()(ray), CubicSpline(q["x"][o], (n - 1) * (G / gb - 1))(ray) - 1
                for j in (-1, 0, 1):
                    now = r[0] - math.log(L(r[0] % h)) + j * h + move
                    sig = c.at([now])[0] + up * (-1) ** j * math.sqrt(2) * drop
                    ok = (sig > lo) & (sig < hi)
                    if ok.sum() > 50:
                        at = back(sig[ok])
                        z = np.log(ray[ok]) - r[0] - j * h - move + at
                        for z0 in zs:
                            i = np.where((z[:-1] < z0) & (z[1:] >= z0) & (np.diff(at) > 0))[0][:1]
                            if len(i) and 3 < i[0] < len(z) - 5 and np.all(np.diff(z[i[0] - 3:i[0] + 5]) > 0):
                                e = slice(i[0] - 3, i[0] + 5)
                                fit = np.polyfit(z[e] - z0, np.c_[y[ok][e], at[e]], 5)[-1]
                                S.append((z0, (fit[1] - c.t0) / h, fit[0]))
        S = np.array([v for v in S if 0.15 < v[1] < 0.7])
        off = []
        for z0 in zs:
            v = S[S[:, 0] == z0]
            v = v[:: max(1, len(v) // 60)]
            off.append(np.abs(curves(c.slices(v[:, 1]), z0)[:, 0] - v[:, 2]).max() / np.sqrt(np.mean(v[:, 2] ** 2)))
        worst = max(worst, *off)
        rows += [("solved", D, k, f"largest miss of y - 1 over its rms, z {z0:g}", f"{v:.1e}") for z0, v in zip(zs, off)] + [("solved", D, k, "v from the state", f"{known['v']:.4f}")]
        print(f"D {D:g}, solution {k}: y - 1 off by " + ", ".join(f"{v:.1e}" for v in off) + f" of its rms at z = 0.6, 1, 1.5; v {c.v:.4f} from the center, {known['v']:.4f} from the state", flush=True)
    save("solved", rows)
    return 0 if verdict(worst < 1e-3, f"the center alone gives the solved field within {worst:.1e} (bar 1e-3)") else 1


def save(table, rows):
    old = [r for r in csv.reader(open(OUT)) if r and r[0] not in (table, "table")] if os.path.exists(OUT) else []
    with open(OUT, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([("table", "D", "solution", "name", "value")] + sorted(old + [[str(v) if not isinstance(v, float) else f"{v:g}" for v in r] for r in rows], key=lambda r: ("solved", "place", "gain", "made", "side").index(r[0])))


def course(directory):
    rows = []
    for D, k in STATES:
        if D != 4:
            h, (n, a, b), _ = read_track(os.path.join(directory, f"s{k}_{D:g}.trk"))
            rows += [(k, f"{D:g}", f"{2 * h:.15g}", i, f"{x:.13f}", f"{y:.13f}") for i, x, y in zip(n, a, b)]
    with open(COURSES, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([("solution", "D", "period", "n", "cos_part", "sin_part"), *rows])
    return 0


def push(directory):
    import glob
    import re
    rows = []
    for log in sorted(glob.glob(os.path.join(directory, "*_p*.log"))):
        name, text = os.path.basename(log)[:-4], open(log).read()
        if "SOLVED" not in text:
            continue
        base, P = name.split("_p")
        size = re.findall(r"free part (\S+)", text)[-1]
        for who, c in (("r" + base, None), (name, size)):
            if who not in {r[0] for r in rows}:
                q = read_field(os.path.join(directory, who))
                rows += [(who, P if c else "", c or "", "values", *(f"{q[v]:.12g}" for v in VALUES))]
                rows += [(who, "", "", f"{x:.2f}", *(f"{q[u][i]:.12g}" for u in "fLF"), "") for i, x in enumerate(SHARE)]
    with open(PUSHES, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([("field", "P", "push", "share", "f_or_h", "L_or_A", "F_or_v", "wait"), *rows])
    return 0


def pushes():
    """{(D, solution): (solution's record, [records of the pushed fields])}"""
    R, out = {}, {}
    for r in csv.DictReader(open(PUSHES)):
        c = R.setdefault(r["field"], dict(f=[], L=[], F=[]))
        if r["share"] == "values":
            c.update(zip(VALUES, map(float, (r["f_or_h"], r["L_or_A"], r["F_or_v"], r["wait"]))), P=float(r["P"] or 0), size=float(r["push"] or 0))
        else:
            for u, v in zip("fLF", (r["f_or_h"], r["L_or_A"], r["F_or_v"])):
                c[u].append(float(v))
    for name, c in R.items():
        k, D = name.split("_")[0].lstrip("r")[1:], float(name.split("_")[1])
        c.update(n=D - 2, **{u: np.array(c[u]) for u in "fLF"})
        base, others = out.setdefault((D, int(k)), (c, []))
        if c["P"]:
            others.append(c)
        elif base is not c:
            out[D, int(k)] = c, others
    return dict(sorted(out.items()))


CENTERS, MADE = {}, np.round(np.arange(0.06, 0.821, 0.04), 2)


def record(D, k):
    if (D, k) not in CENTERS:
        CENTERS[D, k] = Center(D, k)
    return course_of(CENTERS[D, k], (D, k))


def gains():
    """rows (D, solution, name, value) of the readings, from the courses"""
    for D, k in STATES:
        c = record(D, k)
        r, x = Reading(c), (0.45, 0.5, 0.55, 0.6)
        q = {name: read(c) for name, read in READINGS.items()}
        yield ("place", D, k, "v", f"{c['v']:.4f}"), ("gain", D, k, "factor of the later reversals fitted within", f"{r.miss:.0e}"), *(("gain", D, k, name, v) for name, v in q.items()), \
            *(("gain", D, k, f"now, cut {e:g}", as_now(c, e)) for e in (0.55, 0.65, 0.75, 0.8)), *(("gain", D, k, f"closed, cut {e:g}", r.closed(cut=e)) for e in x), \
            *(("gain", D, k, f"closed, start {e:g}", r.closed(start=e)) for e in (0.03, 0.08)), ("gain", D, k, "K at the cut", r.K(0.55, 1.0)), ("gain", D, k, "closed without K", r.C(0.05, 0.55, 1.0)), \
            ("gain", D, k, "exact less first-order wave, z 1.5, 0.2 to 0.55", more := exact_less(D, k, c)), ("gain", D, k, "closed, z 1.5, with the exact wave from 0.2 to 0.55", q["closed, z 1.5"] + more), \
            *(("made", D, k, f"{e:.2f}", v) for e, v in zip(MADE, r.made(MADE, 1.0)) if k == 5)


def exact_less(D, k, c, z=1.5):
    """what the exact wave changes in the sum from 0.2 to 0.55 of the rest: both with the factor of each moment, the tails of the two reversals taken away"""
    tail_y = near("rest_wave")[0].tail_y
    x, rn = np.linspace(0.2, 0.55, 120), math.sqrt(c["n"])
    cut = CENTERS[D, k].slices(x)
    r = Reading(c)
    X, T = r.place(x, z)
    a, b, e = (T * r.sq - X) / rn - c["n"] * c["h"] / 2, c["n"] * c["h"] / 2 - (T * r.sq + X) / rn, 1e-4
    t = [tail_y(a - s, c["n"]) + tail_y(b - s, c["n"]) for s in (0, e, -e)]
    full = curve(cut, z) - np.array([t[0], (t[1] - t[2]) / 2 / e])
    first = r.wave(x, z).real
    out = []
    rl, so = near("rest_length", "story_oscillator")
    for y, y1 in (full, first):
        E = np.exp(rn * X / 2)
        run = rl.flux(D, c["h"], X, T, y * E, (y1 / rn + y * rn / 2) * E)
        out.append(np.sum(np.diff(np.r_[0, run]) * so.tools(D)[3](r.F(x))) / rl.target(D, c["h"]))
    return out[0] - out[1]


def show(v):
    return f"{abs(v):.3f} at {np.angle(v) / 2 / math.pi:+.3f}"


def side_rows():
    out = []
    for (D, k), (base, others) in pushes().items():
        for q in others:
            for name, (gain, left, right) in sides(base, q).items():
                out += [("side", D, k, f"{name}, push X^{q['P']:g}: {what}", v) for what, v in (("gain", gain), ("left side", left), ("right side", right))]
    return out


def table():
    rows = []
    for got in gains():
        rows += got
        print("; ".join(f"{r[3]}: {show(r[4]) if isinstance(r[4], complex) else r[4]}" for r in got), flush=True)
    text = lambda R: [(*r[:4], show(r[4]) if isinstance(r[4], complex) else r[4]) for r in R]  # noqa: E731
    S = side_rows()
    save("place", text([r for r in rows if r[0] == "place"]))
    save("gain", text([r for r in rows if r[0] == "gain"]))
    save("made", text([r for r in rows if r[0] == "made"]))
    save("side", text(S))
    for r in text(S):
        print(*r)
    return 0


def stored():
    def value(text):
        size, turn = text.split(" at ")
        return float(size) * np.exp(2j * math.pi * float(turn))
    return {(float(r["D"]), int(r["solution"]), r["name"]): value(r["value"]) if " at " in r["value"] else r["value"] for r in csv.DictReader(open(OUT))}


def planted():
    """C(a, b) = K(a) - K(b) on a core of a constant rate, whose tail is an exact linear wave: the largest miss over C"""
    worst = 0.0
    for D, h, F, v in ((3.7, 8.28, 2.2, 1.57), (4.0, 7.5, 2.05, 1.18), (5.0, 6.9, 1.7, 0.57)):
        c = dict(name="planted", n=D - 2, h=h, f=F * h * (SHARE - 0.5), L=v - math.sqrt(D - 1) * F * h / 2 + h / 2 - h * SHARE, F=np.full(len(SHARE), F))
        r = Reading(c)
        for z in (0.5, 1.2):
            C = r.C(0.35, 0.55, z)
            worst = max(worst, abs(r.K(0.35, z) - r.K(0.55, z) - C) / abs(C))
    return worst


def check():
    old, far = stored(), 0.0
    miss = planted()
    ok = verdict(miss < 1e-3, f"planted tail of a constant rate: the sum is the difference of the two fluxes to the cone within {miss:.1e} (bar 1e-3)")
    for D, k in ((3.7, 5), (4.0, 4), (4.5, 4), (5.0, 5)):
        c = record(D, k)
        for name, read in READINGS.items():
            far = max(far, abs(read(c) - old[D, k, name]))
    S, right = side_rows(), []
    for _, D, k, name, v in S:
        far = max(far, abs(v - old[D, k, name]))
        if "right" in name and not name.startswith("closed, z 1.5"):
            right.append(abs(v))
    ok &= verdict(far < 2e-3, f"the readings and the two sides come back within {far:.1e} (bar 2e-3)")
    ok &= verdict(0.9 < min(right) and max(right) < 1.05, f"the right side is {min(right):.2f} to {max(right):.2f} of its closed form at every D and in every reading (bar 0.9 to 1.05)")
    return 0 if ok else 1


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as G
    R = stored()
    now, closed, right = ([(D, k, abs(v)) for (D, k, n), v in sorted(R.items()) if n == name] for name in ("now", "closed", "closed, push X^50: right side"))
    made = {D: [(float(n), abs(v)) for (d, k, n), v in sorted(R.items()) if d == D and k == 5 and n.replace(".", "").isdigit()] for D in (4.0, 5.0)}
    svg = G.Svg(880)
    top = G.caption(svg, 16, 26, "The miss of the loop at higher dimension was in how its center side was read",
                    "Left: size of the gain for solutions 3 to 7. Orange: as read so far, the sum stops at 70 % of the rest. Blue: with both open ends closed. Green: the other side, the tails of the later "
                    "reversals, measured by a known push and divided by its formula. A perfect loop and a perfect formula lie on the thick line.") + 26
    x0, wide, high, lo, hi = 62, 440, 330, 0.6, 1.3
    X, Y = lambda D: x0 + wide * (D - 3.4) / 1.7, lambda v: top + high * (hi - v) / (hi - lo)
    for v in (0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3):
        svg.line(x0, Y(v), x0 + wide, Y(v), G.INK if v == 1 else G.GRID, 3 if v == 1 else 1)
        svg.text(x0 - 10, Y(v) + 4, f"{v:g}", size=13, anchor="end")
    for D in (3.5, 4, 4.5, 5):
        svg.text(X(D), top + high + 20, f"{D:g}", size=13, anchor="middle")
    svg.text(x0 + wide / 2, top + high + 42, "dimension D", size=13, anchor="middle")
    svg.text(x0 - 40, top - 10, "size", size=13)
    for rows, color, move in ((now, G.SERIES[1], 0), (closed, G.SERIES[0], 0), (right, G.SERIES[2], 9)):
        for D, k, v in rows:
            svg.add(f'<circle cx="{X(D) + move:.1f}" cy="{Y(v):.1f}" r="6" fill="{color}" stroke="{G.SURFACE}" stroke-width="1"><title>D {D:g}, solution {k}: {v:.3f}</title></circle>')
    svg.text(X(3.44), Y(1.22), "orange: read so far", size=14, fill=G.SERIES[1])
    svg.text(X(3.44), Y(1.17), "green: the other side over its formula", size=14, fill=G.SERIES[2])
    svg.text(X(4.12), Y(0.70), "blue: both ends closed", size=14, fill=G.SERIES[0])
    x1, wide = x0 + 440 + 70, 290
    peak = max(v for row in made.values() for _, v in row) * 1.08
    X, Y = lambda e: x1 + wide * e / 0.9, lambda v: top + high * (1 - v / peak)
    for v in range(int(peak) + 1):
        svg.line(x1, Y(v), x1 + wide, Y(v), G.GRID, 1)
        svg.text(x1 - 8, Y(v) + 4, str(v), size=13, anchor="end")
    for e in (0, 0.2, 0.4, 0.6, 0.8):
        svg.text(X(e), top + high + 20, f"{100 * e:.0f} %", size=13, anchor="middle")
    svg.line(X(0.7), top, X(0.7), top + high, G.INK_SOFT, 1.5)
    svg.text(X(0.7) - 6, top + 14, "stopped here", size=13, anchor="end", fill=G.INK_SOFT)
    svg.text(x1 + wide / 2, top + high + 42, "part of the rest that has passed", size=13, anchor="middle")
    svg.text(x1 - 20, top - 10, "what the sum gains per unit of the rest, solution 5", size=13)
    for (D, row), color in zip(made.items(), (G.SERIES[6], G.SERIES[7])):
        svg.add(f'<polyline points="{" ".join(f"{X(e):.1f},{Y(v):.1f}" for e, v in row)}" fill="none" stroke="{color}" stroke-width="3"/>')
    svg.text(X(0.05), Y(0.3), "violet: D 4, nearly done by the end", size=13, fill=G.SERIES[6])
    svg.text(X(0.05), Y(0.3) - 20, "red: D 5, rises again", size=13, fill=G.SERIES[7])
    low = G.footnote(svg, ["center_exact.csv; notes/CENTER_EXACT.md"], None, ["the center's rate is taken from the solved solutions; nothing is fitted to the gain"], top + high + 68)
    out = svg.finish(low)
    if "check" in KW:
        return 0 if verdict(open(SVG, encoding="utf-8").read() == out, "the picture is that of the table") else 1
    open(SVG, "w", encoding="utf-8").write(out)
    return 0


if __name__ == "__main__":
    named, with_dir = {"steady": steady, "check": check, "table": table, "plot": plot}, {"solved": solved, "course": course, "push": push}
    sys.exit(with_dir[ARGS[0]](ARGS[1]) if len(ARGS) == 2 and ARGS[0] in with_dir else named[ARGS[0]]() if len(ARGS) == 1 and ARGS[0] in named else __doc__)
