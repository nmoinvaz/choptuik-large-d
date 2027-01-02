#!/usr/bin/env python3
"""placeholder"""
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
    n = n[: np.max(np.nonzero(np.abs(c[n]) > 1e-11)[0]) + 1]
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
        rate = np.abs(F.sig[1][-1] / F.l[1][-1])
        i = np.argmax(rate)
        g, step = rate[[i - 1, i, (i + 1) % F.N]], F.P / F.N
        q = 0.5 * (g[0] - g[2]) / (g[0] - 2 * g[1] + g[2]) * step
        up = -np.sign(F.sig[1][-1][i] / F.l[1][-1][i])
        self.fixed = F.l[0][-1][i] + q * F.l[1][-1][i] + up * (F.sig[0][-1][i] + q * F.sig[1][-1][i]) + h * self.sq / 2
        self.up, self.cone_rate = up, g[1]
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


# the relation of notes/REST_LENGTH.md section 1, with the factor of the later reversals at the momentary rate

def plane(c, x, z):
    """X, T of the points at the shares x and the depth z, and the distances from the last and to the next reversal line"""
    rn, d = math.sqrt(c.n), c.n * c.h / 2
    X, T = rn * (c.v - c.sq * c.A + c.h / 2 - c.h * x + z), rn * c.at(c.t0 + c.h * x) + d * c.sq / rn
    return X, T, (T * c.sq - X) / rn - d, d - (T * c.sq + X) / rn


def tails(c, x, z):
    """y - 1 of the exact tails of the last and of the next reversal, and its z-derivative at fixed field"""
    tail_y = near("rest_wave")[0].tail_y
    a, b = plane(c, x, z)[2:]
    e = 1e-4                                                        # a z-step e moves both distances by -e
    f = [tail_y(a - q, c.n) + tail_y(b - q, c.n) for q in (0, e, -e)]
    return f[0], (f[1] - f[2]) / 2 / e


def loop(c, x, wave, z, factor=True):
    """the running value of left over right side for a wave (y - 1, dy/dz) on one curve; points too near the light cone are left out, as in gain_of"""
    so, rl = near("story_oscillator", "rest_length")
    y, y1 = wave
    X, T = plane(c, x, z)[:2]
    i, rn = (X < 0) & (X * X > 1.02 * T * T + 1) & np.isfinite(y), math.sqrt(c.n)
    E = np.exp(rn * X[i] / 2)
    run = rl.flux(c.D, c.h, X[i], T[i], y[i] * E, (y1[i] / rn + y[i] * rn / 2) * E)
    f = so.tools(c.D)[3](c.at(c.t0 + c.h * x[i], 1)) if factor else 1
    out = np.full(len(x), np.nan, complex)
    out[i] = np.cumsum(np.diff(np.r_[0, run]) * f) / rl.target(c.D, c.h)
    return out


def drifting(c, x, z):
    """the wave as it was taken: steady tail and the term of first order in the drift"""
    so = near("story_oscillator")[0]
    _, tail, E2, _ = so.tools(c.D)
    F, v = c.at(c.t0 + c.h * x, 1), c.at(c.t0 + c.h * x, 2)
    Q = np.clip(F, 1.2, 7.9)
    return tail.ev(Q, z) - v * E2.ev(Q, z), tail.ev(Q, z, dy=1) - v * E2.ev(Q, z, dy=1)


def readings(c, x, cut, z):
    full, t = curve(cut, z), tails(c, x, z)
    return {"drift": drifting(c, x, z), "raw": full, "full": full - np.array(t)}


# the test function with the factor of the later reversals inside its integral

def passed(D, q):
    """product over i >= 0 of 1/passes(m cosh(q + w0/2 + i w0)), the factor of rest_length_review.core_factor at any complex rapidity q"""
    from scipy.special import loggamma
    w0, m, out = 2 * math.atanh(1 / math.sqrt(D - 1)), math.sqrt(2 - (D - 2) / 4), np.ones(np.shape(q), complex)
    for i in range(40):
        k = m * np.cosh(q + w0 / 2 + i * w0)
        big = np.abs(k) > 1e5
        j = np.where(big, 2e5, k)
        f = np.where(big, 1 + 3.25 / k, np.exp(2 * loggamma(0.5 + j) - loggamma(1 + j) - loggamma(j)) * (j + 1.5) / (j - 1.5))
        out = out * f
        if np.abs(k).min() > 1e7:
            break
    return out


def poles(D):
    """the real poles of the factor that count, where a wave only moves a later reversal"""
    w0, m = 2 * math.atanh(1 / math.sqrt(D - 1)), math.sqrt(2 - (D - 2) / 4)
    q = math.acosh(1.5 / m)
    return [q - w0 / 2, -q - w0 / 2] + ([] if abs(2 * q - w0) < 1e-6 else [q - 1.5 * w0])


def movers(D, h, X, T):
    """what the poles add to the test function when its path crosses the real axis right of them: plane waves, smooth at the light cone"""
    w0, d, m = 2 * math.atanh(1 / math.sqrt(D - 1)), (D - 2) * h / 2, math.sqrt(2 - (D - 2) / 4)
    lam, out, e = complex(d / w0, math.pi / w0), np.zeros((3, len(X)), complex), 0.1 * np.exp(2j * np.pi * (np.arange(24) + 0.5) / 24)
    for c in poles(D):
        q = c + e
        f = np.exp(lam * q - m * (np.outer(T, np.cosh(q)) + np.outer(X, np.sinh(q)))) * passed(D, q) * e / 24
        out += np.array([f.sum(1), (-m * np.sinh(q) * f).sum(1), (-m * np.cosh(q) * f).sum(1)])
    return out


def test_function(D, h, X, T, inside=True, mass=None):
    """(1/2 pi i) int P(q) exp(lam q - m (T cosh q + X sinh q)) dq and its X- and T-derivative, P the factor, from +inf - i pi to +inf + i pi, across the real axis right of the poles of P.
    So it is P^(-lam) times a function without singular points, P = -X - T the distance from the light cone. Without the factor it is e^(lam eta) J_(-lam)(m rho)"""
    w0, d = 2 * math.atanh(1 / math.sqrt(D - 1)), (D - 2) * h / 2
    m = math.sqrt(mass or 2 - (D - 2) / 4)
    lam, start, out = complex(d / w0, math.pi / w0), poles(D)[0] + 0.3, []
    u, w = np.polynomial.legendre.leggauss(40)
    for far, near_ in zip(-X - T, T - X):                            # the distances from the light cone and from the line X = T, which may be crossed
        root = np.sqrt((lam / m) ** 2 - far * near_ + 0j)
        sad, total = [np.log((-lam / m + v) / far) for v in (root, -root)], np.zeros(3, complex)
        right = max([start] + [v.real for v in sad]) - start
        edges = np.r_[0, 0.15, 0.5, 1.0, np.linspace(1.0, right + 7, 2 + math.ceil((right + 6) / 1.0))[1:]]
        r = np.concatenate([(a + b) / 2 + (b - a) / 2 * u for a, b in zip(edges, edges[1:])])
        W = np.concatenate([(b - a) / 2 * w for a, b in zip(edges, edges[1:])])
        top = min(max([2.0] + [abs(v.imag) for v in sad]), 2.8)
        for side in (-1, 1):
            q = start + r + 1j * side * top * np.tanh(r / 0.35)
            dq = (1 + 1j * side * top / 0.35 / np.cosh(r / 0.35) ** 2) * W
            f = np.exp(lam * q + m / 2 * (far * np.exp(q) - near_ * np.exp(-q))) * dq * (passed(D, q) if inside else 1)
            total += side * np.array([f.sum(), (-m * np.sinh(q) * f).sum(), (-m * np.cosh(q) * f).sum()])
        out.append(total / 2j / np.pi)
    return np.array(out).T


def flux(wave, dwave, X, T, phi):
    """running integral of Psi d_n phi - phi d_n Psi along X(T), as in rest_length.flux, for any test function"""
    J, JX, JT = phi
    dT, dX = np.gradient(T), np.gradient(X)
    PT = (np.gradient(wave) - dwave * dX) / dT
    return -np.cumsum((wave * JX - J * dwave) * dT + (wave * JT - J * PT) * dX)


class Closed:
    """C(a, b) + K(b) = K(a) for the wave of a center: C the sum on a curve, K the flux at fixed field from the curve to the light cone. Over the right side of the relation"""

    def __init__(self, c, mass=None):
        rl, = near("rest_length")
        self.c, self.to, self.rn, self.mass = c, rl.target(c.D, c.h), math.sqrt(c.n), mass

    def place(self, x, z):
        c = self.c
        return self.rn * (c.v - c.sq * c.A + c.h / 2 - c.h * np.asarray(x) + z), self.rn * (c.at(c.t0 + c.h * np.asarray(x)) + c.h * c.sq / 2)

    def cone(self, x):
        """ln(r/T) at the plane's light cone"""
        X, T = self.place([x], 0.0)
        return float(-(X + T)[0] / self.rn)

    def psi(self, x, z, e=2e-3):
        """Psi and its X- and T-derivative at points, from the exact wave less the tails of the two reversals"""
        from scipy.interpolate import CubicHermiteSpline
        c, x, z = self.c, np.asarray(x, float), np.asarray(z, float)
        u, at = np.unique(x, return_inverse=True)
        got = []
        for s in (-e, 0, e):
            cut, P = c.slices(u + s), np.empty((2, len(x)))
            for i, q in enumerate(at):
                a, b, g = (v[q] for v in cut)
                j = np.argmax(a > z[i])
                P[:, i] = [CubicHermiteSpline(a[j - 1:j + 1], b[j - 1:j + 1], g[j - 1:j + 1])(z[i], k) for k in (0, 1)] if j else np.nan
            t = np.array([tails(c, np.array([a]), b) for a, b in zip(x + s, z)])[:, :, 0].T
            X, T = self.place(x + s, z)
            P, E = P - t, np.exp(self.rn * X / 2)
            got.append((P[0] * E, (P[1] / self.rn + P[0] * self.rn / 2) * E, X, T))
        a, b, d = got
        return b[0], b[1], (d[0] - a[0] - b[1] * (d[2] - a[2])) / (d[3] - a[3])

    def both(self, X, T):
        phi = test_function(self.c.D, self.c.h, X, T, mass=self.mass)
        return phi, movers(self.c.D, self.c.h, X, T)

    def C(self, a, b, z, psi=None, n=48):
        """the sum from share a to b: with the pure test function, and what its plane waves give"""
        u, w = np.polynomial.legendre.leggauss(n)
        x, w = (a + b) / 2 + (b - a) / 2 * u, (b - a) / 2 * w
        X, T = self.place(x, z)
        P, PX, PT = (psi or self.psi)(x, np.full(n, z))
        dT, dX = self.rn * self.c.h * self.c.at(self.c.t0 + self.c.h * x, 1), -self.rn * self.c.h
        return [-np.sum(((P * f[1] - f[0] * PX) * dT + (P * f[2] - f[0] * PT) * dX) * w) / self.to for f in self.both(X, T)]

    def far_wave(self, x, z, psi=None, order=3):
        """Psi, Psi_X, Psi_T at the share x as functions of the depth: e^(X sqrt n/2) Re[e^(gz) (polynomial in z)], g the tail's exponent at the momentary rate, fitted from z to the cone"""
        c, n = self.c, self.c.n
        F = max(c.at([c.t0 + c.h * x], 1)[0], math.sqrt(8 / (8 - n)) + 0.02)
        g = [q for q in np.roots([F * F - 1, n * F * F, 2 * n * F * F]) if q.imag > 0][0]
        end = self.cone(x)
        u = np.cos(np.pi * (np.arange(36) + 0.5) / 36)
        zs, xs = (z + end) / 2 + (end - z) / 2 * u * 0.98, np.full(36, x)
        P, _, PT = (psi or self.psi)(xs, zs)
        X0 = self.place([x], 0.0)[0][0]
        E, M = np.exp(self.rn * (X0 + self.rn * zs) / 2), np.array([v for k in range(order + 1) for v in ((np.exp(g * zs) * (zs - z) ** k).real, -(np.exp(g * zs) * (zs - z) ** k).imag)]).T
        w = np.exp(-g.real * zs)
        A = [np.linalg.lstsq(M * w[:, None], q / E * w, rcond=None)[0] for q in (P, PT)]
        self.off = [float(np.sqrt(np.mean((M @ a * w - q / E * w) ** 2) / np.mean((q / E * w) ** 2))) for a, q in zip(A, (P, PT))]
        a, b = (v[::2] + 1j * v[1::2] for v in A)

        def wave(t):
            k = np.arange(order + 1)
            T = (t - z)[:, None] ** k
            D = k * np.where(k > 0, (t - z)[:, None] ** np.maximum(k - 1, 0), 0)
            e, E = np.exp(g * t), np.exp(self.rn * (X0 + self.rn * t) / 2)
            y, y1 = (e * (T @ a)).real, (e * (g * (T @ a) + D @ a)).real
            return y * E, (y1 / self.rn + y * self.rn / 2) * E, (e * (T @ b)).real * E
        return wave

    def K(self, x, z, psi=None, part=0.6, deg=15, order=3):
        """the flux at the share x from the curve to the light cone. Its nearest part is a finite part, term by term from a polynomial in the distance to the cone"""
        V, lam = self.rn * (self.cone(x) - z), complex((self.c.D - 2) * self.c.h / 2, math.pi) / (2 * math.atanh(1 / math.sqrt(self.c.D - 1)))
        u, w = np.polynomial.legendre.leggauss(30)
        v1, wave = part * V, self.far_wave(x, z, psi, order)
        v, w = np.r_[v1 * (1 + u) / 2, v1 + (V - v1) * (1 + u) / 2], np.r_[v1 / 2 * w, (V - v1) / 2 * w]
        zs = self.cone(x) - v / self.rn
        X, T = self.place(np.full(60, x), zs)
        P, PX, PT = wave(zs)
        g, m = (-(P * f[2] - f[0] * PT) / self.to for f in self.both(X, T))
        W = (g * (v / v1) ** (lam + 1))[:30]
        c = np.polynomial.legendre.legfit(u, W, deg)
        self.fit = np.abs(np.polynomial.legendre.legval(u, c) - W).max() / np.abs(W).max()
        q = np.polynomial.polynomial.Polynomial(np.polynomial.legendre.leg2poly(c))(np.polynomial.polynomial.Polynomial([-1, 2])).coef
        return [v1 * np.sum(q / (np.arange(len(q)) - lam)) + np.sum((g * w)[30:]), np.sum(m * w)]


def show(v):
    return f"{abs(v):.3f} at {np.angle(v) / 2 / math.pi:+.3f}"


if __name__ == "__main__":
    sys.exit({"steady": steady}[ARGS[0]]())
