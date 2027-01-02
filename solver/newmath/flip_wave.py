#!/usr/bin/env python3
"""What the center of a discretely self-similar collapse sends out while it reverses, and the loop between center and light cone over a whole half period (notes/FLIP_WAVE.md, #1326).

The small field beside the exact reversal (Kol), P = r^(n/2) (1 + sech^2/n)^2/tanh (y - y of the reversal) at the same r and phi, obeys P_TT = P_XX + [2 - n/4 + 2/sinh^2 - 3/(4 cosh^2)] P.
Its flux against the weight phi = v^(-lam) (1 + O(U v)), U = T - X, v = -X - T, along a curve b - a = k through rest and reversal, over the closed form of the tails (rest_length.target), is 1 in
linear theory. The field is that of center_exact.py: the center's course integrated outward without an approximation. Nothing is fitted.

Run from the repository's root as `python3 solver/newmath/flip_wave.py CMD`. A CMD exits 1 when a bar is missed. One process, float64.

  equation [--mutate=power|well]   the wave equation from the linearized field equations, for every n and every wave, as identities of rational functions
  planted  [--mutate=well]         a wave that is not smooth on the light cone, whose flux is known in closed form, along curves that begin inside the reversal. well: 1/4 in the place of -3/4, in
                                   the weight only
  table    [D,k ...]               flip_wave.csv, all rows or those of the named solutions or held fields, as 4,3 or 4,4.938_5.750. Up to a minute each
  check    [--mutate=mass|none|blunt]  solution 3 at D 4 and a held field again within 2e-3, and the bars of the note. mass: mass 2 in the weight. none: no reversals in the weight. blunt: a
                                   center that reverses less sharply. Half a minute
  sway                             how an error of the center's field or of its place moves the sum
  older                            where the points of the older sums lie, and when their rays left the center
  held DIR                         flip_wave_course.csv, the center's field at held fields of D 4, from the states of rest_held.py (raw3 I1326-gainheld-mac)
  d5       DIR NAME... [--mutate=hs]  the rows of D 5 solutions 2 and 3 and held fields into flip_wave.csv, curves 5 and 6, from the states in DIR (raw3 I1326-held5-dh370, round2/allstates). Some minutes each. hs: the light cone's constant h S/2 of the center as h S sqrt(n/2)/2, right at n = 2 only; prints, writes nothing
  plot     [--check]               flip_wave.svg"""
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
import center_exact as ce  # noqa: E402
import rest_length as rl  # noqa: E402
sys.argv = argv


def rise(u):
    return 1 / (1 + np.exp(-(np.clip(np.real(u), -600, 600) + 1j * np.imag(u))))


def well(x):
    x = np.where(np.abs(np.real(x)) > 30, 30, x)
    return 2 / np.sinh(x)**2 + (0.25 if MUT == "well" else -0.75) / np.cosh(x)**2


class Weight:
    """phi = v^(-lam) G(ln U, R), R = U v, U = T - X, v = -X - T: smooth in v, G = 1 at the cone, factor -e^d for each rest, in the potential of all reversals. ln U runs beside the real
    axis, moved by i off, so that a reversal's line is passed at the imaginary distance `beside` at R = top"""

    def __init__(q, n, h, top, beside=0.6, N=None, m2=None, on=1.0, order=60, part=0.6, rtol=1e-13, lam=None, cut=33):
        import mpmath as mp
        from scipy.integrate import solve_ivp
        q.n, q.h, q.d, q.a, q.on, q.top = n, h, n * h / 2, math.atanh(1 / math.sqrt(n + 1)), on, top
        q.w0, q.m2, q.off = 2 * q.a, 2 - n / 4 if m2 is None else m2, math.asin(beside / math.sqrt(q.d**2 + top))
        q.N = N = N or next(v for p in range(5, 12) for v in (2**p, 3 * 2**(p - 1)) if v > 3 * cut / q.off * q.w0 / 2 / math.pi)
        q.lam = complex(q.d, math.pi) / q.w0 if lam is None else lam
        q.x0 = math.log(2 * q.d) - q.a
        q.x, j = q.x0 + q.w0 * np.arange(N) / N, np.fft.fftfreq(N, 1 / N)
        q.z, q.ik = q.x + 1j * q.off, 2j * np.pi * j / q.w0
        keep = np.abs(q.ik) * q.off < cut                                       # beyond this the modes are rounding
        r = 4 * q.d * min(q.d * math.sin(q.off), 0.75)                          # inside the nearest pole of the potentials in R
        q.R0, K = part * r, 384
        M = np.array([q.mass(q.z, w) for w in 0.8 * r * np.exp(2j * np.pi * np.arange(K) / K)])
        M = (np.fft.fft(M, axis=0) / K)[:order] / (0.8 * r)**np.arange(order)[:, None]
        C, c = [np.where(np.arange(N) == 0, 1 + 0j, 0)], [np.ones(N, complex)]
        for p in range(1, order + 1):
            C.append(-0.25 * keep * np.fft.fft(sum(M[p - 1 - i] * c[i] for i in range(p))) / N / (q.ik + p) / (p - q.lam))
            c.append(np.fft.ifft(C[-1] * N))
        q.C, P = np.array(C), q.R0**np.arange(order + 1)
        q.last = np.abs(q.C[-1]).max() * P[-1]
        start, size = np.concatenate([P @ q.C, (P * (np.arange(order + 1) - q.lam)) @ q.C]), np.real(q.lam) / 2

        def f(y, u):                                                            # G and H = R G_R - lam G, over R^size
            R, G, H = math.exp(y), u[:N], u[N:]
            return np.concatenate([H + (q.lam - size) * G, -(q.ik + size) * H - R / 4 * keep * np.fft.fft(q.mass(q.z, R) * np.fft.ifft(G))])
        q.size, q.unit = size, np.abs(start).max() * q.R0**-size
        o = solve_ivp(f, (math.log(q.R0), math.log(top)), start * q.R0**-size / q.unit, method="DOP853", rtol=rtol, atol=rtol * 0.01, dense_output=True)
        q.sol, q.evals = o.sol, o.nfev
        q.norm = complex(mp.mpf(math.sqrt(q.m2) / 2)**(-mp.mpc(q.lam)) / mp.gamma(1 - mp.mpc(q.lam)))

    def mass(q, z, R):
        """m^2 and the potentials at ln U = z. A reversal acts from just behind the one before it on"""
        if not q.on:
            return q.m2 + 0 * z

        def to(j):
            e = np.exp(z - (2 * j - 1) * q.a)
            return q.d - (e - R / e) / 2
        return q.m2 + q.on * sum(well(to(j)) * rise((z - q.x0 - (j - 1) * q.w0 - 0.3 * q.w0) / 0.06) for j in range(-2, 4))

    def modes(q, R):
        """Fourier coefficients of G and H on the shifted line at a real R"""
        if R < q.R0:
            P = R**np.arange(len(q.C))
            return P @ q.C, (P * (np.arange(len(q.C)) - q.lam)) @ q.C
        u = q.sol(math.log(R)) * q.unit * R**q.size
        return u[:q.N], u[q.N:]

    def at(q, U, v, nodes=10, across=20, wide=1.6):
        """phi, U d phi/dU, v d phi/dv at complex points: polynomials in ln R through real R and in ln U through the shifted line, over no more than `wide` in chi
        and less where a reversal's line is near"""
        U, v = np.asarray(U, complex), np.asarray(v, complex)
        lU, lR = np.log(U), np.log(U * v)
        out = np.zeros((3, U.size), complex)
        cheb = lambda m: np.cos(np.pi * (np.arange(m) + 0.5) / m)               # noqa: E731
        for i in range(U.size):
            y = lR[i].real + max(0.02, 1.5 * abs(lR[i].imag)) * cheb(nodes)
            unit = math.sqrt(q.d**2 + abs(U[i] * v[i]))                          # of chi against ln U
            far = abs((lU[i].real - math.log(q.d + unit) + q.a + q.w0 / 2) % q.w0 - q.w0 / 2) * unit
            j = np.unique(np.rint((lU[i].real - q.x0 + min(wide, 0.4 + 0.5 * far) / unit * cheb(across)) / q.w0 * q.N).astype(int))
            x = q.x0 + j * q.w0 / q.N + 1j * q.off
            for c, t in zip(bary(y, lR[i]), y):
                G, H = (np.fft.ifft(f) * q.N for f in q.modes(math.exp(t)))
                row = bary(x, lU[i])
                g, h, slope = row @ G[j % q.N], row @ H[j % q.N], row @ (np.fft.ifft(q.ik * np.fft.fft(G)))[j % q.N]
                out[:, i] += c * np.array([g, slope + h + q.lam * g, h])
        return out * q.norm * np.exp(-q.lam * np.log(v))


def crossing(o, p, pU, pv, PU, Pv, P=None):
    """P d phi - phi dP across a curve, per unit of s"""
    return (o["P"] if P is None else P) * (pU * o["Us"] - pv * o["vs"]) - p * (PU * o["Us"] - Pv * o["vs"])


def bary(nodes, x):
    """weights of the polynomial through the nodes at x"""
    w = np.array([1 / np.prod((a - np.delete(nodes, i)) / abs(nodes[0] - nodes[-1]) * 2) for i, a in enumerate(nodes)]) / (x - nodes)
    return w / w.sum()


class Curve:
    """the exact field of a center along b - a = k, as an analytic function of s = (a + b)/2, and the small field beside the reversal at the end of the rest"""

    def __init__(q, c, k, floor=1e-11):
        F, q.c, q.h, q.d = c.field, c, c.h, c.n * c.h / 2
        q.j = j = int(np.argmin(np.abs(F.k - k)))
        q.k, q.m = F.k[j], np.arange(F.N // 2)
        rows = []
        for f in (c.up * F.sig[0][j], c.up * F.sig[2][j], F.l[0][j] + F.s, F.l[2][j], F.y[0][j], F.y[2][j]):
            a = np.fft.rfft(f)[:-1] * np.where(q.m > 0, 2, 1) / F.N
            rows.append(np.where(np.abs(a) > floor * np.abs(a).max(), a, 0))
        last = max(np.flatnonzero(r)[-1] for r in rows) + 1
        q.w, q.f = math.pi / q.h * q.m[:last], np.array(rows)[:, :last]
        q.pole = -math.log(floor) / q.w[-1]                                     # how far from the real axis the field's own singular points are, where a ray to or from the center's reversal passes

    def far(q, x):
        """the distance from the nearest singular point of the field"""
        off = np.abs((x - q.c.t0 + np.outer((q.k / 2, -q.k / 2), np.ones_like(x)) + q.h / 2) % q.h - q.h / 2).min(0)
        return np.sqrt(off**2 + q.pole**2)

    def read(q, s, nodes=22):
        """sqrt2 phi, ln r and y at complex s, by a polynomial through the real axis: the values, their s- and their k-derivatives"""
        s = np.atleast_1d(s).astype(complex)
        x = s.real[:, None] + 0.8 * q.far(s.real)[:, None] * np.cos(np.pi * (np.arange(nodes) + 0.5) / nodes)
        row = np.array([bary(a, b) for a, b in zip(x, s)])
        E = np.exp(1j * x[:, :, None] * q.w)
        up, down = (np.einsum("ij,ijm->im", v, E) for v in (row, np.conj(row)))
        sig, sigk, l, lk, y, yk = (up @ q.f.T + np.conj(down @ q.f.T)).T / 2
        sigs, _, ls, _, ys, _ = (up @ (1j * q.w * q.f).T + np.conj(down @ (1j * q.w * q.f).T)).T / 2
        return np.array([sig, l - s, y]), np.array([sigs, ls - 1, ys]), np.array([sigk, lk, yk])

    def small(q, s, before=None, other=None):
        """U, v and the small field along a path s that lies above the real axis, or on it before or after the reversal, each with its s- and k-derivative. other: with the y less that of the exact
        reversal from another center, at the same time from the center's reversal"""
        n, sq, e = q.c.n, q.c.sq, math.exp(math.atanh(1 / q.c.sq))
        (sig, l, y), *slopes = q.read(s)
        l = l - q.c.fixed
        chi = np.arccosh(np.exp(-sq * sig - l - q.h / 2) / 2 + 0j)               # ln(2 cosh chi) and theta are linear in sqrt2 phi and ln r
        chi = np.where(np.imag(chi) < 0 if before is None else before, -chi, chi)   # beside the real axis chi lies above it
        th, t, u, size = sq * l + sig + q.h * sq / 2, np.tanh(chi), 1 / np.cosh(chi)**2, np.exp(n / 2 * l)
        D, f = y - n * n / (sq * sq - t * t) + n - 1, (1 + u / n)**2 / t
        theirs = other.small(s - q.c.t0 - q.h + other.c.t0 + other.h, before) if other else None
        out = dict(U=e * (q.d + chi - th), v=-(th + q.d + chi) / e, P=-size * f * (theirs["dy"] if other else D), chi=chi, dy=D)
        for name, (sig1, l1, y1) in zip("sk", slopes):
            chi1, th1 = -(sq * sig1 + l1) / t, sq * l1 + sig1
            D1, f1 = y1 - 2 * n * n * t * u / (sq * sq - t * t)**2 * chi1, (-4 * u * (1 + u / n) / n - (1 + u / n)**2 * u / t**2) * chi1
            out["dy" + name] = D1
            A, A1 = (theirs["dy"], theirs["dy" + name]) if other else (D, D1)
            out.update({"U" + name: e * (chi1 - th1), "v" + name: -(th1 + chi1) / e, "P" + name: -size * (n / 2 * l1 * f * A + f1 * A + f * A1)})
        return out

    def middle(q):
        """the share of the rest at which this curve is as far from the last reversal's line as from the next one's"""
        from scipy.optimize import brentq

        def more(x):
            sig, l, _ = q.read(q.c.t0 + q.h * np.array([x, x + 1]))[0]
            lev = (-q.c.sq * sig - l).real
            return lev[0] - lev[1]
        if more(0.1) * more(0.95) < 0:
            return brentq(more, 0.1, 0.95)
        x = np.linspace(0.1, 1.5, 57)
        i = next(i for i, (a, b) in enumerate(zip(x, x[1:])) if more(a) > 0 >= more(b))
        return brentq(more, x[i], x[i + 1])

    def path(q, start, count=600, pass_at=0.6):
        """s and ds over half a period from the share `start` of the rest, on a path above the real axis. It passes the reversal's line at the imaginary distance pass_at in chi, or as far as
        the field's own singular points allow"""
        x, h = q.c.t0 + (start + np.arange(count) / count) * q.h, q.h
        lev = lambda x: np.real(-q.c.sq * q.read(x)[0][0] - q.read(x)[0][1])       # noqa: E731
        line = x[np.argmin(lev(x))]
        rate = np.sqrt(np.maximum(0, 2 * (lev(line + 0.25 * np.arange(-1, 2)) - lev(line)))) @ (2, 0, 2)
        low, free = 0.4 * q.pole, 0.4 * q.far(x)
        y = low + (pass_at / rate - low) * np.exp(-(((x - line + h / 2) % h - h / 2) * rate / 2.2)**4)
        y = (y**-4 + free**-4)**-0.25
        w = 2j * np.pi * np.fft.fftfreq(count, q.h / count)
        return x + 1j * y, (1 + 1j * np.fft.ifft(w * np.fft.fft(y)).real) * q.h / count

    def flux(q, W, s, before=None, other=None):
        """what the sum gains per unit of s: the flux on the plane of r and phi"""
        o = q.small(s, before, other)
        p, pU, pv = W.at(o["U"], o["v"])
        PU, Pv = o["Ps"] * o["vk"] - o["Pk"] * o["vs"], o["Pk"] * o["Us"] - o["Ps"] * o["Uk"]       # times U_s v_k - U_k v_s
        o["rays"] = 2 * (p * o["Pk"] - o["P"] * (pU / o["U"] * o["Uk"] + pv / o["v"] * o["vk"]))         # the same with the derivatives along the light rays, equal in first order
        return crossing(o, p, pU / o["U"], pv / o["v"], *(z / (o["Us"] * o["vk"] - o["Uk"] * o["vs"]) for z in (PU, Pv))), o

    def running(q, W, count=600):
        """the sum over one half period from the middle of the rest, and as a function of the share of the rest at which the ray left the center, read on the real axis"""
        from scipy.interpolate import CubicSpline
        s, ds = q.path(q.middle(), count)
        J, o = q.flux(W, s)
        o["rays"] = np.sum(o["rays"] * ds)
        u, X = np.arange(count + 1), np.append(s.real, s[0].real + q.h)
        y, C = CubicSpline(X, np.append(s.imag, s[0].imag), bc_type="periodic"), CubicSpline(u, np.append(J * ds, J[0] * ds[0])).antiderivative()
        g, w = np.polynomial.legendre.leggauss(6)

        def at(share):
            """from the curve's own beginning"""
            x = q.c.t0 + share * q.h + q.k / 2
            turn = math.floor((x - X[0]) / q.h)
            x -= turn * q.h
            leg = x + 0.5j * y(x) * (1 - g)
            chi = q.small(np.array([x + 1j * y(x)]))["chi"][0].real
            return C((x - X[0]) / q.h * count) + turn * C(count) - 0.5j * y(x) * np.sum(w * q.flux(W, leg, chi < 0)[0]), chi
        return C(count), at, o, J, s


def equation():
    """a = ln r^n = ln cosh chi + s theta, g = theta + s ln cosh chi and v = ln(conformal factor/r), each with a small part e^(q theta), in rational functions of s, q and tanh chi"""
    from sympy import QQ
    from sympy.polys.fields import field
    K, s, q, T = field("s,q,T", QQ)
    n, half, names = s**2 - 1, K(1) / 2, ("A", "A1", "G", "G1", "A2", "G2", "V1", "V")

    def row(**c):
        return [c.get(u, K(0)) for u in names]
    R = [row(G2=K(1), G1=T, A1=s * T, G=-q**2 - s * q, A=-q), row(A2=K(1), A1=2 * T, A=-q**2 - 2 * s * q, V=2 * n)]      # the field and the radius
    for p in (1, -1):                                                                                                        # along the two light rays
        a, g = (T + p * s) * half, (s * T + p) * half
        R.append(row(A2=n / 4, A1=n * p * q * half - a, A=n * q**2 / 4 - a * p * q, G1=g, G=g * p * q, V1=-n * a, V=-n * a * p * q))
    M = [r[4:] + [-x for x in r[:4]] for r in R]
    for i in range(4):
        j = next(j for j in range(i, 4) if M[j][i] != 0)
        M[i], M[j] = M[j], M[i]
        M[i] = [x / M[i][i] for x in M[i]]
        M = [[x - r[i] * y for x, y in zip(r, M[i])] if j != i else r for j, r in enumerate(M)]
    A2, G2, V1, V = (m[4:] for m in M)
    one = lambda i: [K(int(i == j)) for j in range(4)]                            # noqa: E731
    add = lambda *t: [sum((c * w[i] for c, w in t), K(0)) for i in range(4)]      # noqa: E731
    slope = lambda w: [(1 - T**2) * w[i].diff(T) + sum((w[j] * (one(1), A2, one(3), G2)[j][i] for j in range(4)), K(0)) for i in range(4)]  # noqa: E731
    ok = ce.verdict(slope(V) == V1, "the four equations agree with each other")
    E = s**2 - T**2
    move = (n**2 / E).diff(T) * (1 - T**2) / (n * T)                              # y at given r and phi
    dy = add((2 * n**2 / E, V), (-2 * s * q * n**2 / E**2 + move, one(0)), (2 * T * n**2 / E**2, one(1)), (-move * s, one(2)))
    W = add(((1 + (1 - T**2) / n)**(3 if MUT == "power" else 2) / T, dy))         # times cosh^(1/2)
    D = lambda w: add((K(1), slope(w)), (T * half, w))                            # noqa: E731
    pot = 2 * (1 - T**2) / T**2 - (1 - T**2) * (1 if MUT == "well" else K(3) / 4)
    left = add((K(1), D(D(W))), (-(q + s / 2)**2 - (2 - n / 4 + pot), W))
    return 0 if ce.verdict(left == [0] * 4, "the small field beside a reversal obeys the wave equation with 2/sinh^2 - 3/(4 cosh^2), exactly, for every n and every wave") and ok else 1


def planted():
    """v^lam (1 + ...), the part that is not smooth on the light cone, as the small field on the real curves of solution 3 at D 4. Its flux over a half period is -2 lam w0 times both factors.
    And from inside the reversal to the middle of the next rest the flux along the curve is that along two light rays"""
    from scipy.interpolate import CubicSpline
    global MUT
    c, mut = ce.Center(4.0, 3), MUT
    q = [Curve(c, k) for k in (2.0, 3.0, 4.0)]
    top = 1.1 * reach(q)
    W = Weight(c.n, c.h, top)
    MUT = None
    wave, worst = Weight(c.n, c.h, top, lam=-W.lam), 0.0
    MUT = mut
    known = -2 * W.lam * W.w0 * W.norm * wave.norm

    def both(U, v):
        p, pU, pv = W.at(U, v)
        w, wU, wv = wave.at(U, v)
        return w, p, pU / U, pv / v, wU / U, wv / v
    g, wt = np.polynomial.legendre.leggauss(40)
    for x in q:
        s, ds = x.path(x.middle())
        o = x.small(s)
        w, *rest = both(o["U"], o["v"])
        J = crossing(o, *rest, w)
        whole = np.sum(J * ds) / known
        i = int(np.argmax(o["chi"].real > 0.4))
        part = CubicSpline(np.arange(len(s)), J * ds).integrate(i, len(s) - 1) / known
        lU, lv = np.log(o["U"][[i, -1]]), np.log(o["v"][[i, -1]])
        U, v = np.exp(lU[0] + (lU[1] - lU[0]) * (1 + g) / 2), np.exp(lv[0] + (lv[1] - lv[0]) * (1 + g) / 2)
        one, two = both(U, 0 * U + o["v"][-1]), both(0 * v + o["U"][i], v)
        round_ = np.sum(wt / 2 * (one[0] * one[2] - one[1] * one[4]) * U) * (lU[1] - lU[0]) - np.sum(wt / 2 * (two[0] * two[3] - two[1] * two[5]) * v) * (lv[1] - lv[0])
        worst = max(worst, abs(whole - 1), abs(round_ / known - part))
        print(f"curve b - a = {x.k:g}: {ce.show(whole, 5)} of the known flux. From chi = {o['chi'][i].real:.1f} on {ce.show(part, 4)}, along the rays {ce.show(round_ / known, 4)}")
    return 0 if ce.verdict(worst < 2e-3, f"the planted wave comes back within {worst:.1e} (bar 2e-3)") else 1


def reach(curves):
    """the largest U v on them"""
    out = 0.0
    for q in curves:
        o = q.small(q.path(q.middle(), 200)[0])
        out = max(out, np.abs(o["U"] * o["v"]).max())
    return out


OUT, SVG = (os.path.join(HERE, f) for f in ("flip_wave.csv", "flip_wave.svg"))
HEAD = "D", "solution", "curve", "ln_r_over_T", "name", "size", "turns", "error"
HELD, HELD_COURSE = ("4.938_5.750", "5.352_5.433", "4.505_4.811", "6.721_6.924"), os.path.join(HERE, "flip_wave_course.csv")
CENTERS, CASES, CURVES, NEAR = {}, ce.STATES, (1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0), 0.4


def blunt(D, k, n0=40):
    """the center with its high harmonics turned down"""
    h, (m, a, b) = ce.harmonics(D, k)
    f = np.exp(-(m / n0)**2)
    return h, (m, a * f, b * f)


def center(D, k):
    """k: a solution, or the name of a held field at D 4"""
    if (D, k) not in CENTERS:
        CENTERS[D, k] = ce.Center(D, k, course=held_course(k) if isinstance(k, str) else blunt(D, k) if MUT == "blunt" else None)
    return CENTERS[D, k]


def held_course(field):
    R = [r for r in csv.DictReader(open(HELD_COURSE)) if r["field"] == field]
    return float(R[0]["h"]), np.array([(int(r["n"]), float(r["cos_part"]), float(r["sin_part"])) for r in R]).T


def held(directory):
    """flip_wave_course.csv: the center's field over a whole period at four held fields and, as a control, at solution 3, from the states of rest_held.py"""
    import glob
    import pickle
    from scipy.interpolate import make_interp_spline
    from scipy.optimize import brentq
    hd, rh = ce.near("rest_gain_held", "rest_held")
    rows = []
    for path in sorted(glob.glob(os.path.join(directory, "*.pkl"))):
        d = pickle.load(open(path, "rb"))
        field = hd.name(float(d["h"]), float(d["A"]))
        if field not in (*HELD, "solution 3") or field in {r[0] for r in rows}:
            continue
        rh.Held.P = tuple(map(float, d["P"]))
        q, sub = rh.load(path), 24
        h, S = q.h, []
        for j, f in enumerate(q.f):
            for i in range(sub):
                H = f.evolve(q.H[j], h / q.S * i / sub, 1e-11)[0] if i else q.H[j]
                S.append(((j + i / sub) * h / q.S, H[0], f.g.terms(H)[2][-1]))
        s, p, g = np.array(S).T
        N = 8192
        x, w = np.arange(2 * N) * h / N, np.fft.fftfreq(2 * N, 1 / (2 * N)) * math.pi / h
        wide = lambda v, sign: make_interp_spline(np.concatenate([s + j * h for j in range(-1, 4)]), np.concatenate([sign ** abs(j) * v for j in range(-1, 4)]), k=7)  # noqa: B023, E731
        tau = x - np.log(np.fft.ifft(np.fft.fft(wide(2 / g, 1)(x)) / (1 - 1j * w)).real)                                              # -ln(time left)
        phi = make_interp_spline(np.concatenate([tau + 2 * j * h for j in (-1, 0, 1)]), np.tile(wide(p, -1)(x), 3), k=7)
        t = np.linspace(tau[0], tau[0] + 2 * h, 4001)
        i = next(i for i in range(4000) if phi(t[i]) < 0 <= phi(t[i + 1]))
        zero = brentq(phi, t[i], t[i + 1])
        c = np.fft.rfft(phi((zero + x - tau[0]) % (2 * h) + tau[0])) / N
        n = np.arange(1, 1200, 2)
        size = np.abs(c[n])
        n = n[:np.argmax(size < max(1e-11, 20 * np.median(size[-60:])))]
        print(f"{field}: {len(n)} harmonics, the last {abs(c[n[-1]]):.0e}", flush=True)
        rows += [(field, f"{h:.12g}", k, f"{c[k].real:.13f}", f"{-c[k].imag:.13f}") for k in n]
    with open(HELD_COURSE, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([("field", "h", "n", "cos_part", "sin_part"), *rows])
    return 0


def swapped(q, W, other):
    """the part of the reversal with the small field of another center, and how far that field is from the curve's own, rms over rms"""
    g, w = np.polynomial.legendre.leggauss(80)
    s = q.c.t0 + q.h + q.k / 2 + NEAR * g
    mine, theirs = q.small(s, False)["dy"], other.small(s - q.c.t0 - q.h + other.c.t0 + other.h, False)["dy"]
    return NEAR * np.sum(w * q.flux(W, s, False, other)[0]), math.sqrt(np.sum(w * np.abs(theirs - mine)**2) / np.sum(w * np.abs(mine)**2))


def solve(D, k, curves=CURVES, parts=True, second=True):
    """rows of the table. whole: the loop over one half period, on the plane of r and phi; error: what another weight, closer to the real axis, changes. reversal: the rays that leave the center
    within NEAR of its reversal, in -ln(time left). rest: the others"""
    c = center(D, k)
    unit = rl.target(D, c.h)
    yield D, k, "", "", "v", f"{c.v:.5f}", "", ""
    for group in ([v for v in curves if v <= 3], [v for v in curves if v > 3]):   # the weight loses digits toward the center
        q = [Curve(c, v) for v in group]
        make = lambda **kw: Weight(c.n, c.h, 1.06 * reach(q), m2=2.0 if MUT == "mass" else None, on=0.0 if MUT == "none" else 1.0, **kw)  # noqa: B023, E731
        W, other = make() if q else None, make(beside=0.5) if q and second else None
        for v in q:
            whole, at, o, J, s = v.running(W)
            depth, i = float(np.mean((v.read(s.real)[0][1] + s.real).real)), np.abs(o["chi"].real) < 2
            put = lambda name, z, e="": (D, k, f"{v.k:g}", f"{depth:.3f}", name, f"{abs(z):.5f}", f"{np.angle(z) / 2 / math.pi:+.5f}", e)  # noqa: B023, E731
            error = f"{abs(v.running(other)[0] - whole) / abs(unit):.4f}" if second else ""
            yield put("whole", whole / unit, error)
            yield put("whole, along the rays", o["rays"] / unit, error)
            yield put("largest per half period", float(np.abs(J).max() * c.h / abs(unit)))
            yield put("small field at the reversal, rms", float(np.sqrt(np.mean(np.abs(o["dy"][i])**2))))
            if parts and v.k <= 3:
                part = at(1 + NEAR / c.h)[0] - at(1 - NEAR / c.h)[0]
                yield put("reversal", part / unit)
                yield put("rest", (whole - part) / unit)
                if v.k == 2:
                    yield put("from 0.8 to 1.05 of the rest", (at(1.05)[0] - at(0.8)[0]) / unit)
                if D == 4 and k in (3, 4, 5):
                    there, off = swapped(v, W, Curve(center(4.0, 6), v.k))
                    yield put("reversal, with the small field of solution 6", there / unit)
                    yield put("small field of solution 6 less the own, rms over rms", off)


def rows(path=OUT):
    return list(csv.DictReader(open(path)))


def key(r):
    return float(r["D"]), r["solution"], float(r["curve"] or 0)


def save(old):
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, HEAD, lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(old, key=key))


def table():
    named = [(float(a), b) for a, b in (v.split(",") for v in ARGS[1:])] or [(D, str(k)) for D, k in CASES] + [(4.0, k) for k in HELD]
    old = [r for r in rows() if key(r)[:2] not in named] if os.path.exists(OUT) else []
    for D, k in named:
        for r in solve(D, int(k) if k.isdigit() else k):
            old.append(dict(zip(HEAD, map(str, r))))
            if r[4] != "v":
                print(f"D {D:g}, {k}, curve {r[2]}, ln(r/T) {r[3]}: {r[4]} {r[5]} at {r[6]} {r[7]}", flush=True)
        save(old)
    return 0


def d5():
    """flip_wave.csv rows of solutions 2 and 3 and held fields at D 5, curves 5 and 6, from the states of rest_held.py in DIR (raw3 I1326-held5-dh370): d5 DIR NAME..., NAME as rest_gain_held.py names a field"""
    import fcntl
    import glob
    import pickle
    keep, sys.argv = sys.argv, sys.argv[:1] + ["--D=5"]
    import rest_gain_held as hd
    sys.argv = keep
    rh, paths = hd.rh, {}
    for path in sorted(glob.glob(os.path.join(ARGS[1], "*.pkl"))):
        d = pickle.load(open(path, "rb"))
        if isinstance(d, dict) and "P" in d and d.get("n") == 3:
            paths.setdefault(hd.name(float(d["h"]), float(d["A"])), path)
    for name in ARGS[2:]:
        rh.Held.P = tuple(map(float, pickle.load(open(paths[name], "rb"))["P"]))
        q = rh.load(paths[name])
        q.solve()
        c = CENTERS[5.0, name] = ce.Center(5.0, name, course=hd.harmonics(q))
        c.fixed += c.h * c.sq * (math.sqrt(c.n / 2) - 1) / 2 if MUT == "hs" else 0.0
        new = []
        for r in solve(5.0, name, (5.0, 6.0), parts=False):
            new.append(dict(zip(HEAD, map(str, r))))
            if r[4] != "v":
                print(f"D 5, {name}, curve {r[2]}, ln(r/T) {r[3]}: {r[4]} {r[5]} at {r[6]} {r[7]}", flush=True)
        if not MUT:
            with open(OUT) as lock:
                fcntl.flock(lock, fcntl.LOCK_EX)
                save([r for r in rows() if key(r)[:2] != (5.0, name)] + new)
    return 0


def value(r):
    return float(r["size"]) * np.exp(2j * math.pi * float(r["turns"] or 0))


def measured(field):
    """1 - c/c_t of a held field, from its push (rest_gain_held.csv)"""
    hd, = ce.near("rest_gain_held")
    return hd.value(next(r for r in hd.rows() if r["field"] == field), "measured")


def check():
    """solution 3 at D 4 and one held field again"""
    old, far, off = {(key(r), r["name"]): r for r in rows()}, 0.0, []
    for k, curves in ((3, (2.0, 4.0, 5.0, 6.0)), (HELD[0], (5.0, 6.0))):
        for r in solve(4.0, k, curves, parts=False, second=False):
            r = dict(zip(HEAD, map(str, r)))
            if r["name"].startswith("whole"):
                far = max(far, abs(value(r) - value(old[key(r), r["name"]])))
                if r["name"] == "whole" and float(r["curve"]) >= 4:
                    print(f"{k}, curve {r['curve']}: {ce.show(value(r))}")
                    off.append((k, value(r)))
    ok = ce.verdict(far < 2e-3, f"the sums of flip_wave.csv come back within {far:.1e} (bar 2e-3)")
    miss = max(abs(v - 1) for k, v in off if k == 3)
    ok &= ce.verdict(miss < 0.06, f"solution 3: the whole loop is 1 within {miss:.3f} (bar 0.06)")
    m = measured(HELD[0])
    here, one = max(abs(v - m) for k, v in off if k != 3), min(abs(v - 1) for k, v in off if k != 3)
    ok &= ce.verdict(here < 0.12 < one / 3, f"the field {HELD[0]}, no solution: within {here:.3f} of the measured {ce.show(m)} (bar 0.12), and {one:.2f} away from 1")
    return 0 if ok else 1


def sway():
    """the sums at D 4 with an error put into the center's field, and with the center moved against the light cone"""
    rng = np.random.default_rng(1)
    for k in (3, 4, 6):
        c = center(4.0, k)
        unit, curves = rl.target(4.0, c.h), (2.0, 4.0, 5.0, 6.0)
        W = Weight(c.n, c.h, 1.1 * reach([Curve(c, v) for v in curves]))
        base = [Curve(c, v).running(W)[0] for v in curves]
        h, (m, a, b) = ce.harmonics(4, k)
        i, out = m < 42, []
        z = rng.normal(size=(2, i.sum()))
        z *= 1e-6 / math.sqrt(np.sum(z**2) / 2)                                  # rms of the change of the field
        a, b = a.copy(), b.copy()
        a[i] += z[0]
        b[i] += z[1]
        other = ce.Center(4.0, k, course=(h, (m, a, b)))
        out.append(("field of the center off by 1e-6", [Curve(other, v).running(W)[0] for v in curves]))
        c.fixed -= 1e-3
        out.append(("v larger by 0.001", [Curve(c, v).running(W)[0] for v in curves]))
        c.fixed += 1e-3
        for name, got in out:
            print(f"solution {k}, {name}: the whole loop moves by " + ", ".join(f"{abs(x - y) / abs(unit):.1e}" for x, y in zip(got, base)) + " on the curves 2, 4, 5 and 6", flush=True)
    return 0


def older():
    """the points of the older sums, the same field as at the center at the share x of the rest and ln(r/T) = 1: when the ray through them left the center, and how far they are from the line of
    the last reversal, s (f + A) + h x - v - ln(r/T). Below ln 2 there is no such point"""
    for D, k in ((3.5, 4), (4.0, 3), (4.0, 4), (4.0, 6), (4.5, 4), (5.0, 4)):
        c, out = center(D, k), []
        grid = [Curve(c, v) for v in np.arange(1.0, 6.01, 0.25)]
        for x in (0.05, 0.55, 0.7, 0.8):
            f, t, got = c.at([c.t0 + x * c.h])[0], c.t0 + x * c.h, []
            s = np.linspace(t - 2.5, t + 2.5, 501)
            for q in grid:
                sig, l, _ = q.read(s)[0].real
                i = [j for j in range(500) if sig[j] <= f < sig[j + 1]]
                if i:
                    i = min(i, key=lambda j: abs(s[j] - t))  # noqa: B023
                    w = (f - sig[i]) / (sig[i + 1] - sig[i])
                    got.append((l[i] + w * (l[i + 1] - l[i]) + t, (s[i] + w * 0.01 - q.k / 2 - c.t0) / c.h))
            got = np.array(got).T
            far = c.sq * (f + c.A) + c.h * x - c.v - 1
            out.append(f"{x}: {'ray left at %+.2f' % np.interp(1.0, *got) if far > math.log(2) else 'no such point'}, {far:.2f} from the line")
        print(f"D {D:g}, solution {k}; share " + "; ".join(out), flush=True)
    return 0


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as G
    from solution_colors import ramp
    V = {(*key(r), r["name"]): value(r) for r in rows()}
    svg = G.Svg(980)
    top = G.caption(svg, 16, 26, "Counted through rest and reversal, the loop between center and light cone closes at the solutions, not beside them", "D = 4. Every sum is an arrow in the plane of complex numbers: its length is the size, its direction the phase.") + 20
    colors, high, y0 = ramp([3, 4, 5, 6]), 400, top + 62
    # left: the two parts
    x0, wide = 50, 400
    lo, hi, low, up = -0.05, 1.15, -0.35, 0.85
    X, Y = lambda v: x0 + wide * (v.real - lo) / (hi - lo), lambda v: y0 + high * (up - v.imag) / (up - low)
    svg.text(x0, top + 8, "What the center sends, solutions 3 to 6", size=14, weight="bold", fill=G.INK)
    svg.text(x0, top + 28, "pale: during the rest. Strong: within 0.4 of its reversal", size=13)
    svg.text(x0, top + 46, "(in the logarithm of the time left). Farther out the sum is 1.", size=13)
    for v in (0, 0.5, 1):
        svg.line(X(v), y0, X(v), y0 + high, G.GRID, 1)
        svg.text(X(v), y0 + high + 18, f"{v:g}", size=13, anchor="middle")
    for v in (0, 0.5):
        svg.line(x0, Y(1j * v), x0 + wide, Y(1j * v), G.GRID, 1)
        svg.text(x0 - 6, Y(1j * v) + 4, f"{v:g}i" if v else "0", size=13, anchor="end")

    def arrow(a, b, color, width, opacity=1.0):
        (xa, ya), (xb, yb) = (X(a), Y(a)), (X(b), Y(b))
        d = math.hypot(xb - xa, yb - ya)
        u, v = (xb - xa) / d, (yb - ya) / d
        svg.add(f'<g opacity="{opacity}"><line x1="{xa:.1f}" y1="{ya:.1f}" x2="{xb - 9 * u:.1f}" y2="{yb - 9 * v:.1f}" stroke="{color}" stroke-width="{width}"/>'
                f'<path d="M{xb:.1f} {yb:.1f}L{xb - 12 * u + 5 * v:.1f} {yb - 12 * v - 5 * u:.1f}L{xb - 12 * u - 5 * v:.1f} {yb - 12 * v + 5 * u:.1f}Z" fill="{color}"/></g>')
    for k, c in colors.items():
        rest, all_ = V[4.0, str(k), 2.0, "rest"], V[4.0, str(k), 2.0, "whole"]
        arrow(0j, rest, c, 2.5, 0.45)
        arrow(rest, all_, c, 4)
        svg.text(x0 + 14, y0 + 20 + 20 * (k - 3), f"solution {k}: the reversal gives {abs(all_ - rest):.2f}", size=13, fill=c)
    svg.add(f'<circle cx="{X(1):.1f}" cy="{Y(0j):.1f}" r="7" fill="none" stroke="{G.INK}" stroke-width="2.5"/>')
    svg.text(X(1) - 4, Y(0j) + 26, "1: closed", size=13, anchor="middle", fill=G.INK)
    svg.text(x0 + wide / 2, y0 + high + 40, "real part (upward: imaginary part)", size=13, anchor="middle")
    # right: where the loop need not close
    x0, lo, hi, low, up = 540, -1.35, 1.45, -1.25, 1.55
    svg.text(x0, top + 8, "The whole loop also where there is no solution", size=14, weight="bold", fill=G.INK)
    svg.text(x0, top + 28, "ring: what the field needs, measured with a push. Dot: the sum on", size=13)
    svg.text(x0, top + 46, "the curves 4, 5 and 6 (blue on r and the field, orange along the rays).", size=13)
    for v in (-1, 0, 1):
        svg.line(X(v), y0, X(v), y0 + high, G.GRID, 1)
        svg.text(X(v), y0 + high + 18, f"{v:g}", size=13, anchor="middle")
        svg.line(x0, Y(1j * v), x0 + wide, Y(1j * v), G.GRID, 1)
        svg.text(x0 - 6, Y(1j * v) + 4, f"{v:g}i" if v else "0", size=13, anchor="end")
    for k, at, dx, dy, anchor in [(HELD[0], None, 16, 4, "start"), (HELD[1], None, 24, -2, "start"), (HELD[2], None, 18, 2, "start"), (HELD[3], None, 0, -18, "middle"), ("4", 1 + 0j, 0, 36, "middle")]:
        m = measured(k) if at is None else at
        for name, c in (("whole, along the rays", G.SERIES[1]), ("whole", G.SERIES[0])):
            for v in (4.0, 5.0, 6.0):
                z = V[4.0, k, v, name]
                svg.add(f'<circle cx="{X(z):.1f}" cy="{Y(z):.1f}" r="5" fill="{c}" stroke="{G.SURFACE}" stroke-width="1"><title>{k}, curve {v:g}: {ce.show(z)}</title></circle>')
        svg.add(f'<circle cx="{X(m):.1f}" cy="{Y(m):.1f}" r="11" fill="none" stroke="{G.INK}" stroke-width="2.5"/>')
        svg.text(X(m) + dx, Y(m) + dy, "solution 4" if at is not None else "half period " + k.split("_")[0], size=13, anchor=anchor)
    svg.text(x0 + wide / 2, y0 + high + 40, "real part (upward: imaginary part)", size=13, anchor="middle")
    end = G.footnote(svg, ["flip_wave.csv, rest_gain_held.csv; notes/FLIP_WAVE.md"], None, ["left: curve b - a = 2, ln(r/T) = 0.4; the two parts depend on the curve, their sum does not in linear theory", "nothing is fitted"], y0 + high + 62)
    out = svg.finish(end)
    if "check" in KW:
        return 0 if ce.verdict(open(SVG, encoding="utf-8").read() == out, "the picture is that of the table") else 1
    open(SVG, "w", encoding="utf-8").write(out)
    return 0


if __name__ == "__main__":
    named = {"equation": equation, "planted": planted, "table": table, "check": check, "sway": sway, "older": older, "plot": plot, "d5": d5}
    sys.exit(held(ARGS[1]) if len(ARGS) == 2 and ARGS[0] == "held" else named[ARGS[0]]() if ARGS and ARGS[0] in named else __doc__)
