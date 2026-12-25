"""An independent residual of a state of the RT shooting solver (rt_shoot.py's file): the equations Omega_i^+- typed from
Ecker, Ecker and Grumiller's Eq. (5) (arXiv:2611.07007) in their own fields omega_i^+-, solved for the xi-derivatives by
their form alone, and integrated from node to node by scipy's DOP853. No line of solver/rt/shoot is used, nor its fields
s_i = omega_i^+ + omega_i^-, d_i = omega_i^+ - omega_i^- except to read the state.

    python3 solver/rt/rt_shoot_check.py STATE.rts [--tol=1e-13] [--bar=1e-9] [--ends=1] [--kc=K] [--ks=K] [--mutate=o1|o2|o3|o4|end]

Printed, per segment, the largest mismatch of omega_1 and of each s_i and d_i at the segment's right end, the numbers
`rtshoot resid` prints for its blocks (the centre's is block 0, the light cone's the last); then the largest value of the part
of Omega_1^+- the solver does not impose (the constraint) and of Omega_5^+- (which no solver here uses) at the nodes. With
--ends=1 the two series too: the Taylor coefficients at xi = 0 and xi = 1 are found order by order from Omega_i^+- by
probing (each order's equations are linear in its coefficients), not from the solver's recursions. Exit 1 when something
exceeds the bar. The mutations scale one coefficient of Omega_i by 1 + 1e-3, or one end value by 1 + 1e-6 (end).
"""
import os
import sys
import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt_shoot import read

NAMES = ("w1", "s2", "d2", "s3", "d3", "s4", "d4")


class Eqs:
    """y = (omega_1, omega_2^+, omega_2^-, omega_3^+, omega_3^-, omega_4^+, omega_4^-) on t_j = 2 pi j / M."""

    def __init__(self, D, mu, M, mut=None):
        self.D, self.mu, self.M = D, mu, M
        self.e = {k: (1.001 if mut == k else 1.0) for k in ("o1", "o2", "o3", "o4")}
        k = np.fft.fftfreq(M, 1.0 / M)
        kp = 1j * k
        kp[M // 2] = 0
        t = 2 * np.pi * np.arange(M) / M
        self.kp, self.ka, self.ph = kp, 1j * (k + 0.5), np.exp(-0.5j * t)

    def dt(self, f, anti=False):
        """d/dt along the last axis"""
        if anti:
            return (np.fft.ifft(np.fft.fft(f * self.ph) * self.ka) / self.ph).real
        return np.fft.ifft(np.fft.fft(f) * self.kp).real

    def rest(self, x, y, mul=np.multiply):
        """Omega_i^+- without xi D^+- omega and without +-xi mu omega: (N1^+, N1^-, N2, N3, N4). x multiplies as a
        number or, for series, as the shift `mul` defines."""
        D, mu = self.D, self.mu
        w1, p2, m2, p3, m3, p4, m4 = y
        P = mul
        sq = P(w1, w1) + P(p2, p2) + P(m2, m2)
        X = x if callable(x) else (lambda f: x * f)

        def n1(p2, m2, p3, p4):
            return (mu * (D - 2) * w1 + X((D - 3) * (sq - 2 * P(m2, p2 + w1)) - 2 * (D - 1) * self.e["o1"] * P(w1, p2)
                                          + 4 * P(p3, w1 + p2 - m2) - 4 * P(p4, p4)) / 4)
        n2 = mu * ((D - 3) * w1 + p2 + m2) + X((D - 3) * self.e["o2"] * (sq - 2 * P(w1, p2 + m2))
                                               - 2 * (D - 1) * P(p2, m2)) / 4
        n3 = (-mu / 2 * (D - 3) * (D - 2) * self.e["o3"] * w1
              + X((D - 2) * ((D - 3) * (P(p2 + m2, w1) - P(w1, w1) / 2 - P(p2 - m2, p2 - m2) / 2) - 2 * P(p4, m4))) / 4)
        n4 = mu / 2 * (D - 2) * self.e["o4"] * (p4 + m4) - X((D - 2) * (P(p4, m2) + P(m4, p2))) / 2
        return n1(p2, m2, p3, p4), n1(m2, p2, m3, m4), n2, n3, n4

    def rhs(self, x, y):
        """dy/dxi: Omega_i^+ holds D^+ omega_i^-, Omega_i^- holds D^- omega_i^+, D^+- = +-d_t + mu (1 +- xi) d_xi, and
        Omega_1^+ + Omega_1^- has no t-derivative."""
        mu = self.mu
        y = y.reshape(7, self.M)
        a, b, n2, n3, n4 = self.rest(x, y)
        out = np.empty_like(y)
        out[0] = -(a + b) / (2 * mu * x)
        for i, n in zip((1, 3, 5), (n2, n3, n4)):
            p, m, anti = y[i], y[i + 1], i == 5
            out[i] = (-n / x + mu * p + self.dt(p, anti)) / (mu * (1 - x))
            out[i + 1] = (-n / x - mu * m - self.dt(m, anti)) / (mu * (1 + x))
        return out.ravel()

    def others(self, x, y):
        """The largest |Omega_1^+ - Omega_1^-| and |Omega_5^+-| at xi = x."""
        mu = self.mu
        y = y.reshape(7, self.M)
        a, b, *_ = self.rest(x, y)
        d = self.rhs(x, y.ravel()).reshape(7, self.M)
        c1 = 2 * x * (self.dt(y[0]) + mu * x * d[0] + mu * y[0]) + a - b
        o5 = []
        for s, i in ((1, 1), (-1, 2)):
            w2, w3, w4 = y[i], y[i + 2], y[i + 4]
            Dw = s * self.dt(w2) + mu * (1 + s * x) * d[i]
            o5.append(x * (Dw + s * mu * w2) + 2 * mu * (w2 - w3) + x * (2 * w3 * w2 - w2**2 - w4**2))
        return np.abs(c1).max(), max(np.abs(v).max() for v in o5)

    # ---------------------------------------------------------- the series at the ends, by probing
    def series_rows(self, f, end):
        """The coefficients of the seven equations for series f (7, K + 1, B, M) in h, xi = h (end 0) or xi = 1 - h:
        Omega_1^+ + Omega_1^-, Omega_i^+, Omega_i^-."""
        K = f.shape[1] - 1
        mu = self.mu
        sh = lambda a: np.concatenate([np.zeros_like(a[:1]), a[:-1]])
        X = sh if end == 0 else (lambda a: a - sh(a))

        def mul(a, b):
            out = np.zeros(np.broadcast_shapes(a.shape, b.shape))
            for k in range(K + 1):
                out[k] = (a[:k + 1] * b[k::-1]).sum(axis=0)
            return out
        k = np.arange(K + 1).reshape(-1, 1, 1)
        dx = lambda a: np.concatenate([(k * a)[1:], np.zeros_like(a[:1])]) * (1 if end == 0 else -1)
        a, b, n2, n3, n4 = self.rest(X, f, mul)
        rows = [2 * mu * X(dx(f[0])) + a + b]
        for i, n in zip((1, 3, 5), (n2, n3, n4)):
            p, m, anti = f[i], f[i + 1], i == 5
            # mu (1 + xi) d_xi and mu (1 - xi) d_xi
            up, dn = dx(m) + X(dx(m)), dx(p) - X(dx(p))
            rows.append(X(self.dt(m, anti) + mu * up + mu * m) + n)
            rows.append(X(-self.dt(p, anti) + mu * dn - mu * p) + n)
        return rows

    def orders(self, r):
        """Orders that resolve the top harmonic M / 2, whose terms go like (M r / 2)^k / k!, r = the distance over the ray's
        rate in t: they fall only past k = e M r / 2."""
        return int(1.5 * self.M * r) + 40

    def centre(self, d, x1, K=None):
        """The solution at x1 with omega_i^+ - omega_i^- = d_i at xi = 0."""
        M = self.M
        K = K or self.orders(x1 / self.mu)
        f = np.zeros((7, 2, 1, M))
        for i in range(3):
            f[1 + 2 * i, 0, 0], f[2 + 2 * i, 0, 0] = d[i] / 2, -d[i] / 2
        for k in range(1, K + 1):
            if f.shape[1] < k + 1:
                f = np.concatenate([f, np.zeros((7, 1, 1, M))], axis=1)
            base = np.array(self.series_rows(f, 0))[:, k, 0]
            g = np.zeros((7, k + 1, 7, M))                  # the matrix depends on k alone: no other orders in the probe
            for j in range(7):
                g[j, k, j] = 1.0
            A = np.array(self.series_rows(g, 0))[:, k]                     # (equation, unknown, t): no t-derivative
            f[:, k, 0] = np.linalg.solve(A.transpose(2, 0, 1), -base.T[..., None])[..., 0].T
        return np.array([np.polynomial.polynomial.polyval(x1, f[i, :, 0]) for i in range(7)]), f

    def cone(self, e, x1, K=None):
        """The solution at x1 with (omega_2^+, omega_2^-, omega_3^-, omega_4^-) = e at xi = 1: at each order k the unknowns
        are omega_i^+ of order k (omega_1 in place of omega_2^+ at k = 0) and omega_1, omega_i^- of order k + 1."""
        M = self.M
        K = K or self.orders((1 - x1) / (2 * self.mu))
        f = np.zeros((7, 2, 1, M))
        f[1, 0, 0], f[2, 0, 0], f[4, 0, 0], f[6, 0, 0] = e
        def unknowns(k):
            return [(0 if k == 0 else 1, k), (3, k), (5, k), (0, k + 1), (2, k + 1), (4, k + 1), (6, k + 1)]

        def matrix(k):
            """d(order k of the rows) / d(unknowns), from order 0 alone; half the difference of the probes +-1 is exact,
            the rows being at most quadratic."""
            A = np.zeros((7 * M, 7 * M))
            for u, (j, o) in enumerate(unknowns(k)):
                r = 0
                for sg in (1, -1):
                    g = np.zeros((7, k + 2, M, M))
                    g[:, 0] = f[:, 0]
                    g[j, o] = g[j, o] + sg * np.eye(M)
                    r = r + sg * np.array(self.series_rows(g, 1))[:, k] / 2
                A[:, u * M:(u + 1) * M] = r.transpose(0, 2, 1).reshape(7 * M, M)
            return A
        for k in range(K + 1):
            while f.shape[1] < k + 2:
                f = np.concatenate([f, np.zeros((7, 1, 1, M))], axis=1)
            if k == 1:                                                     # affine in k from k = 1 on
                A1, A2, A3 = matrix(1), matrix(2), matrix(3)
                assert np.abs(A3 - 2 * A2 + A1).max() < 1e-11 * np.abs(A3).max()
            for it in range(40 if k == 0 else 1):                          # order 0 is quadratic in omega_1
                base = np.array(self.series_rows(f, 1))[:, k, 0]
                if it > 1 and np.abs(base).max() < 1e-14 * max(1, np.abs(f[:, 0]).max() ** 2):
                    break
                dz = np.linalg.solve(matrix(0) if k == 0 else A1 + (k - 1) * (A2 - A1), -base.ravel()).reshape(7, M)
                for u, (j, o) in enumerate(unknowns(k)):
                    f[j, o, 0] += dz[u]
        return np.array([np.polynomial.polynomial.polyval(1 - x1, f[i, :-1, 0]) for i in range(7)]), f


def unpack_z(h, z):
    """(d_i at xi = 0, the nodes' y as Eqs has them, the light cone's four fields, mu) of a state's parts"""
    M, z = h["M"], z.sum(axis=0)
    K = len(h["nodes"])
    f = z[:-1].reshape(3 + 7 * K + 4, M)
    st = []
    for i in range(K):
        w, *sd = f[3 + 7 * i:10 + 7 * i]
        st.append(np.array([w] + [v for j in range(3) for v in ((sd[2 * j] + sd[2 * j + 1]) / 2, (sd[2 * j] - sd[2 * j + 1]) / 2)]))
    return f[:3], st, f[-4:], float(z[-1])


def unpack(path):
    h, z = read(path)
    cen, st, cone, mu = unpack_z(h, z)
    return h["D"], mu, h["M"], h["nodes"], cen, st, cone


def mismatch(h, z, ends=False, tol=1e-13, mut=None, kc=0, ks=0, log=print):
    """The largest mismatch over the stretches of xi, and those of the constraint and of Omega_5 at the nodes."""
    cen, st, cone, mu = unpack_z(h, z)
    nodes = h["nodes"]
    q = Eqs(h["D"], mu, h["M"], mut)
    worst = []

    def report(name, a, b):
        e = a - b
        e = np.abs([e[0]] + [f(e[i], e[i + 1]) for i in (1, 3, 5) for f in (np.add, np.subtract)]).max(axis=1)
        worst.append(float(e.max()))
        log(f"  {name:12s} " + " ".join(f"{v:.1e}" for v in e))
    if ends:
        if mut == "end":
            cen, cone = cen * (1 + 1e-6), cone * (1 + 1e-6)
        report(f"0 .. {nodes[0]:g}", q.centre(cen, nodes[0], kc)[0], st[0])
    for i in range(len(nodes) - 1):
        s = solve_ivp(q.rhs, (nodes[i], nodes[i + 1]), st[i].ravel(), method="DOP853", rtol=max(tol, 1e-13), atol=tol)
        report(f"{nodes[i]:g} .. {nodes[i + 1]:g}", s.y[:, -1].reshape(7, h["M"]), st[i + 1])
    if ends:
        report(f"1 .. {nodes[-1]:g}", q.cone(cone, nodes[-1], ks)[0], st[-1])
    return max(worst), *np.array([q.others(x, y) for x, y in zip(nodes, st)]).max(axis=0)


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    if len(pos) != 1 or set(kw) - {"tol", "bar", "ends", "kc", "ks", "mutate"}:
        sys.exit(__doc__)
    bar, mut = float(kw.get("bar", 1e-9)), kw.get("mutate")
    h, z = read(pos[0])
    if not np.isfinite(z).all():
        sys.exit(f"{pos[0]}: the state has values that are not finite")
    print(f"{pos[0]}: D {h['D']!r} mu {float(z.sum(axis=0)[-1])!r} M {h['M']}; mismatch of {' '.join(NAMES)}")
    worst, c1, o5 = mismatch(h, z, kw.get("ends", "0") == "1", float(kw.get("tol", 1e-13)), mut, int(kw.get("kc", 0)),
                             int(kw.get("ks", 0)), lambda s: print(s, flush=True))
    ok = max(worst, c1, o5) < bar
    print(f"  largest mismatch {worst:.1e}; at the nodes Omega_1^+ - Omega_1^- {c1:.1e}, Omega_5^+- {o5:.1e}; "
          f"{'ok' if ok else 'FAIL'} (bar {bar:g})" + (f" (mutation {mut})" if mut else ""))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
