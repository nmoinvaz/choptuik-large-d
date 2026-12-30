"""Cone-data evolution for the Einstein-scalar system in D = k + 2 dimensions (k = 2 is Hernanz's D = 4), float64.

State x = (q, W) on the outgoing null cone, s in [s_a, s_b] (s = 0 the centre, s = 1 the anchor), as values at the
Chebyshev-Lobatto points of the interval. Evolution in similarity time sigma:  x_sigma = d_s((1 - s) x) + N(x), with the
cone functions Psi, a, c, chi, beta, Z, M and the map N from cone_realD_check.py (checked symbolically there).
Averaging operators A_p f = int_0^1 th^p f(th s) dth are the exact inverses of s d_s + (p + 1) on polynomials.
The semigroup of d_s((1 - s) x) is the dilation about s = 1; its matrix E(t) is exact on polynomials of the degree used.

    python3 cone_core.py --selftest        (operators, semigroup, analytic Jacobian; --mutate=NAME must exit 1)

Mutations: jac (a term of the Jacobian dropped), semi (the dilation taken about s = 0), ap (A_p built with p + 1).
"""
import os
import sys
import numpy as np
import scipy.linalg as sla

MUT = None
for _a in sys.argv[1:]:
    if _a.startswith("--mutate="):
        MUT = _a.split("=", 1)[1]


def cheb(n, a, b):
    """Lobatto points on [a, b] in decreasing order (x_0 = b), and the differentiation matrix."""
    j = np.arange(n + 1)
    y = np.cos(np.pi * j / n)
    c = np.ones(n + 1)
    c[0] = c[-1] = 2.0
    c = c * (-1.0) ** j
    Y = np.tile(y, (n + 1, 1)).T
    dY = Y - Y.T
    Dm = np.outer(c, 1.0 / c) / (dY + np.eye(n + 1))
    Dm = Dm - np.diag(Dm.sum(axis=1))
    return (a + b) / 2 + (b - a) / 2 * y, Dm * 2.0 / (b - a)


def bary_rows(s, x0):
    """Rows interpolating nodal values at the Lobatto points s to the points x0."""
    n = len(s) - 1
    w = (-1.0) ** np.arange(n + 1)
    w[0] *= 0.5
    w[-1] *= 0.5
    x0 = np.atleast_1d(x0)
    R = np.zeros((len(x0), n + 1))
    for i, xv in enumerate(x0):
        d = xv - s
        k = np.argmin(np.abs(d))
        if abs(d[k]) < 1e-15 * max(1.0, abs(xv)):
            R[i, k] = 1.0
        else:
            t = w / d
            R[i] = t / t.sum()
    return R


class Tan:
    """Value with a forward-mode Jacobian (columns = the 2(n+1) state components); j None means no derivative."""
    __slots__ = ("v", "j")
    __array_ufunc__ = None

    def __init__(self, v, j=None):
        self.v, self.j = v, j

    @staticmethod
    def _c(o):
        return o if isinstance(o, Tan) else Tan(np.asarray(o, dtype=float) if not np.isscalar(o) else o, None)

    def __add__(self, o):
        o = Tan._c(o)
        j = self.j if o.j is None else (o.j if self.j is None else self.j + o.j)
        return Tan(self.v + o.v, j)

    __radd__ = __add__

    def __neg__(self):
        return Tan(-self.v, None if self.j is None else -self.j)

    def __sub__(self, o):
        return self + (-Tan._c(o))

    def __rsub__(self, o):
        return Tan._c(o) + (-self)

    def __mul__(self, o):
        o = Tan._c(o)
        j = None
        if self.j is not None:
            j = self.j * np.asarray(o.v)[:, None] if np.ndim(o.v) else self.j * o.v
        if o.j is not None:
            t = o.j * np.asarray(self.v)[:, None] if np.ndim(self.v) else o.j * self.v
            j = t if j is None else j + t
        return Tan(self.v * o.v, j)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = Tan._c(o)
        r = self.v / o.v
        j = None
        if self.j is not None:
            j = self.j / np.asarray(o.v)[:, None]
        if o.j is not None:
            t = -o.j * (r / o.v)[:, None]
            j = t if j is None else j + t
        return Tan(r, j)

    def lin(self, M):
        return Tan(M @ self.v, None if self.j is None else M @ self.j)


class Cone:
    def __init__(self, D, n, sa=-0.25, sb=1.0):
        self.D, self.n, self.n1 = D, n, n + 1
        self.k = D - 2.0
        self.sa, self.sb = sa, sb
        self.s, self.Dm = cheb(n, sa, sb)
        self.S = np.diag(self.s)
        self._A = {}
        self.Lg = np.diag(1.0 - self.s) @ self.Dm - np.eye(self.n1)
        self._E = {}
        k = self.k
        self.A0, self.A1, self.A2 = self.A(0.0), self.A(1.0), self.A(2.0)
        self.Ak2, self.Akh, self.Akk = self.A(k - 2.0), self.A(k / 2 - 1.0), self.A(k)
        self.SA0 = self.S @ self.A0

    def A(self, p):
        key = round(p, 12)
        if key not in self._A:
            q = p + 2.0 if MUT == "ap" else p + 1.0
            self._A[key] = np.linalg.inv(self.S @ self.Dm + q * np.eye(self.n1))
        return self._A[key]

    def E(self, t):
        key = round(t, 14)
        if key not in self._E:
            e = np.exp(-t)
            x0 = 1.0 - e * (1.0 - self.s) if MUT != "semi" else e * self.s
            self._E[key] = e * bary_rows(self.s, x0)
        return self._E[key]

    def cone_funcs(self, q, W, jac=False):
        """Cone functions of x = (q, W) (arrays, or Tan when jac); returns dict of Tan."""
        k, s, n1 = self.k, self.s, self.n1
        m = 2 * n1
        if jac:
            Jq = np.zeros((n1, m))
            JW = np.zeros((n1, m))
            Jq[:, :n1] = np.eye(n1)
            JW[:, n1:] = np.eye(n1)
            q, W = Tan(q, Jq), Tan(W, JW)
        else:
            q, W = Tan(q), Tan(W)
        one = np.ones(n1)
        Psi = q.lin(self.A1)
        Psi2 = Psi * Psi

        lu = sla.lu_factor
        lus = sla.lu_solve
        SA0 = self.SA0
        # P: rho' with rho'' = W rho' - (2/k) Psi^2 rho
        L1 = np.eye(n1) - SA0 @ np.diag(W.v) + (2.0 / k) * SA0 @ np.diag(Psi2.v) @ SA0
        f1 = lu(L1)
        P0 = lus(f1, one)
        rho0 = SA0 @ P0
        if jac:
            Gj = -(SA0 @ (P0[:, None] * W.j)) + (2.0 / k) * (SA0 @ (rho0[:, None] * Psi2.j))
            Pj = lus(f1, -Gj)
        else:
            Pj = None
        P = Tan(P0, Pj)
        a = P.lin(self.A0)
        da = a.lin(self.Dm)
        chat = da / a
        c = chat * s
        kap = W - 2.0 * chat
        L2 = np.eye(n1) - SA0 @ np.diag(kap.v)
        f2 = lu(L2)
        chi0 = lus(f2, one)
        if jac:
            Gj = -(SA0 @ (chi0[:, None] * kap.j))
            chi = Tan(chi0, lus(f2, -Gj))
        else:
            chi = Tan(chi0)
        # beta + k A_{k-2}(c beta) = (k - 1) A_{k-2} chi
        Ak2 = self.Ak2
        L3 = np.eye(n1) + k * Ak2 @ np.diag(c.v)
        f3 = lu(L3)
        r3 = (k - 1.0) * (Ak2 @ chi.v)
        beta0 = lus(f3, r3)
        if jac:
            Gj = k * (Ak2 @ (beta0[:, None] * c.j)) - (k - 1.0) * (Ak2 @ chi.j)
            beta = Tan(beta0, lus(f3, -Gj))
        else:
            beta = Tan(beta0)
        # Z + (k/2) A_h (c Z) = (k/2) A_h (beta Psi)
        Ah = self.Akh
        L4 = np.eye(n1) + (k / 2) * Ah @ np.diag(c.v)
        f4 = lu(L4)
        bP = beta * Psi
        Z0 = lus(f4, (k / 2) * (Ah @ bP.v))
        if jac:
            Gj = (k / 2) * (Ah @ (Z0[:, None] * c.j)) - (k / 2) * (Ah @ bP.j)
            Z = Tan(Z0, lus(f4, -Gj))
        else:
            Z = Tan(Z0)
        # M + (k - 1) A_k (c M) = (2/k) A_k (Psi^2 beta / chi)
        Ak = self.Akk
        L5 = np.eye(n1) + (k - 1.0) * Ak @ np.diag(c.v)
        f5 = lu(L5)
        src = Psi2 * beta / chi
        M0 = lus(f5, (2.0 / k) * (Ak @ src.v))
        if jac:
            Gj = (k - 1.0) * (Ak @ (M0[:, None] * c.j)) - (2.0 / k) * (Ak @ src.j)
            Mh = Tan(M0, lus(f5, -Gj))
        else:
            Mh = Tan(M0)
        return dict(q=q, W=W, Psi=Psi, a=a, chat=chat, c=c, chi=chi, beta=beta, Z=Z, M=Mh)

    def N(self, q, W, jac=False):
        """(N_q, N_W) as Tan; with jac the Jacobian columns are (dq, dW)."""
        k, s = self.k, self.s
        f = self.cone_funcs(q, W, jac)
        Psi, c, chat, chi, beta, Z, Mh, Wt = f["Psi"], f["c"], f["chat"], f["chi"], f["beta"], f["Z"], f["M"], f["W"]
        Dm = self.Dm
        Psip, Zp, bp = Psi.lin(Dm), Z.lin(Dm), beta.lin(Dm)
        cp = Wt * (1.0 + c) - (2.0 / k) * s * Psi * Psi - chat * (1.0 + c)
        Nq = (k / 2) * (bp * Psi + beta * Psip - cp * Z) + (1.0 - (k / 2) * (1.0 + c)) * Zp - Psip
        NW = -2.0 * Z * Psi + k * (k - 1.0) * chi * Mh
        if MUT == "jac" and jac:
            NW = Tan(NW.v, NW.j * np.where(np.arange(NW.j.shape[1]) < self.n1, 1.0, 0.99)[None, :])
        return Nq, NW

    def rhs(self, x):
        n1 = self.n1
        Nq, NW = self.N(x[:n1], x[n1:])
        return self.Lg2 @ x + np.r_[Nq.v, NW.v]

    @property
    def Lg2(self):
        if not hasattr(self, "_Lg2"):
            self._Lg2 = sla.block_diag(self.Lg, self.Lg)
        return self._Lg2

    def DN(self, x):
        n1 = self.n1
        Nq, NW = self.N(x[:n1], x[n1:], True)
        return np.r_[Nq.v, NW.v], np.vstack([Nq.j, NW.j])

    # ------------------------------------------------------------ Lawson-RK4 flows
    def flow(self, x, T, h):
        """x(T) by Lawson-RK4 with steps near h (the exact dilation semigroup in each stage)."""
        n1 = self.n1
        ns = max(1, int(np.ceil(T / h)))
        dt = T / ns
        Eh, E1 = self.E(dt / 2), self.E(dt)
        E2 = sla.block_diag(Eh, Eh)
        E3 = sla.block_diag(E1, E1)
        Nf = lambda y: (lambda a: np.r_[a[0].v, a[1].v])(self.N(y[:n1], y[n1:]))
        for _ in range(ns):
            k1 = Nf(x)
            y2 = E2 @ (x + dt / 2 * k1)
            k2 = Nf(y2)
            y3 = E2 @ x + dt / 2 * k2
            k3 = Nf(y3)
            y4 = E3 @ x + dt * (E2 @ k3)
            k4 = Nf(y4)
            x = E3 @ x + dt / 6 * (E3 @ k1 + 2 * E2 @ (k2 + k3) + k4)
        return x

    def flow_tan(self, x, T, h, U=None):
        """x(T) and the monodromy U = d x(T) / d x(0) (columns: dq, dW components) by Lawson-RK4 on (x, U)."""
        n1 = self.n1
        m = 2 * n1
        ns = max(1, int(np.ceil(T / h)))
        dt = T / ns
        Eh, E1 = self.E(dt / 2), self.E(dt)
        E2 = sla.block_diag(Eh, Eh)
        E3 = sla.block_diag(E1, E1)
        if U is None:
            U = np.eye(m)

        def F(y):
            v, J = self.DN(y)
            return v, J

        for _ in range(ns):
            v1, J1 = F(x)
            k1U = J1 @ U
            y2 = E2 @ (x + dt / 2 * v1)
            U2 = E2 @ (U + dt / 2 * k1U)
            v2, J2 = F(y2)
            k2U = J2 @ U2
            y3 = E2 @ x + dt / 2 * v2
            U3 = E2 @ U + dt / 2 * k2U
            v3, J3 = F(y3)
            k3U = J3 @ U3
            y4 = E3 @ x + dt * (E2 @ v3)
            U4 = E3 @ U + dt * (E2 @ k3U)
            v4, J4 = F(y4)
            k4U = J4 @ U4
            xn = E3 @ x + dt / 6 * (E3 @ v1 + 2 * E2 @ (v2 + v3) + v4)
            U = E3 @ U + dt / 6 * (E3 @ k1U + 2 * E2 @ (k2U + k3U) + k4U)
            x = xn
        return x, U


def selftest():
    fails = []

    def ok(label, good, info=""):
        print(f"  {'ok  ' if good else 'FAIL'} {label} {info}")
        if not good:
            fails.append(label)

    rng = np.random.default_rng(1)
    for D in (4.0, 3.5):
        C = Cone(D, 24)
        s = C.s
        f = np.exp(0.7 * s) * np.cos(2 * s)
        for p in (0.0, 1.0, C.k - 2.0, C.k):
            if p <= -1:
                continue
            Ap = C.A(p)
            from scipy.integrate import quad
            ex = np.array([quad(lambda th, sv=sv: th ** p * np.exp(0.7 * th * sv) * np.cos(2 * th * sv), 0, 1,
                                epsabs=1e-14, epsrel=1e-14)[0] for sv in s])
            e = np.abs(Ap @ f - ex).max()
            ok(f"D {D} A_p p={p:g} vs quadrature", e < 1e-10, f"err {e:.1e}")
        t = 0.37
        e = np.abs(C.E(t) - sla.expm(t * C.Lg)).max()
        ok(f"D {D} dilation semigroup = expm(t L)", e < 1e-9, f"err {e:.1e}")
        x = np.r_[0.3 * np.sin(s) + 0.1, 0.5 * np.cos(s) - 0.2]
        v, J = C.DN(x)
        h = 1e-6
        Jfd = np.zeros_like(J)
        for i in range(2 * C.n1):
            d = np.zeros(2 * C.n1)
            d[i] = h
            Jfd[:, i] = (C.DN(x + d)[0] - C.DN(x - d)[0]) / (2 * h)
        e = np.abs(J - Jfd).max() / np.abs(J).max()
        ok(f"D {D} analytic Jacobian vs central differences", e < 1e-6, f"rel err {e:.1e}")
        # flow tangent vs finite differences of the flow
        x0 = 0.05 * x
        xT, U = C.flow_tan(x0, 0.2, 0.02)
        d = 1e-6 * rng.standard_normal(2 * C.n1)
        fd = (C.flow(x0 + d, 0.2, 0.02) - C.flow(x0 - d, 0.2, 0.02)) / 2
        e = np.abs(U @ d - fd).max() / np.abs(fd).max()
        ok(f"D {D} monodromy U d vs flow differences", e < 1e-6, f"rel err {e:.1e}")
        e1 = np.abs(C.flow(x0, 0.2, 0.02) - xT).max()
        ok(f"D {D} flow and flow_tan agree", e1 < 1e-12, f"{e1:.1e}")
    if fails:
        print("FAIL:", "; ".join(fails))
        sys.exit(1)
    print("PASS: operators, semigroup, Jacobian and monodromy")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
