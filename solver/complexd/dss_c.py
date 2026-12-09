"""
Complex-D copy of solver/dss.py (DSSMulti): the DSS critical solution of the massless scalar in D = n + 2 with n, the
fields p, m, a, c and the echo period Delta complex.

The equations, the centre and horizon series and the multiple-shooting layout are dss.py's. The residual is analytic in
the unknowns, so the Jacobian is the complex one (forward differences with a real step), and Newton runs on the complex
unknowns. Changes against dss.py:
  - tau-derivatives use the full FFT (the fields are not real);
  - the phase condition Im F_1[p1] = 0 becomes (F_1 - F_{-1}) / 2i = 0, which is the same for real p1 and analytic otherwise;
  - the RK step counts are frozen at a reference Delta (dss.py recomputes them from the batch's largest omega, which is
    not defined for complex omega and would make the solution depend on Delta through ceil());
  - the single-shooting class and the perturbation machinery (lam, mode_matrix) are not carried over.
`mutate="conj"` puts conj(n) in the coupling term n c (p + m) / 2x of the x-integration of both transport equations. It
breaks analyticity in n and leaves real n unchanged.
"""
import numpy as np


class DSSMultiC:
    def __init__(self, nodes, n, N=64, Ks=8, u0=0.03, x0=1e-4, Kc=4, log_steps=120, seg_h=0.002, Delta_ref=None,
                 margin=1.0, mutate=None):
        if Delta_ref is None:
            raise ValueError("Delta_ref fixes the RK step counts")
        self.n = complex(n)
        self.N, self.Kc, self.Ks = int(N), Kc, Ks
        self.x0, self.u0 = x0, u0
        self.nodes = list(nodes)
        self.log_steps, self.seg_h = log_steps, seg_h
        self.om_ref = margin * 2 * np.pi / float(Delta_ref)
        self.mutate = mutate
        kk = np.fft.fftfreq(self.N, 1.0 / self.N)
        kk[self.N // 2] = 0.0                       # Nyquist derivative is dropped, as in dss.py
        self.kk = kk
        self.Dmat1 = self._D_unit(np.eye(self.N, dtype=complex))

    def set_n(self, n):
        self.n = complex(n)

    # ---------- tau derivative ----------
    def _D_unit(self, f):
        return np.fft.ifft(np.fft.fft(f, axis=-1) * (1j * self.kk), axis=-1)

    def D(self, f, omega):
        return self._D_unit(f) * omega[:, None]

    def solve_periodic(self, kappa, rhs, omega):
        """Solve D f + kappa f = rhs for periodic f, batchwise. kappa, rhs: (B, N)."""
        out = np.empty_like(rhs)
        Dm = self.Dmat1.T
        for b in range(rhs.shape[0]):
            out[b] = np.linalg.solve(omega[b] * Dm + np.diag(kappa[b]), rhs[b])
        return out

    # ---------- symmetry helpers ----------
    @staticmethod
    def odd(h):
        return np.concatenate([h, -h], axis=-1)

    @staticmethod
    def even(h):
        return np.concatenate([h, h], axis=-1)

    @staticmethod
    def cs(A, B, k, jmin=0):
        """k-th coefficient of the product of series A, B (lists of arrays)."""
        s = 0.0
        for j in range(jmin, k + 1):
            s = s + A[j] * B[k - j]
        return s

    # ---------- centre series ----------
    def centre_series(self, p1, c0, omega):
        n, K = self.n, self.Kc
        Z = np.zeros_like(p1)
        P = [Z.copy() for _ in range(K + 1)]; M = [Z.copy() for _ in range(K + 1)]
        A = [Z.copy() for _ in range(K + 1)]; C = [Z.copy() for _ in range(K + 1)]
        A[0] = np.ones_like(p1); C[0] = c0.copy(); P[1] = p1.copy(); M[1] = -p1.copy()
        for k in range(2, K + 1):
            PM = [P[j] + M[j] for j in range(K + 1)]
            Q2 = [self.cs(P, P, j) + self.cs(M, M, j) for j in range(k + 1)]
            s = self.cs(A, Q2, k)
            A2 = [self.cs(A, A, j) for j in range(k + 1)]
            t3 = self.cs(A, A2, k)                      # with A[k] = 0
            A[k] = (0.5 * s - 0.5 * (n - 1) * t3) / (k + n - 1)
            A2 = [self.cs(A, A, j) for j in range(k + 1)]
            A2m1 = [A2[j] - (1.0 if j == 0 else 0.0) for j in range(k + 1)]
            C[k] = (n - 1) * self.cs(C, A2m1, k) / k
            # residuals of x*E3 and x*E4 at order k with P[k] = M[k] = 0
            Dp = self.D(P[k - 1], omega); Dm = self.D(M[k - 1], omega)
            X = [Z, -C[0]] + [(1.0 if j == 2 else 0.0) - C[j - 1] for j in range(2, k + 2)]
            Y = [Z, C[0]] + [(1.0 if j == 2 else 0.0) + C[j - 1] for j in range(2, k + 2)]
            xpx = sum(X[j] * (k - j + 1) * P[k - j + 1] for j in range(1, k + 1))
            xmx = sum(Y[j] * (k - j + 1) * M[k - j + 1] for j in range(1, k + 1))
            xcxp = sum(j * C[j] * P[k - j] for j in range(1, k + 1))
            xcxm = sum(j * C[j] * M[k - j] for j in range(1, k + 1))
            cp = self.cs(C, P, k); cm = self.cs(C, M, k); cpm = self.cs(C, PM, k)
            r3 = Dp + xpx - xcxp + cp - 0.5 * n * cpm
            r4 = Dm + xmx + xcxm - cm + 0.5 * n * cpm
            c = C[0]
            m11 = c * (1 - k) - 0.5 * n * c; m12 = -0.5 * n * c
            m21 = 0.5 * n * c;               m22 = c * (k - 1) + 0.5 * n * c
            det = m11 * m22 - m12 * m21
            P[k] = (-r3 * m22 + r4 * m12) / det
            M[k] = (-r4 * m11 + r3 * m21) / det
        return P, M, A, C

    # ---------- SSH series (u = 1 - x) ----------
    def ssh_series(self, m0, a0, omega):
        n, K = self.n, self.Ks
        Z = np.zeros_like(m0)
        P = [Z.copy() for _ in range(K + 2)]; M = [Z.copy() for _ in range(K + 2)]
        A = [Z.copy() for _ in range(K + 2)]; C = [Z.copy() for _ in range(K + 2)]
        A[0] = a0.copy(); C[0] = np.ones_like(m0); M[0] = m0.copy()

        def cstep(Kk):        # c_{K+1} from E2 at order K
            A2m1 = [self.cs(A, A, j) - (1.0 if j == 0 else 0.0) for j in range(Kk + 1)]
            C[Kk + 1] = (Kk * C[Kk] - (n - 1) * self.cs(C, A2m1, Kk)) / (Kk + 1)

        def pstep(Kk):        # p_K from E3 at order K (periodic linear ODE)
            w = [1.0 - C[0]] + [-1.0 - C[1]] + [-C[j] for j in range(2, Kk + 2)]
            W = [w[0]] + [w[j] - w[j - 1] for j in range(1, Kk + 2)]
            V = [(j + 1) * C[j + 1] - j * C[j] for j in range(Kk + 1)]
            PM = [P[j] + M[j] for j in range(Kk + 1)]
            tau_term = -self.D(P[Kk - 1], omega) if Kk >= 1 else 0.0
            wpu = sum(W[j] * (Kk - j + 1) * P[Kk - j + 1] for j in range(1, Kk + 2) if Kk - j + 1 >= 0)
            r = tau_term - wpu + self.cs(V, P, Kk) + self.cs(C, P, Kk) - 0.5 * n * self.cs(C, PM, Kk)
            kappa = Kk * (1.0 + C[1]) + C[1] + 1.0 - 0.5 * n
            P[Kk] = self.solve_periodic(kappa + 0 * r, -r, omega)

        for Kk in range(K + 1):
            cstep(Kk)
            pstep(Kk)
            if Kk == K:
                break
            # a_{K+1}
            Q2 = [self.cs(P, P, j) + self.cs(M, M, j) for j in range(Kk + 1)]
            A2 = [self.cs(A, A, j) for j in range(Kk + 1)]
            A3 = self.cs(A, A2, Kk)
            aG = self.cs(A, Q2, Kk) + (n - 1) * (A[Kk] - A3)
            A[Kk + 1] = (Kk * A[Kk] - 0.5 * aG) / (Kk + 1)
            # m_{K+1}
            z = [1.0 + C[0], -1.0 + C[1]] + [C[j] for j in range(2, Kk + 2)]
            Zc = [z[0]] + [z[j] - z[j - 1] for j in range(1, Kk + 2)]
            V = [(j + 1) * C[j + 1] - j * C[j] for j in range(Kk + 1)]
            PM = [P[j] + M[j] for j in range(Kk + 1)]
            tau_term = self.D(M[Kk], omega) - (self.D(M[Kk - 1], omega) if Kk >= 1 else 0.0)
            zmu = sum(Zc[j] * (Kk - j + 1) * M[Kk - j + 1] for j in range(1, Kk + 2) if Kk - j + 1 >= 0)
            rest = tau_term - zmu - self.cs(V, M, Kk) - self.cs(C, M, Kk) + 0.5 * n * self.cs(C, PM, Kk)
            M[Kk + 1] = rest / (Zc[0] * (Kk + 1))
        return P[:K + 1], M[:K + 1], A[:K + 1], C[:K + 1]

    @staticmethod
    def eval_series(S, x):
        out = 0.0
        for k in range(len(S) - 1, -1, -1):
            out = out * x + S[k]
        return out

    # ---------- ODE in x ----------
    def rhs(self, x, s, omega):
        p, m, a, c = s
        n = self.n
        nc = np.conj(n) if self.mutate == "conj" else n
        a2 = a * a
        cx = c * (n - 1) * (a2 - 1) / x
        ax = a * ((p * p + m * m) + (n - 1) * (1 - a2)) / (2 * x)
        pc = nc * c * (p + m) / (2 * x)
        px = (-self.D(p, omega) + cx * p - c * p / x + pc) / (x - c)
        mx = (-self.D(m, omega) - cx * m + c * m / x - pc) / (x + c)
        return np.stack([px, mx, ax, cx])

    def integrate(self, s, xa, xb, steps, omega):
        h = (xb - xa) / steps
        x = xa
        for _ in range(steps):
            k1 = self.rhs(x, s, omega)
            k2 = self.rhs(x + h / 2, s + h / 2 * k1, omega)
            k3 = self.rhs(x + h / 2, s + h / 2 * k2, omega)
            k4 = self.rhs(x + h, s + h * k3, omega)
            s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            x += h
        return s

    def integrate_log(self, s, xa, xb, steps, omega):
        """Integrate in ln x (for the approach from the centre)."""
        h = (np.log(xb) - np.log(xa)) / steps
        y = np.log(xa)
        f = lambda y, s: np.exp(y) * self.rhs(np.exp(y), s, omega)
        for _ in range(steps):
            k1 = f(y, s); k2 = f(y + h / 2, s + h / 2 * k1); k3 = f(y + h / 2, s + h / 2 * k2); k4 = f(y + h, s + h * k3)
            s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); y += h
        return s

    def nseg(self, xa, xb):
        h = min(self.seg_h, 0.15 / (0.5 * self.N * self.om_ref))   # keeps the transport term well inside RK4 stability
        return max(4, int(np.ceil(abs(xb - xa) / h)))

    def integrate_u(self, s, xa, xb, omega):
        """Integrate in y = ln(1 - x): steps shrink towards the SSH where the p-equation is stiff."""
        ya, yb = np.log(1 - xa), np.log(1 - xb)
        hy = min(0.01, 0.45 / (0.5 * self.N * self.om_ref))
        steps = max(4, int(np.ceil(abs(yb - ya) / hy)))
        h = (yb - ya) / steps
        y = ya
        f = lambda y, s: -np.exp(y) * self.rhs(1 - np.exp(y), s, omega)
        for _ in range(steps):
            k1 = f(y, s); k2 = f(y + h / 2, s + h / 2 * k1); k3 = f(y + h / 2, s + h / 2 * k2); k4 = f(y + h, s + h * k3)
            s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); y += h
        return s

    def seg(self, s, xa, xb, omega):
        if min(xa, xb) >= 0.4:
            return self.integrate_u(s, xa, xb, omega)
        return self.integrate(s, xa, xb, self.nseg(xa, xb), omega)

    # ---------- layout ----------
    def layout(self):
        H = self.N // 2
        K = len(self.nodes)
        return H, K, 2 * H + 4 * K * H + 2 * H + 1

    def unpack_ms(self, Zb):
        H, K, L = self.layout()
        o = 0
        p1 = self.odd(Zb[:, o:o + H]); o += H
        c0 = self.even(Zb[:, o:o + H]); o += H
        states = []
        for i in range(K):
            ps = self.odd(Zb[:, o:o + H]); o += H
            ms = self.odd(Zb[:, o:o + H]); o += H
            as_ = self.even(Zb[:, o:o + H]); o += H
            cs_ = self.even(Zb[:, o:o + H]); o += H
            states.append(np.stack([ps, ms, as_, cs_]))
        mS = self.odd(Zb[:, o:o + H]); o += H
        aS = self.even(Zb[:, o:o + H]); o += H
        omega = 2 * np.pi / Zb[:, o]
        return p1, c0, states, mS, aS, omega

    def phase(self, p1):
        F = np.fft.fft(p1, axis=-1)
        return (F[..., 1] - F[..., -1]) / (2j * self.N)

    def residual(self, Zb):
        H, K, L = self.layout()
        p1, c0, states, mS, aS, omega = self.unpack_ms(Zb)
        blocks = []
        P, M, A, C = self.centre_series(p1, c0, omega)
        s = np.stack([self.eval_series(S, self.x0) for S in (P, M, A, C)])
        s = self.integrate_log(s, self.x0, self.nodes[0], self.log_steps, omega)
        blocks.append(s - states[0])
        for i in range(K - 1):
            xa, xb = self.nodes[i], self.nodes[i + 1]
            s = self.seg(states[i], xa, xb, omega)
            blocks.append(s - states[i + 1])
        P, M, A, C = self.ssh_series(mS, aS, omega)
        s = np.stack([self.eval_series(S, self.u0) for S in (P, M, A, C)])
        xa = 1 - self.u0
        s = self.seg(s, xa, self.nodes[-1], omega)
        blocks.append(s - states[-1])
        mis = np.concatenate([np.concatenate([b[0, :, :H], b[1, :, :H], b[2, :, :H], b[3, :, :H]], axis=1) for b in blocks], axis=1)
        return np.concatenate([mis, self.phase(p1)[:, None]], axis=1)

    jac_eps = 1e-5           # relative step of the finite differences
    jac_central = True       # forward differences at 1e-7 carry 3e-4 of truncation (F'' ~ 1e4) and Im noise 1e-13 / h

    def jacobian(self, z, eps=None, central=None):
        """Block-structured Jacobian: each segment is integrated only with the perturbations of its own starting data
        (plus Delta). Finite differences with a real step; the residual is analytic, so this is the complex Jacobian."""
        eps = self.jac_eps if eps is None else eps
        central = self.jac_central if central is None else central
        H, K, L = self.layout()
        N = self.N
        F0 = self.residual(z[None, :])[0]
        J = np.zeros((L, L), complex)
        D = z[-1]; hD = eps * max(1.0, abs(D))
        blk = 4 * H
        o_c = 0
        o_nodes = 2 * H
        o_s = 2 * H + 4 * H * K
        o_D = L - 1

        def rows(s):
            return np.concatenate([s[0, :, :H], s[1, :, :H], s[2, :, :H], s[3, :, :H]], axis=1)

        def batch_from(base_vec, nfree, sgn):
            B = 1 + nfree + 1
            X = np.repeat(base_vec[None, :], B, axis=0)
            h = eps * np.maximum(1.0, np.abs(base_vec))
            X[1:1 + nfree] += sgn * np.diag(h)
            om = np.full(B, 2 * np.pi / D, dtype=complex); om[-1] = 2 * np.pi / (D + sgn * hD)
            return X, h, om

        def derivs(run, base_vec, nfree):
            """d(rows)/d(base_vec) as a (rows, nfree) matrix and d(rows)/dDelta; run(X, om) returns the rows of the end state."""
            X, h, om = batch_from(base_vec, nfree, 1)
            Rp = run(X, om)
            if not central:
                d = Rp - Rp[0:1]
                return (d[1:1 + nfree] / h[:, None]).T, d[-1] / hD
            X, _, om = batch_from(base_vec, nfree, -1)
            Rm = run(X, om)
            return ((Rp[1:1 + nfree] - Rm[1:1 + nfree]) / (2 * h[:, None])).T, (Rp[-1] - Rm[-1]) / (2 * hD)

        def run_c(X, om):
            p1 = self.odd(X[:, :H]); c0 = self.even(X[:, H:])
            P, M, A, C = self.centre_series(p1, c0, om)
            s = np.stack([self.eval_series(S_, self.x0) for S_ in (P, M, A, C)])
            return rows(self.integrate_log(s, self.x0, self.nodes[0], self.log_steps, om))

        dJ, dD = derivs(run_c, z[o_c:o_c + 2 * H], 2 * H)
        J[0:blk, o_c:o_c + 2 * H] = dJ
        J[0:blk, o_D] += dD
        J[0:blk, o_nodes:o_nodes + 4 * H] -= np.eye(4 * H)
        for i in range(K - 1):
            oi = o_nodes + 4 * H * i

            def run_i(X, om, i=i):
                st = np.stack([self.odd(X[:, :H]), self.odd(X[:, H:2 * H]), self.even(X[:, 2 * H:3 * H]), self.even(X[:, 3 * H:])])
                return rows(self.seg(st, self.nodes[i], self.nodes[i + 1], om))

            dJ, dD = derivs(run_i, z[oi:oi + 4 * H], 4 * H)
            r0 = blk * (i + 1)
            J[r0:r0 + blk, oi:oi + 4 * H] = dJ
            J[r0:r0 + blk, o_D] += dD
            J[r0:r0 + blk, oi + 4 * H:oi + 8 * H] -= np.eye(4 * H)

        def run_s(X, om):
            mS = self.odd(X[:, :H]); aS = self.even(X[:, H:])
            P, M, A, C = self.ssh_series(mS, aS, om)
            s = np.stack([self.eval_series(S_, self.u0) for S_ in (P, M, A, C)])
            return rows(self.seg(s, 1 - self.u0, self.nodes[-1], om))

        dJ, dD = derivs(run_s, z[o_s:o_s + 2 * H], 2 * H)
        r0 = blk * K
        J[r0:r0 + blk, o_s:o_s + 2 * H] = dJ
        J[r0:r0 + blk, o_D] += dD
        J[r0:r0 + blk, o_nodes + 4 * H * (K - 1):o_nodes + 4 * H * K] -= np.eye(4 * H)
        # phase row: (F_1 - F_{-1}) / 2iN of the odd extension is linear in the half samples
        Fe = np.fft.fft(self.odd(np.eye(H)), axis=-1)
        J[-1, o_c:o_c + H] = (Fe[:, 1] - Fe[:, -1]) / (2j * N)
        return F0, J


class Shifted:
    """S with the constant F0 removed from its residual. F0 is the residual of a real state that Newton could not
    reduce below its floor (the nearly singular directions of J); the shifted system has that state as an exact root,
    and the complex problem is a small analytic perturbation of it, so Newton is no longer stopped by the floor."""

    def __init__(self, S, F0):
        self.S, self.F0 = S, F0

    def residual(self, Zb):
        return self.S.residual(Zb) - self.F0

    def jacobian(self, z):
        F, J = self.S.jacobian(z)
        return F - self.F0, J


def newton_floor(S, z, maxit=12, drop=10.0, verbose=True, floor_from=np.inf, cut=None, project=None):
    """Newton for any solver with residual(Zb) and jacobian(z) (dss.py's DSSMulti or DSSMultiC), on the dtype of z.
    The floor rule: a step that cuts max|F| by less than `drop` ends the solve; it applies only once max|F| is below
    `floor_from`, so that a continuation can take slow steps far from the solution. `cut` drops the singular values of J
    below cut * (the largest) from the step (the pseudo-inverse; None keeps all down to machine precision).
    `project` maps every iterate (and the start) back onto a subspace, e.g. the real states at real D, where the weak
    directions of J would otherwise carry the noise off the real axis.
    Returns z, history [(max|F|, Delta)], status in {"floor", "maxit", "nan"}."""
    if project is not None:
        z = project(z)
    F, J = S.jacobian(z)
    nF = float(np.max(np.abs(F)))
    hist = [(nF, z[-1])]
    if verbose:
        print(f"  it  0  max|F| = {nF:.3e}  Delta = {z[-1]!r}", flush=True)
    for it in range(1, maxit + 1):
        dz = np.linalg.lstsq(J, -F, rcond=cut)[0]
        t = 1.0
        for _ in range(8):
            zt = z + t * dz
            if project is not None:
                zt = project(zt)
            nFt = float(np.max(np.abs(S.residual(zt[None, :])[0])))
            if nFt < nF:
                break
            t *= 0.5
        if not np.isfinite(nFt):
            return z, hist, "nan"
        if verbose:
            print(f"  it {it:2d}  max|F| = {nFt:.3e}  Delta = {zt[-1]!r}  (step {t:g})", flush=True)
        if nFt >= nF:
            return z, hist, "floor"
        hist.append((nFt, zt[-1]))
        z, nF_old, nF = zt, nF, nFt
        if nF < floor_from and nF > nF_old / drop:
            return z, hist, "floor"
        F, J = S.jacobian(z)
    return z, hist, "maxit"
