"""Second, independent implementation of the echoing solution as a power series at the centre (#361).

Equations, gauges and unknown counts: proof/series_second.md, section 1. In ξ = x/√n, with ε = 1/n,
y = p - m (odd in ξ), σ = √n (p + m) (even), c (even), η = n (b - 1):

    L y = c σ + ε [c ξ σ_ξ + (G - c) σ],  L σ = c ξ y_ξ + (G - c) y,  G = ξ c_ξ = (1-ε) c η,
    ε ξ η_ξ = (1 + ε η) [ (y² + ε σ²)/2 - (1-ε) η ],  L = ξ² ∂_ξ + ω ξ ∂_θ.

Series y = Σ a_j ξ^(2j+1), σ = Σ s_j ξ^(2j+2), c = Σ g_j ξ^(2j), η = Σ h_m ξ^(2m). Real basis in θ (odd: cos μθ, sin μθ
for μ = 1, 3, .., M; even: 1, cos νθ, sin νθ for ν = 2, .., M+1), products on a grid of N = 4M+8 points and projected
back (Galerkin, every product projected onto the harmonics of its result).

Unknowns: ω, a_0 .. a_J, s_0 .. s_J (the phase gauge removes the cos θ coefficient of a_0), and at finite n also g_0(θ).
Residuals are the series equations of section 1.4 for every order at once, with the tail condition a_(J+1) = 0 at
ε = 0, or the two light-cone conditions at ξ = √ε for finite n. Newton's method on all of them, Jacobian by complex
step (batched, no finite differences).

    python3 series_second.py m1 J                 M = 1 from the stored zero, prints the difference
    python3 series_second.py zero M J [--mutate=...]
"""
import os
import sys
import time

import numpy as np
import scipy.linalg as sla

W_INF = 2 * np.pi / 1.64389375            # ω∞ scale used by the stored starts (inner_np.W0)
MUTATE = None                              # set by --mutate=NAME: r1 | eps | h  (selftest controls)


class Series:
    def __init__(self, M, J, eps=0.0, mutate=None, scale=1.0, c0const=False):
        # scale = λ: the unknowns are a_j λ^(2j+1), s_j λ^(2j+2) and c/λ (the symmetry of 1.3: ξ → λξ, c → c/λ). With
        # λ² near the radius of convergence R_ξ² the unknowns stay of order one at large J. Delta does not depend on it.
        self.lam = float(scale)
        self.M, self.J, self.eps = M, J, float(eps)
        self.finite = eps != 0.0
        # c0const: c(0, θ) = 1/λ for every θ (no unknown g_0, no condition c(ξ_1) = 1): a restriction, not a gauge
        self.free_c0 = self.finite and not c0const
        self.mut = mutate if mutate is not None else MUTATE
        self.mu = np.arange(1, M + 1, 2)
        self.nu = np.arange(2, M + 2, 2)
        self.Mo = 2 * len(self.mu)                 # = M + 1
        self.Me = 1 + 2 * len(self.nu)             # = M + 2
        self.N = 4 * M + 8
        th = 2 * np.pi * np.arange(self.N) / self.N
        self.th = th
        Eo = np.empty((self.N, self.Mo))
        Eo[:, 0::2] = np.cos(np.outer(th, self.mu))
        Eo[:, 1::2] = np.sin(np.outer(th, self.mu))
        Ee = np.empty((self.N, self.Me))
        Ee[:, 0] = 1.0
        Ee[:, 1::2] = np.cos(np.outer(th, self.nu))
        Ee[:, 2::2] = np.sin(np.outer(th, self.nu))
        self.EoT, self.EeT = Eo.T.copy(), Ee.T.copy()          # coefficient -> grid is  c @ E^T
        self.Po = (2.0 / self.N) * Eo                           # grid -> coefficient is  f @ P
        Pe = (2.0 / self.N) * Ee
        Pe[:, 0] = 1.0 / self.N
        self.Pe = Pe
        self.mu_rep = np.repeat(self.mu, 2).astype(float)
        self.nblk = 2 * (J + 1)
        # layout of the unknown vector
        self.nv = 1 + (self.Me if self.free_c0 else 0) + (self.Mo - 1) + J * self.Mo + (J + 1) * self.Mo
        self.nr_ser = 2 * (J + 1) * self.Mo
        self.nr = self.nr_ser + (self.Me if self.free_c0 else 0)
        assert self.nr == self.nv, (self.nr, self.nv)

    # ---- helpers on coefficient arrays (…, Mo)
    def dth(self, f):
        """∂θ of an odd field in coefficient form"""
        out = np.empty_like(f)
        out[..., 0::2] = self.mu * f[..., 1::2]
        out[..., 1::2] = -self.mu * f[..., 0::2]
        return out

    # ---- unknown vector layout
    def unpack(self, V):
        K = V.shape[0]
        J, Mo, Me = self.J, self.Mo, self.Me
        i = 0
        w = V[:, i]; i += 1
        g0 = None
        if self.free_c0:
            g0 = V[:, i:i + Me]; i += Me
        a = np.zeros((K, J + 2, Mo), dtype=V.dtype)          # a_0 .. a_J, a_(J+1) = 0
        a[:, 0, 1:] = V[:, i:i + Mo - 1]; i += Mo - 1          # cos θ coefficient of a_0 is 0 (phase gauge)
        a[:, 1:J + 1, :] = V[:, i:i + J * Mo].reshape(K, J, Mo); i += J * Mo
        s = V[:, i:i + (J + 1) * Mo].reshape(K, J + 1, Mo); i += (J + 1) * Mo
        return w, g0, a, s

    def pack(self, w, g0, a, s):
        K = np.shape(a)[0]
        parts = [np.asarray(w).reshape(K, 1)]
        if self.free_c0:
            parts.append(g0)
        parts += [a[:, 0, 1:], a[:, 1:self.J + 1, :].reshape(K, -1), s.reshape(K, -1)]
        return np.concatenate(parts, axis=1)

    # ---- series products
    @staticmethod
    def conv(X, Y, L):
        """Z[:, m] = Σ_{i<=m} X[:, i] Y[:, m-i] for m < L (grid arrays (K, ·, N))"""
        Z = np.zeros((X.shape[0], L, X.shape[2]), dtype=np.result_type(X, Y))
        for i in range(L):
            Z[:, i:L] += X[:, i:i + 1] * Y[:, :L - i]
        return Z

    def gh(self, a, s, g0):
        """g_0..g_(J+1), h_1..h_(J+1) (coefficients) from the a, s coefficients; (K, ·, Me)"""
        J, eps = self.J, self.eps
        K = a.shape[0]
        L = J + 2
        ag = a @ self.EoT                                    # (K, J+2, N)
        sg = s @ self.EoT
        # Q_m = ½ Σ_{i+k=m-1} a_i a_k + (ε/2) Σ_{i+k=m-2} s_i s_k   (m = 1..J+1), projected on the even space
        aa = self.conv(ag[:, :L - 1], ag[:, :L - 1], L - 1)            # index m-1
        Qg = np.zeros((K, L, self.N), dtype=aa.dtype)
        Qg[:, 1:L] = (0.5 if self.mut != "h" else 0.4) * aa
        if eps != 0.0:
            ss = self.conv(sg[:, :L - 2], sg[:, :L - 2], L - 2)        # index m-2
            Qg[:, 2:L] += 0.5 * eps * ss
        Q = Qg @ self.Pe                                      # (K, L, Me); Q[:,0] = 0
        h = np.zeros((K, L, self.Me), dtype=Q.dtype)
        hg = np.zeros((K, L, self.N), dtype=Q.dtype)
        Qg = Q @ self.EeT
        g = np.zeros((K, L, self.Me), dtype=Q.dtype)
        gg = np.zeros((K, L, self.N), dtype=Q.dtype)
        if self.free_c0:
            g[:, 0] = g0
        else:
            g[:, 0, 0] = 1.0 / self.lam
        gg[:, 0] = g[:, 0] @ self.EeT
        for m in range(1, L):
            if eps == 0.0:
                hm = Q[:, m]
            else:
                # (1-ε+2mε) h_m = Q_m + ε P(η Q)_m - ε(1-ε) P(η²)_m ;  η Q and η² start at order 2
                rhs = Q[:, m].copy()
                if m >= 2:
                    ehq = (hg[:, 1:m] * Qg[:, m - 1:0:-1]).sum(axis=1)
                    ehh = (hg[:, 1:m] * hg[:, m - 1:0:-1]).sum(axis=1)
                    rhs = rhs + eps * ((ehq - (1 - eps) * ehh) @ self.Pe)
                hm = rhs / (1 - eps + 2 * m * eps)
            h[:, m] = hm
            hg[:, m] = hm @ self.EeT
            # 2m g_m = (1-ε) P Σ_{i=0}^{m-1} g_i h_(m-i)
            sm = (gg[:, 0:m] * hg[:, m:0:-1]).sum(axis=1)
            g[:, m] = (1 - eps) * (sm @ self.Pe) / (2 * m)
            gg[:, m] = g[:, m] @ self.EeT
        return g, gg, h

    def residual(self, V):
        J, eps, Mo = self.J, self.eps, self.Mo
        w, g0, a, s = self.unpack(V)
        K = V.shape[0]
        g, gg, h = self.gh(a, s, g0)
        ag = a @ self.EoT
        sg = s @ self.EoT
        wcol = w[:, None, None]
        jj = np.arange(J + 1)
        # first line:  (2j+1) a_j + ω a_j' = (1+ε(2j+1)) P Σ_{i<=j} g_i s_(j-i)
        cs = self.conv(gg[:, :J + 1], sg, J + 1) @ self.Po
        c1 = 2 * jj + (2 if self.mut == "r1" else 1)
        e1 = (1 + eps * (2 * jj + 1)) if self.mut != "eps" else np.ones(J + 1)
        R1 = c1[None, :, None] * a[:, :J + 1] + wcol * self.dth(a[:, :J + 1]) - e1[None, :, None] * cs
        # second line:  (2j+2) s_j + ω s_j' = (2j+2) P Σ_{i<=j+1} g_i a_(j+1-i)
        ca = self.conv(gg[:, :J + 2], ag, J + 2)[:, 1:] @ self.Po          # index j+1 -> j
        jj2 = np.arange(J + 1)
        R2 = (2 * jj2 + 2)[None, :, None] * (s - ca) + wcol * self.dth(s)
        parts = [R1.reshape(K, -1), R2.reshape(K, -1)]
        if self.free_c0:
            xi1 = np.sqrt(eps) / self.lam
            pw = xi1 ** (2 * np.arange(J + 2))
            c1 = (g * pw[None, :, None]).sum(axis=1)[..., :]                    # c(ξ1) coefficients (g_0..g_(J+1))
            parts.append(c1 - np.eye(self.Me)[0][None, :] / self.lam)
        return np.concatenate(parts, axis=1)

    def jac(self, v, chunk=48, h=1e-30):
        nv = self.nv
        Jm = np.empty((nv, nv))
        for k0 in range(0, nv, chunk):
            k1 = min(nv, k0 + chunk)
            V = np.tile(v.astype(complex), (k1 - k0, 1))
            V[np.arange(k1 - k0), np.arange(k0, k1)] += 1j * h
            Jm[:, k0:k1] = (self.residual(V).imag / h).T
        return Jm

    def colscale(self, v):
        """one scale per unknown: the largest entry of its block (order j of a or s) in the start vector"""
        w, g0, a, s = self.unpack(v[None, :].astype(complex))
        J = self.J
        ma = np.abs(a[0].real).max(axis=1)[:J + 1]
        ms = np.abs(s[0].real).max(axis=1)
        ma = np.maximum(ma, 1e-3 * ma.max())
        ms = np.maximum(ms, 1e-3 * ms.max())
        A = np.repeat(ma[:, None], self.Mo, axis=1)
        Sm = np.repeat(ms[:, None], self.Mo, axis=1)
        parts = [np.array([abs(w[0])])]
        if self.free_c0:
            parts.append(np.ones(self.Me))
        parts += [A[0, 1:], A[1:].reshape(-1), Sm.reshape(-1)]
        return np.concatenate(parts)

    def newton(self, v, maxit=40, tol=1e-12, verbose=True, cs=None, maxrel=0.3, cache=None):
        """Damped Newton on the equilibrated system; the merit is the max of the row-scaled residual.
        cache = {} turns on chord steps: the LU of the scaled Jacobian is kept (also across calls, for a slowly
        moving problem) and rebuilt when a step does not shrink by a factor 2."""
        hist = []
        if cache is not None and "cs" in cache:
            cs = cache["cs"]
        cs = self.colscale(v) if cs is None else cs
        r = self.residual(v[None, :].astype(complex)).real[0]
        rs = cache.get("rs") if cache is not None else None
        lu = cache.get("lu") if cache is not None else None
        fresh = lu is None
        for it in range(maxit):
            if lu is None or (not fresh and cache is None):
                lu = None
            if lu is None:
                Jm = self.jac(v)
                Js = Jm * cs[None, :]
                if rs is None or cache is None:
                    rs = 1.0 / np.maximum(np.abs(Js).max(axis=1), 1e-300)
                lu = sla.lu_factor(Js * rs[:, None])
                fresh = True
                if cache is not None:
                    cache.update(lu=lu, rs=rs, cs=cs)
            else:
                fresh = False
            dz = -sla.lu_solve(lu, r * rs)                              # in scaled unknowns z = v / cs
            dx = cs * dz
            lam = 1.0
            nr0 = np.abs(rs * r).max()
            rel_w = abs(dx[0] / v[0])
            if rel_w > maxrel:
                lam = maxrel / rel_w
            while True:
                vn = v + lam * dx
                rn = self.residual(vn[None, :].astype(complex)).real[0]
                if np.abs(rs * rn).max() < nr0 or lam < 1e-6:
                    break
                lam /= 2
            v, r = vn, rn
            step = np.abs(lam * dz).max()
            hist.append((np.abs(rs * r).max(), step, lam))
            if verbose:
                print(f"  it {it}: |R|scaled {hist[-1][0]:.3e}  step {step:.3e}  lam {lam:.3g}  "
                      f"w/winf {v[0]/W_INF:.9f}{'' if fresh else ' (chord)'}", flush=True)
            if step < tol:
                break
            if cache is not None and not fresh and len(hist) >= 2 and step > 0.5 * hist[-2][1]:
                lu = None                                                # the old Jacobian no longer pays
                if "lu" in cache:
                    cache.pop("lu")
        return v, r, hist

    # ---- starts by the explicit recursion (ε = 0, g_0 = 1)
    def forward(self, F, omega, a_have=None, s_have=None):
        """Explicit recursion of the two series lines from a_0 (physical F = [A, B3, C3, ...]) and ω, or continued
        from known blocks a_have (orders 0..Jp), s_have (orders 0..Jp-1)."""
        J, Mo = self.J, self.Mo
        assert not self.finite
        a = np.zeros((1, J + 2, Mo)); s = np.zeros((1, J + 1, Mo))
        if a_have is None:
            a0 = np.zeros(Mo)
            a0[1] = 2 * F[0]                                    # sin θ
            for i, k in enumerate(range(1, len(self.mu))):
                a0[2 * k + 1] = 2 * F[1 + 2 * i]               # B sin νθ
                a0[2 * k] = 2 * F[2 + 2 * i]                   # C cos νθ
            a[0, 0] = a0 * self.lam
            js = 0
        else:
            na, ns = a_have.shape[0], s_have.shape[0]
            a[0, :na] = a_have; s[0, :ns] = s_have
            js = ns
            if na > ns + 1:
                js = na - 1
            elif na == ns:                  # a solved vector: a_(Jp+1) was the tail 0, recompute it from s_Jp
                js = ns - 1
        for j in range(js, J + 1):
            g, gg, h = self.gh(a, s, None)
            ag = a @ self.EoT; sg = s @ self.EoT
            tmp = np.zeros(Mo)
            for i in range(1, j + 1):
                tmp += (gg[0, i] * sg[0, j - i]) @ self.Po
            s[0, j] = (2 * j + 1) * a[0, j] + omega * self.dth(a[0, j]) - tmp
            if j == J:
                break
            sg = s @ self.EoT
            tmp = np.zeros(Mo)
            for i in range(1, j + 2):
                tmp += (gg[0, i] * ag[0, j + 1 - i]) @ self.Po
            a[0, j + 1] = s[0, j] + omega * self.dth(s[0, j]) / (2 * j + 2) - tmp
        return self.pack(np.array([omega]), None, a, s)[0]

    def blocks(self, v):
        w, g0, a, s = self.unpack(v[None, :])
        return w[0], a[0, :self.J + 1], s[0]

    def physical(self, v):
        w, g0, a, s = self.unpack(v[None, :])
        a0 = a[0, 0] / self.lam
        F = [a0[1] / 2]
        for k in range(1, len(self.mu)):
            F += [a0[2 * k + 1] / 2, a0[2 * k] / 2]
        return w[0], np.array(F)


def lift(Sinf, v, eps, J=None, M=None):
    """Start vector of the finite-n model (same M, J) from a D = infinity vector: g_0 = 1 - ε F²(θ) (LARGE_D.md), the
    other unknowns as they are"""
    S = Series(Sinf.M, Sinf.J, eps, scale=Sinf.lam)
    w, a, s = Sinf.blocks(v)
    F = a[0] @ S.EoT / 2 / S.lam
    g0 = ((1 - eps * F**2) @ S.Pe) / S.lam
    return S, S.pack(np.array([w]), g0[None, :], np.concatenate([a, np.zeros((1, S.Mo))])[None], s[None])[0]


STARTS = {      # from solver/proof/certify_M.py START: [A, ω/ω∞, B3, C3, B5, C5, ...]
    1: [2.5421480475, 0.7769940136],
    3: [2.7264758856199967, 1.0156030948470995, 0.14441947847113112, 0.011087425888287268],
    5: [2.718579189229888, 0.9992284031945021, 0.1492035749173264, 0.01471905249087869, 0.008405346906375517,
        0.0014703451817031647],
    7: [2.719236758, 1.000025616, 0.1489781885, 0.01477082589, 0.008424258841, 0.001511206903,
        0.00047421005233162084, 0.00012168208161603022],
    9: [2.71923774123696, 1.00002556319904, 0.148980081765815, 0.0147709109019162, 0.00842441670924801,
        0.00151122567855478, 0.000474221876922253, 0.000121684325435764, 0.0000265404131870127,
        0.00000893856359099625],
}


def start_for(M, prev=None):
    """[A, wf, B3, C3, ...] for M harmonics: the stored one, or the previous solution plus F_M = F_{M-2}^2 / F_{M-4}"""
    if M in STARTS:
        return list(STARTS[M])
    x = list(prev)
    z = lambda k: complex(x[2 + 2 * ((k - 3) // 2) + 1], -x[2 + 2 * ((k - 3) // 2)]) if k >= 3 else complex(0, -x[0])
    k = M
    zn = z(k - 2) ** 2 / z(k - 4) if k >= 5 else z(k - 2) ** 2 / complex(0, -x[0])
    return x + [-zn.imag, zn.real]


def run_chain(Ms, J0, Jmax, dJ, tol, out, first=None, verbose=True, save=None):
    """For each M: start from the stored zero (or the previous M), J = J0, J0+dJ, .., until Delta changes by less
    than tol over two steps. Appends rows to the csv at `out`."""
    prev = None
    rows = []
    for M in Ms:
        x0 = first if (first is not None and M == Ms[0]) else start_for(M, prev)
        F = [x0[0]] + list(x0[2:])
        w = x0[1] * W_INF
        J = J0 + M
        S = Series(M, J)
        v = S.forward(F, w)
        t0 = time.time()
        hist_D = []
        while True:
            v, r, h = S.newton(v, verbose=False)
            ww, Fv = S.physical(v)
            Dl = 2 * np.pi / ww
            hist_D.append(Dl)
            row = dict(M=M, J=J, A=Fv[0], wf=ww / W_INF, Delta=Dl, nit=len(h), res=h[-1][0], step=h[-1][1],
                       secs=time.time() - t0, F=" ".join(f"{q:.17g}" for q in Fv[1:]))
            rows.append(row)
            if verbose:
                print(f"M {M} J {J} nit {len(h)} step {row['step']:.1e} A {Fv[0]:.13f} wf {row['wf']:.13f} Delta {Dl:.14f} "
                      f"t {row['secs']:.0f}s", flush=True)
            with open(out, "a") as f:
                f.write(",".join(str(row[k]) for k in ("M", "J", "A", "wf", "Delta", "nit", "res", "step", "secs", "F")) + "\n")
            if (len(hist_D) >= 3 and abs(hist_D[-1] - hist_D[-2]) < tol and abs(hist_D[-2] - hist_D[-3]) < tol) or J >= Jmax:
                break
            wp, a, s = S.blocks(v)
            J += dJ
            S = Series(M, J)
            v = S.forward(None, wp, a_have=a, s_have=s)
        prev = [Fv[0], ww / W_INF] + list(Fv[1:])
        if save:
            np.save(os.path.join(save, f"inf_M{M}_J{J}.npy"), v)
    return rows


def rescale(v, M, lam_from, lam_to):
    """A D = infinity vector in the units lam_from, in the units lam_to: a_j -> a_j r^(2j+1), s_j -> s_j r^(2j+2)"""
    Jf = round((len(v) - 1 - M) / (2 * (M + 1)) - 0.5)
    S = Series(M, Jf, scale=lam_from)
    w, a, s = S.blocks(v)
    r = lam_to / lam_from
    a = a * (r ** (2 * np.arange(Jf + 1) + 1))[:, None]
    s = s * (r ** (2 * np.arange(Jf + 1) + 2))[:, None]
    St = Series(M, Jf, scale=lam_to)
    return St.pack(np.array([w]), None, np.concatenate([a, np.zeros((1, S.Mo))])[None], s[None])[0]


def inf_at_J(M, J, state_file, verbose=False, lam=1.0):
    """D = infinity solution at (M, J), continued from the blocks of a saved vector (saved with lam = 1)"""
    v0 = np.load(state_file)
    if lam != 1.0:
        v0 = rescale(v0, M, 1.0, lam)
    Jf = (len(v0) - 1 - (M + 1) + 1) // (2 * (M + 1)) - 1 + 0       # nv = 1 + M + (J)(M+1) + (J+1)(M+1)
    Jf = round((len(v0) - 1 - M) / (2 * (M + 1)) - 0.5)
    Sf = Series(M, Jf, scale=lam)
    assert Sf.nv == len(v0), (Sf.nv, len(v0))
    w, a, s = Sf.blocks(v0)
    if J > Jf + 16:                          # ramp in J: the explicit recursion past the solved orders grows like j!
        Jc, vc = Jf, v0
        while Jc < J:
            Jn = min(J, Jc + 12)
            Sc = Series(M, Jc, scale=lam)
            wc, ac, sc = Sc.blocks(vc)
            Sn = Series(M, Jn, scale=lam)
            vn = Sn.forward(None, wc, a_have=ac, s_have=sc)
            vc, r, h = Sn.newton(vn, verbose=verbose)
            Jc = Jn
        return Sn, vc, h
    S = Series(M, J, scale=lam)
    k = min(J, Jf)
    v = S.forward(None, w, a_have=a[:k], s_have=s[:k - 1]) if J != Jf else v0
    v, r, h = S.newton(v, verbose=verbose)
    return S, v, h


def radius2(S, v, tail=8):
    """geometric-mean ratio |a_j| / |a_(j+1)| over the last orders: the estimate of R_xi^2 (radius of the series in xi)"""
    w, a, s = S.blocks(v)
    r = np.abs(a).max(axis=1)
    j1 = S.J - 2
    j0 = max(2, j1 - tail)
    return (r[j0] / r[j1]) ** (1.0 / (j1 - j0))


def radius2_mid(S, v, half=4):
    """the same ratio, from the orders around J/2 (the last orders are bent by the tail condition)"""
    w, a, s = S.blocks(v)
    r = np.abs(a).max(axis=1)
    jc = S.J // 2
    return (r[jc - half] / r[jc + half]) ** (1.0 / (2 * half))


def finite_scan(M, J, Ds, state_file, out, verbose=True, lam=1.0, chord=False):
    S0, v0, h0 = inf_at_J(M, J, state_file, lam=lam)
    R2inf = radius2(S0, v0) * S0.lam**2
    rows = [("inf", M, J, 2 * np.pi / v0[0], len(h0), h0[-1][0], R2inf)]
    S, v = S0, v0
    first = True
    cache = {} if chord else None
    for D in Ds:
        eps = 1.0 / (D - 2)
        if first:
            S, v = lift(S0, v0, eps)
            first = False
        else:
            S = Series(M, J, eps, scale=lam)
        t0 = time.time()
        v, r, h = S.newton(v, verbose=False, cache=cache)
        Dl = 2 * np.pi / v[0]
        R2 = radius2(S, v) * S.lam**2
        row = (D, M, J, Dl, len(h), h[-1][0], R2)
        rows.append(row)
        if verbose:
            print(f"D {D} M {M} J {J} nit {len(h)} step {h[-1][1]:.1e} Delta {Dl:.13f} R2 {R2:.4f} eps/R2 {eps / R2:.3f} "
                  f"t {time.time() - t0:.1f}s", flush=True)
        with open(out, "a") as f:
            f.write(",".join(str(q) for q in row) + f",{eps / R2},{h[-1][1]},{radius2_mid(S, v) * S.lam**2}\n")
    return rows


def solve_staged(M, x0, J0, Jmax, dJ, tol=1e-12):
    """J = J0, J0+dJ, .. from the start x0 = [A, wf, B3, C3, ..]. Returns (ok, last row dict, list of rows) where ok is
    True when Newton converged at every stage and Delta is stable to tol over the last two stages."""
    F = [x0[0]] + list(x0[2:])
    J = J0
    S = Series(M, J)
    v = S.forward(F, x0[1] * W_INF)
    Ds, rows = [], []
    while True:
        try:
            v, r, h = S.newton(v, verbose=False)
        except np.linalg.LinAlgError:
            return False, None, rows
        conv = h[-1][1] < 1e-9
        ww, Fv = S.physical(v)
        if not np.all(np.isfinite(v)) or ww <= 0:
            return False, None, rows
        Ds.append(2 * np.pi / ww)
        rows.append((J, conv, Fv[0], ww / W_INF, Ds[-1]))
        if J >= Jmax:
            break
        wp, a, s = S.blocks(v)
        J += dJ
        S = Series(M, J)
        v = S.forward(None, wp, a_have=a, s_have=s)
    ok = rows[-1][1] and rows[-2][1] and abs(Ds[-1] - Ds[-2]) < tol * 100
    return ok, rows[-1], rows


def basin(M, start, pert, ntrial, seed, J0, Jmax, dJ, out):
    """Newton from starts whose every component is moved by a random factor 1 + pert*u, u in [-1, 1] (and the
    corner starts all +pert and all -pert). Reports where each ends and whether it is the unperturbed zero."""
    x0 = np.array([float(q) for q in start.split(",")]) if start else np.array(STARTS[M])
    ok0, last0, _ = solve_staged(M, list(x0), J0, Jmax, dJ)
    ref = np.array([last0[2], last0[3]])
    rng = np.random.default_rng(seed)
    trials = [("all+", x0 * (1 + pert)), ("all-", x0 * (1 - pert))]
    for k in range(ntrial):
        trials.append((f"rand{k}", x0 * (1 + pert * rng.uniform(-1, 1, size=len(x0)))))
    nsame = ntot = 0
    with open(out, "w") as f:
        f.write("trial,M,pert,start,ok,A,wf,Delta,same,J_last\n")
        for name, x in trials:
            ok, last, rows = solve_staged(M, list(x), J0, Jmax, dJ)
            ntot += 1
            if last is None:
                f.write(f"{name},{M},{pert},{' '.join('%.6g' % q for q in x)},0,,,,0,\n")
                print(name, "fail", flush=True)
                continue
            same = ok and abs(last[2] - ref[0]) < 1e-8 and abs(last[3] - ref[1]) < 1e-8
            nsame += same
            f.write(f"{name},{M},{pert},{' '.join('%.6g' % q for q in x)},{int(ok)},{last[2]:.12f},{last[3]:.12f},"
                    f"{last[4]:.12f},{int(same)},{last[0]}\n")
            print(name, "ok" if ok else "notconv", f"A {last[2]:.9f} wf {last[3]:.9f} same {same}", flush=True)
    print(f"M = {M}: {nsame} of {ntot} starts {pert:.0%} away return to the same zero (reference A {ref[0]:.12f}, wf {ref[1]:.12f})")


def extend_M(S_old, v_old, M_new, J=None):
    """Same J (or a new one), more harmonics: the old blocks are copied, the new harmonics start at zero except the
    first block, where F_(M_new) = F_(M_new-2)^2 / F_(M_new-4) (complex amplitudes)."""
    J = S_old.J if J is None else J
    S = Series(M_new, J)
    w, a, s = S_old.blocks(v_old)
    Jc = min(J, S_old.J)
    an = np.zeros((S.J + 2, S.Mo)); sn = np.zeros((S.J + 1, S.Mo))
    an[:Jc + 1, :S_old.Mo] = a[:Jc + 1]; sn[:Jc + 1, :S_old.Mo] = s[:Jc + 1]

    def amp(k):                              # complex amplitude C - iB of F's harmonic k, from a_0 = 2F
        i = (k - 1) // 2
        return complex(an[0, 2 * i] / 2, -an[0, 2 * i + 1] / 2)
    if M_new >= 5:
        zn = amp(M_new - 2) ** 2 / amp(M_new - 4)
        i = (M_new - 1) // 2
        an[0, 2 * i], an[0, 2 * i + 1] = 2 * zn.real, -2 * zn.imag
    v = S.pack(np.array([w]), None, an[None], sn[None])[0]
    return S, v


def build(Ms, J, state_dir, out):
    """Converge at fixed J for each M, each from the previous M's solution (extend_M); save the vector."""
    first = Ms[0]
    for M in Ms:
        t0 = time.time()
        prev = sorted(f for f in os.listdir(state_dir) if f.startswith(f"inf_M{M}_J"))
        if prev:                              # a saved solution at this M: continue it to J
            S, v, h = inf_at_J(M, J, os.path.join(state_dir, prev[-1]))
        else:
            S, v = extend_M(Sprev, vprev, M, J)
            v, r, h = S.newton(v, verbose=False)
        ww, Fv = S.physical(v)
        row = (M, J, Fv[0], ww / W_INF, 2 * np.pi / ww, len(h), h[-1][0], h[-1][1], time.time() - t0)
        print(f"M {M} J {J} nit {len(h)} step {h[-1][1]:.1e} A {Fv[0]:.13f} wf {ww / W_INF:.13f} Delta {2 * np.pi / ww:.14f} "
              f"t {row[-1]:.0f}s", flush=True)
        with open(out, "a") as f:
            f.write(",".join(str(q) for q in row) + "," + " ".join(f"{q:.17g}" for q in Fv[1:]) + "\n")
        np.save(os.path.join(state_dir, f"inf_M{M}_J{J}.npy"), v)
        Sprev, vprev = S, v


def jtable(M, Js, state_file, out):
    """Delta, A and omega of the D = infinity zero at M harmonics for each J in Js, each from the saved vector"""
    new = not os.path.exists(out)
    with open(out, "a") as f:
        if new:
            f.write("M,J,A,wf,Delta,nit,step\n")
        for J in Js:
            S, v, h = inf_at_J(M, J, state_file)
            ww, Fv = S.physical(v)
            f.write(f"{M},{J},{Fv[0]:.15f},{ww / W_INF:.15f},{2 * np.pi / ww:.15f},{len(h)},{h[-1][1]:.2e}\n")
            print(f"M {M} J {J} Delta {2 * np.pi / ww:.14f} nit {len(h)} step {h[-1][1]:.1e}", flush=True)


def ode_check(S, v, xis, mutate=None):
    """Residuals of the four original equations of LARGE_D.md (p, m, b, c in x = sqrt(n) xi, products pointwise on a
    fine theta grid, no projection) on the series. Returns the largest absolute residual at each xi. At eps = 0 the
    equations are the limit n -> infinity of the original ones, so only the finite-n case is checked here."""
    assert S.finite
    eps = S.eps
    n = 1.0 / eps
    w, g0, a, s = S.unpack(v[None, :])
    w = w[0]
    if mutate == "omega":
        w = w * (1 + 1e-6)
    g, gg, h = S.gh(a, s, g0)
    a, s, g, h = a[0], s[0], g[0], h[0]
    Nf = 256
    th = 2 * np.pi * np.arange(Nf) / Nf
    mu, nu = S.mu, S.nu
    Eo = np.empty((Nf, S.Mo)); Eo[:, 0::2] = np.cos(np.outer(th, mu)); Eo[:, 1::2] = np.sin(np.outer(th, mu))
    Ee = np.empty((Nf, S.Me)); Ee[:, 0] = 1; Ee[:, 1::2] = np.cos(np.outer(th, nu)); Ee[:, 2::2] = np.sin(np.outer(th, nu))
    J = S.J
    out = []
    for xi in xis:
        j = np.arange(J + 1)
        q = xi ** (2 * j)
        y = (a[:J + 1] * (xi * q)[:, None]).sum(0) @ Eo.T
        yx = (a[:J + 1] * ((2 * j + 1) * q)[:, None]).sum(0) @ Eo.T                 # d/dxi
        yt = (S.dth(a[:J + 1]) * (xi * q)[:, None]).sum(0) @ Eo.T
        sg = (s[:J + 1] * (xi ** 2 * q)[:, None]).sum(0) @ Eo.T
        sx = (s[:J + 1] * ((2 * j + 2) * xi ** (2 * j + 1))[:, None]).sum(0) @ Eo.T
        st = (S.dth(s[:J + 1]) * (xi ** 2 * q)[:, None]).sum(0) @ Eo.T
        jg = np.arange(J + 2)
        c = (g[:J + 2] * (xi ** (2 * jg))[:, None]).sum(0) @ Ee.T
        cx = (g[:J + 2] * (2 * jg * xi ** np.maximum(2 * jg - 1, 0))[:, None]).sum(0) @ Ee.T
        jh = np.arange(J + 2)
        et = (h[:J + 2] * (xi ** (2 * jh))[:, None]).sum(0) @ Ee.T
        etx = (h[:J + 2] * (2 * jh * xi ** np.maximum(2 * jh - 1, 0))[:, None]).sum(0) @ Ee.T
        rt = np.sqrt(eps)
        p_ = (y + rt * sg) / 2; m_ = (rt * sg - y) / 2
        px = (yx + rt * sx) / 2; mx = (rt * sx - yx) / 2
        pt = (yt + rt * st) / 2; mt = (rt * st - yt) / 2
        b = 1 + eps * et; bx = eps * etx
        x = xi / rt
        d_dx = lambda f_xi: f_xi * rt                         # d/dx = sqrt(eps) d/dxi
        G = (n - 1) * c * (b - 1)
        Rc = x * d_dx(cx) - G
        Rb = x * d_dx(bx) - b * (p_**2 + m_**2) + (n - 1) * b * (b - 1)
        Rp = x * (x - c) * d_dx(px) + w * x * pt - G * p_ + c * p_ - (n / 2) * c * (p_ + m_)
        Rm = x * (x + c) * d_dx(mx) + w * x * mt + G * m_ - c * m_ + (n / 2) * c * (p_ + m_)
        out.append((xi, [np.abs(R).max() for R in (Rc, Rb, Rp, Rm)], np.abs(p_).max()))
    return out


def odecheck_cmd(M, J, D, state, mutate, thr):
    """Newton at D from the D = infinity state, then the four original equations of LARGE_D.md on the series. Exit 0
    when every residual at xi = 0.05 and at the light cone is below thr, 1 otherwise (--mutate omega: omega * (1 + 1e-6))."""
    Sinf, vinf, _ = inf_at_J(M, J, state)
    S, v = lift(Sinf, vinf, 1.0 / (D - 2))
    v, r, h = S.newton(v, verbose=False)
    worst = 0.0
    for xi, R, pm in ode_check(S, v, [0.05, np.sqrt(S.eps)], mutate=mutate):
        print(f"D {D} M {M} J {J} xi {xi:.4f}: |R_c|,|R_b|,|R_p|,|R_m| = " + " ".join(f"{q:.2e}" for q in R) + f"  (max|p| {pm:.3f})")
        worst = max(worst, max(R))
    print("Delta", 2 * np.pi / v[0], "worst residual", worst, "threshold", thr, "FAIL" if worst >= thr else "ok")
    return int(worst >= thr)


def selftest():
    """Two reproductions with pass thresholds, each of which a --mutate=NAME run must break (exit 1):
    M = 1 at D = infinity against the stored zero (A, w/winf) = (2.5421480475188947, 0.7769940136467028) to 3e-10, and
    M = 11, J = 46, D = 100 against Delta = 1.745026484432823 (hp/data/delta_all.csv) to 1e-6 (M = 11's own error is 3e-8)."""
    bad = 0
    ok, last, rows = solve_staged(1, [2.5421480475, 0.7769940136], 14, 40, 2)
    if last is None:
        print("M = 1: no solution")
        return 1
    dA, dw = last[2] - 2.5421480475188947, last[3] - 0.7769940136467028
    print(f"M = 1, J = {last[0]}: A - A_stored = {dA:.2e}, w/winf - stored = {dw:.2e}")
    bad += not (abs(dA) < 3e-10 and abs(dw) < 3e-10)
    # D = 100: needs the D = infinity state of M = 11 (built here, without saved files)
    S9, v9, _ = _inf_chain(9, 36)
    S, v = extend_M(S9, v9, 11, 46)
    v, r, h = S.newton(v, verbose=False)
    Sinf = S
    S, vf = lift(Sinf, v, 1.0 / 98.0)
    vf, r, h = S.newton(vf, verbose=False)
    D100 = 2 * np.pi / vf[0]
    print(f"M = 11, J = 46, D = 100: Delta - stored = {D100 - 1.745026484432823:.2e}")
    bad += not abs(D100 - 1.745026484432823) < 1e-6
    print("FAIL" if bad else "OK")
    return 1 if bad else 0


def _inf_chain(M, J):
    """D = infinity zero at M harmonics and J, from the stored start with a ramp in J (no saved state needed)"""
    x0 = STARTS[M]
    Jc = 14 + M
    Sx = Series(M, Jc); v = Sx.forward([x0[0]] + list(x0[2:]), x0[1] * W_INF)
    while True:
        v, r, h = Sx.newton(v, verbose=False)
        if Jc >= J:
            return Sx, v, h
        wp, a, s = Sx.blocks(v)
        Jc += 4
        Sx = Series(M, Jc)
        v = Sx.forward(None, wp, a_have=a, s_have=s)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["chain", "finite", "basin", "build", "jtable", "odecheck", "selftest"])
    ap.add_argument("--M", default="1,3")
    ap.add_argument("--J0", type=int, default=14)
    ap.add_argument("--Jmax", type=int, default=80)
    ap.add_argument("--dJ", type=int, default=2)
    ap.add_argument("--tol", type=float, default=1e-12)
    ap.add_argument("--out", default=None)
    ap.add_argument("--save", default=None)
    ap.add_argument("--D", default="1000,250,100")
    ap.add_argument("--start", default=None, help="A,wf,B3,C3,.. for the first M of chain")
    ap.add_argument("--Js", default="10,14,18,22,26,30,34,38,42,46,50,54,58")
    ap.add_argument("--lam", type=float, default=1.0)
    ap.add_argument("--chord", type=int, default=0)
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--thr", type=float, default=1e-10)
    ap.add_argument("--ntrial", type=int, default=20)
    ap.add_argument("--pert", type=float, default=0.1)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--state", default=None)
    a = ap.parse_args()
    Ms = [int(q) for q in a.M.split(",")]
    if a.cmd == "finite":
        if not os.path.exists(a.out):
            with open(a.out, "w") as f:
                f.write("D,M,J,Delta,nit,res,R2,eps_over_R2,step,R2mid\n")
        finite_scan(Ms[0], a.J0, [float(q) for q in a.D.split(",")], a.state, a.out, lam=a.lam, chord=a.chord)
        return
    if a.cmd == "selftest":
        global MUTATE
        MUTATE = a.mutate
        sys.exit(selftest())
    if a.cmd == "odecheck":
        sys.exit(odecheck_cmd(Ms[0], a.J0, float(a.D.split(",")[0]), a.state, a.mutate, a.thr))
    if a.cmd == "jtable":
        jtable(Ms[0], [int(q) for q in a.Js.split(",")], a.state, a.out)
        return
    if a.cmd == "build":
        if not os.path.exists(a.out):
            with open(a.out, "w") as f:
                f.write("M,J,A,wf,Delta,nit,res,step,secs,F\n")
        build(Ms, a.J0, a.save, a.out)
        return
    if a.cmd == "basin":
        basin(Ms[0], a.start, a.pert, a.ntrial, a.seed, a.J0, a.Jmax, a.dJ, a.out)
        return
    if not os.path.exists(a.out):
        with open(a.out, "w") as f:
            f.write("M,J,A,wf,Delta,nit,res,step,secs,F\n")
    first = [float(q) for q in a.start.split(",")] if a.start else None
    run_chain(Ms, a.J0, a.Jmax, a.dJ, a.tol, a.out, first=first, save=a.save)


if __name__ == "__main__":
    main()
