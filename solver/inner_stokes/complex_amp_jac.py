"""The tuning's 2 x 2 Jacobian without differences, and what stops the tuning on |x| = 12 (#363, proof/P5_scope.md 7.10).

M = 3: the tuned conditions are r_{+-3}(F_3, F_-3; A) = 0, the demixed harmonics +-3 of the jump at the matching radius r1
(complex_amp.demixed). F enters only through the formal series at the start of each ray and through the demixing, so the
variation of the inner equations is the linearization of the right-hand side, integrated along the same path with the state.
Two complex tangents (directions e_{F_3} and e_{F_-3}, each scaled by |F|) ride along the state through the series, both
lateral rays, both arcs and the demixing. The start radius, the series length and its truncation are those of the base point
(held fixed in the variation; the exact solution does not depend on them beyond the series' own error).

    python3 complex_amp_jac.py check [--mutate=NAME]         exact Jacobian against central differences at x = 1, 5, 9i
    python3 complex_amp_jac.py rho RAWDIR                     the Jacobian and rho at the stall points of the records
    python3 complex_amp_jac.py walk RAWDIR OUT                continue each stalled path with the exact Jacobian
    python3 complex_amp_jac.py loop ...                       branch-point loops (see the subcommand)
    python3 complex_amp_jac.py arcs WALK.jsonl:K [...]        the root of accepted record K against the arc's radius: exit 1 unless
                                                             0.6 to 0.9 r1 agree and r1 does not (--mutate=full asks r1 to agree too)
Mutations (each drops one term of the variation; check must exit 1): dC (dC S in the variation of D'), dgrav (the variation of
the gravity terms E, cE), demix (the variation of the de-mixing phase), norm (the variation of <F^2> in the normalization),
series (the series start data's variation).
"""
import json
import os
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import inner_np as I   # noqa: E402
import complex_amp as C   # noqa: E402
import complex_amp_late as L   # noqa: E402

M = 3
MUT = set()
NEV = [0]


def series_jvp(m, J, q, dF):
    """complex_amp_late.series_coeffs(full=True) with its variation along dF (a harmonic array, the variation of m.F).
    Returns D, S, G and their variations (each (J + 1, 2L + 1))."""
    L_, k = m.L, m.k
    nk = 2 * L_ + 1
    o, e = m.odd.astype(float), m.even.astype(float)
    ia = np.arange(nk)
    IDX = ia[:, None] + ia[None, :] - L_
    ok = (IDX >= 0) & (IDX < nk)
    Iflat = IDX[ok]

    def fold(P, space):
        out = np.zeros(nk, complex)
        np.add.at(out, Iflat, P[ok])
        return out * space

    def z():
        return np.zeros((J + 2, nk), complex)
    D, S, G, E, CE = z(), z(), z(), z(), z()
    dD, dS, dG, dE, dCE = z(), z(), z(), z(), z()
    D[0], dD[0] = 2 * m.F, (2 * dF if "series" not in MUT else 0 * dF)
    q = complex(q)
    imw = m.imw.astype(complex)
    G[0] = e * (k == 0) * (1.0 + 0j)
    for j in range(J + 1):
        sj = (2 * j + 1) * D[j] + imw * D[j]
        dsj = (2 * j + 1) * dD[j] + imw * dD[j]
        if j >= 1:
            sj = sj - fold(G[1:j + 1].T @ S[j - 1::-1][:j], o)
            dsj = dsj - fold(dG[1:j + 1].T @ S[j - 1::-1][:j] + G[1:j + 1].T @ dS[j - 1::-1][:j], o)
        S[j], dS[j] = sj * o, dsj * o
        mm = j + 1
        em = fold(D[:mm].T @ D[mm - 1::-1][:mm], e)
        dem = fold(dD[:mm].T @ D[mm - 1::-1][:mm] + D[:mm].T @ dD[mm - 1::-1][:mm], e)
        E[mm], dE[mm] = q * em / 2, q * dem / 2
        CE[mm] = fold(G[:mm].T @ E[mm:0:-1][:mm], e)
        dCE[mm] = fold(dG[:mm].T @ E[mm:0:-1][:mm] + G[:mm].T @ dE[mm:0:-1][:mm], e)
        G[mm], dG[mm] = CE[mm] / (2 * mm), dCE[mm] / (2 * mm)
        wts = (2 * np.arange(j, -1, -1))[:, None]
        num = q * ((2 * j + 2) * S[j] + imw * S[j])
        dnum = q * ((2 * j + 2) * dS[j] + imw * dS[j])
        num = num - fold(G[1:j + 2].T @ (D[j::-1][:j + 1] * wts), o)
        dnum = dnum - fold(dG[1:j + 2].T @ (D[j::-1][:j + 1] * wts) + G[1:j + 2].T @ (dD[j::-1][:j + 1] * wts), o)
        num = num - fold(CE[1:j + 2].T @ D[j::-1][:j + 1], o)
        dnum = dnum - fold(dCE[1:j + 2].T @ D[j::-1][:j + 1] + CE[1:j + 2].T @ dD[j::-1][:j + 1], o)
        D[j + 1], dD[j + 1] = num * o / (2 * j + 2), dnum * o / (2 * j + 2)
    return D[:J + 1], S[:J + 1], G[:J + 1], dD[:J + 1], dS[:J + 1], dG[:J + 1]


class JInner(C.CInner):
    """C.CInner with the variation of the right-hand side along nt tangents"""

    def rhs_jvp(self, xi, Y, dY):
        o, e = self.odd, self.even
        mul = self.mul
        D, S, Cc = self.unpack(Y)
        dD, dS, dC = self.unpack(dY)
        dCS = mul(Cc, dS, o) + (0 if "dC" in MUT else mul(dC, S, o))
        dDd = (dCS - self.imw * xi * dD) / (xi * xi)
        CS = mul(Cc, S, o)
        Dd = (CS - self.imw * xi * D) / (xi * xi)
        E = mul(D, D, e) / 2
        dE = mul(dD, D, e)
        cE = mul(Cc, E, e)
        dcE = mul(dC, E, e) + mul(Cc, dE, e)
        if "dgrav" in MUT:
            dcE = mul(dC, E, e)
        r2 = mul(Cc, xi * Dd, o) + mul(cE, D, o) - mul(Cc, D, o)
        dr2 = (mul(dC, xi * Dd, o) + mul(Cc, xi * dDd, o) + mul(dcE, D, o) + mul(cE, dD, o) - mul(dC, D, o) - mul(Cc, dD, o))
        dCd = dcE / xi
        dSd = (dr2 - self.imw * xi * dS) / (xi * xi)
        return self.pack(dDd, dSd, dCd)

    def integrate_aug(self, Z, nt, kind, a, b, par, rtol=1e-12, atol=1e-16):
        n = len(Z) // (nt + 1)

        def g(xi, Z):
            Y = Z[:n]
            out = [self.rhs(xi, Y)] + [self.rhs_jvp(xi, Y, Z[(i + 1) * n:(i + 2) * n]) for i in range(nt)]
            return np.concatenate(out)
        if kind == "ray":
            u = np.exp(1j * par)
            f = lambda t, Z: g(t * u, Z) * u
        else:
            r = par
            f = lambda t, Z: g(r * np.exp(1j * t), Z) * 1j * r * np.exp(1j * t)
        sol = solve_ivp(f, (a, b), Z, method="DOP853", rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.y[:, -1]


ARC_FRAC = 1.0       # the arc's radius over r1 (--arcfrac): the contour of the lateral sums, see jumps_contour


def jac_eval(A, F3, Fm3, r1, wf=1.0, NTH=64, rtol=1e-12, full=False, withA=False):
    """r_{+-3} at the matching radius r1 and the exact Jacobian d(r_3, r_-3)/d(F_3, F_-3).
    Returns (F (2,), Jac (2, 2)); with full=True the rows are r_3, r_-3, r_1; with withA=True a third column d/dA (F_{+-1} = +-A/2i
    vary with A), from which dF/dx = (1/2A) dF/dA."""
    NEV[0] += 1
    w = I.W0 * wf
    Fh = C.Fh_make(A, {3: (F3, Fm3)}, M)
    m = JInner(M, w, Fh)
    dirs = [({3: 1.0}, max(abs(F3), 1e-300)), ({-3: 1.0}, max(abs(Fm3), 1e-300))]      # (harmonic -> weight, scale)
    if withA:
        dirs.append(({1: 1 / 2j, -1: -1 / 2j}, 1.0))
    nt = len(dirs)
    dF = []
    for d, s_ in dirs:
        v = np.zeros_like(m.F)
        for mu, c in d.items():
            v[mu + m.L] = c * s_
        dF.append(v)
    F2 = C.f2mean_arr(m.F)
    r0 = C.r0_adapt(M, w, F2)
    Jn = int(1.2 / (2 * r0 * r0)) + 40
    phi = (np.pi / 2 + I.DELTA) / 2
    sides = {}
    for sgn in (1, -1):
        xi0 = r0 * np.exp(1j * sgn * phi)
        q = xi0 * xi0
        Z0 = None
        for t, dv in enumerate(dF):
            D, S, G, dD, dS, dG = series_jvp(m, Jn, q, dv)
            if t == 0:
                mags = np.abs(D).max(axis=1)
                cut = len(mags)
                run = np.minimum.accumulate(mags)
                bad = np.nonzero((np.arange(len(mags)) > 10) & (mags > 10 * run))[0]
                if len(bad):
                    cut = bad[0] + 1
                jt = int(np.argmin(mags[1:cut])) + 1
                Y0 = m.pack(xi0 * D[:jt].sum(axis=0), q * S[:jt].sum(axis=0), G[:jt].sum(axis=0))
                Z0 = [Y0]
            Z0.append(m.pack(xi0 * dD[:jt].sum(axis=0), q * dS[:jt].sum(axis=0), dG[:jt].sum(axis=0)))
        Z = np.concatenate(Z0)
        ra = ARC_FRAC * r1
        Z = m.integrate_aug(Z, nt, "ray", r0, ra, sgn * phi, rtol)
        Z = m.integrate_aug(Z, nt, "arc", sgn * phi, 0.0, ra, rtol)
        if ra != r1:
            Z = m.integrate_aug(Z, nt, "ray", ra, r1, 0.0, rtol)
        n = len(Z) // (nt + 1)
        sides[sgn] = [m.unpack(Z[i * n:(i + 1) * n])[0] for i in range(nt + 1)]
    Jd = [sides[1][i] - sides[-1][i] for i in range(nt + 1)]          # jump and its variations (harmonic arrays)
    th = 2 * np.pi * np.arange(NTH) / NTH
    kk = np.fft.fftfreq(NTH, 1 / NTH)
    ph = lambda arr: sum(arr[k + m.L] * np.exp(1j * k * th) for k in range(-M, M + 1) if k % 2)
    Fth = sum(v * np.exp(1j * mu * th) for mu, v in Fh.items())

    def Pi_of(F2th):
        return np.fft.ifft(np.where(kk != 0, np.fft.fft(F2th) / NTH / (1j * kk + (kk == 0)), 0)) * NTH / w
    Pi = Pi_of(Fth ** 2)
    ePi = np.exp(-Pi)
    Jth = ph(Jd[0])
    q0 = np.fft.fft(Jth * ePi) / NTH
    sc = np.exp(1 / (2 * r1 * r1)) * r1 ** (-2 * F2)
    pref = lambda nu: r1 ** (2j * nu * w) / (2 * np.pi * abs(I.Kp(1j * nu * w)))
    nus = (3, -3, 1)
    Fv = np.array([q0[nu % NTH] * pref(nu) * sc for nu in nus])
    Jac = np.zeros((3, nt), complex)
    for t, (d, s_) in enumerate(dirs):
        dh = {mu: c * s_ for mu, c in d.items()}
        dFth = sum(c * np.exp(1j * mu * th) for mu, c in dh.items())
        dPi = Pi_of(2 * Fth * dFth) if "demix" not in MUT else 0 * Pi
        dq = np.fft.fft((ph(Jd[t + 1]) - Jth * dPi) * ePi) / NTH
        dF2 = 2 * sum(c * Fh[-mu] for mu, c in dh.items())             # d<F^2> = sum_mu (dF_mu F_-mu + F_mu dF_-mu)
        dsc = sc * (-2 * np.log(r1)) * dF2 if "norm" not in MUT else 0
        for i, nu in enumerate(nus):
            Jac[i, t] = (dq[nu % NTH] * sc + q0[nu % NTH] * dsc) * pref(nu) / s_
    if full:
        return Fv, Jac
    return Fv[:2], Jac[:2]


def fd_jac(A, F3, Fm3, r1, h, central=True):
    """central (or forward) differences of C.demixed at relative step h"""
    def f(p3, pm3):
        r = C.demixed(C.Fh_make(A, {3: (p3, pm3)}, M), M, 1.0, (r1,))[r1]
        return np.array([r[3], r[-3], r[1]])
    p = np.array([F3, Fm3])
    Jf = np.zeros((3, 2), complex)
    for j in range(2):
        d = h * abs(p[j])
        a, b = p.copy(), p.copy()
        a[j] += d
        b[j] -= d
        Jf[:, j] = (f(*a) - f(*b)) / (2 * d)
    return Jf


def records(path):
    """the accepted points of a sector file (complex_amp_rays.read_records: skips a line cut short by a kill)"""
    import complex_amp_rays as R
    return R.read_records(path)


def rec_point(q):
    """(x, A, F_3, F_-3, r1) of a record: u = F_{+-3}/A with A the principal square root, r1 as the tuner chose it"""
    x = complex(*q["x"])
    A = np.sqrt(x)
    return x, A, complex(*q["u"][0]) * A, complex(*q["u"][1]) * A, C.r1_of(x)


def nearest(recs, x):
    return min(recs, key=lambda q: abs(complex(*q["x"]) - x))


def tuned_at_1():
    T = C.Tuner(M, 1.0)
    A = 1.0 + 0j
    v, r, bad = T.tune(A, C.seed_v(A, M), C.R1)
    return 1.0 + 0j, A, v[3][0], v[3][1], C.R1


# ---------------- check: exact Jacobian against central differences
def check(raw, mutate=""):
    """x = 1 (tuned here), 5 (R5K4 sector 0, the end of the ray), 9i (R12K4 sector 1): the exact Jacobian against central
    differences at relative steps 1e-6 and 1e-7. An entry passes when it is within 3 times the two differences' disagreement
    plus 1e-6 of its row's largest entry (the differences have 1e-12/h noise); the exact Jacobian is the one that is right."""
    pts = [("x = 1", tuned_at_1())]
    r5 = records(os.path.join(raw, "R5K4", "sector_R5_K4_0.jsonl"))
    pts.append(("x = 5", rec_point(nearest([q for q in r5 if q["stage"] == "ray"], 5.0 + 0j))))
    r9 = records(os.path.join(raw, "R12K4", "sector_R12_K4_1.jsonl"))
    pts.append(("x = 9i", rec_point(nearest([q for q in r9 if q["stage"] == "ray"], 9j))))
    rows, ok = [], True
    for name, (x, A, F3, Fm3, r1) in pts:
        t0 = time.time()
        Fv, Je = jac_eval(A, F3, Fm3, r1, full=True)
        Ja = fd_jac(A, F3, Fm3, r1, 1e-6)
        Jb = fd_jac(A, F3, Fm3, r1, 1e-7)
        rowmax = np.abs(Je).max(axis=1, keepdims=True)
        tol = 3 * np.abs(Ja - Jb) + 1e-6 * rowmax
        dev = np.abs(Je - Jb)
        good = bool((dev <= tol).all())
        diag = max(abs(Je[i, i] - Jb[i, i]) / abs(Jb[i, i]) for i in (0, 1))
        ok &= good
        print(f"{'PASS' if good else 'FAIL'} {name} (x {x:.4f}): worst |exact - FD|/tol {np.max(dev / tol):.2f}; diagonal entries "
              f"differ by {diag:.1e}; FD h 1e-6 vs 1e-7 differ by {np.max(np.abs(Ja - Jb) / rowmax):.1e} of the row max; "
              f"|J| entries {np.abs(Je[:2]).min():.2e}..{np.abs(Je[:2]).max():.2e}  ({time.time() - t0:.0f} s)", flush=True)
        rows.append((name, x, diag, float(np.max(dev / tol)), good))
    return ok, rows


# ---------------- Newton with the exact Jacobian
def jumps_contour(m, r1, r_arc, r0, rtol=1e-12):
    """C.CInner.jumps2 with the arc at radius r_arc <= r1: ray to r_arc, arc to the real axis, then out along the real axis to r1
    (r_arc = r1 is jumps2). The lateral sums are analytic between the two contours unless a singularity lies between them."""
    phi = (np.pi / 2 + I.DELTA) / 2
    Jn = int(1.2 / (2 * r0 * r0)) + 40
    sides = {}
    for sgn in (1, -1):
        Y, jt, terr = m.series_at(r0 * np.exp(1j * sgn * phi), J=Jn)
        Y = m.integrate(Y, "ray", r0, r_arc, sgn * phi, rtol)
        Y = m.integrate(Y, "arc", sgn * phi, 0.0, r_arc, rtol)
        if r_arc != r1:
            Y = m.integrate(Y, "ray", r_arc, r1, 0.0, rtol)
        sides[sgn] = m.unpack(Y)[0]
    return sides[1] - sides[-1]


def demix3(m, Fh, Jd, r1, wf=1.0, NTH=64):
    """the demixed harmonics (3, -3, 1) of a jump array, as complex_amp.demixed"""
    w = I.W0 * wf
    th = 2 * np.pi * np.arange(NTH) / NTH
    kk = np.fft.fftfreq(NTH, 1 / NTH)
    Fth = sum(v * np.exp(1j * mu * th) for mu, v in Fh.items())
    F2h = np.fft.fft(Fth ** 2) / NTH
    Pi = np.fft.ifft(np.where(kk != 0, F2h / (1j * kk + (kk == 0)), 0)) * NTH / w
    F2 = C.f2mean(Fh)
    Jth = sum(Jd[k + m.L] * np.exp(1j * k * th) for k in range(-M, M + 1) if k % 2)
    q = np.fft.fft(Jth * np.exp(-Pi)) / NTH
    sc = np.exp(1 / (2 * r1 * r1)) * r1 ** (-2 * F2)
    return np.array([q[nu % NTH] * r1 ** (2j * nu * w) * sc / (2 * np.pi * abs(I.Kp(1j * nu * w))) for nu in (3, -3, 1)])


def f_contour(A, p, r1, r_arc, wf=1.0):
    """r_{+-3} (and r_1) with the arc at radius r_arc (see jumps_contour)"""
    NEV[0] += 1
    Fh = C.Fh_make(A, {3: (p[0], p[1])}, M)
    m = C.CInner(M, I.W0 * wf, Fh)
    r0 = C.r0_adapt(M, I.W0 * wf, C.f2mean_arr(m.F))
    return demix3(m, Fh, jumps_contour(m, r1, r_arc, r0), r1, wf)


def f_plain(A, p, r1):
    if ARC_FRAC != 1.0:
        return f_contour(A, p, r1, ARC_FRAC * r1)[:2]
    r = C.demixed(C.Fh_make(A, {3: (p[0], p[1])}, M), M, 1.0, (r1,))[r1]
    return np.array([r[3], r[-3]])


def f_jac(A, p, r1):
    return jac_eval(A, p[0], p[1], r1)


def rho_diag(F, J, p):
    """the tuner's convergence measure (complex_amp.Tuner.solve_level): max_i |F_i| / (|J_ii| |p_i|)"""
    return float(np.max(np.abs(F) / (np.abs(np.diag(J)) * np.abs(p))))


def svd_rel(J, p):
    """singular values of the Jacobian in the relative variable z = p / |p| (strong first) and the right singular vectors"""
    U, S, Vh = np.linalg.svd(J * np.abs(p)[None, :])
    return U, S, Vh


def newton(fj, f, p0, tol=1e-9, maxit=30, cap=0.3, lam_min=1 / 64, log=None, J0=None):
    """damped Newton in the relative variable z = p / |p0| with the exact Jacobian (fj(p) -> F, J; f(p) -> F).
    The step's component along the weak right singular vector is capped at `cap` (relative); a step is accepted when the full
    Newton step at the new point is shorter than at the old one (natural monotonicity), else halved down to lam_min.
    Returns dict(p, F, J, ndz (the relative length of the Newton step at the end), rho (rho_diag), its, ok, why)."""
    log = log or (lambda s: None)
    p = np.array(p0, complex)
    sc = np.abs(p)
    F, J = fj(p)
    hist = []
    for it in range(maxit):
        Jz = J * sc[None, :]
        U, S, Vh = np.linalg.svd(Jz)
        c = -(U.conj().T @ F) / S
        dz = Vh.conj().T @ c
        ndz = float(np.max(np.abs(dz)))
        hist.append(ndz)
        log(f"   it {it}: |F| {np.abs(F).max():.2e} sv {S[0]:.2e} {S[1]:.2e} newton step {ndz:.2e} (strong {abs(c[0]):.1e}, weak {abs(c[1]):.1e}) rho {rho_diag(F, J, p):.1e}")
        if ndz < tol:
            return dict(p=p, F=F, J=J, ndz=ndz, rho=rho_diag(F, J, p), its=it, ok=True, why="", hist=hist)
        cc = c.copy()
        if abs(cc[1]) > cap:
            cc[1] *= cap / abs(cc[1])
        if abs(cc[0]) > 1.0:
            cc[0] /= abs(cc[0])
        step = (Vh.conj().T @ cc) * sc
        lam = 1.0
        while True:
            pn = p + lam * step
            Fn = f(pn)
            ndn = float(np.max(np.abs(-np.linalg.solve(Jz, Fn)))) if np.isfinite(Fn).all() else np.inf
            if ndn < ndz * (1 - lam / 4) or ndn < tol:
                break
            lam /= 2
            if lam < lam_min:
                return dict(p=p, F=F, J=J, ndz=ndz, rho=rho_diag(F, J, p), its=it, ok=False,
                            why=f"damping below {lam_min:g}: the Newton step {ndn:.1e} at the trial against {ndz:.1e}", hist=hist)
        p = pn
        F, J = fj(p)
    return dict(p=p, F=F, J=J, ndz=hist[-1], rho=rho_diag(F, J, p), its=maxit, ok=False, why="no convergence in maxit", hist=hist)


STALLS = {
    "ray -pi/4, x = 7.54 - 7.54i": ("R12K16/sector_R12_K16_14.jsonl", "ray"),
    "arc, x = 10.72 + 5.40i": ("R12K4/sector_R12_K4_0.jsonl", "arc"),
    "arc, x = -6.09 - 10.34i": ("R12K4/sector_R12_K4_2.jsonl", "arc"),
}


def stall_state(raw, name):
    fn, _ = STALLS[name]
    recs = records(os.path.join(raw, fn))
    recs = [q for q in recs if q["rho"] < 1e-8][-12:]       # converged points only, the last twelve
    return recs


def rho_report(raw, name, out):
    """at the last converged point of a stalled path: exact Jacobian, its singular values, rho, the weak direction's curvature
    (the change of J over a relative step of F_3), and the root's response to the matching radius"""
    recs = stall_state(raw, name)
    q = recs[-1]
    x, A, F3, Fm3, r1 = rec_point(q)
    p = np.array([F3, Fm3])
    t0 = time.time()
    F, J = f_jac(A, p, r1)
    U, S, Vh = svd_rel(J, p)
    Jz = J * np.abs(p)[None, :]
    dz = -np.linalg.solve(Jz, F)
    row = dict(name=name, x_re=x.real, x_im=x.imag, r1=r1, absF=float(np.abs(F).max()), rho_diag=rho_diag(F, J, p),
               newton_rel=float(np.abs(dz).max()), sv_strong=float(S[0]), sv_weak=float(S[1]), cond=float(S[0] / S[1]),
               det_abs=float(abs(np.linalg.det(Jz))))
    v_w = Vh.conj().T[:, 1]
    cur = []
    for eps in (1e-8, 1e-7, 1e-6):
        _, J2 = f_jac(A, p + eps * v_w * np.abs(p), r1)
        dJ = (J2 - J) * np.abs(p)[None, :]
        # change of the weak singular direction's response u_w^H Jz v_w and of the strong one over a relative step eps
        cur.append((eps, float(np.linalg.norm(dJ, 2) / eps), float(abs(U[:, 1].conj() @ dJ @ Vh.conj().T[:, 1]) / eps)))
    row["curv"] = cur[1][1]
    row["curv_weak"] = cur[1][2]
    # the basin radius in the relative variable: the weak singular value over the change of the Jacobian's norm per unit step
    row["basin_rel"] = float(S[1] / cur[1][1])
    dr = 1e-4
    Fr = f_plain(A, p, r1 + dr)
    row["dz_per_dr1_1e-4"] = float(np.abs(-np.linalg.solve(Jz, Fr - f_plain(A, p, r1))).max())
    row["sec"] = time.time() - t0
    for k, v in row.items():
        print(f"   {k}: {v}")
    print("   curvature scan (eps, |dJ|/eps, weak-weak entry /eps):", cur, flush=True)
    return row


# ---------------- continuation with the exact Jacobian
VERB = False        # print each Newton iteration of a step (--verbose)
TOL = 1e-8          # the relative length of the Newton step at an accepted point
SJUMP = 0.5


class Prob:
    """the tuning at one x and one matching radius: F and the exact J, and dF/dx kept from the last Jacobian evaluation"""

    def __init__(self, x, r1):
        self.x, self.A, self.r1 = complex(x), np.sqrt(complex(x)), r1
        self.FA = None

    def fj(self, p):
        F, J = jac_eval(self.A, p[0], p[1], self.r1, full=True, withA=True)
        self.FA = J[:2, 2] / (2 * self.A)          # dF/dx at fixed p
        return F[:2], J[:2, :2]

    def f(self, p):
        return f_plain(self.A, p, self.r1)

    def to_p(self, u):
        return np.array(u) * self.A

    def du_dx(self, p, J):
        return du_dx(self, p, J)


class Planted:
    """control: the branch p_k = F0_k + c_k sqrt(x - x_p) as the roots of G_k = (p_k - F0_k)^2 - c_k^2 (x - x_p), with the Newton and
    the continuation code of the inner problem unchanged"""
    F0 = np.array([0.7 + 0.2j, -0.4 + 0.5j])
    c = np.array([0.3 - 0.1j, 0.2 + 0.2j])
    xp = 0.0

    def __init__(self, x, r1=None):
        self.x = complex(x)
        self.FA = -self.c ** 2

    def fj(self, p):
        return (p - self.F0) ** 2 - self.c ** 2 * (self.x - self.xp), np.diag(2 * (p - self.F0))

    def f(self, p):
        return self.fj(p)[0]

    def to_p(self, u):
        return np.array(u)

    def du_dx(self, p, J):
        return -np.linalg.solve(J, self.FA)


def du_dx(prob, p, J):
    """du/dx of u = p / A along the family: dp/dx = -J^-1 dF/dx, du/dx = (dp/dx - p / (2 A^2) * A... ) written out"""
    dp = -np.linalg.solve(J, prob.FA)
    A = prob.A
    return dp / A - p / (2 * A * A * A)


def hermite(h0, h1, x):
    """cubic Hermite extrapolation of the pair u = (u_3, u_-3) through (x0, u0, d0) and (x1, u1, d1)"""
    (x0, u0, d0), (x1, u1, d1) = h0, h1
    D = x1 - x0
    t = (x - x0) / D
    h00, h10, h01, h11 = 2 * t ** 3 - 3 * t ** 2 + 1, t ** 3 - 2 * t ** 2 + t, -2 * t ** 3 + 3 * t ** 2, t ** 3 - t ** 2
    return h00 * u0 + h10 * D * d0 + h01 * u1 + h11 * D * d1


def tune_point(x, guess_u, r1, log=None, cap=0.3, tol=TOL, cls=None):
    pr = (cls or Prob)(x, r1)
    p0 = pr.to_p(guess_u)
    res = newton(pr.fj, pr.f, p0, tol=tol, cap=cap, log=log)
    A = getattr(pr, "A", 1.0)
    res["x"], res["A"], res["u"] = x, A, res["p"] / A
    res["du"] = pr.du_dx(res["p"], res["J"]) if res["ok"] else None
    return res


def read_S(x, u):
    import complex_amp_rays as R
    return R.S_of(x, u)


def predictor(hist, x):
    """Hermite through the last two points when both carry du/dx; else the tangent of the last point; else the quadratic of the history"""
    d = [h for h in hist if h[2] is not None]
    if len(d) >= 2 and d[-1] is hist[-1] and d[-2] is hist[-2]:
        return hermite(d[-2], d[-1], x)
    if d and d[-1] is hist[-1]:
        x1, u1, d1 = d[-1]
        return u1 + (x - x1) * d1
    import complex_amp_rays as R
    uu = R.extrapolate2([(a, {3: tuple(b)}) for a, b, _ in hist], x)[3]
    return np.array(uu)


def walk_path(raw, name, out, dx0=0.03, dxmax=0.25, tmax=3600.0, xend=None, log=print, cap=0.3, r1rule=None, start=None, arc_to=None):
    """continue a stalled path from its last converged records with the exact-Jacobian Newton and a Hermite predictor (du/dx from the
    exact dF/dx): the same geometry as the sector run (a ray in its direction, or the arc of its radius onward), steps halved on a
    failure, up to 9 in a row. r1rule(x, S) -> r1 replaces complex_amp.r1_of."""
    recs = stall_state(raw, name) if start is None else start
    hist = [(complex(*q["x"]), np.array([complex(*q["u"][0]), complex(*q["u"][1])]), None) for q in recs]
    x1, x0 = hist[-1][0], hist[-2][0]
    kind = STALLS[name][1] if name in STALLS else name
    if kind == "ray":
        e = x1 / abs(x1)
        pos = lambda s: x1 + e * s
    else:
        R = abs(x1)
        sg = np.sign(np.angle(x1 / x0))
        pos = lambda s: x1 * np.exp(1j * sg * s / R)
    S_last = complex(*recs[-1]["S"])
    rr = r1rule or (lambda x, S: C.r1_of(x))
    f = open(out, "a")
    c2 = lambda z: [float(z.real), float(z.imag)]
    t0 = time.time()
    # the derivative at the starting point (and a check that the record is a root at this r1)
    r1 = rr(x1, S_last)
    res = tune_point(x1, hist[-1][1], r1, log=log)
    log(f"start x {x1:.4f} r1 {r1}: ok {res['ok']} newton step {res['ndz']:.1e} rho {res['rho']:.1e} its {res['its']}")
    if not res["ok"]:
        log(f"STOP: the starting record is not a root at r1 {r1}: {res['why']}")
        return None
    hist[-1] = (x1, res["u"], res["du"])
    s, dx, halv = 0.0, dx0, 0
    prevS = [(x1, S_last, True)]
    xnow = x1
    while time.time() - t0 < tmax:
        if kind == "ray" and xend is not None and abs(pos(s)) >= xend - 1e-12:
            log(f"reached |x| = {abs(pos(s)):.3f}")
            if arc_to is None:
                break
            # go on along the circle through the end of the ray, towards the angle arc_to
            x1 = hist[-1][0]
            R = abs(x1)
            sg = 1.0 if arc_to > np.angle(x1) else -1.0
            kind, s = "arc", 0.0
            pos = lambda s, x1=x1, R=R, sg=sg: x1 * np.exp(1j * sg * s / R)
            s_end = R * abs(arc_to - np.angle(x1))
            log(f"arc from x {x1:.4f} (|x| {R:.3f}) to angle {arc_to:.4f}: length {s_end:.3f}")
            dx = min(dx, 0.05)
            continue
        if kind == "arc" and arc_to is not None and s >= s_end - 1e-12:
            log(f"reached angle {arc_to:.4f}")
            break
        h = dx
        if kind == "arc" and arc_to is not None:
            h = min(h, s_end - s)
        x = pos(s + h)
        if kind == "ray" and xend is not None and abs(x) > xend:
            x = e * xend
            h = abs(x - x1) - s
        r1 = rr(x, prevS[-1][1])
        u_guess = predictor(hist, x)
        t1 = time.time()
        n0 = NEV[0]
        try:
            res = tune_point(x, u_guess, r1, log=log if VERB else None)
            why = "" if res["ok"] else res["why"]
        except Exception as e_:                      # noqa: BLE001
            res, why = None, repr(e_)[:120]
        S = sp = None
        if res is not None and res["ok"]:
            u = res["u"]
            jump = float(np.max(np.abs(u - u_guess) / np.abs(u_guess)))
            S, sp = read_S(x, u)
            if jump > 3e-3 and len(hist) >= 3:
                why = f"F_3 jumped {jump:.1e} from the prediction"
            elif len(prevS) >= 2 and np.isfinite(S) and sp < 0.3 * abs(S) and all(g for _, _, g in prevS[-2:]):
                (xa, Sa, _), (xb, Sb, _) = prevS[-2:]
                pred = Sb + (Sb - Sa) * (x - xb) / (xb - xa)
                sj = abs(S - pred) / max(abs(Sb), abs(pred - Sb))
                if sj > SJUMP:
                    why = f"S_1 left its extrapolation by {sj:.2f}"
        if why:
            halv += 1
            log(f"   halving at s {s + h:.4f} x {x:.4f} (|x| {abs(x):.3f}): {why} ({halv}); {time.time() - t1:.0f} s")
            f.write(json.dumps(dict(stage="fail", x=c2(x), dx=h, r1=r1, why=why, sec=round(time.time() - t1, 1))) + "\n")
            f.flush()
            dx = h / 2
            if halv > 8:
                log(f"STOP: more than 8 halvings in a row at x {x:.4f}: {why}")
                break
            continue
        halv = 0
        f.write(json.dumps(dict(stage=kind, t=1.0, x=c2(x), r1=r1, u=[c2(u[0]), c2(u[1])], du=[c2(res["du"][0]), c2(res["du"][1])], S=c2(S),
                                spread=float(sp), rho=res["rho"], ndz=res["ndz"], evals=NEV[0] - n0, its=res["its"], dx=h,
                                guess_err=float(np.max(np.abs(u - u_guess) / np.abs(u))), sec=round(time.time() - t1, 1))) + "\n")
        f.flush()
        log(f"   x {x:.4f} (|x| {abs(x):.3f}) dx {h:.3f} r1 {r1}: |S_1| {abs(S):.4g} spread {sp / abs(S):.2g} rho {res['rho']:.1e} newton step {res['ndz']:.1e} "
            f"its {res['its']} predictor error {np.max(np.abs(u - u_guess) / np.abs(u)):.1e}  {time.time() - t1:.0f} s")
        hist.append((x, u, res["du"]))
        hist = hist[-12:]
        prevS = (prevS + [(x, S, sp < 0.3 * abs(S))])[-2:]
        s += h
        xnow = x
        dx = min(dxmax, h * 1.5)
    f.close()
    return abs(xnow), time.time() - t0


# ---------------- the branch-point test: continue the tuned roots once (or twice) around a closed loop
def loop_run(cls, xc, rad, theta0, u0, r1, turns=1, N=24, log=print, out=None, tol=1e-9, max_halv=9, cap=0.3):
    """x(theta) = xc + rad e^{i theta}, theta from theta0 counterclockwise through `turns` turns, from the root u0 at its start.
    Steps of 2 pi / N, halved on a failure (up to max_halv in a row), with the Hermite predictor of the walk. Returns the list of
    the roots at the end of each turn (the start point is solved again first, so that all are roots of the same Newton)."""
    x_of = lambda th: xc + rad * np.exp(1j * th)
    x0 = x_of(theta0)
    res = tune_point(x0, u0, r1, cls=cls, tol=tol, cap=cap)
    if not res["ok"]:
        raise SystemExit(f"FAIL: the start of the loop is not a root: {res['why']}")
    start = res["u"]
    hist = [(x0, res["u"], res["du"])]
    th, dth, halv, ends, nfail = theta0, 2 * np.pi / N, 0, [], 0
    t0 = time.time()
    while len(ends) < turns:
        tgt = theta0 + 2 * np.pi * (len(ends) + 1)
        step = min(dth, tgt - th)
        x = x_of(th + step)
        g = predictor(hist, x)
        t1 = time.time()
        try:
            r = tune_point(x, g, r1, cls=cls, tol=tol, cap=cap)
            why = "" if r["ok"] else r["why"]
        except Exception as e_:                      # noqa: BLE001
            r, why = None, repr(e_)[:120]
        if not why:
            jump = float(np.max(np.abs(r["u"] - g) / np.abs(r["u"])))
            if jump > 3e-3:
                why = f"u jumped {jump:.1e} from its prediction"
        if why:
            halv += 1
            nfail += 1
            log(f"   halving at theta {th + step:.4f}: {why} ({halv}); {time.time() - t1:.0f} s")
            if halv >= max_halv:
                log(f"STOP: more than {max_halv} halvings in a row at theta {th + step:.4f}")
                return dict(closed=False, ends=ends, theta=th, why=why, nfail=nfail)
            dth = step / 2
            continue
        halv = 0
        th += step
        hist = (hist + [(x, r["u"], r["du"])])[-12:]
        if out:
            out.write(json.dumps(dict(theta=th, x=[x.real, x.imag], u=[[z.real, z.imag] for z in r["u"]], rho=r["rho"], ndz=r["ndz"],
                                      its=r["its"], sec=round(time.time() - t1, 1))) + "\n")
            out.flush()
        log(f"   theta {th:.4f} ({th - theta0:.3f} rad), x {x:.4f}: newton step {r['ndz']:.1e} its {r['its']}  {time.time() - t1:.0f} s")
        dth = min(2 * np.pi / N, step * 1.5)
        if abs(th - tgt) < 1e-12:
            ends.append(r["u"])
            d = float(np.max(np.abs(r["u"] - start) / np.abs(start)))
            log(f"   END OF TURN {len(ends)}: u {r['u']}, relative distance from the start {d:.2e}")
    return dict(closed=True, ends=ends, start=start, nfail=nfail, sec=time.time() - t0)


def loop_verdict(r, bar=1e-6):
    """per turn: the relative distance of the root at the end from the start; closes when below bar"""
    return [float(np.max(np.abs(e - r["start"]) / np.abs(r["start"]))) for e in r["ends"]]


def r1_scan(raw, name, out, r1_end, dr0=2e-4, tmax=1500.0, log=print):
    """the root at the stall point as the matching radius r1 moves: Newton with the exact Jacobian and the tangent predictor
    dp/dr1 = -J^-1 dF/dr1 (central difference of the plain residual, 1e-6 in r1); r1 from the path's value down to r1_end"""
    recs = stall_state(raw, name)
    x, A, F3, Fm3, r1 = rec_point(recs[-1])
    p = np.array([F3, Fm3])
    res = tune_point(x, p / A, r1)
    log(f"{name}: x {x:.4f} r1 {r1}: start ok {res['ok']} step {res['ndz']:.1e}")
    p = res["p"]
    J = res["J"]
    f = open(out, "a")
    p0 = p.copy()
    t0 = time.time()
    dr, halv = -dr0 if r1_end < r1 else dr0, 0
    while time.time() - t0 < tmax and (r1 - r1_end) * np.sign(dr) * -1 < 0:
        pr = Prob(x, r1)
        h = 1e-6
        dF = (f_plain(A, p, r1 + h) - f_plain(A, p, r1 - h)) / (2 * h)
        dp = -np.linalg.solve(J, dF)
        step = dr if (r1 + dr - r1_end) * np.sign(dr) <= 0 else r1_end - r1
        r1n = r1 + step
        t1 = time.time()
        pr = Prob(x, r1n)
        sc = np.abs(p)
        r = newton(pr.fj, pr.f, p + dp * step, tol=1e-8, cap=0.3)
        if not r["ok"] or float(np.max(np.abs(r["p"] - (p + dp * step)) / sc)) > 0.2:
            halv += 1
            log(f"   halving at r1 {r1n:.6f}: {r['why'] or 'moved ' + format(np.max(np.abs(r['p'] - (p + dp * step)) / sc), '.1e')} ({halv}) {time.time() - t1:.0f} s")
            dr = step / 2
            if halv > 12:
                log("STOP: more than 12 halvings")
                break
            continue
        halv = 0
        p, J, r1 = r["p"], r["J"], r1n
        S, sp = read_S(x, p / A)
        move = float(np.max(np.abs(p - p0) / np.abs(p0)))
        f.write(json.dumps(dict(r1=r1, p=[[z.real, z.imag] for z in p], move_from_start=move, dpdr1_rel=float(np.max(np.abs(dp) / np.abs(p))), S=[S.real, S.imag],
                                spread=float(sp), ndz=r["ndz"], its=r["its"])) + "\n")
        f.flush()
        log(f"   r1 {r1:.6f}: root moved {move:.2e} (relative) from the start's, |dp/dr1|/|p| {np.max(np.abs(dp) / np.abs(p)):.2e}, |S_1| {abs(S):.4g} "
            f"(spread {sp / abs(S):.1e}), step {r['ndz']:.1e} its {r['its']}  {time.time() - t1:.0f} s")
        dr = np.sign(dr) * min(abs(step) * 1.5, 2e-3)
    f.close()


def noise_report(raw, name):
    """the residual's noise at a stall point: F at the integration tolerance 1e-12 and at 1e-13 (and 1e-11), as a relative move of the
    root along the weak singular vector (|u_w^H dF| / sigma_weak) and along the strong one"""
    recs = stall_state(raw, name)
    x, A, F3, Fm3, r1 = rec_point(recs[-1])
    p = np.array([F3, Fm3])
    F0, J = jac_eval(A, F3, Fm3, r1, rtol=1e-12)
    U, S, Vh = svd_rel(J, p)
    out = []
    for rt in (1e-11, 1e-13):
        F1, _ = jac_eval(A, F3, Fm3, r1, rtol=rt)
        d = U.conj().T @ (F1 - F0)
        out.append((rt, float(np.abs(F1 - F0).max()), float(abs(d[0]) / S[0]), float(abs(d[1]) / S[1])))
        print(f"{name}: rtol {rt:g} vs 1e-12: |dF| {out[-1][1]:.2e}, as a relative move of the root: strong {out[-1][2]:.1e}, weak {out[-1][3]:.1e}  (sigma {S[0]:.2e}, {S[1]:.2e}; basin ~ {S[1] / 1e2 / S[0]:.0e})", flush=True)
    return out


def contour_scan(raw, out_csv):
    """at the last converged record of each stalled path, the residual at the point and at the tangent-predicted points h ahead (along
    the path), for arcs of radius f r1 (the ray to f r1, the arc, the real axis out to r1). A smooth family has |F| ~ h^2 ahead;
    a singularity of a lateral sum between the contours f r1 and r1 makes it jump."""
    global ARC_FRAC
    rows = []
    for k, name in enumerate(STALLS):
        recs = stall_state(raw, name)
        x1 = complex(*recs[-1]["x"])
        d = x1 - complex(*recs[-2]["x"])
        e = d / abs(d)
        kind = STALLS[name][1]
        ARC_FRAC = 1.0
        res = tune_point(x1, np.array([complex(*recs[-1]["u"][0]), complex(*recs[-1]["u"][1])]), C.r1_of(x1))
        u1, du1, r1 = res["u"], res["du"], C.r1_of(x1)
        for fr in (1.0, 0.9, 0.8, 0.6):
            ARC_FRAC = fr
            for h in (0.0, 0.002, 0.01, 0.03):
                x = x1 + e * h if kind == "ray" else x1 * np.exp(1j * h / abs(x1) * np.sign(np.angle(e / (1j * x1 / abs(x1)))))
                A = np.sqrt(x)
                u = u1 + (x - x1) * du1
                F = f_plain(A, u * A, r1)
                rows.append((name, fr, h, float(np.abs(F[0])), float(np.abs(F[1]))))
                print(f"{name}: arc {fr} r1, h {h}: |F| {np.abs(F[0]):.2e} {np.abs(F[1]):.2e}", flush=True)
    ARC_FRAC = 1.0
    with open(out_csv, "w") as f:
        f.write("stall,arc_fraction,h,abs_F3,abs_Fm3\n")
        for r in rows:
            f.write(",".join(str(v).replace(",", ";") for v in r) + "\n")


def summarize(d, out_walks, out_loops):
    """walks (walk_*.jsonl of the raw folder): first and last accepted point, steps, failures, largest |S_1|; loops (loop_*.jsonl):
    points, and the end-of-turn distances recorded in the loops' logs (path of the log folder in d/../logs is not kept: the verdicts
    are read from the RESULT lines of the `loop` runs, given as files RESULT_*.json in d)"""
    import glob
    with open(out_walks, "w") as f:
        import complex_amp_forecast as F
        g = F.gco(C.sigma_series()[:23], F.KBAR)
        fore = lambda x: np.exp(F.KBAR * x) * np.polyval(g[::-1], x)
        f.write("file,accepted,failed,first_x_re,first_x_im,last_x_re,last_x_im,last_abs_x,max_abs_S1,last_S1_over_forecast,max_rho,max_predictor_err,seconds\n")
        for fn in sorted(glob.glob(os.path.join(d, "walk_*.jsonl"))):
            rows = [json.loads(l) for l in open(fn) if l.strip().endswith("}")]
            ok = [q for q in rows if q["stage"] != "fail"]
            if not ok:
                continue
            xs = [complex(*q["x"]) for q in ok]
            f.write(f"{os.path.basename(fn)},{len(ok)},{len(rows) - len(ok)},{xs[0].real},{xs[0].imag},{xs[-1].real},{xs[-1].imag},{abs(xs[-1])},"
                    f"{max(abs(complex(*q['S'])) for q in ok)},{abs(complex(*ok[-1]['S'])) / abs(fore(xs[-1]))},{max(q['rho'] for q in ok)},{max(q.get('guess_err', 0) for q in ok)},{sum(q['sec'] for q in rows)}\n")
    with open(out_loops, "w") as f:
        f.write("file,points,theta_end,name,closed,dist_turn1,dist_turn2\n")
        for fn in sorted(glob.glob(os.path.join(d, "RESULT_loop_*.json"))):
            r = json.load(open(fn))
            dd = r.get("dist_per_turn") or [None, None]
            f.write(f"{os.path.basename(fn)},,,{r['name'].replace(',', ';')},{r['closed']},{dd[0]},{dd[1] if len(dd) > 1 else ''}\n")


def fraction_scan(raw, out_csv, recs_idx=(108, 120, 132, 156)):
    """records of the third path (R12K4 sector 2, arcs of |x| = 12, S_1 from 0.9 to 29) at the contour 1.0 root: the residual and the
    relative Newton step it implies, for arcs of radius f r1, f from 1 to 0.8. A step in f means a singularity of the lower lateral sum
    between the two arcs (the real-axis leg out to r1 does not cross it)."""
    global ARC_FRAC
    import complex_amp_rays as R
    recs = R.read_records(os.path.join(raw, STALLS[list(STALLS)[2]][0]))
    rows = []
    for k in recs_idx:
        q = recs[k]
        x, A, F3, Fm3, r1 = rec_point(q)
        p = np.array([F3, Fm3])
        ARC_FRAC = 1.0
        F1, Jm = jac_eval(A, F3, Fm3, r1)
        S = svd_rel(Jm, p)[1]
        for fr in (1.0, 0.99, 0.98, 0.97, 0.96, 0.95, 0.9, 0.8):
            ARC_FRAC = fr
            F = f_plain(A, p, r1)
            dz = float(np.abs(-np.linalg.solve(Jm * np.abs(p)[None, :], F)).max())
            rows.append((k, x.real, x.imag, abs(complex(*q["S"])), fr, float(abs(F[0])), float(abs(F[1])), dz, float(S[1])))
            print(f"rec {k} x {x:.3f} |S1| {abs(complex(*q['S'])):.3g}: arc {fr} r1: |F| {abs(F[0]):.1e} {abs(F[1]):.1e} Newton step {dz:.1e}", flush=True)
    ARC_FRAC = 1.0
    with open(out_csv, "w") as f:
        f.write("record,x_re,x_im,abs_S1,arc_fraction,abs_F3,abs_Fm3,newton_step_rel,sigma_weak\n")
        for r in rows:
            f.write(",".join(str(v) for v in r) + "\n")


def arc_step(a):
    """(file, |x|, arc fraction, relative Newton step) at accepted record k of a walk's file, with the arc at frac r1"""
    global ARC_FRAC
    path, k, ARC_FRAC = a
    q = [q for q in (json.loads(l) for l in open(path) if l.strip().endswith("}")) if q["stage"] != "fail"][k]
    x, r1 = complex(*q["x"]), float(q["r1"])
    p = np.array([complex(*q["u"][0]), complex(*q["u"][1])]) * np.sqrt(x)
    F, J = jac_eval(np.sqrt(x), p[0], p[1], r1)
    return os.path.basename(path), abs(x), ARC_FRAC, float(np.abs(np.linalg.solve(J, F) / p).max())


def arcs(points, out_csv, procs=6, bar=1e-8):
    """a root of one analytic family does not move with the arc; a singularity between two arcs moves it"""
    from multiprocessing import Pool
    jobs = [(s.rpartition(":")[0], int(s.rpartition(":")[2]), f) for s in points for f in (1.0, 0.9, 0.8, 0.7, 0.6)]
    with Pool(procs) as pool:
        rows = pool.map(arc_step, jobs, chunksize=1)
    if not MUT:
        with open(out_csv, "w") as f:
            f.write("walk,abs_x,arc_fraction,rel_newton_step\n")
            for r in rows:
                f.write(",".join(map(str, r)) + "\n")
    for r in rows:
        print(f"{r[0]} |x| {r[1]:.4f} arc {r[2]:.1f} r1: relative Newton step {r[3]:.2e}")
    top = 1.0 if "full" in MUT else 0.9
    return all(s <= bar for _, _, f, s in rows if f <= top) and all(s > 1e-3 for _, _, f, s in rows if f == 1.0)


if __name__ == "__main__":
    argv = sys.argv[1:]
    MUT = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    pos = [a for a in argv if not a.startswith("--")]
    opt = {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}
    VERB = "verbose" in opt
    ARC_FRAC = float(opt.get("arcfrac", 1.0))
    RAW = opt.get("raw", os.path.join(HERE, "..", "..", "..", "choptuik-large-d-raw", "I363-r12-sprite"))
    if pos[0] == "check":
        ok, rows = check(RAW)
        if not MUT:
            with open(os.path.join(HERE, "data", "complex_amp_jac_check.csv"), "w") as f:
                f.write("point,x_re,x_im,max_diag_rel_diff,worst_dev_over_tol,pass\n")
                for name, x, diag, w, good in rows:
                    f.write(f"{name},{x.real},{x.imag},{diag},{w},{good}\n")
        sys.exit(0 if ok else 1)
    elif pos[0] == "ploop":
        # planted control: x_p at distance dist from the loop's centre (inside when dist < rad); exit 1 unless the verdict is right
        dist, rad = float(pos[1]), float(opt.get("rad", 0.3))
        Planted.xp = 5.0 + dist
        xc = 5.0
        th0 = np.pi
        x0 = xc + rad * np.exp(1j * th0)
        u0 = Planted.F0 + Planted.c * np.sqrt(x0 - Planted.xp)
        mut = "mutate_inside" in opt
        r = loop_run(Planted, xc, rad, th0, u0, None, turns=2, N=int(opt.get("N", 24)))
        dd = loop_verdict(r)
        inside = dist < rad
        if mut:                                 # the control that must fail: the verdict compared against the wrong geometry
            inside = not inside
        right = (dd[0] > 1e-3 and dd[1] < 1e-6) if inside else (dd[0] < 1e-6)
        print(f"planted: x_p at {dist} from the centre, radius {rad}: distance after one turn {dd[0]:.2e}, after two {dd[1]:.2e}: "
              f"{'returns to the other root, then the same' if dd[0] > 1e-3 else 'returns to the same root'}; verdict {'right' if right else 'WRONG'}")
        if "out" in opt:
            json.dump(dict(name=f"planted sqrt, x_p at {dist} from the centre" + (" (verdict inverted)" if mut else ""), closed=True,
                           dist_per_turn=dd, right=bool(right)), open(os.path.join(opt["out"], f"RESULT_loop_planted_{dist}{'_mut' if mut else ''}.json"), "w"))
        sys.exit(0 if right else 1)
    elif pos[0] == "loop":
        which = pos[1]
        rad, off, turns, N = float(opt.get("rad", 0.3)), float(opt.get("off", 0.1)), int(opt.get("turns", 1)), int(opt.get("N", 24))
        if which == "reg":                                  # a regular point: x = 5 on the real axis, root from the R = 5 control's record
            recs = [q for q in records(os.path.join(RAW, "R5K4", "sector_R5_K4_0.jsonl")) if q["stage"] == "ray"]
            xs, xc = 5.0 + 0j, 5.0 + 0j
            rec = nearest(recs, xc - rad)
            name = "regular x = 5"
        else:
            name = list(STALLS)[int(which)]
            recs = stall_state(RAW, name)
            xs = complex(*recs[-1]["x"])
            d = (complex(*recs[-1]["x"]) - complex(*recs[-2]["x"]))
            d = d / abs(d)
            xc = xs + off * d                               # the loop is centred a little ahead of the last converged point
            rec = min(recs, key=lambda q: abs(abs(complex(*q["x"]) - xc) - rad))
        xk = complex(*rec["x"])
        rad = abs(xk - xc)
        th0 = float(np.angle(xk - xc))
        r1 = float(opt["r1"]) if "r1" in opt else C.r1_of(xk)
        u0 = np.array([complex(*rec["u"][0]), complex(*rec["u"][1])])
        print(f"{name}: centre {xc:.4f}, radius {rad:.4f} (through the record at x {xk:.4f}), r1 {r1}, {turns} turn(s), N {N}", flush=True)
        with open(pos[2], "a") as fo:
            r = loop_run(Prob, xc, rad, th0, u0, r1, turns=turns, N=N, out=fo)
        dd = loop_verdict(r) if r["closed"] else None
        res_ = dict(name=name, xc=[xc.real, xc.imag], rad=rad, r1=r1, arcfrac=ARC_FRAC, closed=r["closed"], dist_per_turn=dd, nfail=r.get("nfail"))
        print("RESULT", json.dumps(res_))
        json.dump(res_, open(os.path.join(os.path.dirname(pos[2]), "RESULT_" + os.path.basename(pos[2]).replace(".jsonl", ".json")), "w"))
    elif pos[0] == "r1scan":
        r1_scan(RAW, list(STALLS)[int(pos[1])], pos[2], float(pos[3]), tmax=float(opt.get("tmax", 1500)))
    elif pos[0] == "fraction":
        fraction_scan(RAW, os.path.join(HERE, "data", "complex_amp_jac_fraction.csv"))
    elif pos[0] == "summary":
        summarize(pos[1], os.path.join(HERE, "data", "complex_amp_jac_walks.csv"), os.path.join(HERE, "data", "complex_amp_jac_loops.csv"))
    elif pos[0] == "arcs":
        sys.exit(0 if arcs(pos[1:], opt.get("csv", os.path.join(HERE, "data", "complex_amp_jac_arcs.csv")), int(opt.get("procs", 6))) else 1)
    elif pos[0] == "contour":
        contour_scan(RAW, os.path.join(HERE, "data", "complex_amp_jac_contour.csv"))
    elif pos[0] == "noise":
        with open(os.path.join(HERE, "data", "complex_amp_jac_noise.csv"), "w") as f:
            f.write("stall,rtol,abs_dF,strong_rel_move,weak_rel_move\n")
            for name in STALLS:
                for rt, dF, ds, dw in noise_report(RAW, name):
                    f.write(f"{name.replace(',', ';')},{rt},{dF},{ds},{dw}\n")
    elif pos[0] == "walk":
        name = list(STALLS)[int(pos[1])]
        print(name, flush=True)
        start = None
        arc_to = float(opt["arcto"]) if "arcto" in opt else None
        if "resume" in opt:                                  # start from the last accepted points of an earlier walk's file
            start = [q for q in (json.loads(l) for l in open(opt["resume"]) if l.strip().endswith("}")) if q["stage"] != "fail"][-12:]
        walk_path(RAW, name, pos[2], start=start, arc_to=arc_to, dx0=float(opt.get("dx", 0.03)), dxmax=float(opt.get("dxmax", 0.25)), tmax=float(opt.get("tmax", 3600)),
                  xend=float(opt["xend"]) if "xend" in opt else None, cap=float(opt.get("cap", 0.3)),
                  r1rule=(lambda x, S, r=float(opt["r1"]): r) if "r1" in opt else None)
    elif pos[0] == "rho":
        import csv
        rows = []
        for name in STALLS:
            print(name, flush=True)
            rows.append(rho_report(RAW, name, None))
        out = os.path.join(HERE, "data", "complex_amp_jac_rho.csv")
        with open(out, "w") as f:
            keys = [k for k in rows[0] if k != "curv_scan"]
            f.write(",".join(keys) + "\n")
            for r in rows:
                f.write(",".join(str(r[k]).replace(",", ";") for k in keys) + "\n")
    else:
        sys.exit(f"unknown command {pos[0]}")
