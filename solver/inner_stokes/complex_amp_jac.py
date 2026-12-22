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


def jac_eval(A, F3, Fm3, r1, wf=1.0, NTH=64, rtol=1e-12, full=False):
    """r_{+-3} at the matching radius r1 and the exact Jacobian d(r_3, r_-3)/d(F_3, F_-3).
    Returns (F (2,), Jac (2, 2)) and with full=True also r_1 and its two derivatives."""
    NEV[0] += 1
    w = I.W0 * wf
    Fh = C.Fh_make(A, {3: (F3, Fm3)}, M)
    m = JInner(M, w, Fh)
    mu_t = (3, -3)
    sc_t = [max(abs(F3), 1e-300), max(abs(Fm3), 1e-300)]            # tangent i is the variation F_{mu_i} -> F_{mu_i} + sc_i
    dF = []
    for mu, s in zip(mu_t, sc_t):
        v = np.zeros_like(m.F)
        v[mu + m.L] = s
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
        Z = m.integrate_aug(Z, 2, "ray", r0, r1, sgn * phi, rtol)
        Z = m.integrate_aug(Z, 2, "arc", sgn * phi, 0.0, r1, rtol)
        n = len(Z) // 3
        sides[sgn] = [m.unpack(Z[i * n:(i + 1) * n])[0] for i in range(3)]
    Jd = [sides[1][i] - sides[-1][i] for i in range(3)]          # jump and its two variations (harmonic arrays)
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
    Jac = np.zeros((3, 2), complex)
    for t, (mu, s) in enumerate(zip(mu_t, sc_t)):
        dFth = s * np.exp(1j * mu * th)
        dPi = Pi_of(2 * Fth * dFth) if "demix" not in MUT else 0 * Pi
        dq = np.fft.fft((ph(Jd[t + 1]) - Jth * dPi) * ePi) / NTH
        dF2 = 2 * s * Fh[-mu]                                    # d<F^2> = sum_mu (dF_mu F_-mu + F_mu dF_-mu)
        dsc = sc * (-2 * np.log(r1)) * dF2 if "norm" not in MUT else 0
        for i, nu in enumerate(nus):
            Jac[i, t] = (dq[nu % NTH] * sc + q0[nu % NTH] * dsc) * pref(nu) / s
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


if __name__ == "__main__":
    argv = sys.argv[1:]
    MUT = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    pos = [a for a in argv if not a.startswith("--")]
    opt = {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}
    RAW = os.path.expanduser(opt.get("raw", "~/raw363e/choptuik-large-d-raw/I363-r12-sprite"))
    if pos[0] == "check":
        ok, _ = check(RAW)
        sys.exit(0 if ok else 1)
