#!/usr/bin/env python3
"""mode_finite.py: the growing spherical modes of an echoing solution at finite D, from the convergent series in v = u/(u + a) (#1326).

A perturbation e^(lam tau) of Y, Z, E, c of conv_v.py changes omega d_theta into omega d_theta + lam in the two evolution equations and nothing else.  With
delta = u d/du = v (1 - v) d/dv, e = 1/n, e1 = e/(1 - e), W = Z + e [(1 + 2 delta) Z + u E Z], B = 2 (1 - v)^2 Y_v/a + E Y, the linear equations for y, z, eps, gam are
    (1 + 2 delta + i mu omega + lam) y = c dW + gam W,     (2 + 2 delta + i mu omega + lam) z = c dB + gam B,
    dW = z + e [(1 + 2 delta) z + u E z + u eps Z],    dB = 2 (1 - v)^2 y_v/a + eps Y + E y,
    (1 + 2 e1 (1 + delta)) eps - e1 u (Q/2 - 2E) eps = (1 + e1 u E)(Y y + e u Z z),    2 (1 - v)^2 gam_v = a (gam E + c eps),   gam(0) = 0
(the gauge c(0) = 1 stays).  Eliminating eps and gam leaves lam x = -A x on x = (y, z): odd harmonics |mu| <= M, powers v^0..v^J, 2 (J + 1)(M + 1) complex unknowns, A dense and
lower block triangular but for the one upper diagonal of y_v.  The state is rescaled in v by s (v^j -> s^j v^j), a similarity: the eigenvalues do not depend on s.
The background E, c is built with the truncation of the state's own solve, |mu| <= M_state + 1, as conv_v.py does.  lam and lam + 2 i omega are one mode.

    mode_finite.py check STATE [--mutate=lam_y|lam_z|dc|jac]    the operator against conv_v.py's Jacobian, the scaling, the two known modes as vectors; exit 1 when one fails
    mode_finite.py spectrum STATE --J= --M= --out=DIR [--s=] [--line=-0.1] [--top=1.05] [--mutate=...]     the list of eigenvalues, known modes, scalings; DIR/NAME.json; exit 2 for a state
                                                                              whose Delta is more than 1e-6 from its series row of hp/data/solutions_all_D.csv, or has none (--nocheck skips this; --mutate=period plants one)
    mode_finite.py spectrum ... --walk=0.25[,0.125] [--mutate=drop|nodivide]    also the winding of det(A + lam) round the rectangle, against the list's length; drop shortens the list by one and must
                                                                              exit 1, nodivide leaves the outer eigenvalues in the determinant and must give the same winding
    mode_finite.py batch INDIR DIR --solutions=3,2 [--only=D,...] [--JA=60 --JB=60 --MA=99 --MB=M-4 --noC --walkA=0.25,0.125 --fracB=0.7 --bigJ]     spectrum at blocks A (J 60, the state's M, winding at two step sizes), B (J 60, M - 4, winding), C (the other stored state)
    mode_finite.py spectrum STATE --tag=S25 or S33 with --J=60 --M=21 on the M 25 and the M 33 state of one D: the two stored states that differ (the J 130 and J 170 states of one M are the same to the bit up to the power 60)
    mode_finite.py table DIR --csv=solver/inner_conv/data/mode_finite.csv --counts=solver/inner_conv/data/mode_finite_counts.csv     the tables of every DIR/sol*/*.json"""
import hashlib
import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sl

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
mutate = kw.get("mutate")
KNOWN = (0.0, 1.0)
PERIOD_TOL = 1e-6
HERE = os.path.dirname(os.path.abspath(__file__))


def say(t):
    print(t, flush=True)


class State:
    """a stored state: M J a, omega, then [j][Y, Z][harmonic][re, im]; D from the file name"""

    def __init__(s, path, D=None):
        data = open(path, "rb").read(); s.sha = hashlib.sha256(data).hexdigest()[:16]; t = data.split()
        s.M, s.J, s.a, s.w = int(t[0]), int(t[1]), float(t[2]), float(t[3]); s.K = (s.M + 1) // 2
        x = np.array(t[4:], float).reshape(s.J + 1, 2, s.K, 2)
        s.name = os.path.basename(path)[:-4]
        if D is None:
            D = s.name.split("_")[1][1:]
        s.D = np.inf if D == "inf" else float(D); s.e = 0.0 if s.D == np.inf else 1 / (s.D - 2); s.e1 = s.e / (1 - s.e)
        s.sol = int(s.name[1]); s.L = s.M + 1; s.x = x
        s.cplx = x[..., 0] + 1j * x[..., 1]                         # [j, part, i]

    def conv_v_x(s):
        """the unknowns of conv_v.ConvV: [part][j][harmonic][re, im], then omega"""
        return np.concatenate([np.transpose(s.x, (1, 0, 2, 3)).ravel(), [s.w]])

    def series(s, J=None):
        """Y, Z, E, c, uE, W, B, G = Q/2 - 2E as arrays [j, mu + L] to the power J, harmonics |mu| <= L = M + 1 (the truncation of conv_v.py)"""
        J = s.J if J is None else J; L, a, e, e1 = s.L, s.a, s.e, s.e1; N = 2 * L + 1; ctr = slice(L, 3 * L + 1)
        mul = lambda p, q: np.convolve(p, q)[ctr]
        Y = np.zeros((J + 2, N), complex); Z = np.zeros((J + 2, N), complex)
        for i in range(s.K):
            m = 2 * i + 1
            for A, part in ((Y, 0), (Z, 1)):
                A[:, L + m] = s.cplx[:J + 2, part, i] if J + 2 <= s.J + 1 else np.concatenate([s.cplx[:, part, i], np.zeros(J + 2 - s.J - 1)])
                A[:, L - m] = np.conj(A[:, L + m])
        ev = (np.arange(-L, L + 1) % 2 == 0)
        zz = [sum(mul(Z[i], Z[k - i]) for i in range(k + 1)) for k in range(J + 1)]
        uZZ = [a * sum(zz[:k], np.zeros(N, complex)) for k in range(J + 1)]
        E = np.zeros((J + 1, N), complex); X = np.zeros((J + 1, N), complex); c = np.zeros((J + 2, N), complex); uE = np.zeros((J + 1, N), complex); Q2 = np.zeros((J + 1, N), complex)
        c[0, L] = 1; cum = np.zeros(N, complex)
        for k in range(J + 1):
            q = (sum(mul(Y[i], Y[k - i]) for i in range(k + 1)) + e * uZZ[k]) / 2; uE[k] = a * cum; h = q.copy()
            if e and k:
                h = h + e1 * sum(mul(uE[l], X[k - l]) for l in range(1, k + 1)) + 2 * e1 * (k - 1) * E[k - 1]
            E[k] = h / (1 + 2 * e1 * (1 + k)); X[k] = q - E[k]; Q2[k] = q; cum = cum + E[k]
            g = a * sum(mul(c[i], E[k - i]) for i in range(k + 1)) / 2 + 2 * k * c[k]
            if k > 1: g = g - (k - 1) * c[k - 1]
            c[k + 1] = g / (k + 1)
        c = c[:J + 1]; W = np.zeros((J + 1, N), complex); B = np.zeros((J + 1, N), complex)
        for k in range(J + 1):
            z = Z[k] * (1 + e * (1 + 2 * k))
            if e and k: z = z + e * (sum(mul(uE[l], Z[k - l]) for l in range(1, k + 1)) - 2 * (k - 1) * Z[k - 1])
            W[k] = z
            b = sum(mul(E[i], Y[k - i]) for i in range(k + 1)) - 4 * k / a * Y[k] + 2 * (k + 1) / a * Y[k + 1] * (k < J)
            if k > 1: b = b + 2 * (k - 1) / a * Y[k - 1]
            B[k] = b
        return dict(Y=Y[:J + 1], Z=Z[:J + 1], E=E, c=c, uE=uE, W=W, B=B, G=Q2 - 2 * E)


def toep(f, out, inn, L):
    """T[mu_out, mu_in] = f(mu_out - mu_in) for an array f[mu + L]"""
    d = out[:, None] - inn[None, :]; ok = np.abs(d) <= L
    return np.where(ok, f[np.clip(d + L, 0, 2 * L)], 0)


def mulmat(F, out, inn, L, s):
    """multiplication by the series F[d, mu + L] (powers scaled by s^d): rows (j, mu in out), columns (j, mu in inn)"""
    Jn = len(F); no, ni = len(out), len(inn); M4 = np.zeros((Jn, no, Jn, ni), complex)
    for d in range(Jn):
        T = toep(F[d], out, inn, L) * s ** d
        if not T.any(): continue
        j = np.arange(d, Jn); M4[j, :, j - d, :] = T[None]
    return M4.reshape(Jn * no, Jn * ni)


class Pencil:
    """A of lam x = -A x on (y, z); block (J, M), scale s"""

    def __init__(p, st, J, M, s=1.0, mutate=None):
        p.st, p.J, p.M, p.s, p.mutate = st, J, M, s, mutate; L, a, e, e1, w = st.L, st.a, st.e, st.e1, st.w; Jn = J + 1
        assert J <= st.J and M <= st.M and M % 2 == 1
        bg = st.series(J); p.mo = np.arange(-M, M + 1, 2); p.me = np.arange(-(M + 1), M + 2, 2); mo, me = p.mo, p.me; no, ne = len(mo), len(me); p.no, p.ne = no, ne
        mm = lambda F, o, i: mulmat(F, o, i, L, s)
        k = np.arange(Jn); DL = np.diag(k * 1.0) - np.diag((k[1:] - 1) * s, -1)
        UP = a * np.tril(s ** (k[:, None] - k[None, :] * 1.0), -1); DV = np.diag(-2.0 * k) + np.diag(k[1:] / s, 1) + np.diag((k[1:] - 1) * s, -1)
        kr = lambda P, n: np.kron(P, np.eye(n))
        Io, Ie = np.eye(Jn * no), np.eye(Jn * ne)
        iw_o = np.tile(1j * mo * w, Jn)
        Py = mm(bg["Y"], me, mo); Pz = e * kr(UP, ne) @ mm(bg["Z"], me, mo)
        q = np.hstack([Py, Pz])                                                # y, z -> Q/2 variation, even
        F1 = Ie + e1 * mm(bg["uE"], me, me)
        Lop = (1 + 2 * e1) * Ie + 2 * e1 * kr(DL, ne) - e1 * kr(UP, ne) @ mm(bg["G"], me, me)
        Em = sl.solve_triangular(Lop, F1 @ q, lower=True, check_finite=False)       # eps = Em (y, z)
        Gm = (kr(DV, ne) - a / 2 * mm(bg["E"], me, me))[:J * ne, ne:]                  # rows 0..J-1, gam_1..gam_J
        rhs = (a / 2 * mm(bg["c"], me, me) @ Em)[:J * ne]
        Gam = np.vstack([np.zeros((ne, 2 * Jn * no), complex), sl.solve_triangular(Gm, rhs, lower=True, check_finite=False)])
        if mutate == "dc": Gam = 0 * Gam
        Cm = mm(bg["c"], mo, mo); Wg = mm(bg["W"], mo, me); Bg = mm(bg["B"], mo, me)
        dW = np.hstack([np.zeros((Jn * no, Jn * no), complex), Io + e * (Io + 2 * kr(DL, no)) + e * mm(bg["uE"], mo, mo)]) + e * kr(UP, no) @ mm(bg["Z"], mo, me) @ Em
        dB = np.hstack([2 / a * kr(DV, no) + mm(bg["E"], mo, mo), np.zeros((Jn * no, Jn * no), complex)]) + mm(bg["Y"], mo, me) @ Em
        Z0 = np.zeros((Jn * no, Jn * no), complex)
        p.A = np.vstack([np.hstack([Io + 2 * kr(DL, no) + np.diag(iw_o), Z0]), np.hstack([Z0, 2 * Io + 2 * kr(DL, no) + np.diag(iw_o)])]) - np.vstack([Cm @ dW + Wg @ Gam, Cm @ dB + Bg @ Gam])
        p.n = p.A.shape[0]; p.Jn = Jn
        p.lam_y, p.lam_z = (0.0 if mutate == "lam_y" else 1.0), (0.0 if mutate == "lam_z" else 1.0)
        p.Lam = np.concatenate([np.full(Jn * no, p.lam_y), np.full(Jn * no, p.lam_z)])

    def hessenberg(p):
        """the upper Hessenberg form H of -A after balancing; det(H - lam) = det(-A - lam)"""
        H = sl.hessenberg(-p.A, calc_q=False, overwrite_a=False, check_finite=False)
        return H

    def mat(p, lam):
        """the matrix whose singular points are the modes: A + lam (lam on the two evolution equations)"""
        return p.A + lam * np.diag(p.Lam)

    def eigs(p):
        """eigenvalues lam of lam x = -A x (the mutations put the zero entries of Lam in)"""
        if p.mutate in ("lam_y", "lam_z"):
            k = p.Lam != 0; B = np.diag(p.Lam)
            return sl.eigvals(-p.A, B, check_finite=False)
        return sl.eigvals(-p.A, check_finite=False)

    def known(p):
        """the vectors of lam = 0 (theta shift) and lam = 1 (time shift) on the block, scaled by s^j"""
        st, Jn, mo = p.st, p.Jn, p.mo; bg = st.series(p.J); L = st.L; sc = (p.s ** np.arange(Jn))[:, None]; out = {}
        sel = lambda F: (F[:, L + mo] * sc).ravel()
        mu = np.tile(mo, Jn).astype(float); w = st.w; k = np.repeat(np.arange(Jn), len(mo)).astype(float)
        out[0.0] = np.concatenate([1j * mu * sel(bg["Y"]), 1j * mu * sel(bg["Z"])])
        Y = bg["Y"][:, L + mo] * sc; Z = bg["Z"][:, L + mo] * sc; kk = np.arange(Jn)[:, None]
        dy = lambda F: kk * F - np.vstack([np.zeros((1, F.shape[1])), (kk[1:] - 1) * F[:-1] * p.s])
        out[1.0] = np.concatenate([((1 + 2 * 0) * Y + 2 * dy(Y) + 1j * mo[None] * w * Y).ravel(), ((2) * Z + 2 * dy(Z) + 1j * mo[None] * w * Z).ravel()])
        return out


def residual_known(p):
    """for each known vector v: max over the rows j < J of |(A + lam) v|_j / (largest |v| in the powers up to j + 1); row J lacks y_(J+1) and is left out"""
    out = {}
    for lam, v in p.known().items():
        r = np.abs((p.mat(lam) @ v).reshape(2, p.Jn, p.no)).max(axis=(0, 2)); m = np.maximum.accumulate(np.abs(v.reshape(2, p.Jn, p.no)).max(axis=(0, 2)))
        out[lam] = (r[:-1] / m[1:]).max()
    return out


def check():
    from conv_v import ConvV
    bad = 0
    def ck(name, ok, msg):
        nonlocal bad; bad += not ok; say(f"  [{'ok' if ok else 'FAIL'}] {name}: {msg}")
    # 1. the operator against conv_v.py's Jacobian at a random point (not a solution), real perturbations
    class Fake(State):
        def __init__(s, M, J, a, D, w, rng):
            s.M, s.J, s.a, s.w, s.K = M, J, a, w, (M + 1) // 2; s.D = D; s.e = 0 if D == np.inf else 1 / (D - 2); s.e1 = s.e / (1 - s.e); s.L = M + 1; s.name = "s1_fake"; s.sol = 1
            s.x = rng.normal(size=(J + 1, 2, s.K, 2)) * 0.3; s.cplx = s.x[..., 0] + 1j * s.x[..., 1]
    rng = np.random.default_rng(3); M, J = 5, 6
    for D in (np.inf, 50.0):
        st = Fake(M, J, 0.09, D, 3.8, rng); cv = ConvV(M, J, 0.09, st.e); x0 = st.conv_v_x(); f, Jm = cv.res(x0, True)
        p = Pencil(st, J, M, 1.0, mutate if mutate in ("dc",) else None); dx = rng.normal(size=cv.n + 1); dx[-1] = 0
        h = dx[:cv.n].reshape(2, J + 1, cv.K, 2); hc = h[..., 0] + 1j * h[..., 1]                            # [part, j, i]
        vec = np.zeros((2, J + 1, len(p.mo)), complex); pos = np.where(p.mo > 0)[0]; neg = len(p.mo) - 1 - pos
        vec[:, :, pos] = hc; vec[:, :, neg] = np.conj(hc)
        mine = (p.A @ vec.reshape(-1)).reshape(2, J + 1, len(p.mo))[:, :, pos]                              # equation rows, positive harmonics
        la = (np.arange(2)[:, None, None] + 1 + 2 * np.arange(J + 1)[None, :, None] + 1j * p.mo[pos][None, None] * st.w)
        theirs = (Jm[:cv.n] @ dx).reshape(2, J + 1, cv.K, 2); theirs = (theirs[..., 0] + 1j * theirs[..., 1]) * la
        d = np.abs(mine - theirs).max() / np.abs(theirs).max()
        ck(f"operator against conv_v's Jacobian, D {D}", d < 1e-10, f"largest relative difference {d:.1e}")
        p2 = Pencil(st, J, M, 0.7)                                                                           # scaling: the spectrum does not move
        e1 = np.sort_complex(np.round(-sl.eigvals(p.A), 8)); e2 = np.sort_complex(np.round(-sl.eigvals(p2.A), 8)); d = np.abs(e1 - e2).max()
        ck(f"eigenvalues at s 1 and 0.7, D {D}", d < 1e-6, f"largest difference {d:.1e}")
    return bad


def known_check(st, J, M, s=1.0):
    p = Pencil(st, J, M, s, mutate); r = residual_known(p)
    say(f"  known vectors, |(A + lam) v|/|v|: " + ", ".join(f"lam {l:g}: {v:.1e}" for l, v in r.items()))
    return r


def rho_of(st, J):
    """the radius of convergence in v of the state's series, from the growth of its coefficients between j = J/4 and J/2 .. J"""
    m = np.abs(st.cplx).max(axis=(1, 2)); a, b = max(J // 3, 2), min(J, st.J) - 1
    return float((m[a] / m[b]) ** (1 / (b - a)))


def state_check(st, J):
    """the state against conv_v's equations: relative residual of rows j < J (largest of the rows' residual over the largest coefficient up to power j + 1), and Delta against hp/data/solutions_all_D.csv"""
    from conv_v import ConvV
    cv = ConvV(st.M, st.J, st.a, st.e); r = cv.res(st.conv_v_x())[:cv.n].reshape(2, st.J + 1, cv.K, 2); m = np.maximum.accumulate(np.abs(st.x).max(axis=(1, 2, 3)))
    rr = np.abs(r).max(axis=(0, 2, 3))[:J] / m[1:J + 1]; table = None
    import csv
    for row in csv.DictReader(open(os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv"))):
        if row["method"] == "series" and int(row["solution"]) == st.sol and (float(row["D"]) == st.D or st.D != np.inf and abs(float(row["D"]) - st.D) <= 1e-9 * st.D): table = float(row["Delta"])
    dd = None if table is None else abs(table - 2 * np.pi / st.w)
    return float(rr.max()), dd


def hess_phase(H, lam):
    """det(H - lam) of an upper Hessenberg matrix by LU with row pivoting, as (phase, log |det|)"""
    n = len(H); A = H.copy(); A[np.arange(n), np.arange(n)] -= lam; ph = 1 + 0j; lg = 0.0
    for k in range(n - 1):
        if abs(A[k + 1, k]) > abs(A[k, k]): A[[k, k + 1], k:] = A[[k + 1, k], k:]; ph = -ph
        d = A[k, k]; A[k + 1, k:] -= (A[k + 1, k] / d) * A[k, k:]; ad = abs(d); ph *= d / ad; lg += np.log(ad)
    d = A[n - 1, n - 1]; ad = abs(d); return ph * d / ad, lg + np.log(ad)


def winding(H, a, b, c, d, h0=0.25, ev=None):
    """the winding of det(H - lam) round the rectangle Re a..b, Im c..d, steps of about h0 (longer where Re lam is large), halved until the phase moves by less than 0.8.
    ev: the computed eigenvalues; those outside the rectangle are divided out of det (their factors have no zero inside, so the winding is the same and the phase moves slowly)"""
    out = None if ev is None else ev[~((ev.real > a) & (ev.real < b) & (ev.imag > c) & (ev.imag < d))]
    ph = lambda l: hess_phase(H, l)[0] * (1 if out is None else np.exp(-1j * np.angle(out - l).sum()))
    P = [a + 1j * c, b + 1j * c, b + 1j * d, a + 1j * d, a + 1j * c]; tot, pts, worst = 0.0, 0, 0.0
    for p, q in zip(P, P[1:]):
        t = [0.0]
        while t[-1] < 1: t.append(min(1.0, t[-1] + max(h0, 0.06 * (p + t[-1] * (q - p)).real) / abs(q - p)))
        s0 = ph(p); t0 = 0.0; k = 1; pts += 1
        while k < len(t):
            s1 = ph(p + t[k] * (q - p)); pts += 1; z = np.angle(s1 / s0)
            if abs(z) > 0.8 and t[k] - t0 > 1e-4: t.insert(k, (t0 + t[k]) / 2); continue
            tot += z; worst = max(worst, abs(z)); s0, t0 = s1, t[k]; k += 1
    return tot / (2 * np.pi), pts, worst


def select(ev, w, line, top):
    sel = ev[(ev.real > line) & (np.abs(ev.imag) <= top * w) & np.isfinite(ev)]
    return sel[np.lexsort((-sel.imag, -np.round(sel.real, 9)))]


def spectrum():
    st = State(sys.argv[2]); J, M = int(kw["J"]), int(kw["M"]); line, top = float(kw.get("line", -0.1)), float(kw.get("top", 1.05)); w = st.w
    rho = rho_of(st, J); s = float(kw["s"]) if "s" in kw else round(float(kw.get("frac", 0.85)) * min(rho, 1.0), 4)
    if mutate == "period": st.w /= 1 + 1e-5
    relres, dd = state_check(st, J); say(f"{st.name}: D {st.D}, omega {w:.10f}, rho_v {rho:.4f}, s {s}, block J {J} M {M}; state: relative residual {relres:.1e}, Delta - table {dd}")
    if "nocheck" not in kw and (dd is None or dd > PERIOD_TOL):
        say(f"state refused: Delta differs from the table by {dd} (limit {PERIOD_TOL:g}; none means no series row at this D); --nocheck skips this"); sys.exit(2)
    t0 = time.time(); p = Pencil(st, J, M, s, mutate); t1 = time.time(); hs = None
    if mutate in ("lam_y", "lam_z"): ev = p.eigs()
    else: hs = p.hessenberg(); ev = sl.eigvals(hs, check_finite=False)
    t2 = time.time(); lst = select(ev, w, line, top); say(f"  n {p.n}: build {t1 - t0:.0f} s, eig {t2 - t1:.0f} s, {len(lst)} eigenvalues with Re > {line} and |Im| <= {top} omega; largest Re of all {ev[np.isfinite(ev)].real.max():.3f}")
    known = {}
    for lam in KNOWN:
        k = np.argmin(np.abs(lst - lam)) if len(lst) else None; known[lam] = None if k is None else float(abs(lst[k] - lam))
    say("  known modes: " + ", ".join(f"lam {l:g} off by {v:.1e}" if v is not None else f"lam {l:g} missing" for l, v in known.items()))
    near = lst[np.argmin(np.abs(lst - 1j * w))] if len(lst) else None; wind = {}
    if "walk" in kw and hs is not None:
        R = max(float(kw.get("R", 6.5)), float(ev[np.isfinite(ev)].real.max()) + 1.0); Hc = np.ascontiguousarray(hs)
        rng = np.random.default_rng(1); z0 = [complex(rng.uniform(line, R), rng.uniform(-top * w, top * w)) for _ in range(2)]
        dets = []
        for z in z0:
            ph, lg = hess_phase(Hc, z); sg, lg2 = np.linalg.slogdet(-p.A - z * np.eye(p.n)); dets.append((abs(ph - sg), abs(lg - lg2)))
        say(f"  Hessenberg determinant against slogdet of -A - lam at two points: phase differs by {max(d[0] for d in dets):.1e}, log |det| by {max(d[1] for d in dets):.1e}")
        wind["hess_vs_lu"] = [max(d[0] for d in dets), max(d[1] for d in dets)]
        for h0 in (float(v) for v in kw["walk"].split(",")):
            t3 = time.time(); k, pts, worst = winding(Hc, line, R, -top * w, top * w, h0, None if mutate == 'nodivide' else ev); wind[str(h0)] = [k, pts, worst]
            say(f"  winding of det along Re {line}..{R}, Im +-{top} omega, step {h0}: {k:+.6f} ({pts} points, largest phase step {worst:.2f}), list {len(lst)}  {time.time() - t3:.0f} s")
    out = dict(tag=kw.get('tag', 'X'), name=st.name, sha=st.sha, solution=st.sol, D=None if st.D == np.inf else st.D, omega=w, M_state=st.M, J_state=st.J, J=J, M=M, s=s, rho=rho, n=p.n, line=line, top=top,
               relres=relres, dDelta=dd, winding=wind, known={str(k): v for k, v in known.items()}, mutate=mutate, seconds=dict(build=t1 - t0, eig=t2 - t1), maxRe=float(ev[np.isfinite(ev)].real.max()),
               nearest_i_omega=None if near is None else [near.real, near.imag], list=[[float(z.real), float(z.imag)] for z in lst],
               context=[[float(z.real), float(z.imag)] for z in select(ev, w, -1.5, 1.2)])
    os.makedirs(kw["out"], exist_ok=True); fn = os.path.join(kw["out"], f"{st.name.split('_M')[0]}_{kw.get('tag', 'X')}_M{M}_J{J}_s{s}{'_' + mutate if mutate else ''}.json"); json.dump(out, open(fn, "w"), indent=1); say(f"  wrote {fn}")
    for z in lst[lst.imag >= -1e-6]: say(f"    {z.real:+.7f} {z.imag:+.7f}i")
    ok = all(v is not None and v < 1e-3 for v in known.values()); say("known modes " + ("ok" if ok else "FAIL"))
    nl = len(lst) - (mutate == "drop")
    for h0, v in wind.items():
        if h0 != "hess_vs_lu": good = abs(v[0] - nl) < 1e-6; ok &= good; say(f"  winding step {h0}: {v[0]:+.6f} against the list's {nl}: " + ("ok" if good else "FAIL"))
    sys.exit(0 if ok else 1)


def classes(lst, w):
    """one representative per mode (lam and lam + 2 i omega are one), Im in (-omega, omega]; returns (rates, role) with the roles known_theta, known_time, growing (Re > 1e-3), axis"""
    z = np.array([complex(a, b) for a, b in lst]); z = z[np.abs(z.imag) <= 1.0000001 * w] if len(z) else z
    z = np.array([x for x in z if -w < x.imag <= w * (1 + 1e-9)]); out = []
    for x in z:
        role = "known_theta" if abs(x) < 1e-2 else "known_time" if abs(x - 1) < 1e-2 else "growing" if x.real > 1e-3 else "axis"
        out.append((x, role))
    return out


def dist(x, Y, w):
    return min(abs(x - (y + 2j * w * k)) for y in Y for k in (-1, 0, 1)) if len(Y) else np.inf


def table():
    import glob
    outdir = sys.argv[2]; rows, cnt = [], []; groups = {}
    for f in sorted(glob.glob(os.path.join(outdir, "sol*", "*.json"))):
        j = json.load(open(f))
        if j.get("mutate"): continue
        groups.setdefault((j["solution"], j["D"]), {})[j["tag"]] = j
    for (sol, D), g in sorted(groups.items(), key=lambda t: (t[0][0], -(t[0][1] or 1e99))):
        cl = {t: classes(j["list"], j["omega"]) for t, j in g.items()}; w = next(iter(g.values()))["omega"]
        for t, j in g.items():
            for x, role in cl[t]:
                if x.imag < -1e-3 and abs(x.imag + w) > 1e-6: continue
                ref = "B" if "C" in g and "B" in g and (g["C"]["J"], g["C"]["M"]) == (g["B"]["J"], g["B"]["M"]) else "A"
                other = {"A": ("B", "C" if ref == "A" else None), "B": ("A", "C" if ref == "B" else None), "C": (None, ref), "S25": (None, "S33"), "S33": (None, "S25")}.get(t, (None, None))
                cb = dist(x, [y for y, _ in cl.get(other[0], [])], w) if other[0] in cl else None; cs = dist(x, [y for y, _ in cl.get(other[1], [])], w) if other[1] in cl else None
                rows.append((sol, "inf" if D is None else D, j["M"], j["J"], t, f"{x.real:.9f}", f"{x.imag:.9f}", role, "" if cb is None else f"{cb:.1e}", "" if cs is None else f"{cs:.1e}", j["name"].split("_M")[1].split("_a")[0], j["sha"]))
            gr = [x for x, r in cl[t] if r == "growing"]; edge = min((q[0] for q in cl[t] if not q[1].startswith("known")), key=lambda x: dist(x, [1j * w], w), default=None)
            kn = j["known"]; wd = j["winding"]; w1 = [v[0] for k, v in wd.items() if k != "hess_vs_lu"]
            cnt.append((sol, "inf" if D is None else D, t, j["M"], j["J"], j["s"], len(gr), "" if not w1 else "/".join(f"{v:.3f}" for v in w1), len(j["list"]), f"{max(v for v in kn.values()):.1e}",
                        f"{dist(edge, [1j * w], w):.3f}" if edge is not None else "", f"{min(x.real for x in gr):.4f}" if gr else "", f"{max([c[0] for c in j['context'] if c[0] <= j['line']], default=float('nan')):.3f}", f"{j['relres']:.1e}", "" if j["dDelta"] is None else f"{j['dDelta']:.1e}", f"{j['seconds']['build'] + j['seconds']['eig']:.0f}"))
    os.makedirs(os.path.dirname(os.path.abspath(kw["csv"])), exist_ok=True)
    with open(kw["csv"], "w") as h:
        h.write("solution,D,M,J,block,rate_re,rate_im,role,change_other_block,change_other_state,state_MJ,state_sha256\n")
        for r in rows: h.write(",".join(str(v) for v in r) + "\n")
    with open(kw["counts"], "w") as h:
        h.write("solution,D,block,M,J,s,growing_modes,winding_per_step,list_length,known_modes_off_by,nearest_to_i_omega,smallest_Re_growing,largest_Re_left_of_line,state_relres,state_dDelta_vs_table,seconds\n")
        for r in cnt: h.write(",".join(str(v) for v in r) + "\n")
    say(f"wrote {kw['csv']} ({len(rows)} rows) and {kw['counts']} ({len(cnt)} rows)")


def continue_state():
    """a state at another D by conv_v's Newton from a stored one, cut to the power J (the phase is turned by a quarter period for conv_v's gauge Re Y_(0,1) = 0 and back); the steps in D are --steps"""
    from conv_v import ConvV, newton
    st = State(sys.argv[2]); J = int(kw["J"]); out = kw["out"]; x = st.x[:J + 1]; ph = np.array([(1j) ** m for m in range(1, st.M + 1, 2)])
    z = (x[..., 0] + 1j * x[..., 1]) * ph[None, None, :]; x = np.stack([z.real, z.imag], -1)
    cur = np.concatenate([np.transpose(x, (1, 0, 2, 3)).ravel(), [st.w]]); D0 = st.D
    for D in (float(v) for v in kw["steps"].split(",")):
        q = ConvV(st.M, J, st.a, 1 / (D - 2)); cur, r, step = newton(q, cur, it=int(kw.get("it", 12)), show=True); say(f"D {D}: |R| {r:.1e} step {step:.1e} Delta {2 * np.pi / cur[-1]:.12f}")
        if r > 1e-11 * np.abs(cur).max(): say("did not converge"); sys.exit(1)
        y = cur[:-1].reshape(2, J + 1, st.K, 2); zc = (y[..., 0] + 1j * y[..., 1]) / ph[None, None, :]; y = np.transpose(np.stack([zc.real, zc.imag], -1), (1, 0, 2, 3))
        name = f"s{st.sol}_D{D:g}_M{st.M}_J{J}_a{st.a:g}"; fn = os.path.join(out, name + ".txt"); os.makedirs(out, exist_ok=True)
        with open(fn, "w") as h: h.write(f"{st.M}\n{J}\n{st.a!r}\n{float(cur[-1])!r}\n" + "\n".join(repr(float(v)) for v in y.ravel()) + "\n")
        say(f"wrote {fn}")


def files_of(indir, sol):
    """the stored states of solution sol, grouped by D string: {D: [(M, J, path), ...]} with the largest M first"""
    import glob
    import re
    g = {}
    for f in glob.glob(os.path.join(indir, f"s{sol}_D*_a*.txt")):
        m = re.match(rf"s{sol}_D([\d.]+|inf)_M(\d+)_J(\d+)_a", os.path.basename(f)); g.setdefault(m.group(1), []).append((int(m.group(2)), int(m.group(3)), f))
    return {d: sorted(v, key=lambda t: (-t[0], t[1])) for d, v in g.items()}


def batch():
    """for each D of the solutions: block A (J 60, the state's M) with winding at two step sizes, block B (J 60, M - 4, another scaling) with winding, block C (the other stored state at block B)"""
    import subprocess
    indir, outdir = sys.argv[2], sys.argv[3]; only = kw.get("only"); os.makedirs(os.path.join(outdir, "logs"), exist_ok=True); fails = 0
    for sol in (int(v) for v in kw["solutions"].split(",")):
        g = files_of(indir, sol)
        for d in sorted(g, key=lambda v: float("inf") if v == "inf" else float(v)):
            if only and d not in only.split(","): continue
            v = g[d]; v = sorted(v, key=lambda t: (-t[0], -t[1] if 'bigJ' in kw else t[1])); M, J, f = v[0]; JA, JB = int(kw.get("JA", 60)), int(kw.get("JB", 60)); MA = min(M, int(kw.get("MA", 99))); MB = int(kw["MB"]) if "MB" in kw else MA - 4
            jobs = [("A", f, JA, MA, 0.85, kw.get("walkA", "0.25,0.125")), ("B", f, JB, MB, float(kw.get("fracB", 0.7)), "0.25")]
            if len(v) > 1 and "noC" not in kw: jobs.append(("C", v[1][2], JB, MB, 0.7, None))
            for tag, path, Jb, Mb, frac, walk in jobs:
                name = f"s{sol}_D{d}_{tag}"; log = os.path.join(outdir, "logs", name + ".log")
                if os.path.exists(log) and "known modes" in open(log).read(): continue
                cmd = [sys.executable, os.path.abspath(__file__), "spectrum", path, f"--J={min(Jb, int(os.path.basename(path).split('_J')[1].split('_')[0]))}", f"--M={Mb}", f"--out={os.path.join(outdir, f'sol{sol}')}", f"--frac={frac}", f"--tag={tag}"] + ([f"--walk={walk}"] if walk else [])
                t0 = time.time(); r = subprocess.run(cmd, stdout=open(log, "w"), stderr=subprocess.STDOUT); fails += r.returncode != 0
                say(f"{name}: exit {r.returncode}, {time.time() - t0:.0f} s"); sys.stdout.flush()
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "check":
        bad = check()
        if len(sys.argv) > 2 and not sys.argv[2].startswith("--"):
            st = State(sys.argv[2]); J, M = int(kw.get("J", 30)), int(kw.get("M", 15)); r = known_check(st, J, M, float(kw.get("s", 1.0)))
            ok = all(v < float(kw.get("tol", 1e-6)) for v in r.values()); bad += not ok; say(f"  [{'ok' if ok else 'FAIL'}] the two known modes as vectors")
        say("PASS" if not bad else f"{bad} FAILED"); sys.exit(1 if bad else 0)
    if cmd == "spectrum": spectrum()
    if cmd == "batch": batch()
    if cmd == "continue": continue_state()
    if cmd == "table": table()
    if cmd not in ("check", "spectrum", "batch", "continue", "table"): sys.exit(__doc__)
