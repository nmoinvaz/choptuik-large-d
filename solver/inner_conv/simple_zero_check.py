#!/usr/bin/env python3
"""simple_zero_check.py: checks of proof/A_simple_zero.md (the multipliers' Jacobian is nonsingular) at M = 1 and 3 (#360).

The data are a = (A, wf, B3, C3) with D_(0,1) = -i A, D_(0,3) = C3 - i B3 and w = wf w_inf. At the zero of the convergent-
series system (conv_mp.py's closure), with the linearized recurrence written here in the model's variables (Y = P, S = Q, C):

  K0  the leading matrix A0 of the doubled system at u = 0, at random data: A0 (A0 - 1/2) = 0, so it is diagonalizable
      with eigenvalues 0 and 1/2 (section 2);
  K1  the recurrence against conv_mp.py's tangent columns (other variables, other code), every harmonic, j <= J;
  K2  the late coefficients of the M + 1 linearized series, d_j / 2^j = sum_k sum_m a_(k,m) Gamma(j + gamma_k - m): the
      (M + 1) x (M + 1) matrix L of a_(k,0) is nonsingular, two fit windows agree, and the other harmonics give L times
      the ratio of the eigenvector's components;
  K3  L against a central difference of the fitted amplitudes of the value series (step 1e-20);
  K4  planted: the theta shift D_(0,mu) -> i mu D_(0,mu) keeps the series convergent, so its column is zero;
  K5  the same Jacobian from the lateral jump J_nu = D+_nu - conj D+_-nu at xi = 0.2 (../inner_stokes/lateral_np.py,
      double precision; it starts from lateral.py's own truncated series at r0 and fits no late coefficient): it vanishes
      at the zero, and it is nonsingular beyond the difference error, |J^-1 (J(2h) - J(h))| < 0.1;
  K6  at M = 3, xi = 0.3: that matrix against the certified box's Jacobian (../proof/data/A_M_box_M3_1e-10.json), entry
      by entry. It is too ill-conditioned there (about 5e7) for double precision to decide its determinant.

K2 and K5 are two readings of DS; the map between L and the jump (the fast solutions at xi = 0.3) is not computed here.

    simple_zero_check.py [--M=1,3] [--J=200] [--prec=600] [--Jz=120] [--nc=13] [--csv=data/simple_zero.csv]
    simple_zero_check.py --mutate=leading|sign|moved|column|deep  exit 1 when a criterion fails

The CSV is data/simple_zero.csv, written by  simple_zero_check.py --csv=data/simple_zero.csv
--mutate=leading gives C(0) a variation (K0 fails). sign: one wrong sign in one product-rule term of the recurrence (K1,
K3). moved: A times 1.001, off the zero (K4, K5, K6). column: the box's B3 and C3 columns exchanged (K6).
The turn to the real axis is at |xi| <= 0.2, as in the certificate: turning at 0.3 (lateral_np.jump's r1 = 0.3) returns a
jump of order 10^3 at the M = 3 zero. deep: K5 at xi = 0.13, where the jump is below the double-precision noise (K5 fails).
Needs no 80-bit longdouble."""
import csv
import json
import os
import sys
import time

here = os.path.dirname(os.path.abspath(__file__))
for d in (here, os.path.join(here, "..", "inner_stokes"), os.path.join(here, "..", "proof")):
    sys.path.insert(0, d)
import mpmath as mp
from flint import acb, arb, arb_mat, ctx

import stokes_link as SL
from stokes_link_check import Model

BARS = dict(K0=1e-30, K1=1e-60, K2sv=0.01, K2win=1e-8, K2harm=1e-8, K3=1e-15, K4=1e-20, K5zero=1e-9, K5res=0.1, K6=1e-5)
JUMP_STEP = {1: 1e-5, 3: 1e-7}


def leading(M, mutate):
    """A0 = d/d(Z, W) of (H(Z), H_Z W + H_w w') at u = 0, by central differences at random data; returns max |A0 (A0 - 1/2)|"""
    mp.mp.dps = 120
    mod = Model(M); rng = __import__("random").Random(7)
    r = lambda: mp.mpc(rng.uniform(-1, 1), rng.uniform(-1, 1))
    w, dw = mp.mpf("3.9"), mp.mpf("0.7")
    Y = {m: r() for m in mod.odd}; dY = {m: r() for m in mod.odd}
    C = {n: mp.mpc(1 if n == 0 else 0) for n in mod.even}
    dC = {n: mp.mpc("0.001") if (mutate == "leading" and n == 2) else mp.mpc(0) for n in mod.even}
    S = {m: (1 + 1j * m * w) * Y[m] for m in mod.odd}
    dS = {m: (1 + 1j * m * w) * dY[m] + 1j * m * dw * Y[m] for m in mod.odd}
    Z = mod.pack(Y, S, C); W = mod.pack(dY, dS, dC); n = mod.n
    h, e = mp.mpf("1e-25"), mp.mpf("1e-25")

    def doubled(X):
        z, v = X[:n], X[n:]
        hp = mod.H(0, [a + e * b for a, b in zip(z, v)], w + e * dw); hm = mod.H(0, [a - e * b for a, b in zip(z, v)], w - e * dw)
        return mod.H(0, z, w) + [(a - b) / (2 * e) for a, b in zip(hp, hm)]

    X0 = Z + W; A0 = mp.matrix(2 * n, 2 * n)
    for k in range(2 * n):
        p, m = list(X0), list(X0); p[k] += h; m[k] -= h
        fp, fm = doubled(p), doubled(m)
        for i in range(2 * n):
            A0[i, k] = (fp[i] - fm[i]) / (2 * h)
    P = A0 * (A0 - mp.eye(2 * n) / 2)
    return max(abs(x) for x in P)


def series(M, D0, w, J, dirs, mutate=None):
    """the formal series Y_j (= D_j) for j <= J and, for every direction (dY0, dw), its derivative. Order by order:
    C_(m+1) = [C E]_m / (2 (m+1)), E = [Y Y]/2;  Y_(m+1) = (m S_m - acc/2 - T_m/2) / (m+1), acc = sum_(i=1..m) [C_i G_(m+1-i)],
    G_k = 2 k Y_k, T_m = -(2+s) S_m + [[C E] Y]_m;  S_(m+1) = (2m+3+s) Y_(m+1) - sum_(i=1..m+1) [C_i S_(m+1-i)]."""
    odd = list(range(-M, M + 1, 2)); even = list(range(-M - 1, M + 2, 2)); z = acb(0)
    s = {m: acb(0, m * w) for m in odd}

    def prod(X, Y, rows, ka, kb):
        return {r: sum((X[a] * Y[r - a] for a in ka if (r - a) in kb), z) for r in rows}

    def conv(X, Y, rows, ka, kb, i0, i1, k):          # sum over i0 <= i <= i1 of [X_i Y_(k-i)]
        out = {r: z for r in rows}
        for i in range(i0, i1 + 1):
            p = prod(X[i], Y[k - i], rows, ka, kb)
            for r in rows:
                out[r] += p[r]
        return out

    def mid(x):
        return {k: v.mid() for k, v in x.items()}

    Y0 = {m: z for m in odd}
    for k, d in enumerate(D0):
        nu = 2 * k + 1; Y0[nu] = d; Y0[-nu] = d.conjugate()
    one = {n: acb(1) if n == 0 else z for n in even}; nil = {n: z for n in even}
    Y, C, S, E, CE = [Y0], [one], [{m: (1 + s[m]) * Y0[m] for m in odd}], [], []
    T = []
    for dY0, dw in dirs:
        ds = {m: acb(0, m * dw) for m in odd}
        d0 = {m: dY0.get(m, z) for m in odd}
        T.append(dict(ds=ds, Y=[d0], C=[dict(nil)], S=[{m: (1 + s[m]) * d0[m] + ds[m] * Y0[m] for m in odd}], E=[], CE=[]))
    for m in range(J):
        E.append(mid({k: v / 2 for k, v in conv(Y, Y, even, odd, odd, 0, m, m).items()}))
        CE.append(mid(conv(C, E, even, even, even, 0, m, m)))
        CEY = conv(CE, Y, odd, even, odd, 0, m, m)
        G = [{mu: 2 * k * Y[k][mu] for mu in odd} for k in range(m + 1)]
        acc = conv(C, G + [None], odd, even, odd, 1, m, m + 1)
        Yn = mid({mu: (m * S[m][mu] - acc[mu] / 2 - (-(2 + s[mu]) * S[m][mu] + CEY[mu]) / 2) / (m + 1) for mu in odd})
        Y.append(Yn); C.append(mid({n: CE[m][n] / (2 * (m + 1)) for n in even}))
        low = conv(C, S + [None], odd, even, odd, 1, m, m + 1); top = prod(C[m + 1], S[0], odd, even, odd)
        S.append(mid({mu: (2 * (m + 1) + 1 + s[mu]) * Yn[mu] - top[mu] - low[mu] for mu in odd}))
        for t in T:
            ds, dY, dC, dS = t["ds"], t["Y"], t["C"], t["S"]
            a = conv(dY, Y, even, odd, odd, 0, m, m)
            t["E"].append(mid(a))                                          # [dY Y + Y dY] / 2 = [dY Y]
            a = conv(dC, E, even, even, even, 0, m, m); b = conv(C, t["E"], even, even, even, 0, m, m)
            sg = -1 if mutate == "sign" else 1
            t["CE"].append(mid({n: a[n] + sg * b[n] for n in even}))
            a = conv(t["CE"], Y, odd, even, odd, 0, m, m); b = conv(CE, dY, odd, even, odd, 0, m, m)
            dCEY = {mu: a[mu] + b[mu] for mu in odd}
            dG = [{mu: 2 * k * dY[k][mu] for mu in odd} for k in range(m + 1)]
            a = conv(dC, G + [None], odd, even, odd, 1, m, m + 1); b = conv(C, dG + [None], odd, even, odd, 1, m, m + 1)
            dTm = {mu: -(2 + s[mu]) * dS[m][mu] - ds[mu] * S[m][mu] + dCEY[mu] for mu in odd}
            dYn = mid({mu: (m * dS[m][mu] - (a[mu] + b[mu]) / 2 - dTm[mu] / 2) / (m + 1) for mu in odd})
            dY.append(dYn); dC.append(mid({n: t["CE"][m][n] / (2 * (m + 1)) for n in even}))
            a = conv(dC, S + [None], odd, even, odd, 1, m, m + 1); b = conv(C, dS + [None], odd, even, odd, 1, m, m + 1)
            c = prod(dC[m + 1], S[0], odd, even, odd); d = prod(C[m + 1], dS[0], odd, even, odd)
            dS.append(mid({mu: (2 * (m + 1) + 1 + s[mu]) * dYn[mu] + ds[mu] * Yn[mu] - a[mu] - b[mu] - c[mu] - d[mu] for mu in odd}))
    return Y, [t["Y"] for t in T]


def directions(M, w_inf):
    """(dY0, dw) of d/dA, d/dwf, d/dB3, d/dC3"""
    i = acb(0, 1)
    out = [({1: -i, -1: i}, arb(0)), ({}, w_inf)]
    if M == 3:
        out += [({3: -i, -3: i}, arb(0)), ({3: acb(1), -3: acb(1)}, arb(0))]
    return out


def tomp(x):
    d = int(ctx.prec * 0.30103)
    return mp.mpc(x.real.mid().str(d, radius=False), x.imag.mid().str(d, radius=False))


def late(seqs, gam, modes, J, nc, window):
    """the matrix a_(k,0) (modes x series) from harmonic modes[k] of each series, by least squares over j0 <= j <= j1, and the
    largest residual. The design matrix is that of stokes_link.fit, factored once (Gram-Schmidt) at twice the digits of the
    data: at M = 3 its columns are too nearly dependent for mpmath's qr_solve at the data's precision."""
    j0, j1 = J - window[0], J - window[1]
    L = mp.matrix(len(gam), len(seqs)); res = mp.mpf(0)
    with mp.workdps(2 * mp.mp.dps):
        cols = [(k, m) for k in range(len(gam)) for m in range(nc + 1)]
        scale = [1 / mp.gamma(j + mp.re(gam[0])) for j in range(j0, j1 + 1)]
        Q, R = [], [[mp.mpc(0)] * len(cols) for _ in cols]
        for c, (k, m) in enumerate(cols):
            v = [mp.gamma(j + gam[k] - m) * scale[j - j0] for j in range(j0, j1 + 1)]
            for a, q in enumerate(Q):
                R[a][c] = mp.fdot(v, q, conjugate=True)
                v = [x - R[a][c] * y for x, y in zip(v, q)]
            R[c][c] = mp.sqrt(mp.fsum(abs(x) ** 2 for x in v))
            Q.append([x / R[c][c] for x in v])
        cache = {}
        for q, sq in enumerate(seqs):
            for k, mu in enumerate(modes):
                if (mu, q) not in cache:
                    b = [tomp(sq[j][mu]) / mp.mpf(2) ** j * scale[j - j0] for j in range(j0, j1 + 1)]
                    y, r = [], list(b)
                    for col in Q:
                        y.append(mp.fdot(r, col, conjugate=True))
                        r = [u - y[-1] * v for u, v in zip(r, col)]
                    x = [mp.mpc(0)] * len(cols)
                    for c in reversed(range(len(cols))):
                        x[c] = (y[c] - mp.fsum(R[c][d] * x[d] for d in range(c + 1, len(cols)))) / R[c][c]
                    cache[mu, q] = x
                    res = max(res, max(abs(u) / abs(v) for u, v in zip(r, b) if v != 0))
                L[k, q] = cache[mu, q][cols.index((k, 0))]
    return L, float(res)


def smallest_sv(L):
    """smallest singular value after scaling rows, then columns, to unit length"""
    A = L.copy()
    for i in range(A.rows):
        n = mp.sqrt(sum(abs(A[i, j]) ** 2 for j in range(A.cols)))
        for j in range(A.cols):
            A[i, j] /= n
    for j in range(A.cols):
        n = mp.sqrt(sum(abs(A[i, j]) ** 2 for i in range(A.rows)))
        for i in range(A.rows):
            A[i, j] /= n
    return float(min(mp.svd_c(mp.matrix(A), compute_uv=False)))


def column_diff(A, B):
    """largest |A - B| in a column, relative to that column of B"""
    return float(max(max(abs(A[i, j] - B[i, j]) for i in range(B.rows)) / max(abs(B[i, j]) for i in range(B.rows)) for j in range(B.cols)))


def jump_jacobian(M, p, w_inf, h, x1):
    """(g, dg/dp) for g = (Re J1, Im J1, ..) at xi = x1 and p = (A, wf, B3, C3), dg/dp by central differences, double
    precision: the ray 3 pi / 8 to |xi| = min(x1, 0.2), the arc to the real axis, and for x1 > 0.2 the axis to x1 (the
    certificate's path at x1 = 0.3)."""
    import numpy as np
    import lateral_np as LN

    def g(q):
        d = mp.mp.dps
        w, phi, r0 = q[1] * w_inf, 3 * np.pi / 8, 0.1 if M == 1 else 0.085
        Y0, _, _ = LN.series_data(LN.Fharm(q[0], *(q[2:] or (0.0, 0.0))), w, M, r0 * np.exp(1j * phi), True)
        nm = LN.NP(M, w, True)
        r = min(x1, 0.2)
        Y = nm.path(Y0, [("ray", phi, r0, r), ("arc", r, phi, 0.0)] + ([("real", r, x1)] if x1 > r else []), rtol=3e-14, atol=1e-20)
        mp.mp.dps = d                                       # lateral_np sets its own precision
        D = {mu: Y[k] for k, mu in enumerate(nm.odd)}
        J = [D[nu] - np.conj(D[-nu]) for nu in range(1, M + 1, 2)]
        return [float(x) for z in J for x in (z.real, z.imag)]

    cols = []
    for k in range(len(p)):
        a, b = list(p), list(p); a[k] += h; b[k] -= h
        cols.append([(x - y) / (2 * h) for x, y in zip(g(a), g(b))])
    return mp.matrix(g(p)), mp.matrix([[cols[k][i] for k in range(len(p))] for i in range(len(p))])


def box_jacobian(mutate):
    """d g / d p of the certified M = 3 box: its tilted columns d g / d x over the box times T^-1 (midpoints)"""
    import certify_M as CM
    bx = json.load(open(os.path.join(here, "..", "proof", "data", "A_M_box_M3_1e-10.json")))
    old = ctx.prec; ctx.prec = CM.KPREC
    s = CM.CS.SysM(3); ell = CM.jump_rows(s)
    _, _, _, var = CM.CL.load_lohner(bx["sets"])
    Jx = arb_mat(CM.apply_var(ell, var))
    T = arb_mat(CM.T_matrix([[arb(x) for x in r] for r in bx["C"]], 3))
    D = Jx * T.inv()
    out = mp.matrix([[float(D[i, j].mid()) for j in range(4)] for i in range(4)])
    rad = float(max(float(D[i, j].rad()) / max(abs(out[k, j]) for k in range(4)) for i in range(4) for j in range(4)))
    ctx.prec = old
    if mutate == "column":
        for i in range(4):
            out[i, 2], out[i, 3] = out[i, 3], out[i, 2]
    return out, rad, [float(arb(x).mid()) for x in bx["p"]]


def run(M, opt, rows, fails):
    J, prec, Jz, nc, mutate = opt["J"], opt["prec"], opt["Jz"], opt["nc"], opt["mutate"]
    t0 = time.time()

    def row(check, key, value):
        rows.append((M, check, key, value)); print(f"M {M} {check} {key} {value}", flush=True)

    def bar(check, ok, key, value):
        row(check, key, value)
        if not ok:
            fails.append(f"M{M}:{check}:{key}"); print(f"FAIL M {M} {check} {key} {value}", flush=True)

    x = leading(M, mutate)
    bar("K0", x < BARS["K0"], "max_abs_A0_A0_minus_half", mp.nstr(x, 3))
    if mutate == "leading":
        return

    ctx.prec = prec; mp.mp.dps = int(prec * 0.30103)
    conv, D0, w, _ = SL.zero(M, prec, Jz)
    w_inf = SL.W0_arb()
    if mutate == "moved":
        D0 = [(D0[0] * arb("1.001")).mid()] + D0[1:]
    p = [-float(D0[0].imag.mid()), float((w / w_inf).mid())]
    if M == 3:
        p += [-float(D0[1].imag.mid()), float(D0[1].real.mid())]
    row("zero", "A", (-D0[0].imag).str(30, radius=False)); row("zero", "omega", w.str(30, radius=False))

    dirs = directions(M, w_inf)
    shift = ({s * (2 * k + 1): acb(0, s * (2 * k + 1)) * (d if s > 0 else d.conjugate()) for k, d in enumerate(D0) for s in (1, -1)}, arb(0))
    Y, T = series(M, D0, w, J, dirs + [shift], mutate)
    W, Ws = T[:-1], T[-1]

    # K1: conv_mp's columns are d/dw, d/d(Im D_01), d/d(Re D_03), d/d(Im D_03)
    D = conv.run(D0, w, J)
    worst = 0.0
    for j in range(J + 1):
        flat = list(D.w[j])
        for mu in range(-M, M + 1, 2):
            i = conv.o.index(mu) * conv.n
            theirs = [-flat[i + 2], flat[i + 1] * w_inf] + ([-flat[i + 4], flat[i + 3]] if M == 3 else [])
            for q, v in enumerate(theirs):
                size = max(abs(W[q][j][m]).mid() for m in range(-M, M + 1, 2))
                if size != 0:
                    worst = max(worst, float((abs(W[q][j][mu] - v).mid() / size).mid()))
    bar("K1", worst < BARS["K1"], "recurrence_vs_conv_mp_rel", f"{worst:.3e}")

    nus, Ev, V = SL.transport(D0, w, M)
    mp.mp.dps = int(prec * 0.30103)
    order = sorted(range(len(nus)), key=lambda k: (float(mp.im(Ev[k])), float(mp.re(Ev[k]))))
    gam = [mp.mpf(1) / 2 - Ev[k] / 2 for k in order]
    vec = [{nu: V[i, k] for i, nu in enumerate(nus)} for k in order]
    modes = [max(nus, key=lambda nu: abs(v[nu])) for v in vec]
    for k, g in enumerate(gam):
        row("K2", f"gamma{k}_harmonic{modes[k]}", mp.nstr(g, 12))
    L, res = late(W, gam, modes, J, nc, (70, 0))
    L2, _ = late(W, gam, modes, J, nc, (90, 20))
    n = len(gam)
    for k in range(n):
        for q in range(n):
            row("K2", f"L_{k}{q}", mp.nstr(L[k, q], 12))
    row("K2", "fit_residual", f"{res:.3e}")
    sv = smallest_sv(L)
    bar("K2", sv > BARS["K2sv"], "smallest_singular_value_equilibrated", f"{sv:.4f}")
    x = column_diff(L2, L)
    bar("K2", x < BARS["K2win"], "two_windows_rel", f"{x:.3e}")
    worst = 0.0
    for mu in nus:
        other, _ = late(W, gam, [mu] * n, J, nc, (70, 0))
        pred = mp.matrix([[L[k, q] * vec[k][mu] / vec[k][modes[k]] for q in range(n)] for k in range(n)])
        worst = max(worst, column_diff(other, pred))
    bar("K2", worst < BARS["K2harm"], "other_harmonics_vs_eigenvector_rel", f"{worst:.3e}")

    h = arb("1e-20"); fd = []
    for dY0, dw in dirs:
        side = []
        for sg in (1, -1):
            D1 = [(d + sg * h * dY0.get(2 * k + 1, acb(0))).mid() for k, d in enumerate(D0)]
            side.append(series(M, D1, (w + sg * h * dw).mid(), J, [])[0])
        fd.append([{mu: (a[mu] - b[mu]) / (2 * h) for mu in a} for a, b in zip(*side)])
    Lfd, _ = late(fd, gam, modes, J, nc, (70, 0))
    x = column_diff(Lfd, L)
    bar("K3", x < BARS["K3"], "central_difference_vs_L_rel", f"{x:.3e}")

    col, _ = late([Ws], gam, modes, J, nc, (70, 0))
    x = float(max(abs(col[k, 0]) / max(abs(L[k, q]) for q in range(n)) for k in range(n)))
    bar("K4", x < BARS["K4"], "shift_column_over_L", f"{x:.3e}")

    x1, h = (0.13 if mutate == "deep" else 0.2), JUMP_STEP[M]
    g0, jj = jump_jacobian(M, p, float(w_inf.mid()), h, x1)
    _, jj2 = jump_jacobian(M, p, float(w_inf.mid()), 2 * h, x1)
    names = ["A", "wf", "B3", "C3"][:n]
    row("K5", "xi1", f"{x1:g}"); row("K5", "difference_step", f"{h:g}")
    for i in range(n):
        for k in range(n):
            row("K5", f"dg{i}_d{names[k]}", mp.nstr(jj[i, k], 12))
    x = float(max(abs(v) for v in mp.lu_solve(jj, g0)))
    bar("K5", x < BARS["K5zero"], "newton_step_of_jump_at_zero", f"{x:.3e}")
    x = float(mp.mnorm(mp.inverse(jj) * (jj2 - jj), mp.inf))
    bar("K5", x < BARS["K5res"], "norm_inverse_times_step_difference", f"{x:.3e}")
    row("K5", "smallest_singular_value_equilibrated", f"{smallest_sv(jj):.4e}")
    row("K5", "determinant", mp.nstr(mp.det(jj), 6))

    if M == 3:
        box, rad, pb = box_jacobian(mutate)
        _, far = jump_jacobian(M, p, float(w_inf.mid()), 1e-8, 0.3)
        row("K6", "point_vs_box_centre", f"{max(abs(a - b) for a, b in zip(p, pb)):.3e}")
        row("K6", "box_enclosure_radius_rel", f"{rad:.3e}")
        row("K6", "box_determinant", mp.nstr(mp.det(box), 6))
        row("K6", "box_smallest_singular_value_equilibrated", f"{smallest_sv(box):.4e}")
        x = column_diff(far, box)
        bar("K6", x < BARS["K6"], "jump_vs_certified_jacobian_rel", f"{x:.3e}")
        row("K6", "norm_inverse_certified_times_difference", f"{float(mp.mnorm(mp.inverse(box) * (far - box), mp.inf)):.3e}")
    print(f"M {M} done in {time.time() - t0:.0f} s", flush=True)


def main():
    opt = dict(M="1,3", J=200, prec=600, Jz=120, nc=13, csv=None, mutate=None)
    for a in sys.argv[1:]:
        k, _, v = a.lstrip("-").partition("=")
        if k not in opt:
            raise SystemExit(__doc__)
        opt[k] = int(v) if isinstance(opt[k], int) else v
    if opt["mutate"] not in (None, "leading", "sign", "moved", "column", "deep"):
        raise SystemExit(__doc__)
    rows, fails = [], []
    for M in (int(x) for x in opt["M"].split(",")):
        run(M, opt, rows, fails)
    if opt["csv"] and not opt["mutate"]:
        with open(opt["csv"], "w", newline="") as f:
            out = csv.writer(f, lineterminator="\n"); out.writerow(["M", "check", "key", "value"]); out.writerows(rows)
    print(f"{len(fails)} criteria failed: {' '.join(fails)}" if fails else "all criteria passed")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
