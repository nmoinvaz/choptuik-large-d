"""Bordering the horizon recurrence of the M = 3 join at the orders of a small divisor (#89, notes/FACTORED_FORM_S.md 13.9).

The recurrence of `join2_krawczyk.horizon` divides by L_k = w D_o + diag(k alpha - beta) at order k. For k in a border set B, with
the SVD L_k = sum_j sigma_j u_j v_j^T (sigma_3 the smallest), P_k = s_k v + W y_k with s_k a new join unknown, y_k (2 numbers)
solved from the rows U2^T (L_k P_k + r_k) = 0, and the row R_k = u^T (L_k P_k + r_k) added to the join. The system is
F_b(z, s) = (F, R_k) = 0 in the 10 + |B| unknowns (z, s). The page of 13.9 and border_system.md give why its zeros are 13.1's.
All runs: python-flint, one process, tails not included (the series to order --ks, centre to --K), from solver/factored_s/.

    --check --state=Z.json [--ks= --K= --bits= --D=, default the state's own] [--border=27] [--mutate=NAME]
        (1) the bordered recurrence with B empty equals join2_krawczyk.horizon (F and J); (2) with B = {k}, at its own s, it gives
        the stored series and R_k = 0; (3) the Schur complement of J_b over the new rows equals 13.1's J; (4) Newton on the bordered
        system from a start moved by 1e-3 ends at the stored zero; (5) |B2^-1| < 3. Exit 0 iff all pass.
        --mutate=row: the border rows dropped in Newton; --mutate=vec: the largest singular pair in place of the smallest (the same
        zero, a larger |B2^-1|, which part (5) catches); --mutate=shift is on --measure: the impulse one order later.
    --measure --state=Z.json --border=none|27|24:30 --orders=12,16,19,20,24,27 [--fields=Q,P,c,X --comps=0 --rho=0.51,0.54]
        the columns of the bordered recurrence's Green function at fixed (z, s) (tangent seeds in the outputs), their weighted norm at
        weights rho over rho^order, and what a unit impulse of weighted norm does to the join unknowns (Y_b dF_b/dy G_b e). --csv.
    --newton --state=DIR/z_D.json --D=50.2759 --border=27 [--unbordered]
        Newton on the bordered system at another D (the start is the stored solution of that D; the vectors u, v are those of L_k at it).
    --diag --state=Z.json --from=12 --qmax=40 --csv=D.csv
        sigma_min, kappa, |L_q^-1| and its best diagonal scaling for q = 0..qmax, with the products of |L_q^-1| from --from.
    --profile --state=Z.json --impulses=X:0:12,X:0:19 [--border=none|24:30] --csv=P.csv
        the response of the recurrence to one unit impulse at each order q (max over the fields), per order and weighted by 0.54^q.
Each control exits 1 unless said otherwise.

Tables: --measure writes join2_border_measure.csv (orders 12 to 27, --rho=0.51,0.54; borders 27, 24:30, none, appended) and
join2_border_rho.csv (orders 12, 19 of X, --rho=0.51,0.54,0.57,0.60,0.64,0.68,0.72; borders none, 24:30), --newton
join2_border_newton.csv, --diag join2_border_diag.csv, --profile join2_border_profile_none.csv and join2_border_profile_b2430.csv.
"""
import csv
import json
import os
import sys
import time

import numpy as np
from flint import arb, arb_mat

import join2_krawczyk as K
import join2_radii as RR
from join2_krawczyk import Om, Ser, conv, convc, inv_mat, padd, pdiv, pscl, psub, pzero, zeros

FIELDS = ("Q", "P", "c", "X")


class OmB(Om):
    """omega as a parameter whose tangent column may be absent (io None)"""

    def mv(self, Mat, a):
        v = Mat.dot(a[0])
        t = self.v * Mat.dot(a[1])
        if self.io is not None:
            t[:, self.io] = t[:, self.io] + v
        return (self.v * v, t)


def addcol(d, io, v):
    if io is not None:
        d[:, io] = d[:, io] + v


def horizon_b(n, M, ks, om, Q0, Do, De, border=None, inj=None, mut=""):
    """join2_krawczyk.horizon at a = 0 with the orders of `border` (dict k -> dict(u, v, W, U2, s, col)) bordered. The tangent
    columns are those of Q0 (the parameters, om.io) plus col of each border order (s_k); inj (dict field -> (ks + 4, M) array)
    is added to the value of that field's output at that order, as in join2_radii.run_green. Returns the
    series U, V, c, G, X and Rk, k -> (row value, row tangent (nt,)), the row u^T (L_k P_k + r_k)."""
    nt = Q0[1].shape[1]
    border = border or {}
    K_ = ks + 3
    h = [arb(1), arb(-1), arb(0)]
    e = [arb(1), arb(-2), arb(1)]
    zl = zeros(K_)
    zl[0] = arb(1)
    zl[1] = arb(-1)
    U, V, X, G, c, q, dU, dV, hc1, hce, cVV, cUV = (Ser(K_ + 1, M, nt) for _ in range(12))
    one = zeros(M) + 1
    c.set(0, (one, zeros(M, nt)))
    nm1 = n - 1
    Qn = Q0
    Ainv = None
    Rk = {}
    for k in range(0, ks + 1):
        if inj is not None:
            Qn = (Qn[0] + inj["Q"][k], Qn[1])
        U.set(k, pscl(Qn, arb(1) / 2))
        V.set(k, pscl(Qn, -arb(1) / 2))
        UU = conv(U, U, k)
        VV = conv(V, V, k)
        zVV = padd(pscl(VV, zl[0]), convc(zl, cVV, k, 1, k) if k >= 1 else pzero(M, nt))
        UV = conv(U, V, k)
        cUVk = padd(conv(c, cUV, k, 1, k) if k >= 1 else pzero(M, nt), UV)
        q.set(k, psub(pscl(padd(UU, zVV), arb(1) / 2), cUVk))
        rhs = padd(q.get(k), conv(q, X, k, 1, k)) if k >= 1 else q.get(0)
        q0 = q.get(0)
        if k == 0:
            Am = om.v * De - np.diag(nm1 + q0[0])
            Ainv = inv_mat(Am)
        xv = Ainv.dot(rhs[0])
        d = -q0[1] * xv[:, None]
        addcol(d, om.io, De.dot(xv))
        X.set(k, (xv, Ainv.dot(rhs[1] - d)))
        if inj is not None:
            X.set(k, padd(X.get(k), (inj["X"][k], zeros(M, nt))))
        cX = conv(c, X, k)
        GX = conv(G, X, k, 0, k - 1) if k >= 1 else pzero(M, nt)
        X0 = X.get(0)
        G.set(k, pdiv(psub(pscl(cX, -nm1), GX), (X0[0] + 1, X0[1])))
        s = pscl(G.get(k), -arb(1) / 2)
        for i in range(1, min(k, 2) + 1):
            s = psub(s, pscl(c.get(k - i + 1), h[i] * (k - i + 1)))
        c.set(k + 1, pscl(s, 1 / (h[0] * (k + 1))))
        if inj is not None:
            c.set(k + 1, padd(c.get(k + 1), (inj["c"][k + 1], zeros(M, nt))))
        j = k + 1
        t1 = pscl(c.get(j), h[0])
        t2 = pscl(c.get(j), h[0])
        for i in (1, 2):
            if j - i >= 0:
                t2 = padd(t2, pscl(c.get(j - i), h[i]))
                if j - i >= 1:
                    t1 = padd(t1, pscl(c.get(j - i), h[i]))
        hc1.set(j, t1)
        hce.set(j, (t2[0] - (e[j] if j < 3 else 0), t2[1]))
        if k >= 1:
            dU.set(k - 1, pscl(U.get(k), k))
            dV.set(k - 1, pscl(V.get(k), k))
        t1 = pscl(padd(conv(hc1, dU, k, 1, k), conv(hce, dV, k, 1, k)), 2) if k >= 1 else pzero(M, nt)
        zV = convc(zl, V, k)
        UzV = padd(U.get(k), zV)
        r = padd(t1, om.mv(Do, UzV))
        r = psub(r, padd(conv(G, U, k), conv(G, V, k)))
        r = padd(r, zV)
        r = psub(r, pscl(conv(c, U, k), nm1))
        c1, G0 = c.get(1), G.get(0)
        dk = psub(pscl(c1, 2 * k), G0)
        dkv = dk[0] + (k - (n / 2 - 1))
        Lm = om.v * Do + np.diag(dkv)
        if k in border:
            b = border[k]
            u, v, W, U2, sk, col = b["u"], b["v"], b["W"], b["U2"], b["s"], b["col"]
            B2 = U2.T.dot(Lm).dot(W)
            B2i = inv_mat(B2)
            Lv = Lm.dot(v)
            U2Lv = U2.T.dot(Lv)
            y = -B2i.dot(U2.T.dot(r[0]) + sk * U2Lv)
            Pv = sk * v + W.dot(y)
            dd = dk[1] * Pv[:, None]
            addcol(dd, om.io, Do.dot(Pv))
            rt = r[1] + dd
            dy = -B2i.dot(U2.T.dot(rt))
            if col is not None:
                dy[:, col] = dy[:, col] - B2i.dot(U2Lv)
            Pt = W.dot(dy)
            if col is not None:
                Pt[:, col] = Pt[:, col] + v
            P = (Pv, Pt)
            Rk[k] = (u.dot(Lm.dot(Pv) + r[0]), u.dot(Lm.dot(Pt) + rt))
        else:
            Linv = inv_mat(Lm)
            Pv = Linv.dot(-r[0])
            d = dk[1] * Pv[:, None]
            addcol(d, om.io, Do.dot(Pv))
            P = (Pv, Linv.dot(-r[1] - d))
        if inj is not None:
            P = (P[0] + inj["P"][k], P[1])
        U.set(k, padd(U.get(k), pscl(P, arb(1) / 2)))
        V.set(k, padd(V.get(k), pscl(P, arb(1) / 2)))
        if k >= 1:
            dU.set(k - 1, pscl(U.get(k), k))
            dV.set(k - 1, pscl(V.get(k), k))
        cVV.set(k, conv(V, V, k))
        cUV.set(k, conv(U, V, k))
        dU.set(k, pzero(M, nt))
        dV.set(k, pzero(M, nt))
        s = pzero(M, nt)
        for i in range(0, min(k, 2) + 1):
            m = k - i
            s = padd(s, pscl(psub(dU.get(m), conv(c, dV, m)), h[i]))
        A0 = psub(padd(pscl(s, -2), om.mv(Do, U.get(k))), conv(G, V, k))
        Qn = pscl(A0, 1 / (2 * h[0] * (k + 1)))
    return U, V, c, G, X, Rk


# ---------------------------------------------------------------- the border data

def parse_border(txt):
    if txt in ("", "none"):
        return []
    out = []
    for part in txt.split(","):
        if ":" in part:
            a, b = part.split(":")
            out += list(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return sorted(set(out))


def series_values(Jn, z):
    """the unbordered series at the point (values only): U, V, c, G, X"""
    n, M = Jn.n, Jn.M
    om_v = Jn.tp / z[3 * M]
    Q0 = (2 * z[2 * M:3 * M], zeros(M, 1))
    return K.horizon(n, M, Jn.ks, K.Om(om_v, 0), Q0, Jn.Do, Jn.De)


def Lk_float(Jn, z, k, ser=None):
    """L_k at the point as a float64 matrix (midpoints)"""
    U, V, c, G, X = ser if ser is not None else series_values(Jn, z)
    M, n = Jn.M, Jn.n
    om_v = Jn.tp / z[3 * M]
    c1, G0 = c.v[1], G.v[0]
    L = np.array([[float((om_v * Jn.Do[i, j]).mid()) for j in range(M)] for i in range(M)])
    for i in range(M):
        L[i, i] += float((2 * k * c1[i] - G0[i] + (k - (n / 2 - 1))).mid())
    return L


def make_border(Jn, z, orders, mut="", ser=None):
    """dict k -> dict(u, v, W, U2, s, col): the singular pair of L_k at the point (smallest, or with mut == 'vec' the largest), the
    bases made of the other two, s the value of the series' P_k in the basis [v | W]"""
    if not orders:
        return {}
    ser = ser if ser is not None else series_values(Jn, z)
    U, V = ser[0], ser[1]
    out = {}
    for j, k in enumerate(orders):
        L = Lk_float(Jn, z, k, ser)
        Us, S, Vt = np.linalg.svd(L)
        if mut == "vec":
            a, rest = 0, [1, 2]
        else:
            a, rest = 2, [0, 1]
        arr = lambda x: np.array([arb(float(t)) for t in x], dtype=object)
        u, v = arr(Us[:, a]), arr(Vt[a])
        W = np.array([[arb(float(Vt[r][i])) for r in rest] for i in range(3)], dtype=object)
        U2 = np.array([[arb(float(Us[i, r])) for r in rest] for i in range(3)], dtype=object)
        P = U.v[k] + V.v[k]
        Bv = arb_mat([[v[i], W[i, 0], W[i, 1]] for i in range(3)])
        sol = Bv.solve(arb_mat([[P[i]] for i in range(3)]))
        out[k] = dict(u=u, v=v, W=W, U2=U2, s=sol[0, 0].mid(), col=None, sigma=S[a], sigmas=S)
    return out


# ---------------------------------------------------------------- rows of the bordered join

def rows_b(Jn, z, border, jac=True, imps=None, centre=None):
    """(F, R_k values) and for jac the matrix J_b (10 + m square, columns z then s_k in increasing k) of the bordered join with
    the border's s values; tails not included. Values: array of 10 + m. centre: a precomputed (pp, mm, cc, bb)."""
    M, n = Jn.M, Jn.n
    p1, c0, mh, Dl = z[:M], z[M:2 * M], z[2 * M:3 * M], z[3 * M]
    om_v = Jn.tp / Dl
    ks_b = sorted(border)
    m = len(ks_b)
    ntH, ntC = (M + 1 + m, 2 * M + 1) if jac else (1, 1)
    Q0t = zeros(M, ntH)
    p1t, c0t = zeros(M, ntC), zeros(M, ntC)
    if jac:
        for i in range(M):
            Q0t[i, i] = arb(2)
            p1t[i, i] = arb(1)
            c0t[i, M + i] = arb(1)
    bd = {k: dict(border[k], col=(M + 1 + j if jac else None)) for j, k in enumerate(ks_b)}
    U, V, c, G, X, Rk = horizon_b(n, M, Jn.ks, OmB(om_v, M if jac else None), (2 * mh, Q0t), Jn.Do, Jn.De, border=bd)
    pp, mm, cc, bb = centre if centre is not None else K.centre(n, M, Jn.K, K.Om(om_v, 2 * M if jac else 0), (p1, p1t), (c0, c0t), Jn.Do, Jn.De)
    Uh, Vh, ch = (K.sum_series(S, Jn.tl, Jn.ks) for S in (U, V, c))
    pc, mc, cc_ = (K.sum_series(S, Jn.xl, Jn.K) for S in (pp, mm, cc))
    ph = pscl(padd(Uh, pscl(Vh, Jn.xl)), arb(1) / 2)
    mhh = pscl(psub(Uh, pscl(Vh, Jn.xl)), arb(1) / 2)
    Fv = np.concatenate([ph[0] - pc[0], mhh[0] - mc[0], ch[0] - cc_[0], [np.dot(Jn.sin, p1)], [Rk[k][0] for k in ks_b]])
    Jn.last = dict(U=U, V=V, c=c, G=G, X=X, pp=pp, mm=mm, cc=cc, bb=bb, Rk=Rk)
    if not jac:
        return Fv, None
    L = 3 * M + 1
    J = zeros(L + m, L + m)
    dwdD = -om_v / Dl
    for blk, (hh, cn) in enumerate(((ph, pc), (mhh, mc), (ch, cc_))):
        r0 = blk * M
        J[r0:r0 + M, 0:M] = -cn[1][:, 0:M]
        J[r0:r0 + M, M:2 * M] = -cn[1][:, M:2 * M]
        J[r0:r0 + M, 2 * M:3 * M] = hh[1][:, 0:M]
        J[r0:r0 + M, 3 * M] = (hh[1][:, M] - cn[1][:, 2 * M]) * dwdD
        for j in range(m):
            J[r0:r0 + M, L + j] = hh[1][:, M + 1 + j]
    J[3 * M, 0:M] = Jn.sin
    for j, k in enumerate(ks_b):
        Rt = Rk[k][1]
        J[L + j, 2 * M:3 * M] = Rt[0:M]
        J[L + j, 3 * M] = Rt[M] * dwdD
        for j2 in range(m):
            J[L + j, L + j2] = Rt[M + 1 + j2]
    return Fv, J


def scales(Jn, ks_b, rho):
    """row scales R and column scales C of 13.4 for z, and rho^k, rho^-k for the rows R_k and the unknowns s_k"""
    R, C = K.scale_vectors(Jn.n, Jn.M)
    R = np.concatenate([R, np.array([rho ** k for k in ks_b], dtype=object)])
    C = np.concatenate([C, np.array([rho ** (-k) for k in ks_b], dtype=object)])
    return R, C


def scaled_b(Jn, z, border, rho, jac=True, centre=None):
    F, J = rows_b(Jn, z, border, jac=jac, centre=centre)
    R, C = scales(Jn, sorted(border), rho)
    Fs = np.array([R[i] * F[i] for i in range(len(F))], dtype=object)
    if not jac:
        return Fs, None, R, C
    Js = np.array([[R[i] * J[i, j] * C[j] for j in range(len(F))] for i in range(len(F))], dtype=object)
    return Fs, Js, R, C


def newton_b(Jn, z, border, rho, steps=8, log=print, tol=None, drop_row=False):
    """Newton on the bordered scaled system from z and the border's s; returns z, border (s updated), the history of max|F_b|.
    drop_row: the border rows are left out and s stays (control)."""
    z = K.mids(z)
    ks_b = sorted(border)
    L = len(z)
    hist = []
    for it in range(steps):
        Fs, Js, R, C = scaled_b(Jn, z, border, rho)
        f = max(abs(x.mid()) for x in Fs)
        hist.append(f)
        if drop_row:
            idx = list(range(L))
        else:
            idx = list(range(L + len(ks_b)))
        A = arb_mat([[Js[i, j].mid() for j in idx] for i in idx])
        dy = A.solve(arb_mat([[Fs[i].mid()] for i in idx]))
        nd = arb(0)
        for j, i in enumerate(idx):
            step = -C[i].mid() * dy[j, 0].mid()
            nd = max(nd, abs(step))
            if i < L:
                z[i] = (z[i] + step).mid()
            else:
                k = ks_b[i - L]
                border[k]["s"] = (border[k]["s"] + step).mid()
        log("  newton_b step %d: max|F_b,s| %s  max|dx| %s" % (it, f.str(3, radius=False), nd.str(3, radius=False)))
        if tol is not None and nd < tol:
            break
    Fs, _, _, _ = scaled_b(Jn, z, border, rho, jac=False)
    hist.append(max(abs(x.mid()) for x in Fs))
    return z, border, hist


def maxdiff(a, b):
    return max(abs(x - y).upper() for x, y in zip(a, b))


# ---------------------------------------------------------------- checks

def f_of(x):
    return float(x.mid().str(25, radius=False))


def perturbed(Jn, z, delta, seed=1):
    """z moved by delta in each scaled unknown, with fixed pseudo-random signs and sizes"""
    R, C = K.scale_vectors(Jn.n, Jn.M)
    rs = np.random.RandomState(seed).uniform(-1, 1, len(z))
    return np.array([(z[i] + C[i] * arb(float(delta * rs[i]))).mid() for i in range(len(z))], dtype=object)


def zdiff(a, b):
    return max(abs(x - y).upper() for x, y in zip(a, b))


def state_sizes(o):
    """the options, with D, ks, K and bits of the state file where they are not given"""
    with open(o["state"]) as fh:
        d = json.load(fh)
    return {**{k: str(d[k]) for k in ("D", "ks", "K", "bits") if k in d}, **o}


def run_check(o):
    """the checks of the module docstring; exit 0 iff every part passes"""
    o = state_sizes(o)
    K.setprec(int(o.get("bits", 1000)))
    mut = o.get("mutate", "")
    z0, _ = K.load_z(o["state"])
    Jn = K.make_join(o, "", tail=False)
    M, L = Jn.M, 3 * Jn.M + 1
    k0 = int(o.get("border", 27))
    tol = arb(10) ** -int(o.get("tol", 200))
    ser = series_values(Jn, z0)
    border = make_border(Jn, z0, [k0], mut, ser)
    sig = border[k0]["sigmas"]
    print("L_%d singular values %s; the pair used: sigma = %.4f" % (k0, ", ".join("%.4f" % s for s in sig), border[k0]["sigma"]), flush=True)
    ok = True

    def verdict(name, good, detail):
        nonlocal ok
        ok = ok and good
        print(("PASS " if good else "FAIL ") + name + ": " + detail, flush=True)

    F0, J0 = Jn.rows(z0)
    Fe, Je = rows_b(Jn, z0, {})
    verdict("empty border equals 13.1's rows", max(zdiff(F0, Fe), max(abs(a - b).upper() for a, b in zip(J0.flatten(), Je.flatten()))) < tol,
            "max |F_b - F|, |J_b - J| %s" % max(zdiff(F0, Fe), max(abs(a - b).upper() for a, b in zip(J0.flatten(), Je.flatten()))).str(3))
    Fb, Jb = rows_b(Jn, z0, border)
    dF = zdiff(Fb[:L], F0)
    Rk = abs(Fb[L]).upper()
    verdict("bordered series at its own s equals the stored series", dF < tol and Rk < tol,
            "max |F_b - F| %s, |R_%d| %s" % (dF.str(3), k0, Rk.str(3)))
    m = len(border)
    A = arb_mat([[Jb[i, j].mid() for j in range(L)] for i in range(L)])
    S11, S12 = A, arb_mat([[Jb[i, L + j].mid() for j in range(m)] for i in range(L)])
    S21 = arb_mat([[Jb[L + i, j].mid() for j in range(L)] for i in range(m)])
    S22 = arb_mat([[Jb[L + i, L + j].mid() for j in range(m)] for i in range(m)])
    Sch = S11 - S12 * S22.inv() * S21
    dJ = max(abs(Sch[i, j] - J0[i, j].mid()).upper() for i in range(L) for j in range(L))
    scale = max(abs(J0[i, j].mid()).upper() for i in range(L) for j in range(L))
    verdict("Schur complement of J_b equals 13.1's J", dJ < tol * scale, "max |S - J| %s (|J| max %s)" % (dJ.str(3), scale.str(3)))
    drop = mut == "row"
    zs = perturbed(Jn, z0, float(o.get("delta", "1e-3")))
    b2 = {k: dict(v, s=(v["s"] * (1 + arb("1e-2"))).mid()) for k, v in border.items()}
    zN, bN, hist = newton_b(Jn, zs, b2, arb(o.get("rho_s", "0.54")), steps=int(o.get("steps", 9)), log=lambda *a: None, drop_row=drop)
    dz = zdiff(zN, z0)
    ds = max(abs(bN[k]["s"] - border[k]["s"]).upper() for k in border)
    verdict("Newton on the bordered system from a start moved by %s ends at the stored zero" % o.get("delta", "1e-3"),
            dz < tol and ds < tol and hist[-1] < tol, "max|z - z0| %s, |s - s0| %s, final max|F_b,s| %s" % (dz.str(3), ds.str(3), hist[-1].str(3)))
    u2 = np.array([[border[k0]["U2"][i, j] for j in range(2)] for i in range(3)], dtype=object)
    Lk = Lk_float(Jn, z0, k0, ser)
    B2 = np.array([[float(sum(float(u2[i, a].mid().str(20, radius=False)) * Lk[i, j] * float(border[k0]["W"][j, b].mid().str(20, radius=False))
                              for i in range(3) for j in range(3))) for b in range(2)] for a in range(2)])
    nB = np.linalg.norm(np.linalg.inv(B2), 2)
    verdict("the divisor of the bordered order is not small", nB < 3.0, "|B2^-1| = %.3f (an unbordered L_%d: 1/sigma_min = %.2f)" % (nB, k0, 1 / sig[2]))
    return 0 if ok else 1


# ---------------------------------------------------------------- measure

def hor_rows(Jn, z, border, inj=None):
    """the horizon's contribution to F_b at fixed s (values only): rows p, m, c at t_l and R_k; and the series"""
    M, n = Jn.M, Jn.n
    om_v = Jn.tp / z[3 * M]
    bd = {k: dict(b, col=None) for k, b in border.items()}
    U, V, c, G, X, Rk = horizon_b(n, M, Jn.ks, OmB(om_v, None), (2 * z[2 * M:3 * M], zeros(M, 1)), Jn.Do, Jn.De, border=bd, inj=inj)
    Uh, Vh, ch = (K.sum_series(S, Jn.tl, Jn.ks) for S in (U, V, c))
    ph = pscl(padd(Uh, pscl(Vh, Jn.xl)), arb(1) / 2)
    mhh = pscl(psub(Uh, pscl(Vh, Jn.xl)), arb(1) / 2)
    vals = np.concatenate([ph[0], mhh[0], ch[0], [Rk[k][0] for k in sorted(border)]])
    return vals, dict(U=U, V=V, c=c, X=X, G=G)


def run_measure(o):
    K.setprec(int(o.get("bits", 1700)))
    mut = o.get("mutate", "")
    z0, _ = K.load_z(o["state"])
    Jn = K.make_join(o, "", tail=False)
    M, L = Jn.M, 3 * Jn.M + 1
    orders_b = parse_border(o.get("border", "none"))
    bkey = o.get("border", "none")
    rho_s = arb(o.get("rho_s", "0.54"))
    rhos = [arb(x) for x in o.get("rho", "0.51,0.54").split(",")]
    t0 = time.time()
    ser = series_values(Jn, z0)
    border = make_border(Jn, z0, orders_b, "vec" if mut == "vec" else "", ser)
    for k, b in border.items():
        print("border order %d: sigma %.4f (all %s)" % (k, b["sigma"], ", ".join("%.4f" % s for s in b["sigmas"])), flush=True)
    Fs, Js, R, C = scaled_b(Jn, z0, border, rho_s)
    Y = arb_mat([[Js[i, j].mid() for j in range(len(Fs))] for i in range(len(Fs))]).inv()
    nY = max(sum((abs(Y[i, j]).upper() for j in range(len(Fs))), arb(0)) for i in range(len(Fs)))
    print("[%.0fs] join formed: |F_b,s| %s, ||Y_b||_inf %s (%d unknowns)" % (time.time() - t0, max(abs(x.mid()) for x in Fs).str(3, radius=False),
                                                                          nY.str(4, radius=False), len(Fs)), flush=True)
    base, bser = hor_rows(Jn, z0, border)
    ref = None
    if "rescsv" in o:
        with open(o["rescsv"], newline="") as fh:
            ref = {(r["field"], int(r["comp"]), int(r["order"])): float(r["colnorm"]) for r in csv.DictReader(fh) if r["series"] == "h"}
    eps = arb(10) ** -200
    fields = o.get("fields", "Q,P,c,X").split(",")
    comps = [int(x) for x in o.get("comps", "0").split(",")]
    rows, ok = [], True
    ks_b = sorted(border)
    for k in [int(x) for x in o["orders"].split(",")]:
        for f in fields:
            for i in comps:
                inj = {g: np.full((Jn.ks + 4, M), arb(0), dtype=object) for g in ("Q", "P", "c", "X")}
                inj[f][k + (1 if mut == "shift" else 0), i] = eps
                v1, s1 = hor_rows(Jn, z0, border, inj)
                d = {g: [[(s1[g].v[q, m] - bser[g].v[q, m]).mid() / eps for m in range(M)] for q in range(Jn.ks + 1)] for g in "UVcX"}
                fld = [lambda q, m: d["U"][q][m] - d["V"][q][m], lambda q, m: d["U"][q][m] + d["V"][q][m],
                       lambda q, m: d["c"][q][m], lambda q, m: d["X"][q][m]]
                nrm = [max((RR.wnorm([g(q, m) for q in range(Jn.ks + 1)], w) / w ** k).upper() for g in fld for m in range(M)) for w in [Jn.tl] + rhos]
                dF = ([R[j] * (v1[j] - base[j]).mid() / eps for j in range(3 * M)] + [arb(0)]
                      + [R[L + j] * (v1[3 * M + j] - base[3 * M + j]).mid() / eps for j in range(len(ks_b))])
                mv = [abs(sum((Y[a, j] * dF[j] for j in range(len(dF))), arb(0))).upper() for a in range(len(dF))]
                jz = max(mv[:L])
                ja = max(mv)
                row = dict(border=bkey, field=f, comp=i, order=k, colnorm_R=nrm[0].str(4, radius=False),
                           **{"colnorm_%s" % r.str(2, radius=False): n_.str(4, radius=False) for r, n_ in zip(rhos, nrm[1:])},
                           **{"join_z_%s" % r.str(2, radius=False): (jz / r ** k).str(4, radius=False) for r in rhos},
                           **{"join_all_%s" % r.str(2, radius=False): (ja / r ** k).str(4, radius=False) for r in rhos},
                           nY=nY.str(4, radius=False))
                same = True
                if ref is not None and bkey == "none":
                    same = abs(float(nrm[0].mid().str(10, radius=False)) / ref[(f, i, k)] - 1) < 1e-3
                    ok = ok and same
                print(("ok   " if same else "FAIL ") + "[%.0fs] " % (time.time() - t0) + str(row), flush=True)
                rows.append(row)
    if "csv" in o and rows:
        new = not os.path.exists(o["csv"])
        with open(o["csv"], "a", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            if new:
                w.writeheader()
            w.writerows(rows)
    return 0 if ok else 1


# ---------------------------------------------------------------- Newton at another D

def run_newton(o):
    o = state_sizes(o)
    K.setprec(int(o.get("bits", 1000)))
    z0, d = K.load_z(o["state"])
    Jn = K.make_join(dict(o, D=o.get("D", d.get("D", "50"))), "", tail=False)
    ks_b = parse_border(o.get("border", "27"))
    if "unbordered" in o:
        ks_b = []
    ser = series_values(Jn, z0)
    border = make_border(Jn, z0, ks_b, "", ser)
    for k, b in border.items():
        print("border order %d at D %s: sigma %.5f" % (k, Jn.Ds, b["sigma"]), flush=True)
    zs = perturbed(Jn, z0, float(o.get("delta", "1e-3")), int(o.get("seed", 1)))
    for b in border.values():
        b["s"] = (b["s"] * (1 + arb(o.get("delta_s", "1e-3")))).mid()
    z, border, hist = newton_b(Jn, zs, border, arb(o.get("rho_s", "0.54")), steps=int(o.get("steps", 12)), tol=arb(10) ** -int(o.get("tol", 150)))
    dz = zdiff(z, z0)
    conv_ok = hist[-1] < arb(10) ** -int(o.get("tol", 150))
    Fu = max(abs(x.mid()) for x in K.scaled_FJ(Jn, z)[0])
    Fst = max(abs(x.mid()) for x in K.scaled_FJ(Jn, z0)[0])
    print("13.1's scaled F at the result: %s; at the stored state: %s" % (Fu.str(3, radius=False), Fst.str(3, radius=False)), flush=True)
    print("%s D %s border %s: final max|F| %s, |z - stored| %s -> %s" % ("converged" if conv_ok else "NOT converged", Jn.Ds, ks_b or "none",
                                                                   hist[-1].str(3, radius=False), dz.str(3), "ok"), flush=True)
    if "csv" in o:
        new = not os.path.exists(o["csv"])
        with open(o["csv"], "a", newline="") as fh:
            w = csv.writer(fh)
            if new:
                w.writerow(["D", "border", "seed", "delta", "steps", "final_F", "z_minus_stored", "F_unbordered_at_result", "F_unbordered_at_stored", "converged"])
            w.writerow([Jn.Ds, "+".join(map(str, ks_b)) or "none", o.get("seed", 1), o.get("delta", "1e-3"), len(hist) - 1, hist[-1].str(3, radius=False),
                        dz.str(3, radius=False), Fu.str(3, radius=False), Fst.str(3, radius=False), int(conv_ok)])
    return 0 if conv_ok else 1


# ---------------------------------------------------------------- where the growth sits

def run_profile(o):
    """the response of the recurrence to one unit impulse (field:comp:order) as a function of the order q, max over the four fields
    and the samples, and the product of ||L_q^-1||_2 along the orders after the impulse (--border as in --measure)"""
    K.setprec(int(o.get("bits", 1700)))
    z0, _ = K.load_z(o["state"])
    Jn = K.make_join(o, "", tail=False)
    M = Jn.M
    ser = series_values(Jn, z0)
    border = make_border(Jn, z0, parse_border(o.get("border", "none")), "", ser)
    base, bser = hor_rows(Jn, z0, border)
    eps = arb(10) ** -200
    rows = []
    for imp in o["impulses"].split(","):
        f, i, k = imp.split(":")
        i, k = int(i), int(k)
        inj = {g: np.full((Jn.ks + 4, M), arb(0), dtype=object) for g in ("Q", "P", "c", "X")}
        inj[f][k, i] = eps
        v1, s1 = hor_rows(Jn, z0, border, inj)
        prod = 1.0
        for q in range(Jn.ks + 1):
            mag = max(abs((s1[g].v[q, m] - bser[g].v[q, m]).mid() / eps).upper() for g in "UVcX" for m in range(M))
            if q >= k and q < 400:
                Lq = Lk_float(Jn, z0, q, ser)
                prod *= np.linalg.norm(np.linalg.inv(Lq), 2)
            rows.append(dict(border=o.get("border", "none"), impulse=imp, q=q, resp=mag.str(4, radius=False), resp_rho54=(mag * arb("0.54") ** q).str(4, radius=False),
                             prod_Linv="%.4e" % prod))
    with open(o["csv"], "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return 0


def run_diag(o):
    """conditioning of L_q (float64 midpoints) for q = 0..qmax at the stored point: singular values, kappa, ||L^-1||_2, and ||D L^-1 D^-1||_2
    at the best positive diagonal D (Nelder-Mead on the logs), with cumulative products from --from"""
    from scipy.optimize import minimize
    K.setprec(int(o.get("bits", 1700)))
    z0, _ = K.load_z(o["state"])
    Jn = K.make_join(o, "", tail=False)
    ser = series_values(Jn, z0)
    q0 = int(o.get("from", 12))
    rows, p1, p2 = [], 1.0, 1.0
    for q in range(0, int(o.get("qmax", 40)) + 1):
        Lq = Lk_float(Jn, z0, q, ser)
        Li = np.linalg.inv(Lq)
        sv = np.linalg.svd(Lq, compute_uv=False)
        fun = lambda t: np.linalg.norm(np.diag(np.exp(t[:3])).dot(Li).dot(np.diag(np.exp(-t[:3]))), 2)
        best = min((minimize(fun, x0, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-12)).fun for x0 in (np.zeros(3), np.array([1., 0, -1]), np.array([-1., 0, 1]))))
        best = min(best, fun(np.zeros(3)))
        if q >= q0:
            p1 *= np.linalg.norm(Li, 2)
            p2 *= best
        rows.append(dict(q=q, smin="%.4e" % sv[-1], smax="%.4e" % sv[0], kappa="%.4e" % (sv[0] / sv[-1]), Linv="%.4e" % np.linalg.norm(Li, 2),
                         Linv_diag="%.4e" % best, prod_Linv="%.4e" % p1, prod_Linv_diag="%.4e" % p2))
    with open(o["csv"], "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r, flush=True)
    return 0


def main(argv):
    o = K.opts(argv)
    if "check" in o:
        return run_check(o)
    if "measure" in o:
        return run_measure(o)
    if "newton" in o:
        return run_newton(o)
    if "profile" in o:
        return run_profile(o)
    if "diag" in o:
        return run_diag(o)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
