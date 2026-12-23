"""Binomial weights for the horizon series of the M = 3 join at D 50 (#89, notes/FACTORED_FORM_S.md 13.10).

Weights w_q = C(s + q - 1, q) nu^q, q >= 0, on the horizon series (s >= 1 real; s = 1 is the geometric weight nu^q of 13.8 and 13.9, the
"s = 0" of the task: C(q - 1, q) = 0 for q >= 1), l1 norm sum |a_q| w_q. The script measures what such a weight, and any log-concave weight,
does to the finite block of the approximate inverse A of 13.8.1 and to Z2, from the finite-order Green function of the horizon recurrence at
13.7's zero (Z.json, ks 320, K 620). All runs from solver/factored_s/ with python-flint 0.9.0 and numpy; PF = the point file, RF = the response
file of the first two runs, D2 = the folder of --d2. Raw outputs (npz) go to a folder of the raw-data repository (about 1.5 GB for D2,
compressed), the CSVs named below stay beside the script. The float64 runs need no 80-bit np.longdouble: --resp takes --longdouble for a
check at 64 bits of mantissa and stops with a message on a machine that has 53 (ARM Macs).

    --point --state=Z.json --ks=320 --K=620 --bits=800 --out=PF
        arb, midpoints only: F_s, J_s = R J C, Y = J_s^-1, the horizon series and its tangents in (m_h, Delta), the centre's tangents, the
        d/dtheta matrices, as float64. About 2 minutes.
    --resp --pointfile=PF --out=RF [--mutate=shift] [--float_base]
        the linearization of the horizon recurrence about the point's series (the values of every output are the arb series, the tangents carry
        the 3849 unit impulses, one per field, component and order): the response R[(field, comp), order, column] and the join's move
        dz = Y R dF. 20 seconds. --mutate=shift puts each impulse one order late; --float_base uses the float64 series instead (a forward
        float recurrence amplifies its rounding by 1/0.57 per order, so that series is wrong past order 30).
    --check --pointfile=PF --resp=RF [--qmax=300 --mutate=scale|weight|S|tail]
        submultiplicativity of C(s + q - 1, q) in ball arithmetic for s in {1, 3/2, 2, 7, 13/2, 24, 48, 58} and its failure for s = 1/2; a
        bumped weight and s = 1/2 refused by check_weight; the planted truth (a diagonal response read with C(n + p - 1, p) gives A1 = 1 at
        s = n, nu = 1 and C(n + pmax - 1, pmax) at s = 1; a geometric recurrence's A2 against exact rationals); 13.8.4's column X:0:19; S
        against J_s; 13.9's 1.3e15. Exit 0 iff all pass. Controls, each exit 1: --mutate=scale (one planted response times 1e3),
        --mutate=weight (the bumped weight is not refused), --mutate=S (a tangent column times 1.001),
        --mutate=tail (skip the first omitted order).
    --arbcheck --pointfile=PF --resp=RF [--cols=X:0:0,X:0:19,Q:1:5,P:0:30 --bits=600 --mutate=arbcol]
        the same columns in arb, and the corrected output Yt = R - S dz that decides A2. Exit 0 iff the float64 and arb outputs agree to 1e-3.
    --grid --pointfile=PF --resp=RF [--d2dir=D2 --Kc=1000 --s=... --nu=...] --csv=join2_weight_grid.csv
        for each (s, nu): the pieces A1 (join move), A2 (corrected horizon output), A3 (centre output), A4 (the rows' columns, S Y), A, Ay
        (A1 to A3), Aop (with the sum over input components), the norm of the point's series, kappa, the tail's lambda, Z1, and with --d2dir
        C2, Z2r, Z2up and the radius estimates. The CSVs: join2_weight_grid.csv (Kc 620, the stored centre) and join2_weight_grid_kc1000.csv
        (--Kc=1000).
    --convex --pointfile=PF --resp=RF --csv=join2_weight_convex.csv   (minimum of the A pieces over log-concave w; smoothed, L-BFGS-B)
    --opt --pointfile=PF --resp=RF --d2dir=D2 --Kc=1000 --rounds=3 --iters=4000 --per=10 --csv=join2_weight_opt.csv
        (Z2r minimized over log-concave w of 14 parameters, started at the binomial s = 9, nu = 0.51 (--s0, --nu0); join2_weight_opt_from_convex.csv is the
        same with --from=join2_weight_convex.csv, started at the A-only optimum, Powell with the penalty kappa < 0.5; --opt2 is a gradient version that
        stalls on the kinks of the maximum and was not used for a result)
    --profile --pointfile=PF --resp=RF --csv=join2_weight_profile.csv   (the response of every order: join move, A1, A2, G at two weights)
    --d2 --pointfile=PF --out=D2 --part=i --nparts=4   (D^2 T[a, b], central differences of the exact tangents of the step map: 157
        directions b, 585 columns a; about 25 minutes on four processes);  --d2check --pointfile=PF  (a second route by second differences
        of values; --mutate=d2scale exit 1).
"""
import csv
import os
import sys
import time

import numpy as np

FIELDS = ("Q", "P", "c", "X")


def opts(argv):
    o = {}
    for a in argv:
        if a.startswith("--"):
            k, _, v = a[2:].partition("=")
            o[k] = v if v != "" else "1"
    return o


def fl(x):
    return float(x.mid())


# ------------------------------------------------------------------------------------------------------- stage 1: point (arb)

def run_point(o):
    import join2_krawczyk as K
    from flint import arb, arb_mat
    K.setprec(int(o.get("bits", 800)))
    z0, _ = K.load_z(o["state"])
    Jn = K.make_join(o, "", tail=False)
    t0 = time.time()
    Fs, Js, R, C = K.scaled_FJ(Jn, z0)
    L = len(z0)
    Jm = arb_mat([[Js[i, j].mid() for j in range(L)] for i in range(L)])
    Y = Jm.inv()
    print("J_s formed and inverted (%.0f s); max|F_s| %s" % (time.time() - t0, max(abs(x) for x in Fs).str(3, radius=False)), flush=True)
    M = Jn.M
    la = Jn.last
    om_v = Jn.tp / z0[3 * M]
    d = dict(
        z=np.array([fl(x) for x in z0]), Js=np.array([[fl(Js[i, j]) for j in range(L)] for i in range(L)]),
        Y=np.array([[fl(Y[i, j]) for j in range(L)] for i in range(L)]), R=np.array([fl(x) for x in R]), C=np.array([fl(x) for x in C]),
        n=fl(Jn.n), M=M, ks=Jn.ks, K=Jn.K, tl=fl(Jn.tl), xl=fl(Jn.xl), om=fl(om_v), dwd=fl(-om_v / z0[3 * M]),
        Do=np.array([[fl(Jn.Do[i, j]) for j in range(M)] for i in range(M)]), De=np.array([[fl(Jn.De[i, j]) for j in range(M)] for i in range(M)]),
        mh=np.array([fl(x) for x in z0[2 * M:3 * M]]), p1=np.array([fl(x) for x in z0[:M]]), c0=np.array([fl(x) for x in z0[M:2 * M]]),
        sin=np.array([fl(x) for x in Jn.sin]))
    for name in "UVcGX":
        S = la[name]
        d[name + "_v"] = np.array([[fl(x) for x in r] for r in S.v])
        if name != "G":
            d[name + "_t"] = np.array([[[fl(x) for x in r2] for r2 in r] for r in S.t])
    for name in ("pp", "mm", "cc", "bb"):
        S = la[name]
        d["c_" + name + "_t"] = np.array([[[fl(x) for x in r2] for r2 in r] for r in S.t])
        d["c_" + name + "_v"] = np.array([[fl(x) for x in r] for r in S.v])
    np.savez(o["out"], **d)
    print("saved %s (%.0f s)" % (o["out"], time.time() - t0), flush=True)
    return 0


# ------------------------------------------------------------------------------------------------------- stage 2: responses (float)

def patch_float(K, dtype):
    """join2_krawczyk's horizon, conv, ... run on plain numpy arrays: arb -> dtype, zeros -> numpy zeros, inv_mat -> LU, conv by BLAS"""
    K.arb = lambda x=0: dtype(x)
    K.zeros = lambda *shape: np.zeros(shape, dtype=dtype)
    K.inv_mat = lambda A: np.linalg.inv(A.astype(np.float64)).astype(dtype)
    if dtype == np.float64:
        K.conv, K.convc = conv_blas, convc_blas


def conv_blas(A, B, k, lo=0, hi=None):
    """join2_krawczyk.conv with the tangent sums as batched matrix products (same values to rounding)"""
    hi = k if hi is None else hi
    M, nt = A.v.shape[1], A.t.shape[2]
    if hi < lo:
        return (np.zeros(M), np.zeros((M, nt)))
    Av, At = A.v[lo:hi + 1], A.t[lo:hi + 1]
    Bv, Bt = B.v[k - hi:k - lo + 1][::-1], B.t[k - hi:k - lo + 1][::-1]
    t = np.matmul(Av.T[:, None, :], np.ascontiguousarray(Bt.transpose(1, 0, 2)))[:, 0, :] + \
        np.matmul(Bv.T[:, None, :], np.ascontiguousarray(At.transpose(1, 0, 2)))[:, 0, :]
    return ((Av * Bv).sum(axis=0), t)


def convc_blas(cl, B, k, lo=0, hi=None):
    hi = k if hi is None else hi
    Bv, Bt = B.v[k - hi:k - lo + 1][::-1], B.t[k - hi:k - lo + 1][::-1]
    c = cl[lo:hi + 1]
    return (c @ Bv, np.tensordot(c, Bt, axes=([0], [0])))


def columns(ks, comps=(0, 1, 2)):
    """the impulse columns: (field, comp, order), orders 0..ks, c at order 0 absent (as in join2_radii.resolvent_columns)"""
    return [(f, i, k) for k in range(ks + 1) for f in FIELDS for i in comps if not (f == "c" and k == 0)]


def run_responses(P, cols, dtype=np.float64, shift=0, exact_base=True):
    """response of the linearized horizon recurrence at the point P (dict of arrays) to the unit impulses `cols`. Returns the
    array Rm[(field, comp), order, col] (field order Q, P, c, X) and the base series' values."""
    import join2_krawczyk as K
    import join2_radii as RR
    patch_float(K, dtype)
    M, ks, n = int(P["M"]), int(P["ks"]), dtype(P["n"])
    nt = len(cols) + 1
    INJ = {f: np.zeros((ks + 4, M, nt), dtype=dtype) for f in FIELDS}
    for ci, (f, i, k) in enumerate(cols):
        INJ[f][k + shift, i, ci] = 1
    K.INJ = INJ
    if exact_base:
        # the values of every output are replaced by the arb series of the point (a forward float recurrence amplifies its own
        # rounding by 1/0.57 per order and leaves the decaying solution); the tangents are the linearization about it
        K.YB = {"Q": P["U_v"] - P["V_v"], "P": P["U_v"] + P["V_v"], "c": P["c_v"], "X": P["X_v"]}
        edits = [
            ("U.set(k, pscl(Qn, arb(1) / 2))", 'Qn = (YB["Q"][k], Qn[1] + INJ["Q"][k])', True),
            ("P = (Pv, Linv.dot(-r[1] - d))", 'P = (YB["P"][k], P[1] + INJ["P"][k])', False),
            ("c.set(k + 1, pscl(s, 1 / (h[0] * (k + 1))))", 'c.set(k + 1, (YB["c"][k + 1], c.get(k + 1)[1] + INJ["c"][k + 1]))', False),
            ("X.set(k, (xv, Ainv.dot(rhs[1] - d)))", 'X.set(k, (YB["X"][k], X.get(k)[1] + INJ["X"][k]))', False)]
    else:
        edits = [
            ("U.set(k, pscl(Qn, arb(1) / 2))", 'Qn = (Qn[0], Qn[1] + INJ["Q"][k])', True),
            ("P = (Pv, Linv.dot(-r[1] - d))", 'P = (P[0], P[1] + INJ["P"][k])', False),
            ("c.set(k + 1, pscl(s, 1 / (h[0] * (k + 1))))", 'c.set(k + 1, padd(c.get(k + 1), (zeros(M), INJ["c"][k + 1])))', False),
            ("X.set(k, (xv, Ainv.dot(rhs[1] - d)))", 'X.set(k, padd(X.get(k), (zeros(M), INJ["X"][k])))', False)]
    fn = RR._inject_src("horizon", edits)
    Do, De = P["Do"].astype(dtype), P["De"].astype(dtype)
    Q0 = (2 * P["mh"].astype(dtype), np.zeros((M, nt), dtype=dtype))
    U, V, c, G, X = fn(n, M, ks, K.Om(dtype(P["om"]), nt - 1), Q0, Do, De)
    Rm = np.zeros((4 * M, ks + 1, nt - 1), dtype=dtype)
    for a, arr in enumerate((U.t[:ks + 1] - V.t[:ks + 1], U.t[:ks + 1] + V.t[:ks + 1], c.t[:ks + 1], X.t[:ks + 1])):
        for i in range(M):
            Rm[a * M + i] = arr[:, i, :nt - 1]
    base = {name: S.v[:ks + 1].astype(np.float64) for name, S in (("U", U), ("V", V), ("c", c), ("X", X), ("G", G))}
    return Rm, base


def join_response(P, Rm):
    """dz = Y R dF for each column: dF the unscaled change of the 10 rows of the join from the series' response at t_l, xl"""
    M, ks = int(P["M"]), int(P["ks"])
    tl, xl = float(P["tl"]), float(P["xl"])
    pw = tl ** np.arange(ks + 1)
    Qh = np.tensordot(Rm[0:M], pw, axes=([1], [0]))     # (M, ncol)
    Ph = np.tensordot(Rm[M:2 * M], pw, axes=([1], [0]))
    ch = np.tensordot(Rm[2 * M:3 * M], pw, axes=([1], [0]))
    Uh, Vh = (Qh + Ph) / 2, (Ph - Qh) / 2
    ph, mh_ = (Uh + xl * Vh) / 2, (Uh - xl * Vh) / 2
    dF = np.concatenate([ph, mh_, ch, np.zeros((1, Rm.shape[2]))], axis=0)
    return P["Y"] @ (P["R"][:, None] * dF)


def run_resp(o):
    P = dict(np.load(o["pointfile"]))
    dtype = np.float64
    if "longdouble" in o:
        if np.finfo(np.longdouble).nmant < 63:
            raise SystemExit("this machine's np.longdouble has %d mantissa bits, 64 are needed: stopping" % np.finfo(np.longdouble).nmant)
        dtype = np.longdouble
    cols = columns(int(P["ks"]))
    t0 = time.time()
    shift = 1 if o.get("mutate") == "shift" else 0
    Rm, base = run_responses(P, cols, dtype, shift, exact_base="float_base" not in o)
    print("responses %s (%.0f s)" % (Rm.shape, time.time() - t0), flush=True)
    dz = join_response(P, Rm.astype(np.float64))
    np.savez(o["out"], Rm=Rm.astype(np.float64), dz=dz, cols=np.array([(FIELDS.index(f), i, k) for f, i, k in cols]),
             **{"base_" + k: v for k, v in base.items()})
    return 0


# ------------------------------------------------------------------------------------------------------- stage 3: norms

def binom_weights(s, nu, qmax):
    """w_q = C(s + q - 1, q) nu^q, q = 0..qmax (s >= 1: s = 1 is the geometric weight nu^q)"""
    from math import lgamma, log
    q = np.arange(qmax + 1)
    lg = np.array([lgamma(s + k) - lgamma(s) - lgamma(k + 1) for k in q])
    return np.exp(lg + q * log(nu))


class Point:
    """the stored zero's data (float64) and what depends on it only: the tangent series S in the scaled unknowns, the centre's
    weighted tangent norms, the corrected y-outputs of the columns"""

    def __init__(self, pfile, rfile, rho_c=0.72, Kc=None):
        P = dict(np.load(pfile))
        Rz = np.load(rfile)
        self.P = P
        self.M, self.ks, self.K = int(P["M"]), int(P["ks"]), int(P["K"])
        self.tl, self.xl, self.n = float(P["tl"]), float(P["xl"]), float(P["n"])
        self.Rm, self.dz, self.cols = Rz["Rm"], Rz["dz"], Rz["cols"]
        self.order = self.cols[:, 2]
        M, ks = self.M, self.ks
        L = 3 * M + 1
        C, dwd = P["C"], float(P["dwd"])
        # S[comp, order, zeta]: horizon tangent series in the scaled unknowns (fields Q, P, c, X)
        Ut, Vt, ct, Xt = (P[k][:ks + 1] for k in ("U_t", "V_t", "c_t", "X_t"))
        T = np.concatenate([Ut - Vt, Ut + Vt, ct, Xt], axis=1)            # (order, 4 M, 4)
        S = np.zeros((4 * M, ks + 1, L))
        for j in range(2 * M, 3 * M):
            S[:, :, j] = T[:, :, j - 2 * M].T * C[j]
        S[:, :, 3 * M] = T[:, :, M].T * dwd * C[3 * M]
        self.S = S
        self.Yt = self.Rm - np.einsum("cjz,zq->cjq", S, self.dz)           # y-output of each column
        # centre: weighted norm of each scaled unknown's tangent series at rho_c
        K_ = self.K
        wc = rho_c ** np.arange(K_ + 1)
        a_c = np.zeros(L)
        for nm in ("pp", "mm", "cc", "bb"):
            t = P["c_%s_t" % nm][:K_ + 1]                                   # (order, M, 7)
            for j in range(L):
                if j < 2 * M:
                    col, f = j, C[j]
                elif j == 3 * M:
                    col, f = 2 * M, dwd * C[j]
                else:
                    continue
                a_c[j] = max(a_c[j], (np.abs(t[:, :, col]) * wc[:, None]).sum(axis=0).max() * abs(f))
        self.a_c = a_c
        self.rho_c = rho_c
        self.eps_c = (self.xl / rho_c) ** ((K_ if Kc is None else Kc) + 1)      # the centre's orders > Kc, at the weight rho_c
        # F-inputs: unscaled row r (scale R_r): S Y e_r
        self.SY = np.einsum("cjz,zr->cjr", S, P["Y"])
        self.absYt = np.abs(self.Yt)
        self.zout = np.abs(self.dz).max(axis=0)
        self.cout = (np.abs(self.dz) * self.a_c[:, None]).sum(axis=0)
        self.absSY = np.abs(self.SY)
        base = {k: Rz["base_" + k] for k in ("U", "V", "c", "X")}
        self.base = np.concatenate([(base["U"] - base["V"])[:, None, :], (base["U"] + base["V"])[:, None, :], base["c"][:, None, :],
                                    base["X"][:, None, :]], axis=1).reshape(ks + 1, 12)   # (order, comp) per field, stacked

    def col_sizes(self, w):
        """||A e_(c, j)||_w for the unit impulse e (coefficient 1) in component c (field * 3 + comp) at order j: the largest of the join move,
        the horizon y-output in the w-norm and the centre y-output; array (12, ks + 1), zero where there is no column (c at order 0)"""
        m = np.zeros((12, self.ks + 1))
        yout = np.tensordot(w, self.absYt, axes=([0], [1])).max(axis=0)
        sz = np.maximum(np.maximum(yout, self.zout), self.cout)
        for ci, (f, i, k) in enumerate(self.cols):
            m[int(f) * 3 + int(i), int(k)] = sz[ci]
        return m

    def A4_fast(self, w):
        """A4 of norms() alone (the rows' columns of A), for the search"""
        Rr = self.P["R"]
        a42 = (np.tensordot(w, self.absSY, axes=([0], [1])).max(axis=0) * Rr).max()
        return max((np.abs(self.P["Y"]) * Rr[None, :]).max(), a42, ((np.abs(self.P["Y"]) * self.a_c[:, None]).sum(axis=0) * Rr).max())

    def norms(self, w, wtail_sup):
        """pieces of the lower bound of ||A|| and the other constants at the weight vector w (orders 0..ks); wtail_sup the
        supremum over q > ks of t_l^q / w_q"""
        P = self.P
        wq = w[self.order]
        A1 = (np.abs(self.dz).max(axis=0) / wq).max()
        Ycol = (np.abs(self.Yt) * w[None, :, None]).sum(axis=1).max(axis=0)
        A2 = (Ycol / wq).max()
        A2_G = ((np.abs(self.Rm) * w[None, :, None]).sum(axis=1).max(axis=0) / wq).max()
        A3 = ((np.abs(self.dz) * self.a_c[:, None]).sum(axis=0) / wq).max()
        Rr = P["R"]
        Y = P["Y"]
        a41 = (np.abs(Y) * Rr[None, :]).max()
        a42 = ((np.abs(self.SY) * w[None, :, None]).sum(axis=1).max(axis=0) * Rr).max()
        a43 = ((np.abs(Y) * self.a_c[:, None]).sum(axis=0) * Rr).max()
        A4 = max(a41, a42, a43)
        # operator norm on (max over components of l1_w): max over output component of the sum over input components of the column bounds
        ic = self.cols[:, 0] * 3 + self.cols[:, 1]
        Yw = (np.abs(self.Yt) * w[None, :, None]).sum(axis=1) / wq[None, :]          # (12 outputs, columns)
        Zw = np.abs(self.dz) / wq[None, :]                                           # (10, columns)
        Cw = (np.abs(self.dz) * self.a_c[:, None]).sum(axis=0) / wq
        rows = np.concatenate([Yw, Zw, Cw[None, :]], axis=0)
        mic = np.zeros((rows.shape[0], 12))
        for c in range(12):
            mic[:, c] = rows[:, ic == c].max(axis=1)
        Aop = mic.sum(axis=1).max()
        yb = (np.abs(self.base) * w[:, None]).sum(axis=0).max()
        kappa = A4 * (wtail_sup + self.eps_c)
        return dict(A1=A1, A2=A2, A2_G=A2_G, A3=A3, A4=A4, A4_Y=a41, A4_SY=a42, A4_c=a43, A=max(A1, A2, A3, A4), Ay=max(A1, A2, A3), Aop=Aop,
                    ynorm=yb, kappa=kappa)


def tail_sup(tl, s, nu, ks):
    """Supremum of tl^q / w_q over every q > ks for the binomial weight with s >= 1."""
    from math import exp, fsum, isfinite, log, log1p
    if not (isfinite(s) and s >= 1 and isfinite(nu) and nu > 0 and isfinite(tl) and tl >= 0):
        raise ValueError("binomial tail needs finite s >= 1, nu > 0 and tl >= 0")
    # Successive terms have ratio (tl / nu) (q + 1) / (s + q). They either grow without
    # bound eventually or never increase, so the first omitted term suffices.
    if nu < tl:
        return float("inf")
    if tl == 0:
        return 0.0
    q = ks + 1
    log_binom = fsum(log1p((s - 1) / j) for j in range(1, q + 1))
    return exp(q * log(tl / nu) - log_binom)


# ------------------------------------------------------------------------------------------------------- stage 4: curvature of T

def t_map_tangent(P, base_y, dirs, ncol_y, acols, dtype=np.float64, zeta=None):
    """One step map T of the horizon recurrence at the input series base_y (dict field -> (ks + 2, M) values) and parameters
    zeta = (mh, om): the recurrence run with each output replaced by the input value after it is formed (join2_krawczyk.horizon
    with four lines added). Tangent columns: the unit impulses acols = [(field, comp, order)] of the input, then the three m_h and omega
    (unscaled). Returns the outputs' tangents, array (12, ks + 1, len(acols) + 4), order of the fields Q, P, c, X."""
    import join2_krawczyk as K
    import join2_radii as RR
    patch_float(K, dtype)
    M, ks, n = int(P["M"]), int(P["ks"]), dtype(P["n"])
    na = len(acols)
    nt = na + 4
    mh, om = zeta if zeta is not None else (P["mh"], float(P["om"]))
    HIN = {f: np.zeros((ks + 4, M, nt), dtype=dtype) for f in FIELDS}
    for ci, (f, i, k) in enumerate(acols):
        HIN[f][k, i, ci] = 1
    K.HIN = HIN
    K.YIN = {f: np.zeros((ks + 4, M), dtype=dtype) for f in FIELDS}
    for f in FIELDS:
        K.YIN[f][:base_y[f].shape[0]] = base_y[f]
    K.TOUT = {f: [] for f in FIELDS}
    fn = RR._inject_src("horizon", [
        ("U.set(k, pscl(Qn, arb(1) / 2))", 'TOUT["Q"].append(Qn); Qn = (YIN["Q"][k], HIN["Q"][k])', True),
        ("P = (Pv, Linv.dot(-r[1] - d))", 'TOUT["P"].append(P); P = (YIN["P"][k], HIN["P"][k])', False),
        ("c.set(k + 1, pscl(s, 1 / (h[0] * (k + 1))))", 'TOUT["c"].append(c.get(k + 1)); c.set(k + 1, (YIN["c"][k + 1], HIN["c"][k + 1]))', False),
        ("X.set(k, (xv, Ainv.dot(rhs[1] - d)))", 'TOUT["X"].append(X.get(k)); X.set(k, (YIN["X"][k], HIN["X"][k]))', False)])
    Q0t = np.zeros((M, nt), dtype=dtype)
    for i in range(M):
        Q0t[i, na + i] = 2
    Q0 = (2 * np.asarray(mh, dtype=dtype), Q0t)
    fn(n, M, ks, K.Om(dtype(om), na + 3), Q0, P["Do"].astype(dtype), P["De"].astype(dtype))
    out = np.zeros((4 * M, ks + 1, nt))
    for a, f in enumerate(FIELDS):
        if f == "c":
            arr = np.array([t[1] for t in K.TOUT[f]][:ks])            # orders 1..ks
            for i in range(M):
                out[a * M + i, 1:ks + 1] = arr[:, i, :]
        else:
            arr = np.array([t[1] for t in K.TOUT[f]][:ks + 1])
            for i in range(M):
                out[a * M + i] = arr[:, i, :]
    vals = {f: np.array([t[0] for t in K.TOUT[f]]) for f in FIELDS}
    return out, vals


def base_input(P, ks):
    """the point's series (arb mids) as the input of T: fields Q = U - V, P = U + V, c, X"""
    return {"Q": P["U_v"][:ks + 2] - P["V_v"][:ks + 2], "P": P["U_v"][:ks + 2] + P["V_v"][:ks + 2], "c": P["c_v"][:ks + 2], "X": P["X_v"][:ks + 2]}


D2_ORDERS = tuple(range(41)) + (50, 60, 80, 100, 130, 170, 220, 300)


def d2_columns(ks, comps=(0, 1, 2)):
    """the impulses of the curvature scan, the columns a of D^2 T[a, b]"""
    return [(f, i, k) for k in D2_ORDERS if k <= ks for f in FIELDS for i in comps if not (f == "c" and k == 0)]


def d2_run(P, bdirs, acols, delta=1e-4, log=print):
    """D^2 T[a, b] for the columns a and the directions b ((field, comp, order) or ("z", j, 0) for the scaled unknown 6 + j, j = 0..3 as
    m_h_0..2 and Delta), by central differences in b of the exact tangents of the step map, at the point's series. Yields (b, array
    (12, ks + 1, nt)); the last four columns are the unscaled tangents in m_h and omega, rescaled to the scaled unknowns."""
    M, ks = int(P["M"]), int(P["ks"])
    by = base_input(P, ks)
    C = P["C"]
    mh0, om0, dwd = P["mh"].copy(), float(P["om"]), float(P["dwd"])
    colscale = np.ones(len(acols) + 4)
    for j in range(3):
        colscale[len(acols) + j] = C[6 + j]
    colscale[len(acols) + 3] = dwd * C[9]
    Dl = float(P["z"][3 * M])
    tp = om0 * Dl
    for b in bdirs:
        outs = []
        for sg in (+1, -1):
            yb = {f: v.copy() for f, v in by.items()}
            mh, om = mh0.copy(), om0
            if b[0] == "z":
                if b[1] < 3:
                    mh[b[1]] += sg * delta * C[6 + b[1]]
                else:
                    om = tp / (Dl + sg * delta)
            else:
                yb[b[0]][b[2], b[1]] += sg * delta
            o_, _ = t_map_tangent(P, yb, None, 0, acols, zeta=(mh, om))
            outs.append(o_)
        yield b, (outs[0] - outs[1]) / (2 * delta) * colscale


C2_CENTRE = 48.4     # 13.8.3: the centre's tail curvature mu at rho_c = 0.72, a floor of C2 (not changed by the horizon's weight)
LAM_TAB = ((0.51, 0.8112), (0.53, 0.8882), (0.54, 0.9301))   # 13.8.3: tail Lipschitz factor of the horizon at K0 = 320


def lam_geo(rho):
    """interpolated Lipschitz factor of the tail map at the geometric weight rho (K0 = 320, 13.8.3); None above 0.54, where nothing was certified"""
    if rho > 0.54 + 1e-12:
        return None
    return float(np.interp(rho, [a for a, _ in LAM_TAB], [b for _, b in LAM_TAB]))


def grid_row(pt, s, nu, c2=None):
    ts = tail_sup(pt.tl, s, nu, pt.ks)
    w = binom_weights(s, nu, pt.ks)
    r = pt.norms(w, ts)
    nu_eff = nu * (s + pt.ks + 1) / (pt.ks + 2)          # largest ratio w_{q+1} / w_q on the orders > ks
    lam = lam_geo(nu_eff)
    r.update(s=s, nu=nu, nu_eff=nu_eff, tail_sup=ts, lam=lam if lam is not None else float("nan"))
    ok = lam is not None and r["kappa"] < 1 and nu >= pt.tl
    r["admissible"] = int(ok)
    r["Z1"] = max(lam, r["kappa"]) if ok else float("nan")
    return r


def run_grid(o):
    pt = Point(o["pointfile"], o["resp"], Kc=int(o["Kc"]) if "Kc" in o else None)
    ss = [float(x) for x in o.get("s", "1,2,3,4,5,6,7,8,9,10,12,16,24,36,48,58").split(",")]
    nus = [float(x) for x in o.get("nu", "0.51,0.52,0.53,0.54,0.55").split(",")]
    rows = [grid_row(pt, s, nu) for s in ss for nu in nus]
    if "d2dir" in o:
        Wm = np.array([binom_weights(r["s"], r["nu"], pt.ks) for r in rows])
        MM = np.array([pt.col_sizes(w) for w in Wm])
        C2, Z2, Z2up, a1, a2 = c2_of_weights(o["d2dir"], Wm, MM)
        for r, c, z, zu in zip(rows, C2, Z2, Z2up):
            r["C2"], r["Z2r"], r["Z2up"] = c, z, zu
            r["radius_up"] = (1 - r["Z1"]) / (zu + C2_CENTRE) if r["admissible"] else float("nan")
            r["Z2crude"] = r["Ay"] * max(c, C2_CENTRE)
            r["radius"] = (1 - r["Z1"]) / (z + C2_CENTRE) if r["admissible"] else float("nan")
    keys = ["s", "nu", "nu_eff", "A1", "A2", "A2_G", "A3", "A4", "A4_Y", "A4_SY", "A4_c", "A", "Ay", "Aop", "ynorm", "tail_sup", "kappa", "lam", "admissible", "Z1"]
    if "d2dir" in o:
        keys += ["C2", "Z2crude", "Z2r", "Z2up", "radius", "radius_up"]
    if "csv" in o:
        with open(o["csv"], "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(keys)
            for r in rows:
                w.writerow([("%.6g" % r[k]) if isinstance(r[k], float) else r[k] for k in keys])
    ad = [r for r in rows if r["admissible"]]
    for r in rows:
        print(" ".join("%s=%.3g" % (k, r[k]) for k in ("s", "nu", "A", "Ay", "ynorm", "kappa", "admissible") + (("C2", "Z2r", "radius") if "d2dir" in o else ())))
    if ad:
        key = (lambda r: r["radius"] * -1) if "d2dir" in o else (lambda r: r["A"])
        b = min(ad, key=key)
        print("best admissible: s=%g nu=%g A=%.3e (A1 %.2e A2 %.2e A3 %.2e A4 %.2e), Z1 %.3f" % (b["s"], b["nu"], b["A"], b["A1"], b["A2"], b["A3"], b["A4"], b["Z1"])
              + ((", C2 %.3e, Z2r %.3e, radius estimate %.2e" % (b["C2"], b["Z2r"], b["radius"])) if "d2dir" in o else ""))
    return 0


# ------------------------------------------------------------------------------------------------------- stage 5: any log-concave weight

def check_weight(w, tol=1e-12, name="weight"):
    """a weight is admissible if w_0 = 1, w_q > 0, log-concave and submultiplicative: raises ValueError otherwise"""
    w = np.asarray(w, dtype=float)
    if not np.isfinite(w).all() or abs(w[0] - 1) > tol or (w <= 0).any():
        raise ValueError("%s: w_0 must be 1 and w_q finite and positive" % name)
    d = np.diff(np.log(w))
    if (np.diff(d) > tol).any():
        raise ValueError("%s: not log-concave (first violation at q = %d)" % (name, int(np.argmax(np.diff(d) > tol)) + 1))
    n = len(w)
    lw = np.log(w)
    for p in range(1, n):
        if (lw[p + 1:] - lw[p] - lw[1:n - p] > tol).any():
            raise ValueError("%s: not submultiplicative at p = %d" % (name, p))
    return w


class Convex:
    """minimize the smoothed maximum of the log of the pieces of the lower bound of ||A|| over u_q = log w_q, u_0 = 0, log-concave:
    u_q = sum_{p <= q} d_p with d nonincreasing (d_p = d_Q + sum_{r >= p} g_r, g >= 0), d_Q in [log t_l, log nu_max]"""

    def __init__(self, pt):
        self.pt = pt
        ks = pt.ks
        eps = 1e-300
        self.q = pt.order
        self.l1 = np.log(np.abs(pt.dz).max(axis=0) + eps)                     # A1: log|dz_c| - u_q
        self.l3 = np.log((np.abs(pt.dz) * pt.a_c[:, None]).sum(axis=0) + eps)  # A3
        self.l2 = np.log(np.abs(pt.Yt) + eps)                                # A2: (12, order, col)
        R = pt.P["R"]
        self.l4Y = np.log((np.abs(pt.P["Y"]) * R[None, :]).max() + eps)
        self.l4c = np.log(((np.abs(pt.P["Y"]) * pt.a_c[:, None]).sum(axis=0) * R).max() + eps)
        self.l4 = np.log(np.abs(pt.SY) * R[None, None, :] + eps)             # (12, order, row r)
        self.ks = ks

    def u_of(self, x):
        g, dQ = x[:-1], x[-1]
        d = dQ + np.concatenate([np.cumsum(g[::-1])[::-1], [0.0]])             # d_1 .. d_Q: d_p = dQ + sum_{r >= p} g_r
        return np.concatenate([[0.0], np.cumsum(d)]), d

    def pieces(self, u):
        pt = self.pt
        L1 = self.l1 - u[self.q]
        L3 = self.l3 - u[self.q]
        T2 = self.l2 + u[None, :, None]
        m2 = T2.max(axis=1)
        L2 = m2 + np.log(np.exp(T2 - m2[:, None, :]).sum(axis=1)) - u[self.q][None, :]
        T4 = self.l4 + u[None, :, None]
        m4 = T4.max(axis=1)
        L4 = m4 + np.log(np.exp(T4 - m4[:, None, :]).sum(axis=1))
        return L1, L2, L3, L4, T2, m2, T4, m4

    def value(self, u, kappa_eps=None):
        L1, L2, L3, L4, *_ = self.pieces(u)
        return max(L1.max(), L2.max(), L3.max(), L4.max(), self.l4Y, self.l4c)

    def smooth(self, x, tau):
        u, d = self.u_of(x)
        L1, L2, L3, L4, T2, m2, T4, m4 = self.pieces(u)
        allv = np.concatenate([L1, L3, L2.ravel(), L4.ravel(), [self.l4Y, self.l4c]])
        mx = allv.max()
        e = np.exp((allv - mx) / tau)
        Z = e.sum()
        f = mx + tau * np.log(Z)
        pi = e / Z
        n1, n2, n4 = len(L1), L2.size, L4.size
        p1, p3 = pi[:n1], pi[n1:2 * n1]
        p2 = pi[2 * n1:2 * n1 + n2].reshape(L2.shape)
        p4 = pi[2 * n1 + n2:2 * n1 + n2 + n4].reshape(L4.shape)
        gu = np.zeros_like(u)
        np.add.at(gu, self.q, -(p1 + p3))
        np.add.at(gu, self.q, -p2.sum(axis=0))
        s2 = np.exp(T2 - m2[:, None, :])
        s2 = s2 / s2.sum(axis=1, keepdims=True)
        gu += np.einsum("cq,cjq->j", p2, s2)
        s4 = np.exp(T4 - m4[:, None, :])
        s4 = s4 / s4.sum(axis=1, keepdims=True)
        gu += np.einsum("cr,cjr->j", p4, s4)
        # u_q = sum_{p <= q} d_p;  d_p = dQ + sum_{r >= p} g_r  ->  du_q / dg_r = #{p <= min(q, r)} = min(q, r) counted over p = 1..min(q, r)
        cum = np.cumsum(gu[::-1])[::-1]                    # cum[q] = sum_{q' >= q} gu[q']
        # dF/dg_r = sum_q gu_q * min(q, r) = sum_{p=1}^{r} sum_{q >= p} gu_q = sum_{p <= r} cum[p]
        gg = np.cumsum(cum[1:])[:len(x) - 1]
        gdQ = cum[1:].sum()
        return f, np.concatenate([gg, [gdQ]])


def run_convex(o):
    from scipy.optimize import minimize
    pt = Point(o["pointfile"], o["resp"])
    cv = Convex(pt)
    ks = pt.ks
    s0, nu0 = float(o.get("s0", 6)), float(o.get("nu0", 0.52))
    w0 = binom_weights(s0, nu0, ks)
    d0 = np.diff(np.log(w0))
    g0 = np.maximum(d0[:-1] - d0[1:], 0)
    dmax = float(np.log(float(o.get("numax", 0.54))))
    dmin = float(np.log(pt.tl))
    x = np.concatenate([g0, [min(max(d0[-1], dmin), dmax)]])
    bounds = [(0, None)] * len(g0) + [(dmin, dmax)]
    u0, _ = cv.u_of(x)
    print("start (s %g, nu %g): max log pieces %.3f -> ||A||_lb %.3e" % (s0, nu0, cv.value(u0), np.exp(cv.value(u0))), flush=True)
    best = (cv.value(u0), x.copy())
    for tau in (0.5, 0.2, 0.08, 0.03):
        res = minimize(cv.smooth, x, args=(tau,), jac=True, method="L-BFGS-B", bounds=bounds, options=dict(maxiter=int(o.get("iters", 400)), maxfun=int(o.get("iters", 400)) * 2))
        x = res.x
        u, _ = cv.u_of(x)
        v = cv.value(u)
        print("tau %.2f: smooth %.3f true max log %.3f -> %.3e (%d it)" % (tau, res.fun, v, np.exp(v), res.nit), flush=True)
        if v < best[0]:
            best = (v, x.copy())
    u, d = cv.u_of(best[1])
    w = np.exp(u)
    check_weight(w, tol=1e-9, name="optimal weight")
    L1, L2, L3, L4, *_ = cv.pieces(u)
    print("optimum ||A||_lb %.3e (A1 %.2e, A2 %.2e, A3 %.2e, A4 %.2e)" % (np.exp(best[0]), np.exp(L1.max()), np.exp(L2.max()), np.exp(L3.max()), max(np.exp(L4.max()), np.exp(cv.l4Y), np.exp(cv.l4c))))
    if "csv" in o:
        with open(o["csv"], "w", newline="") as fh:
            wr = csv.writer(fh)
            wr.writerow(["q", "log_w", "w", "ratio_w_q_over_w_q-1", "binomial_best_log_w"])
            wb = binom_weights(s0, nu0, ks)
            for q in range(ks + 1):
                wr.writerow([q, "%.6g" % u[q], "%.6g" % w[q], "%.6g" % (w[q] / w[q - 1] if q else 1), "%.6g" % np.log(wb[q])])
    return 0


# ------------------------------------------------------------------------------------------------------- checks and controls

def submult_ball(s, qmax=400, bits=200):
    """a_q = C(s + q - 1, q) in ball arithmetic (s a rational, exact): returns the list of (p, q) with a_{p+q} <= a_p a_q not certain"""
    from flint import arb, ctx, fmpq
    ctx.prec = bits
    s = fmpq(*s) if isinstance(s, tuple) else fmpq(s)
    a = [arb(1)]
    for q in range(qmax):
        a.append(a[-1] * arb(s + q) / (q + 1))
    bad = []
    for p in range(1, qmax):
        for q in range(p, qmax - p + 1):
            if not (a[p] * a[q] - a[p + q] >= 0):
                bad.append((p, q))
    return bad


def planted(n=48, pmax=120, c=0.5, scale_col=None, mutate=""):
    """toy: scalar recurrence y_q = c y_{q-1} + e_q (response c^(j-p)) read by an observable of known size f_p = C(n + p - 1, p) at each
    impulse order p. Returns (A1, A2) at the weights asked by the caller through col_norms: here the response matrix and dz."""
    from math import comb
    Rm = np.zeros((1, pmax + 1, pmax + 1))
    for p in range(pmax + 1):
        y = 0.0
        for j in range(p, pmax + 1):
            y = (c * y if j > p else 0.0) + (1.0 if j == p else 0.0)
            Rm[0, j, p] = y
    dz = np.array([[float(comb(n + p - 1, p)) for p in range(pmax + 1)]])
    if scale_col is not None:
        dz[0, scale_col] *= 1e3
    return Rm, dz, np.arange(pmax + 1)


def col_norms(Rm, dz, order, w):
    """A1 = max_col |dz_col| / w_q, A2_G = max_(comp, col) sum_j |R_j,col| w_j / w_q (the two pieces the planted truth tests)"""
    wq = w[order]
    A1 = (np.abs(dz).max(axis=0) / wq).max()
    A2 = ((np.abs(Rm) * w[None, :, None]).sum(axis=1).max(axis=0) / wq).max()
    return A1, A2


def run_check(o):
    from math import comb
    from fractions import Fraction
    mut = o.get("mutate", "")
    fails = []

    def rep(name, ok, msg):
        print(("PASS " if ok else "FAIL ") + name + ": " + msg, flush=True)
        if not ok:
            fails.append(name)

    # (1) submultiplicativity in ball arithmetic, exact rational s
    for sv in ((1, 1), (3, 2), (2, 1), (7, 1), (13, 2), (24, 1), (48, 1), (58, 1)):
        bad = submult_ball(sv, qmax=int(o.get("qmax", 300)))
        rep("submult s=%d/%d" % sv, not bad, "a_{p+q} <= a_p a_q certain for all p + q <= %d" % int(o.get("qmax", 300)) if not bad else "first failure %s" % (bad[0],))
    svs = (1, 2) if mut == "weight" else (1, 2)         # the control: s = 1/2 must be refused
    bad = submult_ball(svs if mut == "weight" else (1, 2), qmax=60)
    if mut == "weight":
        rep("submult s=1/2 (control)", not bad, "refused: first failure %s" % (bad[0],) if bad else "NOT refused")
    else:
        print("control s=1/2: refused at %s (as it must be)" % (bad[0],) if bad else "control s=1/2: NOT refused", flush=True)
        if not bad:
            fails.append("control s=1/2")
    # a non-log-concave sequence is refused by check_weight
    w_bad = binom_weights(1, 0.5, 60)
    w_bad[7] *= 3.0
    try:
        check_weight(w_bad, name="bumped weight")
        rep("check_weight(bump)", False, "not refused")
    except ValueError as e:
        print("control bumped weight refused: %s" % e, flush=True)
        if mut == "weight":
            check_weight(w_bad)       # raises, exit 1
    try:
        check_weight(binom_weights(0.5, 0.5, 60), name="s = 1/2")
        rep("check_weight(s=1/2)", False, "not refused")
    except ValueError as e:
        print("control s = 1/2 refused: %s" % e, flush=True)
    for sv in (1, 2.5, 7, 48):
        check_weight(binom_weights(sv, 0.52, 300), name="s=%g" % sv)
    print("check_weight accepts s = 1, 2.5, 7, 48 at nu 0.52", flush=True)
    for x in (np.nan, np.inf):
        try:
            check_weight([1, x])
        except ValueError:
            continue
        rep("nonfinite weight", False, "accepted %s" % x)
    # At equal radii the geometric ratio is constant. For s > 1 the maximum is at ks + 1.
    for s, nu, ks in ((1, 0.5, 320), (3, 0.75, 3), (9, 0.5, 4000)):
        q = ks + 1
        want = float((Fraction(1, 2) / Fraction(nu)) ** q / comb(s + q - 1, q))
        got = tail_sup(0.5, s, nu, ks + int(mut == "tail"))
        rep("tail s=%d ks=%d" % (s, ks), abs(got / want - 1) < 1e-12, "%.12g vs %.12g" % (got, want))
    rep("unbounded tail", tail_sup(0.51, 9, 0.50999, 320) == float("inf"), "nu below tl")
    try:
        tail_sup(0.51, 0.5, 0.54, 320)
    except ValueError:
        pass
    else:
        rep("binomial tail", False, "accepted s = 1/2")
    # (2) planted truth
    n, pmax = 48, 120
    sc = 17 if mut == "scale" else None
    Rm, dz, order = planted(n, pmax, 0.5, scale_col=sc)
    w = binom_weights(n, 1.0, pmax)
    A1, A2 = col_norms(Rm, dz, order, w)
    rep("planted A1 at s = n, nu = 1", abs(A1 - 1) < 1e-9, "A1 = %.12g (exact 1)" % A1)
    w1 = binom_weights(1, 1.0, pmax)
    A1g, _ = col_norms(Rm, dz, order, w1)
    want = float(comb(n + pmax - 1, pmax))
    rep("planted A1 at s = 1 (the binomial)", abs(A1g / want - 1) < 1e-9, "A1 = %.6e, C(n + pmax - 1, pmax) = %.6e" % (A1g, want))
    # independent closed form of A2 for the geometric recurrence, in exact rational arithmetic (s = 6, nu = 1/2)
    ws = binom_weights(6, 0.5, pmax)
    _, A2 = col_norms(Rm, dz, order, ws)
    a = [Fraction(1)]
    for q in range(pmax):
        a.append(a[-1] * Fraction(6 + q, q + 1))
    wq = [a[q] * Fraction(1, 2) ** q for q in range(pmax + 1)]
    exact = max(sum(Fraction(1, 2) ** (j - p) * wq[j] for j in range(p, pmax + 1)) / wq[p] for p in range(pmax + 1))
    rep("planted A2 (c = 0.5, s = 6, nu = 1/2)", abs(A2 / float(exact) - 1) < 1e-9, "A2 = %.9g, exact %.9g" % (A2, float(exact)))
    # (3) the stored point against 13.8.4
    if "pointfile" in o:
        pt = Point(o["pointfile"], o["resp"])
        ci = [i for i, c in enumerate(pt.cols) if tuple(c) == (3, 0, 19)][0]          # X, comp 0, order 19
        for rho, want_col, want_join in ((0.51, 2.985e13, None), (0.54, 2.117e14, 1.297e15)):
            wv = rho ** np.arange(pt.ks + 1)
            cn = (np.abs(pt.Rm[:, :, ci]) * wv[None, :]).sum(axis=1).max() / wv[19]
            jn = np.abs(pt.dz[:, ci]).max() / wv[19]
            rep("13.8.4 column X:0:19 at %.2f" % rho, abs(cn / want_col - 1) < 2e-3 and (want_join is None or abs(jn / want_join - 1) < 2e-3),
                "column %.4e (stored %.3e), join move %.4e%s" % (cn, want_col, jn, "" if want_join is None else " (stored %.3e)" % want_join))
        if mut == "S":
            pt.S[:, :, 6] *= 1.001
        dF = join_response(dict(pt.P, Y=np.eye(10), R=np.ones(10)), pt.S)
        RJ = pt.P["R"][:, None] * dF
        err = max(np.abs(RJ[:, j] - pt.P["Js"][:, j]).max() for j in (6, 7, 8))
        rep("tangent series S against J_s (m_h columns)", err < 1e-9, "max |R dF(S_j) - J_s[:, j]| = %.2e over the columns 6, 7, 8" % err)
        r = pt.norms(binom_weights(1, 0.54, pt.ks), tail_sup(pt.tl, 1, 0.54, pt.ks))
        rep("13.8 / 13.9 at s = 1, nu = 0.54", abs(r["A1"] / 1.3e15 - 1) < 0.02, "A1 = %.3e (13.9: 1.3e15 at 0.54)" % r["A1"])
    print("%d failed" % len(fails), flush=True)
    return 1 if fails else 0


D2_BORDERS = (0, 1, 2, 3, 4, 6, 9, 13, 19, 27, 40, 60, 100)


def d2_directions(ks):
    """the directions b of the central differences: every field and component at the orders D2_BORDERS, and the four scaled unknowns m_h, Delta"""
    return [(f, i, k) for k in D2_BORDERS if k <= ks for f in FIELDS for i in range(3) if not (f == "c" and k == 0)] + [("z", j, 0) for j in range(4)]


def run_d2(o):
    """--d2 --pointfile=P.npz --out=DIR [--part=i --nparts=N --delta=1e-4]: D^2 T[a, b] of the step map for the columns a of d2_columns
    and the directions b of d2_directions (every nparts-th from part), raw, as arrays (12, ks + 1, nt) in the scaled unknowns"""
    P = dict(np.load(o["pointfile"]))
    ks = int(P["ks"])
    acols = d2_columns(ks)
    bd = d2_directions(ks)
    if "bextra" in o:      # directions off the scan's orders, a sampling check: --bextra=X:0:5,Q:0:11
        bd = [(x.split(":")[0], int(x.split(":")[1]), int(x.split(":")[2])) for x in o["bextra"].split(",")]
    part, nparts = int(o.get("part", 0)), int(o.get("nparts", 1))
    os.makedirs(o["out"], exist_ok=True)
    mine = [b for b in bd[part::nparts] if not os.path.exists(os.path.join(o["out"], "d2_%s_%d_%d.npz" % b))]
    t0 = time.time()
    for b, D in d2_run(P, mine, acols, delta=float(o.get("delta", 1e-4))):
        np.savez_compressed(os.path.join(o["out"], "d2_%s_%d_%d.npz" % b), D=D, b=np.array([4 if b[0] == "z" else FIELDS.index(b[0]), b[1], b[2]]),
                            acols=np.array([(FIELDS.index(f), i, k) for f, i, k in acols]))
        print("b %s done (%.0f s), max |D2| %.3e" % (b, time.time() - t0, np.abs(D).max()), flush=True)
    return 0


def run_d2check(o):
    """the tangent route of d2_run against a second route that shares neither the tangents nor the difference direction: second differences of
    the step map's values, T(y + d a + d b) - T(y + d a) - T(y + d b) + T(y), over d^2. Exit 1 if they differ by more than 1e-3 (relative
    to the largest entry), or with --mutate=d2scale (the tangent route doubled) or --mutate=d2delta (the wrong step in the second route)."""
    P = dict(np.load(o["pointfile"]))
    ks = int(P["M"] * 0 + P["ks"])
    by = base_input(P, ks)
    mut = o.get("mutate", "")
    d = 1e-3
    pairs = [(("X", 0, 2), ("X", 0, 5)), (("P", 1, 5), ("X", 1, 5)), (("c", 0, 2), ("X", 0, 2))]
    worst = 0.0
    C = P["C"]
    Dl, om0, dwd = float(P["z"][3 * int(P["M"])]), float(P["om"]), float(P["dwd"])
    tp = om0 * Dl

    def val(yb, zeta=None):
        _, v = t_map_tangent(P, yb, None, 0, [("X", 0, 0)], zeta=zeta)
        return np.concatenate([v["Q"].ravel(), v["P"].ravel(), v["c"].ravel(), v["X"].ravel()])

    def shifted(*ab, dz=0.0):
        """the input moved by d * sign for each (field, comp, order, sign) in ab; Delta moved by dz"""
        yb = {f: v.copy() for f, v in by.items()}
        for (f, i, k, sg) in ab:
            yb[f][k, i] += sg * d
        zeta = (P["mh"].copy(), tp / (Dl + dz)) if dz else None
        return yb, zeta

    for a, b in pairs:
        ac = [a]
        _, D = next(d2_run(P, [b], ac, delta=1e-4))
        col = np.concatenate([D[0:3, :, 0].ravel(), D[3:6, :, 0].ravel(), D[6:9, :, 0].ravel(), D[9:12, :, 0].ravel()])
        # layout of val: field-major (order, comp); D: (field*3 + comp, order): reorder
        Dm = np.concatenate([D[f * 3:(f + 1) * 3, :, 0].T.ravel() for f in range(4)])
        if mut == "d2scale":
            Dm = Dm * 2
        dd = d * (2 if mut == "d2delta" else 1)
        va = lambda sa, sb: val(shifted(a + (sa,), b + (sb,))[0])
        v = va(1, 1) - va(1, -1) - va(-1, 1) + va(-1, -1)
        v = v / 4
        v2 = v / (dd * d)
        n = min(len(v2), len(Dm))
        err = 0.0
        sz = (ks + 1) * 3
        for f in range(4):
            x = v2[f * sz:(f + 1) * sz]
            y = Dm[f * sz:(f + 1) * sz]
            if f == 2:                           # c: the values start at order 1
                x, y = x[:ks * 3], y[3:]
            err = max(err, np.abs(x - y).max() / max(np.abs(Dm).max(), 1e-3))
        print("pair %s x %s: relative difference of the two routes %.2e" % (a, b, err), flush=True)
        worst = max(worst, err)
    # a parameter direction: Delta (column na + 3) against the b impulse
    b = ("P", 1, 4)
    _, D = next(d2_run(P, [b], [("X", 0, 0)], delta=1e-4))
    Dm = np.concatenate([D[f * 3:(f + 1) * 3, :, 1].T.ravel() for f in range(4)])     # column na + 0 = 1 is m_h_0, na + 3 = column 4
    Dm = np.concatenate([D[f * 3:(f + 1) * 3, :, 4].T.ravel() for f in range(4)])
    dz = d
    vb = lambda sb, sz: val(shifted(b + (sb,))[0], (P["mh"].copy(), tp / (Dl + sz * dz)))
    v = (vb(1, 1) - vb(1, -1) - vb(-1, 1) + vb(-1, -1)) / 4
    v2 = v / (d * dz)
    # Delta in scaled units: unit step of the scaled unknown 9 is 1 in Delta; the second route steps Delta by d
    sz = (ks + 1) * 3
    err = 0.0
    for f in range(4):
        x, y = v2[f * sz:(f + 1) * sz], Dm[f * sz:(f + 1) * sz]
        if f == 2:
            x, y = x[:ks * 3], y[3:]
        err = max(err, np.abs(x - y).max() / max(np.abs(Dm).max(), 1e-3))
    print("pair Delta x %s: relative difference of the two routes %.2e" % (b, err), flush=True)
    worst = max(worst, err)
    print("worst %.2e" % worst)
    return 0 if worst < 1e-3 else 1


# ------------------------------------------------------------------------------------------------------- stage 6: C2 of the scan

def d2_files(d):
    return sorted(os.path.join(d, f) for f in os.listdir(d) if f.startswith("d2_") and f.endswith(".npz"))


def c2_of_weights(d, Wm, MM=None):
    """For each weight (row of Wm, orders 0..ks), over the scanned pairs (a, b) of impulses:
      C2   = max sum_j |D2[., j; a, b]| w_j / (w_a w_b), the max over the twelve output components  (the curvature norm, so Z2 <= ||A|| C2),
      Z2r  = max sum_(c, j) |D2[c, j; a, b]| ||A e_(c, j)||_w / (w_a w_b)  with MM[w] = Point.col_sizes(w): A applied to the output itself,
      Z2up = sum over the 16 x 16 classes (c, c') of the largest such ratio with a in c, b in c' (symmetrized): the bound for a unit
             ball of twelve l1 components and the four scaled unknowns m_h, Delta.
    All are lower bounds of the norm over all pairs (the scan samples b). Returns C2, Z2r, Z2up and the arg pairs of the first two."""
    nW = len(Wm)
    C2 = np.zeros(nW)
    Z2 = np.zeros(nW)
    Mcc = np.zeros((nW, 16, 16))
    a_c2, a_z2 = [None] * nW, [None] * nW
    for fn in d2_files(d):
        z = np.load(fn)
        D = np.abs(z["D"])
        acols, b = z["acols"], z["b"]
        na = len(acols)
        nt = D.shape[2]
        N = np.tensordot(Wm, D, axes=([1], [1]))                   # (nW, 12, nt)
        oa = np.concatenate([acols[:, 2], [0, 0, 0, 0]])
        wa = Wm[:, oa].copy()
        wa[:, na:] = 1.0
        wb = Wm[:, int(b[2])] if int(b[0]) != 4 else np.ones(nW)
        den = wa * wb[:, None]
        R = N.max(axis=1) / den
        Zr = (MM.reshape(nW, -1) @ D.reshape(-1, nt)) / den if MM is not None else None
        cb = 12 + int(b[1]) if int(b[0]) == 4 else int(b[0]) * 3 + int(b[1])
        ca = np.concatenate([acols[:, 0] * 3 + acols[:, 1], [12, 13, 14, 15]])
        lab = lambda i: tuple(int(x) for x in acols[i]) if i < na else ("z", i - na)
        for w in range(nW):
            i = int(R[w].argmax())
            if R[w, i] > C2[w]:
                C2[w], a_c2[w] = R[w, i], (tuple(int(x) for x in b), lab(i))
            if Zr is not None:
                i = int(Zr[w].argmax())
                if Zr[w, i] > Z2[w]:
                    Z2[w], a_z2[w] = Zr[w, i], (tuple(int(x) for x in b), lab(i))
                for c in range(16):
                    m = Zr[w][ca == c]
                    if len(m):
                        Mcc[w, c, cb] = max(Mcc[w, c, cb], m.max())
                        Mcc[w, cb, c] = max(Mcc[w, cb, c], m.max())
    Z2up = Mcc.sum(axis=(1, 2)) if MM is not None else None
    return C2, (Z2 if MM is not None else None), Z2up, a_c2, a_z2


# ------------------------------------------------------------------------------------------------------- stage 7: optimum of Z2r over log-concave weights

def weight_from_knots(theta, ks, knots, dmin, dmax):
    """log-concave weight from theta = (d_end, g_1, ..., g_m): the increments d_q = log(w_q / w_{q-1}) are piecewise linear between the knots,
    d at the last knot is d_end in [dmin, dmax], and each earlier knot value is the next plus g_k >= 0, so d is nonincreasing"""
    m = len(knots)
    dend = np.clip(theta[0], dmin, dmax)
    g = np.abs(theta[1:1 + m - 1])
    vals = np.zeros(m)
    vals[-1] = dend
    for k in range(m - 2, -1, -1):
        vals[k] = vals[k + 1] + g[k]
    q = np.arange(1, ks + 1)
    d = np.interp(q, knots, vals)
    return np.exp(np.concatenate([[0.0], np.cumsum(d)]))


def pool_pairs(d2dir, Wref, MMref, per_weight=300):
    """the pairs of the scan with the largest Z2r under each reference weight: (matrix (P, 12 * (ks + 1)) of |D2|, order_a, order_b)"""
    cand = {}
    for fn in d2_files(d2dir):
        z = np.load(fn)
        D = np.abs(z["D"])
        acols, b = z["acols"], z["b"]
        na = len(acols)
        oa = np.concatenate([acols[:, 2], [0, 0, 0, 0]])
        ob = 0 if int(b[0]) == 4 else int(b[2])
        wb = np.array([1.0 if int(b[0]) == 4 else w[ob] for w in Wref])
        for wi, (w, MM) in enumerate(zip(Wref, MMref)):
            wa = w[oa].copy()
            wa[na:] = 1.0
            Z = (MM.reshape(-1) @ D.reshape(-1, D.shape[2])) / (wa * wb[wi])
            for i in np.argsort(Z)[::-1][:per_weight]:
                cand.setdefault((fn, int(i)), (float(Z[i]), D[:, :, i].ravel(), int(oa[i]) if i < na else -1, ob if int(b[0]) != 4 else -1))
    keep = sorted(cand.values(), key=lambda t: -t[0])
    Dm = np.array([t[1] for t in keep])
    return Dm, np.array([t[2] for t in keep]), np.array([t[3] for t in keep])


def z2_pool(w, pt, pool):
    Dm, oa, ob = pool
    mm = pt.col_sizes(w).ravel()
    wa = np.where(oa >= 0, w[np.maximum(oa, 0)], 1.0)
    wb = np.where(ob >= 0, w[np.maximum(ob, 0)], 1.0)
    return float(((Dm @ mm) / (wa * wb)).max())


def run_opt(o):
    from scipy.optimize import minimize
    pt = Point(o["pointfile"], o["resp"], Kc=int(o["Kc"]) if "Kc" in o else None)
    ks = pt.ks
    knots = np.array([1, 2, 3, 5, 8, 12, 16, 20, 25, 32, 45, 70, 120, ks], dtype=float)
    dmin, dmax = np.log(pt.tl), np.log(float(o.get("numax", 0.54)))
    ref = [binom_weights(s, nu, ks) for s, nu in ((1, 0.54), (5, 0.52), (7, 0.52), (8, 0.52), (10, 0.52))]
    use_kappa = "nokappa" not in o

    def ev(theta, pool, ret=False):
        w = weight_from_knots(theta, ks, knots, dmin, dmax)
        try:
            check_weight(w, tol=1e-9)
        except ValueError:
            return 1e300
        z = z2_pool(w, pt, pool)
        pen = 0.0
        if use_kappa:
            kap = pt.A4_fast(w) * (tail_sup_general(pt.tl, w) + pt.eps_c)
            if kap >= 0.5:
                pen = 1e3 * (kap - 0.5 + 1)
        return (np.log(z) + pen) if not ret else (z, pt.norms(w, tail_sup_general(pt.tl, w)), w)

    s0, nu0 = float(o.get("s0", 9)), float(o.get("nu0", 0.51))
    dk = np.log(nu0 * (s0 + knots - 1) / knots)                  # the binomial's increments at the knots
    if "from" in o:                                              # start from the increments of a stored weight (csv with a column w)
        wf = np.array([float(r["w"]) for r in csv.DictReader(open(o["from"]))])
        dk = np.log(wf[knots.astype(int)] / wf[knots.astype(int) - 1])
        dk = np.minimum.accumulate(dk)
    x0 = np.concatenate([[max(dk[-1], dmin)], np.maximum(dk[:-1] - dk[1:], 1e-6)])
    best_theta = x0
    for rnd in range(int(o.get("rounds", 3))):
        MMref = [pt.col_sizes(w) for w in ref]
        pool = pool_pairs(o["d2dir"], ref, MMref, per_weight=int(o.get("per", 200)))
        print("round %d: pool of %d pairs" % (rnd, len(pool[0])), flush=True)
        res = minimize(ev, best_theta, args=(pool,), method="Powell", options=dict(maxiter=int(o.get("iters", 3000)), xtol=1e-3, ftol=1e-4))
        best_theta = res.x
        z, r, w = ev(best_theta, pool, ret=True)
        full = c2_of_weights(o["d2dir"], w[None, :], pt.col_sizes(w)[None, ...])[1][0]
        print("  pool Z2r %.3e; full scan Z2r %.3e; A %.3e Ay %.3e kappa %.3g; tail ratio %.4f" % (z, full, r["A"], r["Ay"], r["kappa"], w[-1] / w[-2]), flush=True)
        ref = [w] + ref[:4]
    if "csv" in o:
        with open(o["csv"], "w", newline="") as fh:
            wr = csv.writer(fh)
            wr.writerow(["q", "w", "ratio"])
            for q in range(ks + 1):
                wr.writerow([q, "%.8g" % w[q], "%.6g" % (w[q] / w[q - 1] if q else 1)])
    return 0


class Convex2:
    """the smoothed log of Z2r over a pool of pairs, minimized over u = log w as in Convex (u_0 = 0, log-concave, last ratio in [t_l, nu_max]),
    with the rows' columns A4 held below kappa_max / eps_c by a quadratic penalty (the centre's tail eps_c = (x_l/rho_c)^(Kc+1) is what the
    penalty guards; the horizon tail's term is checked at the end)"""

    def __init__(self, pt, pool, kappa_max=0.1, pen=50.0):
        self.pt, self.pool = pt, pool
        self.Dm, self.oa, self.ob = pool
        self.ks = pt.ks
        self.base = Convex(pt)
        self.L4 = np.log(kappa_max / pt.eps_c)
        self.pen = pen
        self.col = np.zeros((12, pt.ks + 1), dtype=int)           # column index of the impulse (comp, order)
        self.has = np.zeros((12, pt.ks + 1), dtype=bool)
        for ci, (f, i, k) in enumerate(pt.cols):
            self.col[int(f) * 3 + int(i), int(k)] = ci
            self.has[int(f) * 3 + int(i), int(k)] = True

    def m_and_grad(self, w):
        pt = self.pt
        yall = np.tensordot(w, pt.absYt, axes=([0], [1]))           # (12, columns)
        cstar = yall.argmax(axis=0)
        yout = yall.max(axis=0)
        sz = np.maximum(np.maximum(yout, pt.zout), pt.cout)
        act = (yout >= pt.zout) & (yout >= pt.cout)                 # columns where the horizon output is the largest piece
        m = np.zeros((12, self.ks + 1))
        m[self.has] = sz[self.col[self.has]]
        return m, cstar, act

    def smooth(self, x, tau):
        u, d = self.base.u_of(x)
        if u.max() > 600 or not np.isfinite(u).all():
            return 1e30, np.zeros_like(x)
        w = np.exp(u)
        m, cstar, act = self.m_and_grad(w)
        S = self.Dm @ m.ravel()
        wa = np.where(self.oa >= 0, w[np.maximum(self.oa, 0)], 1.0)
        wb = np.where(self.ob >= 0, w[np.maximum(self.ob, 0)], 1.0)
        L = np.log(S + 1e-300) - u[np.maximum(self.oa, 0)] * (self.oa >= 0) - u[np.maximum(self.ob, 0)] * (self.ob >= 0)
        mx = L.max()
        e = np.exp((L - mx) / tau)
        f = mx + tau * np.log(e.sum())
        pi = e / e.sum()
        # dm_n / du_k for the active columns: |Yt[c*, k, n]| w_k
        pt = self.pt
        gu = np.zeros_like(u)
        coef = (pi / (S + 1e-300))[:, None] * self.Dm                # (P, 12 * (ks + 1)): pi_p D_pn / S_p
        wn = coef.sum(axis=0).reshape(12, self.ks + 1)               # weight of each output (c, j)
        for c in range(12):
            for j in np.where(self.has[c] & act[np.where(self.has[c], self.col[c], 0)])[0]:
                n = self.col[c, j]
                gu += wn[c, j] * pt.absYt[cstar[n], :, n] * w
        np.add.at(gu, np.maximum(self.oa, 0), -pi * (self.oa >= 0))
        np.add.at(gu, np.maximum(self.ob, 0), -pi * (self.ob >= 0))
        # penalty on A4 = max(...): the S Y part
        Rr = pt.P["R"]
        a4all = np.tensordot(w, pt.absSY, axes=([0], [1])) * Rr[None, :]     # (12, rows)
        a4 = a4all.max()
        if np.log(a4) > self.L4:
            c_, r_ = np.unravel_index(a4all.argmax(), a4all.shape)
            ex = np.log(a4) - self.L4
            f += self.pen * ex ** 2
            gu += 2 * self.pen * ex * (pt.absSY[c_, :, r_] * w * Rr[r_]) / a4
        cum = np.cumsum(gu[::-1])[::-1]
        gg = np.cumsum(cum[1:])[:len(x) - 1]
        return f, np.concatenate([gg, [cum[1:].sum()]])

    def true_value(self, x):
        u, _ = self.base.u_of(x)
        w = np.exp(u)
        m, _, _ = self.m_and_grad(w)
        S = self.Dm @ m.ravel()
        wa = np.where(self.oa >= 0, w[np.maximum(self.oa, 0)], 1.0)
        wb = np.where(self.ob >= 0, w[np.maximum(self.ob, 0)], 1.0)
        return float((S / (wa * wb)).max()), w


def tail_sup_general(tl, w):
    """sup over q > ks of t_l^q / w_q for the weight continued geometrically with its last ratio"""
    ks = len(w) - 1
    r = w[-1] / w[-2]
    if r < tl:
        return float("inf")
    return float(tl ** (ks + 1) / (w[-1] * r))


def run_profile(o):
    """per impulse order q (max over the twelve fields and components): the join's unweighted move, and the column sizes of A at two weights"""
    pt = Point(o["pointfile"], o["resp"])
    s2, nu2 = float(o.get("s", 9)), float(o.get("nu", 0.51))
    wg, wb = binom_weights(1, 0.54, pt.ks), binom_weights(s2, nu2, pt.ks)
    out = []
    for q in range(pt.ks + 1):
        idx = np.where(pt.order == q)[0]
        dz = np.abs(pt.dz[:, idx]).max()
        row = dict(order=q, join_move=dz)
        for tag, w in (("geo054", wg), ("bin", wb)):
            yo = (pt.absYt[:, :, idx] * w[None, :, None]).sum(axis=1).max()
            ge = (np.abs(pt.Rm[:, :, idx]) * w[None, :, None]).sum(axis=1).max()
            row["A1_" + tag] = dz / w[q]
            row["A2_" + tag] = yo / w[q]
            row["G_" + tag] = ge / w[q]
        out.append(row)
    keys = list(out[0])
    with open(o["csv"], "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(keys)
        for r in out:
            wr.writerow([("%.6g" % r[k]) if isinstance(r[k], float) else r[k] for k in keys])
    big = max(out, key=lambda r: r["A1_geo054"])
    print("profile: largest A1 at s = 1, nu = 0.54 is %.3e at order %d; at (s %g, nu %g) the largest A1 is %.3e" % (big["A1_geo054"], big["order"], s2, nu2, max(r["A1_bin"] for r in out)))
    return 0


def run_arbcheck(o):
    """the float64 columns against the same recurrence in arb (--bits, default 600): the response matrix of a few columns and, through S,
    the corrected y-output Yt = Rm - S dz that decides A2, whose cancellation (Rm is 1e16 and Yt 1e9 at s = 9) a float error could fake.
    --cols=X:0:19,Q:1:5,... Exit 1 if the relative difference of the corrected output at the two weights exceeds 1e-3."""
    import join2_krawczyk as K
    import join2_radii as RR
    from flint import arb
    K.setprec(int(o.get("bits", 600)))
    pt = Point(o["pointfile"], o["resp"])
    P = pt.P
    M, ks = pt.M, pt.ks
    cols = [(c.split(":")[0], int(c.split(":")[1]), int(c.split(":")[2])) for c in o.get("cols", "X:0:0,X:0:19,Q:1:5,P:0:30").split(",")]
    nt = len(cols) + 1
    INJ = {f: np.full((ks + 4, M, nt), arb(0), dtype=object) for f in FIELDS}
    for ci, (f, i, k) in enumerate(cols):
        INJ[f][k, i, ci] = arb(1)
    K.INJ = INJ
    fn = RR._inject_src("horizon", [
        ("U.set(k, pscl(Qn, arb(1) / 2))", 'Qn = (Qn[0], Qn[1] + INJ["Q"][k])', True),
        ("P = (Pv, Linv.dot(-r[1] - d))", 'P = (P[0], P[1] + INJ["P"][k])', False),
        ("c.set(k + 1, pscl(s, 1 / (h[0] * (k + 1))))", 'c.set(k + 1, padd(c.get(k + 1), (zeros(M), INJ["c"][k + 1])))', False),
        ("X.set(k, (xv, Ainv.dot(rhs[1] - d)))", 'X.set(k, padd(X.get(k), (zeros(M), INJ["X"][k])))', False)])
    D = lambda A: np.array([[arb(float(A[i, j])) for j in range(M)] for i in range(M)], dtype=object)
    mh = np.array([arb(float(x)) for x in P["mh"]], dtype=object)
    Q0 = (2 * mh, np.full((M, nt), arb(0), dtype=object))
    t0 = time.time()
    U, V, c, G, X = fn(arb(float(P["n"])), M, ks, K.Om(arb(float(P["om"])), nt - 1), Q0, D(P["Do"]), D(P["De"]))
    print("arb run %.0f s" % (time.time() - t0), flush=True)
    f = lambda x: float(x.mid())
    Ra = np.zeros((12, ks + 1, len(cols)))
    for a, getter in enumerate((lambda k, i, t: U.t[k, i, t] - V.t[k, i, t], lambda k, i, t: U.t[k, i, t] + V.t[k, i, t], lambda k, i, t: c.t[k, i, t], lambda k, i, t: X.t[k, i, t])):
        for i in range(M):
            for ci in range(len(cols)):
                Ra[a * 3 + i, :, ci] = [f(getter(k, i, ci)) for k in range(ks + 1)]
    idx = [[j for j, cc in enumerate(pt.cols) if (FIELDS[int(cc[0])], int(cc[1]), int(cc[2])) == col][0] for col in cols]
    Rf = pt.Rm[:, :, idx]
    dza = join_response(P, Ra)
    dzf = pt.dz[:, idx]
    Yta = Ra - np.einsum("cjz,zq->cjq", pt.S, dza)
    Ytf = Rf - np.einsum("cjz,zq->cjq", pt.S, dzf)
    worst = 0.0
    mut = o.get("mutate", "")
    if mut == "arbcol":
        Rf = Rf * (1 + 2e-3)
        Ytf = Rf - np.einsum("cjz,zq->cjq", pt.S, dzf)
    for s_, nu_ in ((1, 0.54), (9, 0.51)):
        w = binom_weights(s_, nu_, ks)
        for ci, col in enumerate(cols):
            q = col[2]
            n_a = (np.abs(Yta[:, :, ci]) * w[None, :]).sum(axis=1).max() / w[q]
            n_f = (np.abs(Ytf[:, :, ci]) * w[None, :]).sum(axis=1).max() / w[q]
            g_a = (np.abs(Ra[:, :, ci]) * w[None, :]).sum(axis=1).max() / w[q]
            g_f = (np.abs(Rf[:, :, ci]) * w[None, :]).sum(axis=1).max() / w[q]
            j_a, j_f = np.abs(dza[:, ci]).max() / w[q], np.abs(dzf[:, ci]).max() / w[q]
            rel = abs(n_f / n_a - 1)
            worst = max(worst, rel, abs(j_f / j_a - 1))
            print("s %g nu %g col %s: Yt arb %.5e float %.5e (%.1e); G arb %.5e float %.5e; join arb %.5e float %.5e" % (s_, nu_, col, n_a, n_f, rel, g_a, g_f, j_a, j_f), flush=True)
    print("worst relative difference %.2e" % worst)
    return 0 if worst < 1e-3 else 1


def run_opt2(o):
    """--opt2: the convex search for Z2r over every log-concave weight (the pool of the scan's pairs, L-BFGS-B on the smoothed maximum, the pool rebuilt
    at each round from the weights found), the limit of what a weight of the l1 family can do for the radius polynomial"""
    from scipy.optimize import minimize
    pt = Point(o["pointfile"], o["resp"], Kc=int(o["Kc"]) if "Kc" in o else None)
    ks = pt.ks
    dmin, dmax = np.log(pt.tl), np.log(float(o.get("numax", 0.54)))
    ref = [binom_weights(s, nu, ks) for s, nu in ((1, 0.54), (5, 0.52), (7, 0.52), (9, 0.51), (8, 0.51))]
    w0 = binom_weights(float(o.get("s0", 9)), float(o.get("nu0", 0.51)), ks)
    d0 = np.diff(np.log(w0))
    x = np.concatenate([np.maximum(d0[:-1] - d0[1:], 0), [min(max(d0[-1], dmin), dmax)]])
    bounds = [(0, 1.0)] * (ks - 1) + [(dmin, dmax)]
    for rnd in range(int(o.get("rounds", 3))):
        MMref = [pt.col_sizes(w) for w in ref]
        pool = pool_pairs(o["d2dir"], ref, MMref, per_weight=int(o.get("per", 150)))
        cv = Convex2(pt, pool, kappa_max=float(o.get("kappa", 0.1)))
        print("round %d: pool %d pairs" % (rnd, len(pool[0])), flush=True)
        if "gradcheck" in o:
            f0, g0 = cv.smooth(x, 0.2)
            h = np.zeros_like(x)
            h[3] = 1e-7
            f1, _ = cv.smooth(x + h, 0.2)
            print("gradient check: finite difference %.6e, analytic %.6e" % ((f1 - f0) / 1e-7, g0[3]))
            return 0
        for tau in (0.5, 0.2, 0.08, 0.03):
            res = minimize(cv.smooth, x, args=(tau,), jac=True, method="L-BFGS-B", bounds=bounds,
                           options=dict(maxiter=int(o.get("iters", 200)), maxfun=int(o.get("iters", 200)) * 2))
            x = res.x
            z, w = cv.true_value(x)
            print("  tau %.2f: smooth %.3f, pool Z2r %.4e (%d it)" % (tau, res.fun, z, res.nit), flush=True)
        check_weight(w, tol=1e-9, name="optimum")
        full = c2_of_weights(o["d2dir"], w[None, :], pt.col_sizes(w)[None, ...])
        r = pt.norms(w, tail_sup_general(pt.tl, w))
        print("  full scan: Z2r %.4e Z2up %.4e; A %.3e Ay %.3e Aop %.3e kappa %.3g; last ratio %.4f" % (full[1][0], full[2][0], r["A"], r["Ay"], r["Aop"], r["kappa"], w[-1] / w[-2]), flush=True)
        ref = [w] + ref[:4]
    if "csv" in o:
        with open(o["csv"], "w", newline="") as fh:
            wr = csv.writer(fh)
            wr.writerow(["q", "w", "ratio_w_q_over_w_q-1"])
            for q in range(ks + 1):
                wr.writerow([q, "%.8g" % w[q], "%.6g" % (w[q] / w[q - 1] if q else 1)])
    return 0


def main(argv):
    o = opts(argv)
    if o.get("point") == "1":
        return run_point(o)
    if o.get("resp") == "1":
        return run_resp(o)
    if "check" in o:
        return run_check(o)
    if o.get("d2") == "1":
        return run_d2(o)
    if "opt2" in o:
        return run_opt2(o)
    if "opt" in o:
        return run_opt(o)
    if "profile" in o:
        return run_profile(o)
    if "arbcheck" in o:
        return run_arbcheck(o)
    if "d2check" in o:
        return run_d2check(o)
    if "grid" in o:
        return run_grid(o)
    if "convex" in o:
        return run_convex(o)
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
