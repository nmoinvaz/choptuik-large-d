#!/usr/bin/env python3
"""Independent review of B_chain.md section 17 (#366): Lemma L' and Theorem F' (proof/B1_flow_review.md).

Shares with b5_labelflow.py, b5_flow.py, b5_label.py, b5_jump.py: python-flint, the equations of B5_inner.md 1.2 and Lemma 2 (the inner
field G0, the exact eps-system), the zero's centre (krawczyk.XHAT, A_STAR and WF_STAR below) and lemma S's stored numbers (rp = 0.141,
domain D of A_certify.md 11.3), each said where it is read. It imports none of those four scripts, nor b5_formulas, b5_bounds or
fixed_point (fixed_point.setup only in `series --check`, as a check). Records are read, not recomputed: b5_flow_cont_Kf_L79 (x', x, trace),
b5_labelflow_u*.json (eps_flow), b5_jump / b7_ift records (C_E, B7's numbers). float64 and python-flint only; scipy for the ODE solver; no
np.longdouble. All runs `nice -n 10`; the transport is numerical (midpoints; the error is read from the spread over step, order, start z0).

    python3 b5_flow_review.py series --N=40 --check      my formal series Y_N of the inner solution against fixed_point.setup (exit 0 at 3e-55)
    python3 b5_flow_review.py label                      Lemma L': my transport of the 7 x 7 secant system from z0 to u* and ||R~||_inf (3 min);
        --ustar=0.0091 --z0=0.0001 reproduces the stored double-precision 0.060019 (b5_label_numeric_far.json)
        --mutate=dropP drops the P <- Phi coupling: exit 1;  --mutate=sign wrong sign of the stiff exponent: exit 1
    python3 b5_flow_review.py flow --cache=grid.npz --json=flow.json
        Theorem F': the true linearized flow V = n W at n = e^80 (forcing from the exact eps-system, slaved b-mode) with the worst start data
        in B5(1)'s ball x', my entrywise majorant, and both against the record's x (8 min the first time, 3 min with the cache)
        --mutate=forcex100 forcing times 100: exit 1;  --mutate=fastsign fast kernel with the wrong sign: exit 1
    python3 b5_flow_review.py domain [--sym] [--zmax=X]  hypothesis (a): the discs of the Cauchy estimates against lemma S's domain D (exit 1:
                                                          6 of 111 discs leave D); --zmax=0.0075 keeps the panels that end below 0.0075: exit 0
    python3 b5_flow_review.py joint [--mutate=exp]       ln n0, ln C7 and the split of the 5.00 from the stored numbers (exit 0; --mutate=exp: 1)
Exit 0 when the checks pass, 1 when one fails, 2 on a self-test failure.
"""
import json
import math
import os
import sys

from flint import acb, acb_mat, acb_series, arb, ctx

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
CMD = next((a for a in sys.argv[1:] if not a.startswith("--")), "")

# ---- the zero's centre: krawczyk.XHAT (the stored centre of Theorem A's box; read, not recomputed) -------------------
A_STAR, WF_STAR = "2.5421480475", "0.7769940136"
W0 = "1.64389375"                                        # w = 2 pi wf / W0 as in krawczyk.normalization
ODD = (1, -1)
EVEN = (2, 0, -2)


def omega(prec=256):
    ctx.prec = prec
    return 2 * arb.pi() / arb(W0) * arb(WF_STAR)


# ----------------------------------------------------------------------------------------------------------------------
# 1. the inner field and its formal series (my own transcription of B5_inner.md Lemma 2)
# ----------------------------------------------------------------------------------------------------------------------
class Ops:
    """harmonic algebra over any ring with + - * (acb_series for the formal series, acb for points)"""

    def __init__(self, w, zero, one):
        self.w, self.zero, self.one = w, zero, one
        self.I = acb(0, 1)

    def D(self, X, k):
        return {m: (k + self.I * m * self.w) * X[m] for m in ODD}

    def op(self, C, X):
        """[C X] odd result, C on {0,+-2}, X odd"""
        return {m: sum((C[nu] * X[m - nu] for nu in EVEN if (m - nu) in ODD), self.zero) for m in ODD}

    def sq(self, P):
        """[P P]/2 on the even set"""
        out = {}
        for nu in EVEN:
            out[nu] = sum((P[a] * P[nu - a] for a in ODD if (nu - a) in ODD), self.zero) / 2
        return out

    def ee(self, A, B):
        """[A B] even x even -> even set"""
        out = {}
        for nu in EVEN:
            out[nu] = sum((A[a] * B[nu - a] for a in EVEN if (nu - a) in EVEN), self.zero)
        return out

    def cinv(self, C, X):
        """C^{-1} X for the 2 x 2 operator X -> [C X]"""
        a, b = C[0], C[2]            # (CX)_{+1} = C0 X_{+1} + C2 X_{-1};  (CX)_{-1} = C_{-2} X_{+1} + C0 X_{-1}
        c = C[-2]
        det = a * a - b * c
        inv = 1 / det
        return {1: (a * X[1] - b * X[-1]) * inv, -1: (a * X[-1] - c * X[1]) * inv}


def zG0(o, z, P, Phi, C):
    """z * G0 of Lemma 2 times 2 z (so no division by z):  2 z^2 G0 = (C^2 - I) Phi + z C (B0 P - D2 Q0) + 2 z^2 [C0' Q0]
    - z D Phi, with Q0 = C^-1 (Phi + D P), B0 X = [[C E0] X], C0' = [C E0]/2.  Returns 2 z^2 G0."""
    E0 = o.sq(P)
    CE = o.ee(C, E0)
    Q0 = o.cinv(C, {m: Phi[m] + o.D(P, 1)[m] for m in ODD})
    B0P = o.op(CE, P)
    D2Q = o.D(Q0, 2)
    inner = o.op(C, {m: B0P[m] - D2Q[m] for m in ODD})
    CPhi = o.op(C, Phi)
    C2Phi = o.op(C, CPhi)
    DPhi = o.D(Phi, 1)
    C0p = {nu: CE[nu] / 2 for nu in EVEN}
    CpQ = o.op(C0p, Q0)
    return {m: (C2Phi[m] - Phi[m]) + z * inner[m] + 2 * z * z * CpQ[m] - z * DPhi[m] for m in ODD}


def formal_series(N, prec=320):
    """Y_N = (P, Phi, C) as acb_series of length N, by iterating  Phi = 2 z^2 Phi' - 2 z^2 G0, P' = Phi/(2z), C' = [C E0]/2
    from P(0) = (-+ i A/2), C(0) = 1, Phi(0) = 0 (Gauss-Seidel: Phi, then P, then C)."""
    ctx.prec = prec
    ctx.cap = N
    w = omega(prec)
    I = acb(0, 1)
    z = acb_series([0, 1])
    zero = acb_series([0])
    o = Ops(w, zero, acb_series([1]))
    A = arb(A_STAR)
    P0 = {1: -I * A, -1: I * A}                 # d_0 = 2 F_h of fixed_point.setup (D = xi P, F_h = -+ i A/2)
    P = {m: acb_series([P0[m]]) for m in ODD}
    Phi = {m: acb_series([0]) for m in ODD}
    C = {0: acb_series([1]), 2: acb_series([0]), -2: acb_series([0])}
    for it in range(N + 6):
        g = zG0(o, z, P, Phi, C)
        Phi = {m: cut(2 * z * z * Phi[m].derivative() - g[m], N) for m in ODD}
        P = {m: cut(acb_series([P0[m]]) + _shift_down(Phi[m], N) / 2, N) for m in ODD}
        # integral of Phi/(2z): Phi = z phi1 + ... -> P = P0 + int (Phi/z)/2
        E0 = o.sq(P)
        CE = o.ee(C, E0)
        C = {nu: cut(acb_series([1 if nu == 0 else 0]) + (CE[nu] / 2).integral(), N) for nu in EVEN}
    P = {m: acb_series([cf(P[m], k).mid() for k in range(N)]) for m in ODD}
    Phi = {m: acb_series([cf(Phi[m], k).mid() for k in range(N)]) for m in ODD}
    C = {m: acb_series([cf(C[m], k).mid() for k in range(N)]) for m in EVEN}
    return dict(P=P, Phi=Phi, C=C, w=w.mid(), N=N)


def cut(s, N):
    """re-pad to N known coefficients (each derivative loses one order of precision; the iteration refills them)"""
    return acb_series([cf(s, k) for k in range(N)])


def cf(s, k):
    """coefficient k of an acb_series (coeffs() drops trailing zeros)"""
    cs = s.coeffs()
    return cs[k] if k < len(cs) else acb(0)


def _shift_down(s, N):
    """integral of s/z where s(0) = 0, i.e. sum_k s_k z^k / k"""
    return acb_series([acb(0)] + [cf(s, k) / k for k in range(1, N)])


def cmd_series():
    N = int(OPTS.get("N", 60))
    Y = formal_series(N)
    for m in ODD:
        print("P", m, [cf(Y["P"][m], k).mid().str(12) for k in range(4)])
    for nu in EVEN:
        print("C", nu, [cf(Y["C"][nu], k).mid().str(12) for k in range(4)])
    if "check" in OPTS:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import fixed_point as FP  # check only
        ctx.prec = 320
        w = acb(arb(2) * arb.pi() / arb(W0) * arb(WF_STAR))
        sa, Nn, Pp, Qq, Cc, R = FP.setup(acb(A_STAR), w, 0.14, 320, N)
        worst = 0.0
        for m in ODD:
            a = Pp[m].coeffs()
            b = Y["P"][m]
            for k in range(min(len(a), N - 1)):
                d = abs(a[k] - cf(b, k)) / (abs(a[k]) + abs(cf(b, k)) + arb("1e-300"))
                worst = max(worst, float(d.mid()))
        for nu in EVEN:
            a = Cc[nu].coeffs()
            b = Y["C"][nu]
            for k in range(min(len(a), N - 1)):
                d = abs(a[k] - cf(b, k)) / (abs(a[k]) + abs(cf(b, k)) + arb("1e-300"))
                worst = max(worst, float(d.mid()))
        print(f"max relative difference to fixed_point.setup coefficients P, C: {worst:.2e}")
        return 0 if worst < 1e-30 else 1
    return 0


# ----------------------------------------------------------------------------------------------------------------------
# 2. the 7 x 7 field, its Jacobian along z = 1/U, and the transport of phi = e^{1/(2z)} psi
# ----------------------------------------------------------------------------------------------------------------------
ORDER = [("P", 1), ("P", -1), ("F", 1), ("F", -1), ("C", 0), ("C", 2), ("C", -2)]


def field(o, z, Y):
    """F(z, Y) for Y = list of 7 (P+1, P-1, Phi+1, Phi-1, C0, C2, C-2), as a list of 7: (P', Phi', C')"""
    P = {1: Y[0], -1: Y[1]}
    Phi = {1: Y[2], -1: Y[3]}
    C = {0: Y[4], 2: Y[5], -2: Y[6]}
    g = zG0(o, z, P, Phi, C)                       # 2 z^2 G0
    CE = o.ee(C, o.sq(P))
    zi = 1 / z
    Pp = [Phi[m] * zi / 2 for m in (1, -1)]
    Fp = [(Phi[m] + g[m]) * zi * zi / 2 for m in (1, -1)]
    Cp = [CE[nu] / 2 for nu in (0, 2, -2)]
    return Pp + Fp + Cp


def compose(Yc, zt, N):
    """polynomial Y_N(z) at the series z(t): the 7 components"""
    out = []
    for key, m in ORDER:
        if key == "F":
            s = Yc["Phi"][m]
        else:
            s = Yc[key][m]
        cs = [cf(s, k) for k in range(N)]
        acc = acb_series([cs[N - 1]])
        for k in range(N - 2, -1, -1):
            acc = acc * zt + cs[k]
        out.append(acc)
    return out


def jac_taylor(Yc, o, Uc, L, N, hfd="1e-40"):
    """Taylor coefficients (L of them) in t of the 7 x 7 Jacobian A_z(z(t)) at z(t) = 1/(Uc + t), by finite differences of
    the exact (holomorphic) field in 320-bit arithmetic: step 1e-40, error ~1e-40"""
    ctx.cap = L
    zt = acb_series([Uc, 1]).inv()
    Y = compose(Yc, zt, N)
    F0 = field(o, zt, Y)
    h = arb(hfd)
    cols = []
    for j in range(7):
        Yj = [Y[i] + (h if i == j else 0) for i in range(7)]
        Fj = field(o, zt, Yj)
        cols.append([(Fj[i] - F0[i]) / h for i in range(7)])
    return zt, Y, cols


def mat_series(zt, cols, L):
    """M(U) = 1/2 - z^2 A_z as L coefficient matrices in t (U = Uc + t)"""
    z2 = zt * zt
    mats = [[[acb(0)] * 7 for _ in range(7)] for _ in range(L)]
    for j in range(7):
        for i in range(7):
            s = -(z2 * cols[j][i])
            for m in range(L):
                mats[m][i][j] = cf(s, m)
    for i in range(7):
        mats[0][i][i] += acb(1) / 2
    return [acb_mat(M) for M in mats]


def midmat(M):
    return acb_mat([[M[i, j].mid() for j in range(M.ncols())] for i in range(M.nrows())])


def panel(Yc, o, Uc, h, L, N, drop=False, flip=False):
    """transfer matrix of phi from U = Uc to U = Uc - h (z grows)"""
    zt, Y, cols = jac_taylor(Yc, o, Uc, L, N)
    if drop:                                         # mutation: drop the P <- Phi coupling (rows P, column Phi)
        for j in (2, 3):
            for i in (0, 1):
                cols[j][i] = acb_series([0])
    Ms = mat_series(zt, cols, L)
    if flip:                                         # mutation: the stiff exponent with the wrong sign (-1/2 in place of +1/2)
        Ms[0] = Ms[0] - acb_mat(7, 7, [1 if i == j else 0 for i in range(7) for j in range(7)])
    cs = [acb_mat(7, 7, [1 if i == j else 0 for i in range(7) for j in range(7)])]
    for m in range(L - 1):
        acc = Ms[0] * cs[m]
        for j in range(1, m + 1):
            acc = acc + Ms[j] * cs[m - j]
        cs.append(acc * (acb(1) / (m + 1)))
    T = cs[0] * 0
    hp = acb(1)
    for m in range(L):
        T = T + cs[m] * hp
        hp = hp * (-h)
    return T


def generator(Yc, o, N, zg="1e-14"):
    """G = lim_{z->0} z (A_PhiPhi - 1/(2z^2)), evaluated at z = 1e-14 (error ~1e-14), by finite differences of the field"""
    zv = arb(zg)
    zs = acb_series([zv])
    ctx.cap = 1
    Y = [acb_series([sum((cf(Yc["Phi" if k == "F" else k][m], j) * zv ** j for j in range(N)), acb(0))]) for k, m in ORDER]
    F0 = field(o, zs, Y)
    h = arb("1e-45")
    G = [[acb(0)] * 2 for _ in range(2)]
    for j in (2, 3):
        Yj = [Y[i] + (h if i == j else 0) for i in range(7)]
        Fj = field(o, zs, Yj)
        for i in (2, 3):
            val = cf((Fj[i] - F0[i]) / h, 0) - (1 / (2 * zv * zv) if i == j else 0)
            G[i - 2][j - 2] = val * zv
    return acb_mat(G)


def eig2(G):
    a, b, c, d = (G[0, 0].mid(), G[0, 1].mid(), G[1, 0].mid(), G[1, 1].mid())
    tr, det = a + d, a * d - b * c
    disc = (tr * tr - 4 * det).sqrt()
    lams = [(tr + disc) / 2, (tr - disc) / 2]
    cols = []
    for lam in lams:
        v = [b, lam - a]                                  # (G - lam) v = 0: a - lam)v0 + b v1 = 0 -> v = (b, lam - a)
        nrm = (abs(v[0]) ** 2 + abs(v[1]) ** 2).sqrt()
        cols.append([v[0] / nrm, v[1] / nrm])
    V = acb_mat([[cols[0][0], cols[1][0]], [cols[0][1], cols[1][1]]])
    return lams, V


def zpow(z, lams, V):
    """z^G = V diag(z^lam) V^-1"""
    D = acb_mat([[z ** lams[0], 0], [0, z ** lams[1]]])
    return V * D * V.inv()


def inf_norm(M):
    return max(float(sum((abs(M[i, j]) for j in range(M.ncols())), arb(0)).mid()) for i in range(M.nrows()))


def label_matrix(Yc, o, G, z0, ustar, dU, L, N, drop=False, flip=False):
    """label matrix I + R~ at ustar for solutions started at z0 with label k (phi_Phi = z0^G k, phi_P = z0 phi_Phi, phi_C = 0)"""
    lams, V = eig2(G)
    Z0 = zpow(acb(z0), lams, V)
    S = [[acb(0)] * 2 for _ in range(7)]
    for i in range(2):
        for j in range(2):
            S[2 + i][j] = Z0[i, j]
            S[i][j] = acb(z0) * Z0[i, j]
    S0 = acb_mat(S)
    U0, U1 = 1 / arb(z0), 1 / arb(ustar)
    Uc = U0
    T = acb_mat(7, 7, [1 if i == j else 0 for i in range(7) for j in range(7)])
    big = float(OPTS.get("big", "1500"))                # above U = big the panels are wider (dUbig, Lbig, Nbig): z <= 1/big
    while Uc > U1:
        if float(Uc) > big:
            hstep = min(arb(float(OPTS.get("dUbig", "10"))), Uc - arb(big))
            Pn = panel(Yc, o, Uc, hstep, int(OPTS.get("Lbig", "30")), int(OPTS.get("Nbig", "14")), drop, flip)
        else:
            hstep = min(arb(dU), Uc - U1)
            Pn = panel(Yc, o, Uc, hstep, L, N, drop, flip)
        T = midmat(midmat(Pn) * T)
        Uc = Uc - hstep
    out = T * S0
    Phi = acb_mat([[out[2, 0], out[2, 1]], [out[3, 0], out[3, 1]]])
    lab = zpow(acb(ustar), [-l for l in lams], V) * Phi
    return lab, V, out


def run_label():
    ustar = float(OPTS.get("ustar", "0.00919681"))
    N = int(OPTS.get("N", 40))
    L = int(OPTS.get("L", 30))
    dU = float(OPTS.get("dU", 6))
    z0s = [float(x) for x in OPTS.get("z0", "0.0001,0.00005").split(",")]
    Yc = formal_series(N + 2)
    ctx.prec = 320
    w = Yc["w"]
    o = Ops(w, acb(0), acb(1))
    G = generator(Yc, o, N)
    lams, V = eig2(G)
    print("G eigenvalues", [l.mid().str(8) for l in lams])
    ctx.prec = int(OPTS.get("prec", 200))
    rows = []
    for z0 in z0s:
        lab, V, out = label_matrix(Yc, o, G, z0, ustar, dU, L, N, drop=(MUT == "dropP"), flip=(MUT == "sign"))
        Rt = V.inv() * (lab - acb_mat(2, 2, [1, 0, 0, 1])) * V
        nrm = inf_norm(Rt)
        MP = acb_mat([[out[0, 0], out[0, 1]], [out[1, 0], out[1, 1]]])
        MC = acb_mat([[out[4, 0], out[4, 1]], [out[5, 0], out[5, 1]], [out[6, 0], out[6, 1]]])
        pP = inf_norm(V.inv() * MP * V)                      # ||V^-1 phi_P(u*)|| per unit ||a(0)||_inf, a = V^-1 k (the record's flow_pt)
        pC = inf_norm(MC * V)                                # ||phi_C(u*)|| per unit ||a(0)||_inf (flow_psC)
        print(f"z0 {z0}: ||R~||_inf = {nrm:.6f}   slow components at u* per unit ||a(0)||: P {pP:.3e}   C {pC:.3e}")
        rows.append(dict(z0=z0, R=nrm, phiP=pP, phiC=pC))
    here = os.path.dirname(os.path.abspath(__file__))
    bad = 0
    mine = max(r["R"] for r in rows)
    recf = os.path.join(here, f"b5_labelflow_u{OPTS.get('ustar', '0.00919681')}.json")
    ref = None
    if os.path.exists(recf):
        rec = json.load(open(recf))
        eps_flow = rec["epsL"]
        ref = dict(eps_flow=eps_flow, flow_pt=rec.get("flow_pt"), flow_psC=rec.get("flow_psC"))
        print(f"mine {mine:.5f} against eps_flow {eps_flow:.5f} (ratio {mine / eps_flow:.3f}); stored flow_pt {rec.get('flow_pt'):.3e}, flow_psC {rec.get('flow_psC'):.3e}")
        if not (math.isfinite(mine) and mine <= eps_flow):
            print("FAIL: the numerical label variation exceeds the certified eps_flow")
            bad += 1
        if rec.get("flow_pt") and not (max(r["phiP"] for r in rows) <= rec["flow_pt"] and max(r["phiC"] for r in rows) <= rec["flow_psC"]):
            print("FAIL: the slow components at u* exceed the stored flow_pt / flow_psC")
            bad += 1
    far = json.load(open(os.path.join(here, "b5_label_numeric_far.json")))
    for zf, rf in zip(far["z"], far["R"]):
        if abs(zf - ustar) < 1e-9 and 1e-4 in z0s:
            mm = next(r["R"] for r in rows if r["z0"] == 1e-4)
            print(f"stored double-precision variation at {zf}: {rf:.6f}; mine at z0 = 1e-4: {mm:.6f}")
            if abs(mm - rf) > 2e-4:
                print("FAIL: my label differs from the stored double-precision flow")
                bad += 1
    if "json" in OPTS:
        json.dump(dict(ustar=ustar, rows=rows, ref=ref, mutate=MUT, N=N, L=L, dU=dU), open(OPTS["json"], "w"))
    return 1 if bad else 0


# ----------------------------------------------------------------------------------------------------------------------
# 4. the exact eps-system (B5_inner.md 1.2: closed in (P, Q, C, Theta)) and its first-order forcing along the path
# ----------------------------------------------------------------------------------------------------------------------
def _mat(L):
    cols = [L({1: acb(1), -1: acb(0)}), L({1: acb(0), -1: acb(1)})]
    return acb_mat([[cols[0][1], cols[1][1]], [cols[0][-1], cols[1][-1]]])


def _solve2(M, v):
    x = M.solve(acb_mat([[v[1]], [v[-1]]]))
    return {1: x[0, 0], -1: x[1, 0]}


class EpsModel:
    """the exact system of B5_inner.md 1.2 at a given eps, evaluated at a point (acb)"""

    def __init__(self, w):
        self.o = Ops(w, acb(0), acb(1))

    def maps(self, z, eps, P, Q, C, Th):
        o = self.o
        e1 = eps * (1 - eps)
        CT = o.ee(C, Th)
        Cop = lambda X: o.op(C, X)
        Bop = lambda X: o.op(CT, X)
        def Eop(X):
            DX, BX = o.D(X, 1), Bop(X)
            CX = Cop({k: X[k] - eps * DX[k] for k in ODD})
            return {m: CX[m] + e1 * z * BX[m] for m in ODD}
        Mop = lambda X: {m: X[m] - (eps / z) * Cop(Cop(X))[m] for m in ODD}
        return Cop, Bop, Eop, Mop

    def phi_rel(self, z, eps, P, Q, C, Th):
        """Phi from the relation (I - (eps/z) C^2) Phi = E Q - D P + eps' C B P"""
        o = self.o
        e1 = eps * (1 - eps)
        Cop, Bop, Eop, Mop = self.maps(z, eps, P, Q, C, Th)
        EQ, DP, CBP = Eop(Q), o.D(P, 1), Cop(Bop(P))
        rhs = {m: EQ[m] - DP[m] + e1 * CBP[m] for m in ODD}
        return _solve2(_mat(Mop), rhs)

    def q_of(self, z, eps, P, Phi, C, Th):
        o = self.o
        e1 = eps * (1 - eps)
        Cop, Bop, Eop, Mop = self.maps(z, eps, P, None, C, Th)
        MPhi, DP, CBP = Mop(Phi), o.D(P, 1), Cop(Bop(P))
        rhs = {m: MPhi[m] + DP[m] - e1 * CBP[m] for m in ODD}
        return _solve2(_mat(Eop), rhs)

    def rates(self, z, eps, P, Q, C, Th):
        """P_z, Q_z, C_z, Theta_z of (a)-(d)"""
        o = self.o
        Cop, Bop, Eop, Mop = self.maps(z, eps, P, Q, C, Th)
        Phi = self.phi_rel(z, eps, P, Q, C, Th)
        Pz = {m: Phi[m] / (2 * z) for m in ODD}
        D2Q, BP, CPhi = o.D(Q, 2), Bop(P), Cop(Phi)
        A2 = {m: -z * D2Q[m] + (1 - eps) * z * BP[m] for m in ODD}
        Qz = {m: (CPhi[m] + A2[m]) / (2 * z * z) for m in ODD}
        CTh = o.ee(C, Th)
        Cz = {nu: (1 - eps) * CTh[nu] / 2 for nu in EVEN}
        PP, QQ = o.ee_odd(P, P), o.ee_odd(Q, Q)
        Eh = {nu: (PP[nu] + eps * z * QQ[nu]) / 2 for nu in EVEN}
        TE, TT = o.ee(Th, Eh), o.ee(Th, Th)
        h = {nu: Eh[nu] - (1 + eps) * Th[nu] + eps * z * (TE[nu] - (1 - eps) * TT[nu]) for nu in EVEN}
        Thz = {nu: h[nu] / (2 * eps * z) for nu in EVEN}
        return Pz, Qz, Cz, Thz, Phi

    def field(self, z, eps, P, Phi, C, vt, dl="1e-30"):
        """the vector field in (P, Phi, C, vartheta): Phi_z by a central difference of the relation along the flow"""
        o = self.o
        E0 = {nu: v for nu, v in o.sq(P).items()}
        Th = {nu: E0[nu] + vt[nu] for nu in EVEN}
        Q = self.q_of(z, eps, P, Phi, C, Th)
        Pz, Qz, Cz, Thz, Phi2 = self.rates(z, eps, P, Q, C, Th)
        d = arb(dl)

        def at(sg):
            Ps = {m: P[m] + sg * d * Pz[m] for m in ODD}
            Qs = {m: Q[m] + sg * d * Qz[m] for m in ODD}
            Cs = {nu: C[nu] + sg * d * Cz[nu] for nu in EVEN}
            Ts = {nu: Th[nu] + sg * d * Thz[nu] for nu in EVEN}
            return self.phi_rel(z + sg * d, eps, Ps, Qs, Cs, Ts)
        pp, pm = at(1), at(-1)
        Phiz = {m: (pp[m] - pm[m]) / (2 * d) for m in ODD}
        PPz = o.ee_odd(P, Pz)
        vtz = {nu: Thz[nu] - PPz[nu] for nu in EVEN}
        return Pz, Phiz, Cz, vtz, Phi2, Phi


def _ee_odd(self, A, B):
    """[A B] for odd x odd -> even set (no 1/2)"""
    return {nu: sum((A[a] * B[nu - a] for a in ODD if (nu - a) in ODD), self.zero) for nu in EVEN}


Ops.ee_odd = _ee_odd


def inner_state(Yc, z, N):
    """Y_in(z) at a complex point z from the series (numbers)"""
    def ev(s):
        acc = acb(0)
        for k in range(N - 1, -1, -1):
            acc = acc * z + cf(s, k)
        return acc
    return ({m: ev(Yc["P"][m]) for m in ODD}, {m: ev(Yc["Phi"][m]) for m in ODD}, {nu: ev(Yc["C"][nu]) for nu in EVEN})


def forcing_at(model, Yc, z, N, eps="1e-40"):
    """(f_P, f_Phi, f_C) = (F_eps - F_0)/eps at Y_in(z), vartheta = 0, and Xi_in = the vartheta rate at Y_in (eps -> 0)"""
    e = arb(eps)
    P, Phi, C = inner_state(Yc, z, N)
    vt0 = {nu: acb(0) for nu in EVEN}
    Pz, Phiz, Cz, vtz, _, _ = model.field(z, e, P, Phi, C, vt0)
    o = model.o
    g = zG0(o, z, P, Phi, C)                              # 2 z^2 G0
    CE = o.ee(C, o.sq(P))
    F0P = {m: Phi[m] / (2 * z) for m in ODD}
    F0Phi = {m: (Phi[m] + g[m]) / (2 * z * z) for m in ODD}
    F0C = {nu: CE[nu] / 2 for nu in EVEN}
    fP = [(Pz[m] - F0P[m]) / e for m in (1, -1)]
    fPhi = [(Phiz[m] - F0Phi[m]) / e for m in (1, -1)]
    fC = [(Cz[nu] - F0C[nu]) / e for nu in (0, 2, -2)]
    Xi = [vtz[nu] for nu in (0, 2, -2)]
    return fP, fPhi, fC, Xi


# ----------------------------------------------------------------------------------------------------------------------
# 5. the path, the true linearized flow V = n W and my majorant
# ----------------------------------------------------------------------------------------------------------------------
def jac_point(o, Yc, z, N, hfd="1e-40"):
    """A_z at the inner state, 7 x 7 numpy complex, finite differences of the field in 480-bit arithmetic"""
    import numpy as np
    P, Phi, C = inner_state(Yc, z, N)
    Y = [P[1], P[-1], Phi[1], Phi[-1], C[0], C[2], C[-2]]
    F0 = field(o, z, Y)
    h = arb(hfd)
    A = np.zeros((7, 7), complex)
    for j in range(7):
        Yj = [Y[i] + (h if i == j else 0) for i in range(7)]
        Fj = field(o, z, Yj)
        for i in range(7):
            A[i, j] = complex((Fj[i] - F0[i]) / h)
    return A


def path_points(alpha, c, ustar, r1, z0, dU=1.0, dth=0.01):
    """z(tau), dz/dtau on the path: tau runs over the ray in U = 1/|z| (z = e^{i alpha}/U, tau = 1/z0 - U), then the spiral in theta
    (tau = (1/z0 - 1/r1) + (alpha - theta))"""
    import numpy as np
    ea = complex(math.cos(alpha), math.sin(alpha))
    Ua, Ub = 1 / z0, 1 / r1
    nr = int(math.ceil((Ua - Ub) / dU))
    taus, zs, dz, kinds = [], [], [], []
    for k in range(nr + 1):
        U = Ua - (Ua - Ub) * k / nr
        taus.append(Ua - U)
        zs.append(ea / U)
        dz.append(ea / (U * U))                             # dz/dtau = dz/d(-U)... tau = Ua - U: dz/dtau = -dz/dU = ea / U^2
        kinds.append("ray")
    T0 = Ua - Ub
    ns = int(math.ceil(alpha / dth))
    import cmath
    for k in range(1, ns + 1):
        th = alpha - alpha * k / ns
        z = ustar * cmath.exp(complex(-c, 1) * th)
        taus.append(T0 + (alpha - th))
        zs.append(z)
        dz.append(-z * complex(-c, 1))                       # dz/dtau = -dz/dtheta
        kinds.append("spiral")
    return np.array(taus), np.array(zs), np.array(dz), kinds


def run_flow():
    import numpy as np
    from scipy.interpolate import CubicSpline
    from scipy.integrate import solve_ivp
    ustar = float(OPTS.get("ustar", "0.00919681"))
    r1 = float(OPTS.get("r1", "0.008695"))
    z0 = float(OPTS.get("z0", "0.002"))
    N = int(OPTS.get("N", 48))
    kappa = 0.3
    alpha = math.pi / 2 + kappa
    c = math.log(ustar / r1) / alpha
    Yc = formal_series(N + 2, 480)
    ctx.prec = 480
    w = Yc["w"]
    model = EpsModel(w)
    o = model.o
    taus, zs, dzs, kinds = path_points(alpha, c, ustar, r1, z0, dU=float(OPTS.get("dU", "1.0")), dth=float(OPTS.get("dth", "0.01")))
    K = len(taus)
    print(f"path points {K}, c = {c:.6f}")
    cache = OPTS.get("cache")
    if cache and os.path.exists(cache):
        dat = np.load(cache)
        Areg, fv, Xv = dat["Areg"], dat["fv"], dat["Xv"]
    else:
        Areg = np.zeros((K, 7, 7), complex)
        fv = np.zeros((K, 7), complex)
        Xv = np.zeros((K, 3), complex)
        for k in range(K):
            z = acb(zs[k].real, zs[k].imag)
            A = jac_point(o, Yc, z, N)
            A[2, 2] -= 1 / (2 * zs[k] ** 2)
            A[3, 3] -= 1 / (2 * zs[k] ** 2)
            Areg[k] = A
            fP, fPhi, fC, Xi = forcing_at(model, Yc, z, N)
            fv[k] = [complex(fP[0]), complex(fP[1]), complex(fPhi[0]), complex(fPhi[1]), complex(fC[0]), complex(fC[1]), complex(fC[2])]
            Xv[k] = [complex(x) for x in Xi]
            if k % 100 == 0:
                print(f"  grid {k}/{K}", flush=True)
        if cache:
            np.savez(cache, Areg=Areg, fv=fv, Xv=Xv, taus=taus, zs=zs)
    if "gridonly" in OPTS:
        return None
    # the C-row coupling of the slaved vartheta: V_C' += z [C Xi]  (V_vt = 2 z Xi)
    Cin = np.zeros((K, 3), complex)
    for k in range(K):
        z = acb(zs[k].real, zs[k].imag)
        _, _, C = inner_state(Yc, z, N)
        Cin[k] = [complex(C[0]), complex(C[2]), complex(C[-2])]
    fC_extra = np.zeros((K, 3), complex)
    for k in range(K):
        Cd = {0: Cin[k][0], 2: Cin[k][1], -2: Cin[k][2]}
        Xd = {0: Xv[k][0], 2: Xv[k][1], -2: Xv[k][2]}
        prod = {nu: sum((Cd[a] * Xd[nu - a] for a in EVEN if (nu - a) in EVEN), 0) for nu in EVEN}
        fC_extra[k] = zs[k] * np.array([prod[0], prod[2], prod[-2]])
    ftot = fv.copy()
    ftot[:, 4:7] += fC_extra
    nray = sum(1 for k in kinds if k == "ray")
    legs = [(0, nray - 1), (nray - 1, K - 1)]               # the path has a corner at r1: one spline per leg
    PHI = np.zeros((7, 7))
    PHI[2, 2] = PHI[3, 3] = 1.0
    FS = -1.0 if MUT == "fastsign" else 1.0                  # mutation: the fast kernel with the wrong sign (the fast mode grows)
    legd = []
    for (i0, i1) in legs:
        sl = slice(i0, i1 + 1)
        legd.append(dict(t0=taus[i0], t1=taus[i1], spA=CubicSpline(taus[sl], Areg[sl].reshape(-1, 49)), spf=CubicSpline(taus[sl], ftot[sl]),
                         spz=CubicSpline(taus[sl], zs[sl]), spdz=CubicSpline(taus[sl], dzs[sl])))

    def make(leg):
        spA, spf, spz, spdz = leg["spA"], leg["spf"], leg["spz"], leg["spdz"]

        def Mat(t):
            z = spz(t)
            return spA(t).reshape(7, 7) + FS * PHI / (2 * z * z)

        def rhs_col(t, v):
            return np.concatenate([spdz(t) * (Mat(t) @ v[:7] + spf(t) * v[7]), [0]])

        def jac_col(t, v):
            J = np.zeros((8, 8), complex)
            J[:7, :7] = spdz(t) * Mat(t)
            J[:7, 7] = spdz(t) * spf(t)
            return J
        return rhs_col, jac_col
    cols = []
    for j in range(8):
        y = np.zeros(8, complex)
        y[j] = 1.0
        sols = []
        for leg in legd:
            rhs_col, jac_col = make(leg)
            sol = solve_ivp(rhs_col, (leg["t0"], leg["t1"]), y, method="BDF", jac=jac_col, rtol=1e-10, atol=1e-13, dense_output=True)
            sols.append(sol)
            y = sol.y[:, -1]
        cols.append(sols)
        print(f"  column {j}: nfev {[sl.nfev for sl in sols]} status {[sl.status for sl in sols]}", flush=True)
    return dict(taus=taus, zs=zs, legs=legd, cols=cols, Yc=Yc, alpha=alpha, c=c, K=K, Areg=Areg, fv=ftot, Xv=Xv, ustar=ustar, z0=z0,
                r1=r1, PHI=PHI, make=make)



# ----------------------------------------------------------------------------------------------------------------------
# 3. lemma S's domain against the discs of Theorem F' (hypothesis (e), (a))
# ----------------------------------------------------------------------------------------------------------------------
def in_D(z, rp):
    """lemma S's domain D = {z : 1/z in U0 + K}, U0 = sqrt2 / R+, K = {w : -3 pi/4 <= arg w <= 0} (A_certify.md 11.3)"""
    U0 = math.sqrt(2) / rp ** 2
    w = 1 / z - U0
    return (w.imag <= 1e-15 * abs(w)) and (w.imag <= w.real + 1e-15 * abs(w))


def path_panels(z0, ustar, r1, hU=4.0, hth=0.15, rcf=1.5, rp=0.141, kappa=0.3):
    """the panels of b5_flow.Path (continuity path), as I read its construction: the ray in U = 1/|z|, then the spiral in theta"""
    alpha = math.pi / 2 + kappa
    c = math.log(ustar / r1) / alpha
    q = math.sqrt(1 + c * c)
    cover = rp ** 2 * math.sin(math.pi / 4 - kappa)
    Ucov = 1 / cover
    edges = [1 / r1]
    while edges[-1] < 1 / z0 - 1e-12:
        edges.append(min(edges[-1] + min(hU, 0.999 * (edges[-1] - Ucov) / rcf), 1 / z0))
    edges = edges[::-1]
    pans = [("ray", edges[k], edges[k + 1]) for k in range(len(edges) - 1)]
    th = alpha
    L0 = math.log(cover / ustar) / c
    while th > 1e-12:
        rho = ustar * math.exp(-c * th)
        step = min(hth, 16 * rho / q)
        nxt = max(0.0, th - step, (rcf * th - L0) / (rcf + 1) + 1e-9)
        if nxt < 1e-9:
            nxt = 0.0
        pans.append(("arc", th, nxt))
        th = nxt
    return pans, alpha, c, cover


def _leg_of(res, t):
    return 0 if t <= res["legs"][0]["t1"] else 1


def _eval_col(res, j, ts):
    import numpy as np
    out = np.zeros((len(ts), 8), complex)
    for i, t in enumerate(ts):
        k = _leg_of(res, t)
        out[i] = res["cols"][j][k].sol(t)
    return out


def run_flow_cmd():
    import numpy as np
    from scipy.integrate import solve_ivp
    res = run_flow()
    if res is None:
        return 0
    taus, legs = res["taus"], res["legs"]
    ustar, z0 = res["ustar"], res["z0"]
    rec = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), OPTS.get("record", "b5_flow_cont_Kf_L79_u0.00919681.json"))))
    xs = rec["xs_data"]                                    # B5(1)'s data at z0 (stored, taken as given): P, Phi/|z0|, C, vartheta
    xprime = np.array([xs[0], xs[1], xs[2] * z0, xs[3] * z0, xs[4], xs[5], xs[6]])
    taue = np.linspace(taus[0], taus[-1], int(OPTS.get("npts", "41")))
    zz = np.array([legs[_leg_of(res, t)]["spz"](t) for t in taue])
    T = np.zeros((len(taue), 7, 7), complex)
    for j in range(7):
        T[:, :, j] = _eval_col(res, j, taue)[:, :7]
    Vf = _eval_col(res, 7, taue)[:, :7]
    if MUT == "forcex100":
        Vf = Vf * 100
    true_bound = np.abs(Vf) + np.abs(T) @ xprime                     # sup over all start data with |start| <= x' (linear: exact)
    if not np.all(np.isfinite(true_bound)):
        print("FAIL: the flow is not finite")
        return 1
    # my majorant: m' = diag(Re) m + |offdiag| m + |f|, along tau, started at x'
    m = xprime.copy()
    msols = []
    for leg in legs:
        spA, spf, spz, spdz = leg["spA"], leg["spf"], leg["spz"], leg["spdz"]

        def rhs(t, mm, spA=spA, spf=spf, spz=spz, spdz=spdz):
            z = spz(t)
            Mt = spdz(t) * (spA(t).reshape(7, 7) + (-1.0 if MUT == "fastsign" else 1.0) * res["PHI"] / (2 * z * z))
            Off = np.abs(Mt)
            np.fill_diagonal(Off, 0)
            return np.real(np.diag(Mt)) * mm + Off @ mm + np.abs(spdz(t)) * np.abs(spf(t))
        sol = solve_ivp(rhs, (leg["t0"], leg["t1"]), m, method="BDF", rtol=1e-9, atol=1e-12, dense_output=True)
        msols.append(sol)
        m = sol.y[:, -1]
    M = np.array([msols[_leg_of(res, t)].sol(t) for t in taue])
    names = ["P+", "P-", "Phi+", "Phi-", "C0", "C2", "C-2"]
    print(f"{'|z|':>9} {'arg':>6} " + " ".join(f"{n:>9}" for n in names) + "   (true flow bound |V_f| + |T| x'  /  my majorant)")
    for i in range(0, len(taue), max(1, len(taue) // 14)):
        print(f"{abs(zz[i]):9.6f} {np.angle(zz[i]):6.3f} " + " ".join(f"{true_bound[i, j]:9.3f}" for j in range(7)))
        print(" " * 17 + " ".join(f"{M[i, j]:9.3f}" for j in range(7)))
    xend = np.array(rec["x_end"])
    print("record x_end                  " + " ".join(f"{v:9.3f}" for v in xend))
    ratio_end = true_bound[-1] / xend
    print("true bound / x_end at u*      " + " ".join(f"{v:9.3f}" for v in ratio_end))
    bad = 0
    if np.any(true_bound[-1] > xend):
        print("FAIL: the true linearized flow (worst start data) exceeds x_end")
        bad += 1
    if np.any(M < true_bound * (1 - 1e-6)):
        print("FAIL: my majorant is below the true flow bound (code error)")
        bad += 1
    for t in rec["trace"]:                                  # the record's x at its panel ends: points on the ray and the end
        k = int(np.argmin(np.abs(np.abs(res["zs"]) - t[0]) + 10 * np.abs(np.angle(res["zs"]) - t[1])))
        tk = taus[k]
        Tk = np.array([_eval_col(res, j, [tk])[0, :7] for j in range(7)]).T
        tb = np.abs(_eval_col(res, 7, [tk])[0, :7]) + np.abs(Tk) @ xprime
        r = tb / np.array(t[2])
        print(f"record trace |z| {t[0]:.6f} arg {t[1]:.3f}: true bound / x = " + " ".join(f"{v:.3f}" for v in r))
        if np.any(r > 1):
            print("FAIL: true bound above the trace's x")
            bad += 1
    sx_mine = (M[-1, 2] + M[-1, 3]) / ustar
    sx_true = (true_bound[-1, 2] + true_bound[-1, 3]) / ustar
    print(f"sum over mu of x_Phi at u*: record {rec['xPhi_sum']:.1f}; my majorant {sx_mine:.1f} (ratio {sx_mine / rec['xPhi_sum']:.3f}); "
          f"the true flow's worst-case {sx_true:.1f} (ratio {sx_true / rec['xPhi_sum']:.4f})")
    if sx_mine > rec["xPhi_sum"]:
        print("NOTE: my majorant is cruder than the record's sum")
    if OPTS.get("json"):
        json.dump(dict(taue=taue.tolist(), absz=np.abs(zz).tolist(), true_bound=true_bound.tolist(), majorant=M.tolist(),
                       sx_mine=sx_mine, sx_true=sx_true, sx_record=rec["xPhi_sum"], mutate=MUT), open(OPTS["json"], "w"))
    return 1 if bad else 0


def run_joint():
    """the arithmetic that joins lemma L', theorem F' and B7 (section 17.1): ln n0, ln C7 from the stored C_E, the label constants and
    B7's stored numbers, and the split of the 5.00. Reads records: b7_ift_cont_Kf_L79_u0.00919681.json (chain C), b7_ift_flow_u0.0085.json
    (section 16), their b5_jump / b5_labelflow records. Returns 1 when a check fails."""
    here = os.path.dirname(os.path.abspath(__file__))
    ld = lambda f: json.load(open(os.path.join(here, f)))
    sets = {"C": ("b7_ift_cont_Kf_L79_u0.00919681.json", "b5_jump_cont_Kf_L79_u0.00919681.json", "b5_labelflow_u0.00919681.json"),
            "16": ("b7_ift_flow_u0.0085.json", "b5_jump_flow_u0.0085.json", "b5_labelflow_u0.00850084.json")}
    out, bad = {}, 0
    mu_exp = 1.0 if MUT == "exp" else 2.0                     # --mutate=exp: e^{1/u*} in place of e^{1/(2 u*)}
    for key, (fb, fj, fl) in sets.items():
        b7, jp, lb = ld(fb), ld(fj), ld(fl)
        us, mu = jp["ustar"], jp["mu_hi"]
        Vn, Vin, eps = lb["V_norm"], lb["Vinv_norm"], jp["epsL"]
        R = Vn * Vin * eps
        L, minbd, invJ = b7["lnorm"], b7["minbd"], b7["invJ"]
        lnCE = jp["lnCE"]
        sx = sum(jp["xPhi"])
        ln_deg = lnCE + math.log(L * Vin * Vn / ((1 - R) * minbd))      # the degree condition of b7_ift.py, solved for ln n
        lnC7 = math.log(invJ * L / (1 - eps)) + lnCE
        ln_CE_mine = 1 / (mu_exp * us) + (1 - mu) * math.log(us) + math.log(sx) + math.log(Vin)
        grid = math.ceil(ln_deg * 20 - 1e-9) / 20
        out[key] = dict(ustar=us, R=R, ln_deg=ln_deg, grid=grid, lnC7=lnC7, ln_CE_mine=ln_CE_mine, lnCE=lnCE, sx=sx, lnL=math.log(L),
                        l1R=-math.log(1 - R), inv=1 / (2 * us), mu=mu)
        print(f"{key:>3}: u* {us}, sum x_Phi {sx:.1f}, ||R|| (harmonic) {R:.4f}; ln C_E recomputed {ln_CE_mine:.3f} (stored {lnCE:.3f}); "
              f"degree threshold ln n {ln_deg:.3f} -> grid {grid:.2f} (b7: {b7['ln_n0']}); ln C7 {lnC7:.3f} (b7: {b7['lnC7']:.3f})")
        if abs(ln_CE_mine - lnCE) > 0.005:
            print("   FAIL: ln C_E does not follow from the flow sum, e^{1/(2u*)}, u*^{1-mu} and |V^-1|")
            bad += 1
        if abs(grid - b7["ln_n0"]) > 1e-9 or abs(lnC7 - b7["lnC7"]) > 1e-3:
            print("   FAIL: n0 or C7 differ from the stored B7 record")
            bad += 1
    a, b = out["C"], out["16"]
    d_inv = a["inv"] - b["inv"]
    d_u = (1 - a["mu"]) * math.log(a["ustar"]) - (1 - b["mu"]) * math.log(b["ustar"])
    d_flow = math.log(a["sx"] / b["sx"])
    d_L = a["lnL"] - b["lnL"]
    d_R = a["l1R"] - b["l1R"]
    tot = d_inv + d_u + d_flow + d_L + d_R
    print(f"split of ln n0 (16 -> C): 1/(2u*) {d_inv:+.3f}, u*^(1-mu) {d_u:+.3f}, flow sum {d_flow:+.3f} (ln C_E {a['lnCE'] - b['lnCE']:+.3f}), "
          f"||l|| {d_L:+.3f}, 1/(1-||R||) {d_R:+.3f}; total {tot:+.3f}; thresholds {a['ln_deg']:.3f} - {b['ln_deg']:.3f} = {a['ln_deg'] - b['ln_deg']:+.3f}; grid {a['grid'] - b['grid']:+.2f}")
    if abs(tot - (a["ln_deg"] - b["ln_deg"])) > 0.01:
        print("FAIL: the split does not add up")
        bad += 1
    return 1 if bad else 0


def run_domain():
    """hypothesis (a)/(e) of Theorem F': are the discs of the Cauchy estimates inside lemma S's domain D? Rebuilds the 111 panels of
    b5_flow.Path (the record says 111), takes the disc |sigma| <= Rc about each panel end in the panel variable, and finds the largest
    radius Rmax whose image lies in D (or in D u conj(D) with --sym, the author's assumption). The Taylor series of a panel needs
    Rmax >= max(Rc, h).  Exit 1 when a panel fails.  --zmax=X keeps only the panels that end below |z| = X (a control that passes)."""
    ustar = float(OPTS.get("ustar", "0.00919681"))
    r1 = float(OPTS.get("r1", "0.008695"))
    rp = float(OPTS.get("rp", "0.141"))
    rcf = float(OPTS.get("rcf", "1.5"))
    sym = "sym" in OPTS
    import cmath
    # self-test of D: the boundary of D at arg z = theta is |z| = R+ sin(3 pi/4 - theta) (A_certify.md 11.3)
    for th in (0.0, 0.7, 1.4, 1.87):
        rb = rp ** 2 * math.sin(3 * math.pi / 4 - th)
        if not (in_D(rb * (1 - 1e-9) * cmath.exp(1j * th), rp) and not in_D(rb * (1 + 1e-6) * cmath.exp(1j * th), rp)):
            print("self-test of D failed at theta", th)
            return 2
    pans, alpha, c, cover = path_panels(0.002, ustar, r1, hU=float(OPTS.get("hU", "4")), rcf=rcf, rp=rp)
    print(f"panels {len(pans)} (the record says 111), c = {c:.6f}, cover = {cover:.8f}, D{' u conj(D)' if sym else ''}")
    ea = cmath.exp(1j * alpha)

    def zof(kind, vb, sg):
        return ea / (vb + sg) if kind == "ray" else ustar * cmath.exp(complex(-c, 1) * (vb + sg))

    def inside(z):
        return in_D(z, rp) or (sym and in_D(z.conjugate(), rp))
    zmax = float(OPTS.get("zmax", "1"))
    bad, rows = 0, []
    for k, (kind, va, vb) in enumerate(pans):
        if abs(zof(kind, vb, 0)) > zmax:
            continue
        h = abs(va - vb)
        Rc = rcf * h if kind == "arc" else min(rcf * h, vb / 2, (vb - 1 / cover) * 0.999999)
        if not inside(zof(kind, vb, 0)) or not inside(zof(kind, va, 0)):
            print(f"panel {k}: the path itself leaves D")
            return 1
        lo, hi = 0.0, 4 * h + 1
        for _ in range(34):
            mid = (lo + hi) / 2
            good = all(inside(zof(kind, vb, rr * mid * cmath.exp(2j * math.pi * j / 90))) for rr in (1, 0.6, 0.3) for j in range(90))
            lo, hi = (mid, hi) if good else (lo, mid)
        need = max(Rc, h)
        rows.append((k, kind, h, Rc, lo))
        if lo < need * (1 - 1e-6):
            bad += 1
            print(f"  panel {k:3d} {kind:4s} h {h:8.4f}: Rc used {Rc:8.4f} = {Rc / h:.2f} h; largest disc inside {lo:8.4f} = {lo / h:.2f} h"
                  + ("   (< h: the disc cannot contain the panel)" if lo < h else ""))
    print(f"panels checked {len(rows)}; panels whose disc is not inside D: {bad}")
    return 1 if bad else 0


if __name__ == "__main__":
    if CMD == "series":
        sys.exit(cmd_series())
    if CMD == "joint":
        sys.exit(run_joint())
    if CMD == "flow":
        sys.exit(run_flow_cmd())
    if CMD == "domain":
        sys.exit(run_domain())
    if CMD == "label":
        sys.exit(run_label())
    print(__doc__)
    sys.exit(2)
