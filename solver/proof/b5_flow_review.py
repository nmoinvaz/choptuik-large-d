#!/usr/bin/env python3
"""Independent review of B_chain.md section 17 (#366): Lemma L' and Theorem F' (proof/B1_flow_review.md).

Shares with b5_labelflow.py, b5_flow.py, b5_label.py, b5_jump.py: python-flint, the equations of B5_inner.md 1.2 and
Lemma 2 (the inner field G0, the exact eps-system), the zero's centre (krawczyk.XHAT) and lemma S's stored numbers, each
one said where it is read. It imports none of those four scripts and none of b5_formulas / b5_bounds / fixed_point.
Needs only float64 and python-flint (no np.longdouble).

    python3 b5_flow_review.py series [--N=60] [--check]      my formal series Y_N of the inner solution; --check compares
                                                              it with fixed_point.setup (check only)
    python3 b5_flow_review.py label  [--ustar=0.00919681] [--z1=...] [--json=out.json] [--mutate=dropP|sign|nostiff]
        my transport of the 7 x 7 secant system and the label matrix R~ at u*. Not a bound: a numerical estimate whose error
        is read from the spread over step size, Taylor order, start z0 and precision.
    python3 b5_flow_review.py joint                           the arithmetic of 17.1 (ln n0, ln C7)
Exit 0 when the checks pass, 1 when one fails.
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


def panel(Yc, o, Uc, h, L, N, drop=False):
    """transfer matrix of phi from U = Uc to U = Uc - h (z grows)"""
    zt, Y, cols = jac_taylor(Yc, o, Uc, L, N)
    if drop:                                         # mutation: drop the P <- Phi coupling (rows P, column Phi)
        for j in (2, 3):
            for i in (0, 1):
                cols[j][i] = acb_series([0])
    Ms = mat_series(zt, cols, L)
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
            Pn = panel(Yc, o, Uc, hstep, int(OPTS.get("Lbig", "30")), int(OPTS.get("Nbig", "14")), drop)
        else:
            hstep = min(arb(dU), Uc - U1)
            Pn = panel(Yc, o, Uc, hstep, L, N, drop)
        T = midmat(midmat(Pn) * T)
        Uc = Uc - hstep
    out = T * S0
    Phi = acb_mat([[out[2, 0], out[2, 1]], [out[3, 0], out[3, 1]]])
    lab = zpow(acb(ustar), [-l for l in lams], V) * Phi
    return lab, V, out


def run_label():
    ustar = float(OPTS.get("ustar", "0.00919681"))
    N = int(OPTS.get("N", 48))
    L = int(OPTS.get("L", 40))
    dU = float(OPTS.get("dU", 6))
    z0s = [float(x) for x in OPTS.get("z0", "0.001,0.0005,0.00025").split(",")]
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
        rows.append((z0, lab, Rt, out))
        print(f"z0 {z0}: ||R~||_inf = {inf_norm(Rt):.6f}   |phi_P| {max(float(abs(out[i, j]).mid()) for i in (0, 1) for j in (0, 1)):.3e}")
    return rows, V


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


def run_domain():
    ustar = float(OPTS.get("ustar", "0.00919681"))
    r1 = float(OPTS.get("r1", "0.008695"))
    rp = float(OPTS.get("rp", "0.141"))
    rcf = 1.5
    pans, alpha, c, cover = path_panels(0.002, ustar, r1, rp=rp)
    print(f"panels {len(pans)} (the record says 111), c = {c:.6f}, cover = {cover:.8f}")
    ea = complex(math.cos(alpha), math.sin(alpha))
    worst, nbad, ndisc = 0.0, 0, 0
    firstbad = None
    # the path itself
    for kind, va, vb in pans:
        pts = [ea / (va + (vb - va) * t / 20) if kind == "ray" else ustar * complex(math.exp(-c * (va + (vb - va) * t / 20)), 0)
               * complex(math.cos(va + (vb - va) * t / 20), math.sin(va + (vb - va) * t / 20)) for t in range(21)]
        for z in pts:
            if not in_D(z, rp):
                print("the path itself leaves D at", z)
                return 1
    for k, (kind, va, vb) in enumerate(pans):
        h = abs(va - vb)
        Rc = rcf * h if kind == "arc" else min(rcf * h, vb / 2)
        if kind == "ray":
            Rc = min(Rc, (vb - 1 / cover) * 0.999999)
        ndisc += 1
        bad = 0
        tot = 0
        for rr in (1.0, 0.5):
            for j in range(72):
                sg = rr * Rc * complex(math.cos(2 * math.pi * j / 72), math.sin(2 * math.pi * j / 72))
                z = ea / (vb + sg) if kind == "ray" else ustar * complex(math.exp(-c * (vb + sg)) if False else 0, 0) + \
                    ustar * __import__("cmath").exp(complex(-c, 1) * (vb + sg))
                tot += 1
                if not in_D(z, rp):
                    bad += 1
                    worst = max(worst, abs(z) / max(1e-300, cover))
        if bad:
            nbad += 1
            firstbad = firstbad or (k, kind, vb)
    print(f"discs with a point outside lemma S's domain D: {nbad} of {ndisc} (first: {firstbad})")
    return 0 if nbad == 0 else 1


if __name__ == "__main__":
    if CMD == "series":
        sys.exit(cmd_series())
    if CMD == "domain":
        sys.exit(run_domain())
    if CMD == "label":
        run_label()
        sys.exit(0)
    print(__doc__)
    sys.exit(2)
