#!/usr/bin/env python3
"""Independent second implementation of B_chain.md 17.6 (#366): Lemma L' (eps_flow) and Theorem F' (the flow sum) at u* = 0.00919681.

Shares with b5_flow.py and b5_labelflow.py: python-flint, the equations of B5_inner.md 1.2 and Lemma 2 (typed again here), the centre of
the zero's box (fixed_point.A_STAR, WF_STAR), lemma S's stored numbers (the eta ball, read from b5_bounds.inner_rep at rp = 0.141, and
its definition of D, A_certify.md 11.3) and B5(1)'s stored forcing constants (R_Phi, R_C, T_F, ell, vt_lip and the start data of
b5_bounds_k0.3_Z0.0020936_L79_Kf_rp0.141.json). Imports none of b5_flow, b5_labelflow, b5_label, b5_jump, b7_ift, b5_flow_review.
The Jacobian is by forward-mode automatic differentiation in ball arithmetic (second order for the tube).

    python3 b5_path_review.py domain      the path (ray, spiral, real segment, closed end) lies in lemma S's D   (exit 0)
    python3 b5_path_review.py series      my formal series Y_N against lemma S's stored polynomials             (exit 0)
    python3 b5_path_review.py planted     the transport engine on a system with a known answer                  (exit 0)
    python3 b5_path_review.py label ...   Lemma L': eps_flow
    python3 b5_path_review.py flow ...    Theorem F': x at the end of the path, their sum
    python3 b5_path_review.py chain       ln n0 and ln C7 from the numbers
Exit 0 when every check passes, 1 when one fails. Needs no 80-bit np.longdouble (no numpy). Nice 10.
"""
import json
import math
import os
import sys
import time

from flint import acb, acb_mat, acb_series, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
CMD = next((a for a in sys.argv[1:] if not a.startswith("--")), "")
PREC = int(OPTS.get("prec", "320"))                                        # transport
SERPREC = 640                                                             # formal series (each pass loses ~6 bits per order)

ODD = (1, -1)
EVEN = (0, 2, -2)
A_STAR, WF_STAR, W0 = "2.5421480475", "0.7769940136", "1.64389375"     # fixed_point.A_STAR, WF_STAR; krawczyk.normalization
RP = "0.141"                                                              # lemma S's radius parameter: R+ = rp^2
U_STAR = "0.00919681"
KAPPA = "0.3"                                                             # alpha = pi/2 + kappa
Z0 = "0.002"                                                              # start of the path (B5(1)'s fixed outer edge)
Z1 = "0.0005"                                                             # lemma L' starts the transport here
R1 = "0.008695"                                                           # the ray ends here (the record's r1)
CSP = "0.03"                                                              # spiral |z| = u* e^{-c theta}


def omega(wf):
    return 2 * arb.pi() / arb(W0) * wf


# ----------------------------------------------------------------------------------------------------------------------
# 1. Forward-mode jets: value + 7 tangents; nested for the second derivative
# ----------------------------------------------------------------------------------------------------------------------
class J:
    __slots__ = ("v", "d")

    def __init__(s, v, d):
        s.v, s.d = v, d

    def __add__(s, o):
        if isinstance(o, J):
            return J(s.v + o.v, [a + b for a, b in zip(s.d, o.d)])
        return J(s.v + o, s.d)

    __radd__ = __add__

    def __sub__(s, o):
        if isinstance(o, J):
            return J(s.v - o.v, [a - b for a, b in zip(s.d, o.d)])
        return J(s.v - o, s.d)

    def __rsub__(s, o):
        return J(o - s.v, [-a for a in s.d])

    def __neg__(s):
        return J(-s.v, [-a for a in s.d])

    def __mul__(s, o):
        if isinstance(o, J):
            return J(s.v * o.v, [s.v * b + a * o.v for a, b in zip(s.d, o.d)])
        return J(s.v * o, [a * o for a in s.d])

    __rmul__ = __mul__

    def inv(s):
        iv = 1 / s.v
        return J(iv, [-(a * iv) * iv for a in s.d])

    def __truediv__(s, o):
        if isinstance(o, J):
            return s * o.inv()
        return J(s.v / o, [a / o for a in s.d])

    def __rtruediv__(s, o):
        return s.inv() * o


def seed(vals, zero):
    """first-order jets of the 7 state values (tangents are unit vectors)"""
    one = zero + 1
    return [J(v, [one if i == j else zero for j in range(len(vals))]) for i, v in enumerate(vals)]
    # note: for i == j one is 1 in the ring of v


def seed2(vals, zero):
    """second-order jets: a jet whose values are jets"""
    n = len(vals)
    out = []
    for i, v in enumerate(vals):
        inner = J(v, [zero + (1 if i == j else 0) for j in range(n)])
        d = [J(zero + (1 if i == j else 0), [zero] * n) for j in range(n)]
        out.append(J(inner, d))
    return out


# ----------------------------------------------------------------------------------------------------------------------
# 2. The inner field of B5_inner.md Lemma 2 at eps = 0, in the state (P, Phi, C); harmonic algebra of the M = 1 model
# ----------------------------------------------------------------------------------------------------------------------
def op_c(C, X):
    """[C X]: C on {0, +-2} acting on the odd pair X = {1: x1, -1: x-1}"""
    return {1: C[0] * X[1] + C[2] * X[-1], -1: C[-2] * X[1] + C[0] * X[-1]}


def op_ee(A, B):
    """[A B]: even x even -> even set {0, +-2}"""
    return {0: A[0] * B[0] + A[2] * B[-2] + A[-2] * B[2], 2: A[0] * B[2] + A[2] * B[0], -2: A[0] * B[-2] + A[-2] * B[0]}


def e0hat(P):
    """E0 = [P P]/2 on the even set"""
    return {0: P[1] * P[-1], 2: P[1] * P[1] / 2, -2: P[-1] * P[-1] / 2}


def c_inverse(C, X):
    """the odd pair Q with [C Q] = X"""
    det = C[0] * C[0] - C[2] * C[-2]
    return {1: (C[0] * X[1] - C[2] * X[-1]) / det, -1: (C[0] * X[-1] - C[-2] * X[1]) / det}


class Model:
    """the harmonic constants s_m = i m w; D = 1 + s, D2 = 2 + s"""

    def __init__(self, w):
        self.w = w
        self.s = {m: acb(0, 1) * m * w for m in ODD}

    def two_z2_g0(self, z, P, Phi, C):
        """2 z^2 G0 of Lemma 2: (C^2 - I) Phi + z C (B0 P - D2 Q0) + 2 z^2 [C0' Q0] - z D Phi"""
        E0 = e0hat(P)
        CE = op_ee(C, E0)
        PhiDP = {m: Phi[m] + (1 + self.s[m]) * P[m] for m in ODD}
        Q0 = c_inverse(C, PhiDP)
        B0P = op_c(CE, P)
        inner = op_c(C, {m: B0P[m] - (2 + self.s[m]) * Q0[m] for m in ODD})
        CPhi = op_c(C, Phi)
        C2Phi = op_c(C, CPhi)
        C0p = {k: CE[k] / 2 for k in EVEN}
        CpQ = op_c(C0p, Q0)
        return {m: (C2Phi[m] - Phi[m]) + z * inner[m] + 2 * z * z * CpQ[m] - z * (1 + self.s[m]) * Phi[m] for m in ODD}

    def field(self, z, Y):
        """(P', Phi', C') for Y = [P+1, P-1, Phi+1, Phi-1, C0, C2, C-2], with the 1/z singularities written out"""
        P = {1: Y[0], -1: Y[1]}
        Phi = {1: Y[2], -1: Y[3]}
        C = {0: Y[4], 2: Y[5], -2: Y[6]}
        g = self.two_z2_g0(z, P, Phi, C)
        CE = op_ee(C, e0hat(P))
        zi = 1 / z
        return [Phi[1] * zi / 2, Phi[-1] * zi / 2,
                (Phi[1] + g[1]) * zi * zi / 2, (Phi[-1] + g[-1]) * zi * zi / 2,
                CE[0] / 2, CE[2] / 2, CE[-2] / 2]

    def jac(self, z, Y, zero):
        """(F, A) with A[i][j] = dF_i/dY_j: forward-mode jets of the field"""
        out = self.field(z, seed(Y, zero))
        return [o.v for o in out], [o.d for o in out]

    def hess(self, z, Y, zero):
        """H[i][j][k] = d2 F_i / dY_j dY_k"""
        out = self.field(z, seed2(Y, zero))
        return [[[out[i].d[j].d[k] for k in range(7)] for j in range(7)] for i in range(7)]


# ----------------------------------------------------------------------------------------------------------------------
# 3. The formal series Y_N of the inner solution (eps = 0): Phi = 2 z^2 Phi' - 2 z^2 G0, P' = Phi/(2z), C' = [C E0]/2
# ----------------------------------------------------------------------------------------------------------------------
def formal_series(A, wf, N):
    """P, Phi, C as acb_series of N terms for the parameters (A, wf) (acb or acb balls). P(0) = -+ i A, C(0) = 1, Phi(0) = 0."""
    ctx.cap = N
    ctx.prec = SERPREC
    mod = Model(omega(wf))
    z = acb_series([0, 1])
    Pm = {1: acb_series([-acb(0, 1) * A]), -1: acb_series([acb(0, 1) * A])}
    P = dict(Pm)
    Phi = {m: acb_series([0]) for m in ODD}
    C = {0: acb_series([1]), 2: acb_series([0]), -2: acb_series([0])}
    for it in range(N + 2):
        g = mod.two_z2_g0(z, P, Phi, C)
        Phi = {m: _cut(2 * z * z * Phi[m].derivative() - g[m], N) for m in ODD}
        P = {m: _cut(acb_series([Pm[m][0]]) + _int_over_z(Phi[m], N) / 2, N) for m in ODD}
        CE = op_ee(C, e0hat(P))
        C = {k: _cut(acb_series([1 if k == 0 else 0]) + (CE[k] / 2).integral(), N) for k in EVEN}
    out = dict(P=P, Phi=Phi, C=C, w=omega(wf), N=N)
    ctx.prec = PREC
    return out


def _cut(s, N):
    return acb_series([s[k] for k in range(N)])


def _int_over_z(s, N):
    """integral of s/z for s(0) = 0: sum s_k z^k / k"""
    return acb_series([acb(0)] + [s[k] / k for k in range(1, N)])


def series_residual(Ys, order):
    """the ODEs in their singularity-free form, 2 z P' = Phi, 2 z^2 Phi' = Phi + 2 z^2 G0, C' = [C E0]/2: the first `order`
    coefficients of every residual must contain 0; returns the largest |coefficient| among them"""
    ctx.cap = Ys["N"]
    mod = Model(Ys["w"])
    z = acb_series([0, 1])
    P, Phi, C = Ys["P"], Ys["Phi"], Ys["C"]
    g = mod.two_z2_g0(z, P, Phi, C)
    CE = op_ee(C, e0hat(P))
    res = []
    for m in ODD:
        res.append(2 * z * P[m].derivative() - Phi[m])
        res.append(2 * z * z * Phi[m].derivative() - Phi[m] - g[m])
    for k in EVEN:
        res.append(C[k].derivative() - CE[k] / 2)
    worst = 0.0
    for r in res:
        for k in range(order):
            worst = max(worst, float(abs(r[k]).upper()))
    return worst


def poly_at(cs, z):
    """sum cs[k] z^k (Horner), z an acb or an acb_series"""
    acc = cs[-1]
    for c in reversed(cs[:-1]):
        acc = acc * z + c
    return acc


def state_at(Ys, z):
    """Y_N(z) as a list of 7 (z an acb, acb ball or acb_series): P+1, P-1, Phi+1, Phi-1, C0, C2, C-2"""
    N = Ys["N"]
    comps = [Ys["P"][1], Ys["P"][-1], Ys["Phi"][1], Ys["Phi"][-1], Ys["C"][0], Ys["C"][2], Ys["C"][-2]]
    return [poly_at([c[k] for k in range(N)], z) for c in comps]


# ----------------------------------------------------------------------------------------------------------------------
# 4. Lemma S: the stored eta ball (A_certify.md 11.3), and the polynomials it was built around
# ----------------------------------------------------------------------------------------------------------------------
LS_JSON = os.path.join(HERE, "b5_path_review_lemmaS.json")


def lemma_s_make(path=LS_JSON):
    """rerun lemma S's numbers with b5_bounds.inner_rep (rp = 0.141, k = 12, box 2e-6, 1e-6; ~1 s) and write the eta ball"""
    import b5_bounds as BB
    ctx.prec = 320
    rep = BB.inner_rep(RP, 12, "2e-6", "1e-6")
    out = {"rp": RP, "N": rep["N"], "lip": float(rep["lip"].upper()), "ok": bool(rep["ok"]), "eta": {}}
    for (kind, m), (coef, ex) in rep["eta"].items():
        man, e = coef.upper().man_exp()
        out["eta"][f"{kind}{m:+d}"] = [str(man), int(e), int(ex)]
    json.dump(out, open(path, "w"), indent=1)
    ctx.prec = PREC
    return rep, out


def lemma_s_load(path=LS_JSON):
    d = json.load(open(path))
    eta = {}
    for key, (man, e, ex) in d["eta"].items():
        eta[key] = (arb(int(man)) * arb(2) ** int(e), int(ex))
    return d, eta


# ----------------------------------------------------------------------------------------------------------------------
# 5. The path in the U = 1/z plane, and the matrix K(s) = dU/ds * (frame-transformed -z^2 dF/dY)
# ----------------------------------------------------------------------------------------------------------------------
ONE = acb(1)


def up_abs(x):
    """upper bound of |x| as an arb"""
    return arb(abs(x).upper())


class Piece:
    """a stretch of the path, U(s) analytic in the real parameter s in [0, S]. 'ray': U = e^{-i a}(t0 - s) (z = e^{i a}/(t0 - s),
    |z| grows with s; a = 0 is the real axis). 'spiral': U = exp((c - i)(alpha - s))/ustar, i.e. z = ustar e^{-c theta} e^{i theta},
    theta = alpha - s."""

    def __init__(self, kind, S, **kw):
        self.kind, self.S, self.kw = kind, arb(S), kw
        if kind == "ray":
            self.ph = (acb(0, -1) * arb(kw["a"])).exp()
            self.t0 = arb(kw["t0"])
        else:
            self.ci = acb(arb(kw["c"]), -1)
            self.alpha, self.ustar = arb(kw["alpha"]), arb(kw["ustar"])

    def U_Up(self, sb, tau):
        """U(sb - tau) and dU/ds(sb - tau) for tau in any ring (acb, acb ball, acb_series)"""
        if self.kind == "ray":
            return self.ph * (self.t0 - sb + tau), -self.ph + 0 * tau
        Ub = (self.ci * (self.alpha - sb)).exp() / self.ustar
        U = Ub * (self.ci * tau).exp()
        return U, -self.ci * U

    def z_at(self, s):
        U, _ = self.U_Up(arb(s), acb(0))
        return 1 / U


def ring_of(x):
    return x


class Frame:
    """the coordinates of the matrix K: 'phi' (e^{1/(2z)} psi, the secant system of Lemma L') with the rotation of the Phi block
    by U^Lambda V^-1 and slow rows scaled by U^a; 'W' (the flow of W = Y_out - Y_in) with Phi rows divided by z"""

    def __init__(self, kind, G=None):
        self.kind = kind
        if kind == "lab":
            lam, V = eig2(G)
            self.lam, self.V = lam, V
            self.Vinv = inv2(V)
            lr = lam[0].real
            self.aP, self.aC = lr + 1, lr + 3
            self.shift = True
        else:
            self.shift = False

    def build(self, U, zero):
        """S, S^-1 as 7x7 lists (None = 0) and the diagonal D = (dS/dU) S^-1 as a list of 7 (ring elements)"""
        S = [[None] * 7 for _ in range(7)]
        Si = [[None] * 7 for _ in range(7)]
        if self.kind == "W":
            for i in (0, 1, 4, 5, 6):
                S[i][i] = zero + 1
                Si[i][i] = zero + 1
            S[2][2] = S[3][3] = U
            Si[2][2] = Si[3][3] = 1 / U
            return S, Si, [zero, zero, 1 / U, 1 / U, zero, zero, zero]
        up, uc = U ** self.aP, U ** self.aC
        S[0][0] = S[1][1] = up
        Si[0][0] = Si[1][1] = 1 / up
        for i in (4, 5, 6):
            S[i][i] = uc
            Si[i][i] = 1 / uc
        pw = [U ** self.lam[0], U ** self.lam[1]]
        pwi = [1 / pw[0], 1 / pw[1]]
        for i in range(2):
            for j in range(2):
                S[2 + i][2 + j] = pw[i] * self.Vinv[i][j]
                Si[2 + i][2 + j] = self.V[i][j] * pwi[j]
        iu = 1 / U
        return S, Si, [self.aP * iu, self.aP * iu, self.lam[0] * iu, self.lam[1] * iu, self.aC * iu, self.aC * iu, self.aC * iu]


def eig2(G):
    """eigenvalues and unit-length eigenvectors (columns) of a 2 x 2 acb matrix G = [[a, b], [c, d]]"""
    a, b, c, d = G[0][0], G[0][1], G[1][0], G[1][1]
    tr2 = (a + d) / 2
    disc = (((a - d) / 2) ** 2 + b * c).sqrt()
    lam = [tr2 + disc, tr2 - disc]
    cols = []
    for l in lam:
        v = [b, l - a]
        nrm = (abs(v[0]) ** 2 + abs(v[1]) ** 2).sqrt()
        cols.append([v[0] / nrm, v[1] / nrm])
    V = [[cols[0][0], cols[1][0]], [cols[0][1], cols[1][1]]]
    return lam, V


def inv2(V):
    det = V[0][0] * V[1][1] - V[0][1] * V[1][0]
    return [[V[1][1] / det, -V[0][1] / det], [-V[1][0] / det, V[0][0] / det]]


def generator(Ys):
    """G = lim z (A_PhiPhi - 1/(2 z^2)) = [C1 .] - 3/2 - s on the odd pair, C1 = z-coefficient of the series C"""
    mod = Model(Ys["w"])
    C1 = {k: Ys["C"][k][1] for k in EVEN}
    G = [[C1[0], C1[2]], [C1[-2], C1[0]]]
    for i, m in enumerate(ODD):
        G[i][i] = G[i][i] - acb(3) / 2 - mod.s[m]
    return G


def K_matrix(mod, Ys, piece, sb, tau, frame, zero):
    """K = dU/ds (S M S^-1 + D), M = shift - z^2 dF/dY, as a 7 x 7 list of ring elements"""
    U, Up = piece.U_Up(sb, tau)
    z = 1 / U
    Y = state_at(Ys, z)
    _, A = mod.jac(z, Y, zero)
    z2 = z * z
    M = [[-(z2 * A[i][j]) for j in range(7)] for i in range(7)]
    if frame.shift:
        for i in range(7):
            M[i][i] = M[i][i] + 0.5
    S, Si, D = frame.build(U, zero)
    SM = [[None] * 7 for _ in range(7)]
    for i in range(7):
        for k in range(7):
            if S[i][k] is None:
                continue
            for j in range(7):
                t = S[i][k] * M[k][j]
                SM[i][j] = t if SM[i][j] is None else SM[i][j] + t
    K = [[None] * 7 for _ in range(7)]
    for i in range(7):
        for j in range(7):
            acc = None
            for k in range(7):
                if SM[i][k] is None or Si[k][j] is None:
                    continue
                t = SM[i][k] * Si[k][j]
                acc = t if acc is None else acc + t
            if i == j:
                acc = D[i] if acc is None else acc + D[i]
            K[i][j] = Up * (acc if acc is not None else zero)
    return K


# ----------------------------------------------------------------------------------------------------------------------
# 6. The transport engine: dX/ds = K(s) X on panels, expanded about the right end s_b: R(tau) = X(s_b <- s_b - tau),
#    dR/dtau = R K(s_b - tau), R_0 = I. K is replaced by its Taylor polynomial of L terms (the nominal system, a polynomial
#    matrix, whose transfer matrix is enclosed with the exact majorant tail exp(nu) - partial sum); what K has beyond the
#    polynomial, the p-box and the tube are the perturbation E, bounded on the path only (section 7).
# ----------------------------------------------------------------------------------------------------------------------
def ident(n=7):
    return acb_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)])


def norm_inf_up(M):
    """upper bound of the max row sum of |entries|"""
    best = arb(0)
    for i in range(M.nrows()):
        row = arb(0)
        for j in range(M.ncols()):
            row += up_abs(M[i, j])
        if row > best:
            best = row
    return arb(best.upper())


def absmat_up(M):
    """entrywise upper bounds of |M| as a list of lists of arb"""
    return [[up_abs(M[i, j]) for j in range(M.ncols())] for i in range(M.nrows())]


def series_K(mod, Ys, piece, sb, frame, L, builder=None):
    ctx.cap = L
    tau = acb_series([0, 1])
    zero = acb_series([0])
    K = (builder or (lambda p, s, t, z: K_matrix(mod, Ys, p, s, t, frame, z)))(piece, sb, tau, zero)
    return [acb_mat(7, 7, [K[i][j][m] for i in range(7) for j in range(7)]) for m in range(L)]


def disc_sup(mod, Ys, piece, sb, frame, rho, builder=None):
    """entrywise upper bounds of |K(s_b - tau)| for the complex square |Re tau|, |Im tau| <= rho (holomorphic continuation of the
    nominal field: the formal series Y_N has no tube, so no domain question)"""
    tau = acb(arb(0, rho), arb(0, rho))
    zero = acb(0)
    K = (builder or (lambda p, s, t, z: K_matrix(mod, Ys, p, s, t, frame, z)))(piece, sb, tau, zero)
    out = [[up_abs(K[i][j]) for j in range(7)] for i in range(7)]
    for r in out:
        for v in r:
            if not (v.is_finite()):
                raise ArithmeticError("disc evaluation not finite: a singularity inside the disc")
    return out


def nominal_transfer(Kmid, h, LR=80):
    """T = X(s_b <- s_b - h) of the polynomial system K(s_b - tau) = sum Kmid[j] tau^j, with the Taylor coefficients R_m,
    the tail (in the infinity norm, so on every entry), nu = int ||K||, and the sup of ||R(tau)|| over [0, h]"""
    L = len(Kmid)
    n = [norm_inf_up(M) for M in Kmid]
    R = [ident()]
    r = [arb(1)]
    for m in range(LR - 1):
        acc = None
        racc = arb(0)
        for j in range(min(m, L - 1) + 1):
            t = R[m - j] * Kmid[j]
            acc = t if acc is None else acc + t
            racc += r[m - j] * n[j]
        R.append(acc * (acb(1) / (m + 1)))
        r.append(arb(racc.upper()) / (m + 1))
    nu = arb(0)
    for j in range(L):
        nu += n[j] * arb(h) ** (j + 1) / (j + 1)
    part = arb(0)
    hp = arb(1)
    for m in range(LR):
        part += r[m] * hp
        hp *= arb(h)
    tail = nu.exp() - part
    tail = arb(abs(tail).upper()) if tail.contains(0) or tail > 0 else arb(0)
    if tail.upper() > 1e-25:
        raise ArithmeticError(f"transfer tail {float(tail.upper()):.2e} too large: panel too long (nu = {float(nu.mid()):.2f})")
    T = acb_mat(7, 7)
    hp = arb(1)
    for m in range(LR):
        T = T + R[m] * hp
        hp = hp * arb(h)
    bal = acb(arb(0, tail.upper()), arb(0, tail.upper()))
    T = acb_mat(7, 7, [T[i, j] + bal for i in range(7) for j in range(7)])
    # sup of the norm of R(tau) on [0, h], and of the entrywise |R(tau)|: sum of coefficient norms and moduli
    g = arb(0)
    hp = arb(1)
    AR = [[arb(0)] * 7 for _ in range(7)]
    AI = [[arb(0)] * 7 for _ in range(7)]       # int_0^h |R(tau)| dtau, entrywise upper bound
    for m in range(LR):
        g += norm_inf_up(R[m]) * hp
        am = absmat_up(R[m])
        for i in range(7):
            for j in range(7):
                AR[i][j] += am[i][j] * hp
                AI[i][j] += am[i][j] * hp * arb(h) / (m + 1)
        hp = hp * arb(h)
    g = arb((g + tail).upper())
    AR = [[arb((v + tail).upper()) for v in row] for row in AR]
    AI = [[arb((v + tail * arb(h)).upper()) for v in row] for row in AI]
    return dict(T=T, R=R, tail=tail, nu=nu, g=g, AR=AR, AI=AI)


def panel_chain(pieces, hmax, frame, mod, Ys_mid, Ys_ball, tube_fn=None, builder=None, builder_disc=None, Lser=60,
                rho_fac=4, nu_max=8.0, verbose=False):
    """transfer matrices of dX/ds = K X along the pieces, panel by panel (forward order). For each panel: the nominal T (ball), g,
    the entrywise int|R|, and the perturbation E (entrywise upper bounds on the path: Taylor remainder + p-box + tube)."""
    panels = []
    for pi, piece in enumerate(pieces):
        s = arb(0)
        hm = arb(hmax[pi])
        while True:
            rem = piece.S - s
            if rem <= 0 or (rem.upper() < 1e-80):
                break
            h = hm
            while True:
                last = bool(rem <= h)
                hh = rem if last else h
                sb = piece.S if last else s + hh
                # sb must be exact: for the last panel it is S itself
                rho = hh * rho_fac
                try:
                    Kb = series_K(mod, Ys_ball, piece, sb, frame, Lser, builder)
                    Kmid = [acb_mat(7, 7, [Kb[m][i, j].mid() for i in range(7) for j in range(7)]) for m in range(Lser)]
                    nt = nominal_transfer(Kmid, hh)
                    if float(nt["nu"].upper()) > nu_max:
                        raise ArithmeticError("nu")
                    M = disc_sup(mod, Ys_ball, piece, sb, frame, rho, builder_disc or builder)
                except ArithmeticError:
                    h = h / 2
                    if h < 1e-9:
                        raise
                    continue
                break
            # perturbation: remainder of the Taylor polynomial + the p-box (radii of the series coefficients)
            q = hh / rho
            qL = q ** Lser / (1 - q)
            Eb = [[arb(0)] * 7 for _ in range(7)]
            hp = arb(1)
            for m in range(Lser):
                for i in range(7):
                    for j in range(7):
                        Eb[i][j] += (arb(Kb[m][i, j].real.rad()) + arb(Kb[m][i, j].imag.rad())) * hp
                hp = hp * hh
            for i in range(7):
                for j in range(7):
                    Eb[i][j] = arb((Eb[i][j] + M[i][j] * qL).upper())
            Etube = tube_fn(piece, sb, hh, frame) if tube_fn else None
            if Etube is not None:
                for i in range(7):
                    for j in range(7):
                        Eb[i][j] = arb((Eb[i][j] + Etube[i][j]).upper())
            nt.update(dict(piece=pi, sa=sb - hh, sb=sb, h=hh, E=Eb, Mdisc=M))
            panels.append(nt)
            if verbose and len(panels) % 20 == 0:
                print(f"  panel {len(panels)} piece {pi} s = {float(sb.mid()):.5f} h = {float(hh.mid()):.4f} nu = {float(nt['nu'].mid()):.2f}"
                      f" g = {float(nt['g'].mid()):.3g}", flush=True)
            s = sb
            if last:
                break
    return panels


def chain_products(panels):
    """S_k = X(end <- s_k) (ball matrices), S_K = I; and X(s_k <- start)"""
    K = len(panels)
    Sk = [None] * (K + 1)
    Sk[K] = ident()
    for k in range(K - 1, -1, -1):
        Sk[k] = Sk[k + 1] * panels[k]["T"]
    return Sk


def norm_E(E):
    best = arb(0)
    for row in E:
        t = arb(0)
        for v in row:
            t += v
        if t > best:
            best = t
    return arb(best.upper())


def pair_norm_max(panels):
    """Kmax = sup over s' <= s of ||X(s <- s')||: max over node pairs of ||T_{i-1}...T_j|| times the intra-panel sups g_i g_j"""
    K = len(panels)
    best = arb(1)
    for j in range(K):
        prod = ident()
        for i in range(j, K):
            # X(s_{i+1} <- s_j) = T_i ... T_j ; the sup over s in panel i and s' in panel j adds the factors g
            prod = panels[i]["T"] * prod
            nrm = norm_inf_up(prod)
            cand = nrm * panels[i]["g"] * panels[j]["g"]
            if cand > best:
                best = arb(cand.upper())
    return best


def perturbation(panels, fmax_norm=None):
    """Variation of constants: X_true - X_nom = int X_nom(end <- t) E(t) X_true(t <- a) dt. With f = sup ||X_nom(t <- a)||,
    Kmax = sup ||X_nom(t <- t')||, m = int ||E||: ||X_true(t <- a)|| <= f exp(Kmax m) and the difference is at most
    Kmax m f exp(Kmax m) (only |E| on the path, no derivative of E)."""
    Kmax = pair_norm_max(panels)
    m = arb(0)
    for p in panels:
        m += norm_E(p["E"]) * p["h"]
    f = Kmax            # sup over t of ||X_nom(t <- a)|| <= Kmax
    x = Kmax * m
    bound = x * f * x.exp()
    return dict(Kmax=Kmax, m=m, bound=arb(bound.upper()))


# ----------------------------------------------------------------------------------------------------------------------
# 7. The tube: |eta| <= eta_coef |z|^k (lemma S) turned into the state (P, Phi, C), and its effect on K on the path only
# ----------------------------------------------------------------------------------------------------------------------
def tube_radii(mod, Ys, eta, zball, extra=0):
    """radii of the 7 state components at the z-ball: |eta_P|, |eta_Phi|, |eta_C| (+ extra on all, the state ball of W).
    eta_Q = eta_v + D eta_P and Phi = [C Q] - D P give |eta_Phi| <= |eta_C| |Q| + |C| |eta_Q| + |eta_C||eta_Q| + |D| |eta_P|."""
    r = up_abs(zball)
    rp = eta["p+1"][0] * r ** eta["p+1"][1]
    rv = eta["v+1"][0] * r ** eta["v+1"][1]
    rc = max((eta[k][0] * r ** eta[k][1] for k in ("c+0", "c+2", "c-2")), key=lambda x: float(x.upper()))
    Dm = max(up_abs(1 + mod.s[m]) for m in ODD)
    rq = rv + Dm * rp
    Y = state_at(Ys, zball)
    P = {1: Y[0], -1: Y[1]}
    Phi = {1: Y[2], -1: Y[3]}
    C = {0: Y[4], 2: Y[5], -2: Y[6]}
    Q = c_inverse(C, {m: Phi[m] + (1 + mod.s[m]) * P[m] for m in ODD})
    qmax = max(up_abs(Q[m]) for m in ODD)
    cs = up_abs(C[0]) + up_abs(C[2])
    rphi = (2 * rc) * qmax + cs * rq + 2 * rc * rq + Dm * rp
    rad = [rp, rp, rphi, rphi, rc, rc, rc]
    return [arb((x + extra).upper()) for x in rad]


def make_tube_fn(mod, Ys_ball, eta, extra=0, scale=1):
    """E_tube(piece, s_b, h, frame): entrywise upper bounds of |dK| over tau in [0, h] caused by Y = Y_N + tube in the state; dK
    = dU/ds S (-z^2 dA) S^-1 with |dA_ij| <= sum_k sup|d2F_i/dY_j dY_k| r_k over the ball (Y_N(z) + the tube)."""
    def fn(piece, sb, hh, frame):
        tau = acb(arb(hh / 2, hh / 2), 0)
        U, Up = piece.U_Up(sb, tau)
        z = 1 / U
        rad = tube_radii(mod, Ys_ball, eta, z, extra)
        rad = [r * scale for r in rad]
        Y = state_at(Ys_ball, z)
        Yb = [Y[i] + acb(arb(0, rad[i].upper()), arb(0, rad[i].upper())) for i in range(7)]
        H = mod.hess(z, Yb, acb(0))
        dA = [[sum((up_abs(H[i][j][k]) * rad[k] for k in range(7)), arb(0)) for j in range(7)] for i in range(7)]
        S, Si, _ = frame.build(U, acb(0))
        zz = up_abs(z) ** 2
        upn = up_abs(Up)
        out = [[arb(0)] * 7 for _ in range(7)]
        for i in range(7):
            for a in range(7):
                if S[i][a] is None:
                    continue
                sa = up_abs(S[i][a])
                for b in range(7):
                    for j in range(7):
                        if Si[b][j] is None:
                            continue
                        out[i][j] += sa * zz * dA[a][b] * up_abs(Si[b][j])
        return [[arb((v * upn).upper()) for v in row] for row in out]
    return fn
