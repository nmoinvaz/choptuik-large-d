#!/usr/bin/env python3
"""A second implementation of item (M)'s Groenwall bound along rays (#366), written from proof/B5_inner.md 1 to 5,
proof/B1_ustar.md 2 and proof/B1_ustar_M.md 1 to 3 alone. Derivation: proof/B1_ustar_M_second.md.

Shared with the first implementation, and only these: lemma S's inner series Y_N and its eta bounds
(b5_bounds.inner_rep, which reruns lemma S; `--rep=FILE` caches it), the chain constants and B5(1)'s arc amplitudes x_B
(stored records b1_ustar_X_b5_path.json, b1_ustar_X_j1_h2.json). Not used: b5_bounds.cell_jac, cell_eps_part,
b5_formulas (jac_blocks, g_scaled, res_phi). The field, its Jacobian over a state ball (forward-mode automatic
differentiation in acb ball arithmetic, 11 tangents: P, Phi, C, vartheta harmonics and epsilon), the forcing, the weights
and the Groenwall sums are written here.

What is bounded. W = Y+ - Y_in solves, along a ray z = rho e^{i theta} from the arc |z| = s0,
    dW/drho = e^{i theta} [ F_eps(Y_in + W) - F_eps(Y_in) ] + e^{i theta} [ F_eps(Y_in) - F_0(Y_in) ],
F_eps the exact M = 1 outer field in the state (P, Phi, C, vartheta) of B5_inner.md 1.3 (Lemma 1), F_0 = F_eps at
eps = 0, vartheta = 0 (the inner system, solved by Y_in). The first bracket is J(rho) W by the mean value theorem, J the
Jacobian of F_eps over the state ball Y_in(z) + half the polydisc (P 0.2, Phi 2|z|, C 0.01, vartheta 0.2) and eps in
[0, e^{-L0}]; the second is the forcing, eps times the eps-derivative of F over [0, e^{-L0}], except in the vartheta row
where it is Xi(Y_in) itself. The vartheta row's diagonal -(n+1)/(2 z) is kept exactly for every n >= e^{L0}.
Weighted maximum norm N = max_j |W_j|/w_j(rho), w_j = s_j rho^{a_j} exp(sigma_j S(rho)), S' = cos(theta)/(2 rho^2): each
row's log norm mu_j is bounded by its diagonal real part plus the weighted moduli of the other entries.

    python3 b1_ustar_M_second.py [--chains=A,B,C,D] [--rep=FILE] [--json=out.json] [--nth=N] [--mutate=NAME]
Exit 0 when every chain closes at n = e^{L0}, 1 when one does not. Controls (each must exit 1):
    --mutate=stiff   the sign of the stiff term (the Phi diagonal 1/(2 z^2)) flipped
    --mutate=ball    the polydisc radii x 100 (the field leaves |C - 1| < 1/2)
    --mutate=jac     one Jacobian block (dPhi_1/dP_1) divided by 100: the comparison with a numerical derivative fails
    --mutate=ustar   u* beyond lemma S's domain (1.02 r_p^2/sqrt 2)
Needs python-flint 0.9.0 and mpmath. Run under nice -n 10. No 80-bit longdouble.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
from flint import acb, arb, ctx  # noqa: E402

PREC = 192
ctx.prec = PREC
ODD, EVEN = (-1, 1), (-2, 0, 2)
NT = 11          # tangents: P(-1,1), Phi(-1,1), C(-2,0,2), vt(-2,0,2), eps
IDX = {}
for _k, _h in enumerate(ODD):
    IDX[("P", _h)] = _k
    IDX[("F", _h)] = 2 + _k
for _k, _h in enumerate(EVEN):
    IDX[("C", _h)] = 4 + _k
    IDX[("v", _h)] = 7 + _k
IDX["eps"] = 10
COMPS = [("P", -1), ("P", 1), ("F", -1), ("F", 1), ("C", -2), ("C", 0), ("C", 2), ("v", -2), ("v", 0), ("v", 2)]
RAD = {"P": arb("0.2"), "F": arb("2"), "C": arb("0.01"), "v": arb("0.2")}   # polydisc radii; Phi's is 2|z|
if MUT == "ball":
    RAD = {k: 100 * v for k, v in RAD.items()}
KAPPA = arb("0.3")
ZB5 = arb("0.0089")
K_STIFF = -1 if MUT == "stiff" else 1


def up(x):
    return arb(abs(x).upper()) if not isinstance(x, arb) else arb(abs(x).upper())


# ----------------------------------------------------------------------------------------------------------------------
# forward-mode automatic differentiation over acb balls
# ----------------------------------------------------------------------------------------------------------------------
class Du:
    __slots__ = ("v", "d")

    def __init__(s, v, d=None):
        s.v, s.d = v, d

    def __add__(a, b):
        if not isinstance(b, Du):
            return Du(a.v + b, a.d)
        if a.d is None:
            return Du(a.v + b.v, b.d)
        if b.d is None:
            return Du(a.v + b.v, a.d)
        return Du(a.v + b.v, [x + y for x, y in zip(a.d, b.d)])
    __radd__ = __add__

    def __neg__(a):
        return Du(-a.v, None if a.d is None else [-x for x in a.d])

    def __sub__(a, b):
        return a + (-b)

    def __rsub__(a, b):
        return (-a) + b

    def __mul__(a, b):
        if not isinstance(b, Du):
            return Du(a.v * b, None if a.d is None else [x * b for x in a.d])
        if a.d is None and b.d is None:
            return Du(a.v * b.v, None)
        if a.d is None:
            return Du(a.v * b.v, [a.v * y for y in b.d])
        if b.d is None:
            return Du(a.v * b.v, [x * b.v for x in a.d])
        return Du(a.v * b.v, [x * b.v + a.v * y for x, y in zip(a.d, b.d)])
    __rmul__ = __mul__

    def __truediv__(a, b):
        if not isinstance(b, Du):
            return Du(a.v / b, None if a.d is None else [x / b for x in a.d])
        inv = 1 / b.v
        v = a.v * inv
        if b.d is None:
            return Du(v, None if a.d is None else [x * inv for x in a.d])
        if a.d is None:
            return Du(v, [-v * y * inv for y in b.d])
        return Du(v, [(x - v * y) * inv for x, y in zip(a.d, b.d)])

    def __rtruediv__(a, b):
        return Du(acb(b) if not isinstance(b, acb) else b) / a


def zero():
    return Du(acb(0))


def dsum(xs):
    out = None
    for x in xs:
        out = x if out is None else out + x
    return out


def prod(X, Y, keep):
    """[X Y] projected onto the harmonics `keep`"""
    out = {}
    for k in keep:
        terms = [X[a] * Y[k - a] for a in X if (k - a) in Y]
        out[k] = dsum(terms) if terms else zero()
    return out


def opm(Cv, rows, cols):
    """matrix of X -> [Cv X]: entry (m, m') = Cv[m - m']"""
    return [[Cv[m - mp] for mp in cols] for m in rows]


def mv(A, x):
    return [dsum(A[i][j] * x[j] for j in range(len(x))) for i in range(len(A))]


def mm(A, B):
    return [[dsum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mscale(A, s):
    return [[A[i][j] * s for j in range(len(A[0]))] for i in range(len(A))]


def inv2(A):
    a, b, c, d = A[0][0], A[0][1], A[1][0], A[1][1]
    det = a * d - b * c
    return [[d / det, -b / det], [-c / det, a / det]]


def field(z, P, F, C, vt, eps, w, parts=False):
    """F_eps of B5_inner.md 1.3 at the state (P, Phi, C, vartheta) (dicts over harmonics of Du or acb), z, eps (Du or acb).
    Returns (P', Phi', C', Xi), Xi the vartheta rate without its diagonal -(1+eps) vt/(2 eps z)."""
    I = acb(0, 1)
    s = {m: I * m * w for m in ODD}
    one = acb(1)
    Pl, Fl = [P[m] for m in ODD], [F[m] for m in ODD]
    PP = prod(P, P, EVEN)
    E0 = {k: PP[k] / 2 for k in EVEN}
    Th = {k: vt[k] + E0[k] for k in EVEN}
    CT = prod(C, Th, EVEN)
    Cz = {k: CT[k] * (1 - eps) / 2 for k in EVEN}
    ep = eps * (1 - eps)
    Cm = opm(C, ODD, ODD)
    Bm = opm(CT, ODD, ODD)
    Dd = [[(1 + s[m]) if m == mp else acb(0) for mp in ODD] for m in ODD]
    D2 = [[(2 + s[m]) if m == mp else acb(0) for mp in ODD] for m in ODD]
    Id = [[one if i == j else acb(0) for j in range(2)] for i in range(2)]
    C2 = mm(Cm, Cm)
    M = madd(Id, mscale(C2, -eps / z))
    IeD = madd(Id, mscale(Dd, -eps))
    Em = madd(mm(Cm, IeD), mscale(Bm, ep * z))
    BP = mv(Bm, Pl)
    CBP = mv(Cm, BP)
    rhs = [a + b - c for a, b, c in zip(mv(M, Fl), mv(Dd, Pl), [x * ep for x in CBP])]
    Ql = mv(inv2(Em), rhs)
    Q = {m: Ql[i] for i, m in enumerate(ODD)}
    QQ = prod(Q, Q, EVEN)
    Ee = {k: (PP[k] + eps * z * QQ[k]) / 2 for k in EVEN}
    TE = prod(Th, Ee, EVEN)
    TT = prod(Th, Th, EVEN)
    h = {k: Ee[k] - (1 + eps) * Th[k] + eps * z * (TE[k] - (1 - eps) * TT[k]) for k in EVEN}
    A2 = [-z * a + (1 - eps) * z * b for a, b in zip(mv(D2, Ql), BP)]
    CF = mv(Cm, Fl)
    S = [a + b for a, b in zip(CF, A2)]                     # C Phi + A2
    Czm = opm(Cz, ODD, ODD)
    Ch = prod(C, h, EVEN)
    Chm = opm(Ch, ODD, ODD)
    CzT = prod(Cz, Th, EVEN)
    CzTm = opm(CzT, ODD, ODD)
    # eps' B_z X = eps' [[Cz Th] X] + (1-eps)/(2z) [[C h] X]
    def epBz(X):
        return [a * ep + b * ((1 - eps) / (2 * z)) for a, b in zip(mv(CzTm, X), mv(Chm, X))]
    ez = mv(Em, S)
    EzQ = [a + b + c for a, b, c in zip(mv(Czm, mv(IeD, Ql)), [x * ep for x in mv(Bm, Ql)],
                                         [z * q for q in epBz(Ql)])]
    MzF = [a * (eps / (z * z)) - b * (eps / z) for a, b in zip(mv(C2, Fl), [x + y for x, y in zip(mv(Czm, mv(Cm, Fl)), mv(Cm, mv(Czm, Fl)))])]
    DF = mv(Dd, Fl)
    CBF = mv(Cm, mv(Bm, Fl))
    t5a = [x * ep for x in mv(Czm, BP)]
    t5b = mv(Cm, epBz(Pl))
    t5 = [a + b for a, b in zip(t5a, t5b)]
    if MUT == "fieldterm":                                   # control of the primitive check: drop the eps' C B_z P term
        t5 = [x * 0 for x in t5]
    R = [ez[i] / (2 * z * z) - MzF[i] + EzQ[i] - (DF[i] - CBF[i] * ep) / (2 * z) + t5[i] for i in range(2)]
    Fz = mv(inv2(M), R)
    Pz = {m: F[m] / (2 * z) for m in ODD}
    Fzd = {m: Fz[i] for i, m in enumerate(ODD)}
    PF = prod(P, F, EVEN)
    Xi = {k: (-E0[k] + z * QQ[k] / 2 - PF[k]) / (2 * z) - (prod(E0, vt, EVEN)[k] + prod(vt, vt, EVEN)[k]) / 2
          + eps / 2 * (TT[k] + z / 2 * prod(Th, QQ, EVEN)[k]) for k in EVEN}
    return Pz, Fzd, Cz, Xi


# ----------------------------------------------------------------------------------------------------------------------
# the inner solution (lemma S's series and eta bounds; b5_bounds.inner_rep or the cache of it)
# ----------------------------------------------------------------------------------------------------------------------
def _acb_from(c, ctxprec=320):
    old = ctx.prec
    ctx.prec = ctxprec
    re = arb(arb(c[0]).mid(), arb(c[1]).upper())
    im = arb(arb(c[2]).mid(), arb(c[3]).upper())
    ctx.prec = old
    return acb(re, im)


def load_rep(path=None, rp="0.139"):
    """lemma S's series Y_N = (P_mu, Q_mu, C_nu as acb polynomials in z) over the parameter box, the weight omega, and the
    eta bounds |eta_j(z)| <= coef_j |z|^{k_j}; from the cache `path` if it exists, else by b5_bounds.inner_rep (a rerun)"""
    from flint import acb_poly
    if path and os.path.exists(path):
        d = json.load(open(path))
        old = ctx.prec
        ctx.prec = 320
        polys = {nm: {int(m): acb_poly([_acb_from(c) for c in cs]) for m, cs in d[nm].items()} for nm in "PQC"}
        w = _acb_from(d["w"])
        eta = {(k.split(",")[0], int(k.split(",")[1])): (arb(v[0]), int(v[1])) for k, v in d["eta"].items()}
        ok, lip = d["ok"], d["lip"]
        ctx.prec = old
        return dict(P=polys["P"], Q=polys["Q"], C=polys["C"], w=w, eta=eta, ok=ok, lip=lip, N=d["N"])
    sys.argv, keep = [sys.argv[0]], sys.argv
    import b5_bounds as BB
    sys.argv = keep
    ctx.prec = 320
    rep = BB.inner_rep(rp, 12, "2e-6", "1e-6")
    ctx.prec = PREC
    out = dict(P=rep["P"], Q=rep["Q"], C=rep["C"], w=rep["w"], eta=rep["eta"], ok=rep["ok"], lip=float(rep["lip"].mid()),
               N=rep["N"])
    if path:
        def accs(c):
            return [[a.real.mid().str(90, radius=False), a.real.rad().str(10), a.imag.mid().str(90, radius=False),
                     a.imag.rad().str(10)] for a in c.coeffs()]
        wd = out["w"]
        json.dump(dict(ok=out["ok"], N=out["N"], lip=out["lip"], P={str(m): accs(v) for m, v in rep["P"].items()},
                       Q={str(m): accs(v) for m, v in rep["Q"].items()}, C={str(m): accs(v) for m, v in rep["C"].items()},
                       w=[wd.real.mid().str(90, radius=False), wd.real.rad().str(10), wd.imag.mid().str(90, radius=False),
                          wd.imag.rad().str(10)],
                       eta={"%s,%d" % (k[0], k[1]): [v[0].str(20), v[1]] for k, v in rep["eta"].items()}), open(path, "w"))
    return out


def ball(r):
    r = arb(r).upper()
    return acb(arb(0, r), arb(0, r))


def conv_ball(X, Y, keep):
    out = {}
    for k in keep:
        out[k] = sum((X[a] * Y[k - a] for a in X if (k - a) in Y), acb(0))
    return out


def inner_state(rep, z, rmax):
    """Y_in(z) = Y_N(z) + eta as acb balls: (P, Phi, C, vt = 0) dicts, for z a ball with |z| <= rmax; Q too.
    Phi = C Q - D P (B5_inner.md 1.4; = V + [(C-1)Q] with V = Q - D P, lemma S's v)"""
    w = rep["w"]
    I = acb(0, 1)
    eta = rep["eta"]
    D = {m: 1 + I * m * w for m in ODD}
    Dmax = max((up(D[m]) for m in ODD), key=float)
    ep = {m: eta[("p", m)][0] * rmax ** eta[("p", m)][1] for m in ODD}
    ev = {m: eta[("v", m)][0] * rmax ** eta[("v", m)][1] for m in ODD}
    ec = {k: eta[("c", k)][0] * rmax ** eta[("c", k)][1] for k in EVEN}
    PN = {m: rep["P"][m](z) for m in ODD}
    QN = {m: rep["Q"][m](z) for m in ODD}
    CN = {k: rep["C"][k](z) for k in EVEN}
    eq = {m: ev[m] + Dmax * ep[m] for m in ODD}
    P = {m: PN[m] + ball(ep[m]) for m in ODD}
    Q = {m: QN[m] + ball(eq[m]) for m in ODD}
    C = {k: CN[k] + ball(ec[k]) for k in EVEN}
    # Phi = [C Q] - D P on the exact series, then the effect of eta
    CQ = conv_ball(CN, QN, ODD)
    PhiN = {m: CQ[m] - D[m] * PN[m] for m in ODD}
    qm = max((up(QN[m]) + eq[m] for m in ODD), key=float)
    cm = sum((up(CN[k]) for k in EVEN), arb(0))
    cs = sum((ec[k] for k in EVEN), arb(0))
    dphi = cs * qm + (cm + cs) * max(eq.values(), key=float) * 3 + Dmax * max(ep.values(), key=float)
    Phi = {m: PhiN[m] + ball(dphi) for m in ODD}
    return P, Phi, C, Q


# ----------------------------------------------------------------------------------------------------------------------
# check of the field against the primitive M-model of B5_inner.md 1.1 (x, p, m, b, c), at random states, any n
# ----------------------------------------------------------------------------------------------------------------------
def primitive_check(n=1000, seed=1, h="1e-25", dps=60, drop=None):
    """max |F_eps(Y) - dY/dz| over the components, relative to the entry's size: dY/dz by the chain rule through the
    primitive equations of 1.1 (the p and m equations solved for x p_x and x m_x, a 2 x 2 solve), differentiated
    numerically with the step h along the flow. `drop` removes a term of the field (mutation of the field, not of data)."""
    import random
    import mpmath as mp
    mp.mp.dps = dps
    rnd = random.Random(seed)
    r = lambda a: mp.mpf(rnd.uniform(-a, a))
    x = mp.mpf("3.1") * mp.expjpi(mp.mpf("0.12"))                 # complex x; z = x^2/n
    om = mp.mpf("2.9698")
    I = mp.mpc(0, 1)
    nn = mp.mpf(n)

    def cv(X, Y, keep):
        return {k: sum((X[a] * Y[k - a] for a in X if (k - a) in Y), mp.mpc(0)) for k in keep}

    def mat(Cv, keepr):
        return [[Cv[m - mp_] for mp_ in keepr] for m in keepr]

    def solve2(A, b):
        det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
        return [(A[1][1] * b[0] - A[0][1] * b[1]) / det, (-A[1][0] * b[0] + A[0][0] * b[1]) / det]

    def rates(x, c, b, p, m):
        """x c_x, x b_x, u_p = x p_x, u_m = x m_x"""
        bm1 = {k: b[k] - (1 if k == 0 else 0) for k in EVEN}
        cb = cv(c, bm1, EVEN)
        xc = {k: (nn - 1) * cb[k] for k in EVEN}
        pp = cv(p, p, EVEN); mm_ = cv(m, m, EVEN)
        pm2 = {k: pp[k] + mm_[k] for k in EVEN}
        bpm = cv(b, pm2, EVEN)
        bb = cv(b, bm1, EVEN)
        xb = {k: bpm[k] - (nn - 1) * bb[k] for k in EVEN}
        cbp = cv(cb, p, ODD); cbm = cv(cb, m, ODD)
        cp = cv(c, p, ODD); cm_ = cv(c, m, ODD)
        pmv = {k: p[k] + m[k] for k in ODD}
        cpm = cv(c, pmv, ODD)
        rp_ = [-om * x * I * mu * p[mu] + (nn - 1) * cbp[mu] - cp[mu] + nn / 2 * cpm[mu] for mu in ODD]
        rm_ = [-om * x * I * mu * m[mu] - (nn - 1) * cbm[mu] + cm_[mu] - nn / 2 * cpm[mu] for mu in ODD]
        Cm = mat(c, ODD)
        Ap = [[(x if i == j else 0) - Cm[i][j] for j in range(2)] for i in range(2)]
        Am = [[(x if i == j else 0) + Cm[i][j] for j in range(2)] for i in range(2)]
        up_ = solve2(Ap, rp_)
        um_ = solve2(Am, rm_)
        return xc, xb, {mu: up_[i] for i, mu in enumerate(ODD)}, {mu: um_[i] for i, mu in enumerate(ODD)}

    def Yof(x, c, b, p, m):
        """(P, Phi, C, vt) of the primitive state at x"""
        xc, xb, up_, um_ = rates(x, c, b, p, m)
        P = {mu: mp.sqrt(nn) * (p[mu] - m[mu]) / x for mu in ODD}
        Phi = {mu: mp.sqrt(nn) / x * (up_[mu] - um_[mu] - (p[mu] - m[mu])) for mu in ODD}
        z = x * x / nn
        Th = {k: (b[k] - (1 if k == 0 else 0)) * nn / z for k in EVEN}
        PP = cv(P, P, EVEN)
        vt = {k: Th[k] - PP[k] / 2 for k in EVEN}
        return P, Phi, dict(c), vt

    # a state: C near 1, b - 1 ~ z Theta/n with Theta ~ O(1) (so that vt is O(1)), p, m of the size sqrt(z) P
    z0 = x * x / nn
    c = {-2: mp.mpc(r(.02), r(.02)), 0: 1 + mp.mpc(r(.02), r(.02)), 2: mp.mpc(r(.02), r(.02))}
    b = {-2: mp.mpc(r(.3), r(.3)) * z0 / nn, 0: 1 + mp.mpc(r(.3), r(.3)) * z0 / nn, 2: mp.mpc(r(.3), r(.3)) * z0 / nn}
    xi = x / mp.sqrt(nn)
    Pw = {mu: mp.mpc(r(2), r(2)) for mu in ODD}
    Qw = {mu: mp.mpc(r(3), r(3)) for mu in ODD}
    p = {mu: (xi * Pw[mu] + z0 * Qw[mu] / mp.sqrt(nn)) / 2 for mu in ODD}
    m = {mu: (z0 * Qw[mu] / mp.sqrt(nn) - xi * Pw[mu]) / 2 for mu in ODD}
    xc, xb, up_, um_ = rates(x, c, b, p, m)
    pxx = {mu: up_[mu] / x for mu in ODD}
    mxx = {mu: um_[mu] / x for mu in ODD}
    cx = {k: xc[k] / x for k in EVEN}
    bx = {k: xb[k] / x for k in EVEN}

    def Yshift(t):
        return Yof(x + t, {k: c[k] + t * cx[k] for k in EVEN}, {k: b[k] + t * bx[k] for k in EVEN},
                   {mu: p[mu] + t * pxx[mu] for mu in ODD}, {mu: m[mu] + t * mxx[mu] for mu in ODD})
    hh = mp.mpf(h)
    Yp, Ym = Yshift(hh), Yshift(-hh)
    dY = []
    for comp in range(4):
        keys = ODD if comp < 2 else EVEN
        dY.append({k: (Yp[comp][k] - Ym[comp][k]) / (2 * hh) * (nn / (2 * x)) for k in keys})   # d/dz = (n/(2x)) d/dx
    Y0 = Yof(x, c, b, p, m)
    # the field of this script in acb at the same state
    ctx.prec = 300
    ac = lambda v: acb(arb(str(mp.re(v))), arb(str(mp.im(v))))
    zA = ac(z0)
    eps = acb(1) / n
    wA = acb(arb(str(om)))
    Pz, Fz, Cz, Xi = field(zA, {k: ac(v) for k, v in Y0[0].items()}, {k: ac(v) for k, v in Y0[1].items()},
                           {k: ac(v) for k, v in Y0[2].items()}, {k: ac(v) for k, v in Y0[3].items()}, eps, wA)
    vtd = {k: Xi[k] - (1 + eps) * ac(Y0[3][k]) / (2 * eps * zA) for k in EVEN}
    ctx.prec = PREC
    worst = mp.mpf(0)
    for got, ref in zip((Pz, Fz, Cz, vtd), dY):
        for k in ref:
            g = mp.mpc(mp.mpf(got[k].real.mid().str(60, radius=False)), mp.mpf(got[k].imag.mid().str(60, radius=False)))
            e = abs(g - ref[k]) / max(abs(ref[k]), 1)
            worst = max(worst, e)
    return float(worst)
