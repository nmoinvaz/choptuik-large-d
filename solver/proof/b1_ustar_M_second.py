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

    python3 b1_ustar_M_second.py [--chains=A,B,C,D] [--rep=FILE] [--json=out.json] [--dmax=0.02] [--nr=8] [--numeric] [--mutate=NAME]
Exit 0 when every chain closes at n = e^{L0}, 1 when one does not. Controls (each must exit 1):
    --mutate=stiff   the sign of the stiff term (the Phi diagonal 1/(2 z^2)) flipped in the field's structure check
    --mutate=stiffacc  the stiff growth counted as decay in the weights (with --numeric: the observed growth exceeds the bound)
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
KCOLS_ = {}
COMPS = [("P", -1), ("P", 1), ("F", -1), ("F", 1), ("C", -2), ("C", 0), ("C", 2), ("v", -2), ("v", 0), ("v", 2)]
KCOLS_.update({c: i for i, c in enumerate(COMPS)})
RAD = {"P": arb("0.2"), "F": arb("2"), "C": arb("0.01"), "v": arb("0.2")}   # polydisc radii; Phi's is 2|z|
if MUT == "ball":
    RAD = {k: 100 * v for k, v in RAD.items()}
KAPPA = arb("0.3")
ZB5 = arb("0.0089")
K_STIFF = -1 if MUT == "stiff" else 1
KS = -1 if MUT == "stiffacc" else 1     # control: the stiff growth counted as decay in the weights (caught by --numeric)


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


def field(z, P, F, C, vt, eps, w, scaled=False):
    """z^2 F_eps (scaled=True) or F_eps of B5_inner.md 1.3 at the state (P, Phi, C, vartheta) (dicts over harmonics of Du or
    acb), z, eps (Du or acb). Returns (P', Phi', C', Xi), Xi the vartheta rate without its diagonal -(1+eps) vt/(2 eps z).
    Every term is multiplied by z^2 before it is formed, so that a ball for z does not enter as 1/z^2 (dependency)."""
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
    S = [a + b for a, b in zip(mv(Cm, Fl), A2)]                      # C Phi + A2
    ez = mv(Em, S)
    Czm = opm(Cz, ODD, ODD)
    Chm = opm(prod(C, h, EVEN), ODD, ODD)
    CzTm = opm(prod(Cz, Th, EVEN), ODD, ODD)
    z2 = z * z
    # z^2 (E_z Q), E_z = C_z (I - eps D) + eps' (B + z B_z), eps' z B_z X = eps' z [[Cz Th]X] + (1-eps)/2 [[C h]X]
    EzQ = [a * z2 + b * (ep * z2) + c * (ep * z2 * z) + d * ((1 - eps) * z2 / 2)
           for a, b, c, d in zip(mv(Czm, mv(IeD, Ql)), mv(Bm, Ql), mv(CzTm, Ql), mv(Chm, Ql))]
    # z^2 (M_z Phi) = eps C^2 Phi - eps z (C_z C + C C_z) Phi
    MzF = [a * eps - (b + c) * (eps * z) for a, b, c in zip(mv(C2, Fl), mv(Czm, mv(Cm, Fl)), mv(Cm, mv(Czm, Fl)))]
    DF = mv(Dd, Fl)
    CBF = mv(Cm, mv(Bm, Fl))
    # z^2 eps'(C_z B + C B_z) P
    t5 = [a * (ep * z2) + b * (ep * z2) + c * ((1 - eps) * z / 2)
          for a, b, c in zip(mv(Czm, BP), mv(Cm, mv(CzTm, Pl)), mv(Cm, mv(Chm, Pl)))]
    Rs = [ez[i] / 2 - MzF[i] + EzQ[i] - (DF[i] - CBF[i] * ep) * (z / 2) + t5[i] for i in range(2)]
    Fs = mv(inv2(M), Rs)
    Ps = {m: F[m] * (z / 2) for m in ODD}
    Fsd = {m: Fs[i] for i, m in enumerate(ODD)}
    Csd = {k: Cz[k] * z2 for k in EVEN}
    PF = prod(P, F, EVEN)
    EV = prod(E0, vt, EVEN)
    VV = prod(vt, vt, EVEN)
    TQ = prod(Th, QQ, EVEN)
    Xs = {k: (-E0[k] + z * QQ[k] / 2 - PF[k]) * (z / 2) - (EV[k] + VV[k]) * (z2 / 2)
          + (TT[k] + z / 2 * TQ[k]) * (eps * z2 / 2) for k in EVEN}
    if MUT == "fieldterm":                                            # control: drop the eps' C B_z P term
        Fsd = {m: Fsd[m] - mv(inv2(M), [a * 0 + b for a, b in zip([acb(0)] * 2, [x for x in t5])])[i]
               for i, m in enumerate(ODD)}
    out = (Ps, Fsd, Csd, Xs)
    if scaled:
        return out
    return tuple({k: v / z2 for k, v in d.items()} for d in out)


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


# ----------------------------------------------------------------------------------------------------------------------
# Jacobian of the field over a state ball
# ----------------------------------------------------------------------------------------------------------------------
def unit_du(val, j):
    d = [acb(0)] * NT
    d[j] = acb(1)
    return Du(val, d)


def jac_eval(z, st, eps, w, with_eps=False):
    """st = (P, Phi, C, vt) dicts of acb (balls). Returns (val, K, Ke): val[(name,h)] = z^2 times the rates (P', Phi', C',
    Xi) as acb, K[row][col] = d(z^2 rate_row)/d Y_col over the ball (acb), COMPS order, Ke[row] = d(z^2 rate)/d eps over
    the ball of eps. The vartheta rows hold z^2 Xi, not including the diagonal."""
    P, F, C, vt = st
    Pd = {h: unit_du(P[h], IDX[("P", h)]) for h in ODD}
    Fd = {h: unit_du(F[h], IDX[("F", h)]) for h in ODD}
    Cd = {h: unit_du(C[h], IDX[("C", h)]) for h in EVEN}
    vd = {h: unit_du(vt[h], IDX[("v", h)]) for h in EVEN}
    ed = unit_du(eps, IDX["eps"]) if with_eps else eps
    Pz, Fz, Cz, Xi = field(z, Pd, Fd, Cd, vd, ed, w, scaled=True)
    rows = [("P", Pz), ("F", Fz), ("C", Cz), ("v", Xi)]
    val, J, Je = {}, [], []
    for name, dct in rows:
        for h in sorted(dct):
            r = dct[h]
            val[(name, h)] = r.v
            J.append([r.d[IDX[c]] for c in COMPS])
            if MUT == "jac" and (name, h) == ("F", -1):
                J[-1][KCOLS_[("P", -1)]] = J[-1][KCOLS_[("P", -1)]] / 100
            Je.append(r.d[IDX["eps"]])
    return val, J, Je


# ----------------------------------------------------------------------------------------------------------------------
# cells, weights, Groenwall sums
# ----------------------------------------------------------------------------------------------------------------------
HALF = {"P": arb("0.1"), "F": arb("1"), "C": arb("0.005"), "v": arb("0.1")}      # half the polydisc; Phi's times |z|
if MUT == "ball":
    HALF = {k: 100 * v for k, v in HALF.items()}
KCOLS = {c: i for i, c in enumerate(COMPS)}


def slab_cells(g_top, s0, nr):
    """rho cells [r_i, r_{i+1}] of a ray from s0 to g_top, equal in t = 1/s0 - 1/rho"""
    t_end = 1 / s0 - 1 / g_top
    pts = [1 / (1 / s0 - t_end * i / nr) for i in range(nr + 1)]
    return pts


def ball_iv(lo, hi):
    lo, hi = arb(lo), arb(hi)
    return arb((lo + hi) / 2, ((hi - lo) / 2).upper())


def cell_matrix(rep, z, r2, th_ball, eps_ball, w):
    """K = d(z^2 F)/dY over the state ball (Y_in(z) + half polydisc) and the forcing vector over Y_in(z) alone"""
    P, Phi, C, Q = inner_state(rep, z, r2)
    stb = ({m: P[m] + ball(HALF["P"]) for m in ODD}, {m: Phi[m] + ball(HALF["F"] * r2) for m in ODD},
           {k: C[k] + ball(HALF["C"]) for k in EVEN}, {k: ball(HALF["v"]) for k in EVEN})
    dom = all(bool(abs(stb[2][k] - (1 if k == 0 else 0)).upper() < arb("0.5")) for k in EVEN)
    val, K, Ke = jac_eval(z, stb, eps_ball, w, False)
    st0 = (P, Phi, C, {k: acb(0) for k in EVEN})
    val0, K0, Ke0 = jac_eval(z, st0, eps_ball, w, True)
    return dom, K, Ke0, val0


NONV = [c for c in COMPS if c[0] != "v"]          # rows that can be active in the max norm (the vartheta rows are slaved)


def cell_row_data(rep, rlo, rhi, tlo, thi, eps_ball, w, L0):
    """everything a cell contributes, independent of the weights: |K_jk| (arb upper), the diagonal real part after the
    stiff part is taken out, the forcing |z^2 r_j| and the vartheta rows' diagonal at n = e^{L0}"""
    rb, tb = ball_iv(rlo, rhi), ball_iv(tlo, thi)
    z = acb(rb * tb.cos(), rb * tb.sin())
    dom, K, Ke, val0 = cell_matrix(rep, z, arb(rhi), tb, eps_ball, w)
    stiff_ok = all(bool(abs(K[i][i] - acb(arb(K_STIFF) / 2)).upper() < arb("0.1")) for i, c in enumerate(COMPS) if c[0] == "F")
    ph = acb(tb.cos(), -tb.sin())                                     # e^{-i theta}
    n = len(COMPS)
    Kabs = [[arb(abs(K[i][j]).upper()) if i != j else arb(0) for j in range(n)] for i in range(n)]
    dre = []
    for i, c in enumerate(COMPS):
        d = K[i][i] - (acb(arb(K_STIFF) / 2) if c[0] == "F" else acb(0))
        dre.append(arb((ph * d).real.upper()))
    eps_hi = eps_ball.real.upper()
    force = []
    for i, c in enumerate(COMPS):
        if c[0] == "v":
            force.append(arb(abs(val0[c]).upper()))
        else:
            force.append(arb(abs(Ke[i]).upper()) * arb(eps_hi))
    finite = all(bool(x.is_finite()) for r in Kabs for x in r) and all(bool(x.is_finite()) for x in dre + force)
    return dict(dom=dom, finite=finite, stiff_ok=stiff_ok, K=K, Kabs=Kabs, dre=dre, force=force, rlo=arb(rlo), rhi=arb(rhi), cos_up=arb(tb.cos().upper()),
                cos_lo=arb(tb.cos().lower()), tb=tb)


# ----------------------------------------------------------------------------------------------------------------------
# chains, rays, weights
# ----------------------------------------------------------------------------------------------------------------------
def load_json(name):
    d = json.load(open(os.path.join(HERE, name)))
    return d[0] if isinstance(d, list) else d


def chain_params(ch):
    p = load_json(f"b1_ustar_{ch}_b5_path.json")
    h2 = load_json(f"b1_ustar_{ch}_j1_h2.json")
    u, c, rp, L0 = arb(p["path"]["ustar"]), arb(p["path"]["c"]), arb(p["rp"]), arb(p["n0exp"])
    if MUT == "ustar":
        u = arb("1.02") * rp * rp / arb(2).sqrt()
        c = (u / arb(p["path"]["r1"])).log() / (arb.pi() / 2 + KAPPA)
    return dict(ch=ch, u=u, c=c, rp=rp, L0=L0, r1=arb(p["path"]["r1"]), xb={k: arb(h2["x_b5"][k]) for k in "PFCv"},
                s0=ZB5 * KAPPA.cos(), alpha=arb.pi() / 2 + KAPPA)


class Weights:
    """w_j(rho) = s_j rho^{a_j} exp(sigma S(rho)); S' = cos(theta)/(2 rho^2) in rho, i.e. cos(theta)/2 in t = 1/s0 - 1/rho"""
    A = {"F": 0, "P": 1, "C": 1, "v": 1}

    def __init__(self, sP, sC, sV):
        self.s = {"F": arb(1), "P": arb(sP), "C": arb(sC), "v": arb(sV)}


def eval_slab(cells, par, wt, sigma, n0):
    """Groenwall sums along one ray slab. cells: cell_row_data in order of rho. Returns a dict (all arb)."""
    s, A = wt.s, wt.A
    names = [c[0] for c in COMPS]
    N0 = arb(0)
    eps0 = arb(-par["L0"]).exp()
    for j, c in enumerate(COMPS):
        mj = par["s0"] if c[0] == "F" else arb(1)
        N0 = max(N0, par["xb"][c[0]] * mj * eps0 / (s[c[0]] * par["s0"] ** A[c[0]]), key=float)
    Mv = arb(0)
    N = None
    Gsum, Sst, ok, why = arb(0), arb(0), True, ""
    worst = arb(0)
    cum_t = arb(0)
    rows = []
    # first pass: vartheta floor and the row sums
    sums = []
    for cd in cells:
        rlo, rhi = cd["rlo"], cd["rhi"]
        mus = {}
        for i, c in enumerate(COMPS):
            nm = c[0]
            ratio = lambda k: (s[COMPS[k][0]] / s[nm]) * (rhi if A[COMPS[k][0]] - A[nm] == 1 else (1 / rlo if A[COMPS[k][0]] - A[nm] == -1 else arb(1)))
            tot = cd["dre"][i] + sum((cd["Kabs"][i][k] * ratio(k) for k in range(len(COMPS)) if k != i), arb(0))
            if nm == "F":
                tot += (1 - sigma) * cd["cos_up"] / 2
            elif nm != "v":
                tot -= KS * sigma * cd["cos_lo"] / 2
            if nm == "v":
                tot -= (arb(n0) + 1) * rlo / 2          # the vartheta diagonal at n = e^{L0}; more negative for larger n
            else:
                tot -= A[nm] * rlo
            mus[c] = tot
        sums.append(mus)
    for cd, mus in zip(cells, sums):
        for c in COMPS:
            if c[0] == "v":
                if not bool(mus[c] < 0):
                    ok, why = False, "vartheta row not damped"
                fv = cd["force"][COMPS.index(c)] / (s["v"] * cd["rlo"])
                Mv = max(Mv, fv / (-mus[c]) if bool(mus[c] < 0) else arb("inf"), key=float)
    N = max(N0, Mv, key=float)           # the vartheta floor at n = e^{L0} (it scales as 1/n like N0)
    Sc = arb(0)
    for cd, mus in zip(cells, sums):
        rlo, rhi = cd["rlo"], cd["rhi"]
        dt = 1 / rlo - 1 / rhi
        m_pos = max([arb(0)] + [mus[c] for c in COMPS if c[0] != "v"], key=lambda x: float(x.upper()))
        Fh = max([cd["force"][i] / (s[c[0]] * (rlo if A[c[0]] == 1 else arb(1))) for i, c in enumerate(COMPS) if c[0] != "v"],
                 key=lambda x: float(x.upper()))
        N = (m_pos * dt).exp() * (N + Fh * dt)
        Gsum += m_pos * dt
        Sc += KS * sigma * cd["cos_up"] / 2 * dt
        for c in COMPS:
            nm = c[0]
            radius = HALF[nm] * (rlo if nm == "F" else arb(1))
            w_hi = s[nm] * (rhi if A[nm] == 1 else arb(1)) * Sc.exp()
            worst = max(worst, w_hi * N / radius, key=float)
    return dict(G=Gsum, S=Sc, N0=N0, Mv=Mv, ratio=worst, ok=ok, why=why)


def jac_enclosure_check(rep, w, rlo, rhi, tlo, thi, npts=3, seed=7):
    """the AD Jacobian (a ball over a cell and the half polydisc) must contain the numerical derivative of the field
    at random points of the cell (z, state): central differences of `field` at 300 bits, step 1e-40"""
    import random
    rnd = random.Random(seed)
    L0 = 70
    eps0 = arb(-L0).exp()
    eb = acb(arb(eps0 / 2, eps0 / 2))
    rb, tb = ball_iv(rlo, rhi), ball_iv(tlo, thi)
    z = acb(rb * tb.cos(), rb * tb.sin())
    dom, K, Ke, val0 = cell_matrix(rep, z, arb(rhi), tb, eb, w)
    worst = 0.0
    for _ in range(npts):
        r_ = arb(rlo) + (arb(rhi) - arb(rlo)) * rnd.random()
        t_ = arb(tlo) + (arb(thi) - arb(tlo)) * rnd.random()
        zp = acb(r_ * t_.cos(), r_ * t_.sin())
        P, Phi, C, Q = inner_state(rep, zp, arb(rhi))
        mid = lambda x: acb(x.real.mid(), x.imag.mid())
        u = lambda: acb(arb(2 * rnd.random() - 1), arb(2 * rnd.random() - 1)) / 2
        st = ({m: mid(P[m]) + u() * HALF["P"] for m in ODD}, {m: mid(Phi[m]) + u() * HALF["F"] * r_ for m in ODD},
              {k: mid(C[k]) + u() * HALF["C"] for k in EVEN}, {k: u() * HALF["v"] for k in EVEN})
        e0 = acb(arb(eps0 / 3).mid())
        hh = arb("1e-40").mid()
        wm = acb(w.real.mid(), w.imag.mid())
        ctx.prec = 400
        base = [st[0], st[1], st[2], st[3]]
        for jc, c in enumerate(COMPS):
            def shifted(sgn):
                s2 = [dict(d) for d in base]
                gi = {"P": 0, "F": 1, "C": 2, "v": 3}[c[0]]
                s2[gi][c[1]] = s2[gi][c[1]] + sgn * hh
                out = field(zp, s2[0], s2[1], s2[2], s2[3], e0, wm, scaled=True)
                return [out[0][-1], out[0][1], out[1][-1], out[1][1], out[2][-2], out[2][0], out[2][2], out[3][-2], out[3][0], out[3][2]]
            fp, fm = shifted(1), shifted(-1)
            for i in range(len(COMPS)):
                fd = (fp[i] - fm[i]) / (2 * hh)
                if i == KCOLS_[("F", -1)] and c == ("P", -1) and MUT == "jac":
                    pass
                k = K[i][jc]
                dev = abs(acb(fd.real.mid(), fd.imag.mid()) - acb(k.real.mid(), k.imag.mid()))
                tol = max(float(k.real.rad()), float(k.imag.rad())) + 1e-12 * (abs(complex(k.real.mid(), k.imag.mid())) + 1e-6)
                if float(dev.upper()) - tol > 1e-25 and os.environ.get('JDBG'):
                    print('dev', COMPS[i], c, float(dev.upper()), tol, k.real.str(5))
                worst = max(worst, float(dev.upper()) - tol)
        ctx.prec = PREC
    return worst            # <= 0 when every numerical derivative lies inside its ball (largest deviation beyond the radius)


def inner_mid(rep, z):
    """Y_in(z) at a point, at the centre of lemma S's parameter box (series only; eta is below 1e-7 of every component)"""
    w = rep["w"]
    wm = acb(w.real.mid(), w.imag.mid())
    I = acb(0, 1)
    mid = lambda x: acb(x.real.mid(), x.imag.mid())
    PN = {m: mid(rep["P"][m](z)) for m in ODD}
    QN = {m: mid(rep["Q"][m](z)) for m in ODD}
    CN = {k: mid(rep["C"][k](z)) for k in EVEN}
    CQ = {m: sum((CN[a_] * QN[m - a_] for a_ in EVEN if (m - a_) in QN), acb(0)) for m in ODD}
    Phi = {m: CQ[m] - (1 + I * m * wm) * PN[m] for m in ODD}
    return PN, Phi, CN, wm


def numeric_ray_check(ch, rep, theta, n, seed=3):
    """Integrate the exact difference equation dW/drho = e^{i theta}[F_eps(Y_in + W) - F_0(Y_in)] along the ray (theta) from
    the arc with data of the size B5(1) allows, W_j(arc) = x_j m_j / n e^{i phi_j} (random phases), at a given n, by an implicit
    method (the vartheta row has the rate -(n+1)/(2 z)). Returns the largest |W_j|/(half ball radius) over the ray, for
    comparison with the bound's value at the same n."""
    import numpy as np
    from scipy.integrate import solve_ivp
    par = chain_params(ch)
    rnd = np.random.RandomState(seed)
    s0, top = float(par["s0"].mid()), float((par["u"] * (-par["c"] * theta).exp()).mid())
    th = float(theta)
    ph = complex(math.cos(th), math.sin(th))
    eps = acb(1) / acb(arb(n))
    w0 = None
    xb = {k: float(v.mid()) for k, v in par["xb"].items()}
    names = [c for c in COMPS]
    W0 = np.array([xb[c[0]] * (s0 if c[0] == "F" else 1.0) / n * np.exp(2j * math.pi * rnd.rand()) for c in names])

    def state(rho, Wv):
        z = acb(arb(rho) * arb(th).cos(), arb(rho) * arb(th).sin())
        P, Phi, C, wm = inner_mid(rep, z)
        st = [dict(P), dict(Phi), dict(C), {k: acb(0) for k in EVEN}]
        for i, c in enumerate(names):
            gi = {"P": 0, "F": 1, "C": 2, "v": 3}[c[0]]
            st[gi][c[1]] = st[gi][c[1]] + acb(float(Wv[i].real), float(Wv[i].imag))
        return z, P, Phi, C, st, wm

    def rates(out, z, wm_vt=None):
        z2 = z * z
        vals = [out[0][-1], out[0][1], out[1][-1], out[1][1], out[2][-2], out[2][0], out[2][2], out[3][-2], out[3][0], out[3][2]]
        return [v / z2 for v in vals]

    def rhs_c(rho, Wv):
        z, P, Phi, C, st, wm = state(rho, Wv)
        o1 = field(z, st[0], st[1], st[2], st[3], eps, wm, scaled=True)
        o0 = field(z, P, Phi, C, {k: acb(0) for k in EVEN}, acb(0), wm, scaled=True)
        r1, r0 = rates(o1, z), rates(o0, z)
        out = []
        for i, c in enumerate(names):
            v = r1[i] - r0[i]
            if c[0] == "v":
                v = r1[i] + (-(1 + eps) / (2 * eps * z)) * st[3][c[1]] - r0[i]
            out.append(complex(float(v.real.mid()), float(v.imag.mid())) * ph)
        return np.array(out)

    def jac_c(rho, Wv):
        z, P, Phi, C, st, wm = state(rho, Wv)
        val, K, Ke = jac_eval(z, st, eps, wm, False)
        z2 = z * z
        Jm = np.array([[complex(float((K[i][j] / z2).real.mid()), float((K[i][j] / z2).imag.mid())) for j in range(10)]
                       for i in range(10)]) * ph
        for i, c in enumerate(names):
            if c[0] == "v":
                d = (-(1 + eps) / (2 * eps * z))
                Jm[i, i] += complex(float(d.real.mid()), float(d.imag.mid())) * ph
        return Jm

    def f_real(rho, u):
        Wv = u[:10] + 1j * u[10:]
        r = rhs_c(rho, Wv)
        return np.concatenate([r.real, r.imag])

    def j_real(rho, u):
        Wv = u[:10] + 1j * u[10:]
        J = jac_c(rho, Wv)
        return np.block([[J.real, -J.imag], [J.imag, J.real]])
    scale = np.array([xb[c[0]] * (s0 if c[0] == "F" else 1.0) / n for c in names])
    u0 = np.concatenate([W0.real, W0.imag])
    sol = solve_ivp(f_real, (s0, top), u0, method="LSODA", jac=j_real, rtol=1e-6, atol=np.concatenate([scale, scale]) * 1e-7,
                    dense_output=False, t_eval=np.linspace(s0, top, 60))
    worst, worst_j = 0.0, None
    half = {k: float(v.mid()) for k, v in HALF.items()}
    if sol.status != 0 or len(sol.y) == 0:
        return float('inf'), sol.message, sol.status
    for kk in range(sol.y.shape[1]):
        Wv = sol.y[:10, kk] + 1j * sol.y[10:, kk]
        rho = sol.t[kk]
        for i, c in enumerate(names):
            rad = half[c[0]] * (rho if c[0] == "F" else 1.0)
            r_ = abs(Wv[i]) / rad
            if r_ > worst:
                worst, worst_j = r_, c
    return worst, worst_j, sol.status


def theta_grid(par, dmax):
    """theta_0 = 0 < ... < alpha: each slab [a, b] has g(a) < rp^2 min(sin(a + pi/4), sin(b + pi/4)) (the whole polar box up to
    the ray's end lies in lemma S's D); a slab is halved until it does"""
    Rp = par["rp"] * par["rp"]
    grid = [arb(0)]
    while float(grid[-1].mid()) < float(par["alpha"].mid()) - 1e-15:
        a = grid[-1]
        d = arb(dmax)
        while True:
            b = min(a + d, par["alpha"], key=float)
            top = par["u"] * (-par["c"] * a).exp()
            lim = Rp * min((a + arb.pi() / 4).sin(), (b + arb.pi() / 4).sin(), key=float)
            if bool(top < lim) or float(d.mid()) < 1e-6:
                break
            d = d / 2
        grid.append(b)
    return grid


def build_slabs(par, dmax, nr, rep, w, eps_ball, fails):
    """cell data for every slab of R_out: rho from s0 to g(theta_a) in nr cells equal in t = 1/s0 - 1/rho; every cell is
    checked to lie in lemma S's D (rho <= rp^2 sin(theta + pi/4) at both ends of its theta range)"""
    slabs = []
    Rp = par["rp"] * par["rp"]
    grid = theta_grid(par, dmax)
    for i in range(len(grid) - 1):
        ta, tb_ = grid[i], grid[i + 1]
        top = par["u"] * (-par["c"] * ta).exp()
        pts = slab_cells(top, par["s0"], nr)
        cells = []
        for j in range(nr):
            rlo, rhi = pts[j], pts[j + 1]
            lim = Rp * min((ta + arb.pi() / 4).sin(), (tb_ + arb.pi() / 4).sin(), key=float)
            if not bool(rhi < lim):
                fails.append(f"{par['ch']}: cell (theta {float(ta.mid()):.3f}, rho up to {float(rhi.mid()):.6f}) leaves D")
                return None
            cd = cell_row_data(rep, rlo, rhi, ta, tb_, eps_ball, w, float(par["L0"].mid()))
            if not cd["dom"]:
                fails.append(f"{par['ch']}: |C - 1| < 1/2 fails on a cell (theta {float(ta.mid()):.3f}): the field leaves its domain")
                return None
            if not cd["finite"]:
                fails.append(f"{par['ch']}: non-finite Jacobian entry (theta {float(ta.mid()):.3f})")
                return None
            if not cd["stiff_ok"]:
                fails.append(f"{par['ch']}: the Phi diagonal of K is not +1/2 (theta {float(ta.mid()):.3f}): stiff term wrong")
                return None
            cells.append(cd)
        slabs.append((ta, tb_, cells))
    return slabs


def run_chain(ch, rep, w, dmax, nr, fails, weights=None):
    par = chain_params(ch)
    L0 = par["L0"]
    n0 = L0.exp()
    eps0 = (-L0).exp()
    eps_ball = acb(arb(eps0 / 2, eps0 / 2))
    t0 = time.time()
    slabs = build_slabs(par, dmax, nr, rep, w, eps_ball, fails)
    if slabs is None:
        return dict(chain=ch, ok=False, G=None)
    best = None
    cand = weights or [(sP, sC, sV) for sP in (2, 4, 8, 16, 32, 64) for sC in (0.01, 0.1, 1, 10) for sV in (0.01, 1, 100)]
    for (sP, sC, sV) in cand:
        wt = Weights(sP, sC, sV)
        tot = dict(G=arb(0), S=arb(0), ratio=arb(0), ok=True, N0=arb(0), per_slab=[])
        sig_used = []
        for ta, tb_, cells in slabs:
            r = None
            for sg in (1, 0):
                if sg == 1 and not bool(arb(ta).cos() > arb("0.05")) :
                    continue
                e = eval_slab(cells, par, wt, sg, n0)
                if r is None or float(e["ratio"].upper()) < float(r["ratio"].upper()):
                    r, sgb = e, sg
            sig_used.append(sgb)
            tot["per_slab"].append((float(ta.mid()), float(tb_.mid()), r["ratio"].upper()))
            tot["G"] = max(tot["G"], r["G"] + r["S"], key=float)
            tot["S"] = max(tot["S"], r["S"], key=float)
            tot["ratio"] = max(tot["ratio"], r["ratio"], key=float)
            tot["ok"] = tot["ok"] and r["ok"]
        if best is None or float(tot["ratio"].upper()) < float(best[1]["ratio"].upper()):
            best = ((sP, sC, sV), tot, sig_used)
    (sP, sC, sV), tot, sig_used = best
    # stiff part of G: max over the slabs of cos(theta)^+ t_end / 2 (the Phi diagonal 1/(2 z^2), exact)
    stiff = arb(0)
    for ta, tb_, cells in slabs:
        t_end = sum((1 / c["rlo"] - 1 / c["rhi"] for c in cells), arb(0))
        stiff = max(stiff, arb(ta).cos().upper() / 2 * t_end if float(arb(ta).cos().mid()) > 0 else arb(0), key=float)
    lnR = tot["ratio"].upper().log()
    res = dict(chain=ch, L0=float(L0.mid()), weights=dict(sP=sP, sC=sC, sV=sV), G=float(tot["G"].upper()),
               stiff=float(stiff.upper()), ln_n1=float((lnR + L0).upper()), ln_ratio=float(lnR.upper()),
               slab_ratios=[(a_, b_, float(r_)) for a_, b_, r_ in tot["per_slab"]],
               closes=bool(tot["ratio"] < 1) and tot["ok"], time=time.time() - t0, nslabs=len(slabs), dmax=float(dmax), nr=nr)
    return res


def main():
    chains = OPTS.get("chains", "A,B,C,D").split(",")
    rep = load_rep(OPTS.get("rep"))
    if not rep["ok"]:
        print("lemma S rerun not ok")
        return 1
    w = rep["w"]
    fails = []
    dmax, nr = float(OPTS.get("dmax", "0.02")), int(OPTS.get("nr", "8"))
    print("field vs the primitive M-model: worst relative difference over n = 1e3, 1e9:",
          max(primitive_check(n=10 ** 3, seed=1), primitive_check(n=10 ** 9, seed=2)))
    pc = max(primitive_check(n=10 ** 3, seed=1), primitive_check(n=10 ** 9, seed=2))
    if not pc < 1e-15:
        fails.append(f"field differs from the primitive model by {pc:.3g}")
    jc = max(jac_enclosure_check(rep, w, arb("0.0085"), arb("0.009"), arb(0), arb("0.02")),
             jac_enclosure_check(rep, w, arb("0.012"), arb("0.0125"), arb("1.0"), arb("1.02")))
    print("AD Jacobian vs numerical derivative: largest deviation beyond the ball:", jc)
    if jc > 0:
        fails.append(f"AD Jacobian not enclosing the numerical derivative ({jc:.3g})")
    rows = []
    for ch in chains:
        r = run_chain(ch, rep, w, dmax, nr, fails)
        rows.append(r)
        if r.get("G") is not None:
            print(f"{ch}: G {r['G']:.2f} (stiff {r['stiff']:.2f}), ln n1 {r['ln_n1']:.2f}, ln(bound/half ball) at e^{r['L0']} = "
                  f"{r['ln_ratio']:.2f}, weights {r['weights']}, closes {r['closes']} [{r['time']:.0f} s]")
            if not r["closes"]:
                fails.append(f"{ch}: does not close at e^L0")
    if "numeric" in OPTS:
        for r in rows:
            if r.get("G") is None:
                continue
            for th in (0.0, 1.0):
                sl = [x for x in r["slab_ratios"] if x[0] <= th < x[1] or (th == 0.0 and x[0] == 0.0)][0]
                obs, wj, st_ = numeric_ray_check(r["chain"], rep, arb(th), math.exp(r["L0"]))
                print(f"  numeric ray, chain {r['chain']}, theta {th}: observed max |W_j|/half ball {obs:.3g} ({wj}); bound of the slab {sl[2]:.3g}")
                if not obs <= sl[2]:
                    fails.append(f"{r['chain']}: observed growth {obs:.3g} above the bound {sl[2]:.3g} at theta {th}")
    if OPTS.get("json"):
        json.dump(dict(rows=rows, fails=fails, mutate=MUT, flint="0.9.0"), open(OPTS["json"], "w"), indent=1)
    if fails:
        print("FAILED:", "; ".join(fails))
        return 1
    print("all chains close at e^{L0}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
