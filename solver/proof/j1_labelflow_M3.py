#!/usr/bin/env python3
"""The exact label flow of Lemma J1 at M harmonics in ball arithmetic (proof/J1_flow_M3.md 6, #364). Rigorous for what it says:
python-flint arb/acb, enclosures of the transport of the scaled secant system of the inner limit on (z1, u*] along the real axis.

What is enclosed (all in the infinity norm of the label, V's columns of unit 2-norm):
  * lemma S's inner solution Y_N + tube at the zero of hier.py (lemma6_sector_M.lemma_S_M), at the point or over the real box
    x +- box, with rp = 0.110 at M = 3; the real segment is tested panel by panel in lemma S's domain D (exact test);
  * V, Lambda, V^-1 of the transport generator G = [Ct(0) .] - (3/2 + s) (NO x NO) by acb_mat.eig("rump"): the eigenvalues are
    isolated (simple) or the run stops;
  * lemma L's Groenwall bound on (0, z1] (b5_label.run, with the size of every block taken from M): eps_L, and the sizes sP, sC of
    the slow components of a fast-type solution at z1 per unit |a0|;
  * the transport T(u* <- z1) of the (2 NO + NE)-component scaled system on panels of U = 1/z, by the code of b5_labelflow.py
    (--tube=path: exact Taylor polynomial of Y_N, series tail and lemma S's tube at the real points of the panel, the perturbation
    lemma of b5_flow.py) written for any NY;
  * I + R~ = N(u*) (T_PhiPhi + z1 T_PhiP) V z1^Lambda (the fast-type start u_P = z1 u_Phi, u_C = 0, as in J1_flow_M3.md 1) as a
    NO x NO ball matrix, an upper bound of ||(I + R~)^-1||, H1 = N(u*) T_PhiPhi V z1^Lambda (zero slow start) and ||H2 s||;
  * the kernels Theta(s) = N(u*) T_PhiPhi(u* <- s) V s^Lambda, Xi(s) = N(u*) T_PhiC(u* <- s), w_P(s) = N(u*) T_PhiP(u* <- s) on a grid
    of s, each over the whole piece [s_a, s_b] (the Taylor polynomial of the panel evaluated on a ball): Sigma = sup ||Theta||,
    and the sups of ||Xi||, ||w_P||. The panels are run from u* down, so that the suffix products T(u* <- s_k) are at hand, and the
    products are formed in the label variables Psi(z) = diag(I, N(z), I): in the raw variables the entrywise ball product of the 300
    panels wraps (the radii grow by 1.2 per panel beyond the true growth), in these it does not.
Not enclosed here: the sup over s < z1 (lemma L's Groenwall, stated in the output), the sups of B5(1), the inputs of the `close` step.

    python3 j1_labelflow_M3.py --M=3 --ustar=0.00855 --z1=5.042898757493765e-4 --rY=0.03 --pp=256 [--box=0|1e-9] [--rp=0.110] [--dU=6]
                               [--piece=0.25] [--prec=192] [--trace=20] [--compare=adj.npz] [--json=f.json]      (17 min at M = 3)
    python3 j1_labelflow_M3.py close --M=3 --flows=a.json,b.json --epsG=epsG_M3.json [--cal=1] [--lnn=82,89,100] [--json=f.json]
        Part 2: rho of J1_flow_M3.md 1 with the enclosed data of the flow records and the enclosed sups on (0, u*]
    python3 j1_labelflow_M3.py --M=1 --ustar=0.00919681 --z1=0.0005 --rp=0.141 --box=1.2e-9,1.2e-9 --control=<b5_labelflow json>
        the control: the stored M = 1 numbers
    --compare=adj.npz   the double-precision I + R~ of j1_flow_M3.py (key IR_<z1>) must lie in the balls (raw coordinates)
    --mutate=dropP      the P <- Phi coupling of the generator dropped: the comparison must fail (exit 1)
    --mutate=sign       the stiff exponent with the wrong sign: the comparison must fail (exit 1)
    --mutate=pathout    the real segment moved off the axis: lemma S's domain test refuses (exit 1)
    --tubefac=F         the tube of lemma S on the real points of the panels times F (F = 0: no tube): its share of the radii
    --mutate=sigma      the pieces' variation dropped (the kernels read at a point of the piece): the stored Theta(s_j) then lies in no
                        piece ball, and the comparison must fail (exit 1)
Exit 0 when the checks pass, 1 when one fails or the run refuses. No 80-bit longdouble: arb and float64 only.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate")
if MUT not in (None, "dropP", "sign", "pathout", "sigma"):
    print(f"unknown mutation {MUT}")
    sys.exit(2)
M = int(OPTS.get("M", "3"))
_argv = sys.argv
sys.argv = [_argv[0]]                     # the imported scripts read their own options at import
import numpy as np  # noqa: E402
from flint import arb, acb, acb_mat, acb_series, ctx  # noqa: E402
from flint import __version__ as FLINT_VERSION  # noqa: E402
import la  # noqa: E402
import b5_system as BS  # noqa: E402
BS.set_M(M)
import b5_formulas as BF  # noqa: E402
import b5_bounds as BB  # noqa: E402
import b5_flow as F  # noqa: E402
import b5_label as LB  # noqa: E402
sys.argv = _argv

ODD, EVEN = BF.ODD, BF.EVEN
NO, NE = len(ODD), len(EVEN)
NY = 2 * NO + NE
PREC = int(OPTS.get("prec", "192"))
up = BB.up
# b5_flow.py is written for M = 1: its size, index map and fast-row flag are patched in place (the functions read them as globals)
F.NY = NY
F.IDX.clear()
F.IDX.update({**{("P", m): i for i, m in enumerate(ODD)}, **{("F", m): NO + i for i, m in enumerate(ODD)},
              **{("C", k): 2 * NO + i for i, k in enumerate(EVEN)}})
F.ISF[:] = [0] * NO + [1] * NO + [0] * NE
STIFF = [1] * NO + [0] * NO + [1] * NE
if M == 1:
    assert [F.IDX[("P", -1)], F.IDX[("F", 1)], F.IDX[("C", 2)]] == [0, 3, 6]


# ----------------------------------------------------------------------------------------------------------------------
# lemma S's representation
# ----------------------------------------------------------------------------------------------------------------------
def make_rep(rp, box, k=12):
    """M = 1: b5_bounds.inner_rep over the complex box (re, im) of b5_labelflow.py; M > 1: lemma6_sector_M.lemma_S_M at the
    zero of hier.py (box 0) or over the real box x +- box, as j1_flow_M3.py b5sups does"""
    ctx.prec = 320
    if M == 1:
        bre, _, bim = box.partition(",")
        rep = BB.inner_rep(rp, k, bre, bim or bre)
        ctx.prec = PREC
        return rep
    import lemma6_sector_M as L6
    import fixed_point_M as FPM
    out = L6.lemma_S_M(M, rp, k, box=box, verbose=False)
    ctx.prec = 320
    x = L6.xs_of(M, box)
    w = FPM.W0() * acb(x[1])
    ok = bool(out["ok"]) and bool(out.get("centre_ok", True))
    rep = dict(P=out["P"], Q=out["Q"], C=out["C"], w=w, ok=ok, lip=out["lip"], rho=out["rho"], N=out["N"], k=k,
               eta={cp: (out["rho"] / arb(out["wts"][i]), out["kw"][cp]) for i, cp in enumerate(out["comps"])})
    ctx.prec = PREC
    return rep


# ----------------------------------------------------------------------------------------------------------------------
# the transport generator and lemma L's Groenwall bound (b5_label.run for any NO)
# ----------------------------------------------------------------------------------------------------------------------
def eigen(Gm):
    """G (NO x NO acb) = V Lambda V^-1: eigenvalues by acb_mat.eig(rump), which refuses unless they are isolated (simple);
    the order is by decreasing real part, V's columns scaled to unit 2-norm by an exact float; the identity G V = V Lambda is
    checked in ball arithmetic. Returns lam, V, Vi, delta = max |Re(l_i - l_j)|, mu_lo, mu_hi, and the least gap between
    eigenvalues (lower bound)"""
    G = acb_mat([[Gm[i][j] for j in range(NO)] for i in range(NO)])
    E, R = G.eig(right=True, algorithm="rump")
    order = sorted(range(NO), key=lambda j: -float(E[j].real.mid()))
    lam = [E[j] for j in order]
    cols = [[R[r, j] for r in range(NO)] for j in order]
    sc = [arb(1 / math.sqrt(sum(float(abs(c).mid()) * float(abs(c).mid()) for c in col))) for col in cols]
    V = acb_mat([[cols[j][r] * sc[j] for j in range(NO)] for r in range(NO)])
    D = acb_mat(NO, NO)
    for j in range(NO):
        D[j, j] = lam[j]
    resid = G * V - V * D
    if not resid.contains(acb_mat(NO, NO)):
        raise RuntimeError("G V = V Lambda is not contained in the ball arithmetic")
    gap = min((abs(lam[i] - lam[j]).lower() for i in range(NO) for j in range(i)), key=float)
    if not gap > 0:
        raise RuntimeError("the eigenvalues of the transport generator are not separated")
    Vi = V.inv()
    re = [l.real for l in lam]
    delta = arb(max(abs(a - b).upper() for a in re for b in re))
    return lam, V, Vi, delta, arb(min(x.lower() for x in re)), arb(max(x.upper() for x in re)), gap


def matnorm(Mx, rows, cols):
    return LB.matnorm(Mx, rows, cols)


def cell_coefs(o, q, V, Vi):
    """b5_label.cell_coefs with every block at its own size: gF (NO x NO), gP, gC (NO x NE), kP (NE x NO), kC (NE x NE)"""
    z, P, Pt, C, Ct, Ct2 = q["z"], q["P"], q["Pt"], q["C"], q["Ct"], q["Ct2"]
    Phi = o.sc(z, Pt)
    unit = lambda comps, j: {k: (acb(1) if k == j else acb(0)) for k in comps}
    NF = LB.tomat([LB.jf_div(o, z, P, C, Ct, Ct2, unit(ODD, j)) for j in ODD], ODD)
    JP = LB.tomat([BF.jac_blocks(o, z, P, Phi, Pt, Ct, C, dP=unit(ODD, j))["P"] for j in ODD], ODD)
    JC = LB.tomat([BF.jac_blocks(o, z, P, Phi, Pt, Ct, C, dC=unit(EVEN, j))["C"] for j in EVEN], ODD)
    E0 = {k: v / 2 for k, v in BF.proj(P, P, EVEN, acb(0)).items()}
    KP = LB.tomat([{k: v / 2 for k, v in BF.proj(C, BF.proj(P, unit(ODD, j), EVEN, acb(0)), EVEN, acb(0)).items()} for j in ODD], EVEN)
    KC = LB.tomat([{k: v / 2 for k, v in BF.proj(unit(EVEN, j), E0, EVEN, acb(0)).items()} for j in EVEN], EVEN)
    Vl, Vil = LB.aslist(V), LB.aslist(Vi)
    tF = LB.mm(LB.mm(Vil, NF), Vl)
    tP = LB.mm(LB.mm(Vil, JP), Vl)
    tC = LB.mm(Vil, JC)
    kP = LB.mm(KP, Vl)
    return dict(gF=matnorm(tF, NO, NO), gP=matnorm(tP, NO, NO), gC=matnorm(tC, NO, NE), kP=matnorm(kP, NE, NO),
                kC=matnorm(KC, NE, NE))


def groenwall(rep, dp, z1, ncell):
    """lemma L (L1) on (0, z1]: eps_L = exp(int_0^z1 g) - 1 with the cells of b5_label.run, mu_lo, delta, V, V^-1 enclosed"""
    t0 = time.time()
    ctx.prec = PREC
    o = BB.acb_ops(rep["w"])
    Ct0 = {k: dp["Ct"][k].coeffs()[0] if dp["Ct"][k].degree() >= 0 else acb(0) for k in EVEN}
    lam, V, Vi, delta, mu_lo, mu_hi, gap = eigen(LB.G_of(o, Ct0))
    if not delta < arb("0.05"):
        raise RuntimeError(f"delta = {float(delta.upper()):.3g} is not small")
    cells = LB.real_cells(str(z1), ncell)
    I = arb(0)
    worst = {"gF": arb(0), "gP": arb(0), "gC": arb(0), "kP": arb(0), "kC": arb(0)}
    for i, (zb, t1, t2) in enumerate(cells):
        q = LB.cell_data(rep, dp, zb, up(t2))
        cf = cell_coefs(o, q, V, Vi)
        for k_, v in cf.items():
            worst[k_] = max(worst[k_], v, key=float)
        lin = la.pow_arb(t2, 1 - delta) / (1 - delta) if i == 0 else (t2 - t1) * la.pow_arb(t1, -delta)
        cubic = (la.pow_arb(t2, 3 - delta) / (3 - delta) if i == 0
                 else (la.pow_arb(t2, 3 - delta) - la.pow_arb(t1, 3 - delta)) / (3 - delta))
        I = I + (cf["gF"] + cf["gP"]) * lin + 2 * cf["gC"] * cf["kP"] * la.exp(cf["kC"] * t2) * cubic
    epsL = la.exp(I) - 1
    z1a = arb(str(z1))
    A1 = la.exp(I)
    mu_l = mu_lo - arb("1e-12")
    Vn = matnorm(LB.aslist(V), NO, NO)
    Vin = matnorm(LB.aslist(Vi), NO, NO)
    sP = Vn * A1 * la.pow_arb(z1a, mu_l + 1)
    sC = 2 * la.exp(worst["kC"] * z1a) * worst["kP"] * A1 * la.pow_arb(z1a, mu_l + 3)
    g = dict(epsL=epsL, int_g=I, sP=sP, sC=sC, delta=delta, mu_lo=mu_lo, mu_hi=mu_hi, gap=gap, worst=worst, V_norm=Vn, Vinv_norm=Vin,
             sec=time.time() - t0)
    return g, dict(V=V, Vi=Vi, lam=lam)


# ----------------------------------------------------------------------------------------------------------------------
# panels
# ----------------------------------------------------------------------------------------------------------------------
def solve_ser(A, b):
    """A x = b for NO x NO matrices of power series (the operator [C .] is the identity at z = 0, so the pivots are invertible
    series): Gaussian elimination without pivoting; b5_flow.solve_ser is Cramer's rule for 2 x 2"""
    n = len(b)
    A = [list(r) for r in A]
    b = list(b)
    for c in range(n):
        piv = A[c][c]
        for r in range(c + 1, n):
            f = A[r][c] / piv
            for k in range(c, n):
                A[r][k] = A[r][k] - f * A[c][k]
            b[r] = b[r] - f * b[c]
    x = [None] * n
    for r in range(n - 1, -1, -1):
        acc = b[r]
        for k in range(r + 1, n):
            acc = acc - A[r][k] * x[k]
        x[r] = acc / A[r][r]
    return x


def series_ops(w, L):
    ctx.cap = L
    sc = lambda v: acb_series([acb(v)], prec=L)
    return BF.Ops(w, solve_ser, sc(0), sc(1), sc(acb(0, 1)))


def make_panels(z1, ustar, dU, ratio):
    """edges in U = 1/z from 1/z1 down to 1/u*: h = min(dU, ratio * U_end) (the series disc |sigma| <= 2h stays right of U = 0).
    Returns [(U_start, U_end)] in the order of the path (U decreasing)"""
    Ua, Uu = 1 / arb(str(z1)), 1 / arb(str(ustar))
    edges = [Uu]
    while edges[-1] < Ua:
        h = min(float(dU), float(ratio) * float(edges[-1].lower()))
        edges.append(edges[-1] + arb(h))
    edges[-1] = Ua
    edges = edges[::-1]
    return [(edges[k], edges[k + 1]) for k in range(len(edges) - 1)]


def zser_real(ve, L):
    ctx.cap = L
    Ui = acb_series([acb(ve), acb(1)], prec=L).inv()
    return Ui, Ui * Ui


def perturbation_factor(Xi, Psi, K, hb, err, radE, npiece=8):
    """b5_flow.perturbation_factor with the entrywise-to-norm factor NY (it has 7 written in)"""
    ie = arb(0)
    nXm, nPm = arb(0), arb(0)
    for q in range(npiece):
        sa, sb = hb * q / npiece, hb * (q + 1) / npiece
        sg0 = (sa + sb) / 2
        r = arb(((sb - sa) / 2).upper())
        nX = F.mnorm(F.eval_shifted(F.shift_coeffs(Xi, K, sg0), K, r, err))
        nP = F.mnorm(F.eval_shifted(F.shift_coeffs(Psi, K, sg0), K, r, err))
        ie = ie + NY * radE * nX * nP * arb((sb - sa).upper())
        nXm, nPm = max(nXm, nX, key=float), max(nPm, nP, key=float)
    ie = arb(ie.upper())
    return arb((la.exp(ie) - 1).upper()), ie, nXm, nPm


def panel_taylor(Bser, radE, h):
    """b5_labelflow.panel_T_path for any NY. Returns the Taylor coefficients Xi (acb_mat, each NY x NY), the order K, the series
    remainder `tail` (valid for every sigma in [0, h]), epsG, and T = X(h) enclosed with the perturbation factor"""
    hb = arb(h.abs_upper())
    L = len(Bser)
    sgn = 1 if MUT == "sign" else -1
    Am = []
    for m in range(L):
        Mx = acb_mat(NY, NY)
        for i in range(NY):
            for j in range(NY):
                Mx[i, j] = Bser[m][i, j]
        if m == 0:
            for i in range(NY):
                if STIFF[i]:
                    Mx[i, i] = Mx[i, i] + acb(sgn) / 2
        Am.append(Mx)
    beta = [F.mnorm(Mx) for Mx in Am]
    Htot = sum((beta[m] * la.pow_arb(hb, arb(m + 1)) / (m + 1) for m in range(L)), arb(0))
    Xi = [F.ident()]
    Psi = [F.ident()]
    psi = [arb(1)]
    K = 0
    while True:
        k = K
        acc = acb_mat(NY, NY)
        acc2 = acb_mat(NY, NY)
        pacc = arb(0)
        for m in range(0, min(k, L - 1) + 1):
            acc = acc + Xi[k - m] * Am[m]
            acc2 = acc2 + Am[m] * Psi[k - m]
            pacc = pacc + psi[k - m] * beta[m]
        Xi.append(acc * acb(arb(1) / (k + 1)))
        Psi.append(acc2 * acb(-arb(1) / (k + 1)))
        psi.append(pacc / (k + 1))
        K += 1
        if K >= 8:
            part = sum((psi[j] * la.pow_arb(hb, arb(j)) for j in range(K + 1)), arb(0))
            tail = la.exp(Htot) - part
            if tail < arb("1e-22") or K > 400:
                break
    if K > L:
        raise RuntimeError(f"Taylor order K = {K} exceeds the number of series coefficients L = {L}")
    if not tail < arb("1e-12"):
        raise RuntimeError(f"Taylor solution did not converge: int|A| = {float(Htot.upper()):.3g}")
    epsG, _, nX, nP = perturbation_factor(Xi, Psi, K, hb, tail, radE)
    if not epsG < arb("0.1"):
        raise RuntimeError(f"the perturbation of a panel is not small: epsG = {float(epsG.upper()):.3g} (radE = {float(radE.upper()):.3g})")
    return Xi, K, tail, epsG, nX, nP, Htot


def with_rad_cols(Mx, tail, epsG):
    """Mx with the radius tail on every entry (the series remainder, in the infinity norm) and, in column j, epsG times the largest
    modulus of that column: X - X_bar = (G - I) X_bar with ||G - I||_inf <= epsG (b5_flow.perturbation_factor) bounds each entry of
    column j by sum_k |G - I|_ik |X_bar_kj| <= epsG max_k |X_bar_kj|. (b5_flow.with_rad puts epsG ||X_bar||_inf on every entry, which
    the product of many panels amplifies through the huge columns of the slow components)"""
    out = acb_mat(NY, NY)
    for j in range(NY):
        cm = max((up(Mx[i, j]) for i in range(NY)), key=float)
        rr = arb((tail + epsG * cm).upper())
        for i in range(NY):
            out[i, j] = Mx[i, j] + acb(arb(0, rr), arb(0, rr))
    return out


def poly_eval(Xi, K, sig, tail, epsG):
    """sum_k Xi_k sig^k (sig an arb ball inside [0, h]) with the series remainder (valid for every sigma <= h) and the
    perturbation factor epsG, column by column"""
    acc = Xi[K]
    for k in range(K - 1, -1, -1):
        acc = acc * acb(sig) + Xi[k]
    return with_rad_cols(acc, tail, epsG)


def psi_pair(Uv, lam, V, Vi):
    """Psi(z) = diag(I_P, N(z), I_C) and its inverse diag(I_P, V z^Lambda, I_C), z = 1/U, N(z) = (V z^Lambda)^-1: the change of variable
    from the Phi components to the label. In it the transport of a panel is close to the identity on the label block, so the
    product of many panels does not amplify the radii by the gap between |T| and T that the raw product has (the wrapping effect)"""
    lx = la.log(1 / arb(Uv))
    Dm, Dp = acb_mat(NO, NO), acb_mat(NO, NO)
    for j in range(NO):
        Dm[j, j] = la.cexp(-lam[j] * lx)
        Dp[j, j] = la.cexp(lam[j] * lx)
    Nz, Ni = Dm * Vi, V * Dp
    P, Pi = F.ident(), F.ident()
    for i in range(NO):
        for j in range(NO):
            P[NO + i, NO + j] = Nz[i, j]
            Pi[NO + i, NO + j] = Ni[i, j]
    return P, Pi


def blocks(Tm):
    """the blocks of a NY x NY matrix: rows/columns (P, Phi, C)"""
    rP, rF, rC = list(range(NO)), list(range(NO, 2 * NO)), list(range(2 * NO, NY))
    sub = lambda rows, cols: acb_mat([[Tm[i, j] for j in cols] for i in rows])
    return rP, rF, rC, sub


def inorm(Mx):
    return arb(max(sum((up(Mx[i, j]) for j in range(Mx.ncols())), arb(0)).upper() for i in range(Mx.nrows())))


def power_diag(lam, x):
    """diag(x^lambda_j) for an arb ball x > 0 (exp(lambda log x), through la)"""
    D = acb_mat(NO, NO)
    lx = la.log(x)
    for j in range(NO):
        D[j, j] = la.cexp(lam[j] * lx)
    return D


def run(rep, rep_t, ustar, z1, g, vl, dU, ratio, Lser, rY, pp, piece, verbose=True):
    """the transport and the label data; panels from u* down"""
    t0 = time.time()
    V, Vi, lam = vl["V"], vl["Vi"], vl["lam"]
    ctx.prec = PREC
    dp = BB.derived_polys(rep)
    ctx.prec = PREC
    dp_t = BB.derived_polys(rep_t)
    ctx.prec = PREC
    ob = BB.acb_ops(rep["w"])
    rep0 = F.tube_free(rep)
    so = series_ops(rep["w"], Lser)
    rYa = arb(rY)
    RPV = RP_STR
    panels = make_panels(z1, ustar, dU, ratio)
    nP = len(panels)
    Nu = power_diag(lam, arb(str(ustar)))
    Us = acb_mat(NO, NO)
    for j in range(NO):
        Us[j, j] = 1 / Nu[j, j]
    S = F.ident()                                            # Omega(u*) T(u* <- start of the panel after the one in hand) Omega(start)^-1: S~
    stats = dict(maxK=0, maxH=arb(0), maxeps=arb(0), maxtube=arb(0), maxtail=arb(0), minRc=1e9, domratio=arb(0))
    sup = dict(Theta=arb(0), Xi=arb(0), wP=arb(0))
    argsup = dict(Theta=None, Xi=None, wP=None)
    npieces = 0
    plog = []                                                # per piece: s range and the raw Theta ball V Theta V^-1 (mid, radius)
    for kk in range(nP - 1, -1, -1):
        Us_, Ue_ = panels[kk]
        h = arb(abs(Us_ - Ue_).upper())
        ve = Ue_
        half = arb(h.upper() / 2)
        zsg = 1 / (acb(ve + arb(half.mid(), half.upper())) + (acb(0, 1e-3) if MUT == "pathout" else acb(0)))
        if not F.in_domain_point(zsg, RPV):
            raise RuntimeError(f"panel {kk}: the segment z in [{float((1 / (ve + h)).lower()):.6f}, {float((1 / ve).upper()):.6f}] is not "
                               f"inside lemma S's domain D = {{1/z in U0 + K}} (r_p = {RPV})")
        stats["domratio"] = max(stats["domratio"], F.domain_U0(RPV) / ve, key=float)
        Rc = 2 * h
        if not ve - Rc > 0:
            raise RuntimeError(f"panel {kk}: the series disc reaches U = 0")
        zmax = arb((1 / (ve - Rc)).upper())
        zser_, dzser_ = zser_real(ve, Lser)
        Aser, _ = F.A_series(rep, dp, so, zser_, Lser)
        Bser = F.B_coeffs(Aser, dzser_, Lser)
        if MUT == "dropP":
            for m in range(Lser):
                for j in range(NO):
                    Bser[m][j, NO + j] = acb(0)
        rb = acb(arb(0, Rc.upper()), arb(0, Rc.upper()))
        zd = 1 / (acb(ve) + rb)
        qd = BB.cell_inner(rep0, dp, zd, zmax, arb(0))
        Ad, _ = F.build_A(ob, qd)
        Bd = Ad * (zd * zd)
        Mmax_N = max((up(Bd[i, j]) for i in range(NY) for j in range(NY)), key=float)
        ratio_ = h / Rc
        tail_abs = Mmax_N * ratio_ ** int(Lser) / (1 - ratio_)
        zmaxp = arb((1 / ve).upper())
        zp_ = 1 / (acb(ve) + acb(arb(h.upper() / 2, h.upper() / 2)))
        qp = BB.cell_inner(rep0, dp, zp_, zmaxp, rYa)
        Ap, _ = F.build_A(ob, qp)
        Bp = Ap * (zp_ * zp_)
        Mmax_p = max((up(Bp[i, j]) for i in range(NY) for j in range(NY)), key=float)
        q0 = BB.cell_inner(rep_t, dp_t, 1 / acb(ve), zmaxp, arb(0))
        rads = [arb(max(v.real.rad(), v.imag.rad())) for d in (q0["P"], q0["Pt"], q0["C"], q0["Ct"]) for v in d.values()]
        t_ = max(rads, key=float) / rYa
        if not t_ < arb("0.5"):
            raise RuntimeError("tube radius not small against the polydisc radius")
        rr_tube = Mmax_p * (sum(rads, arb(0)) / rYa / (1 - t_))
        ctx.prec = pp
        Xi, K, tail, epsG, nX_, nP_, Htot = panel_taylor(Bser, arb((rr_tube + tail_abs).upper()), h)
        T = poly_eval(Xi, K, h, tail, epsG)
        ctx.prec = PREC
        stats["maxK"] = max(stats["maxK"], K)
        stats["maxH"], stats["maxeps"] = max(stats["maxH"], Htot, key=float), max(stats["maxeps"], epsG, key=float)
        stats["maxtube"], stats["maxtail"] = max(stats["maxtube"], rr_tube, key=float), max(stats["maxtail"], tail_abs, key=float)
        stats["minRc"] = min(stats["minRc"], float((Rc / h).lower()))
        # the kernels on the pieces of this panel: s at distance sigma in [sa, sb] from the end U = ve
        npc = max(1, int(math.ceil(float(h.upper()) / piece)))
        for q in range(npc):
            sa, sb = h * q / npc, h * (q + 1) / npc
            sig = arb(((sa + sb) / 2).mid(), ((sb - sa) / 2).upper() + ((sa + sb) / 2).rad())
            if MUT == "sigma":
                sig = arb(sb.mid())                           # the end point only: not a bound over the piece
            Xs = poly_eval(Xi, K, sig, tail, epsG)
            Us_sig = ve + sig
            s_ball = 1 / Us_sig
            Psi_e, _ = psi_pair(ve, lam, V, Vi)
            _, Psi_si = psi_pair(Us_sig, lam, V, Vi)
            SX = S * (Psi_e * Xs * Psi_si)                           # S^ X^(sigma) = Psi(u*) S X(sigma) Psi(s)^-1
            rP, rF, rC, sub = blocks(SX)
            Theta, Xic, wP = sub(rF, rF), sub(rF, rC), sub(rF, rP)   # N(u*) T_PhiPhi V s^Lambda, N(u*) T_PhiC, N(u*) T_PhiP
            rawT = V * Theta * Vi
            plog.append((float(s_ball.lower()), float(s_ball.upper()),
                         np.array([[complex(float(rawT[i, j].real.mid()), float(rawT[i, j].imag.mid())) for j in range(NO)] for i in range(NO)]),
                         float(max(max(rawT[i, j].real.rad(), rawT[i, j].imag.rad()) for i in range(NO) for j in range(NO)))))
            for key, Mx in (("Theta", Theta), ("Xi", Xic), ("wP", wP)):
                nv = inorm(Mx)
                if nv > sup[key]:
                    sup[key], argsup[key] = nv, float(s_ball.mid())
            npieces += 1
        Psi_e, _ = psi_pair(ve, lam, V, Vi)
        _, Psi_si = psi_pair(ve + h, lam, V, Vi)
        S = S * (Psi_e * T * Psi_si)
        if "trace" in OPTS and (nP - 1 - kk) % int(OPTS["trace"]) == 0:
            relr = lambda Mx, rows, cols: max(float(max(Mx[i, j].real.rad(), Mx[i, j].imag.rad()) / max(abs(Mx[i, j]).mid(), arb("1e-300")))
                                              for i in rows for j in cols)
            rP_, rF_, rC_ = list(range(NO)), list(range(NO, 2 * NO)), list(range(2 * NO, NY))
            print(f"   trace panel {kk}: relative radius of S: FF {relr(S, rF_, rF_):.2e} FP {relr(S, rF_, rP_):.2e} FC {relr(S, rF_, rC_):.2e} "
                  f"PF {relr(S, rP_, rF_):.2e}; |S_FF| {float(inorm(S.transpose()).upper()):.2e}; T radius {float(max(T[i, j].real.rad() for i in range(NY) for j in range(NY))):.2e}"
                  f"; piece Theta radius {plog[-1][3]:.2e}", flush=True)
        if verbose and (nP - 1 - kk) % 20 == 0:
            print(f"panel {kk}/{nP}  U = {float(ve.mid()):.1f}  h = {float(h.upper()):.2f}  K = {K}  epsG = {float(epsG.upper()):.1e}  "
                  f"int|A| = {float(Htot.upper()):.1f}  tube {float(rr_tube.upper()):.1e}  sup Theta so far {float(sup['Theta'].upper()):.4f}"
                  f"  [{time.time() - t0:.0f} s]", flush=True)
    Tfull = S
    rP, rF, rC, sub = blocks(Tfull)
    z1a = arb(str(z1))
    Zs = power_diag(lam, z1a)
    TFF, TFP, TFC = sub(rF, rF), sub(rF, rP), sub(rF, rC)
    # S^ = Psi(u*) T(u* <- z1) Psi(z1)^-1: its Phi block is N(u*) T_PhiPhi V z1^Lambda = H1 (zero slow start); the Phi rows of its P and C
    # columns are N(u*) T_PhiP and N(u*) T_PhiC; the fast-type start u_P = z1 u_Phi adds z1 N(u*) T_PhiP V z1^Lambda
    SFF, SFP, SFC = sub(rF, rF), sub(rF, rP), sub(rF, rC)
    H1 = SFF
    IR = SFF + SFP * acb(z1a) * V * Zs
    TFP, TFC, TFF = SFP, SFC, SFF
    return dict(plog=plog, IR=IR, H1=H1, Nmat=None, TFC=TFC, TFP=TFP, Tfull=Tfull, sup=sup, argsup=argsup, stats=stats, npanels=nP, npieces=npieces,
                sec=time.time() - t0)


def raw_of(IR, V, Vi):
    """V (I + R~) V^-1: the label matrix in the raw coordinates, independent of V's scaling"""
    return V * IR * Vi


def mid_c(x):
    return complex(float(x.real.mid()), float(x.imag.mid()))


def main():
    t00 = time.time()
    global RP_STR
    ustar = OPTS.get("ustar", "0.0045")
    z1 = OPTS.get("z1", "1e-4")
    box = OPTS.get("box", "0")
    rp = OPTS.get("rp", "0.141" if M == 1 else "0.110")
    RP_STR = rp
    ctx.prec = PREC
    try:
        rep = make_rep(rp, box)
        rep_t = rep if (M > 1 and box == "0") else make_rep(rp, "0" if M > 1 else "1e-30,1e-30")
        if "tubefac" in OPTS:                                # the tube's size x F on the real points of the panels (a measurement of its share)
            rep_t = dict(rep_t)
            rep_t["eta"] = {k_: (v_[0] * arb(OPTS["tubefac"]), v_[1]) for k_, v_ in rep_t["eta"].items()}
        if not (rep["ok"] and rep_t["ok"]):
            raise RuntimeError("lemma S does not close")
        ctx.prec = PREC
        dp = BB.derived_polys(rep)
        ctx.prec = PREC
        g, vl = groenwall(rep, dp, z1, int(OPTS.get("ncell", "60")))
        print(f"Groenwall on (0, {z1}]: eps_L = {float(g['epsL'].upper()):.5f}, sP = {float(g['sP'].upper()):.3e}, sC = {float(g['sC'].upper()):.3e}; "
              f"delta = {float(g['delta'].upper()):.4g}, mu in [{float(g['mu_lo'].lower()):.5f}, {float(g['mu_hi'].upper()):.5f}], "
              f"least eigenvalue gap >= {float(g['gap'].lower()):.4g}, ||V|| = {float(g['V_norm'].upper()):.4f}, "
              f"||V^-1|| = {float(g['Vinv_norm'].upper()):.4f}  [{g['sec']:.0f} s]", flush=True)
        res = run(rep, rep_t, ustar, z1, g, vl, float(OPTS.get("dU", "6")), float(OPTS.get("ratio", "0.6")), int(OPTS.get("L", "100")),
                  OPTS.get("rY", "0.2"), int(OPTS.get("pp", "640")), float(OPTS.get("piece", "0.25")))
    except (RuntimeError, ValueError) as ex:
        print(f"FAIL: {ex}")
        print(f"MUTATION {MUT}: caught (exit 1)" if MUT else "run refused")
        return 1
    ctx.prec = PREC
    V, Vi = vl["V"], vl["Vi"]
    IR = res["IR"]
    I_N = acb_mat([[1 if i == j else 0 for j in range(NO)] for i in range(NO)])
    nR = inorm(IR - I_N)
    IRinv = IR.inv()
    ninv = inorm(IRinv)
    inv_ok = bool(all(IRinv[i, j].real.is_finite() for i in range(NO) for j in range(NO)))
    s_vec = [g["sP"]] * NO + [g["sC"]] * NE
    sl = lambda Mx: Mx            # noqa: E731
    H1 = res["H1"]
    nH1m, nH1 = inorm(H1 - I_N), inorm(H1)
    # H2 s: the label of the flow from the slow components of the start (b5_labelflow.label_blocks, H2 = N(u*) T_Phi,(P,C) in eigen coordinates)
    TFP, TFC = res["TFP"], res["TFC"]
    H2P, H2C = TFP, TFC                                      # already N(u*) T_PhiP and N(u*) T_PhiC
    nH2s = arb(max((sum((up(H2P[i, j]) * g["sP"] for j in range(NO)), arb(0)) + sum((up(H2C[i, j]) * g["sC"] for j in range(NE)), arb(0))).upper()
                   for i in range(NO)))
    eps1 = g["epsL"]
    eps_flow = nH1m + nH1 * eps1 + nH2s
    eL = float(eps1.upper())
    # the total label of a solution from 0: (I + R_flow)(I + E), ||E|| <= eps_L
    inv_tot = ninv / (1 - eps1) if eps1 < 1 else None
    out = dict(M=M, ustar=ustar, z1=z1, box=box, rp=rp, dU=OPTS.get("dU", "6"), piece=OPTS.get("piece", "0.25"), L=int(OPTS.get("L", "100")),
               rY=OPTS.get("rY", "0.2"), pp=int(OPTS.get("pp", "640")), mutate=MUT,
               eps_L=eL, sP=float(g["sP"].upper()), sC=float(g["sC"].upper()), delta=float(g["delta"].upper()),
               mu_lo=float(g["mu_lo"].lower()), mu_hi=float(g["mu_hi"].upper()), eig_gap=float(g["gap"].lower()),
               V_norm=float(g["V_norm"].upper()), Vinv_norm=float(g["Vinv_norm"].upper()),
               coef_sup={k: float(v.upper()) for k, v in g["worst"].items()},
               lam=[[l.real.str(15), l.imag.str(15)] for l in vl["lam"]],
               norm_R=float(nR.upper()), norm_IR_inv=float(ninv.upper()), IRinv_finite=inv_ok,
               norm_IR_inv_with_eps_L=(float(inv_tot.upper()) if inv_tot is not None else None),
               H1m_norm=float(nH1m.upper()), H1_norm=float(nH1.upper()), H2s=float(nH2s.upper()), eps_flow=float(eps_flow.upper()),
               Sigma=float(res["sup"]["Theta"].upper()), Sigma_at_s=res["argsup"]["Theta"],
               sup_Xi=float(res["sup"]["Xi"].upper()), sup_Xi_at_s=res["argsup"]["Xi"],
               sup_wP=float(res["sup"]["wP"].upper()), sup_wP_at_s=res["argsup"]["wP"],
               panels=res["npanels"], pieces=res["npieces"], maxK=res["stats"]["maxK"], max_int_A=float(res["stats"]["maxH"].upper()),
               max_epsG=float(res["stats"]["maxeps"].upper()), max_tube=float(res["stats"]["maxtube"].upper()),
               max_tail=float(res["stats"]["maxtail"].upper()), min_Rc_over_h=res["stats"]["minRc"],
               domain_ratio_max=float(res["stats"]["domratio"].upper()), flint=FLINT_VERSION,
               time_utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()), sec=round(time.time() - t00, 1))
    out["IR_mid"] = [[[float(IR[i, j].real.mid()), float(IR[i, j].imag.mid())] for j in range(NO)] for i in range(NO)]
    out["IR_rad"] = [[float(max(IR[i, j].real.rad(), IR[i, j].imag.rad())) for j in range(NO)] for i in range(NO)]
    raw = raw_of(IR, V, Vi)
    out["raw_mid"] = [[[float(raw[i, j].real.mid()), float(raw[i, j].imag.mid())] for j in range(NO)] for i in range(NO)]
    out["raw_rad"] = [[float(max(raw[i, j].real.rad(), raw[i, j].imag.rad())) for j in range(NO)] for i in range(NO)]
    H1mid = [[complex(float(H1[i, j].real.mid()), float(H1[i, j].imag.mid())) - (1 if i == j else 0) for j in range(NO)] for i in range(NO)]
    out["H1m_mid_norm"] = max(sum(abs(z) for z in row) for row in H1mid)
    out["V_mid"] = [[[float(V[i, j].real.mid()), float(V[i, j].imag.mid())] for j in range(NO)] for i in range(NO)]
    print(f"flow {z1} -> {ustar}: {res['npanels']} panels, {res['npieces']} pieces, max K {out['maxK']}, max int|A| {out['max_int_A']:.1f}, "
          f"max epsG {out['max_epsG']:.1e}, tube <= {out['max_tube']:.1e}, tail <= {out['max_tail']:.1e}, min Rc/h {out['min_Rc_over_h']:.2f}")
    print(f"||R~|| <= {out['norm_R']:.6f}, ||(I+R~)^-1|| <= {out['norm_IR_inv']:.6f} (with eps_L: {out['norm_IR_inv_with_eps_L']}), "
          f"Sigma = sup ||Theta|| <= {out['Sigma']:.6f} (at s = {out['Sigma_at_s']:.3e}), sup ||Xi|| <= {out['sup_Xi']:.4e}, "
          f"sup ||w_P|| <= {out['sup_wP']:.4e}; ||H1 - I|| = {out['H1m_norm']:.5f}, ||H2 s|| = {out['H2s']:.3e}, eps_flow = {out['eps_flow']:.5f}  "
          f"[{out['sec']} s]", flush=True)
    ok = inv_ok                                              # I + R~ invertible over the box (no ||R~|| < 1 needed: rho uses the inverse)
    ok &= compare(out, res["plog"])
    ok &= control(out)
    if "json" in OPTS:
        json.dump(out, open(OPTS["json"], "w"), indent=1)
    if MUT:
        print(f"MUTATION {MUT}: a check must FAIL: {'caught (exit 1)' if not ok else 'NOT caught'}")
        return 1 if not ok else 3
    print("checks: PASS" if ok else "checks: FAIL")
    return 0 if ok else 1


def compare(out, plog=None):
    """the double-precision I + R~ of j1_flow_M3.py (key IR_<z1> in an adj_*.npz) lies in the balls, in the raw coordinates"""
    if "compare" not in OPTS:
        return True
    d = np.load(OPTS["compare"])
    z1f = float(out["z1"])
    sv = sys.argv
    sys.argv = [sv[0], f"--M={M}"]
    import n0_inner as NI
    sys.argv = sv
    _, lam_d, Vd, Vdi = NI.transport()
    Vd, Vdi = np.array(Vd), np.array(Vdi)
    key = f"IR_{z1f:g}"
    if key in d.files:
        IRd = d[key]
    else:
        # the stored kernels on the grid of s: Theta(s) = N(u*) T_PhiPhi V s^Lambda, w_P(s) = N(u*) T_PhiP;
        # I + R~(z1) = Theta(z1) + z1 w_P(z1) V z1^Lambda
        j = int(np.argmin(np.abs(d["grid"] - z1f)))
        if abs(d["grid"][j] - z1f) > 1e-12 * z1f:
            print(f"compare: z1 = {z1f!r} is neither a stored start nor a grid point (nearest {d['grid'][j]!r})")
            return False
        key = f"grid[{j}] = {d['grid'][j]!r}"
        IRd = d["Theta"][j] + z1f * d["wP"][j] @ (Vd * np.array([NI.zpow(z1f, l) for l in lam_d])[None, :])
    raw_d = Vd @ IRd @ Vdi
    raw = np.array([[complex(*c) for c in row] for row in out["raw_mid"]])
    rad = np.array(out["raw_rad"])
    diff = np.abs(raw - raw_d)
    excess = float(np.max(diff - rad))
    ok = excess < 1e-7 and float(np.max(diff)) < 1e-4
    # the kernel on the grid of s: Theta(s_j) of the stored kernels lies in the piece ball that holds s_j (raw coordinates)
    worst_t, ngrid, miss = -1.0, 0, 0
    if plog:
        Tg = d["Theta"]
        for j, sj in enumerate(d["grid"]):
            if sj < z1f or sj > float(out["ustar"]):
                continue
            hit = [p for p in plog if p[0] <= sj <= p[1]]
            if not hit:
                miss += 1
                continue
            rawg = Vd @ Tg[j] @ Vdi
            ex = min(float(np.max(np.abs(p[2] - rawg))) - p[3] for p in hit)
            worst_t = max(worst_t, ex)
            ngrid += 1
    t_ok = (worst_t < 2e-7) and miss == 0 if plog else True
    if plog:
        print(f"compare: stored Theta(s_j) in the piece balls at {ngrid} grid points (raw coordinates): largest excess of the distance over the "
              f"ball radius {worst_t:.3e}, grid points without a piece {miss}: {'PASS' if t_ok else 'FAIL'} (bar 2e-7)")
    print(f"compare: double-precision I + R~ (raw coordinates, {key} of {os.path.basename(OPTS['compare'])}): largest entry difference "
          f"{float(np.max(diff)):.3e}, largest ball radius {float(np.max(rad)):.3e}, excess over the radius {excess:.3e}: "
          f"{'PASS' if ok else 'FAIL'} (bars: excess < 1e-7 and difference < 1e-4: the double flow is a finite-difference integration)")
    return bool(ok and t_ok)


def control(out):
    """M = 1: the stored b5_labelflow record. (a) the Groenwall start: eps_L, sP, sC to 1e-3 (the record's V and cell sups are over the
    box K of 2e-6, ours at the flow's box); (b) the raw label matrices overlap entry by entry (the distance of the centres within the
    sum of the radii); (c) the centre of ||H1 - I|| (the record's from its H1_mid) to 1e-3. The record's ||H1 - I|| = 0.0657 is the bound of a
    ball whose raw radius is 4.5e-3 (the entrywise product of 316 panel balls wraps); ours is 2e-4, with the same centre"""
    if "control" not in OPTS:
        return True
    rec = json.load(open(OPTS["control"]))["flow_record"]
    ok = True
    for k_o, k_r in (("eps_L", "eps1"), ("sP", "sP"), ("sC", "sC")):
        a, b = out[k_o], rec[k_r]
        rel = abs(a - b) / max(abs(b), 1e-300)
        print(f"control {k_o}: ours {a:.8g}, record {k_r} {b:.8g}, relative {rel:.2e}")
        ok &= rel < 1e-3
    mo = np.array([[complex(*c) for c in row] for row in out["raw_mid"]])
    mr = np.array([[complex(*c) for c in row] for row in rec["raw_label_mid"]])
    ro, rr = np.array(out["raw_rad"]), np.array(rec["raw_label_rad"])
    gap = np.abs(mo - mr) - (ro + rr)
    ov = bool(np.all(gap <= 0))
    print(f"control raw label matrix: centres differ by up to {float(np.max(np.abs(mo - mr))):.2e}, radii ours {float(np.max(ro)):.2e}, record "
          f"{float(np.max(rr)):.2e}; the balls overlap in every entry: {ov}")
    ok &= ov
    h1r = np.array([[complex(*c) for c in row] for row in rec["H1_mid"]])
    nr = float(np.max(np.sum(np.abs(h1r - np.eye(NO)), axis=1)))
    rel = abs(out["H1m_mid_norm"] - nr) / nr
    print(f"control ||H1 - I|| of the centres: ours {out['H1m_mid_norm']:.7g}, record {nr:.7g}, relative {rel:.2e}; the bounds: ours {out['H1m_norm']:.5f}, "
          f"record {rec['H1m_norm']:.5f} (the record's ball is wider)")
    ok &= rel < 1e-3
    return bool(ok)


def cmd_close():
    """Part 2: the closing constant rho of J1_flow_M3.md 1 with the enclosed label data of the flow records (--flows=a.json,b.json) and
    the enclosed sups of lemma L on (0, u*] in place of the double values; the rest of the inputs are those of j1_flow_M3.py (sampled
    or assumed: its epsG file times --cal, vt_lip, x_B5, the J-arc record, the pad). The label data of a record:
      R_tot = (I + R_flow)(I + E), ||E|| <= eps_L (Groenwall on (0, z1]):  ||R~|| <= ||R_flow|| + eps_L (1 + ||R_flow||),
      ||(I + R~)^-1|| <= ||(I + R_flow)^-1|| / (1 - eps_L),
      Sigma = max(sup over [z1, u*] of ||Theta||, (1 + eps_L) ||H1|| + ||H2 s||)   (s < z1 by lemma L: the flow from s to z1 with zero
      slow start is V z1^Lambda (I + E') plus its slow components, ||E'|| <= eps_L, taken from the Groenwall bound: *assumed* for
      a zero slow start, not rechecked)."""
    flows = OPTS["flows"].split(",")
    lnns = [float(x) for x in OPTS.get("lnn", "82,89,100").split(",")]
    pad = float(OPTS.get("pad", "1e-12"))
    cal = float(OPTS.get("cal", "1"))
    sv = sys.argv
    sys.argv = [sv[0], f"--M={M}"]
    import j1_flow_M3 as JF
    sys.argv = sv
    Gs = json.load(open(OPTS["epsG"]))["G_sector"] * cal
    jarc = json.load(open(os.path.join(HERE, "b8m3_lcj_arc_M3_L20.json")))
    global RP_STR
    RP_STR = OPTS.get("rp", "0.110")
    ctx.prec = PREC
    rep = make_rep(RP_STR, "0")
    dp = BB.derived_polys(rep)
    ctx.prec = PREC
    rows = []
    for fl in flows:
        f = json.load(open(fl))
        u = float(f["ustar"])
        repf, dpf = rep, dp
        if str(f["box"]) != "0":                                     # the sups of lemma L over the same box as the flow
            repf = make_rep(RP_STR, str(f["box"]))
            dpf = BB.derived_polys(repf)
            ctx.prec = PREC
        g, _ = groenwall(repf, dpf, f["ustar"], int(OPTS.get("ncell", "60")))
        c = JF.sampled_consts(u)
        up_ = lambda a: float(a.upper())
        enc = dict(delta=up_(g["delta"]), mu_lo=float(g["mu_lo"].lower()), mu_hi=float(g["mu_hi"].upper()), nV=up_(g["V_norm"]),
                   nVi=up_(g["Vinv_norm"]), G_L=up_(g["int_g"]), gF=up_(g["worst"]["gF"]), gP=up_(g["worst"]["gP"]),
                   gC=up_(g["worst"]["gC"]), kP=up_(g["worst"]["kP"]), kC=up_(g["worst"]["kC"]))
        enc["kV"] = enc["nV"] * enc["nVi"]
        sampled = {k: c[k] for k in enc}
        c.update(enc)
        c = JF.finish_consts(c, Gs)
        e = f["eps_L"]
        Rf, invf = f["norm_R"], f["norm_IR_inv"]
        Sig = max(f["Sigma"], (1 + e) * f["H1_norm"] + f["H2s"])
        kern = dict(Sigma=lambda s, S_=Sig: S_ + 0 * np.asarray(s, float), S_theta=Sig, r=Rf + e * (1 + Rf), inv_norm=invf / (1 - e))
        print(f"u* = {u}, flow from z1 = {f['z1']}, box {f['box']}: eps_L = {e:.4f}, ||R~|| <= {kern['r']:.5f} (flow {Rf:.5f}), ||(I+R~)^-1|| <= "
              f"{kern['inv_norm']:.5f} (flow {invf:.5f}), Sigma <= {Sig:.5f} (flow {f['Sigma']:.5f}, below z1 {(1 + e) * f['H1_norm'] + f['H2s']:.5f})")
        print("   enclosed (upper) against sampled: " + ", ".join(f"{k} {enc[k]:.5g} ({sampled[k]:.5g})" for k in enc))
        for L in lnns:
            r = JF.closing(c, L, kern, pad=pad, jarc=jarc)
            gw = JF.closing(c, L, kern, pad=pad, jarc=jarc, groen=True)
            rows.append(dict(ustar=u, lnn=L, cal=cal, G=r["G"], G1=r["Gi"][0], G2=r["Gi"][1], G5=r["Gi"][4], d=r["d"], I=r["I"],
                             r_tot=r["r_tot"], rho=r["rho"], groenwall=gw["r_tot"], ok=bool(r["rho"] < 1)))
            print(f"   ln n {L:6.2f}  G1 {r['Gi'][0]:.2e}  G5 {r['Gi'][4]:.2e}  d {r['d']:.2e}  e^G {float(la.exp(arb(r['G'])).mid()):.3f}  I {r['I']:.3e}  "
                  f"r_tot {r['r_tot']:.5f}  rho {r['rho']:.3e}  Groenwall {gw['r_tot']:.4f}")
        lo = None
        for L in np.arange(40.0, 160.0, 0.25):
            if JF.closing(c, float(L), kern, pad=pad, jarc=jarc)["rho"] < 1:
                lo = float(L)
                break
        rows.append(dict(ustar=u, cal=cal, smallest_lnn_H5=lo))
        print(f"   smallest ln n with rho < 1 (step 0.25, H5 alone, pad {pad:g}, cal {cal:g}): {lo}")
    if "json" in OPTS:
        json.dump(dict(rows=rows, flows=flows, cal=cal, pad=pad), open(OPTS["json"], "w"), indent=1)
    return 0


RP_STR = "0.110"

if __name__ == "__main__":
    sys.exit(cmd_close() if POS and POS[0] == "close" else main())
