#!/usr/bin/env python3
"""J-arc, second implementation of Gamma (proof/J_arc.md 3; the first is b8m_lcj.build_dq through b8m3_lcj.py / jarc_cert.py).

Written from the formulas of proof/B_chain.md 14 and proof/B8_constants.md 1.2 and 4, before build_dq was read. No bound algebra: the
reduced vector field (V, S, beta, c) of B8_constants.md 1.2 is written again here with python-flint matrices (not b8m_model.py), its
Jacobian is taken by central differences at 800 bits at the series Z^K, and the secant coefficients of B_chain 14 are read off as
operator l1 norms (largest column sum) of the blocks of
    G     = Lambda^-1 (x S'(Z) - x S^K') - R_S                         (G = G1 + G2 of the bounded form; Lemma R (I2) with zero defect)
    g^    = x R^_b' + (n-1) R^_b,  R^_b = R_b - q R_S                  (I3 with zero defect: F_b - q F_S - x q' R_S + (n-1) R^_b)
    F_c   = x c' - x c^K'  = [c beta] - x c^K'                         (I4)
with respect to U = (R_V, R_S, R^_b, R_c), Z = Z^K + (R_V, R_S, R^_b + q R_S, R_c), q = l ((n-1) I + Lambda)^-1. The cancellation of the
O(n) parts of g^ (Lambda and q enter it) is the check that Lambda, q and l are transcribed right (`cancel`). Gamma is then
    Gamma_{V,S} = 2 ||Omega|| n/(n-1),  Gamma_{S,j} = (1 + hH)/(1/2 - hH) sup(l_G,j s_j) + e_j s_j(x1),
    Gamma_{c,j} = 2n/(n-1) sup(l_Fc,j s_j),  Gamma_{b,j} = n/(n-1) sup(l_g,j s_j/(n s_b)),   e_j as b8m_lcj (B_chain 14 and J1_lemma 2.1),
with sups over a grid of x on (1.026, x1] (bands Na, Nb, F; L is the cert's alone: D has a pole at x = 1 and the bounded form needs
the box), parameters at the box centre and 8 random points of the box. These are sampled values, so they are LOWER estimates of the
sups the certificate bounds.

Stated before the run (the task forecast, 01:11 UTC, kept in REPORT.md): for the four entries of Gamma above 1, (V,S), (b,V), (b,S), (b,c),
    cert / 20 <= check <= cert;  every other entry: check <= cert only;  Gamma_{V,S}: equal to 1e-9 (a closed formula).
The last was missed: the sup of |omega| over the box is its corner and the certificate's ball is the circumscribed disc, so it is compared to
1e-5 below and agrees to 1e-6. A 1e-45 slack on `check <= cert` covers the central differences' noise on a structural zero.

Shares with the certificate: python-flint; b8m_formal.formal (the series Z^K, K = 4; its residual under THIS script's field is printed as
`resid`), b8m3_cert.CENTRE and radii and b8m_formal.params (the parameter box), and the shapes rho = (1 + x)^2/n of b8_alg's boxes (a first
version used x^2/n and disagreed with the certificate on Gamma_{b,S} until that was found). No Lemma LC record is read.
Does not share: the bound algebra, atoms, build_dq, the band sups, the arb ball algebra; b8m_model is imported by `selftest` only, as a comparison.

    python3 jarc_check.py --M=3 --L0=82 [--box=uniq|m1:2e-6|B] [--cert=jarc_M3_L82.json] [--json=out.json] [--ngrid=24] [--mutate=NAME]
    python3 jarc_check.py selftest         the field against b8m_model.reduced_rhs (mpmath), `--mutate=sign` fails
    mutations (exit 1): sign (Omega's sign in the field: selftest and `resid`), nocancel (q = 0: g^ keeps its O(n) part), lowcert
    (the certificate's Gamma lowered 1000 times before the comparison)
Exit 0 only if the comparison holds. Needs python-flint 0.9.0 and, for selftest, mpmath.
"""
import json
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate", "")
sys.argv = [sys.argv[0]]
from flint import acb, acb_mat, arb, ctx   # noqa: E402

PREC = 800
ctx.prec = PREC
K = 4
COMPS = ("V", "S", "b", "c")


def harm(M):
    return [m for m in range(-M, M + 1) if m % 2], [k for k in range(-(M + 1), M + 2) if k % 2 == 0]


def pr(a, b, keep):
    """projected product of harmonic dicts onto the indices of keep"""
    out = {k: acb(0) for k in keep}
    for i, u in a.items():
        for j, v in b.items():
            if i + j in out:
                out[i + j] += u * v
    return out


def mmat(g, rows, cols):
    return acb_mat(len(rows), len(cols), [g.get(r - c, acb(0)) for r in rows for c in cols])


def vec(d, idx):
    return acb_mat(len(idx), 1, [d[i] for i in idx])


def unvec(m, idx):
    return {i: m[k, 0] for k, i in enumerate(idx)}


def ident(n):
    return acb_mat(n, n, [acb(1) if i == j else acb(0) for i in range(n) for j in range(n)])


def field(Z, x, n, om, M, parts=False):
    """x times the derivatives of (V, S, beta, c): B8_constants.md 1.2; parts: also (Lambda, D, A, Bb, C^-1)"""
    O, E = harm(M)
    V, S, be, c = Z["V"], Z["S"], Z["be"], Z["c"]
    sg = -1 if MUT == "sign" else 1
    Cm = mmat(c, O, O)
    Ci = Cm.inv()
    bc = pr(c, be, E)
    Bb = mmat(bc, O, O)
    Om = acb_mat(len(O), len(O), [acb(0, sg * mu) * om if i == j else acb(0) for i, mu in enumerate(O) for j in range(len(O))])
    I = ident(len(O))
    Bm = I - Bb * Ci + Cm * Om * Ci
    A = (n - 1) * Cm * Cm + Cm * Bb - x * x * Om - x * x * Bm
    D = x * x * I - Cm * Cm
    Sv, Vv = vec(S, O), vec(V, O)
    FS = D.solve(A * Sv - x * x * (Bm * Vv))
    FV = Om * Sv
    Dl = unvec(x * (Ci * (Vv + Sv)), O)
    SS, DD = pr(S, S, E), pr(Dl, Dl, E)
    H = {k: (SS[k] + DD[k]) / 2 for k in E}
    bb, bH = pr(be, be, E), pr(be, H, E)
    eps = 1 / n
    FB = {k: -(n - 1) * be[k] - bb[k] + (1 - eps) * H[k] + eps * bH[k] for k in E}
    out = dict(V=unvec(FV, O), S=unvec(FS, O), be=FB, c=bc)
    if parts:
        return out, dict(Lam=D.solve(A), D=D, A=A, Bb=Bb, Ci=Ci, Om=Om, Dl=Dl)
    return out


def ser_eval(ser, x, n, M):
    O, E = harm(M)
    eps = 1 / n
    out = {}
    for name, keys in (("V", O), ("S", O), ("be", E), ("c", E)):
        out[name] = {k: sum((ser[name][j][k](x) * eps ** j for j in range(K + 1)), acb(0)) for k in keys}
    return out


def ser_dx(ser, x, n, M):
    O, E = harm(M)
    eps = 1 / n
    out = {}
    for name, keys in (("V", O), ("S", O), ("be", E), ("c", E)):
        out[name] = {k: sum((ser[name][j][k].derivative()(x) * eps ** j for j in range(K + 1)), acb(0)) for k in keys}
    return out


def flat(Z, M):
    O, E = harm(M)
    return [Z[nm][k] for nm, ks in (("V", O), ("S", O), ("be", E), ("c", E)) for k in ks]


def unflat(v, M):
    O, E = harm(M)
    Z, i = {}, 0
    for nm, ks in (("V", O), ("S", O), ("be", E), ("c", E)):
        Z[nm] = {k: v[i + t] for t, k in enumerate(ks)}
        i += len(ks)
    return Z


def jac(f, v, h):
    """central differences of f: list -> list of acb, in each coordinate (the functions are holomorphic)"""
    cols = []
    for i in range(len(v)):
        vp, vm = list(v), list(v)
        vp[i] = v[i] + h
        vm[i] = v[i] - h
        fp, fm = f(vp), f(vm)
        cols.append([(a - b) / (2 * h) for a, b in zip(fp, fm)])
    return cols      # cols[i][r]


def qmat(Zk, x, n, M):
    """q = l ((n-1) I + Lambda)^-1, E x O (B8_constants.md 4)"""
    O, E = harm(M)
    eps = 1 / n
    _, P = field(Zk, x, n, ser_om[0], M, parts=True)
    Lam, Ci = P["Lam"], P["Ci"]
    Dt = P["Dl"]                                  # x C^-1 (V + S) at the series: Delta tilde
    bK = {k: (acb(1) if k == 0 else acb(0)) + Zk["be"][k] / (n - 1) for k in E}
    cols = []
    for mu in O:
        e = {m: (acb(1) if m == mu else acb(0)) for m in O}
        xCe = unvec(x * (Ci * vec(e, O)), O)
        t = {k: a + b for (k, a), b in zip(pr(Zk["S"], e, E).items(), pr(Dt, xCe, E).values())}
        lf = pr(bK, t, E)
        cols.append([(1 - eps) * lf[k] for k in E])
    ell = acb_mat(len(E), len(O), [cols[j][i] for i in range(len(E)) for j in range(len(O))])
    inv = ((n - 1) * ident(len(O)) + Lam).inv()
    return ell * inv, Lam


ser_om = [None]


def n1(m):
    """operator l1 norm: largest column sum of |entries| (a float, midpoint)"""
    r, c = m.nrows(), m.ncols()
    return max(sum(float(abs(m[i, j]).mid()) for i in range(r)) for j in range(c))


def opn(m, rows=None):
    return n1(m)


def sub(mat, r0, r1, c0, c1):
    return acb_mat(r1 - r0, c1 - c0, [mat[i, j] for i in range(r0, r1) for j in range(c0, c1)])


def blocks_at(ser, x, n, om, M, rbox=None):
    """the l1 norms at x of the blocks of G, g^, F_c wrt (V, S, b, c), of [x c' P], Lambda^-1, |Phi|, hH, cancellation of g^"""
    O, E = harm(M)
    nO, nE = len(O), len(E)
    assert ctx.prec == PREC, "precision was changed by an import"
    ser_om[0] = om
    Zk = ser_eval(ser, x, n, M)
    if rbox:
        Zk = {nm: {k: v + rbox[nm][k] for k, v in d.items()} for nm, d in Zk.items()}
    q, Lam = qmat(Zk, x, n, M)
    if MUT == "nocancel":
        q = acb_mat(nE, nO, [acb(0)] * (nE * nO))
    h = acb(2) ** -220
    hx = x * h

    def obs(v):
        Z = unflat(v, M)
        F, P = field(Z, x, n, om, M, parts=True)
        # [x c' P] = Bb C^-1 (V + S), Phi-part: C^-1 (Omega S + F_S - Xcp) at Z
        Xcp = P["Bb"] * (P["Ci"] * (vec(Z["V"], O) + vec(Z["S"], O)))
        return [F[nm][k] for nm, ks in (("V", O), ("S", O), ("be", E), ("c", E)) for k in ks] + [Xcp[i, 0] for i in range(nO)]

    v0 = flat(Zk, M)
    cols = jac(obs, v0, h)
    nZ = 2 * nO + 2 * nE
    JZ = acb_mat(nZ + nO, nZ, [cols[j][i] for i in range(nZ + nO) for j in range(nZ)])
    # T: U -> Z increments
    Tm = acb_mat(nZ, nZ, [acb(0)] * (nZ * nZ))
    for i in range(nZ):
        Tm[i, i] = acb(1)
    for r in range(nE):
        for cc in range(nO):
            Tm[2 * nO + r, nO + cc] = q[r, cc]
    JU = JZ * Tm
    # q' by central differences in x
    def qx(xx):
        return qmat(ser_eval(ser, xx, n, M), xx, n, M)[0]
    qp = (qx(x + hx) - qx(x - hx)) * (1 / (2 * hx))
    if MUT == "nocancel":
        qp = acb_mat(nE, nO, [acb(0)] * (nE * nO))
    # row / column offsets in U and Z order (V, S, b, c)
    ro = {"V": (0, nO), "S": (nO, 2 * nO), "b": (2 * nO, 2 * nO + nE), "c": (2 * nO + nE, nZ)}
    Lami = Lam.inv()
    res = {}
    canc = 0.0
    for j in COMPS:
        c0, c1 = ro[j]
        dFS = sub(JU, *ro["S"], c0, c1)
        dFB = sub(JU, *ro["b"], c0, c1)
        dFC = sub(JU, *ro["c"], c0, c1)
        dX = sub(JU, nZ, nZ + nO, c0, c1)
        Gj = Lami * dFS
        if j == "S":
            Gj = Gj - ident(nO)
        gj = dFB - q * dFS
        if j == "b":
            gj = gj + (n - 1) * ident(nE)
        if j == "S":
            gj = gj - x * qp
        res[j] = dict(G=n1(Gj), g=n1(gj), Fc=n1(dFC), X=n1(dX))
        if j == "S":
            canc = n1(dFB - q * dFS)                      # before the -x q' term: must vanish
            raw = n1(sub(JZ, 2 * nO, 2 * nO + nE, nO, 2 * nO))      # dF_b/dS alone
    Hp = Lam * (x * x - 1) * (1 / (n - 1)) - ident(nO)
    Zf = unflat(v0, M)
    F0, P0 = field(Zf, x, n, om, M, parts=True)
    Xcp0 = P0["Bb"] * (P0["Ci"] * (vec(Zf["V"], O) + vec(Zf["S"], O)))
    Phi = P0["Ci"] * (P0["Om"] * vec(Zf["S"], O) + vec(F0["S"], O) - Xcp0)
    Cm = mmat(Zf["c"], O, O)
    return dict(blocks=res, Linv=n1(Lami), Phim=sum(float(abs(Phi[i, 0]).mid()) for i in range(nO)), hH=n1(Hp),
                C1=max(sum(float(abs(Cm[i, j]).mid()) for i in range(nO)) for j in range(nO)),
                Cinv=n1(Cm.inv()), absw=max(abs(mu) for mu in O) * float(abs(om).mid()),
                Cm1=max(float(abs(Cm[i, j] - (1 if i == j else 0)).mid()) for i in range(nO) for j in range(nO)),
                gS_canc=canc, gS_raw=raw)


def sample_params(M, box, npts, seed=7):
    """parameter points of the box: centre, then npts random points of its complex squares (b8m3_cert.box_params; M = 1: b8m_formal.params)"""
    import b8m_formal as MF
    rnd = random.Random(seed)
    pts = []
    if M == 1:
        r = box.split(":", 1)[1]
        F0, om0 = MF.params(r, r, M=1)
        A0 = F0[1] * 2
        rr = float(r)
        W0 = float(MF.W0().mid())
        for t in range(npts + 1):
            d = [0.0] * 4 if t == 0 else [rnd.uniform(-1, 1) * rr for _ in range(4)]
            A = acb(arb(A0.real.mid()) + arb(d[0]), arb(d[1]))
            om = acb(om0.real.mid() + arb(d[2] * W0), om0.imag.mid() + arb(d[3] * W0))
            pts.append(({1: A / 2, -1: A / 2}, om))
        return pts
    import b8m3_cert as C3
    rs = [float(x) for x in C3.radii(box)]
    for t in range(npts + 1):
        vals = []
        for c, r in zip(C3.CENTRE, rs):
            m = arb(c).mid()
            vals.append(acb(m, 0) if t == 0 else acb(m + arb(rnd.uniform(-1, 1) * r), arb(rnd.uniform(-1, 1) * r)))
        A, w, Bp, Cp = vals
        I, h = acb(0, 1), acb(1) / 2
        pts.append(({1: A * h, -1: A * h, 3: (-Bp - I * Cp) * h, -3: (-Bp + I * Cp) * h}, acb(MF.W0()) * w))
    return pts


def corner_absw(M, box):
    """the largest ||Omega|| = M |omega| over the box's omega square: its corner farthest from 0"""
    if M == 1:
        import b8m_formal as MF
        r = box.split(":", 1)[1]
        _, om0 = MF.params(r, r, M=1)
        rr = float(r) * float(MF.W0().mid())
    else:
        import b8m3_cert as C3
        _, om0, rs = C3.box_params(box)
        rr = None
    re, im = float(om0.real.mid()), float(om0.imag.mid())
    if rr is None:
        rad = float(om0.real.rad())
        rad_i = float(om0.imag.rad())
    else:
        rad = rad_i = rr
    return M * math.sqrt((abs(re) + rad) * (abs(re) + rad) + (abs(im) + rad_i) * (abs(im) + rad_i))


def resid(ser, x, n, om, M):
    """the series against my field: |x Z^K' - field(Z^K)| over the size of the terms, must fall like n^-(K+1) (the check on b8m_formal)"""
    Zk = ser_eval(ser, x, n, M)
    dZ = ser_dx(ser, x, n, M)
    ser_om[0] = om
    F = field(Zk, x, n, om, M)
    worst = 0.0
    for nm in ("V", "S", "be", "c"):
        for k in Zk[nm]:
            d = abs(x * dZ[nm][k] - F[nm][k])
            sz = abs(F[nm][k]) + abs(x * dZ[nm][k]) + 1
            worst = max(worst, float((d / sz).mid()))
    return worst


def selftest():
    import mpmath as mp
    import b8m_model as BM
    mp.mp.dps = 50
    rnd = random.Random(5)
    worst = 0.0
    for M in (1, 3):
        O, E = harm(M)
        rc = lambda a: (rnd.uniform(-a, a), rnd.uniform(-a, a))  # noqa: E731
        x, n, w = 1.3 + 0.2j, 37.0, 1.7
        V = {m: rc(0.3) for m in O}
        S = {m: rc(0.3) for m in O}
        be = {k: rc(0.3) for k in E}
        c = {k: ((1 if k == 0 else 0) + rc(0.05)[0], rc(0.05)[1]) for k in E}
        mpc = lambda d: {k: mp.mpc(*v) for k, v in d.items()}  # noqa: E731
        rV, rS, rbe, rc_ = BM.reduced_rhs(M, mp.mpc(x), mp.mpf(n), mp.mpf(w), mpc(V), mpc(S), mpc(be), mpc(c))
        ac = lambda d: {k: acb(*v) for k, v in d.items()}  # noqa: E731
        F = field(dict(V=ac(V), S=ac(S), be=ac(be), c=ac(c)), acb(x.real, x.imag), arb(n), acb(w), M)
        for nm, ref in (("V", rV), ("S", rS), ("be", rbe), ("c", rc_)):
            for k, v in ref.items():
                got = F[nm][k]
                gm = mp.mpc(mp.mpf(got.real.mid().str(60, radius=False)), mp.mpf(got.imag.mid().str(60, radius=False)))
                d = abs(gm - v * mp.mpc(x))
                worst = max(worst, float(d / (1 + abs(v * mp.mpc(x)))))
    print(f"selftest: max relative |field - x * b8m_model.reduced_rhs| = {worst:.2e} (50 digits)")
    ok = worst < 1e-40
    print("selftest ok" if ok else "selftest FAILS")
    return 0 if ok else 1


def main():
    M = int(OPTS.get("M", "3"))
    L0 = OPTS.get("L0", "82")
    box = OPTS.get("box", "m1:2e-6" if M == 1 else "uniq")
    ngrid = int(OPTS.get("ngrid", "24"))
    import b8m_formal as MF
    pts = sample_params(M, box, int(OPTS.get("npts", "4")))
    ctx.prec = PREC         # the imported B8 modules set 256 bits
    n = arb(L0).exp()
    nf = n / (n - 1)
    x1 = n ** arb("0.3")
    xs = [acb(arb("1.026")), acb(arb("1.5")), acb(arb(20))]
    lo, hi = 1.03, float(arb(L0) * arb("0.3"))
    xs += [acb(arb(math.exp(math.log(1.05) + (hi - math.log(1.05)) * i / ngrid))) for i in range(ngrid + 1)]
    xs.append(acb(x1))
    xs = sorted(xs, key=lambda z: float(z.real.mid()))
    best = dict(absw_corner=0.0, GamV=0.0, hH=0.0, Linv=0.0, Phim=0.0, absw=0.0, C1=0.0, Cinv=0.0, Cm1=0.0, resid=0.0, canc_ratio=0.0)
    S = {j: {i: 0.0 for i in COMPS} for j in COMPS}
    sgx = {}
    supG = {j: 0.0 for j in COMPS}
    supF = {j: 0.0 for j in COMPS}
    supg = {j: 0.0 for j in COMPS}
    supX = {j: 0.0 for j in COMPS}
    endG, endX = {}, {}
    for (F, om) in pts:
        ser = MF.formal(K, F, om, M=M)
        for x in xs:
            rho = (1 + x) * (1 + x) / n                  # the shapes use X = 1 + |x| (b8_alg's box; J1_lemma 2: rho_1 = (1 + x_1)^2/n)
            sh = {"S": 1.0, "V": float(rho.real.mid()), "c": float(rho.real.mid()),
                  "b": float((rho / n + rho * rho).real.mid())}
            if x is xs[-1] or True:
                best["resid"] = max(best["resid"], resid(ser, x, n, om, M))
            o = blocks_at(ser, x, n, om, M)
            isend = abs(float(x.real.mid()) - float(x1.mid())) < 1e-6 * float(x1.mid())
            for j in COMPS:
                bl = o["blocks"][j]
                supG[j] = max(supG[j], bl["G"] * sh[j])
                supF[j] = max(supF[j], bl["Fc"] * sh[j])
                supg[j] = max(supg[j], bl["g"] * sh[j] / (float(n.mid()) * sh["b"]))
                if float(x.real.mid()) >= 20:
                    supX[j] = max(supX[j], bl["X"] * sh[j])
                if isend:
                    endG[j] = max(endG.get(j, 0.0), bl["G"] * sh[j])
                    endX[j] = max(endX.get(j, 0.0), bl["X"] * sh[j])
            best["hH"] = max(best["hH"], o["hH"])
            if float(x.real.mid()) >= 20:
                best["Linv"] = max(best["Linv"], o["Linv"])
                best["Phim"] = max(best["Phim"], o["Phim"])
            best["absw"] = max(best["absw"], o["absw"])
            best["C1"] = max(best["C1"], o["C1"])
            best["Cinv"] = max(best["Cinv"], o["Cinv"])
            best["Cm1"] = max(best["Cm1"], o["Cm1"])
            best["canc_ratio"] = max(best["canc_ratio"], o["gS_canc"] / (o["gS_raw"] + 1e-300))
        print(f"  parameter point done: resid {best['resid']:.2e}", flush=True)
    best["absw_corner"] = corner_absw(M, box)
    ctx.prec = PREC
    nff = float(nf.mid())
    hH = best["hH"]
    for d in (supG, supF, supg, endG, endX):
        for j in list(d):
            if d[j] < 1e-100:            # central-difference noise on a structural zero (F_c has no V dependence, ...)
                d[j] = 0.0
    kb = (1 + hH) / (0.5 - hH)
    rho1 = (1 + x1) * (1 + x1) / n
    sx1 = {"S": 1.0, "V": float(rho1.mid()), "c": float(rho1.mid())}
    sx1["b"] = float((rho1 / n + rho1 * rho1).mid())
    e = {}
    for j in COMPS:
        extra = best["absw"] if j == "S" else (best["Phim"] * sx1["c"] if j == "c" else 0.0)
        e[j] = endG[j] + best["Linv"] * (endX[j] + extra)
    Gam = {i: {j: 0.0 for j in COMPS} for i in COMPS}
    for j in COMPS:
        Gam["S"][j] = kb * supG[j] + e[j]
        Gam["c"][j] = 2 * nff * supF[j]
        Gam["b"][j] = nff * supg[j]
    Gam["V"]["S"] = 2 * max(best["absw"], best["absw_corner"]) * nff
    out = dict(M=M, L0=float(L0), box=box, Gamma=Gam, hH=hH, Linv=best["Linv"], Phim=best["Phim"], absw=best["absw"], kb=kb,
               C1=best["C1"], Cinv=best["Cinv"], Cm1=best["Cm1"], resid=best["resid"], g_cancel_ratio=best["canc_ratio"],
               ngrid=ngrid, nparams=len(pts), mutate=MUT or None, note="sampled values: lower estimates of the sups")
    print(f"M = {M}, ln n = {L0}: |x Z^K' - field(Z^K)| / size <= {best['resid']:.2e}; g^_S (with q) / (without q) = {best['canc_ratio']:.2e}")
    for i in COMPS:
        print("  Gamma_" + i + ": " + "  ".join(f"{j} {Gam[i][j]:.3e}" for j in COMPS))
    print(f"  hH {hH:.3e}  Linv {best['Linv']:.3e}  Phim {best['Phim']:.3e}  |Omega| {best['absw']:.5f}  max |C - 1| {best['Cm1']:.2e}")
    if "json" in OPTS:
        json.dump(out, open(OPTS["json"], "w"), indent=1)
    bad = []
    if best["canc_ratio"] > 1e-6:
        bad.append(f"the O(n) part of g^ does not cancel: ratio {best['canc_ratio']:.2e}")
    if best["resid"] > 1e-6 and "L0" in OPTS and float(L0) >= 40:
        bad.append(f"the series does not solve my field: {best['resid']:.2e}")
    if "cert" in OPTS:
        cert = json.load(open(OPTS["cert"]))
        cg = cert["Gamma"]
        fac = 1000.0 if MUT == "lowcert" else 1.0
        print("  entry: check / cert")
        for i in COMPS:
            for j in COMPS:
                c = float(cg[i][j]) / fac
                ratio = Gam[i][j] / c if c > 0 else (0.0 if Gam[i][j] == 0 else float("inf"))
                big = c * fac >= 1.0
                flag = ""
                if Gam[i][j] > c * (1 + 1e-9) + 1e-45:        # 1e-45: the central differences' noise on a structural zero
                    flag = " > cert"
                    bad.append(f"Gamma_{i}{j}: check {Gam[i][j]:.4e} above cert {c:.4e}")
                if big and Gam[i][j] < c * fac / 20 and i != "V":
                    flag = " < cert/20"
                    bad.append(f"Gamma_{i}{j}: check {Gam[i][j]:.4e} below cert/20 ({c * fac / 20:.4e})")
                if i == "V" and j == "S" and not (c * (1 - 1e-5) <= Gam[i][j] <= c * (1 + 1e-9)):
                    flag = " differs"
                    bad.append(f"Gamma_VS: check {Gam[i][j]:.10e} vs cert {c:.10e}")
                if Gam[i][j] > 0 or c > 0:
                    print(f"   {i}{j}: {ratio:.4g}{flag}")
        for nm, mine, theirs in (("Linv", best["Linv"], cert["Linv"]), ("hH", hH, cert["hH"]), ("Phim", best["Phim"], cert["Phim"])):
            c = float(theirs) / fac
            r = mine / c if c > 0 else float("inf")
            print(f"   {nm}: check {mine:.4e} cert {c:.4e} ratio {r:.4g}")
            if mine > c * (1 + 1e-9):
                bad.append(f"{nm}: check {mine:.4e} above cert {c:.4e}")
    for b in bad:
        print("FAIL:", b)
    print("jarc_check: " + ("PASS" if not bad else "FAIL"))
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(selftest() if POS and POS[0] == "selftest" else main())
