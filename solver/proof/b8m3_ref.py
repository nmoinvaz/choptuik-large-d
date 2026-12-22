#!/usr/bin/env python3
"""A second implementation of the atoms of Lemma B8 for odd M (M = 3: p, m on {+-1, +-3}, b, c on {0, +-2, +-4}), #364.

It shares no code with b8m_formal.py, b8m_atoms.py, b8_formal.py or b8_gain.py.  Everything is exact: sympy polynomial
rings over the Gaussian rationals in (e = 1/n, x), rational parameters, no balls.

The series is NOT made by b8m_formal's recursion in the reduced variables.  It is solved from the residual of the ORIGINAL
projected model (b8m_model.py's equations, written here again in the scaled form of this file):
    rho_c = x c' - [c beta]                                          (b - 1 = beta/(n - 1))
    rho_b = e (x beta' + [beta beta] - (1 - e) h - e [beta h]) + (1 - e) beta,       h = [P P] + [M M]
    rho_p = e (x^2 P' - x [c P'] + x Om P - [[c beta] P] + [c P]) - [c (P + M)]/2
    rho_m = e (x^2 M' + x [c M'] + x Om M + [[c beta] M] - [c M]) + [c (P + M)]/2          (p = e^(1/2) P, m = e^(1/2) M)
order by order in e, with the unknown order-k coefficients found from the residual at k (the Jacobian there is +-1):
    S_k = P_k + M_k  from rho_p - rho_m at e^k;  beta_k from rho_b at e^k;  c_k from rho_c at e^k with c_k(1) = 0;
    Delta_k = P_k - M_k from rho_p + rho_m at e^(k+1) (an ODE x D' - D = r, coefficientwise) with Delta_k'(0) = 0 (k >= 1).
Gauge, from proof/B8_constants.md 1.1 and 1.2: Delta = 2 F x + O(x^3), c(1) = 1 to all orders, c_0 = 1, S_0 = beta_0 = 0.
The solved series is then checked against the residual (rho_c, rho_b to e^K; rho_p - rho_m to e^K; rho_p + rho_m to e^(K+1))
as an exact identity, and V = ([c Delta] - x S)/x is formed from its definition (x V' = Om S is then checked, not used).
The atoms (descriptor tables, b8m_atoms.py's docstring) are formed from the definitions of B8_constants.md 4 and 5, with
the determinant and adjugate by sympy's DomainMatrix (not a Laplace expansion), Neta from eta~ = (n-1) Gamma + C Bb/x^2 - Om
- B, B = I - Bb C^-1 + C Om C^-1 with det C^-1 = adj C, and with NO structural zero imposed: exact arithmetic gives them.

    python3 b8m3_ref.py check [--M=3] [--K=4]       three rational points: series residual, then the atoms against atoms_M
    mutations (each must make `check` exit 1): --mutate=forcing (tau_D of atoms_M scaled by 1.1 before the comparison),
    --mutate=gauge (c_k(0) = 0 instead of c_k(1) = 0 in this file's series), --mutate=det (one cofactor sign flipped here),
    --mutate=drop_harmonic, --mutate=det_sign (b8_gain.py's controls, run on atoms_M: the comparison must fail).
"""
import os
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp                                   # noqa: E402
from sympy import QQ, QQ_I                            # noqa: E402
from sympy.polys.rings import ring                    # noqa: E402
from sympy.polys.matrices import DomainMatrix         # noqa: E402

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate", "")

R, e, x = ring("e,x", QQ_I)
DOM = R.to_domain()


def G(re, im=0):
    """a Gaussian rational constant of R from Fractions"""
    return R(QQ_I(QQ(re.numerator, re.denominator), QQ(im.numerator, im.denominator)))


def harm(M):
    return [m for m in range(-M, M + 1) if m % 2], [k for k in range(-(M + 1), M + 2) if k % 2 == 0]


def epow(k):
    return R({(int(k), 0): QQ_I(QQ(1))})


def coef_e(p, k):
    """the coefficient of e^k of p, as a polynomial in x (an element of R without e)"""
    out = R.zero
    for (i, j), c in p.terms():
        if i == k:
            out += R({(0, j): c})
    return out


def trunc_e(p, k):
    """terms of e-degree <= k"""
    return R({(i, j): c for (i, j), c in p.terms() if i <= k})


def at_e(p, k):
    """the e^k coefficient times e^k"""
    return coef_e(p, k) * epow(k)


def proj(A, B, keep):
    out = {k: R.zero for k in keep}
    for i, a in A.items():
        for j, b in B.items():
            if i + j in out:
                out[i + j] = out[i + j] + a * b
    return out


def vadd(*vs):
    out = {}
    for v in vs:
        for k, p in v.items():
            out[k] = out.get(k, R.zero) + p
    return out


def vmul(v, s):
    return {k: p * s for k, p in v.items()}


def dx(p):
    return p.diff(x)


def xdx(p):
    return p.diff(x) * x


# ---------------------------------------------------------------- the original model's scaled residuals
class Model:
    def __init__(self, M, om):
        self.M = M
        self.O, self.E = harm(M)
        self.om = om                                  # Gaussian rational as an element of R (a constant)

    def residuals(self, P, Mm, be, c):
        O, E = self.O, self.E
        half = G(Fr(1, 2))
        cb = proj(c, be, E)
        rc = {k: xdx(c[k]) - cb[k] for k in E}
        h = vadd(proj(P, P, E), proj(Mm, Mm, E))
        bh = proj(be, h, E)
        bb = proj(be, be, E)
        rb = {k: e * (xdx(be[k]) + bb[k] - (1 - e) * h[k] - e * bh[k]) + (1 - e) * be[k] for k in E}
        cS = proj(c, vadd(P, Mm), O)
        cdP = proj(c, {m: dx(P[m]) for m in O}, O)
        cdM = proj(c, {m: dx(Mm[m]) for m in O}, O)
        cbP, cbM = proj(cb, P, O), proj(cb, Mm, O)
        cP, cM = proj(c, P, O), proj(c, Mm, O)
        rp = {m: e * (x ** 2 * dx(P[m]) - x * cdP[m] + x * self.om * G(Fr(0), Fr(m)) * P[m] - cbP[m] + cP[m]) - half * cS[m]
              for m in O}
        rm = {m: e * (x ** 2 * dx(Mm[m]) + x * cdM[m] + x * self.om * G(Fr(0), Fr(m)) * Mm[m] + cbM[m] - cM[m]) + half * cS[m]
              for m in O}
        return rp, rm, rb, rc


def solve_series(M, F, om, K):
    """F: dict mu -> element of R (constants); om: constant of R.  Returns P, Mm, be, c (dicts of polynomials in e, x)"""
    mod = Model(M, om)
    O, E = mod.O, mod.E
    P = {m: F[m] * x for m in O}                      # Delta_0 = 2 F x, S_0 = 0
    Mm = {m: -F[m] * x for m in O}
    be = {k: R.zero for k in E}
    c = {k: (R.one if k == 0 else R.zero) for k in E}
    half = G(Fr(1, 2))
    for k in range(1, K + 1):
        # S_k from rho_p - rho_m at e^k
        rp, rm, rb, rc = mod.residuals(P, Mm, be, c)
        S = {m: coef_e(rp[m] - rm[m], k) for m in O}
        P = {m: P[m] + S[m] * half * epow(k) for m in O}
        Mm = {m: Mm[m] + S[m] * half * epow(k) for m in O}
        # beta_k from rho_b at e^k: its e^k coefficient is r_b + beta_k
        rp, rm, rb, rc = mod.residuals(P, Mm, be, c)
        be = {kk: be[kk] - coef_e(rb[kk], k) * epow(k) for kk in E}
        # c_k: x c_k' = [c beta]_k, c_k(1) = 0
        rp, rm, rb, rc = mod.residuals(P, Mm, be, c)
        for kk in E:
            q = coef_e(rc[kk], k)                       # x c_k' - [c beta]_k with c_k = 0: equals -[c beta]_k
            q = -q
            cs = {j: cf for (_, j), cf in q.terms()}
            if 0 in cs:
                raise ValueError("c_k: [c beta]_k has an x^0 term")
            ck = {j: cf * QQ_I(QQ(1, j)) for j, cf in cs.items()}
            if MUT == "gauge":
                c0 = QQ_I(QQ(0))
            else:
                c0 = -sum((v for v in ck.values()), QQ_I(QQ(0)))
            terms = {(k, j): v for j, v in ck.items()}
            terms[(k, 0)] = c0
            c[kk] = c[kk] + R(terms)
        # Delta_k from rho_p + rho_m at e^(k+1): x D' - D = r  (r with Delta_k = 0), Delta_k'(0) = 0
        rp, rm, rb, rc = mod.residuals(P, Mm, be, c)
        for m in O:
            r = coef_e(rp[m] + rm[m], k + 1)
            terms = {}
            for (_, j), cf in r.terms():
                if j == 1:
                    raise ValueError("Delta_k: resonance, the x^1 term of the residual does not vanish")
                terms[(k, j)] = cf * QQ_I(QQ(1, j - 1))
            Dk = R(terms)
            P[m] = P[m] + Dk * half
            Mm[m] = Mm[m] - Dk * half
    return P, Mm, be, c, mod


def check_residual(P, Mm, be, c, mod, K):
    """exact identity: rho_c, rho_b, rho_p - rho_m vanish to e^K; rho_p + rho_m to e^(K+1)"""
    rp, rm, rb, rc = mod.residuals(P, Mm, be, c)
    worst = {}
    for name, rr, kmax in (("c", rc, K), ("b", rb, K), ("p-m", {m: rp[m] - rm[m] for m in mod.O}, K),
                           ("p+m", {m: rp[m] + rm[m] for m in mod.O}, K + 1)):
        low = [i for v in rr.values() for (i, _), _c in v.terms() if i <= kmax]
        first = min([i for v in rr.values() for (i, _), _c in v.terms()] or [99])
        worst[name] = (len(low), first)
    return worst


# ---------------------------------------------------------------- descriptors
def _q(v):
    return mp.mpf(int(v.numerator)) / int(v.denominator)


def absq(c):
    return mp.sqrt(_q(c.x) ** 2 + _q(c.y) ** 2)


def table(polys):
    """c_{jm} = sum over the polynomials of |coefficient of e^j x^m|"""
    t = {}
    for p in polys:
        for (j, m), c in p.terms():
            t[(j, m)] = t.get((j, m), mp.mpf(0)) + absq(c)
    return t


def table_max(tables):
    t = {}
    for tb in tables:
        for k, v in tb.items():
            t[k] = v if k not in t or v > t[k] else t[k]
    return t


def vtab(v):
    return table(list(v.values()))


def mtab(Mx, O):
    return table_max([table([Mx[(r, cc)] for r in O if Mx[(r, cc)] != 0]) for cc in O])


def divx2(p):
    out = {}
    for (j, m), c in p.terms():
        if m < 2:
            raise ValueError("not divisible by x^2")
        out[(j, m - 2)] = c
    return R(out)


def atoms_ref(M, F, om, K, trace=None):
    """F: dict mu -> Gaussian Fraction pair (re, im); om likewise.  Returns the descriptor tables and the constants."""
    Fg = {m: G(*F[m]) for m in F}
    omg = G(*om)
    P, Mm, be, c, mod = solve_series(M, Fg, omg, K)
    O, E = mod.O, mod.E
    chk = check_residual(P, Mm, be, c, mod, K)
    S = {m: P[m] + Mm[m] for m in O}
    Dl = {m: P[m] - Mm[m] for m in O}
    cD = proj(c, Dl, O)
    # V = ([c Delta] - x S)/x, truncated at e^K like every series; x V' = Om S is checked, not used
    V = {}
    for m in O:
        num = trunc_e(cD[m] - x * S[m], K)
        if any(j == 0 for (_, j), _c in num.terms()):
            raise ValueError("V: [c Delta] - x S has an x^0 term")
        V[m] = R({(i, j - 1): cf for (i, j), cf in num.terms()})
    Om = {m: omg * G(Fr(0), Fr(m)) for m in O}
    vcheck = max([len(list((xdx(V[m]) - Om[m] * S[m]).terms())) for m in O])
    I = R.one
    cm1 = dict(c)
    cm1[0] = c[0] - I
    cb = proj(c, be, E)
    Y = vadd(V, S)
    one_x2 = x ** 2 - I
    D = {}

    def put(name, v):
        D[name] = vtab(v)
        d1 = {k: xdx(p) for k, p in v.items()}
        D["x" + name + "'"] = vtab(d1)
        D["x(x" + name + "')'"] = vtab({k: xdx(p) for k, p in d1.items()})

    put("V", V)
    put("S", S)
    put("S/x2", {k: divx2(p) for k, p in S.items()})
    put("beta", be)
    put("beta/x2", {k: divx2(p) for k, p in be.items()})
    put("c-1", cm1)
    put("cb", cb)
    put("cb/x2", {k: divx2(p) for k, p in cb.items()})
    put("Y", Y)
    put("Dl", Dl)
    # operators as DomainMatrix over R
    def mult(g):
        return {(mu, nu): g.get(mu - nu, R.zero) for mu in O for nu in O}

    def mmul(A, B):
        return {(r, cc): sum((A[(r, k)] * B[(k, cc)] for k in O), R.zero) for r in O for cc in O}

    C = mult(c)
    C2 = mmul(C, C)
    Gam = {}
    for (r, cc), p in C2.items():
        q = p - (I if r == cc else R.zero)
        if q == 0:
            Gam[(r, cc)] = R.zero
            continue
        qq, rem = q.div([one_x2])
        if rem != 0:
            raise ValueError("C^2 - I not divisible by x^2 - 1")
        Gam[(r, cc)] = qq[0]
    D["Gamma"] = mtab(Gam, O)
    xG = {k: xdx(p) for k, p in Gam.items()}
    D["xGamma'"] = mtab(xG, O)
    D["x(xGamma')'"] = mtab({k: xdx(p) for k, p in xG.items()}, O)
    dm = DomainMatrix([[DOM.convert(C[(r, cc)]) for cc in O] for r in O], (len(O), len(O)), DOM)
    detC = dm.det()
    adjl = dm.adjugate().to_list()
    adj = {(r, cc): adjl[i][j] for i, r in enumerate(O) for j, cc in enumerate(O)}
    if MUT == "det":
        k0 = (O[0], O[1])
        adj[k0] = -adj[k0]
    dm1 = detC - I
    D["det-1"] = table([dm1])
    d1 = xdx(dm1)
    D["xdet'"] = table([d1])
    D["x(xdet')'"] = table([xdx(d1)])
    # Neta = det * eta~, eta~ = (n - 1) Gamma + C Bb/x^2 - Om - B, B = I - Bb C^-1 + C Om C^-1, det C^-1 = adj C
    cbx2 = {k: divx2(p) for k, p in cb.items()}
    Bb = mult(cb)
    Bbx2 = mult(cbx2)
    OmM = {(r, cc): (Om[r] if r == cc else R.zero) for r in O for cc in O}
    Id = {(r, cc): (I if r == cc else R.zero) for r in O for cc in O}

    def madd(*Ms):
        return {k: sum((Mx[k] for Mx in Ms), R.zero) for k in Ms[0]}

    def msc(Mx, s):
        return {k: v * s for k, v in Mx.items()}

    def nm1_times(p):
        """(n - 1) p = (1/e - 1) p for p = O(e)"""
        out = {}
        for (i, j), cf in p.terms():
            if i < 1:
                raise ValueError("(n - 1) times a term of e-order 0")
            out[(i - 1, j)] = out.get((i - 1, j), QQ_I(QQ(0))) + cf
        return R(out) - p

    nG = {k: nm1_times(p) for k, p in Gam.items()}
    t_det_eta = madd(msc(nG, detC), msc(mmul(C, Bbx2), detC), msc(OmM, -detC), msc(Id, -detC),
                     msc(mmul(Bb, adj), 1), msc(mmul(mmul(C, OmM), adj), -1))
    # det * eta~ = (n-1) det Gamma + det C Bb/x^2 - det Om - det I + Bb adj - C Om adj    (B C-terms use det C^-1 = adj)
    Neta = t_det_eta
    D["Neta"] = mtab(Neta, O)
    xN = {k: xdx(p) for k, p in Neta.items()}
    D["xNeta'"] = mtab(xN, O)
    D["x(xNeta')'"] = mtab({k: xdx(p) for k, p in xN.items()}, O)
    # residuals (definitions of B8_constants.md 4)
    cSx = proj(c, {m: dx(S[m]) for m in O}, O)
    cbS = proj(cb, S, O)
    cS = proj(c, S, O)
    tauD = {m: x * cSx[m] - x ** 2 * dx(Dl[m]) - x * Om[m] * Dl[m] + cbS[m] + nm1_times(cS[m]) for m in O}
    tauv = {m: proj(c, Dl, O)[m] - x * Y[m] for m in O}
    H = {k: (proj(S, S, E)[k] + proj(Dl, Dl, E)[k]) * G(Fr(1, 2)) for k in E}
    bH = proj(be, H, E)
    bb = proj(be, be, E)
    taub = {k: xdx(be[k]) + nm1_times(be[k]) + bb[k] - (1 - e) * H[k] - e * bH[k] for k in E}
    rho4 = {k: xdx(c[k]) - cb[k] for k in E}
    put("tauD", tauD)
    put("tauv", tauv)
    put("taub", taub)
    put("rho4", rho4)
    fq = lambda f: mp.mpf(f.numerator) / f.denominator
    consts = dict(absw=M * mp.sqrt(fq(om[0]) ** 2 + fq(om[1]) ** 2),
                  absf=sum((mp.sqrt(fq(F[m][0]) ** 2 + fq(F[m][1]) ** 2) for m in O), mp.mpf(0)) / 2)
    return D, consts, dict(residual=chk, vcheck=vcheck)


# ---------------------------------------------------------------- comparison with atoms_M
POINTS = {
    3: [
        # rounded centre of A(3) (b8 convention F_{+-1} = A/2, F_{+-3} = -B/2 -+ i C/2), omega = W0 * 1.0156031
        dict(A=(Fr(2726476, 10**6), Fr(0)), B=(Fr(144419, 10**6), Fr(0)), C=(Fr(11087, 10**6), Fr(0)), om=(Fr(3882, 1000), Fr(0))),
        dict(A=(Fr(1), Fr(0)), B=(Fr(1, 3), Fr(0)), C=(Fr(1, 5), Fr(0)), om=(Fr(2), Fr(0))),
        dict(A=(Fr(3, 2), Fr(1, 10)), B=(Fr(1, 4), Fr(-1, 7)), C=(Fr(1, 9), Fr(1, 20)), om=(Fr(5, 2), Fr(1, 50))),
    ],
    1: [dict(A=(Fr(2542148, 10**6), Fr(0)), om=(Fr(3024, 1000), Fr(0))), dict(A=(Fr(3, 2), Fr(1, 10)), om=(Fr(2), Fr(1, 50)))],
}


def point_F(M, pt):
    """F in B8's convention: F_{+-1} = A/2, F_{+-3} = -B/2 -+ i C/2 (b8_gain.profile at the centre)"""
    h = Fr(1, 2)
    F = {1: (pt["A"][0] * h, pt["A"][1] * h), -1: (pt["A"][0] * h, pt["A"][1] * h)}
    if M >= 3:
        B, Cc = pt["B"], pt["C"]
        # -B/2 - i C/2 for +3 and -B/2 + i C/2 for -3, with complex B, C: (-B - iC)/2 with i C = (-Cim, Cre)
        F[3] = ((-B[0] + Cc[1]) * h, (-B[1] - Cc[0]) * h)
        F[-3] = ((-B[0] - Cc[1]) * h, (-B[1] + Cc[0]) * h)
    return F


def to_acb(fr):
    from flint import acb, arb, fmpq
    re = arb(fmpq(fr[0].numerator, fr[0].denominator))
    im = arb(fmpq(fr[1].numerator, fr[1].denominator))
    return acb(re, im)


def compare(D1, D2, tol=mp.mpf("1e-50")):
    """descriptor tables of atoms_M (balls) against this file's: m0, w and every coefficient to a relative tol"""
    worst, where = mp.mpf(0), ""
    for name in sorted(set(D1) | set(D2)):
        a, b = D1.get(name), D2.get(name)
        t2 = b if b is not None else {}
        t1 = {k: mp.mpf(v.mid().str(60, radius=False)) for k, v in a["coef"].items()} if a is not None else {}
        top = max(list(t1.values()) + list(t2.values()) + [mp.mpf(0)])
        if top == 0:
            continue
        keys = set(t1) | set(t2)
        t2c = {k: v for k, v in t2.items() if v > top * mp.mpf("1e-60")}
        t1c = {k: v for k, v in t1.items() if v > top * mp.mpf("1e-60")}
        if set(t1c) != set(t2c):
            return mp.inf, f"{name}: key sets differ ({sorted(set(t1c) ^ set(t2c))[:4]})"
        for k in keys:
            d = abs(t1.get(k, 0) - t2.get(k, 0)) / top
            if d > worst:
                worst, where = d, f"{name}{k}"
        if a is not None and t2c:
            m0 = min(m for (_, m) in t2c)
            w = max(m - 2 * j for (j, m) in t2c)
            if m0 != a["m0"] or w != a["w"]:
                return mp.inf, f"{name}: m0/w {a['m0']}/{a['w']} against {m0}/{w}"
    return worst, where


def cmd_check():
    mp.mp.dps = 80
    import b8_gain as BG                              # the first implementation (atoms_M), run with the same argv minus ours
    M = int(OPTS.get("M", "3"))
    K = int(OPTS.get("K", "4"))
    ok, rows = True, []
    if MUT in ("drop_harmonic", "det_sign"):          # b8_gain's own controls: the first implementation is mutated
        BG.MUT = MUT
    for ip, pt in enumerate(POINTS[M][:int(OPTS.get("npts", "9"))]):
        F = point_F(M, pt)
        om = pt["om"]
        D2, C2, info = atoms_ref(M, F, om, K)
        from flint import ctx
        ctx.prec = 256
        Fa = {m: to_acb(F[m]) for m in F}
        D1, C1 = BG.atoms_M(K, M, Fa, to_acb(om))
        if MUT == "forcing":
            D1["tauD"]["coef"] = {k: v * 1.1 for k, v in D1["tauD"]["coef"].items()}
        worst, where = compare(D1, D2)
        okp = worst < mp.mpf("1e-50") and all(v[0] == 0 for v in info["residual"].values()) and info["vcheck"] == 0
        okc = abs(mp.mpf(C1["absw"].mid().str(40, radius=False)) - C2["absw"]) < 1e-30 and \
            abs(mp.mpf(C1["absf"].mid().str(40, radius=False)) - C2["absf"]) < 1e-30
        print(f"point {ip}: M = {M}, K = {K}: series residual (terms below the order that must vanish, first order seen) "
              f"{ {k: v for k, v in info['residual'].items()} }; x V' - Om S terms {info['vcheck']}; "
              f"{len(D2)} descriptors against atoms_M: worst relative difference {mp.nstr(worst, 3)} at {where}; "
              f"constants {'equal' if okc else 'DIFFER'}", flush=True)
        ok &= bool(okp and okc)
        rows.append([M, K, ip, mp.nstr(worst, 4), where, all(v[0] == 0 for v in info["residual"].values()), okc])
    if OPTS.get("csv"):
        import csv
        with open(OPTS["csv"], "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["M", "K", "point", "worst_relative_difference", "at", "series_residual_orders_ok", "constants_equal"])
            w.writerows(rows)
    print("EQUAL" if ok else "DIFFERENT")
    return 0 if ok else 1


if __name__ == "__main__":
    cmd = [a for a in sys.argv[1:] if not a.startswith("--")]
    if cmd and cmd[0] == "check":
        # b8_gain parses argv at import and refuses an unknown --mutate; pass it only its own names
        sys.argv = [a for a in sys.argv if not a.startswith("--mutate=")]
        sys.exit(cmd_check())
    print(__doc__)
    sys.exit(2)
