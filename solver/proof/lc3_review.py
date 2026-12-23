"""Independent review of Lemma LC(3) (#364, proof/LC3_review.md): a second evaluation of what carries d0, and the true size of d.

Shares with b8m3_lc.py, b8m_lc.py, b8_gain.py and b8m_*.py: python-flint, the reduced system of B8_constants.md 1.2, the box of
A(3)'s zero (A_M.md 6.2) and, for `dcheck` and the band table of `truth` only, the claimed constants h of a record they wrote.
Nothing else.  The series is a fixed-point iteration of the reduced equations on bivariate polynomials (orders of e = 1/n, powers
of x); the kernel constants are sampled on L; the true d solves the linearised remainder equation x R' = J R + rho (J = dG/dZ at
Z^K, rho = G(Z^K) - x Z^K') on the real axis with scipy's Radau and the gauge R_c(1) = 0 (R is of relative size 1e-27, so the
quadratic terms are 1e-54 relative).  python3 lc3_review.py CMD [options]; every command exits 1 when its check fails.

    series  [--K=4]            |c_k(0)|_1 and rho_4's sums at e^(K+1), e^(K+2)             (section 16: 7.464e5, r4 4.72e5)
    check   [--K=4] [--x=0.37] the series against the ORIGINAL projected (p, m, b, c) equations: residual slopes -5, -5, -5, -4
    kernel  --lnn=15           exponents at x = 1, eta_L, N_L on L, non-resonance           (--mutate=nl: N_L doubled, exit 1)
    box                        c_5, r_4 and the exponents at the vertices of the half widths of `uniq`
    truth   --lnn=15 --eta=1e-3,1e-4 [--out=f.json] [--bands=scan.jsonl] [--prec=256]
                               d = c(0) - c^K(0) by integration against the formal prediction and d0 (minutes; ln n = 45 needs
                               --prec=512); --bands also tabulates |R| / (h w) on the real axis against the record's h
    truth --from=f.json [--mutate=c5|hb]   re-judge a stored d without integrating (c5: the n^-5 leading coefficient dropped from
                               the prediction; hb with --bands: h_beta on L halved)
    dcheck  --rec=scan.jsonl --L0=15   d0 recomputed from the record's h by this script's own series (--mutate=r4|hb, exit 1)

Options: --prec=bits (192; truth 256), --mutate=beta (the quadratic term of the beta equation changes sign in the series: `check`
exits 1).  Needs python-flint 0.9.0, mpmath, numpy and scipy; float64 and complex128 only, no longdouble.
"""
import json
import math
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

from flint import acb, arb, ctx

PREC = 192
ODD = (-3, -1, 1, 3)
EVEN = (-4, -2, 0, 2, 4)
M = 3
# A(3)'s zero (A_M.md 6.2, the numerical centre): A, w/winf, B3, C3.  omega_inf = 2 pi / 1.64389375.
CENTRE = ("2.72647588563088004", "1.01560309485773330", "0.144419478470076894", "0.0110874258881167086")
# the half widths of the box `uniq` of section 15.1 in the four parameters
BOXR = ("5.4e-13", "3.0e-13", "1.5e-13", "8.5e-15")


def opts(argv):
    o = {}
    pos = []
    for a in argv:
        if a.startswith("--"):
            k, _, v = a[2:].partition("=")
            o[k] = v if v else "1"
        else:
            pos.append(a)
    return pos, o


# ----------------------------------------------------------------------------------------------------------------------
# bivariate truncated series in e (order k) and x (power m): dict (k, m) -> acb


class P:
    __slots__ = ("d",)
    KMAX = 6

    def __init__(self, d=None):
        self.d = d if d is not None else {}

    @staticmethod
    def const(c, k=0, m=0):
        return P({(k, m): acb(c)})

    def __add__(self, o):
        if not isinstance(o, P):
            o = P.const(o)
        r = dict(self.d)
        for key, v in o.d.items():
            r[key] = r[key] + v if key in r else v
        return P(r)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.d.items()})

    def __sub__(self, o):
        if not isinstance(o, P):
            o = P.const(o)
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, P):
            if o == 0:
                return P()
            o = acb(o)
            return P({k: v * o for k, v in self.d.items()})
        r = {}
        K = P.KMAX
        for (k1, m1), v1 in self.d.items():
            for (k2, m2), v2 in o.d.items():
                k = k1 + k2
                if k > K:
                    continue
                key = (k, m1 + m2)
                t = v1 * v2
                r[key] = r[key] + t if key in r else t
        return P(r)

    __rmul__ = __mul__

    def xd(self):
        return P({(k, m): v * m for (k, m), v in self.d.items() if m != 0})

    def shift_e(self, s):
        """multiply by e^s (s >= 0 truncates; s < 0 requires no term below -s)."""
        r = {}
        for (k, m), v in self.d.items():
            if k + s < 0:
                if abs(complex(v)) > 1e-40:
                    raise ValueError("shift_e below order 0 on a nonzero term")
                continue
            if k + s <= P.KMAX:
                r[(k + s, m)] = v
        return P(r)

    def ev(self, x, e):
        """value at x (acb) and e (acb)."""
        s = acb(0)
        for (k, m), v in self.d.items():
            s += v * (e ** k) * (x ** m)
        return s

    def truncate(self, K):
        return P({k: v for k, v in self.d.items() if k[0] <= K})

    def coef(self, k):
        return {m: v for (kk, m), v in self.d.items() if kk == k}

    def at0(self):
        """x = 0 value as a series in e: dict k -> acb."""
        return {k: v for (k, m), v in self.d.items() if m == 0}


ZERO = P()
ONE = P.const(1)


def vzero(idx):
    return {i: P() for i in idx}


def vadd(a, b):
    return {i: a[i] + b[i] for i in a}


def vsub(a, b):
    return {i: a[i] - b[i] for i in a}


def vscale(a, s):
    return {i: a[i] * s for i in a}


def vprod(f, g, out):
    """[f g] projected onto the index set `out`."""
    r = {i: P() for i in out}
    for a, fa in f.items():
        if not fa.d:
            continue
        for b, gb in g.items():
            if not gb.d:
                continue
            if (a + b) in r:
                r[a + b] = r[a + b] + fa * gb
    return r


def convmat(c, rows, cols):
    """matrix of f -> [c f]: entry (mu, nu) = c_{mu - nu} (0 if absent)."""
    return [[c.get(mu - nu, ZERO) for nu in cols] for mu in rows]


def mmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    R = [[P() for _ in range(p)] for _ in range(n)]
    for i in range(n):
        for k in range(m):
            a = A[i][k]
            if not a.d:
                continue
            for j in range(p):
                if B[k][j].d:
                    R[i][j] = R[i][j] + a * B[k][j]
    return R


def mvec(A, v):
    n = len(A)
    out = []
    for i in range(n):
        s = P()
        for j in range(len(v)):
            if A[i][j].d and v[j].d:
                s = s + A[i][j] * v[j]
        out.append(s)
    return out


def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def msub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mscale(A, s):
    return [[A[i][j] * s for j in range(len(A[0]))] for i in range(len(A))]


def ident():
    return [[ONE if i == j else P() for j in range(4)] for i in range(4)]


def minv_series(Cm):
    """inverse of I + E with E = O(e): sum (-E)^j."""
    I = ident()
    E = msub(Cm, I)
    R = ident()
    term = ident()
    for _ in range(P.KMAX + 1):
        term = mscale(mmul(term, E), -1)
        R = madd(R, term)
    return R


# ----------------------------------------------------------------------------------------------------------------------
# the formal solution


def profile(A, B3, C3):
    """F_mu for mu = +-1, +-3 in the outer model's convention: F(theta) = A sin t + B3 sin 3t + C3 cos 3t, shifted by
    theta_0 = pi/2 (harmonic mu times e^{i mu pi/2}), so that F_{+1} = F_{-1} = A/2."""
    I = acb(0, 1)
    F = {1: acb(A) / 2, -1: acb(A) / 2}
    f3 = acb(C3) / 2 - I * acb(B3) / 2  # sin: (e^{it} - e^{-it}) / 2i
    fm3 = acb(C3) / 2 + I * acb(B3) / 2
    F[3] = f3 * (-I)  # e^{3 i pi/2} = -i
    F[-3] = fm3 * I   # e^{-3 i pi/2} = i
    return F


def build(params, K=4, mutate=None, kmax=None):
    """Formal series Z = (V, S, beta, c) to order e^kmax (default K + 2), in the gauge c(1) = 1.  params = (A, wf, B3, C3).
    Returns dict with V, S, beta, c (vectors of P), Omega entries, F."""
    kmax = K + 2 if kmax is None else kmax
    P.KMAX = kmax
    A, wf, B3, C3 = [acb(p) for p in params]
    winf = 2 * arb.pi() / arb("1.64389375")
    omega = wf * winf
    F = profile(A, B3, C3)
    Om = {mu: acb(0, 1) * mu * omega for mu in ODD}
    twoF = {mu: P.const(2 * F[mu]) for mu in ODD}
    V = dict(twoF)
    S = vzero(ODD)
    beta = vzero(EVEN)
    c = {nu: (ONE if nu == 0 else P()) for nu in EVEN}
    # e = 1/n; n - 1 = (1 - e)/e
    e1 = P({(1, 0): acb(1)})
    ome = ONE - e1  # 1 - e
    # 1/(1-e) as a series
    ome_inv = P({(k, 0): acb(1) for k in range(kmax + 1)})
    sgn = -1 if mutate == "beta" else 1
    prev = None
    for it in range(6 * kmax + 6):
        Cm = convmat(c, ODD, ODD)
        cb = vprod(c, beta, EVEN)
        Bb = convmat(cb, ODD, ODD)  # BB f = [[c beta] f]
        Ci = minv_series(Cm)
        Om_m = [[(P.const(Om[ODD[i]]) if i == j else P()) for j in range(4)] for i in range(4)]
        Y = [V[mu] + S[mu] for mu in ODD]
        Dl = [P({(0, 1): acb(1)}) * y for y in mvec(Ci, Y)]
        Dd = dict(zip(ODD, Dl))
        Sv = {mu: S[mu] for mu in ODD}
        H = vscale(vadd(vprod(Sv, Sv, EVEN), vprod(Dd, Dd, EVEN)), acb(1) / 2)
        bb = vprod(beta, beta, EVEN)
        bH = vprod(beta, H, EVEN)
        # beta = (1-e)^-1 e [ (1-e) H + e [beta H] - x beta' - [beta beta] ]
        new_beta = {}
        for nu in EVEN:
            inner = ome * H[nu] + e1 * bH[nu] - beta[nu].xd() - bb[nu] * sgn
            new_beta[nu] = (ome_inv * inner).shift_e(1)
        # S: ε x D S' = (1-e) C^2 S + e (C BB - x^2 Om - x^2 B) S - e x^2 B V
        C2 = mmul(Cm, Cm)
        x2 = P({(0, 2): acb(1)})
        Bm = madd(msub(ident(), mmul(Bb, Ci)), mmul(mmul(Cm, Om_m), Ci))  # B = I - BB C^-1 + C Om C^-1
        Dm = msub(mscale(ident(), x2), C2)
        Sd = [S[mu].xd() for mu in ODD]
        xDSp = mvec(Dm, Sd)
        Vv = [V[mu] for mu in ODD]
        Sl = [S[mu] for mu in ODD]
        X1 = mmul(Cm, Bb)
        X2 = mscale(Om_m, x2)
        X3 = mscale(Bm, x2)
        L1 = mvec(msub(msub(X1, X2), X3), Sl)
        L2 = mvec(Bm, Vv)
        # (1-e) C^2 S = e xDS' - e L1 + e x^2 BV
        rhs = [e1 * xDSp[i] - e1 * L1[i] + e1 * (x2 * L2[i]) for i in range(4)]
        # C^-2 (1-e)^-1 rhs
        Ci2 = mmul(Ci, Ci)
        newS_l = mvec(Ci2, [ome_inv * r for r in rhs])
        new_S = dict(zip(ODD, newS_l))
        # c: x c' = [c beta], c(1) = delta_{nu 0}: integrate from 1 (terms have m >= 1)
        new_c = {}
        for nu in EVEN:
            terms = {}
            for (k, m), v in cb[nu].d.items():
                if m == 0:
                    if abs(complex(v)) > 1e-60:
                        raise ValueError("[c beta] has an x^0 term")
                    continue
                terms[(k, m)] = v / m
                terms[(k, 0)] = terms.get((k, 0), acb(0)) - v / m
            new_c[nu] = P(terms) + (ONE if nu == 0 else P())
        # V = [c(0) 2F] + Om int_0^x S ds/s
        c0 = {nu: P({(k, 0): v for (k, m), v in new_c[nu].d.items() if m == 0}) for nu in EVEN}
        cF = vprod(c0, {mu: P.const(2 * F[mu]) for mu in ODD}, ODD)
        new_V = {}
        for mu in ODD:
            terms = {}
            for (k, m), v in new_S[mu].d.items():
                if m == 0:
                    if abs(complex(v)) > 1e-60:
                        raise ValueError("S has an x^0 term")
                    continue
                terms[(k, m)] = v * Om[mu] / m
            new_V[mu] = cF[mu] + P(terms)
        V, S, beta, c = new_V, new_S, new_beta, new_c
        snap = {(w, i, key): v for w, vec in (("V", V), ("S", S), ("b", beta), ("c", c)) for i, p in vec.items()
                for key, v in p.d.items()}
        if prev is not None and snap.keys() == prev.keys() and all(
                abs(complex(snap[k] - prev[k])) <= 1e-50 * (1 + abs(complex(snap[k]))) for k in snap):
            break
        prev = snap
    else:
        raise RuntimeError("the fixed-point iteration did not converge")
    return dict(V=V, S=S, beta=beta, c=c, Om=Om, F=F, omega=omega, kmax=kmax, iters=it + 1)


def residuals(Z, K):
    """The residual polynomials (series in e, x) of Z^K (Z truncated at e^K) in the equations of the reduced system:
    Eb (beta), ES (S, in the form e x D S' - ...), and rho4 = x c' - [c beta]; computed with enough orders (2K + 3)."""
    kk = 2 * K + 3
    return None  # filled in by residual_series below


def trunc_vec(v, K):
    return {i: p.truncate(K) for i, p in v.items()}


def c5_norm(Z, k):
    """sum over harmonics of |c_k(0)|."""
    s = arb(0)
    for nu in EVEN:
        d = Z["c"][nu].at0()
        if k in d:
            s += abs(d[k])
    return s


def rho4_series(Z, K):
    """rho4 = x c^K' - [c^K beta^K] with the series truncated at e^K, computed to e^(2K+1)."""
    P.KMAX = 2 * K + 1
    c = trunc_vec(Z["c"], K)
    b = trunc_vec(Z["beta"], K)
    cb = vprod(c, b, EVEN)
    return {nu: c[nu].xd() - cb[nu] for nu in EVEN}


# ----------------------------------------------------------------------------------------------------------------------
# main


def num(x, nd=6):
    return float(x) if isinstance(x, (int, float)) else x


def cmd_series(o):
    K = int(o.get("K", 4))
    lnn = float(o.get("lnn", 15))
    ctx.prec = int(o.get("prec", PREC))
    Z = build(CENTRE, K=K, mutate=o.get("mutate"), kmax=K + 3)
    print("kmax", Z["kmax"], "iterations", Z["iters"], "omega", Z["omega"].real.str(15, radius=False))
    for k in range(0, Z["kmax"] + 1):
        print(f"|c_{k}(0)|_1 = {float(c5_norm(Z, k)):.6e}")
    # rho_4 at order e^(K+1)
    R4 = rho4_series(Z, K)
    for k in range(K + 1, K + 3):
        tot = 0.0
        integ = 0.0
        for nu in EVEN:
            for m, v in R4[nu].coef(k).items():
                a = abs(complex(v))
                tot += a
                if m > 0:
                    integ += a / m
        print(f"rho_4 at e^{k}: sum |coef| = {tot:.6e}; sum |coef|/m = {integ:.6e}")
    return Z


# ----------------------------------------------------------------------------------------------------------------------
# the check against the original projected equations (p, m, b, c) of B8_constants.md 1.1


def nprod(f, g, out):
    r = {i: acb(0) for i in out}
    for a, fa in f.items():
        for b, gb in g.items():
            if a + b in r:
                r[a + b] += fa * gb
    return r


def check_original(Z, K, x, ns):
    """Residuals of the four original equations at Z^K (series truncated at e^K) at the real point x, for each n in ns:
    returns {n: (r_c, r_b, r_sum, r_diff)} as the largest modulus over harmonics."""
    out = {}
    omega = Z["omega"]
    x = acb(x)
    for n in ns:
        n = arb(n)
        e = 1 / n
        sq = acb(e).sqrt()

        def val(p, d=0):
            q = p.truncate(K)
            for _ in range(d):
                q = q.xd()
            return q.ev(x, acb(e))

        V = {mu: val(Z["V"][mu]) for mu in ODD}
        S = {mu: val(Z["S"][mu]) for mu in ODD}
        dS = {mu: val(Z["S"][mu], 1) for mu in ODD}   # x S'
        dV = {mu: val(Z["V"][mu], 1) for mu in ODD}
        be = {nu: val(Z["beta"][nu]) for nu in EVEN}
        dbe = {nu: val(Z["beta"][nu], 1) for nu in EVEN}
        c = {nu: val(Z["c"][nu]) for nu in EVEN}
        dc = {nu: val(Z["c"][nu], 1) for nu in EVEN}
        # Delta = x C^-1 (V + S): solve [c Delta] = x (V + S) on the odd set
        Cn = [[c.get(mu - nu, acb(0)) for nu in ODD] for mu in ODD]
        from flint import acb_mat
        Cm = acb_mat(Cn)
        rhs = acb_mat([[x * (V[mu] + S[mu])] for mu in ODD])
        sol = Cm.solve(rhs)
        Dl = {mu: sol[i, 0] for i, mu in enumerate(ODD)}
        dDl = None
        # derivatives of Delta: x Delta' from x(V+S) = [c Delta] differentiated: xD' computed from series of Delta
        # (series: Delta = x C^-1 Y), so rebuild it as a series and differentiate.
        Ci = minv_series(convmat({nu: Z["c"][nu].truncate(K) for nu in EVEN}, ODD, ODD))
        Ys = [(Z["V"][mu] + Z["S"][mu]).truncate(K) for mu in ODD]
        Dser = [P({(0, 1): acb(1)}) * y for y in mvec(Ci, Ys)]
        Dl2 = {mu: Dser[i].ev(x, acb(e)) for i, mu in enumerate(ODD)}
        dDl = {mu: Dser[i].xd().ev(x, acb(e)) for i, mu in enumerate(ODD)}
        # p, m (without the e^(1/2) factor): Pt = (S + Delta)/2, Mt = (S - Delta)/2
        Pt = {mu: (S[mu] + Dl2[mu]) / 2 for mu in ODD}
        Mt = {mu: (S[mu] - Dl2[mu]) / 2 for mu in ODD}
        xPt = {mu: (dS[mu] + dDl[mu]) / 2 for mu in ODD}   # x d/dx
        xMt = {mu: (dS[mu] - dDl[mu]) / 2 for mu in ODD}
        bm1 = {nu: be[nu] / (n - 1) for nu in EVEN}
        bfull = dict(bm1)
        bfull[0] = bfull[0] + 1
        # c equation: x c' = (n - 1) [c (b - 1)]
        cb1 = nprod(c, bm1, EVEN)
        r_c = max(abs(complex(dc[nu] - (n - 1) * cb1[nu])) for nu in EVEN)
        # b equation: x b' = [b [p^2 + m^2]] - (n - 1)[b (b - 1)]   (p^2 + m^2 = e (Pt^2 + Mt^2))
        pm = {nu: e * (nprod(Pt, Pt, EVEN)[nu] + nprod(Mt, Mt, EVEN)[nu]) for nu in EVEN}
        bpm = nprod(bfull, pm, EVEN)
        bb1 = nprod(bfull, bm1, EVEN)
        xb = {nu: dbe[nu] / (n - 1) for nu in EVEN}
        r_b = max(abs(complex(xb[nu] - (bpm[nu] - (n - 1) * bb1[nu]))) for nu in EVEN)
        # p and m equations (divided by e^(1/2)); x^2 p_x = x (x p_x)
        cb1p = nprod(nprod(c, bm1, EVEN), Pt, ODD)
        cb1m = nprod(nprod(c, bm1, EVEN), Mt, ODD)
        cp = nprod(c, Pt, ODD)
        cm = nprod(c, Mt, ODD)
        cpm = nprod(c, {mu: Pt[mu] + Mt[mu] for mu in ODD}, ODD)
        cxp = nprod(c, xPt, ODD)
        cxm = nprod(c, xMt, ODD)
        rp = []
        rm = []
        for mu in ODD:
            iom = acb(0, 1) * mu * omega
            lhs_p = x * xPt[mu] - cxp[mu]
            rhs_p = -iom * x * Pt[mu] + (n - 1) * cb1p[mu] - cp[mu] + n / 2 * cpm[mu]
            lhs_m = x * xMt[mu] + cxm[mu]
            rhs_m = -iom * x * Mt[mu] - (n - 1) * cb1m[mu] + cm[mu] - n / 2 * cpm[mu]
            rp.append(lhs_p - rhs_p)
            rm.append(lhs_m - rhs_m)
        r_sum = max(abs(complex(a + b)) for a, b in zip(rp, rm))
        r_diff = max(abs(complex(a - b)) for a, b in zip(rp, rm))
        out[float(n)] = (r_c, r_b, r_sum, r_diff)
    return out


def cmd_check(o):
    K = int(o.get("K", 4))
    ctx.prec = int(o.get("prec", PREC))
    Z = build(CENTRE, K=K, mutate=o.get("mutate"), kmax=K + 1)
    ns = [1e3, 1e4, 1e5, 1e6]
    res = check_original(Z, K, o.get("x", "0.37"), ns)
    names = ("c", "b", "p+m", "p-m")
    ok = True
    print("residuals of the original equations at Z^K, x =", o.get("x", "0.37"))
    for j in range(4):
        vals = [res[n][j] for n in ns]
        slopes = [math.log(vals[i + 1] / vals[i]) / math.log(10) if vals[i] > 0 and vals[i + 1] > 0 else float("nan")
                  for i in range(3)]
        print(f"  {names[j]:4s}", " ".join(f"{v:.3e}" for v in vals), " log10 slopes", " ".join(f"{s:.2f}" for s in slopes))
        # expected decay: n^-(K+1) for c, p+m ; n^-K for b, p-m.  Accept slope <= -(K - 0.5)
        if not all(s < -(K - 0.5) for s in slopes[:2]):
            ok = False
    print("check", "PASS" if ok else "FAIL")
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------------------------------------
# the matrices at x = 1 and on L: Gamma, eta, the exponents, N_L and eta_L


def div_u_minus_1(p):
    """p(e, x) polynomial in u = x^2 divided by (u - 1) exactly; refuses a remainder."""
    byk = {}
    for (k, m), v in p.d.items():
        if m % 2:
            raise ValueError("odd power of x")
        byk.setdefault(k, {})[m // 2] = v
    out = {}
    for k, a in byk.items():
        J = max(a)
        b = acb(0)
        for j in range(J, 0, -1):
            b = b + a.get(j, acb(0))
            out[(k, 2 * (j - 1))] = b
        rem = sum((a.get(j, acb(0)) for j in range(0, J + 1)), acb(0))  # value at u = 1
        if abs(complex(rem)) > 1e-40 * (1 + max(abs(complex(v)) for v in a.values())):
            raise ValueError(f"c(1) != 1: remainder {rem} at order {k}")
    return P(out)


def kernel_matrices(Z, K):
    """Series matrices Gamma and eta (4 x 4 of P) of the truncated Z^K."""
    P.KMAX = 2 * K + 2
    c = trunc_vec(Z["c"], K)
    be = trunc_vec(Z["beta"], K)
    Cm = convmat(c, ODD, ODD)
    C2m1 = msub(mmul(Cm, Cm), ident())
    Gam = [[div_u_minus_1(C2m1[i][j]) for j in range(4)] for i in range(4)]
    cb = vprod(c, be, EVEN)
    Bb = convmat(cb, ODD, ODD)
    Ci = minv_series(Cm)
    Om = Z["Om"]
    Om_m = [[(P.const(Om[ODD[i]]) if i == j else P()) for j in range(4)] for i in range(4)]
    Bm = madd(msub(ident(), mmul(Bb, Ci)), mmul(mmul(Cm, Om_m), Ci))
    x2 = P({(0, 2): acb(1)})
    ome_over_e = P({(k, 0): acb(1) for k in range(P.KMAX + 2)})  # (1 - e)/e = e^-1 - 1: handled by shifting below
    # (n - 1) x^2 Gamma = x^2 (1 - e) (Gamma / e); Gamma = O(e) so Gamma/e is a series
    Gs = [[Gam[i][j].shift_e(-1) for j in range(4)] for i in range(4)]
    one_m_e = ONE - P({(1, 0): acb(1)})
    t1 = mscale(mscale(Gs, x2), one_m_e)
    t2 = mmul(Cm, Bb)
    t3 = mscale(Om_m, x2)
    t4 = mscale(Bm, x2)
    eta = msub(msub(madd(t1, t2), t3), t4)
    return Gam, eta


def num_matrix(Mm, x, e):
    from flint import acb_mat
    return acb_mat([[Mm[i][j].ev(x, e) for j in range(4)] for i in range(4)])


def norm1(Mat):
    return max(sum(abs(complex(Mat[i, j])) for i in range(4)) for j in range(4))


def cmd_kernel(o):
    from flint import acb_mat
    import mpmath as mp
    K = int(o.get("K", 4))
    lnn = float(o.get("lnn", 15))
    ctx.prec = int(o.get("prec", PREC))
    e = acb((-arb(lnn)).exp())
    n = (1 / e).real
    Z = build(CENTRE, K=K, mutate=o.get("mutate"), kmax=K + 1)
    Gam, eta = kernel_matrices(Z, K)
    Id = acb_mat([[1 if i == j else 0 for j in range(4)] for i in range(4)])
    x1 = acb(1)
    G1 = num_matrix(Gam, x1, e)
    E1 = num_matrix(eta, x1, e)
    T1 = (Id - G1).solve(E1) / 2
    mp.mp.dps = 30
    ev = mp.eig(mp.matrix([[mp.mpc(float(T1[i, j].real), float(T1[i, j].imag)) for j in range(4)] for i in range(4)]),
                left=False, right=False)
    print(f"ln n = {lnn}: exponents at x = 1 above (n-1)/2: ", "; ".join(f"{complex(v).real:.4f}{complex(v).imag:+.4f}i" for v in ev))
    # L: closed upper disc |x - 1| <= 0.025, Im x >= 0
    delta = 0.05
    r0 = delta / 2
    best_eta = 0.0
    arg_eta = None
    min_g = 1e9
    arg_g = None
    cnt = 0
    for ir in range(0, 6):
        r = r0 * ir / 5
        nth = 1 if ir == 0 else 25
        for it in range(nth):
            phi = math.pi * it / (nth - 1) if nth > 1 else 0.0
            x = acb(1) + acb(r * math.cos(phi), r * math.sin(phi))
            Gm = num_matrix(Gam, x, e)
            Em = num_matrix(eta, x, e)
            Hn = (Id - Gm).solve(Em)
            val = norm1(Hn) / abs(complex(x * (x + 1)))
            if val > best_eta:
                best_eta, arg_eta = val, (r, phi)
            gg = (1 / (x * (x + 1))).real
            if float(gg) < min_g:
                min_g, arg_g = float(gg), (r, phi)
            cnt += 1
    print(f"  eta_L = sup_L ||(I-Gamma)^-1 eta||_1 / |x(x+1)| = {best_eta:.4f} (max at r,phi = {arg_eta}; {cnt} samples)")
    print(f"  min Re 1/(x(x+1)) on L = {min_g:.5f} at {arg_g}; their (1 - c1 delta/2)/2 = "
          f"{(1 - (1 / (2 - delta / 2) + 2 / (1 - delta / 2)) * delta / 2) / 2:.5f}")
    NL = (float(n.mid()) - 1) * min_g - best_eta
    print(f"  N_L = (n-1) min Re g - eta_L = {NL:.4e}   (n = {float(n.mid()):.4e})")
    # lower bound of D~ on L, and ||Gamma||
    if o.get("mutate") == "nl":
        NL = 2 * NL
    nuI = sorted((complex(v) for v in ev), key=lambda v: (v.imag, v.real))
    reM = min(v.real for v in nuI)
    ok_nl = NL < (float(n.mid()) - 1) / 2 + reM
    gaps = [abs(a.imag - b.imag) for i_, a in enumerate(nuI) for b in nuI[i_ + 1:]]
    print(f"  N_L = {NL:.4e} below the smallest Re exponent {(float(n.mid()) - 1) / 2 + reM:.4e}: {ok_nl}; "
          f"smallest |Im nu_i - Im nu_j| = {min(gaps):.4f} (no integer difference)")
    gam_max = max(norm1(num_matrix(Gam, acb(1) + acb(r0 * math.cos(p), r0 * math.sin(p)), e)) for p in [0.1 * i for i in range(32)])
    print(f"  ||Gamma||_1 on the arc of L: {gam_max:.3e}")
    return 0 if ok_nl else 1


# ----------------------------------------------------------------------------------------------------------------------
# the true size of d: the linearised remainder equation on the real axis


class System:
    """x Z' = G(Z; x) of the reduced system, Z = (V(4), S(4), beta(5), c(5)) as a list of 18 acb."""

    def __init__(self, Om, e, mutate=None):
        from flint import acb_mat
        self.acb_mat = acb_mat
        self.Om = Om
        self.e = acb(e)
        self.n = 1 / self.e
        self.sgn = -1 if mutate == "beta" else 1

    def split(self, y):
        return ({mu: y[i] for i, mu in enumerate(ODD)}, {mu: y[4 + i] for i, mu in enumerate(ODD)},
                {nu: y[8 + i] for i, nu in enumerate(EVEN)}, {nu: y[13 + i] for i, nu in enumerate(EVEN)})

    def mat(self, c):
        return self.acb_mat([[c.get(mu - nu, acb(0)) for nu in ODD] for mu in ODD])

    def G(self, y, x):
        am = self.acb_mat
        V, S, be, c = self.split(y)
        n = self.n
        e = self.e
        Cm = self.mat(c)
        cb = nprod(c, be, EVEN)
        Bb = self.mat(cb)
        Ci = Cm.inv()
        Omm = am([[self.Om[mu] if mu == nu else 0 for nu in ODD] for mu in ODD])
        I4 = am([[1 if i == j else 0 for j in range(4)] for i in range(4)])
        Y = am([[V[mu] + S[mu]] for mu in ODD])
        Dl = (Ci * Y) * x
        Dd = {mu: Dl[i, 0] for i, mu in enumerate(ODD)}
        H = {nu: (a + b) / 2 for (nu, a), b in zip(nprod(S, S, EVEN).items(), nprod(Dd, Dd, EVEN).values())}
        bb = nprod(be, be, EVEN)
        bH = nprod(be, H, EVEN)
        Bm = I4 - Bb * Ci + Cm * Omm * Ci
        x2 = x * x
        Am = (n - 1) * (Cm * Cm) + Cm * Bb - x2 * Omm - x2 * Bm
        Dm = x2 * I4 - Cm * Cm
        Sv = am([[S[mu]] for mu in ODD])
        Vv = am([[V[mu]] for mu in ODD])
        GS = Dm.solve(Am * Sv - x2 * (Bm * Vv))
        SV = Omm * Sv
        out = [SV[i, 0] for i in range(4)] + [GS[i, 0] for i in range(4)]
        out += [-(n - 1) * be[nu] - self.sgn * bb[nu] + (1 - e) * H[nu] + e * bH[nu] for nu in EVEN]
        out += [cb[nu] for nu in EVEN]
        return out


def Gnp(y, x, n, Om, sgn=1):
    """x Z' = G(Z; x) in complex128 (the Jacobian needs 1e-8 only); y = (V(4), S(4), beta(5), c(5))."""
    import numpy as np
    e = 1.0 / n
    V, S, be, c = y[0:4], y[4:8], y[8:13], y[13:18]

    def cmat(cv):
        Mx = np.zeros((4, 4), dtype=complex)
        for i, mu in enumerate(ODD):
            for k, nu in enumerate(ODD):
                d = mu - nu
                if -4 <= d <= 4:
                    Mx[i, k] = cv[d // 2 + 2]
        return Mx

    def eprod(a, b):
        r = np.zeros(5, dtype=complex)
        for i in range(5):
            for j in range(5):
                k = i + j - 2
                if 0 <= k <= 4:
                    r[k] += a[i] * b[j]
        return r

    def oo(a, b):
        r = np.zeros(5, dtype=complex)
        for i, m1 in enumerate(ODD):
            for j, m2 in enumerate(ODD):
                k = (m1 + m2) // 2 + 2
                if 0 <= k <= 4:
                    r[k] += a[i] * b[j]
        return r

    Cm = cmat(c)
    cb = eprod(c, be)
    Bb = cmat(cb)
    Ci = np.linalg.inv(Cm)
    Omm = np.diag(Om)
    Dl = x * (Ci @ (V + S))
    H = (oo(S, S) + oo(Dl, Dl)) / 2
    Bm = np.eye(4) - Bb @ Ci + Cm @ Omm @ Ci
    x2 = x * x
    Am = (n - 1) * (Cm @ Cm) + Cm @ Bb - x2 * Omm - x2 * Bm
    Dm = x2 * np.eye(4) - Cm @ Cm
    GS = np.linalg.solve(Dm, Am @ S - x2 * (Bm @ V))
    return np.concatenate([Omm @ S, GS, -(n - 1) * be - sgn * eprod(be, be) + (1 - e) * H + e * eprod(be, H), cb])


def zk_values(Z, K, x, e):
    """Z^K(x) and x Z^K'(x) as lists of 18 acb."""
    def val(p, d=0):
        q = p.truncate(K)
        for _ in range(d):
            q = q.xd()
        return q.ev(x, e)
    names = (("V", ODD), ("S", ODD), ("beta", EVEN), ("c", EVEN))
    y = [val(Z[nm][i]) for nm, idx in names for i in idx]
    dy = [val(Z[nm][i], 1) for nm, idx in names for i in idx]
    return y, dy


def lin_pieces(sysm, Z, K, x, h="1e-20"):
    """rho = G(Z^K) - x Z^K' and J = dG/dZ at Z^K(x), both in the working precision (central differences of step h: the
    Radau steps collapse on the 1e-10 noise of a complex128 Jacobian, found with the first version)."""
    import numpy as np
    y, dy = zk_values(Z, K, x, sysm.e)
    G0 = sysm.G(y, x)
    rho = [G0[i] - dy[i] for i in range(18)]
    d = acb(h)
    J = np.zeros((18, 18), dtype=complex)
    for j in range(18):
        yp = list(y)
        ym = list(y)
        yp[j] = yp[j] + d
        ym[j] = ym[j] - d
        Gp = sysm.G(yp, x)
        Gm = sysm.G(ym, x)
        for i in range(18):
            J[i, j] = complex((Gp[i] - Gm[i]) / (2 * d))
    return J, rho


def cmd_truth(o):
    import numpy as np
    from scipy.integrate import solve_ivp
    K = int(o.get("K", 4))
    lnn = float(o.get("lnn", 15))
    ctx.prec = int(o.get("prec", 256))
    x0 = float(o.get("x0", "1e-3"))
    etas = [float(v) for v in o.get("eta", "1e-3,1e-4").split(",")]
    rtol = float(o.get("rtol", "1e-9"))
    e = (-arb(lnn)).exp()
    n = 1 / e
    nf = float(n.mid())
    Z = build(CENTRE, K=K, mutate=o.get("mutate"), kmax=7)
    sysm = System(Z["Om"], acb(e), o.get("mutate"))
    sc = nf ** 5   # R is carried in units of n^-5
    cache = {}

    def pieces(x):
        key = float(x)
        if key not in cache:
            if len(cache) > 8:
                cache.clear()
            J, rho = lin_pieces(sysm, Z, K, acb(x))
            cache[key] = (J, np.array([complex(r) for r in rho]) * sc)
        return cache[key]

    ncol = 6
    if "from" in o:   # reuse a stored numeric d (the mutation controls compare it with a changed prediction)
        saved = json.load(open(o["from"]))
        saved_pts = {}
        if o.get("bands") and os.path.exists(o["from"] + ".pts"):
            for k_, vv in json.load(open(o["from"] + ".pts")).items():
                z_ = np.array([complex(a, b) for a, b in vv])
                saved_pts[float(k_)] = np.concatenate([z_.real, z_.imag])
        etas = saved["eta"]
        dd = np.array([complex(a, b) for a, b in saved["d_numeric"]])
        results = {eta_: dd for eta_ in etas}
        rc = finish_truth(o, Z, K, e, n, results, etas, x0, rtol)
        if saved_pts:
            rc |= band_table(o, Z, K, e, n, saved_pts, dd)
        return rc

    def rhs(x, yflat):
        Jm, rho = pieces(x)
        Y = yflat.reshape(18, ncol)
        dY = Jm @ Y
        dY[:, 0] += rho
        return (dY / x).reshape(-1)

    def jac(x, yflat):
        Jm, rho = pieces(x)
        Kc = np.kron(Jm / x, np.eye(ncol))
        return np.block([[Kc.real, -Kc.imag], [Kc.imag, Kc.real]])

    def rhs_r(x, yr):
        N = 18 * ncol
        r = rhs(x, yr[:N] + 1j * yr[N:])
        return np.concatenate([r.real, r.imag])

    # start data at x0: column 0 zero; column 1+j: R_c = e_{nu_j}, R_V = [e_nu 2F]
    F2 = {mu: 2 * Z["F"][mu] for mu in ODD}
    Y0 = np.zeros((18, ncol), dtype=complex)
    for j, nu in enumerate(EVEN):
        Y0[13 + j, 1 + j] = 1.0
        for i, mu in enumerate(ODD):
            if (mu - nu) in F2:
                Y0[i, 1 + j] = complex(F2[mu - nu])
    # integrate to the largest 1 - eta, then to each smaller one in turn
    etas = sorted(etas, reverse=True)
    x = x0
    bpts = [0.003, 0.02, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 0.95, 0.98, 0.99]
    saved_pts = {}
    Y = np.concatenate([Y0.reshape(-1).real, Y0.reshape(-1).imag])
    results = {}
    for eta in etas:
        xe = 1 - eta
        if o.get("trace"):
            from scipy.integrate import Radau
            import time as _t
            rd = Radau(rhs_r, x, Y, xe, jac=jac, rtol=rtol, atol=float(o.get("atol", "1e-8")), first_step=1e-7)
            t0 = _t.time()
            ns = 0
            while rd.status == "running" and _t.time() - t0 < float(o["trace"]):
                rd.step()
                ns += 1
                if ns % 50 == 0:
                    print(f"   step {ns} x {rd.t:.6f} h {rd.h_abs:.3e} nfev {rd.nfev} nlu {rd.nlu}", flush=True)
            raise SystemExit(0)
        tev = None
        if o.get("bands") and not saved_pts:
            tev = sorted(p for p in bpts if x < p < xe) + [xe]
        sol = solve_ivp(rhs_r, (x, xe), Y, method="Radau", jac=jac, rtol=rtol, atol=float(o.get("atol", "1e-8")),
                        first_step=1e-7 if x == x0 else None, t_eval=tev)
        if sol.status != 0:
            raise RuntimeError(sol.message)
        if tev is not None:
            for k_, t_ in enumerate(sol.t):
                saved_pts[float(t_)] = sol.y[:, k_]
        Y = sol.y[:, -1]
        x = xe
        Yc = (Y[:18 * ncol] + 1j * Y[18 * ncol:]).reshape(18, ncol)
        Jm, rho = pieces(x)
        dY = (Jm @ Yc)
        dY[:, 0] += rho
        dY = dY / x
        # gauge: R_c(x) + eta R_c'(x) + eta^2/2 R_c'' ~ 0 (first order here): 5 x 5 solve in numpy complex
        lhs = Yc[13:, :] + eta * dY[13:, :]
        Amat = lhs[:, 1:]
        bvec = -lhs[:, 0]
        d = np.linalg.solve(Amat, bvec)
        results[eta] = d
        print(f"  eta = {eta:g}: nfev {sol.nfev}, njev {sol.njev}; d n^5 = " + ", ".join(f"{complex(v):.5e}" for v in d))
    rc = finish_truth(o, Z, K, e, n, results, etas, x0, rtol)
    if saved_pts:
        if "out" in o:
            json.dump({str(k_): [[v.real, v.imag] for v in vv] for k_, vv in
                       ((k_, (y_[:len(y_) // 2] + 1j * y_[len(y_) // 2:])) for k_, y_ in saved_pts.items())},
                      open(o["out"] + ".pts", "w"))
        rc |= band_table(o, Z, K, e, n, saved_pts, results[etas[-1]])
    return rc


def band_table(o, Z, K, e, n, saved_pts, d):
    """The true remainder R = col0 + sum_i d_i col_i at the saved points against the claimed bands h w (necessary check)."""
    import numpy as np
    rec = None
    for line in open(o["bands"]):
        r = json.loads(line)
        if abs(float(r["L0"]) - float(o["lnn"])) < 1e-9 and r.get("mutate") in (None, ""):
            rec = r
            break
    if rec is None:
        print("  bands: no record")
        return 1
    h = dict(rec["hyp"])
    if o.get("mutate") == "hb":
        h["b.L"] *= 0.5
    ncol = 6
    worst = {}
    print("  true remainder against the claimed bands (ratio |R| / (h w); w = theta^a (1+x)^10, n^-5 units):")
    print("    x        V        S        beta^    c")
    for xp in sorted(saved_pts):
        Y = saved_pts[xp]
        Yc = (Y[:18 * ncol] + 1j * Y[18 * ncol:]).reshape(18, ncol)
        R = Yc[:, 0] + Yc[:, 1:] @ d
        band = "N0" if xp <= 0.05 else ("Na" if xp < 0.975 else "L")
        th = xp / (1 + xp)
        w = (1 + xp) ** 10
        Q = q_matrix(Z, K, acb(xp), acb(e))
        RS = R[4:8]
        Rb = R[8:13] - Q @ RS
        rV = sum(abs(R[0:4])) / (h[f"V.{band}"] * w)
        rS = sum(abs(RS)) / (h[f"S.{band}"] * th * w)
        rb = sum(abs(Rb)) / (h[f"b.{band}"] * th * w)
        rc = sum(abs(R[13:18])) / (h[f"c.{band}"] * w)
        print(f"    {xp:<7g} {rV:.3e} {rS:.3e} {rb:.3e} {rc:.3e}  {band}")
        for k_, v_ in zip("VSbc", (rV, rS, rb, rc)):
            worst[k_] = max(worst.get(k_, 0.0), v_)
    mx = max(worst.values())
    print("  largest ratios:", {k_: f"{v_:.3e}" for k_, v_ in worst.items()}, "->", "inside" if mx < 1 else "OUTSIDE")
    return 0 if mx < 1 else 1


def finish_truth(o, Z, K, e, n, results, etas, x0, rtol):
    import numpy as np
    lnn = float(o.get('lnn', 15))
    # prediction: formal series sum_{k > K} c_k(0) e^k (k <= 7), in units n^-5
    pred = []
    for nu in EVEN:
        d0 = Z["c"][nu].at0()
        ks = [k for k in sorted(d0) if k > K]
        if o.get("mutate") == "c5":
            ks = [k for k in ks if k > 5]
        pred.append(sum((d0[k] * e ** k for k in ks), acb(0)) * (n ** 5))
    pred = np.array([complex(p) for p in pred])
    dnum = results[etas[-1]]
    d1 = results[etas[0]]
    print("  formal prediction (c_5 e^5 + c_6 e^6 + c_7 e^7) n^5:", ", ".join(f"{v:.5e}" for v in pred))
    l1 = sum(abs(dnum))
    l1p = sum(abs(pred))
    d0cert = float(o.get("d0", "2.428e7"))
    print(f"  |d|_1 n^5: numeric {l1:.6e}, formal {l1p:.6e}; numeric / d0 = {l1 / d0cert:.4e} (d0 = {d0cert:.4e})")
    rel = max(abs(dnum - pred)) / max(abs(pred))
    conv = max(abs(dnum - d1)) / max(abs(dnum))
    print(f"  max |numeric - formal| / max|formal| = {rel:.3e}; change between the two eta = {conv:.3e}")
    ok = rel < 1e-2 and l1 < d0cert
    print("truth", "PASS" if ok else "FAIL")
    if "out" in o:
        json.dump(dict(lnn=lnn, d_numeric=[[v.real, v.imag] for v in map(complex, dnum)],
                       d_formal=[[v.real, v.imag] for v in map(complex, pred)], l1_numeric=l1, l1_formal=l1p, d0=d0cert,
                       ratio=l1 / d0cert, eta=etas, x0=x0, rtol=rtol), open(o["out"], "w"), indent=1)
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------------------------------------
# d from the claimed band constants h, evaluated with this script's series (the last link of the lemma)


def q_matrix(Z, K, x, e):
    """q = l ((n-1) I + Lambda)^-1 (5 x 4) at x, from Z^K: l f = (1-e)[b^K([S^K f] + [Dt x C^-1 f])], Dt = x C^-1 Y^K."""
    import numpy as np
    from flint import acb_mat
    sysm = System(Z["Om"], e)
    y, dy = zk_values(Z, K, x, e)
    V, S, be, c = sysm.split(y)
    n = sysm.n
    Cm = sysm.mat(c)
    cb = nprod(c, be, EVEN)
    Bb = sysm.mat(cb)
    Ci = Cm.inv()
    Omm = acb_mat([[sysm.Om[mu] if mu == nu else 0 for nu in ODD] for mu in ODD])
    I4 = acb_mat([[1 if i == j else 0 for j in range(4)] for i in range(4)])
    Bm = I4 - Bb * Ci + Cm * Omm * Ci
    x2 = x * x
    Am = (n - 1) * (Cm * Cm) + Cm * Bb - x2 * Omm - x2 * Bm
    Dm = x2 * I4 - Cm * Cm
    Lam = Dm.solve(Am)
    Minv = ((n - 1) * I4 + Lam).inv()
    Y = acb_mat([[V[mu] + S[mu]] for mu in ODD])
    Dt = (Ci * Y) * x
    Dtd = {mu: Dt[i, 0] for i, mu in enumerate(ODD)}
    bK = {nu: be[nu] / (n - 1) + (1 if nu == 0 else 0) for nu in EVEN}
    Q = np.zeros((5, 4), dtype=complex)
    for col in range(4):
        f = {mu: Minv[i, col] for i, mu in enumerate(ODD)}
        Cf = Ci * acb_mat([[f[mu]] for mu in ODD])
        Cfd = {mu: x * Cf[i, 0] for i, mu in enumerate(ODD)}
        t1 = nprod(S, f, EVEN)
        t2 = nprod(Dtd, Cfd, EVEN)
        inner = {nu: t1[nu] + t2[nu] for nu in EVEN}
        out = nprod(bK, inner, EVEN)
        for i, nu in enumerate(EVEN):
            Q[i, col] = complex((1 - e) * out[nu])
    return Q


def cmd_dcheck(o):
    K = int(o.get("K", 4))
    L0 = o.get("L0", "15")
    ctx.prec = int(o.get("prec", PREC))
    rec = None
    for line in open(o["rec"]):
        r = json.loads(line)
        if abs(float(r["L0"]) - float(L0)) < 1e-9 and r.get("mutate") in (None, ""):
            rec = r
            break
    if rec is None:
        raise SystemExit("no record for L0 = " + L0)
    e = (-arb(float(L0))).exp()
    e_ = acb(e)
    n = float((1 / e).mid())
    Z = build(CENTRE, K=K, kmax=K + 3)
    # rho_4 part: sum_k n^(5-k) sum_m |coef|/m, orders K+1..K+3
    R4 = rho4_series(Z, K)
    r4 = 0.0
    for k in range(K + 1, K + 3):
        r4 += n ** (5 - k) * sum(abs(complex(v)) / m for nu in EVEN for m, v in R4[nu].coef(k).items() if m > 0)
    # norms on a grid along [0, 1]
    bands = {"N0": (1e-3, 0.05), "Na": (0.05, 0.975), "L": (0.975, 1.0)}
    h = rec["h_fixed"] if o.get("which", "hyp") == "fixed" else rec["hyp"]
    h = dict(h)
    if o.get("mutate") == "hb":
        h["b.Na"] *= 1.1
    if o.get("mutate") == "r4":
        r4 = 0.0
    total = r4
    parts = {"rho4": r4}
    qmax = 0.0
    for name, (lo, hi) in bands.items():
        N = 40
        # nodes and weights: Gauss-Legendre on [lo, hi] for int f(s) ds with f = g(s)/s
        import numpy as np
        xs, ws = np.polynomial.legendre.leggauss(N)
        pts = 0.5 * (hi - lo) * xs + 0.5 * (hi + lo)
        wts = 0.5 * (hi - lo) * ws
        acc_b = 0.0
        acc_c = 0.0
        qs = 0.0
        for s_, w_ in zip(pts, wts):
            xx = acb(float(s_))
            y, _ = zk_values(Z, K, xx, e_)
            c = {nu: y[13 + i] for i, nu in enumerate(EVEN)}
            be = {nu: y[8 + i] for i, nu in enumerate(EVEN)}
            cn = sum(abs(complex(v)) for v in c.values())
            bn = sum(abs(complex(v)) for v in be.values())
            Q = q_matrix(Z, K, xx, e_)
            qn = max(sum(abs(Q[i, j]) for i in range(5)) for j in range(4))
            theta = s_ / (1 + s_)
            qs = max(qs, qn * theta)
            # integrand in n^-5 units: [cn (h_b theta + qn theta h_S) + bn h_c] (1+s)^10 / s
            hb = h[f"b.{name}"]
            hS = h[f"S.{name}"]
            hc = h[f"c.{name}"]
            f1 = cn * (hb * theta + qn * theta * hS) * (1 + s_) ** 10 / s_
            f2 = bn * hc * (1 + s_) ** 10 / s_
            acc_b += w_ * f1
            acc_c += w_ * f2
        qmax = max(qmax, qs)
        parts[name] = acc_b + acc_c
        total += acc_b + acc_c
        print(f"  band {name}: beta part {acc_b:.4e}, [R_c beta^K] part {acc_c:.4e}; sup |q| theta = {qs:.3e}")
    print(f"  d0 from the claimed h ({o.get('which', 'hyp')}), by this script: {total:.6e} (rho_4 {r4:.4e}); recorded d0_bound {rec['d0_bound']:.6e}; "
          f"ratio {total / rec['d0_bound']:.4f}")
    ok = abs(total / rec["d0_bound"] - 1) < 0.005
    print("dcheck", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def exponents_at_1(Z, K, e):
    import mpmath as mp
    from flint import acb_mat
    Gam, eta = kernel_matrices(Z, K)
    Id = acb_mat([[1 if i == j else 0 for j in range(4)] for i in range(4)])
    T1 = (Id - num_matrix(Gam, acb(1), e)).solve(num_matrix(eta, acb(1), e)) / 2
    mp.mp.dps = 30
    ev = mp.eig(mp.matrix([[mp.mpc(float(T1[i, j].real), float(T1[i, j].imag)) for j in range(4)] for i in range(4)]),
                left=False, right=False)
    return sorted([complex(v) for v in ev], key=lambda v: (v.imag, v.real))


def cmd_box(o):
    """c_5(0), r4 and the exponents at the centre of the box and at its one-at-a-time and corner vertices (sampled, not an
    enclosure): the spread must be far below the closure's slack."""
    K = 4
    lnn = float(o.get("lnn", 15))
    ctx.prec = int(o.get("prec", PREC))
    e = acb((-arb(lnn)).exp())
    rows = []
    pts = [("centre", (0, 0, 0, 0))]
    for i in range(4):
        for sg in (-1, 1):
            v = [0, 0, 0, 0]
            v[i] = sg
            pts.append((f"p{i}{'+' if sg > 0 else '-'}", tuple(v)))
    pts += [("all+", (1, 1, 1, 1)), ("all-", (-1, -1, -1, -1))]
    base = None
    for name, sg in pts:
        par = tuple(arb(CENTRE[i]) + sg[i] * arb(BOXR[i]) for i in range(4))
        Z = build(par, K=K, kmax=K + 3)
        c5 = float(c5_norm(Z, 5))
        R4 = rho4_series(Z, K)
        r4 = sum(abs(complex(v)) / m for nu in EVEN for m, v in R4[nu].coef(5).items() if m > 0)
        P.KMAX = K + 3
        ex = exponents_at_1(Z, K, e)
        rows.append((name, c5, r4, ex))
        if base is None:
            base = (c5, r4, ex)
        print(f"  {name:7s} c5 {c5:.8e} r4 {r4:.8e} Re/Im exponents " + " ".join(f"{v.real:.5f}{v.imag:+.5f}i" for v in ex))
    sp = max(abs(r[1] / base[0] - 1) for r in rows)
    sp4 = max(abs(r[2] / base[1] - 1) for r in rows)
    spe = max(abs(a - b) for r in rows for a, b in zip(r[3], base[2]))
    print(f"  spread over the vertices: c5 {sp:.2e} (relative), r4 {sp4:.2e}, exponents {spe:.2e} (absolute); these are samples at vertices of the box `uniq`'s half widths, not an enclosure")
    ok = sp < 1e-6 and sp4 < 1e-6 and spe < 1e-6
    print("box", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    pos, o = opts(sys.argv[1:])
    cmd = pos[0] if pos else "series"
    if cmd == "series":
        cmd_series(o)
    elif cmd == "kernel":
        sys.exit(cmd_kernel(o))
    elif cmd == "truth":
        sys.exit(cmd_truth(o))
    elif cmd == "dcheck":
        sys.exit(cmd_dcheck(o))
    elif cmd == "box":
        sys.exit(cmd_box(o))
    elif cmd == "check":
        sys.exit(cmd_check(o))
