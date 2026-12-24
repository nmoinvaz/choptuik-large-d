#!/usr/bin/env python3
"""Second implementation of three closure lines of Lemma LC (#364; proof/B8_algebra_review.md section 5).

Written from proof/B8_constants.md 4 (Lemma R: I1 to I3), 5 (Lemma K 3, the gains) and proof/B_chain.md 13.2 to 13.4, not from
b8m_lc.evaluate. It shares with the certificate only the inputs: the descriptor tables of the known series (b8m_atoms.atoms /
b8_gain.atoms_M: the sums of |coefficient| eps^j |x|^m), the constants h of the closing record, the kernel gains gamma_r
and the ratio ell_r = sup X^2/|x^2 - 1| of each region (b8m_lc.kernel_lc, GeoLC.ell). It shares no line of b8_alg: every bound
here is a float triple (value, |x f'|, |x (x f')'|) at one point (|x|, n_0), in mpmath at 40 digits; the region
supremum is the maximum over about 60 sample radii (a lower estimate of the true supremum of this formula: a sampled
maximum is at most the supremum). The certificate's bound is a supremum of a looser majorant (X and theta decoupled,
Lemma W's discounts), so each number here must be at most the certificate's.

Forecast, written before the run: every candidate is between 0.15 and 1.0 of the certificate's (the decoupling of X and theta and
Lemma W's discounts cost a factor 2 to 6 on the bands N0, Na; F is tight, > 0.5).

Three lines:
  (1) G1 of (I2) and the S candidate  loc + gamma * integ,  loc = sup |G1|/w,  integ = sup (|x G1'| + |x W2|)/w on the path
      regions: the line with most terms (dA0, dD D^-1, dB0, B^K R_V, rho2).
  (2) g^ of (I3) and the b candidate   sup |g^| (n_0/(n_0 - 1)) / (n w)  +  (n_0/(n_0 - 1)/n_0 + phi_delta) sup |x g^'| ... /w.
  (3) G = G1 + G2 on L (13.3): sup_L |G|/w (value only).

    python3 b8_lc_second.py M L0 [--rec=LOG] [--box=...] [--hscale=F] [--mutate=NAME] [--shares]
M = 1: the certified closing record (b8m_lc_K4.log); M = 3: a record of b8m3_lc.py scan/lip (--rec=file.jsonl, --box=uniq,
--outer=arc by default there). Prints, per line and region, the certificate's value, this value and their ratio, twice: with exact sums (at most the
certificate's; exit 1 if above) and with the certificate's own Lemma W discounts as inputs (must equal it to 1e-6 on N0, Na,
Nb and L, and lie in [0.9, 1] on F, where the certificate's sup is taken over a box with theta = 1 and the rho route).
Mutations (exit 1): rho2 (drop rho_2 from G1), dD (drop the dD D^-1 term), Gdrop (drop G2 on L). At the certificate's h the last two terms are
1e-26 of their sums (rho_2 is all of G1), so they show only with --hscale=1e25 or more.
"""
import json
import sys
import mpmath as mpm
from flint import arb

mp = mpm.mp
mp.dps = 40
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUTS = [OPTS.get("mutate", "")]
MUT = OPTS.get("mutate", "")
FORECAST_LO = mpm.mpf("0.15")
BOXES = {}


# ---- triples (v, d, d2): |f|, |x f'|, |x (x f')'|; d, d2 None when unknown
def T(v, d=None, d2=None):
    return (mpm.mpf(v), None if d is None else mpm.mpf(d), None if d2 is None else mpm.mpf(d2))


def add(*a):
    v = sum(t[0] for t in a)
    d = None if any(t[1] is None for t in a) else sum(t[1] for t in a)
    d2 = None if any(t[2] is None for t in a) else sum(t[2] for t in a)
    return (v, d, d2)


def mul(*a):
    out = a[0]
    for b in a[1:]:
        f, g = out, b
        v = f[0] * g[0]
        d = None if f[1] is None or g[1] is None else f[1] * g[0] + f[0] * g[1]
        d2 = None if None in (f[1], g[1], f[2], g[2]) else f[2] * g[0] + 2 * f[1] * g[1] + f[0] * g[2]
        out = (v, d, d2)
    return out


def sc(a, s):
    return (a[0] * s, None if a[1] is None else a[1] * s, None if a[2] is None else a[2] * s)


def inv(g, lower):
    """1/g from a lower bound of |g|"""
    if not lower > 0:
        raise ValueError("lower bound of a divisor not positive")
    il = 1 / lower
    d = None if g[1] is None else g[1] * il * il
    d2 = None if g[1] is None or g[2] is None else g[2] * il * il + 2 * g[1] * g[1] * il ** 3
    return (il, d, d2)


class Pt:
    """the known quantities at |x| = r, n = n_0 for one region"""

    def __init__(self, D, C, r, n, ell, K, box=None):
        self.r, self.n, self.K = mpm.mpf(r), mpm.mpf(n), K
        self.X = 1 + self.r
        self.th = self.r / self.X
        r_, n_ = self.r, self.n

        def ev(nm):
            d = D.get(nm)
            if d is None:
                return None
            if box is not None:
                # --lw: Lemma W's band discounts instead of the exact sum (the certificate's own bound as a function of the point)
                m0, w = d["m0"], d["w"]
                jmin = min(j for j, _ in d["coef"])
                tot = sum((mpm.mpf(str(v.upper().str(40, radius=False))) * box["thhi"] ** (m - m0) * box["Xlo"] ** (m - 2 * j - w)
                           * box["rho"] ** (j - jmin) for (j, m), v in d["coef"].items()), mpm.mpf(0))
                return (r_ / (1 + r_)) ** m0 * (1 + r_) ** w * ((1 + r_) ** 2 / n_) ** jmin * tot
            return sum((mpm.mpf(str(v.upper().str(40, radius=False))) * n_ ** (-j) * r_ ** m for (j, m), v in d["coef"].items()),
                       mpm.mpf(0))

        def tab(name):
            return (ev(name), ev("x" + name + "'"), ev("x(x" + name + "')'"))
        self.tab = tab
        x = T(r_, r_, r_)
        self.x = x
        self.x2 = T(r_ ** 2, 2 * r_ ** 2, 4 * r_ ** 2)
        self.eps = T(1 / n_, 0, 0)
        self.nf = n_ / (n_ - 1)
        self.eps1 = T(self.nf / n_, 0, 0)
        self.nm1 = T(n_, 0, 0)
        self.Om = T(mpm.mpf(str(C["absw"].upper().str(30, radius=False))), 0, 0)
        self.half, self.two, self.one = T(mpm.mpf(1) / 2, 0, 0), T(2, 0, 0), T(1, 0, 0)
        cm1 = tab("c-1")
        self.cK = add(self.one, cm1)
        self.cK_lo = 1 - cm1[0]
        self.iCK = inv(self.cK, self.cK_lo)
        Gam = tab("Gamma")
        omG = add(self.one, Gam)
        omG_lo = 1 - Gam[0]
        dm1 = (ev("det-1"), ev("xdet'"), ev("x(xdet')'"))
        iDet = inv(add(self.one, dm1), 1 - dm1[0])
        etaT = mul(tab("Neta"), iDet)
        x2m1 = T(r_ ** 2 + 1, 2 * r_ ** 2, 4 * r_ ** 2)
        x2m1_lo = self.X ** 2 / ell
        self.DK = mul(x2m1, omG)
        self.DK_lo = x2m1_lo * omG_lo
        self.AK = add(mul(self.nm1, omG), mul(self.x2, etaT))
        rel = Gam[0] + (1 + Gam[0]) / n_ + self.x2[0] * etaT[0] / n_
        self.AK_lo = n_ * (1 - rel)
        self.iDK = inv(self.DK, self.DK_lo)
        self.iAK = inv(self.AK, self.AK_lo)
        cb = tab("cb")
        self.MK = cb
        self.BK = add(self.one, mul(cb, self.iCK), mul(self.cK, self.Om, self.iCK))
        self.bK = tab("beta")
        self.bbK = add(self.one, mul(self.bK, self.eps1))
        self.DltX = mul(self.iCK, tab("Y"))
        self.Dlt = mul(x, self.DltX)
        e = mul(add(self.Om, self.BK, mul(self.cK, tab("cb/x2"))), self.eps1)
        ope = add(self.one, e)
        iope = inv(ope, 1 - e[0])
        self.ellx2 = mul(self.bbK, add(tab("S/x2"), mul(self.DltX, self.iCK)))
        self.q = mul(self.ellx2, iope, self.DK, self.eps1)
        self.xq = (self.q[1], self.q[2], None)
        self.iope = iope
        self.SK, self.VK, self.YK = tab("S"), tab("V"), tab("Y")
        self.Dl = tab("Dl")
        # |x tau_v'| and |x c'| with their derivatives are the tables named "xtauv'", "x(xtauv')'" and "xc-1'", "x(xc-1')'"
        self.xtauv = (ev("xtauv'"), ev("x(xtauv')'"), None)
        self.xc = (ev("xc-1'"), ev("x(xc-1')'"), None)
        rho4, tauD, tauv, taub = tab("rho4"), tab("tauD"), tab("tauv"), tab("taub")
        rho2 = add(mul(self.x2, rho4, self.iCK, self.YK), mul(self.cK, tauD), mul(x, self.xtauv),
                   mul(x, self.xc, self.iCK, tauv), mul(x, self.cK, self.Om, self.iCK, tauv))
        if MUTS[0] == "rho2":
            rho2 = T(0, 0, 0)
        self.rho2 = rho2
        self.rho3 = add(taub, mul(self.bbK, self.iCK, tauv, add(self.Dlt, self.Dl), self.half))
        self.rho4 = rho4
        self.Gam = Gam
        self.gm = Gam[0]
        self.D = D

    def w(self, theta=True):
        K = self.K
        return (self.th if theta else 1) * self.X ** (2 * K + 2) * self.n ** (-(K + 1))


def build(P, RS, RbH, Rc, RV, onL=False):
    """Lemma R (I2), (I3): the bounds of G1, W2, x g_S and g^ from the hypothesis triples"""
    x, x2, one, two = P.x, P.x2, P.one, P.two
    Rb = add(RbH, mul(P.q, RS))
    Rb0 = mul(P.q, RS)
    c = add(P.cK, Rc)
    c_lo = P.cK_lo - Rc[0]
    c = (c[0], c[1], None)
    iC = inv(c, c_lo)
    S, V, Y = add(P.SK, RS), add(P.VK, RV), add(P.YK, RV, RS)
    dC = Rc
    dD = mul(add(mul(P.cK, two), Rc), Rc)
    DK_lo, D_lo = P.DK_lo, P.DK_lo - dD[0]
    D = add(P.DK, dD)
    D = (D[0], 2 * x2[0] + 2 * c[0] * c[1] if c[1] is not None else None, None)
    iD = None if onL else inv(D, D_lo)
    RcbK = mul(Rc, P.bK)

    def AB(Rbx):
        cRb = mul(c, Rbx)
        dB = add(mul(add(cRb, RcbK), iC), mul(P.MK, iC, dC, P.iCK), mul(dC, P.Om, iC), mul(P.cK, P.Om, iC, dC, P.iCK))
        dA = add(mul(P.nm1, dD), mul(dC, P.MK), mul(c, add(cRb, RcbK)), mul(x2, dB))
        return dA, dB
    dA0, dB0 = AB(Rb0)
    A0, B0 = add(P.AK, dA0), add(P.BK, dB0)
    if onL:                    # the L-entries of D^-1 are never used (13.3 replaces them)
        return dict(Rb=Rb, c=c, iC=iC, S=S, V=V, Y=Y, Mh=mul(c, RbH), dA0=dA0, dB0=dB0, A0=A0, B0=B0, RVt=RV)
    dDterm = mul(dD, iD, add(mul(A0, S), mul(x2, B0, V)))
    if MUTS[0] == "dD":            # the term is below 1e-12 of G1 at n_0: only a large factor is seen
        dDterm = T(0, 0, 0)
    G1 = mul(P.iAK, add(mul(dA0, S), dDterm, mul(x2, add(mul(dB0, V), mul(P.BK, RV))), P.rho2))
    Mh = mul(c, RbH)
    xinv = inv(x, x[0])
    W2 = mul(iD, xinv, add(mul(c, Mh, S), mul(x2, Mh, iC, Y)))
    xgS = add(mul(P.iDK, P.AK, G1), mul(x, W2))
    Dl = mul(x, iC, Y)
    H = mul(add(mul(S, S), mul(Dl, Dl)), P.half)
    dDl = add(mul(x, iC, add(RV, RS)), mul(iC, dC, P.Dlt))
    g3 = mul(P.bbK, add(mul(RS, RS, P.half), mul(add(mul(x, iC, RV), mul(iC, dC, add(mul(x, P.iCK, RS), P.Dlt))), P.Dlt),
                       mul(dDl, dDl, P.half)))
    return dict(Rb=Rb, c=c, iC=iC, G1=G1, W2=W2, xgS=xgS, D=D, iD=iD, S=S, V=V, Y=Y, Mh=Mh, H=H, g3=g3, dD=dD, A0=A0, B0=B0,
                dA0=dA0, dB0=dB0, Dl=Dl, RVt=RV)


def gbeta(P, R, RS, RV, qxgS):
    Rb, H, g3 = R["Rb"], R["H"], R["g3"]
    return add(mul(Rb, add(mul(P.bK, P.two), Rb)), mul(P.eps, Rb, H), g3, mul(P.xq, RS), qxgS, P.rho3)


def sample_radii(lo_, hi_, m=30):
    lo_, hi_ = mpm.mpf(lo_), mpm.mpf(hi_)
    a = lo_ if lo_ > 0 else mpm.mpf(10) ** -9
    pts = {lo_ if lo_ > 0 else a, hi_}
    for i in range(1, m):
        pts.add(a * (hi_ / a) ** (mpm.mpf(i) / m))
        pts.add(lo_ + (hi_ - lo_) * i / m)
    return sorted(pts)


def tri(v, d):
    return (mpm.mpf(v), mpm.mpf(d), None)


def point_values(P, hk, h, absw):
    """pass 1 (values) then pass 2: the dict of build() at one point with the hypothesis constants of band hk"""
    w, w1 = P.w(True), P.w(False)
    hS, hb, hc, hV = (mpm.mpf(str(h[s][hk].upper().str(40, radius=False))) for s in ("S", "b", "c", "V"))
    RS1, RbH1, Rc1 = T(hS * w), T(hb * w), T(hc * w1)
    RV1 = (hV * w1, absw * hS * w, None)
    R1 = build(P, RS1, RbH1, Rc1, RV1)
    Fc1 = add(mul(Rc1, add(P.bK, R1["Rb"])), mul(P.cK, R1["Rb"]), P.rho4)
    D0S = P.AK[0] * P.iDK[0] * (RS1[0] + R1["G1"][0]) + P.x[0] * R1["W2"][0]
    qxgS1 = mul(P.q, R1["xgS"])
    gb1 = gbeta(P, R1, RS1, RV1, qxgS1)
    D0b = gb1[0] + P.nm1[0] * RbH1[0]
    D0c = Fc1[0]
    D0V = absw * hS * w
    RS, RbH, Rc, RV = (RS1[0], D0S, None), (RbH1[0], D0b, None), (Rc1[0], D0c, None), (RV1[0], D0V, None)
    R2 = build(P, RS, RbH, Rc, RV)
    Fc2 = add(mul(Rc, add(P.bK, R2["Rb"])), mul(P.cK, R2["Rb"]), P.rho4)
    qxgS = mul(P.q, R2["xgS"])
    gb = gbeta(P, R2, RS, RV, qxgS)
    return dict(R2=R2, Fc2=Fc2, gb=gb, RS=RS, RbH=RbH, Rc=Rc, RV=RV, w=w, w1=w1)


def second(geo, kc, h, K, n0, LW):
    """loc, int, candidates of the S and b lines per target region, and sup_L |G|/w, all pointwise"""
    D, C = geo.D, geo.C
    n = mpm.mpf(str(n0.mid().str(40, radius=False)))
    absw = mpm.mpf(str(C["absw"].upper().str(30, radius=False)))
    f = lambda a: mpm.mpf(str(arb(a).mid().str(40, radius=False)))
    r1, xa, xF = f(geo.r1), f(geo.xa), f(geo.xF)
    d2 = f(geo.d2)
    Rout = f(geo.Rout)
    ell = {k: f(v) for k, v in geo.ell.items()}
    import b8_alg as EA
    for rk in ("N0", "Na", "Nb", "F", "Ra", "Rb", "L"):
        bx = EA.BOX[rk]
        BOXES[rk] = dict(thhi=f(bx["thhi"]), Xlo=f(bx["Xlo"]), rho=f(bx["rho"]))
    nf = n / (n - 1)
    # (name, rmin, rmax, band whose h applies, ell key); the ray parts Ra and Rb carry the band's own h at each radius
    BANDS = {"N0": (0, r1, "N0", "N0"), "Na": (r1, xa, "Na", "Na"), "Nb": (xa, xF, "Nb", "Nb"), "F": (xF, Rout, "F", "F"),
             "Ra0": (0, r1, "N0", "Ra"), "Ra1": (r1, xa, "Na", "Ra"), "Rb": (xa, xF, "Nb", "Rb")}
    PATH_P = {"N0": ("N0",), "Na": ("Ra0", "Ra1", "Na"), "Nb": ("Ra0", "Ra1", "Rb", "Nb"), "F": ("Ra0", "Ra1", "Rb", "F")}
    PATH_Q = {"N0": ("N0",), "Na": ("N0", "Na"), "Nb": ("N0", "Na", "Nb"), "F": ("N0", "Na", "Nb", "F")}
    loc, integ, gl, gi = {}, {}, {}, {}
    for nm, (a, b, hk, ek) in BANDS.items():
        L = I = GL = GI = mpm.mpf(0)
        for r in sample_radii(a, b):
            P = Pt(D, C, r, n, ell[ek], K, box=BOXES[ek] if LW else None)
            v = point_values(P, hk, h, absw)
            G1, W2, gb, w = v["R2"]["G1"], v["R2"]["W2"], v["gb"], v["w"]
            L = max(L, G1[0] / w)
            I = max(I, (G1[1] + P.x[0] * W2[0]) / w)
            GL = max(GL, gb[0] * nf / n / w)
            GI = max(GI, gb[1] * nf / n / w)
        loc[nm], integ[nm], gl[nm], gi[nm] = L, I, GL, GI
    out = {}
    for r in ("N0", "Na", "Nb", "F"):
        gam = mpm.mpf(str(kc[{"N0": "gN0", "Na": "gNa", "Nb": "gNb", "F": "gF"}[r]].upper().str(30, radius=False)))
        out[("S", r)] = loc[r] + gam * max(integ[s] for s in PATH_P[r])
        fac = nf / n + f(geo.phid)
        out[("b", r)] = gl[r] + fac * max(gi[s] for s in PATH_Q[r])
        out[("loc", r)] = loc[r]
        out[("int", r)] = max(integ[s] for s in PATH_P[r])
    out[("GL",)] = second_L(geo, D, C, n, h, K, absw, ell, d2, LW)
    return out


def second_L(geo, D, C, n, h, K, absw, ell, d2, LW):
    """sup over L of |G1L + G2L|/w (B_chain.md 13.3), values only"""
    f = lambda a: mpm.mpf(str(arb(a).mid().str(40, radius=False)))
    pts = sample_radii(1 - d2, 1 + d2)
    Ps = {r: Pt(D, C, r, n, mpm.mpf(10) ** 6, K, box=BOXES['L'] if LW else None) for r in pts}
    hv = {s: mpm.mpf(str(h[s]["L"].upper().str(40, radius=False))) for s in ("S", "b", "c", "V")}
    vals = {}
    for r, P in Ps.items():
        w, w1 = P.w(True), P.w(False)
        RS, RbH, Rc, RV = T(hv["S"] * w), T(hv["b"] * w), T(hv["c"] * w1), T(hv["V"] * w1)
        R = build(P, RS, RbH, Rc, RV, True)
        Fc = add(mul(Rc, add(P.bK, R["Rb"])), mul(P.cK, R["Rb"]), P.rho4)
        vals[r] = (R, Fc[0], P, w)
    rcp = max(v[1] for v in vals.values()) / (1 - d2)
    cKv = max(v[2].cK[0] for v in vals.values())
    Rcv = max(hv["c"] * v[2].w(False) for v in vals.values())
    ddv = (2 * cKv + Rcv) * rcp
    gm = max(v[2].gm for v in vals.values())
    lDt = (2 - d2) * (1 - gm) - ddv
    if not lDt > 0:
        raise ValueError("Dt lower bound on L")
    iDt = 1 / lDt
    DtK = (2 + d2) * (1 + gm)
    best = mpm.mpf(0)
    for r, (R, fc, P, w) in vals.items():
        S, V, Y, c, iC, Mh = R["S"], R["V"], R["Y"], R["c"], R["iC"], R["Mh"]
        inner = add(mul(R["dA0"], S), sc(add(mul(R["A0"], S), mul(P.x2, R["B0"], V)), ddv * iDt),
                    mul(P.x2, add(mul(R["dB0"], V), mul(P.BK, RVof(R))), ), P.rho2)
        G1L = mul(P.iAK, inner)
        G2L = sc(mul(P.iAK, add(mul(c, Mh, S), mul(P.x2, Mh, iC, Y))), DtK * iDt)
        G = G1L[0] + G2L[0] * (0 if MUTS[0] == "Gdrop" else 1)
        best = max(best, G / w)
    return best


def RVof(R):
    return R["RVt"]


def main():
    M = int(POS[0])
    L0 = POS[1]
    sys.argv = [sys.argv[0]]
    import b8m_lc as LC
    if M == 1:
        log = OPTS.get("rec", "b8m_lc_K4.log")
        rec = None
        for line in open(log):
            r = json.loads(line)
            if r.get("closes") and abs(r["L0"] - float(L0)) < 1e-9 and not r.get("mutate") and r.get("outer", "full") == "full":
                rec = r
        at = LC.AT.atoms(4, rec["rA"], rec["rW"])
        geo = LC.GeoLC(4, L0, xa=OPTS.get("xa", rec.get("xa", "1.5")), atoms=at)
    else:
        import b8m3_lc as L3
        rec = None
        for line in open(OPTS["rec"]):
            r = json.loads(line)
            if r.get("closes") and abs(float(r["L0"]) - float(L0)) < 1e-9 and r.get("M", 1) == M and "hyp" in r and not r.get("mutate"):
                rec = r
        at = L3.atoms_for(M, 4, rec.get("box", OPTS.get("box", "uniq")))[0]
        geo = LC.GeoLC(4, L0, xa=rec.get("xa", "1.5"), atoms=at, outer=rec.get("outer", "full"), gamma0=rec.get("gamma0", "0.3"))
    if "shares" in OPTS:        # how much of G1 is rho_2: the share of the dD D^-1 term and of rho_2 at three points
        hs0 = LC.unflat({s: arb(repr(v)) for s, v in rec["hyp"].items()})
        f0 = lambda a: mpm.mpf(str(arb(a).mid().str(40, radius=False)))
        n_ = f0(geo.n0)
        for band, rr in (("Na", "1.2"), ("Nb", "10"), ("N0", "0.04")):
            r_ = mpm.mpf(rr)
            P = Pt(geo.D, geo.C, r_, n_, f0(geo.ell[band]), 4)
            v = point_values(P, band, hs0, f0(geo.C["absw"]))["R2"]
            dDt = mul(v["dD"], v["iD"], add(mul(v["A0"], v["S"]), mul(P.x2, v["B0"], v["V"])))
            print(f"{band} |x| = {rr}: dD D^-1 (...) / G1 = {mpm.nstr(P.iAK[0] * dDt[0] / v['G1'][0], 3)}, "
                  f"rho2 / G1 = {mpm.nstr(P.iAK[0] * P.rho2[0] / v['G1'][0], 3)}")
        return 0
    hs = arb(OPTS.get("hscale", "1"))       # --hscale=1e25: every constant h but the band F's times this, so that the remainder terms that are
    h = LC.unflat({s: arb(repr(v)) * (1 if s.endswith(".F") else hs) for s, v in rec["hyp"].items()})     # 1e-26 of the sums at the certificate's h count
    k = LC.known_lc(geo)
    kc = LC.kernel_lc(geo, k)
    o = LC.evaluate(geo, k, kc, h, verbose=True)
    bad = 0
    ref = {}
    if MUT:           # what the mutation changes: the unmutated values first
        mm, MUTS[0] = MUTS[0], ""
        ref = {lw: second(geo, kc, h, 4, geo.n0, lw) for lw in (False, True)}
        MUTS[0] = mm
    for lw in (False, True):
        mine = second(geo, kc, h, 4, geo.n0, lw)
        if MUT:
            moved = [k for k in mine if ref[lw][k] and abs(mine[k] / ref[lw][k] - 1) > mpm.mpf(10) ** -6]
            print(f"mutation {MUT}: {len(moved)} of {len(mine)} values move by more than 1e-6 relative ({'Lemma W' if lw else 'exact'} mode)")
            bad += bool(moved)
        print(f"M = {M}, ln n_0 = {L0}, {'Lemma W discounts of the certificate (must equal it)' if lw else 'exact sums |coef| eps^j |x|^m (at most the certificate)'}: "
              f"the certificate's value, this implementation's, their ratio")
        for key, mv in mine.items():
            if key[0] in ("S", "b"):
                cv = max(o["cand"][key])
            elif key[0] == "GL":
                cv = o["diag"]["GL"]
            else:
                cv = o["diag"][f"{'loc' if key[0] == 'loc' else 'int'}_{key[1]}"]
            cvf = mpm.mpf(str(cv.upper().str(30, radius=False)))
            ratio = mv / cvf if cvf > 0 else mpm.inf
            if not lw:
                note = "" if ratio <= 1 else "   <-- ABOVE THE CERTIFICATE"
                if ratio < FORECAST_LO:
                    note += "   (below the forecast 0.15)"
            else:
                far = key[-1] == "F"
                scaled = float(arb(OPTS.get("hscale", "1"))) != 1.0
                if far:
                    ok = mpm.mpf("0.9") <= ratio <= 1 + mpm.mpf(10) ** -6
                elif scaled:       # the remainder terms count: the certificate's sup decouples X and theta in them, so a little above
                    ok = 1 - mpm.mpf(10) ** -5 <= ratio <= 1 + mpm.mpf(10) ** -9
                else:
                    ok = abs(ratio - 1) < mpm.mpf(10) ** -6
                note = "" if ok else "   <-- DIFFERS"
            bad += ("ABOVE" in note) or ("DIFFERS" in note)
            print(f"  {'/'.join(key):8s} cert {mpm.nstr(cvf, 6):>12} mine {mpm.nstr(mv, 6):>12} ratio {mpm.nstr(ratio, 12)}{note}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
