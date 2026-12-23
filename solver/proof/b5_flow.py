#!/usr/bin/env python3
"""B5(1) in its exact-flow form, M = 1, in ball arithmetic (proof/B_chain.md section 16; #366).

What is computed. W = Y_out - Y_in in the state Y = (P, Phi, C) (7 complex components) along the path of n0_flow.py: the ray
arg z = alpha = pi/2 + kappa from |z| = z0 to |z| = u*, then the arc |z| = u* down to the real axis, cut into panels (ray: steps
of --dU in U = 1/|z|; arc: steps of --dth in arg z). On a panel, with sigma the distance from the panel's end,
    B(sigma) = (dz/ds) (dF_0/dY without its fast term)   a power series in sigma (exact series arithmetic on Y_N, the formal
                                                          series; coefficients are balls over the parameter box K_f),
    X(sigma) = Phi(z_end <- z(sigma)),  X' = X (a E_Phi + B),  a = (dz/ds)/(2 z^2) exactly,  solved by Taylor coefficients
               with the majorant tail exp(int ||A_m|| sigma^m),
    T = X(h) the transition matrix of the panel,  hk = int_0^h |X| Fb ds  the response to the forcing bound Fb (Taylor shifts),
and x_{k+1} = |T| x_k + hk from the data x_0 at z0 (Lemma B5(1) at the outer radius z0). The tail of the series of B (Cauchy on a
disc of radius --rcf h) and the tube of lemma S and the bootstrap ball (Cauchy on the polydisc r_Y) enter as an entrywise radius.

THEOREM (what the numbers prove). Let n >= e^{L0}, L0 >= 73.89, and p in K_f (half-width --boxre, --boxim round x^, default 1.2e-9,
a box that contains Theorem A's box X). Assume
  (H8)   the data delta of --h8log (B8's, for the offset d0 = 1e7) and Braaksma's theorem as in B5(1);
  (B5)   Lemma B5(1) at the working radius Z_B of --b5 (default b5_bounds_k0.3_Z0.0089.json, Z_B = 0.0089): |W_j| <= x^c_j m_j / n on
         the region of its edge Z_B cos(kappa), and its constants R_Phi, R_C, T_F, ell (the crude ball, the forcing, the eps-parts).
         The whole path (the ray to u*, the arc |z| = u*) is on that region: u* <= Z_B cos(kappa), checked in ball arithmetic;
  (B5')  Lemma B5(1) with the fixed outer edge z0 (B5_inner.md section 4), whose working radius is Z' = z0 / cos(kappa) rounded up
         to 7 decimals (0.0020936; the run b5_bounds.py makes inside this script, stored with --b5p): |W_j(z0 e^{i alpha})| <=
         x'_j m_j / n. Its edge is Z' cos(kappa) >= z0, checked in ball arithmetic: the start of the path is on the ray of the region.
         With Z' = z0 (--mutate=oldradius) the ray reaches only |z| = z0 cos(kappa) = 0.00191 and the script exits 1.
Then for every p in K_f,  n |W_j(z)| <= x_j(z) on the path, in particular at u*, with x the vector in the output.
Proof. On the path W solves W' = F_eps(Y_in + W) - F_0(Y_in) exactly. Split it into [F_0(Y_in + W) - F_0(Y_in)] + [eps-parts of
the difference] + eps f(z), f the residual of Lemma 3. The first bracket is (int_0^1 DF_0(Y_in + tW) dt) W. DF_0 is evaluated at
Y_N (the formal series), and the difference to the matrix at Y_in + tW (the tube eta of lemma S plus the ball of radius x^c eps
of B5(1)) is bounded by Cauchy's estimate over the polydisc of radius r_Y: that is the second derivative over the bootstrap
ball, and it is inside the entrywise radius radB. The eps-parts, the residual and the theta column of the C row (x^c_theta from
B5(1)) enter the forcing Fb as B5(1)'s own matrix L has them. Variation of constants on a panel gives
|W(z_end)| <= |T| |W(z_start)| + int |X| Fb |ds|, T and X from the enclosures of the series. Induction from x_0. QED.

    python3 b5_flow.py [--L0=84] [--z0=0.002] [--ustar=0.00850084] [--dU=16] [--dth=0.15] [--L=80] [--rcf=1.5] [--rY=0.2] [--pp=640]
                       [--b5=b5_bounds_k0.3_Z0.0089.json] [--h8log=b8m_h8_K4_L73.89_d0_1e7_zb0.0089.json] [--json=out.json]
                       [--csv=data/b5_flow.csv] [--flowcsv=data/n0_flow.csv] [--b5p=B5' record] [--node=0.5] [--nodearc=0.01]
                       [--jacpts=20] [--jaconly] [--nocompare]
        The defaults are the record of B_chain.md section 16 (u* = 0.00850084; for u* = 0.0081 pass --L0=85 --ustar=0.0081
        --b5=b5_bounds_k0.3_Z0.0085.json --h8log=b8m_h8_K4_L73.89_d0_1e7.log --flowcsv=data/n0_flow.csv). --node and --nodearc are
        the widths (in U on a ray panel, in rad on an arc panel) of the pieces on which |X| is enclosed for the forcing integral:
        smaller pieces give a smaller bound and a longer run.
        The first thing the run does, after the region checks, is the Jacobian check: the flow's matrix (the series of each panel
        at sigma = 0, h/2, h in turn, and the cell matrix of the sup bound) against central differences of the field
        (b5_formulas.zG0, P' = Phi/(2z), C' = [C E0]/2, with the fast term left out) at --jacpts points of the path, block by block
        (P, Phi, C rows and columns), at the box centre; each block's relative error must be at most 1e-12 (it is 1e-20 at most:
        ball arithmetic's midpoint at second order in the box width), else exit 1. --jaconly stops after it.
        --cont --r1=R1 (section 17 of the note): the crude ball of B5(1) is replaced by a bootstrap along a path whose radius never
        decreases: the ray to |z| = R1, then the logarithmic spiral |z| = u* e^{-c theta}, c = ln(u*/R1)/alpha, down to arg z = 0
        (c = 0 is the arc). W is bounded by the flow while |W_j| <= 2 x_j m_j / n holds on the path so far; the ball XBALL
        (--xball, 2e7: |W_j| / m_j <= XBALL / n, every component) must be at least 20 times the largest x_j/m_j of the run (else exit 1),
        and the theta component is bounded along the path by its own kernel: x_theta = x'_v + 2 T_F / sin(phi) + ..., sin(phi) = c / sqrt(1 + c^2) on the spiral and 1 on the ray (so the C row uses the smaller
        bound on the ray panels).
        --b5 is then a b5_bounds.py record at Z >= u* made with --vtlip (constants only: its super-solution is not read).
        --tube=path|disc (default path with --cont, disc without): lemma S's tube is bounded only on its domain D (A_certify.md 11.3).
        path: Delta = Y+ - Y_N is read at the points of the path only (the exact test of D on every panel, `in_domain_polar`, exits 1
        when a panel leaves D), the series of B_N (Y_N, a polynomial) is a Taylor model whose tail is Cauchy on a disc of radius rcf h
        (no tube there), and the tube, the state ball and the second-order terms enter as an entrywise radius E bounded at the path's
        points (Cauchy in the state on the polydisc r_Y); X = G X_bar with ||G - I|| <= exp(int 7 radE ||X_bar|| ||X_bar^-1||) - 1
        (`perturbation_factor`, B_chain.md 17.6). The panels are the ones that disc builds (they shrink near the end); the discs
        do not restrict them. disc: the old code (series discs kept inside |z| <= 0.0091446; a disc that leaves it, or a path with u*
        above Z or above that radius, exits 1), so that the stored records reproduce. Without --cont nothing changes.
        --mutate=ball1 (with --base=<a cont record>) takes XBALL = the record's largest x/m, i.e. 1 x in place of 2 x, and must exit 1.
        --mutate=pathout (the last panel ends 0.02 rad below the real axis) exits 1; --mutate=tube1e12 (the tube x 1e12, or x --tubefac=F) must move
        the sum (compare with the unmutated record: `--base=`); `python3 b5_flow.py pertcheck` is the planted check of the perturbation
        factor, `--mutate=pertdiv` (epsG / 1000) makes it fail.
        exit 0 when the checks pass: x >= n0_flow's value (data/n0_flow.csv, sup_cert row) and x >= the actual |Z1| of n0_inner.py
        at every panel end; the forcing bound >= the true forcing (n0_inner's values); the Cauchy allowance of the tube >= the
        actual sensitivity of B; x < the majorant's sum of x_Phi/u* (b5_jump.py without --flow); the flags of the inputs
    data/n0_flow_u0.0085.csv and data/n0_flow_u0.0087_0.0091.csv are n0_flow.py's output (run --M=1 --ustar=0.00850084 --cert --mode=sup
    --csv=...; run --M=1 --ustar=0.0087,0.0091 --mode=sup, then merge), the reference rows of the check at those u*
    python3 b5_flow.py csvrow --json=record.json --csv=data/b5_flow.csv [--ustar=U --flowcsv=F]
        adds the row of a stored record to the csv (what a run with --csv= writes)
    python3 b5_flow.py estimate     ln n0 at u* = 0.0087, 0.0091 from the stored 0.0081 chain (conjecture; prints 83.4 and 80.9)
    python3 b5_flow.py --mutate=fastsign|noC|noeps|droppanel|q10|oldradius|dropCC|dropPF|rcf09|ball1|pathout|tube1e12
        fastsign: sign of the fast term; noC: the C-row forcing dropped; droppanel: one panel missing (the path has a hole);
        q10: the tube allowance (the second derivative) divided by 10; oldradius: B5' at Z' = z0 (the start of the path is outside
        the region); dropCC: the C <- C block of the Jacobian zeroed (series and cell matrix); dropPF: the P <- Phi coupling
        zeroed; rcf09: --rcf = 0.9 (a series disc inside the panel; any --rcf <= 1 is refused). Each exits 1 (caught); noeps (ell and
        the eps0 term dropped) exits 0 when the sum moves by less than 1e-6 relative to --base (default b5_flow_u0.0085.json): they
        do not matter at n >= e^{84}
"""
import json
import math
import os
import sys
import time

from flint import arb, acb, acb_mat, ctx
from flint import __version__ as FLINT_VERSION

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
if MUT not in (None, "fastsign", "noC", "noeps", "droppanel", "q10", "oldradius", "dropCC", "dropPF", "rcf09", "ball1", "pathout", "tube1e12", "pertdiv"):
    print(f"unknown mutation {MUT}")
    sys.exit(2)
import la  # noqa: E402
import b5_bounds as BB  # noqa: E402
import b5_formulas as BF  # noqa: E402
from b5_system import proj  # noqa: E402

PREC = 192
ctx.prec = PREC
ODD, EVEN = BF.ODD, BF.EVEN
up = BB.up
unit = BB.unit
INFL = arb("1e-12")
IDX = {("P", -1): 0, ("P", 1): 1, ("F", -1): 2, ("F", 1): 3, ("C", -2): 4, ("C", 0): 5, ("C", 2): 6}
ISF = [0, 0, 1, 1, 0, 0, 0]                 # 1 on the Phi components (the fast factor)
NY = 7
FAST = -1 if MUT == "fastsign" else 1
PATHC = arb(0)                              # the slope c of the spiral of the second leg (set by run())
TUBE = None                                 # "path" or "disc" (set by run(): path is the default of --cont)


def domain_U0(rp):
    """lemma S's domain is D = {z : 1/z in U0 + K}, U0 = sqrt(2) / R_+, R_+ = r_p^2, K = {-3 pi/4 <= arg w <= 0} (A_certify.md 11.3);
    K is {Im w <= 0 and Im w <= Re w}, so z in D iff Im(1/z) <= 0 and Im(1/z) <= Re(1/z) - U0"""
    return arb(2).sqrt() / arb(rp) ** 2


def in_domain_point(z, rp):
    """the exact test of D at a ball z (certified: True only when every point of the ball is in D)"""
    v = 1 / acb(z)
    return bool(v.imag <= 0) and bool(v.imag <= v.real - domain_U0(rp))


def in_domain_polar(rho_hi, th_lo, th_hi, rp):
    """the same test for the points of modulus <= rho_hi and argument in [th_lo, th_hi] (arb numbers; the end points are exact).
    With v = 1/z = e^{-i th}/rho: Im v <= 0 is sin th >= 0, and Im v <= Re v - U0 is U0 rho <= cos th + sin th; the right side is
    sqrt2 sin(th + pi/4), concave on [-pi/4, 3 pi/4], so its minimum over [th_lo, th_hi] is at an end point. Returns the largest
    ratio U0 rho_hi / (cos th + sin th) over the end points, or None when the segment is not in D"""
    U0 = domain_U0(rp)
    if not (th_lo >= 0 and th_hi <= 3 * arb.pi() / 4):
        return None
    worst = arb(0)
    for th in (th_lo, th_hi):
        r = U0 * rho_hi / (la.cos(th) + la.sin(th))
        if not r < 1:
            return None
        worst = max(worst, r, key=float)
    return worst


def tube_free(rep):
    """lemma S's representation with the tube eta set to 0: Y_N alone (the polynomials and the box), for the series of B_N"""
    r0 = dict(rep)
    r0["eta"] = {k: (arb(0), v[1]) for k, v in rep["eta"].items()}
    return r0


def hull_abs(m):
    return [[up(m[i, j]) for j in range(NY)] for i in range(NY)]


def ident():
    return acb_mat([[1 if i == j else 0 for j in range(NY)] for i in range(NY)])


def mnorm(M):
    """inf-norm of the entrywise upper moduli"""
    return max((sum((up(M[i, j]) for j in range(NY)), arb(0)) for i in range(NY)), key=float)


def with_rad(M, r):
    out = acb_mat(NY, NY)
    rr = arb(r).upper()
    for i in range(NY):
        for j in range(NY):
            out[i, j] = M[i, j] + acb(arb(0, rr), arb(0, rr))
    return out


# ----------------------------------------------------------------------------------------------------------------------
# the path
# ----------------------------------------------------------------------------------------------------------------------
class Path:
    """ray z = e^{i alpha}/U, U: Ua -> Uu, then the arc z = u e^{i theta}, theta: alpha -> 0. A panel is (kind, v_start, v_end) with
    v = U or theta; the panel parameter is sigma = (distance from the panel's END) in the same variable (U or theta increases
    with sigma), so z(sigma) = e^{i alpha}/(U_e + sigma) or u e^{i(theta_e + sigma)}, and the panel runs sigma = h .. 0."""

    def __init__(self, alpha, z0, ustar, hU, hth, r1=None, cover=None, rcf=1.5):
        """r1 given: the continuity path of section 17: the ray ends at |z| = r1 and the second leg is the logarithmic spiral
        |z| = u* exp(-c theta), c = ln(u*/r1)/alpha, whose radius does not decrease along the path (c = 0: the arc |z| = u*)"""
        self.alpha = alpha
        self.ea = la.cexp(acb(0, 1) * alpha)
        self.u = arb(ustar)
        self.c = arb(0) if r1 is None else la.log(self.u / arb(r1)) / alpha
        self.q = (1 + self.c * self.c).sqrt()
        self.Ua, self.Uu = 1 / arb(z0), 1 / (arb(ustar) if r1 is None else arb(r1))
        nr = max(1, int(math.ceil(float(self.Ua - self.Uu) / hU)))
        self.panels = []
        if cover is not None:                               # the disc of radius rcf h about the panel end stays inside |z| <= cover
            Ucov = float((1 / arb(cover)).upper())
            edges = [float(self.Uu.lower())]
            while edges[-1] < float(self.Ua.upper()) - 1e-12:
                edges.append(min(edges[-1] + min(hU, 0.999 * (edges[-1] - Ucov) / rcf), float(self.Ua.upper())))
            edges = edges[::-1]
            edges[0] = self.Ua
            for k in range(len(edges) - 1):
                self.panels.append(("ray", arb(edges[k]) if k else self.Ua, arb(edges[k + 1])))
            self.panels[-1] = ("ray", self.panels[-1][1], self.Uu)
        else:
            for k in range(nr):
                self.panels.append(("ray", self.Ua - (self.Ua - self.Uu) * k / nr, self.Ua - (self.Ua - self.Uu) * (k + 1) / nr))
        if r1 is None:
            na = max(1, int(math.ceil(float(alpha) / hth)))
            for k in range(na):
                self.panels.append(("arc", alpha - alpha * k / na, alpha - alpha * (k + 1) / na))
        else:                                               # the stiff term is |a| h = q h / (2 rho): panels of equal size in rho h / rho
            th = float(alpha)
            q = float(self.q)
            # the disc of radius rcf h about the panel end must stay inside |z| <= cover: |z| = u e^{-c theta} <= u e^{c (Rc - theta_e)}
            L0 = float(la.log(arb(cover) / self.u).lower() / self.c) if cover is not None else 1e9
            while th > 1e-12:
                rho = float(self.u * la.exp(-self.c * arb(th)))
                step = min(hth, 16.0 * rho / q)
                nxt = max(0.0, th - step, (rcf * th - L0) / (rcf + 1) + 1e-9)
                if nxt < 1e-9:
                    nxt = 0.0
                self.panels.append(("arc", arb(th) if th != float(alpha) else alpha, arb(nxt)))
                th = nxt
            self.panels[-1] = (self.panels[-1][0], self.panels[-1][1], arb(0))

    def zpt(self, kind, v):
        if kind == "ray":
            return self.ea / acb(v)
        return acb(self.u) * la.cexp(acb(-self.c, 1) * v)

    def zser(self, kind, ve, L):
        """z(sigma) and dz/ds(sigma) as series in sigma about the panel end value ve"""
        from flint import acb_series
        ctx.cap = L
        if kind == "ray":
            Ui = acb_series([acb(ve), acb(1)], prec=L).inv()
            return Ui * self.ea, Ui * Ui * self.ea
        cs, c = [], acb(1)
        for k in range(L):                                  # e^{(i - c0) sigma} = sum ((i - c0) sigma)^k / k!, c0 = 0 on the arc
            cs.append(c)
            c = c * acb(-self.c, 1) / (k + 1)
        e = acb_series(cs, prec=L)
        z = e * (acb(self.u) * la.cexp(acb(-self.c, 1) * ve))
        return z, z * acb(self.c, -1)

    def zdisc(self, kind, ve, Rc):
        """a complex ball containing z(sigma), dz/ds(sigma) for |sigma| <= Rc"""
        rb = acb(0, 0) + acb(arb(0, arb(Rc).upper()), arb(0, arb(Rc).upper()))
        if kind == "ray":
            U = acb(ve) + rb
            return self.ea / U, self.ea / (U * U)
        z = acb(self.u) * la.cexp(acb(-self.c, 1) * (acb(ve) + rb))
        return z, z * acb(self.c, -1)

    def zseg(self, kind, ve, h):
        """complex balls containing z(sigma) and dz/ds(sigma) for the real sigma in [0, h]: the path of the panel itself"""
        half = arb(h).upper() / 2
        sg = arb(half.mid(), half.upper())
        if kind == "ray":
            U = acb(ve) + acb(sg)
            return self.ea / U, self.ea / (U * U)
        z = acb(self.u) * la.cexp(acb(-self.c, 1) * (acb(ve) + sg))
        return z, z * acb(self.c, -1)

    def domain_ratio(self, kind, va, vb, rp):
        """the exact test of lemma S's domain on the panel (None when the panel leaves D), see in_domain_polar"""
        if kind == "ray":
            rho = 1 / min(va, vb, key=float)
            return in_domain_polar(arb(rho.upper()), self.alpha, self.alpha, rp)
        lo, hi = (va, vb) if float(va) <= float(vb) else (vb, va)
        rho = self.u * la.exp(-self.c * lo)
        return in_domain_polar(arb(rho.upper()), lo, hi, rp)


def outer_radius(z0a, cosk):
    """the working radius Z' of Lemma B5(1) for the edge z0 on the ray arg z = alpha_z: z0 / cos(kappa) rounded up to 7 decimals
    (W+ of the edge Z_n has ray points to |z| = Z_n and all others to Z_n / cos kappa; B5_inner.md section 4). The mutation
    oldradius takes Z' = z0, the radius the first version used"""
    if MUT == "oldradius":
        return float(z0a.mid())
    ub = float((z0a / cosk).upper())
    return math.ceil(ub * 1e7) / 1e7


def arg_of(z):
    return float(z.arg().mid())


def build_A(o, q):
    """the 7x7 matrix dF_0/dY with the fast term 1/(2 z^2) of the Phi diagonal left out (a complex ball matrix, entries of
    magnitude up to 1/|z|), and the C-row's theta column (2 x 3 harmonics: 1/2 [C .])"""
    z, P, Pt, C, Ct = q["z"], q["P"], q["Pt"], q["C"], q["Ct"]
    Phi = o.sc(z, Pt)
    A = acb_mat(NY, NY)
    for j in ODD:
        colP = BF.jac_blocks(o, z, P, Phi, Pt, Ct, C, dP=unit(ODD, j))["P"]
        colF = BF.jac_blocks(o, z, P, Phi, Pt, Ct, C, dPhi=unit(ODD, j))["F"]
        for m in ODD:
            A[IDX[("F", m)], IDX[("P", j)]] = colP[m] / z
            A[IDX[("F", m)], IDX[("F", j)]] = colF[m] / z
        A[IDX[("P", j)], IDX[("F", j)]] = (0 if MUT == "dropPF" else 1) / (2 * z)
    for j in EVEN:
        colC = BF.jac_blocks(o, z, P, Phi, Pt, Ct, C, dC=unit(EVEN, j))["C"]
        for m in ODD:
            A[IDX[("F", m)], IDX[("C", j)]] = colC[m] / z
    E0 = {k: v / 2 for k, v in proj(P, P, EVEN, acb(0)).items()}
    for j in ODD:
        col = {k: v / 2 for k, v in proj(C, proj(P, unit(ODD, j), EVEN, acb(0)), EVEN, acb(0)).items()}
        for k in EVEN:
            A[IDX[("C", k)], IDX[("P", j)]] = col[k]
    for j in EVEN:
        col = {k: v / 2 for k, v in proj(unit(EVEN, j), E0, EVEN, acb(0)).items()}
        for k in EVEN:
            A[IDX[("C", k)], IDX[("C", j)]] = col[k] * (0 if MUT == "dropCC" else 1)
    Csum = sum((up(v) for v in C.values()), arb(0))
    return A, Csum


def crude(ss, delta):
    """B5(1)'s super-solution for the data delta by superposition (as b5_jump.superpose)"""
    x = {}
    for c in ss["forcing"]["x"]:
        s = arb(ss["forcing"]["x"][c])
        for blk in "PFCv":
            s += arb(str(delta[blk])) * arb(ss[f"unit_{blk}"]["x"][c])
        x[c] = s * (1 + INFL)
    return x


def load_delta(path):
    with open(os.path.join(HERE, path)) as fh:
        for line in fh:
            if line.startswith("{") and '"delta"' in line:
                d = json.loads(line)
                if d.get("ok"):
                    return {"P": d["delta"]["P"], "F": d["delta"]["Phi"], "C": d["delta"]["C"], "v": d["delta"]["th"]}
    raise RuntimeError("no certified (H8) record in the log")


# ----------------------------------------------------------------------------------------------------------------------
# the Jacobian as a power series in the panel variable sigma (exact series arithmetic: no variation-over-the-panel widths)
# ----------------------------------------------------------------------------------------------------------------------
def cf(sr, k):
    c = sr.coeffs()
    return c[k] if k < len(c) else acb(0)


def solve_ser(A, b):
    """2 x 2 (the odd harmonics) by Cramer, entries power series"""
    assert len(b) == 2
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    return [(b[0] * A[1][1] - A[0][1] * b[1]) / det, (A[0][0] * b[1] - b[0] * A[1][0]) / det]


def poly_ser(poly, zs, L):
    from flint import acb_series
    acc = acb_series([acb(0)], prec=L)
    for c in reversed(poly.coeffs()):
        acc = acc * zs + c
    return acc


def series_ops(w, L):
    from flint import acb_series
    ctx.cap = L
    sc = lambda v: acb_series([acb(v)], prec=L)
    return BF.Ops(w, solve_ser, sc(0), sc(1), sc(acb(0, 1)))


def A_series(rep, dp, o, zs, L):
    """the 7 x 7 matrix dF_0/dY (fast term left out) as series, entries [i][j]"""
    from flint import acb_series
    ctx.cap = L
    P = {m: poly_ser(rep["P"][m], zs, L) for m in ODD}
    Pt = {m: poly_ser(dp["Pt"][m], zs, L) for m in ODD}
    C = {k: poly_ser(rep["C"][k], zs, L) for k in EVEN}
    Ct = {k: poly_ser(dp["Ct"][k], zs, L) for k in EVEN}
    Phi = o.sc(zs, Pt)
    zero = acb_series([acb(0)], prec=L)
    A = [[zero for _ in range(NY)] for _ in range(NY)]
    iz = 1 / zs
    for j in ODD:
        colP = BF.jac_blocks(o, zs, P, Phi, Pt, Ct, C, dP=unit(ODD, j))["P"]
        colF = BF.jac_blocks(o, zs, P, Phi, Pt, Ct, C, dPhi=unit(ODD, j))["F"]
        for m in ODD:
            A[IDX[("F", m)]][IDX[("P", j)]] = colP[m] * iz
            A[IDX[("F", m)]][IDX[("F", j)]] = colF[m] * iz
        A[IDX[("P", j)]][IDX[("F", j)]] = iz / 2 if MUT != "dropPF" else zero
    for j in EVEN:
        colC = BF.jac_blocks(o, zs, P, Phi, Pt, Ct, C, dC=unit(EVEN, j))["C"]
        for m in ODD:
            A[IDX[("F", m)]][IDX[("C", j)]] = colC[m] * iz
    E0 = {k: v / 2 for k, v in proj(P, P, EVEN, zero).items()}
    for j in ODD:
        col = {k: v / 2 for k, v in proj(C, proj(P, unit(ODD, j), EVEN, zero), EVEN, zero).items()}
        for k in EVEN:
            A[IDX[("C", k)]][IDX[("P", j)]] = col[k]
    for j in EVEN:
        col = {k: v / 2 for k, v in proj(unit(EVEN, j), E0, EVEN, zero).items()}
        for k in EVEN:
            A[IDX[("C", k)]][IDX[("C", j)]] = col[k] if MUT != "dropCC" else zero
    return A, C


def B_coeffs(Aser, dzs, L):
    """coefficient matrices B_m (m < L) of B(sigma) = A(sigma) dz/ds(sigma)"""
    Bm = [acb_mat(NY, NY) for _ in range(L)]
    for i in range(NY):
        for j in range(NY):
            e = Aser[i][j] * dzs
            for m in range(L):
                Bm[m][i, j] = cf(e, m)
    return Bm


# ----------------------------------------------------------------------------------------------------------------------
# one panel: the Taylor model of the interaction picture
# ----------------------------------------------------------------------------------------------------------------------


def shift_coeffs(Xi, K, sg0):
    """Taylor coefficients about sigma = sg0 of the polynomial sum_k Xi[k] sigma^k (synthetic division)"""
    co = [acb_mat(M) for M in Xi[: K + 1]]
    for k in range(K):
        for j in range(K - 1, k - 1, -1):
            co[j] = co[j] + co[j + 1] * acb(sg0)
    return co


def eval_shifted(co, K, r, err):
    """enclosure of the shifted series on the real |tau| <= r, with the Taylor remainder err"""
    acc = co[0]
    rp_ = arb(1)
    for k in range(1, K + 1):
        rp_ = rp_ * r                                        # tau is real, |tau| <= r: tau^k in [-r^k, r^k]
        acc = acc + co[k] * acb(arb(0, rp_))
    return with_rad(acc, err)


def perturbation_factor(Xi, Psi, K, hb, err, radE, npiece=8):
    """THE PERTURBATION LEMMA (B_chain.md 17.6). X' = X (Abar + E) on 0 <= sigma <= h, X(0) = I, with Abar the polynomial of the
    Taylor model (Xi: X_bar = sum Xi_k sigma^k, Psi: X_bar^-1 = sum Psi_k sigma^k, both with the remainder err) and E continuous with
    |E_ij| <= radE entrywise (so ||E||_inf <= 7 radE). Then G = X X_bar^-1 solves G' = G (X_bar E X_bar^-1), G(0) = I, and
    ||G(sigma) - I||_inf <= exp(int_0^sigma e) - 1, e = 7 radE ||X_bar||_inf ||X_bar^-1||_inf; X - X_bar = (G - I) X_bar.
    The norms are the enclosures of the series on npiece pieces of [0, h]. Returns epsG (an upper bound of ||G(h) - I||_inf,
    hence of ||G(sigma) - I|| for every sigma <= h), int e, and the largest pieces' ||X_bar||, ||X_bar^-1||"""
    ie = arb(0)
    nXm, nPm = arb(0), arb(0)
    for q in range(npiece):
        sa, sb = hb * q / npiece, hb * (q + 1) / npiece
        sg0 = (sa + sb) / 2
        r = arb(((sb - sa) / 2).upper())
        nX = mnorm(eval_shifted(shift_coeffs(Xi, K, sg0), K, r, err))
        nP = mnorm(eval_shifted(shift_coeffs(Psi, K, sg0), K, r, err))
        ie = ie + 7 * radE * nX * nP * arb((sb - sa).upper())
        nXm, nPm = max(nXm, nX, key=float), max(nPm, nP, key=float)
    ie = arb(ie.upper())
    epsG = arb((la.exp(ie) - 1).upper())
    if MUT == "pertdiv":                                     # a factor 1000 too small: the planted check pertcheck must fail
        epsG = epsG / 1000
    return epsG, ie, nXm, nPm


def panel_flow(Bser, radB, kind, th_e, u, alpha_e, h, nsub, Fdens, pert=False):
    """Bser: coefficient matrices B_m (acb balls) of B(sigma) = (dz/ds)(dF_0/dY without the fast term) in sigma about the panel
    end, valid for 0 <= sigma <= h up to the entrywise radius radB (series tail, tube). The fast term a(sigma) = (dz/ds)/(2 z^2)
    on the Phi diagonal is added exactly (ray: constant e^{-i alpha}/2; arc: -i e^{-i(th_e + sigma)}/(2u)).
    X(sigma) = Phi(end <- s), sigma = h - s, solves X' = X A, X(0) = I (A = a E_Phi + B), by Taylor coefficients with the
    majorant tail e^{int ||A_m|| sigma^m}. Returns T = X(h) = Phi(end <- start), hk[i] = int_0^h sum_j |X_ij| Fdens_j ds, and
    int ||A|| (the size of the exponent).
    pert = False (--tube=disc): radB (and the series tail of a) is added to A_0 as one ball for every sigma.
    pert = True (--tube=path): A is the polynomial of the Taylor model, exact, and radB + the tail of a bounds E(sigma) for real
    sigma in [0, h] only; X is X_bar times G of perturbation_factor: T and the enclosures of X carry the radius epsG ||X_bar||.
    The last items returned are epsG and the largest norms ||X_bar||, ||X_bar^-1|| (0 when pert is False)."""
    hb = arb(h.abs_upper())
    L = len(Bser)
    FS = FAST
    a = [acb(0)] * L
    ra = arb(0)
    if kind == "ray":
        a[0] = -alpha_e * 0 + la.cexp(acb(0, -1) * alpha_e) / 2 * FS         # alpha_e here is the angle alpha (arb)
    else:
        cc = PATHC                                           # the spiral slope (0 on the arc)
        qq = (1 + cc * cc).sqrt()
        a0 = acb(cc, -1) * la.cexp(acb(cc, -1) * th_e) / (2 * u) * FS
        c = a0
        for k in range(L):                                   # a(sigma) = a0 e^{(c0 - i) sigma}
            a[k] = c
            c = c * acb(cc, -1) / (k + 1)
        ft = arb(1)
        for k in range(1, L + 1):
            ft = ft * qq * hb / k
        ra = up(a0) * la.exp(qq * hb) * ft
    Bsup = sum((mnorm(Bser[m]) * la.pow_arb(hb, arb(m)) for m in range(L)), arb(0)) + 7 * radB
    Am = []
    for m in range(L):
        M = acb_mat(NY, NY)
        for i in range(NY):
            for j in range(NY):
                M[i, j] = Bser[m][i, j]
        for i in range(NY):
            if ISF[i]:
                M[i, i] = M[i, i] + a[m]
        Am.append(M)
    rr = arb((radB + ra).upper())
    if not pert:
        for i in range(NY):
            for j in range(NY):
                Am[0][i, j] = Am[0][i, j] + acb(arb(0, rr), arb(0, rr))
    beta = [mnorm(M) for M in Am]
    Htot = sum((beta[m] * la.pow_arb(hb, arb(m + 1)) / (m + 1) for m in range(L)), arb(0))
    Xi = [ident()]
    psi = [arb(1)]
    Psi = [ident()]
    K = 0
    while True:
        k = K
        acc = acb_mat(NY, NY)
        pacc = arb(0)
        for m in range(0, min(k, L - 1) + 1):
            acc = acc + Xi[k - m] * Am[m]
            pacc = pacc + psi[k - m] * beta[m]
        Xi.append(acc * acb(arb(1) / (k + 1)))
        psi.append(pacc / (k + 1))
        if pert:                                             # Psi = X_bar^-1: Psi' = -A Psi, the same majorant
            acc2 = acb_mat(NY, NY)
            for m in range(0, min(k, L - 1) + 1):
                acc2 = acc2 + Am[m] * Psi[k - m]
            Psi.append(acc2 * acb(-arb(1) / (k + 1)))
        K += 1
        if K >= 8:
            part = sum((psi[j] * la.pow_arb(hb, arb(j)) for j in range(K + 1)), arb(0))
            tail = la.exp(Htot) - part
            if tail < arb("1e-25") or K > 800:
                break
    if not (tail < arb("1e-18")):
        raise RuntimeError(f"Taylor solution did not converge: int|A| = {float(Htot.upper()):.3g}")
    err = tail
    epsG, nXm, nPm = arb(0), arb(0), arb(0)
    if pert:
        epsG, _, nXm, nPm = perturbation_factor(Xi, Psi, K, hb, err, rr)
        if not epsG < arb("0.1"):
            raise RuntimeError(f"the perturbation of a panel is not small: epsG = {float(epsG.upper()):.3g} "
                               f"(radE = {float(rr.upper()):.3g}, ||X|| = {float(nXm.upper()):.3g}, ||X^-1|| = {float(nPm.upper()):.3g})")

    def at(sig):
        acc = acb_mat(NY, NY)
        c = arb(1)
        for k in range(K + 1):
            acc = acc + Xi[k] * acb(c)
            c = c * sig
        return with_rad(acc, err)
    T = at(arb(hb))
    if pert:
        T = with_rad(T, epsG * mnorm(T))
    hk = [arb(0)] * NY
    nn = max(nsub, int(math.ceil(float(hb) / float(OPTS.get("node", "0.3" if kind == "arc" else "0.5")) / (1 if kind == "ray" else 1))))
    if kind == "arc":
        nn = max(nsub, int(math.ceil(float(hb) / float(OPTS.get("nodearc", "0.01")))))
    for q in range(nn):
        sa, sb = hb * q / nn, hb * (q + 1) / nn                 # s in [sa, sb], sigma = h - s in [h - sb, h - sa]
        sm = (sa + sb) / 2
        sg0 = hb - sm                                            # the node sigma
        r = arb(((sb - sa) / 2).upper())
        # Taylor shift of Xi to sg0 (synthetic division), then evaluate on |tau| <= r
        Xs = eval_shifted(shift_coeffs(Xi, K, sg0), K, r, err)
        if pert:
            Xs = with_rad(Xs, epsG * mnorm(Xs))
        length = arb((sb - sa).upper())
        dens = Fdens(arb(sm.mid(), r.upper()))
        for i in range(NY):
            a_ = arb(0)
            for j in range(NY):
                a_ += up(Xs[i, j]) * dens[j]
            hk[i] = hk[i] + a_ * length
    return T, hk, Htot, epsG, nXm, nPm


def sup_check(ob, rep, dp, path, kind, ve, sigmas, shift, Mc, kk):
    """Mc is the sup of |B| over the points sigma (a disc for the series tail, a segment of the path for the second-order terms)
    and the polydisc of radius `shift` round Y_N. Check: B at the given sigma (complex balls), with the state shifted by 0.9 shift in
    each of the 10 components (random phases), must not exceed Mc entrywise. Returns the largest |B_ij(sample)| / Mc_ij, <= 1;
    under --mutate=q10 Mc is divided by 10 here and in radB"""
    import random
    rnd = random.Random(kk)
    worst = 0.0
    for sg in sigmas:
        sg = acb(sg)
        if kind == "ray":
            z = path.ea / (acb(ve) + sg)
            dzv = path.ea / (acb(ve) + sg) ** 2
        else:
            z = acb(path.u) * la.cexp(acb(-path.c, 1) * (acb(ve) + sg))
            dzv = acb(path.c, -1) * z
        q = BB.cell_inner(rep, dp, z, arb(abs(z).upper()), arb(0))
        d = arb(shift) * arb("0.9")
        ph = lambda: la.cexp(acb(0, 2) * arb.pi() * arb(rnd.random()))
        q2 = dict(q)
        for fam in ("P", "Pt", "C", "Ct"):
            q2[fam] = {m: v + acb(d) * ph() for m, v in q[fam].items()}
        A1, _ = build_A(ob, q2)
        for i in range(NY):
            for j in range(NY):
                a = Mc[i][j] / (10 if MUT == "q10" else 1)
                if a > arb("1e-300"):
                    worst = max(worst, float((abs(A1[i, j] * dzv).mid()) / a.mid()))
    return worst


def dominance(inn, recs, path, alpha):
    """min over the panel midpoints and the components with |f| > 1e-9 of (forcing density of the bound) / (|f_true| |dz/ds|),
    f_true the values of n0_inner's Z1 equation (double precision); must be >= 1"""
    worst, where = 1e300, None
    for kind, va, vb, Fd, ze in recs:
        vm = (va + vb) / 2
        sm = arb(abs(float(va) - float(vm)))
        tau = inn.Ua - float(vm) if kind == "ray" else inn.T1 + float(alpha) - float(vm)
        f = inn.ftrue(tau)
        dzs = 1 / (float(vm) * float(vm)) if kind == "ray" else float(path.u) * float(path.q) * float(la.exp(-path.c * arb(float(vm))))
        dens = Fd(arb(sm, 0))
        for i in range(NY):
            if f[i] * dzs > 1e-9:
                r = float(dens[i].lower()) / (f[i] * dzs)
                if r < worst:
                    worst, where = r, (kind, float(vm), i)
    return worst, where


def eval_ser(sr, sig):
    """value of an acb_series at sigma (Horner over its coefficients)"""
    acc = acb(0)
    for c in reversed(sr.coeffs()):
        acc = acc * sig + c
    return acc


def eval_poly(poly, z):
    acc = acb(0)
    for c in reversed(poly.coeffs()):
        acc = acc * z + c
    return acc


def mid(v):
    return acb(v.real.mid(), v.imag.mid())


def field_nofast(o, z, Y):
    """dY/dz of the eps = 0 system without the fast term Phi/(2 z^2), Y in the order of IDX: P' = Phi/(2z), Phi' - Phi/(2z^2) = zG0/z
    (b5_formulas.zG0, which b5_formulas.checks compares with the model), C' = [C E0]/2. Pt = Phi/z and Ct = (C - 1)/z follow the state"""
    P = {m: Y[IDX[("P", m)]] for m in ODD}
    F = {m: Y[IDX[("F", m)]] for m in ODD}
    C = {k: Y[IDX[("C", k)]] for k in EVEN}
    Pt = {m: F[m] / z for m in ODD}
    G, _ = BF.zG0(o, z, P, F, Pt, C)
    E0 = {k: v / 2 for k, v in proj(P, P, EVEN, acb(0)).items()}
    Cz = {k: v / 2 for k, v in proj(C, E0, EVEN, acb(0)).items()}
    out = [acb(0)] * NY
    for m in ODD:
        out[IDX[("P", m)]] = F[m] / (2 * z)
        out[IDX[("F", m)]] = G[m] / z
    for k in EVEN:
        out[IDX[("C", k)]] = Cz[k]
    return out


BLOCKS = {"P": (0, 1), "F": (2, 3), "C": (4, 5, 6)}


def jac_check(rep, dp, ob, so, path, panels, Lser, npts):
    """the Jacobian the flow uses against central differences of the field, block by block, at npts points of the path (spread over
    the panels, at sigma = 0, h/2, h in turn). Two matrices: A_series (the series of each panel, at sigma) and build_A (the cell
    matrix of the sup bound, at the same state). Values at the box centre (mid of every ball), step 1e-20 at 192 bits. The flow's
    A (dF_0/dY without the fast term, 7 x 7) must equal the difference quotient entry by entry: the relative error of a block is
    its largest entry's error over the block's largest entry (absolute where the block is 0). Bar 1e-12. Returns the worst per block"""
    h = arb("1e-20")
    w_ = rep["w"]
    obm = BB.acb_ops(arb(w_.mid()) if isinstance(w_, arb) else acb(w_.real.mid(), w_.imag.mid()))     # omega at the box centre
    worst = {("series", r, c): 0.0 for r in BLOCKS for c in BLOCKS}
    worst.update({("cell", r, c): 0.0 for r in BLOCKS for c in BLOCKS})
    for t in range(npts):
        kk = round(t * (len(panels) - 1) / max(1, npts - 1))
        kind, va, vb = panels[kk]
        hh = arb(abs(va - vb).upper())
        sig = hh * (t % 3) / 2
        zser_, dzser_ = path.zser(kind, vb, Lser)
        Aser, _ = A_series(rep, dp, so, zser_, Lser)
        z = mid(path.zpt(kind, arb(vb.mid()) + sig))
        Y = [None] * NY
        for m in ODD:
            Y[IDX[("P", m)]] = mid(eval_poly(rep["P"][m], z))
            Y[IDX[("F", m)]] = z * mid(eval_poly(dp["Pt"][m], z))
        for k in EVEN:
            Y[IDX[("C", k)]] = mid(eval_poly(rep["C"][k], z))
        fd = acb_mat(NY, NY)
        for j in range(NY):
            Yp, Ym = list(Y), list(Y)
            Yp[j] = Yp[j] + h
            Ym[j] = Ym[j] - h
            fp, fm = field_nofast(obm, z, Yp), field_nofast(obm, z, Ym)
            for i in range(NY):
                fd[i, j] = (fp[i] - fm[i]) / (2 * h)
        q = dict(z=z, P={m: Y[IDX[("P", m)]] for m in ODD}, Pt={m: mid(eval_poly(dp["Pt"][m], z)) for m in ODD},
                 C={k: Y[IDX[("C", k)]] for k in EVEN}, Ct={k: mid(eval_poly(dp["Ct"][k], z)) for k in EVEN})
        Acell, _ = build_A(obm, q)
        for name, get in (("series", lambda i, j: eval_ser(Aser[i][j], arb(sig.mid()))), ("cell", lambda i, j: Acell[i, j])):
            for r, ri in BLOCKS.items():
                for c, ci in BLOCKS.items():
                    scale = max(float(abs(fd[i, j]).mid()) for i in ri for j in ci)
                    err = max(float(abs(mid(get(i, j)) - fd[i, j]).mid()) for i in ri for j in ci)
                    e = err / scale if scale > 1e-12 else err
                    worst[(name, r, c)] = max(worst[(name, r, c)], e)
    return {f"{n}:{r}<-{c}": v for (n, r, c), v in worst.items()}


def run():
    t0 = time.time()
    L0 = float(OPTS.get("L0", "84"))
    z0 = OPTS.get("z0", "0.002")
    ustar = OPTS.get("ustar", "0.00850084")
    kappa = 0.3
    jb = json.load(open(os.path.join(HERE, OPTS.get("b5", "b5_bounds_k0.3_Z0.0089.json"))))[0]
    ss = jb["supersolution"]
    delta = load_delta(OPTS.get("h8log", "b8m_h8_K4_L73.89_d0_1e7_zb0.0089.json"))
    cont = "cont" in OPTS                                     # section 17: the crude ball by continuity, along a path of nondecreasing |z|
    global TUBE
    TUBE = OPTS.get("tube", "path" if cont else "disc")     # path: Delta (lemma S's tube) is used only on the path itself; disc: the old Cauchy discs
    if TUBE not in ("path", "disc"):
        raise RuntimeError(f"--tube={TUBE}: path or disc")
    if MUT in ("pathout", "tube1e12") and TUBE != "path":
        raise RuntimeError(f"--mutate={MUT} acts on --tube=path")
    if cont and not (jb["lemmaS_ok"] and jb["polys_ok"] and jb["dom_ok"]):
        raise RuntimeError(f"the --b5 record at Z = {jb['Z']}, rp = {jb['rp']} does not certify lemma S, the polynomials or the domain")
    xc = crude(ss, delta) if not cont else None               # (B5): crude bound on the sector, units 1/n, weights m
    ok_ref = all(delta[b] <= jb["delta_ref"][b] for b in "PFCv")
    Rphi, RC, TF = arb(jb["R_phi"]) * (1 + INFL), arb(jb["R_C"]) * (1 + INFL), arb(jb["TF"]) * (1 + INFL)
    ell = {k: arb(v) * (1 + INFL) for k, v in jb["ell"].items()}
    # the working radius of B5' and the region the path uses of each run
    cosk = la.cos(arb("0.3"))
    z0a = arb(z0)
    Zp = outer_radius(z0a, cosk)
    ZB = float(jb["Z"])
    zp_ok = bool(arb(Zp) * cosk >= z0a)                       # the start |z| = z0 on arg z = alpha_z lies on W+ of edge Z' cos(kappa)
    zb_ok = bool(arb(ZB) * cosk >= arb(ustar))                # the whole path (ray to u*, arc |z| = u*) lies on W+ of edge Z_B cos(kappa)
    RPV = OPTS.get("rp", "0.14")                              # lemma S's radius r_p of the inner representation
    cover = arb(RPV) ** 2 * la.sin(arb.pi() / 4 - arb(kappa))
    if cont:                                                  # no crude ball: the constants are suprema over |z| <= Z_B, and the path and
        zb_ok = bool(arb(ustar) <= arb(ZB)) and bool(arb(ZB) <= cover)     # its discs stay inside lemma S's domain |z| <= cover
    if not zp_ok:
        raise RuntimeError(f"the path starts at |z| = {z0} on arg z = pi/2 + {kappa}, outside the region B5(1) at Z' = {Zp} certifies "
                           f"there (|z| <= Z' cos kappa = {float((arb(Zp) * cosk).lower()):.9g})")
    if not zb_ok:
        raise RuntimeError(f"u* = {ustar} is above Z_B cos kappa = {float((arb(ZB) * cosk).lower()):.9g}: the path leaves the region of B5(1) at Z_B")
    # (B5'): B5(1) with the working radius Z' (the edge z0 on the ray)
    sm = BB.run(kappa=kappa, Z=Zp, rp=RPV, k=12, box=(OPTS.get("boxre", "1.2e-9"), OPTS.get("boxim", "1.2e-9")), n0exp=L0, gamma=0.3, kappa1=0.6, rhoW=arb("1e6"), verbose=False)
    if "b5p" in OPTS:                                          # the record of B5(1) at Z', stored as b5_bounds.py stores a run
        with open(OPTS["b5p"], "w") as fh:
            json.dump([sm], fh, default=str)
    ok_sm = bool(sm.get("ok")) and all(sm["supersolution"][t]["ok"] for t in ("forcing", "unit_P", "unit_F", "unit_C", "unit_v", "data"))
    ctx.prec = PREC
    xs = crude(sm["supersolution"], delta) if ok_sm else None
    XBALL = arb(OPTS.get("xball", "2e7"))                     # the bootstrap ball |W_j|/m_j <= XBALL / n (every component), cont mode
    if MUT == "ball1":                                        # a ball of 1 x the flow bound (the record --base's max x/m) in place of 2 x (and 10 x margin)
        XBALL = arb(json.load(open(OPTS["base"]))["bootstrap"]["max_x_over_m"])
    if cont:
        if xs is None:
            raise RuntimeError("B5(1) at the smaller radius is not certified")
        xc = {k_: XBALL for k_ in xs}
    xmax = max((v for v in xc.values()), key=float)
    eps0 = la.exp(arb(-L0))
    t0e = la.exp(arb(-0.6 * L0))
    wpad = arb(xmax.upper()) * (eps0 if eps0 > t0e else t0e) * 4          # the ball of the bootstrap: |W_j|/m_j <= x^c eps
    ok_pad = bool(wpad < arb("1e-12"))
    sumx = lambda p: sum((xc[c] for c in xc if c[0] == p), arb(0))
    ell_sum = (ell["P"] * sumx("P") + ell["F"] * sumx("F") + ell["C"] * sumx("C") + ell["v"] * sumx("v"))
    if MUT == "noeps":
        ell_sum = arb(0)
    R_tot = Rphi + ell_sum                                     # Phi rows: R_tot / |z|
    Jmax = arb(10)
    epsC = eps0 * (Jmax + 1) * (sumx("P") + sumx("C") + sumx("v")) if MUT != "noeps" else arb(0)
    RCt = RC + epsC
    BOXRE, BOXIM = OPTS.get("boxre", "1.2e-9"), OPTS.get("boxim", "1.2e-9")
    rep = BB.inner_rep(RPV, 12, BOXRE, BOXIM)
    ctx.prec = PREC
    dp = BB.derived_polys(rep)
    ctx.prec = PREC
    o = BB.acb_ops(rep["w"])
    alpha = arb.pi() / 2 + arb(kappa)
    global PATHC
    path = Path(alpha, z0, ustar, float(OPTS.get("dU", "16")), float(OPTS.get("dth", "0.15")), r1=OPTS.get("r1"),
                cover=(cover.lower() if cont else None), rcf=float(OPTS.get("rcf", "1.5")))
    PATHC = path.c
    panels = path.panels
    if TUBE == "path" and not cont:                           # the last arc ends at arg z = 0 exactly (the ball of alpha - alpha k/na is 0 +- 1e-58)
        panels[-1] = (panels[-1][0], panels[-1][1], arb(0))
    if MUT == "pathout":                                      # the last panel runs 0.02 rad below the real axis, outside D
        k_, a_, b_ = panels[-1]
        panels[-1] = (k_, a_, arb(-0.02))
    if cont and OPTS.get("r1") is None:
        raise RuntimeError("--cont needs --r1: the path must not decrease in |z| (an arc does)")
    # the theta-bound along the path (cont): the b-mode kernel (t/z)^{(n+1)/2} has modulus (rho_t/rho_z)^{(n+1)/2}, so along a path
    # with |dz/ds| = dr/ds / sin(phi) the integral of its forcing is at most (2/(n+1)) (sup |z Xi|) / sin(phi), sin(phi) = c / q
    sinphi = (path.c / path.q) if OPTS.get("r1") is not None else arb(1)
    xvth = xvray = None
    if cont:
        vt_lip = arb(jb["vt_lip"]) if "vt_lip" in jb else None
        if vt_lip is None:
            raise RuntimeError("the B5(1) record has no vt_lip: rerun b5_bounds.py with --vtlip")
        xv0 = max((xs[k_] for k_ in xs if k_[0] == "v"), key=float)       # the data at z0, decayed (rho_0/rho)^{n/2} <= 1
        xvth = xv0 + 2 * TF / sinphi * (1 + arb("1e-6")) + 2 * eps0 * vt_lip * XBALL * 10 / sinphi
        xvray = xv0 + 2 * TF * (1 + arb("1e-6")) + 2 * eps0 * vt_lip * XBALL * 10     # on the ray |dz/ds| = d(rho)/ds: sin(phi) = 1
    xv = max((xc[c] for c in xc if c[0] == "v"), key=float) if not cont else xvth
    if MUT == "droppanel":
        del panels[len(panels) // 3]
    z0c = path.zpt("ray", path.Ua)
    # data at z0 from (B5')
    if xs is None:
        raise RuntimeError("B5(1) at the smaller radius is not certified")
    x = [arb(0)] * NY
    for m in ODD:
        x[IDX[("P", m)]] = xs[f"P{m:+d}"]
        x[IDX[("F", m)]] = xs[f"F{m:+d}"] * arb(abs(z0c).upper())
    for k in EVEN:
        x[IDX[("C", k)]] = xs[f"C{k:+d}"]
    x0 = list(x)
    Ts, Hs, Zends = [], [], []
    nsub = int(OPTS.get("ns", "4"))
    Lser = int(OPTS.get("L", "80"))
    RCF = 0.9 if MUT == "rcf09" else float(OPTS.get("rcf", "1.5"))
    if not RCF > 1:
        raise RuntimeError(f"--rcf = {RCF}: the disc of the series (radius rcf h) must contain the panel, rcf > 1")
    rY = arb(OPTS.get("rY", "0.2"))
    ob = BB.acb_ops(rep["w"])
    rep_t = BB.inner_rep(RPV, 12, "1e-30", "1e-30")        # the tube eta of lemma S alone (no parameter box)
    ctx.prec = PREC
    dp_t = BB.derived_polys(rep_t)
    ctx.prec = PREC
    if MUT == "tube1e12":                                  # the tube 10^12 times larger: the ball must move
        rep_t["eta"] = {k_: (v_[0] * arb(OPTS.get("tubefac", "1e12")), v_[1]) for k_, v_ in rep_t["eta"].items()}
    rep0 = tube_free(rep)                                  # Y_N alone (the tube is added on the path only, --tube=path)
    so = series_ops(rep["w"], Lser)
    jres = jac_check(rep, dp, ob, so, path, panels, Lser, int(OPTS.get("jacpts", "20")))
    for key_, v_ in jres.items():
        print(f"  jacobian {key_:14s} {v_:.2e}")
    if not max(jres.values()) <= 1e-12:
        raise RuntimeError(f"the Jacobian differs from a central difference of the field: {max(jres.values()):.3g} at {max(jres, key=jres.get)}")
    if "jaconly" in OPTS:
        sys.exit(0)
    maxH, maxrad = arb(0), arb(0)
    maxeps, maxtail, maxpath, domratio = arb(0), arb(0), arb(0), arb(0)
    maxnX, maxnP = arb(0), arb(0)
    xcur = list(x0)
    recs, sup_ratio = [], 0.0
    Zends, X_at = [], []
    prev_end = z0c
    for kk, (kind, va, vb) in enumerate(panels):
        zs_pt, ze_pt = path.zpt(kind, va), path.zpt(kind, vb)
        if MUT != "droppanel" and kk > 0 and not bool(abs(zs_pt - prev_end) < arb("1e-30")):
            raise RuntimeError(f"panels are not contiguous at {kk}")
        if MUT == "droppanel" and kk > 0 and not bool(abs(zs_pt - prev_end) < arb("1e-30")):
            print(f"panel {kk} does not start where panel {kk - 1} ended: the path has a hole")
            return 1
        prev_end = ze_pt
        h = arb(abs(va - vb).upper())
        zser_, dzser_ = path.zser(kind, vb, Lser)
        Aser, _ = A_series(rep, dp, so, zser_, Lser)
        Bser = B_coeffs(Aser, dzser_, Lser)
        if TUBE == "path":
            # lemma S's domain: the exact test on the panel (the path only; the series below is of Y_N, which is a polynomial)
            dr = path.domain_ratio(kind, va, vb, RPV)
            if dr is None:
                raise RuntimeError(f"panel {kk} ({kind}, from {float(va):.6g} to {float(vb):.6g}) is not inside lemma S's domain D = "
                                   f"{{1/z in U0 + K}} (r_p = {RPV})")
            domratio = max(domratio, dr, key=float)
            Rc = RCF * h if kind == "arc" else arb(min(float(RCF * h), float(vb) / 2))
            if not h < Rc:
                raise RuntimeError(f"the series disc (radius {float(Rc.upper()):.3g}) does not contain the panel (h = {float(h.upper()):.3g})")
            # (a) the tail of the series of B_N: Cauchy on the disc |sigma| <= Rc, for Y_N alone (no tube, no state ball)
            zd, dzd = path.zdisc(kind, vb, Rc)
            qd = BB.cell_inner(rep0, dp, zd, up(zd), arb(0))
            Ad, Csum_d = build_A(ob, qd)
            Bd = Ad * dzd
            Mc = [[up(Bd[i, j]) for j in range(NY)] for i in range(NY)]
            tailr = (h / Rc) ** Lser / (1 - h / Rc)
            tail_abs = max((Mc[i][j] * tailr for i in range(NY) for j in range(NY)), key=float)
            # (b) the tube and the ball W on the path: Cauchy in the state, on the polydisc rY about Y_N(z), at the points of the panel
            zp_, dzp_ = path.zseg(kind, vb, h)
            qp = BB.cell_inner(rep0, dp, zp_, up(zp_), rY)
            Ap, Csum = build_A(ob, qp)
            Bp = Ap * dzp_
            Mp = [[up(Bp[i, j]) for j in range(NY)] for i in range(NY)]
            Cabs = max((up(Ap[IDX[("C", k)], j]) for k in EVEN for j in range(NY)), key=float)
        else:
            # tail of the series and the tube of the inner solution: bounded on a disc |sigma| <= Rc around the panel end
            Rc = RCF * h if kind == "arc" else arb(min(float(RCF * h), float(vb) / 2))
            if cont:                                           # the series disc, and the tube on it, must lie inside lemma S's domain
                if kind == "ray":
                    Rc = arb(min(float(Rc.upper()), float((vb - 1 / cover.lower()).lower()) * 0.999999))
                    zdmax = 1 / (vb - Rc)
                else:
                    zdmax = path.u * la.exp(path.c * (Rc - vb))
                if not (zdmax <= cover and h < Rc):
                    raise RuntimeError(f"panel {kk}: the series disc (radius {float(Rc.upper()):.3g}) reaches |z| = {float(zdmax.upper()):.6f}, "
                                       f"the domain of lemma S ends at {float(cover.lower()):.6f}, or it does not contain the panel (h = {float(h.upper()):.3g})")
            zd, dzd = path.zdisc(kind, vb, Rc)
            qd = BB.cell_inner(rep, dp, zd, up(zd), rY)
            Ad, Csum = build_A(ob, qd)
            Bd = Ad * dzd
            Mc = [[up(Bd[i, j]) for j in range(NY)] for i in range(NY)]
            Cabs = max((up(Ad[IDX[("C", k)], j]) for k in EVEN for j in range(NY)), key=float)
        if not Cabs < Jmax:
            raise RuntimeError(f"C-row Jacobian entry {float(Cabs.upper()):.3g} above the constant {Jmax}")
        zmaxp = max(abs(zs_pt), abs(ze_pt), key=lambda v: float(v.mid()))
        q0 = BB.cell_inner(rep_t, dp_t, ze_pt, arb(abs(zmaxp).upper()), arb(0))
        rads = [arb(max(v.real.rad(), v.imag.rad())) for d in (q0["P"], q0["Pt"], q0["C"], q0["Ct"]) for v in d.values()]
        t_ = max(rads, key=float) / rY
        if not t_ < arb("0.5"):
            raise RuntimeError("tube radius not small against the polydisc radius")
        rads = rads + [wpad] * 10                        # the bootstrap ball of B5(1) around Y_in, 10 components
        t_ = max(rads, key=float) / rY
        rho = sum(rads, arb(0)) / rY / (1 - t_)
        ratio = h / Rc
        if not ratio < 1:
            raise RuntimeError(f"the series disc (radius {float(Rc.upper()):.3g}) does not contain the panel (h = {float(h.upper()):.3g})")
        if TUBE == "path":
            radB = tail_abs + max((Mp[i][j] * rho for i in range(NY) for j in range(NY)), key=float)
            maxtail, maxpath = max(maxtail, tail_abs, key=float), max(maxpath, radB - tail_abs, key=float)
        else:
            tailr = ratio ** Lser / (1 - ratio)
            radB = max((Mc[i][j] * (rho + tailr) for i in range(NY) for j in range(NY)), key=float)
        if MUT == "q10":
            radB = radB / 10                              # Mc / 10 in the tail and the tube
        xvC = (xvray if cont and kind == "ray" else xv) * (Csum + wpad) / 2    # 1/2 [(C + W_C) W_theta]
        RcC = RCt + xvC if MUT != "noC" else arb(0)
        if kind == "ray":
            ae = path.alpha
            def Fdens(sb_, va=va, RcC=RcC):
                Uc = va - sb_
                return [arb(0), arb(0), arb((R_tot / Uc).upper()), arb((R_tot / Uc).upper())] + [arb((RcC / (Uc * Uc)).upper())] * 3
        else:
            ae = None
            def Fdens(sb_, RcC=RcC):
                return [arb(0), arb(0), arb((R_tot * path.q).upper()), arb((R_tot * path.q).upper())] + [arb((RcC * path.u * path.q).upper())] * 3
        recs.append((kind, va, vb, Fdens, ze_pt))
        if kk % int(OPTS.get("tubeevery", "3")) == 0:
            if TUBE == "path":
                circ = [Rc * la.cexp(acb(0, 2) * arb.pi() * q_ / 12) for q_ in range(12)]
                seg = [h * q_ / 11 for q_ in range(12)]
                sup_ratio = max(sup_ratio, sup_check(ob, rep0, dp, path, kind, vb, circ, arb(0), Mc, kk),
                                sup_check(ob, rep0, dp, path, kind, vb, seg, rY, Mp, kk))
            else:
                circ = [Rc * la.cexp(acb(0, 2) * arb.pi() * q_ / 12) for q_ in range(12)]
                sup_ratio = max(sup_ratio, sup_check(ob, rep, dp, path, kind, vb, circ, rY, Mc, kk))
        ctx.prec = int(OPTS.get("pp", "640"))
        T, hk, Ht, epsG, nXm, nPm = panel_flow(Bser, radB, kind, vb, path.u, ae, h, nsub, Fdens, pert=(TUBE == "path"))
        ctx.prec = PREC
        maxH, maxrad = max(maxH, Ht, key=float), max(maxrad, radB, key=float)
        maxeps = max(maxeps, epsG, key=float)
        maxnX, maxnP = max(maxnX, nXm, key=float), max(maxnP, nPm, key=float)
        Ta = hull_abs(T)
        xcur = [arb((sum((Ta[i][j] * xcur[j] for j in range(NY)), arb(0)) + hk[i]).upper()) for i in range(NY)]
        Zends.append(ze_pt)
        X_at.append([arb(v) for v in xcur])
        if kk % int(OPTS.get("pe", "10")) == 0:
            print(f"panel {kk}/{len(panels)} {kind}  |z| = {float(abs(ze_pt).mid()):.5f}  int|B| = {float(Ht.upper()):.2f}  radB = {float(radB.upper()):.1e}  "
                  f"x_Phi = {float(xcur[2].upper()):.4g}, {float(xcur[3].upper()):.4g}  [{time.time() - t0:.0f} s]", flush=True)
    u = arb(ustar)
    x = xcur
    trace = [(float(abs(Zends[m - 1]).mid()), float(arg_of(Zends[m - 1])), [float(v.upper()) for v in X_at[m - 1]])
             for m in sorted(set([len(Zends) // 4, len(Zends) // 2, 3 * len(Zends) // 4, len(Zends)]))]
    xphi = [x[IDX[("F", -1)]], x[IDX[("F", 1)]]]
    mr = mw = None
    if "nocompare" not in OPTS:
        mr, mw = actual_ratio(dict(ustar=float(u.mid()), z0=float(z0)), X_at, panels, alpha)
        dmin, dwhere = dominance(load_inner(float(u.mid()), float(z0)), recs, path, alpha)
    else:
        dmin = dwhere = None
    xsum = (xphi[0] + xphi[1]) / u
    boot = None
    if cont:                                                # the bootstrap: the ball 2 x must lie inside the ball XBALL used in the forcing
        mx = max(float((X_at[m][i] / (abs(Zends[m]) if i in (2, 3) else 1)).upper()) for m in range(len(X_at)) for i in range(NY))
        mx = max(mx, max(float((x0[i] / (abs(z0c) if i in (2, 3) else 1)).upper()) for i in range(NY)), float(xvth.upper()))
        boot = dict(max_x_over_m=mx, xball=float(XBALL.upper()), margin=float(XBALL.upper()) / (2 * mx), xvth=float(xvth.upper()),
                    xvray=float(xvray.upper()), sinphi=float(sinphi.mid()))
    rec = dict(Zp=Zp, ZB=ZB, zp_ok=zp_ok, zb_ok=zb_ok, jac_check=jres, jac_worst=max(jres.values()), node=OPTS.get("node", "0.5"),
               nodearc=OPTS.get("nodearc", "0.01"), rcf=RCF, rY=float(rY.mid()), L=Lser, pp=int(OPTS.get("pp", "640")),
               flint=FLINT_VERSION, time_utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()), L0=L0, z0=float(z0), ustar=float(u.mid()), ndata=ok_ref, ok_smallZ=ok_sm, ok_pad=ok_pad, wpad=float(wpad.upper()), panels=len(panels),
               dU=OPTS.get("dU", "16"), dth=OPTS.get("dth", "0.15"), ns=nsub, maxhnorm=float(maxH.upper()), maxradB=float(maxrad.upper()),
               x_end=[float(v.upper()) for v in x], xPhi=[float((v / u).upper()) for v in xphi], xPhi_sum=float(xsum.upper()),
               majorant_sum=float((xc['F-1'] + xc['F+1']).upper()), R_tot=float(R_tot.upper()), RC_tot=float(RCt.upper()), xs_data=[float(v.upper()) for v in xs.values()],
               tube=TUBE, max_epsG=float(maxeps.upper()), max_normX=float(maxnX.upper()), max_normXinv=float(maxnP.upper()), max_tail_abs=float(maxtail.upper()), max_path_rad=float(maxpath.upper()),
               domain_ratio_max=(float(domratio.upper()) if TUBE == "path" else None), flint_ver=FLINT_VERSION,
               cont=cont, r1=OPTS.get("r1"), spiral_c=float(path.c.mid()), bootstrap=boot, cover=float(cover.lower()), ZB_used=ZB,
               trace=trace, min_ratio=mr, min_where=mw, dom_min=dmin, dom_where=dwhere, sup_ratio=sup_ratio, sec=round(time.time() - t0, 1), mutate=MUT)
    return rec


_INN = {}


def load_inner(ustar, z0):
    key = (ustar, z0, OPTS.get("r1"))
    if key not in _INN:
        save = sys.argv
        sys.argv = ["n0_flow.py", "--M=1"]
        import n0_flow as NF
        sys.argv = save
        if OPTS.get("r1") is None:
            _INN[key] = NF.Inner(float(ustar), float(z0))
        else:
            class SpiralInner(NF.Inner):
                """the double-precision reference on the continuity path: the ray to |z| = r1, then z = u* e^{(i - c)theta}"""
                def __init__(self, ustar, z0, r1):
                    self.c = float(la.log(arb(ustar / r1))) / NF.ALPHA
                    self.r1 = r1
                    self.u, self.z0 = ustar, z0
                    self.Ua = 1 / z0
                    self.e = NF.NI.cis(-NF.ALPHA)
                    self.T1 = self.Ua - 1 / r1
                    self.T2 = NF.ALPHA
                    self.path = NF.Legs([0.0, self.T1, self.T1 + self.T2], self.zdz)
                    self.fwd()

                def zdz(self, tau):
                    if tau <= self.T1:
                        U = self.Ua - tau
                        return 1 / (U * self.e), 1 / (U * U * self.e)
                    s_ = tau - self.T1
                    th = NF.ALPHA - s_
                    z = self.u * complex(float(la.cos(arb(th))), float(la.sin(arb(th)))) * float(la.exp(arb(-self.c * th)))
                    return z, (self.c - 1j) * z
            _INN[key] = SpiralInner(float(ustar), float(z0), float(OPTS["r1"]))
    return _INN[key]


def actual_ratio(rec, Xats, panels, alpha):
    """min over the panel ends and the 7 components of x / |Z1| with Z1 the double-precision first-order solution of n0_inner.py
    (the same Y_in model: a value, not a bound); the certified x must be at least the actual"""
    inn = load_inner(rec["ustar"], rec["z0"])
    worst, where = 1e300, None
    for (kind, va, vb), xs in zip(panels, Xats):
        tau = inn.Ua - float(vb) if kind == "ray" else inn.T1 + float(alpha) - float(vb)
        _, Z1 = inn.state(tau)
        for i in range(NY):
            a = abs(Z1[i])
            if a > 1e-9:
                r = float(xs[i].lower()) / a
                if r < worst:
                    worst, where = r, (kind, float(vb), i)
    return worst, where


def checks(rec):
    """the bars of the task: x >= the actual |Z1| at the stored end points, x >= n0_flow's value (5082.53, within its error),
    x < the majorant of this u*, ok flags"""
    bad = []
    flow = None
    import csv
    for r in ([] if "cont" in OPTS else csv.DictReader(open(os.path.join(HERE, OPTS.get("flowcsv", "data/n0_flow.csv"))))):
        if r["M"] == "1" and r["ustar"] == OPTS.get("ustar", "0.00850084") and r["mode"] == "sup_cert":
            flow = float(r["x_sum"])
            act = float(r["actual_sum"])
    s = rec["xPhi_sum"]
    if "cont" in OPTS:                      # the continuity path has no reference row of n0_flow.csv: the references are the checks on the path
        pass
    elif flow is None:
        bad.append("no n0_flow.csv row for this u*")
    else:
        if not s >= flow * (1 - 5e-3):
            bad.append(f"x = {s:.5g} is below n0_flow's {flow} (within its error 5e-3)")
        if not s >= act:
            bad.append(f"x = {s:.5g} is below the actual {act}")
    if "cont" not in OPTS and not s < rec["majorant_sum"]:
        bad.append(f"x = {s:.5g} is not below the majorant {rec['majorant_sum']}")
    if rec.get("min_ratio") is not None and not rec["min_ratio"] >= 1 - 1e-4:
        bad.append(f"x is below the actual |Z1| somewhere: min x/|Z1| = {rec['min_ratio']:.5f} at {rec['min_where']}")
    if rec.get("dom_min") is not None and not rec["dom_min"] >= 1 - 1e-3:
        bad.append(f"the forcing bound is below the true forcing: min ratio {rec['dom_min']:.4f} at {rec['dom_where']}")
    if rec.get("bootstrap") is not None and not rec["bootstrap"]["margin"] >= 10:
        bad.append(f"the bootstrap ball XBALL = {rec['bootstrap']['xball']:.3g} is not 10 times 2 max x/m = {2 * rec['bootstrap']['max_x_over_m']:.3g}")
    if not rec.get("sup_ratio", 0) <= 1:
        bad.append(f"the sup Mc of |B| over the disc and the polydisc (the second derivative over the ball) is below a sampled |B|: ratio {rec['sup_ratio']:.3g}")
    if not rec["jac_worst"] <= 1e-12:
        w = max(rec["jac_check"], key=rec["jac_check"].get)
        bad.append(f"the Jacobian differs from a central difference of the field: {rec['jac_worst']:.3g} at {w}")
    if not (rec["ndata"] and rec["ok_smallZ"] and rec["ok_pad"]):
        bad.append(f"flags: (H8) in delta_ref {rec['ndata']}, B5(1) at z0 {rec['ok_smallZ']}, pad {rec['ok_pad']}")
    return bad, flow


CSV_FIELDS = ["ustar", "L0", "z0", "box", "panels", "dU", "dth", "node", "nodearc", "Zp", "L", "rY", "xPhi_m1", "xPhi_p1", "xPhi_sum", "majorant_sum", "n0_flow_sum",
              "max_int_A", "max_radB", "ok", "sec"]


def write_csv(path, rec, bad):
    import csv
    flow = None
    for r in csv.DictReader(open(os.path.join(HERE, OPTS.get("flowcsv", "data/n0_flow.csv")))):
        if r["M"] == "1" and r["ustar"] == OPTS.get("ustar", "0.00850084") and r["mode"] == "sup_cert":
            flow = r["x_sum"]
    row = dict(ustar=rec["ustar"], L0=rec["L0"], z0=rec["z0"], box=OPTS.get("boxre", "1.2e-9"), panels=rec["panels"], dU=rec["dU"], dth=rec["dth"],
               node=rec.get("node", "0.5"), nodearc=rec.get("nodearc", "0.01"), Zp=rec["Zp"], L=OPTS.get("L", "80"), rY=OPTS.get("rY", "0.2"), xPhi_m1="%.6g" % rec["xPhi"][0], xPhi_p1="%.6g" % rec["xPhi"][1],
               xPhi_sum="%.6g" % rec["xPhi_sum"], majorant_sum=rec["majorant_sum"], n0_flow_sum=flow, max_int_A="%.4g" % rec["maxhnorm"],
               max_radB="%.3g" % rec["maxradB"], ok=not bad, sec=rec["sec"])
    old = list(csv.DictReader(open(path))) if os.path.exists(path) else []
    for r in old:                                            # rows from before the widths and Z' were recorded: the defaults they ran with
        r.setdefault("node", "0.5")
        r.setdefault("nodearc", "0.01")
        r.setdefault("Zp", "0.002")                          # the working radius of B5' before the repair (the path start outside it)
        if r["Zp"] == "0.002":
            r["ok"] = "False"
    key = lambda r: (str(r["ustar"]), str(r["L0"]), str(r["dU"]), str(r["dth"]), str(r["node"]), str(r["nodearc"]), str(r["Zp"]), str(r["L"]), str(r["rY"]),
                     str(r["box"]))
    keep = {key(r): r for r in old}
    keep[key(row)] = {k: str(v) for k, v in row.items()}
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CSV_FIELDS, lineterminator="\n")
        w.writeheader()
        for r in keep.values():
            w.writerow(r)


def estimate():
    """ln n0 at a larger u* (CONJECTURE, not a bound): the certified chain's ln n0 at u* = 0.0081 (b7_ift_flow.json), moved by the terms
    of C_E and of B7's degree test that change with u*: 1/(2 u*), (1 - mu+) ln u*, ln of the flow sum (n0_flow's sampled sums, flat in
    u*), and -ln(1 - R), R = ||V|| ||V^-1|| eps_L(u*); the adjoint, J(X) and B8's data are held (an assumption)"""
    import csv
    import b5_label as LB
    base = json.load(open(os.path.join(HERE, "b7_ift_flow.json")))["ln_n0"]
    lab = json.load(open(os.path.join(HERE, "b5_label.json")))
    rows = {}
    for f in ("data/n0_flow.csv", "data/n0_flow_u0.0087_0.0091.csv"):
        for r in csv.DictReader(open(os.path.join(HERE, f))):
            if r["M"] == "1" and r["mode"] == "sup":
                rows[float(r["ustar"])] = float(r["x_sum"])
    mu, Vn, Vin, u0 = lab["mu_hi"], lab["V_norm"], lab["Vinv_norm"], 0.0081
    R0 = Vn * Vin * lab["epsL"]
    print(f"certified at u* = {u0}: ln n0 = {base} (grid 0.05); R = {R0:.4f}")
    for u in (0.0087, 0.0091):
        out, _ = LB.run(ZL=str(u), Zf=lab["Zf"], ncell=lab["ncell"], verbose=False)
        R = Vn * Vin * out["epsL"]
        d = [-(1 / (2 * u0) - 1 / (2 * u)), (1 - mu) * (la.flog(u) - la.flog(u0)), la.flog(rows[u] / rows[u0]),
             la.flog(1 - R0) - la.flog(1 - R)]
        print(f"u* = {u}: eps_L {out['epsL']:.4f}, R {R:.4f}; changes in ln n0: 1/(2u*) {d[0]:+.3f}, (1-mu)ln u* {d[1]:+.3f}, "
              f"flow sum {d[2]:+.3f}, 1-R {d[3]:+.3f}; ln n0 = {base + sum(d):.2f} (conjecture)")
    return 0


def csv_row():
    """add the row of a stored record (--json=) to --csv= (the row a run with --csv= would have written)"""
    path = OPTS["json"] if os.path.isabs(OPTS["json"]) else os.path.join(HERE, OPTS["json"])
    rec = json.load(open(path))
    write_csv(os.path.join(HERE, OPTS["csv"]), rec, [] if rec["ok"] else ["record not ok"])
    return 0


def pertcheck():
    """Planted check of the perturbation lemma (B_chain.md 17.6): a polynomial system X' = X (A_0 + A_1 s + A_2 s^2) with a stiff
    diagonal (rate 0.7 on three rows) and a perturbation E(s) with every entry equal to eps = 1e-3 (the largest modulus allowed,
    all aligned), integrated in double precision (DOP853, rtol 1e-13) against the Taylor model X_bar that perturbation_factor
    reads. Pass: max_ij |X(h) - X_bar(h)| <= epsG ||X_bar(h)||_inf, and the bound is within 1e3 of the observed value (a bound, not
    an overflow). --mutate=pertdiv (epsG / 1000) must fail."""
    import numpy as np
    from scipy.integrate import solve_ivp
    rng = np.random.default_rng(366)
    ctx.prec = 256
    h, eps, rate = 1.0, 1e-3, 0.7
    Ac = [rng.standard_normal((NY, NY)) + 1j * rng.standard_normal((NY, NY)) for _ in range(3)]
    Ac[0] = Ac[0] * 0.3 + np.diag([-rate, -rate, 0, 0, -rate, 0, 0])
    Ac[1] *= 0.3
    Ac[2] *= 0.3
    ph = rng.uniform(0, 2 * np.pi, (NY, NY))
    om = rng.uniform(1, 5, (NY, NY))
    Em = lambda s: eps * np.ones((NY, NY))                   # every entry at the bound, all aligned (the worst alignment of E's entries)
    def rhs(s, y):
        X = y.reshape(NY, NY)
        A = Ac[0] + Ac[1] * s + Ac[2] * s * s + Em(s)
        return (X @ A).ravel()
    sol = solve_ivp(rhs, (0, h), np.eye(NY, dtype=complex).ravel(), method="DOP853", rtol=1e-13, atol=1e-15)
    Xn = sol.y[:, -1].reshape(NY, NY)
    Am = [acb_mat([[acb(float(M[i, j].real), float(M[i, j].imag)) for j in range(NY)] for i in range(NY)]) for M in Ac]
    hb = arb(h)
    beta = [mnorm(M) for M in Am]
    Htot = sum((beta[m] * la.pow_arb(hb, arb(m + 1)) / (m + 1) for m in range(3)), arb(0))
    Xi, Psi, psi, K = [ident()], [ident()], [arb(1)], 0
    while True:
        k = K
        acc, acc2, pacc = acb_mat(NY, NY), acb_mat(NY, NY), arb(0)
        for m in range(0, min(k, 2) + 1):
            acc, acc2, pacc = acc + Xi[k - m] * Am[m], acc2 + Am[m] * Psi[k - m], pacc + psi[k - m] * beta[m]
        Xi.append(acc * acb(arb(1) / (k + 1)))
        Psi.append(acc2 * acb(-arb(1) / (k + 1)))
        psi.append(pacc / (k + 1))
        K += 1
        if K >= 8:
            tail = la.exp(Htot) - sum((psi[j] * la.pow_arb(hb, arb(j)) for j in range(K + 1)), arb(0))
            if tail < arb("1e-20"):
                break
    epsG, ie, nX, nP = perturbation_factor(Xi, Psi, K, hb, tail, arb(eps) * (1 + arb("1e-12")))
    Xb = acb_mat(NY, NY)
    c = arb(1)
    for k in range(K + 1):
        Xb = Xb + Xi[k] * acb(c)
        c = c * hb
    Xbn = np.array([[complex(float(Xb[i, j].real.mid()), float(Xb[i, j].imag.mid())) for j in range(NY)] for i in range(NY)])
    diff = float(np.max(np.abs(Xn - Xbn)))
    nXh = float(np.max(np.sum(np.abs(Xbn), axis=1)))
    bound = float(epsG.upper()) * nXh
    print(f"planted check: max|X - X_bar| = {diff:.3e}, bound epsG ||X_bar|| = {bound:.3e} (epsG = {float(epsG.upper()):.3e}, "
          f"int e = {float(ie.upper()):.3e}, ||X|| {float(nX.upper()):.3g}, ||X^-1|| {float(nP.upper()):.3g}); ratio observed/bound = {diff / bound:.3g}")
    ok = diff <= bound and bound <= 1e3 * diff
    print("planted check: " + ("PASS" if ok else "FAIL") + (f"   [MUTATION {MUT}: " + ("NOT caught]" if ok else "caught]") if MUT else ""))
    if MUT:
        return 1 if not ok else 3
    return 0 if ok else 1


def main():
    if "estimate" in sys.argv[1:]:
        return estimate()
    if "pertcheck" in sys.argv[1:]:
        return pertcheck()
    if "csvrow" in sys.argv[1:]:
        return csv_row()
    try:
        rec = run()
    except RuntimeError as ex:
        print(f"FAIL: {ex}")
        print(f"MUTATION {MUT}: caught (exit 1)" if MUT else "checks: FAIL")
        return 1
    if isinstance(rec, int):
        print(f"MUTATION {MUT}: caught (exit 1)" if MUT else "failed")
        return 1
    bad, flow = checks(rec)
    rec["ok"] = not bad
    if MUT == "tube1e12":                                    # the tube read on the path: 10^12 times larger must move the sum and the ball
        base = json.load(open(os.path.join(HERE, OPTS["base"]) if not os.path.isabs(OPTS["base"]) else OPTS["base"]))
        rel = abs(rec["xPhi_sum"] - base["xPhi_sum"]) / base["xPhi_sum"]
        print(f"MUTATION tube1e12: sum x_Phi/u* {rec['xPhi_sum']:.6g} against {base['xPhi_sum']:.6g} (relative change {rel:.2e}); "
              f"max radB {rec['maxradB']:.2e} against {base['maxradB']:.2e}; max epsG {rec['max_epsG']:.2e} against {base['max_epsG']:.2e}: "
              + ("the ball moved (caught, exit 1)" if rel > 1e-6 else "NOT moved (exit 3)"))
        return 1 if rel > 1e-6 else 3
    print(f"sum x_Phi/u* = {rec['xPhi_sum']:.6g}  (x_Phi,-1 = {rec['xPhi'][0]:.6g}, x_Phi,+1 = {rec['xPhi'][1]:.6g}); n0_flow {flow}; "
          f"majorant {rec['majorant_sum']:.1f}; panels {rec['panels']}; {rec['sec']} s")
    if "csv" in OPTS and not MUT:
        write_csv(os.path.join(HERE, OPTS["csv"]), rec, bad)
    if "json" in OPTS:
        json.dump(rec, open(os.path.join(HERE, OPTS["json"]) if not os.path.isabs(OPTS["json"]) else OPTS["json"], "w"), indent=1)
    if bad:
        for b in bad:
            print("FAIL: " + b)
        print(f"MUTATION {MUT}: caught (exit 1)" if MUT else "checks: FAIL")
        return 1
    if MUT == "noeps":
        base = json.load(open(os.path.join(HERE, OPTS.get("base", "b5_flow_u0.0085.json"))))
        rel = abs(rec["xPhi_sum"] - base["xPhi_sum"]) / base["xPhi_sum"]
        print(f"MUTATION noeps: the eps-parts (ell, the C-row eps term) dropped change sum x_Phi by a relative {rel:.2e}: "
              + ("they do not matter at this n (bar 1e-6)" if rel < 1e-6 else "they matter"))
        return 0 if rel < 1e-6 else 1
    print(f"checks: PASS" + (f"   [MUTATION {MUT}: NOT caught]" if MUT else ""))
    return 3 if MUT else 0


if __name__ == "__main__":
    sys.exit(main())
