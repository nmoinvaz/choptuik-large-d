#!/usr/bin/env python3
"""Lemma J1, hypothesis H2 at M harmonics in ball arithmetic along the spiral paths gamma' (proof/J1_h2_M3_cert.md, #364).

Replaces the sampled sups of j1_h2_M3.py (doubles) by enclosures cell by cell ALONG THE PATH: python-flint arb/acb at 192 bits,
lemma S's tube over the real box +-1e-9 about Theorem A(3)'s zero (tube factor 5781, proof/J1_tube_box.md), the cells of b5_bounds.py
(cell_inner, cell_jac, cell_residual, cell_eps_part, cell_vt_lip; M-generic) on z-boxes that enclose the path, and the Volterra
recursion of j1_h2_M3.volterra as an upper sum in ball arithmetic. Numbers are enclosures given the inputs named in the note.

  path    Part 1 to 3. gamma'(t): the ray arg z = pi/2 + kappa from |z| = z0 to r1 = t exp(-c alpha), then rho = t exp(-c theta),
          theta from alpha to 0. The path is cut into GAIN CELLS (a z-box from the exact parametrization, an interval of r on the ray
          and of theta on the spiral; width --cellw); on each, the moduli of the Jacobian blocks (the gammas), R_Phi, R_C, T_F, the
          eps-part l and G_max, the Lipschitz constant of the theta row are enclosed. Every cell is tested to lie in lemma S's domain
          D (U0 rho <= cos + sin, sin >= 0, r_p = 0.110; the run refuses a path that leaves it). Each gain cell is cut into
          QUADRATURE CELLS whose size is set by the kernel (change of Re 1/z <= --dh) and by ds / |z| <= 0.01; the
          recursion is the monotone upper sum: on a quadrature cell the kernel is bounded by exp((max h_j - min h_i)/2), h = Re 1/z,
          the integrand by the gain cell's sups, and the unknown by its sup on its own cell (the self term is solved).
          Start data: B5(1)(3)'s super-solution x0 = (I - L)^-1 (F + delta) with the sups enclosed over the sector |z| <= Z0 =
          z0 / cos kappa (b5_bounds cells, finer than b5sups), delta = (H8) as an input.
  bridge  Part 4. The label bridge of j1_h2.py on the real axis with V, Lambda of the generator (rev.generator, rev.eigen_frame), the
          sups of gF, gP, gC, kP, kC over real cells with the state widened by pad, and the real-axis sups of R_Phi, R_C, T_F.

    python3 j1_h2_path_M3.py path    [--M=3] [--targets=0.0045,0.006,...] [--c=auto|0.03] [--dh=0.005] [--cellw=0.02] [--json=f]
        --c=auto takes the smallest c of j1_h2_M3.pick_c's grid whose path is in D in balls (up to 0.95 or the endpoint's own ratio); a path
        outside D is refused (exit 1). --dh bounds the change of Re 1/z on a quadrature cell, --cellw is the width of a gain cell.
    python3 j1_h2_path_M3.py bridge  --path=a.json,b.json [--lnn=82,89,100] [--pad=5e-8,1e-12] [--json=f]
        the real-axis bridges and the chain with the fewest path targets (breadth-first over the targets of the path files).
        Its terms carry M = 1's harmonic counts (2 for the odd and 3 for the even group), so at M = 3 it is a planning run; the
        record of the proof is j1_close_M3.py h2, which replaces `bridge` by one with M's counts
    python3 j1_h2_path_M3.py check   [--M=3|1]    controls (a) to (d), the planted recursion, the second implementation of the Jacobians
    python3 j1_h2_path_M3.py csv     --path=a.json,... --sampled=s.json,... --csv=solver/proof/data/j1_h2_path_M3.csv
        --sampled: `j1_h2_M3.py path --M=3 --targets=... --json=s.json` (doubles, sampled sector sups), the same targets
    --mutate=loopsign (the Phi <- P and Phi <- C gains dropped), fastsign (the fast kernel's sign), cell (cell radii halved): `check` exits 1
    --M=1 runs the same code at one harmonic (lemma S at r_p = 0.141, centre zero), for the controls (b).
Needs python-flint 0.9.0 and the sibling scripts. No 80-bit longdouble. Exit 0 when the run closes or the checks pass, 1 otherwise.
The x it reports is the value at the target, not its maximum along the path, and it is not compared with --xball.
"""
import json
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
CMD = next((a for a in sys.argv[1:] if not a.startswith("--")), "path")
MUT = OPTS.get("mutate")
if MUT not in (None, "loopsign", "fastsign", "cell"):
    print(f"unknown mutation {MUT}")
    sys.exit(2)
M = int(OPTS.get("M", "3"))
_ARGV = sys.argv
sys.argv = [_ARGV[0], f"--M={M}"]               # the sibling scripts parse argv at import (M, mutate names of their own)
from flint import acb, acb_mat, arb, arb_mat, ctx  # noqa: E402
import la  # noqa: E402
import b5_numeric as BN  # noqa: E402  (sets b5_system's M)
import b5_formulas as BF  # noqa: E402
import b5_bounds as BB  # noqa: E402
import j1_labelflow_M3_rev as R  # noqa: E402
sys.argv = _ARGV

ODD, EVEN = BB.ODD, BB.EVEN
NO, NE = len(ODD), len(EVEN)
NY = 2 * NO + NE
COMPS = BB.COMPS
IDX = {c: i for i, c in enumerate(COMPS)}
IP = [IDX[("P", m)] for m in ODD]
IF = [IDX[("F", m)] for m in ODD]
IC = [IDX[("C", k)] for k in EVEN]
IV = [IDX[("v", k)] for k in EVEN]
PREC = 192
ctx.prec = PREC
up = BB.up
RP = OPTS.get("rp", {1: "0.141", 3: "0.110"}[M])         # lemma S's r_p (B_chain 17.1, J1_M3 1)
KAPPA = OPTS.get("kappa", "0.3")
Z0PATH = OPTS.get("z0", "0.002")
L0 = float(OPTS.get("L0", "82"))                         # the constants hold for every ln n >= L0
GAMMA = 0.3
XBALL = arb(OPTS.get("xball", "1e14"))                   # the bootstrap ball 2x <= XBALL (an input; nothing here compares max x with it)
DELTA = {k: arb(v) for k, v in zip("PFCv", OPTS.get("delta", "1,200,10,20").split(","))}   # (H8)(ii) data of B5(1) at z0: an input
PI = arb.pi()
THR = float(OPTS.get("thr", "0.01"))                     # quadrature: ds gamma / |z| per cell
DHMAX = float(OPTS.get("dh", "0.04"))                    # quadrature: change of Re(1/z) per cell


def A(x):
    return arb(x)


def fl(x):
    return float(x.upper())


def ivl(a, b):
    """an arb ball containing every real between the balls a and b"""
    lo, hi = a.lower(), b.upper()
    m = (lo + hi) / 2
    return arb(m.mid(), ((hi - lo) / 2 + m.rad()).upper())


# ======================================================================================================================
# the inner solution: lemma S over the real box, the derived polynomials, the cells
# ======================================================================================================================
class Inner:
    """lemma S's representation in the form b5_bounds' cells read: Y_N polynomials (ball coefficients over the box) and the tube
    eta_j <= (rho / w_j) |z|^k_j on D; the tube of the box is the centre's rho times `tubefac` (J1_tube_box.md)"""

    def __init__(self, rp, box, tubefac):
        ctx.prec = PREC
        S = R.lemma_S(rp, box, tube="centre", tubefac=tubefac)
        ctx.prec = PREC
        self.S = S
        self.rp = rp
        self.rep = dict(P=S["P"], Q=S["Q"], C=S["C"], w=S["w"], ok=S["ok"], lip=S["lip"], N=S["N"], comps=S["comps"],
                        eta={cp: (S["rho"] / A(S["wts"][i]), S["kw"][cp]) for i, cp in enumerate(S["comps"])})
        self.dp = BB.derived_polys(self.rep)
        ctx.prec = PREC
        self.o = BB.acb_ops(self.rep["w"])
        self.U0 = A(2).sqrt() / (A(rp) * A(rp))
        self.eps0 = la.exp(A(-L0))
        self.t0 = la.exp(A(-2 * GAMMA * L0))
        self.wpad = XBALL * self.eps0 / A(Z0PATH)         # |W| <= 2 x eps m <= XBALL eps m, m_Phi = |z|, |W_C|/|z| <= XBALL eps / z0

    def cell(self, z, rmax, wpad=None):
        return BB.cell_inner(self.rep, self.dp, z, rmax, self.wpad if wpad is None else wpad)

    def consts(self, z, rmax, wpad=None, extra=True):
        """one cell's enclosures: J (gammas, blocks by key), R_Phi, R_C, T_F, ell, G_max, vt_lip"""
        q = self.cell(z, rmax, wpad)
        J = BB.cell_jac(self.o, q)
        rph, rc, tf = BB.cell_residual(self.o, q, self.eps0, self.t0)
        out = dict(J=J, R_phi=rph, R_C=rc, TF=tf)
        if extra:
            el, G = BB.cell_eps_part(self.o, q, self.t0)
            out.update(ell=el, G=G, vt_lip=BB.cell_vt_lip(self.o, q, self.eps0, self.t0, A(1)))
        return out, q


def amaxv(a, b):
    return b if b > a else a


def merge_max(dst, src):
    for k, v in src.items():
        dst[k] = v if k not in dst else amaxv(dst[k], v)


# ======================================================================================================================
# the path: gain cells (z-boxes from the exact parametrization), lemma S's domain test, quadrature cells
# ======================================================================================================================
class Path:
    def __init__(self, t, z0, kappa, c):
        self.t, self.z0, self.kappa, self.c = A(t), A(z0), A(kappa), A(c)
        self.alpha = PI / 2 + self.kappa
        self.ca, self.sa = la.cos(self.alpha), la.sin(self.alpha)
        self.r1 = self.t * la.exp(-self.c * self.alpha)
        self.sq = (1 + self.c * self.c).sqrt()
        self.sphi_spiral = self.c / self.sq

    # --- a ray cell [ra, rb] and a spiral cell [tha, thb] (tha < thb): z-box, |z| range, h = Re 1/z range, ds, sin(phi), cos+sin
    def ray_cell(self, ra, rb):
        rr = ivl(ra, rb)
        z = acb(rr * self.ca, rr * self.sa)
        if MUT == "cell":
            z = acb(arb(z.real.mid(), z.real.rad() / 2), arb(z.imag.mid(), z.imag.rad() / 2))
        return dict(kind="ray", z=z, zmin=arb(ra), zmax=arb(rb), hmin=self.ca / arb(ra), hmax=self.ca / arb(rb), ds=arb(rb) - arb(ra),
                    sphi=A(1), rmax=arb(rb), lo=ra, hi=rb, dom=self.dom_test(arb(rb), self.alpha, self.alpha))

    def spiral_cell(self, tha, thb):
        tb = ivl(tha, thb)
        z = self.t * la.cexp(acb(-self.c * tb, tb))
        if MUT == "cell":
            z = acb(arb(z.real.mid(), z.real.rad() / 2), arb(z.imag.mid(), z.imag.rad() / 2))
        rho_hi = self.t * la.exp(-self.c * arb(tha))       # |z| decreases with theta
        rho_lo = self.t * la.exp(-self.c * arb(thb))
        h = la.exp(self.c * tb) * la.cos(tb) / self.t
        return dict(kind="spiral", z=z, zmin=rho_lo, zmax=rho_hi, hmin=A(h.lower()), hmax=A(h.upper()),
                    ds=rho_hi * self.sq * (arb(thb) - arb(tha)), sphi=self.sphi_spiral, rmax=rho_hi, lo=tha, hi=thb,
                    dom=self.dom_test(rho_hi, arb(tha), arb(thb)))

    def dom_test(self, rho_max, tha, thb):
        """U0 rho_max <= min over the cell of cos + sin (concave on [-pi/4, 3pi/4], so the smaller end value), and sin >= 0 on the cell"""
        ths = (tha, thb)
        cs = [la.cos(th) + la.sin(th) for th in ths]
        lo = min((x.lower() for x in cs), key=float)
        sin_ok = bool(tha.lower() >= 0) and bool(thb.upper() <= 3 * PI / 4)      # theta in [0, 3pi/4] so sin >= 0 and the concavity holds
        ratio = self.U0 * rho_max / A(lo)
        return dict(ratio=ratio, ok=bool(sin_ok and ratio <= 1))

    U0 = None


def cut(a, b, n, geometric=False):
    """n+1 edges from a to b (arb), uniform or geometric"""
    a, b = A(a), A(b)
    if not geometric:
        return [a] + [a + (b - a) * i / n for i in range(1, n)] + [b]
    q = la.exp(la.log(b / a) / n)
    out = [a]
    for i in range(1, n):
        out.append(out[-1] * q)
    out.append(b)
    return out


def path_cells(P, inner, cellw):
    """gain cells along gamma' in path order: ray (geometric edges, relative width cellw), then the spiral (theta decreasing, step cellw)"""
    P.U0 = inner.U0
    cells = []
    n_ray = max(1, int(float(la.log(P.r1 / P.z0).upper() / cellw)) + 1)
    e = cut(P.z0, P.r1, n_ray, geometric=True)
    for i in range(n_ray):
        cells.append(P.ray_cell(e[i], e[i + 1]))
    n_sp = max(1, int(float(P.alpha.upper() / cellw)) + 1)
    e = cut(P.alpha, A(0), n_sp)                           # theta from alpha down to 0
    for i in range(n_sp):
        cells.append(P.spiral_cell(e[i + 1], e[i]))         # cell [tha, thb] = [e[i+1], e[i]]
    return cells


# ======================================================================================================================
# B5(1)(M)'s super-solution at the working radius (the start data), sups enclosed over the sector |z| <= Z
# ======================================================================================================================
def sector_sups(inner, Z, kappa, n_r=8, d_theta=0.05, wpad=None):
    """b5_bounds' cells over {|z| <= Z, 0 <= arg z <= pi/2 + kappa} (a disc around 0 and polar cells): J, R_Phi, R_C, T_F, ell, G_max, vt_lip"""
    alpha = PI / 2 + A(kappa)
    cells = BB.make_cells(Z, alpha, n_r=n_r, d_theta=d_theta)
    J, ell = {}, {}
    mx = dict(R_phi=A(0), R_C=A(0), TF=A(0), G=A(0), vt_lip=A(0))
    for (z, r1, r2) in cells:
        c, _ = inner.consts(z, up(r2), wpad)
        merge_max(J, c["J"])
        merge_max(ell, c["ell"])
        for k in mx:
            mx[k] = amaxv(mx[k], c[k])
    return dict(J=J, ell=ell, ncells=len(cells), **mx)


def b5_superdata(inner, Z, kappa, n_r=8, d_theta=0.05, delta=None, forcing=True):
    """the super-solution x0 = (I - L)^-1 (F + delta) of B5_inner 3 (b5_bounds.run's recipe), verified as b + L x < x in balls;
    returns x per component (arb upper bounds), the sups, the Perron-type norm and ok"""
    sups = sector_sups(inner, Z, kappa, n_r, d_theta)
    cover = A(inner.rp) * A(inner.rp) * la.sin(PI / 4 - A(kappa))          # the sector |z| <= Z, arg <= pi/2 + kappa lies in D when Z <= R+ sin(pi/4 - kappa)
    sups["in_D"] = bool(A(Z) <= cover and A(kappa) <= arb("0.385"))
    L, idx = BB.assemble(sups["J"], sups["ell"], Z, float(kappa), inner.eps0, sups["vt_lip"])
    n = len(COMPS)
    sk = la.sin(A(kappa))
    a = sk / 2
    Fj = {}
    for c in COMPS:
        Fj[c] = {"F": sups["R_phi"] / (a - sk * A(Z)), "C": sups["R_C"] * A(Z), "v": 2 * sups["TF"]}.get(c[0], A(0)) if forcing else A(0)
    dl = DELTA if delta is None else delta
    b = [Fj[c] + dl[c[0]] for c in COMPS]
    bmax = max(fl(v) for v in b)
    b = [v + A(bmax) * arb("1e-6") for v in b]
    Lm = acb_mat([[acb(L[i][j]) for j in range(n)] for i in range(n)])
    Im = acb_mat(n, n)
    for i in range(n):
        Im[i, i] = acb(1)
    try:
        sol = (Im - Lm).solve(acb_mat([[acb(v * arb("1.001"))] for v in b]))
        xa = [arb(sol[i, 0].real.upper()) * arb("1.000001") for i in range(n)]
    except (ZeroDivisionError, ValueError):
        return dict(ok=False, why="I - L singular", sups=sups)
    good = all(bool(x > 0) for x in xa) and sups["in_D"]
    if good:
        for i in range(n):
            lhs = b[i] + sum((L[i][j] * xa[j] for j in range(n)), A(0))
            if not lhs < xa[i]:
                good = False
    lam = A(0)
    return dict(ok=good, x=xa, b=b, L=L, sups=sups, why=None if good else "b + L x < x fails")


# ======================================================================================================================
# gains of one gain cell, in the form the recursion reads
# ======================================================================================================================
def gain_form(c, inner):
    """c: consts of a cell (J, R_phi, R_C, TF, ell, vt_lip) -> matrices of arb upper bounds. F rows (scaled |z| |dG0/dY|): FP, FF, FC; the
    eps-part l (b5_bounds.assemble) goes in as one constant per source block; C rows CP, CC, Cv with the eps-part eps0 (J + 1)"""
    J, e0 = c["J"], inner.eps0
    mat = lambda r, s, rows, cols: [[J.get((((r, a)), (s, b)), A(0)) for b in cols] for a in rows]
    g = dict(FP=mat("F", "P", ODD, ODD), FF=mat("F", "F", ODD, ODD), FC=mat("F", "C", ODD, EVEN),
             CP=mat("C", "P", EVEN, ODD), CC=mat("C", "C", EVEN, EVEN), Cv=mat("C", "v", EVEN, EVEN))
    if MUT == "loopsign":                                       # MUTATION: the Phi <- P and Phi <- C loop gains dropped
        g["FP"] = [[A(0) for _ in ODD] for _ in ODD]
        g["FC"] = [[A(0) for _ in EVEN] for _ in ODD]
    g["lP"], g["lF"], g["lC"], g["lv"] = (c["ell"][k] for k in "PFCv")
    for key in ("CP", "CC", "Cv"):
        g[key] = [[v + e0 * (v + 1) for v in row] for row in g[key]]
    g["RPhi"], g["RC"], g["TF"] = c["R_phi"], c["R_C"], c["TF"]
    g["vt_lip"] = c["vt_lip"]
    return g


def matvec(Mx, v):
    return [sum((row[k] * v[k] for k in range(len(v))), A(0)) for row in Mx]


def fup(x):
    return arb(x.upper())


def volterra(inner, P, cells, gains, xs0, forcing=True, thr=None, dhmax=None):
    """the monotone upper sum for the majorant of proof/J1_M3.md 1 along gamma' (cells, gains: gain cells of path_cells and their
    gain_form). xs0: start x per component (COMPS order, arb). Returns dict(x_end per component, nquad, ...). With forcing=False and
    xs0 all 1: the homogeneous growth E_vol. x_Phi at s is |K(s,0)| x_Phi(0) |z0|/|z| + (1/|z|) int |K| (...), K = exp((h' - h)/2)"""
    thr = THR if thr is None else thr
    dhmax = DHMAX if dhmax is None else dhmax
    sign = -1 if MUT == "fastsign" else 1                            # MUTATION: the fast kernel's sign flipped
    z0 = P.z0
    h0 = P.ca / z0
    E0 = la.exp(sign * h0 / 2)
    xP0 = [xs0[i] for i in IP]
    xF0 = [xs0[i] for i in IF]
    xC0 = [xs0[i] for i in IC]
    xv0 = [xs0[i] for i in IV]
    sP = [A(0)] * NO                       # sum of ds X_F / 2 over the earlier cells
    AccF = [A(0)] * NO                     # sum of E_j (...) over the earlier cells
    AccC = [A(0)] * NE
    nq = 0
    X = None
    worstc = 0.0
    tfrun = A(0)                           # the b-mode term uses the largest T_F met so far on the path (B_chain 17.3: a sup, not a local value)
    for cell, g in zip(cells, gains):
        tfrun = amaxv(tfrun, g["TF"])
        # quadrature cells of this gain cell
        gsum = max(sum((g["FP"][m][k] + g["lP"] for k in range(NO)), A(0)) + sum((g["FC"][m][k] + g["lC"] for k in range(NE)), A(0))
                   for m in range(NO))
        dh = fl(cell["hmax"] - cell["hmin"])
        zmin = float(cell["zmin"].lower().mid())
        n = max(1, int(dh / dhmax) + 1, int(fl(cell["ds"]) / zmin / thr) + 1)
        edges = quad_edges(P, cell, n)
        for sub in edges:
            nq += 1
            zm, zM, hm, hM, ds, sphi = sub
            Ei = la.exp(sign * hM / 2)
            ei = la.exp(-sign * hm / 2)
            kz = ei / zm                                  # e_i / zmin_i
            w1 = kz * Ei * ds / zm                       # coefficient of the slow terms of the Phi row
            w2 = kz * Ei * ds                            # coefficient of the Phi <- Phi term
            xv = [v + ((2 * tfrun + 2 * inner.eps0 * g["vt_lip"] * XBALL) / sphi if forcing else A(0)) for v in xv0]
            # known parts
            aP = [xP0[m] + sP[m] for m in range(NO)]
            aF = [kz * (E0 * xF0[m] * z0 + AccF[m]) for m in range(NO)]
            aC = [xC0[k] + AccC[k] for k in range(NE)]
            sv = sum(xv, A(0))
            for m in range(NO):
                aF[m] = aF[m] + w1 * (g["lv"] * sv + (g["RPhi"] if forcing else A(0)))
            fv = matvec(g["Cv"], xv)
            for k in range(NE):
                aC[k] = aC[k] + ds * (fv[k] + (g["RC"] if forcing else A(0)))
            # the unknown (P, F, C) on this cell: X = a + C X with a nonnegative C of row sums < 1/2 (so the inverse of I - C is
            # nonnegative), hence the true sups satisfy X* <= (I - C)^-1 a, which is enclosed by a ball solve
            Cm = arb_mat(NY, NY)
            for m in range(NO):
                Cm[m, NO + m] = ds / 2
                for k in range(NO):
                    Cm[NO + m, k] = w1 * (g["FP"][m][k] + g["lP"])
                    Cm[NO + m, NO + k] = w2 * g["FF"][m][k] + w1 * g["lF"]
                for k in range(NE):
                    Cm[NO + m, 2 * NO + k] = w1 * (g["FC"][m][k] + g["lC"])
            for k in range(NE):
                for j in range(NO):
                    Cm[2 * NO + k, j] = ds * g["CP"][k][j]
                for l in range(NE):
                    Cm[2 * NO + k, 2 * NO + l] = ds * g["CC"][k][l]
            # row sums of u^-1 C u with u = (1 on P and C, theta on Phi): they bound the spectral radius of C, so I - C has a nonnegative inverse
            th = fl(la.exp(la.log(2 * w1 * gsum / ds) / 2))
            cmax = 0.0
            for i in range(NY):
                ui = th if NO <= i < 2 * NO else 1.0
                acc = A(0)
                for j in range(NY):
                    uj = th if NO <= j < 2 * NO else 1.0
                    acc = acc + Cm[i, j] * (uj / ui)
                cmax = max(cmax, fl(acc))
            worstc = max(worstc, cmax)
            if not cmax < 0.5:
                raise RuntimeError(f"quadrature cell too coarse: self row sum {cmax:.3f}")
            Imc = arb_mat(NY, NY)
            for i in range(NY):
                Imc[i, i] = A(1)
            sol = (Imc - Cm).solve(arb_mat([[v] for v in (aP + aF + aC)]))
            XP = [fup(sol[m, 0]) for m in range(NO)]
            XF = [fup(sol[NO + m, 0]) for m in range(NO)]
            XC = [fup(sol[2 * NO + k, 0]) for k in range(NE)]
            # update the accumulators with the cell's X (sup over the cell)
            sPs, sFs, sCs, svs = sum(XP, A(0)), sum(XF, A(0)), sum(XC, A(0)), sum(xv, A(0))
            fp, fc, ff = matvec(g["FP"], XP), matvec(g["FC"], XC), matvec(g["FF"], XF)
            for m in range(NO):
                sP[m] = sP[m] + ds / 2 * XF[m]
                AccF[m] = AccF[m] + Ei * (ds / zm * (fp[m] + fc[m] + g["lP"] * sPs + g["lC"] * sCs + g["lF"] * sFs + g["lv"] * svs
                                                     + (g["RPhi"] if forcing else A(0))) + ds * ff[m])
            cp, cc, cv = matvec(g["CP"], XP), matvec(g["CC"], XC), matvec(g["Cv"], xv)
            for k in range(NE):
                AccC[k] = AccC[k] + ds * (cp[k] + cc[k] + cv[k] + (g["RC"] if forcing else A(0)))
            X = dict(P=XP, F=XF, C=XC, v=xv)
    return dict(X=X, nquad=nq, worst_self=worstc)


def quad_edges(P, cell, n):
    """n quadrature cells of a gain cell as (zmin, zmax, hmin, hmax, ds, sin phi) with ds an upper bound of the arclength"""
    out = []
    if cell["kind"] == "ray":
        e = cut(cell["lo"], cell["hi"], n)
        for i in range(n):
            ra, rb = e[i], e[i + 1]
            out.append((ra, rb, P.ca / ra, P.ca / rb, rb - ra, A(1)))
    else:
        e = cut(cell["lo"], cell["hi"], n)                       # theta from tha to thb; the path runs the other way
        for i in range(n - 1, -1, -1):
            ta, tb = e[i], e[i + 1]
            tbb = ivl(ta, tb)
            rho_hi = P.t * la.exp(-P.c * ta)
            rho_lo = P.t * la.exp(-P.c * tb)
            h = la.exp(P.c * tbb) * la.cos(tbb) / P.t
            out.append((rho_lo, rho_hi, A(h.lower()), A(h.upper()), rho_hi * P.sq * (tb - ta), P.sphi_spiral))
    return out


# ======================================================================================================================
# one target
# ======================================================================================================================
def start_vector(sd):
    return list(sd["x"])


def run_target(inner, sd, t, c, cellw=0.02, thr=None, dhmax=None, z0=None, kappa=None, verbose=True):
    """Parts 1 to 3 for the real target t and the spiral constant c: gain cells, domain test, constants, the recursion (forced from the
    super-solution sd['x'], homogeneous from 1), the enclosures of x at the target"""
    t_start = time.time()
    z0 = z0 or Z0PATH
    kappa = kappa or KAPPA
    P = Path(t, z0, kappa, c)
    cells = path_cells(P, inner, cellw)
    dom_ok = all(cl["dom"]["ok"] for cl in cells)
    dom_max = max(fl(cl["dom"]["ratio"]) for cl in cells)
    if not dom_ok:
        if verbose:
            print(f"target {t}: c = {c}: REFUSED, gamma' leaves lemma S's domain D (U0 |z| / (cos + sin) up to {dom_max:.4f} > 1)", flush=True)
        return dict(t=t, c=c, ok=False, why=f"gamma' leaves lemma S's domain D (U0 |z| / (cos + sin) up to {dom_max:.4f} > 1)",
                    domain_ratio=dom_max, ncells=len(cells))
    gains, mx = [], dict(R_phi=A(0), R_C=A(0), TF=A(0), G=A(0), vt_lip=A(0))
    Jmax = {}
    ell = {}
    t1 = time.time()
    for cl in cells:
        cc, _ = inner.consts(cl["z"], up(cl["rmax"]))
        gains.append(gain_form(cc, inner))
        merge_max(Jmax, cc["J"])
        merge_max(ell, cc["ell"])
        for k in mx:
            mx[k] = amaxv(mx[k], cc[k])
    tcons = time.time() - t1
    xs = start_vector(sd)
    t2 = time.time()
    vf = volterra(inner, P, cells, gains, xs, forcing=True, thr=thr, dhmax=dhmax)
    vh = volterra(inner, P, cells, gains, [A(1)] * len(COMPS), forcing=False, thr=thr, dhmax=dhmax)
    tvol = time.time() - t2
    Xf, Xh = vf["X"], vh["X"]
    hom = max(fl(v) for key in ("P", "F", "C") for v in Xh[key])
    out = dict(t=t, c=c, ok=True, domain_ratio=dom_max, ncells=len(cells), nquad=vf["nquad"], self_coeff=vf["worst_self"],
               x_end={k: max(fl(v) for v in Xf[k]) for k in "PFCv"}, sum_xPhi=fl(sum(Xf["F"], A(0))),
               E_vol=float(la.log(arb(hom)).upper()), x_max=max(fl(v) for k in "PFCv" for v in Xf[k]),
               sups={k: fl(v) for k, v in mx.items()},
               gam={f"{a}{b}": max(fl(v) for k, v in Jmax.items() if k[0][0] == a and k[1][0] == b) for a, b in
                    (("F", "P"), ("F", "F"), ("F", "C"), ("C", "P"), ("C", "C"), ("C", "v"))},
               ell={k: fl(v) for k, v in ell.items()}, x_start={k: max(fl(sd["x"][i]) for i, cc_ in enumerate(COMPS) if cc_[0] == k) for k in "PFCv"},
               sec=dict(cells=tcons, volterra=tvol, total=time.time() - t_start))
    if verbose:
        print(f"target {t}: c = {c}, D: U0 |z| / (cos + sin) <= {dom_max:.5f} on all {len(cells)} gain cells; {vf['nquad']} quadrature cells "
              f"(self coefficient <= {vf['worst_self']:.3f}); E_vol = {out['E_vol']:.3f}; sum x_Phi = {out['sum_xPhi']:.4g}; "
              f"x_end {({k: float(f'{v:.4g}') for k, v in out['x_end'].items()})}  [{out['sec']['total']:.0f} s]", flush=True)
    return out


# ======================================================================================================================
# the label frame and the real axis (Part 4)
# ======================================================================================================================
def label_frame(inner):
    """V, Lambda of G = J_F(0) over the box (rev.generator, rev.eigen_frame), ||V||, ||V^-1||, mu_lo, mu_hi, delta (arb upper/lower bounds)"""
    ctx.prec = PREC
    G, Gf = R.generator(inner.S)
    lam, V, Vi, gap = R.eigen_frame(G)
    ctx.prec = PREC
    res = max(fl(R.upper(G[i, j] - Gf[i, j])) for i in range(NO) for j in range(NO))
    nV, nVi = R.inf_norm_up(V), R.inf_norm_up(Vi)
    re = [l.real for l in lam]
    mu_hi = arb(max((x.upper() for x in re), key=float))
    mu_lo = arb(min((x.lower() for x in re), key=float))
    return dict(lam=lam, V=V, Vi=Vi, nV=nV, nVi=nVi, mu_hi=mu_hi, mu_lo=mu_lo, delta=arb((mu_hi - mu_lo).upper()), gap=gap, G=G, Gf_diff=res)


def rows_norm(Mx, nr, nc):
    """inf-norm (largest row sum of moduli) of a list-of-lists of acb, upper bound"""
    return arb(max(sum((up(Mx[i][j]) for j in range(nc)), A(0)).upper() for i in range(nr)))


def mm(Aa, Bb):
    n, k, m = len(Aa), len(Bb), len(Bb[0])
    return [[sum((Aa[i][l] * Bb[l][j] for l in range(k)), acb(0)) for j in range(m)] for i in range(n)]


def tomat(cols, rows):
    return [[col[r] for col in cols] for r in rows]


def real_cell_consts(inner, t1, t2, pad, frame):
    """gF, gP, gC, kP, kC (B_chain 2.3 in the label frame) and R_Phi, R_C, T_F, ell on the real cell [t1, t2], the state widened by pad.
    t1 = 0 is allowed (the cell contains z = 0; the quotient (J_F - G)/z is formed without division)"""
    import b5_label as BL
    z = acb(ivl(arb(t1), arb(t2)))
    q = inner.cell(z, up(arb(t2)), pad)
    o = inner.o
    eta = inner.rep["eta"]
    zero_lo = arb(t1) if float(arb(t1)) > 0 else None
    Ct2 = {}
    for k in EVEN:
        p2, _ = BB.shift_down(inner.dp["Ct"][k], 1)
        Ct2[k] = p2(z) + BB.ball(eta[("c", k)][0] * up(arb(t2)) ** int(eta[("c", k)][1] - 2))
        if zero_lo is not None:
            Ct2[k] = Ct2[k] + BB.ball(pad / zero_lo)
    q["Ct2"] = Ct2
    Pz, Pt, C, Ct = q["P"], q["Pt"], q["C"], q["Ct"]
    Phi = o.sc(z, Pt)
    unit = lambda comps, j: {k: (acb(1) if k == j else acb(0)) for k in comps}
    NF = tomat([BL.jf_div(o, z, Pz, C, Ct, Ct2, unit(ODD, j)) for j in ODD], ODD)
    JP = tomat([BF.jac_blocks(o, z, Pz, Phi, Pt, Ct, C, dP=unit(ODD, j))["P"] for j in ODD], ODD)
    JC = tomat([BF.jac_blocks(o, z, Pz, Phi, Pt, Ct, C, dC=unit(EVEN, j))["C"] for j in EVEN], ODD)
    E0 = {k: v / 2 for k, v in BB.proj(Pz, Pz, EVEN, acb(0)).items()}
    KP = tomat([{k: v / 2 for k, v in BB.proj(C, BB.proj(Pz, unit(ODD, j), EVEN, acb(0)), EVEN, acb(0)).items()} for j in ODD], EVEN)
    KC = tomat([{k: v / 2 for k, v in BB.proj(unit(EVEN, j), E0, EVEN, acb(0)).items()} for j in EVEN], EVEN)
    Vl = [[frame["V"][i, j] for j in range(NO)] for i in range(NO)]
    Vil = [[frame["Vi"][i, j] for j in range(NO)] for i in range(NO)]
    out = dict(gF=rows_norm(mm(mm(Vil, NF), Vl), NO, NO), gP=rows_norm(mm(mm(Vil, JP), Vl), NO, NO), gC=rows_norm(mm(Vil, JC), NO, NE),
               kP=rows_norm(mm(KP, Vl), NE, NO), kC=rows_norm(KC, NE, NE))
    rph, rc, tf = BB.cell_residual(o, q, inner.eps0, inner.t0)
    el, _ = BB.cell_eps_part(o, q, inner.t0)
    out.update(R_phi=rph, R_C=rc, TF=tf, ell=el)
    return out


def real_grid(lo, hi, n):
    return cut(lo, hi, n, geometric=True)


def real_consts(inner, edges, pad, frame):
    return [dict(t1=edges[i], t2=edges[i + 1], **real_cell_consts(inner, edges[i], edges[i + 1], pad, frame)) for i in range(len(edges) - 1)]


def sups_from(cells, t0):
    """the sups of the real cells that meet [t0, u*]"""
    sel = [c for c in cells if bool(c["t2"] > t0)]
    out = {}
    for k in ("gF", "gP", "gC", "kP", "kC", "R_phi", "R_C", "TF"):
        out[k] = max((c[k] for c in sel), key=float)
    out["ell"] = {k: max((c["ell"][k] for c in sel), key=float) for k in "PFCv"}
    return out


def bridge(frame, sups, t0, xs0, u, zgrid, eps):
    """the label bridge of j1_h2.py on the real axis from the anchor t0 (amplitudes xs0 = dict P, F, C, v, per unit eps) to the points of zgrid
    (arb, t0 < z <= u): x(z) and the largest max_j x_j(z) eps / z (monotone: x(z_b) / z_a over each grid interval). All upper bounds."""
    nV, nVi, mu_hi, mu_lo, dl = frame["nV"], frame["nVi"], frame["mu_hi"], frame["mu_lo"], frame["delta"]
    gF, gP, gC, kP, kC = (sups[k] for k in ("gF", "gP", "gC", "kP", "kC"))
    ell = sups["ell"]
    kV = nV * nVi
    t0 = arb(t0)
    ue = la.exp(kC * u)
    A0 = la.exp(1 / (2 * t0)) * nVi * la.pow_arb(t0, -mu_hi) * xs0["F"] * eps * t0
    Wth = (xs0["v"] + 2 * sups["TF"]) * eps
    out, need, prev = [], A(0), t0
    for z in zgrid:
        dz = z - t0
        Gz = (gF + gP) * dz * la.pow_arb(t0, -dl) + 2 * gC * kP * ue * (la.pow_arb(z, 3 - dl) - la.pow_arb(t0, 3 - dl)) / (3 - dl)
        Gz = Gz + 2 * kV * (ell["F"] * (1 / t0 - 1 / z) + ell["P"] * dz) + 2 * nVi * 3 * ell["C"] * kP * dz * dz * dz
        SC = ue * (xs0["C"] * eps + dz * (sups["R_C"] * eps + kP * nVi * xs0["P"] * eps + 3 * Wth * arb("1.001") / 2))
        Fm = nVi * sups["R_phi"] * eps + gP * nVi * xs0["P"] * eps + gC * SC
        D = dz * la.pow_arb(t0, -mu_hi - 1) * la.exp(1 / (2 * t0)) * Fm
        AW = (A0 + D) * la.exp(Gz)
        eU = la.exp(-1 / (2 * z))
        xF = nV * la.pow_arb(z, mu_lo - 1) * eU * AW / eps
        fbP = nV * la.pow_arb(z, mu_lo + 1) * eU * AW
        xP = xs0["P"] + fbP / eps
        xC = SC / eps + ue * dz * kP * nVi * fbP / eps
        xv = xs0["v"] + 2 * sups["TF"]
        xm = max((xP, xF, xC, xv), key=float)
        need = amaxv(need, fup(xm * eps / prev))               # x is increasing in z; 1/z at the left end of the interval
        out.append(dict(z=z, P=fup(xP), F=fup(xF), C=fup(xC), v=fup(xv), need=fup(need)))
        prev = z
    return out


_BRIDGE_M1 = bridge                                   # j1_close_M3.py replaces `bridge` with M's counts


# ======================================================================================================================
# commands
# ======================================================================================================================
SAMPLED = {0.0045: (12.58, 1.7e7), 0.006: (14.37, 1.0e8), 0.0072: (16.88, 1.3e9), 0.0081: (18.67, 7.7e9), 0.00855: (18.85, 9.2e9)}   # proof/J1_M3.md 1
CANDIDATES = ("0.0030,0.0033,0.0034,0.0036,0.0038,0.0040,0.0042,0.0045,0.0048,0.0050,0.0052,0.0055,0.0058,0.0060,0.0062,0.0066,0.0069,"
              "0.0072,0.0076,0.0081,0.00855")


def c_grid():
    """the spiral constants of j1_h2_M3.pick_c: 80 values from 0.01 to 2 spaced geometrically"""
    return [float(f"{float(la.exp(la.log(arb(200)) * k / 79).mid()) / 100:.6f}") for k in range(80)]


def pick_c(inner, t, z0, kappa, cellw=0.02, rmax=0.95):
    """the smallest c of the grid whose path lies in lemma S's domain D in ball arithmetic up to rmax, or up to the endpoint's own ratio"""
    end = fl(inner.U0 * A(t))
    for c in c_grid():
        P = Path(t, z0, kappa, c)
        cells = path_cells(P, inner, cellw)
        mx = max(fl(cl["dom"]["ratio"]) for cl in cells)
        if all(cl["dom"]["ok"] for cl in cells) and mx <= max(rmax, end * (1 + 1e-9)):
            return c
    return None


def sector_Z0():
    return fl(A(Z0PATH) / la.cos(A(KAPPA)) * arb("1.0000001"))


def cmd_path():
    inner = Inner(RP, OPTS.get("box", "1e-9" if M == 3 else "0"), OPTS.get("tubefac", "5781" if M == 3 else "1"))
    Z0 = sector_Z0()
    sd = b5_superdata(inner, repr(Z0), KAPPA, n_r=12, d_theta=0.03)
    print(f"lemma S (M = {M}, r_p = {RP}) ok {inner.rep['ok']}; B5(1)({M}) at Z0 = {Z0:.7f}: super-solution ok {sd['ok']}; sups R_Phi {fl(sd['sups']['R_phi']):.3f} "
          f"R_C {fl(sd['sups']['R_C']):.3f} T_F {fl(sd['sups']['TF']):.3f}; x0 " + ", ".join(
              f"{k} {max(fl(sd['x'][i]) for i, c in enumerate(COMPS) if c[0] == k):.4g}" for k in "PFCv") if sd["ok"] else sd["why"], flush=True)
    if not sd["ok"]:
        return 1
    res = []
    for t in [float(v) for v in OPTS.get("targets", CANDIDATES).split(",")]:
        c = None if OPTS.get("c", "auto") == "auto" else float(OPTS["c"])
        if c is None:
            c = pick_c(inner, t, Z0PATH, KAPPA)
        r = run_target(inner, sd, t, c, cellw=float(OPTS.get("cellw", "0.02")), thr=float(OPTS.get("thr", THR)), dhmax=float(OPTS.get("dh", "0.005")))
        if t in SAMPLED:
            r["sampled"] = dict(E_vol=SAMPLED[t][0], sum_xPhi=SAMPLED[t][1])
        res.append(r)
    import flint
    out = dict(M=M, z0=Z0PATH, kappa=KAPPA, rp=RP, L0=L0, xball=fl(XBALL), python_flint=flint.__version__, flint=flint.__FLINT_VERSION__, prec=PREC,
               thr=THR, dh=float(OPTS.get("dh", "0.005")), cellw=float(OPTS.get("cellw", "0.02")), delta={k: fl(v) for k, v in DELTA.items()}, mutate=MUT,
               start=dict(Z0=Z0, in_D=bool(sd["sups"]["in_D"]), ncells=sd["sups"]["ncells"], x={k: max(fl(sd["x"][i]) for i, c in enumerate(COMPS) if c[0] == k) for k in "PFCv"},
                          sups={k: fl(v) for k, v in sd["sups"].items() if k in ("R_phi", "R_C", "TF", "G", "vt_lip")}),
               tube=dict(box=OPTS.get("box", "1e-9"), tubefac=OPTS.get("tubefac", "5781"), rho=fl(inner.S["rho"])), rows=res)
    if "json" in OPTS:
        json.dump(out, open(OPTS["json"], "w"), indent=1)
    return 0 if all(r["ok"] for r in res) else 1


def load_rows(paths):
    rows = []
    for p in paths.split(","):
        d = json.load(open(p))
        rows += [r for r in d["rows"] if r["ok"]]
    return sorted(rows, key=lambda r: r["t"])


def geo_grid(a, b, ratio):
    n = int(fl(la.log(arb(b) / arb(a))) / ratio) + 1
    return cut(a, b, n, geometric=True)[1:]


def run_chain(frame, cells, anchors, rows, u, lnn, pad):
    """the chain with the fewest path targets, by breadth-first search: a state is a B5 anchor (the real edge s0 and x of B5(1)) or a path target (t and
    its x_end); from a state the label bridge runs on the real axis as far as max_j x_j eps / z <= pad holds (zl), and every path target t with
    t0 < t <= zl whose own x_end eps / t <= pad is a next state; a state whose bridge reaches u* ends the chain"""
    eps = la.exp(A(-lnn))
    cache = {}

    def reach(key, t0, xs0):
        if key not in cache:
            zg = geo_grid(t0, u, 0.0002)
            br = bridge(frame, sups_from(cells, t0), t0, xs0, u, zg, eps)
            fail = next((i for i, b in enumerate(br) if fl(b["need"]) > pad), None)
            cache[key] = (None if fail is None else (zg[fail - 1] if fail > 0 else t0), br)
        return cache[key]

    frontier = []
    for k, anc in enumerate(anchors):
        if fl(max(anc["x"].values()) * eps / arb(anc["s0"])) <= pad:
            frontier.append((("B5", k), arb(anc["s0"]), anc["x"], None))
    seen = set()
    for depth in range(8):
        nxt = []
        for key, t0, xs0, parent in frontier:
            zl, br = reach(key, t0, xs0)
            if zl is None:
                chain, node = [], (key, t0, xs0, parent)
                stages = [dict(from_=fl(t0), to=fl(u), need_over_pad=fl(br[-1]["need"]) / pad)]
                while node[3] is not None:
                    par = node[3]
                    chain.append(float(node[1].mid()))
                    zp, brp = reach(par[0], par[1], par[2])
                    stages.append(dict(from_=fl(par[1]), to=float(node[1].mid()),
                                       need_over_pad=fl(next(b for b in brp if bool(b["z"] >= node[1].lower()))["need"]) / pad))
                    node = par
                anc = anchors[node[0][1]]
                return dict(anchor=anc["Z"], s0=fl(anc["s0"]), targets=chain[::-1], stages=stages[::-1], _last=(t0, xs0))
            for ri, r in enumerate(rows):
                if ri in seen or not (bool(arb(r["t"]) > t0 * arb("1.0000001")) and bool(arb(r["t"]) <= zl)):
                    continue
                if fl(max(r["x_end"].values()) * eps / arb(r["t"])) <= pad:
                    seen.add(ri)
                    nxt.append((("T", ri), arb(r["t"]), {k: A(v) for k, v in r["x_end"].items()}, (key, t0, xs0, parent)))
        frontier = nxt
        if not frontier:
            break
    return None


def cmd_bridge():
    if M != 1 and bridge is _BRIDGE_M1:
        print("note: this bridge has M = 1's harmonic counts (2, 3); the proof's record is j1_close_M3.py h2", flush=True)
    inner = Inner(RP, OPTS.get("box", "1e-9" if M == 3 else "0"), OPTS.get("tubefac", "5781" if M == 3 else "1"))
    frame = label_frame(inner)
    rows = load_rows(OPTS["path"])
    u = A(OPTS.get("u", "0.00855"))
    real_in_D = bool(inner.U0 * u <= 1)            # the real segment (0, u*] lies in D iff U0 u* <= cos 0 + sin 0 = 1
    print(f"the real segment (0, u*] lies in lemma S's domain D: U0 u* = {fl(inner.U0 * u):.5f} <= 1: {real_in_D}", flush=True)
    if not real_in_D:
        print("refused: u* outside D")
        return 1
    Zs = [v for v in OPTS.get("Zb5", "0.0020,0.0024,0.0026,0.0027").split(",")]
    anchors = []
    for Zb in Zs:
        sd = b5_superdata(inner, Zb, KAPPA, n_r=12, d_theta=0.03)
        if not sd["ok"]:
            print(f"B5(1)({M}) at Z = {Zb}: no super-solution ({sd['why']})")
            continue
        s0 = A(Zb) * la.cos(A(KAPPA))
        xs = {k: max(sd["x"][i] for i, c in enumerate(COMPS) if c[0] == k) for k in "PFCv"}
        anchors.append(dict(Z=float(Zb), s0=arb(s0.lower()), x=xs))
        print(f"B5(1)({M}) anchor Z = {Zb}: s0 = {fl(s0):.6f}, x " + ", ".join(f"{k} {fl(v):.4g}" for k, v in xs.items()), flush=True)
    lo = anchors[0]["s0"]
    print(f"label frame: mu in [{fl(frame['mu_lo']):.5f}, {fl(frame['mu_hi']):.5f}] (delta <= {fl(frame['delta']):.5f}), ||V|| <= {fl(frame['nV']):.4f}, "
          f"||V^-1|| <= {fl(frame['nVi']):.4f}, G against its closed form: {frame['Gf_diff']:.1e}", flush=True)
    res = []
    for pad in [float(v) for v in OPTS.get("pad", "5e-8,1e-12").split(",")]:
        edges = real_grid(lo, u, int(OPTS.get("ncell", "60")))
        cells = real_consts(inner, edges, A(pad), frame)
        sp = sups_from(cells, lo)
        print(f"pad {pad:g}: real-axis sups gF {fl(sp['gF']):.4f} gP {fl(sp['gP']):.4f} gC {fl(sp['gC']):.4f} kP {fl(sp['kP']):.4f} kC {fl(sp['kC']):.4f}; "
              f"R_Phi {fl(sp['R_phi']):.3f} R_C {fl(sp['R_C']):.3f} T_F {fl(sp['TF']):.3f}", flush=True)
        for lnn in [float(v) for v in OPTS.get("lnn", "82,89,100").split(",")]:
            ch = run_chain(frame, cells, anchors, rows, u, lnn, pad)
            print(f"  ln n = {lnn:g}, pad {pad:g}: " + (f"closes with {len(ch['targets'])} targets {ch['targets']} from the B5 anchor Z = {ch['anchor']}" if ch else "does not close"), flush=True)
            if ch:
                zr = 0.0085
                act = actual_z1(zr)
                t0, xs0 = ch.pop("_last")
                if act is not None and float(t0.mid()) < zr:
                    b = bridge(frame, sups_from(cells, t0), t0, xs0, u, [A(repr(zr))], la.exp(A(-lnn)))[0]
                    ok_act = all(fl(b[k]) >= act[k] for k in "PFC")
                    ch["actual_z1"] = dict(z=zr, bound={k: fl(b[k]) for k in "PFC"}, actual=act, above=ok_act)
                    print(f"     the last stage's bound at z = {zr} against the actual |Z1| (n0_inner.py): " + ", ".join(
                        f"{k} {fl(b[k]):.4g} / {act[k]:.4g}" for k in "PFC") + f"; above: {ok_act}", flush=True)
            res.append(dict(lnn=lnn, pad=pad, closes=bool(ch), **(ch or {})))
    if "json" in OPTS:
        json.dump(dict(M=M, u=fl(u), frame=dict(mu_lo=fl(frame["mu_lo"]), mu_hi=fl(frame["mu_hi"]), delta=fl(frame["delta"]), nV=fl(frame["nV"]), nVi=fl(frame["nVi"])),
                       anchors=[dict(Z=a["Z"], s0=fl(a["s0"]), x={k: fl(v) for k, v in a["x"].items()}) for a in anchors], rows=res), open(OPTS["json"], "w"), indent=1)
    return 0 if all(r["closes"] for r in res) else 1


# ======================================================================================================================
# controls
# ======================================================================================================================
RAW = os.path.join(OPTS.get("raw", os.path.join(HERE, "..", "..", "..", "choptuik-large-d-raw")), "I364-sprite")
REF_E1 = 9.384                  # j1_h2_M3.py check's E_vol at M = 1, u* = 0.0092, c = 0.03 (its first run, J1_M3.md 5)
REC_INTG1 = 0.342837400712827   # b5_labelflow_path_u0.00919681.json: int g over (0, u*] at M = 1


def double_refs():
    """the double-precision objects of j1_h2_M3.py (imported with a clean argv: its own --mutate names would change them)"""
    keep = sys.argv
    sys.argv = [keep[0], f"--M={M}"]
    import j1_h2_M3 as J2
    import n0_held as NH
    sys.argv = keep
    return J2, NH


def dbl(J2):
    """the double-precision series object, npm and omega of j1_h2_M3.py"""
    return J2.__dict__["inner"], J2.npm, J2.w


def actual_z1(u):
    name = {(1, 0.0092): "inner_M1_u0.0092.json"}.get((M, u), f"inner_M{M}_u{u:g}.json")
    for d in (RAW, os.path.join(RAW, "lcj", "inner"), os.path.join(os.path.dirname(RAW), "I364-j1-sprite")):
        p = os.path.join(d, name)
        if os.path.exists(p):
            row = json.load(open(p))["rows"][0]
            Z = [complex(*v) for v in row["Z1"]]
            return dict(P=max(abs(v) for v in Z[:NO]), F=max(abs(v) for v in Z[NO:2 * NO]) / u, C=max(abs(v) for v in Z[2 * NO:2 * NO + NE]))
    return None


def point_of(P, cell, u):
    """the double complex point at the fraction u of the gain cell's parameter range"""
    if cell["kind"] == "ray":
        r = cell["lo"] + (cell["hi"] - cell["lo"]) * A(u)
        return complex(fl(r * P.ca), fl(r * P.sa))
    th = cell["lo"] + (cell["hi"] - cell["lo"]) * A(u)
    rho = P.t * la.exp(-P.c * th)
    return complex(fl(rho * la.cos(th)), fl(rho * la.sin(th)))


def check_points(inner, J2, NH, t, c, npts=20, seed=1, cellw=0.02, verbose=True):
    """control (a): at npts random points of gamma'(t) the double-precision blocks (b5_numeric.coeff_sups at the point) and forcing lie below the
    cell bounds that the recursion reads, the point lies in its cell's box, and the cell bound is within a stated factor"""
    P = Path(t, Z0PATH, KAPPA, c)
    cells = path_cells(P, inner, cellw)
    rng = random.Random(seed)
    bad, worst_ratio, worst_low = [], 0.0, 1e9
    bn_sample = BN.sample_domain
    names = [("FP", "F", "P", ODD, ODD), ("FF", "F", "F", ODD, ODD), ("FC", "F", "C", ODD, EVEN), ("CP", "C", "P", EVEN, ODD),
             ("CC", "C", "C", EVEN, EVEN), ("Cv", "C", "v", EVEN, EVEN)]
    for n in range(npts):
        k = rng.randrange(len(cells))
        cl = cells[k]
        zc = point_of(P, cl, rng.uniform(0.02, 0.98))
        cc, _ = inner.consts(cl["z"], up(cl["rmax"]))
        g = gain_form(cc, inner)
        BN.sample_domain = lambda Z, kappa, nr=6, na=9, zc=zc: iter([zc])
        try:
            gam = BN.coeff_sups(*dbl(J2), 1.0, 0.3)
            fo = NH.sampled_forcing(dbl(J2)[0], dbl(J2)[2], 1.0, 0.3)
        finally:
            BN.sample_domain = bn_sample
        if not cl["z"].contains(acb(arb(zc.real), arb(zc.imag))):
            bad.append(f"point {n} of the path is outside its cell's box")
        for key, rt, ct, rows, cols in names:
            top = max((v for (ci, cj), v in gam.items() if ci[0] == rt and cj[0] == ct), default=0.0)
            for a_, ra in enumerate(rows):
                for b_, cb in enumerate(cols):
                    pt = gam.get(((rt, ra), (ct, cb)), 0.0)
                    bound = fl(g[key][a_][b_])
                    if pt > bound * (1 + 1e-9) + 1e-7 * top:
                        bad.append(f"point {n} {key}[{ra},{cb}]: double {pt:.6g} above the cell bound {bound:.6g}")
                    if pt > 1e-2 * top and pt > 0:
                        worst_ratio = max(worst_ratio, bound / pt)
                        worst_low = min(worst_low, bound / pt)
        for nm, k_ in (("R_Phi", "R_phi"), ("R_C", "R_C"), ("T_F", "T_F")):
            kk = {"R_phi": "RPhi", "R_C": "RC", "T_F": "TF"}[k_]
            if fo[k_] > fl(g[kk]) * (1 + 1e-9):
                bad.append(f"point {n} {nm}: double {fo[k_]:.6g} above the cell bound {fl(g[kk]):.6g}")
    if verbose:
        print(f"   (a) t = {t}, c = {c}: {npts} random points, cell bound / double value for entries above 1 % of their block's largest: "
              f"{worst_low:.4f} to {worst_ratio:.4f}; failures {len(bad)}")
    return bad, worst_low, worst_ratio


FACTOR = 1.25      # the stated factor of control (a): every cell bound is at most FACTOR times the double value of an entry above 1 % of its block's sup


def cmd_check():
    J2, NH = double_refs()
    inner = Inner(RP, OPTS.get("box", "1e-9" if M == 3 else "0"), OPTS.get("tubefac", "5781" if M == 3 else "1"))
    bad = []
    targets = [(0.0045, None), (0.006, None), (0.0072, None), (0.0081, None), (0.00855, None)] if M == 3 else [(0.0092, 0.03)]
    print(f"controls at M = {M}" + (f" with the mutation {MUT}" if MUT else ""), flush=True)
    for t, c in targets:
        c = c or pick_c(inner, t, Z0PATH, KAPPA)
        b, lo, hi = check_points(inner, J2, NH, t, c)
        bad += b
        if hi > FACTOR:
            bad.append(f"(a) cell bound {hi:.3f} times a double value at t = {t} (factor {FACTOR})")
    bad += jac_cross(inner, *targets[-1][:1], targets[-1][1] or pick_c(inner, targets[-1][0], Z0PATH, KAPPA))
    Z0 = sector_Z0()
    sd = b5_superdata(inner, repr(Z0), KAPPA, n_r=12, d_theta=0.03)
    if not sd["ok"]:
        bad.append(f"B5 super-solution: {sd['why']}")
    else:
        if M == 3:
            # the path bound lies above the actual |Z1| at u* = 0.0081 (inner_M3_u0.0081.json of the raw-data repository)
            c = pick_c(inner, 0.0081, Z0PATH, KAPPA)
            r = run_target(inner, sd, 0.0081, c, dhmax=0.02)
            act = actual_z1(0.0081)
            print(f"   (b3) path bound at 0.0081: x_end {({k: round(v, 3) for k, v in r['x_end'].items() if k != 'v'})} against the actual {({k: round(v, 3) for k, v in (act or {}).items()})}")
            if act is None or not all(r["x_end"][k] >= act[k] for k in act):
                bad.append("(b) x_end below the actual |Z1| at M = 3, u* = 0.0081")
            bad += bridge_vs_double(inner, J2)
            bad += planted_recursion(inner, J2, sd, 0.0072, pick_c(inner, 0.0072, Z0PATH, KAPPA))
            # (d) c = 0.03 to 0.00855 leaves D and is refused
            rr = run_target(inner, sd, 0.00855, 0.03, cellw=0.05, dhmax=0.5)
            print(f"   (d) c = 0.03 to 0.00855: {'refused: ' + rr['why'] if not rr['ok'] else 'NOT refused'}")
            if rr["ok"]:
                bad.append("(d) the path with c = 0.03 to 0.00855 was not refused")
        else:
            r = run_target(inner, sd, 0.0092, 0.03, dhmax=0.01)
            act = actual_z1(0.0092)
            print(f"   (b) M = 1 path bound at 0.0092: x_end {({k: round(v, 3) for k, v in r['x_end'].items() if k != 'v'})} against the actual {({k: round(v, 3) for k, v in (act or {}).items()})}; "
                  f"E_vol = {r['E_vol']:.3f} (the double code: {REF_E1})")
            if act is None or not all(r["x_end"][k] >= act[k] for k in act):
                bad.append("(b) x_end below the actual |Z1| at M = 1")
            if not (0.95 * REF_E1 <= r["E_vol"] <= REF_E1 + 1.5):
                bad.append(f"(b) E_vol {r['E_vol']:.3f} outside [{0.95 * REF_E1:.2f}, {REF_E1 + 1.5:.2f}] (the double code {REF_E1})")
            ig = int_g(inner, fl(arb("0.00919681")), pad=0.0)
            print(f"   (b) M = 1: int g over (0, u*] = {ig:.5f}  (record {REC_INTG1:.5f}; the double code 0.3415)")
            if not (0.99 * REC_INTG1 <= ig <= 1.03 * REC_INTG1):
                bad.append(f"(b) int g {ig:.5f} against the record {REC_INTG1:.5f}")
    print("=> " + ("all checks pass" if not bad else "FAILED: " + "; ".join(bad[:6]) + (f" (+{len(bad) - 6} more)" if len(bad) > 6 else "")))
    return 1 if bad else 0


def jac_cross(inner, t, c, npts=6, seed=3):
    """second implementation of the cells' Jacobian blocks: at the midpoints of random gain cells of gamma'(t), the complex balls of b5_formulas.jac_blocks
    (hand-derived, on b5_bounds' cell state) against those of j1_labelflow_M3_rev.eval_Z (forward-mode differentiation of the vector field of Lemma 2, its
    own state with the tube as a ball): the two enclose the same number at the same point, so every entry must overlap"""
    P = Path(t, Z0PATH, KAPPA, c)
    cells = path_cells(P, inner, 0.02)
    rng = random.Random(seed)
    bad, worst = [], 0.0
    for _ in range(npts):
        cl = cells[rng.randrange(len(cells))]
        zc = cl["z"]
        zp = acb(zc.real.mid(), zc.imag.mid())
        rm = up(zp)
        q = inner.cell(zp, rm)
        Phi = inner.o.sc(zp, q["Pt"])
        Zr = R.eval_Z(inner.S, zp, 1 / zp, rm)
        unit = lambda comps, j: {k: (acb(1) if k == j else acb(0)) for k in comps}
        for j in range(NO):
            colP = BF.jac_blocks(inner.o, zp, q["P"], Phi, q["Pt"], q["Ct"], q["C"], dP=unit(ODD, ODD[j]))["P"]
            colF = BF.jac_blocks(inner.o, zp, q["P"], Phi, q["Pt"], q["Ct"], q["C"], dPhi=unit(ODD, ODD[j]))["F"]
            for i, m in enumerate(ODD):
                for (a, b) in ((Zr[NO + i][j], zp * colP[m]), (Zr[NO + i][NO + j], zp * colF[m])):
                    if not a.overlaps(b):
                        bad.append(f"jac cross: rev {a.mid().str(8)} and b5_formulas {b.mid().str(8)} do not overlap")
                    worst = max(worst, fl(abs(a.mid() - b.mid())) / (1 + fl(abs(b.mid()))))
        for j in range(NE):
            colC = BF.jac_blocks(inner.o, zp, q["P"], Phi, q["Pt"], q["Ct"], q["C"], dC=unit(EVEN, EVEN[j]))["C"]
            for i, m in enumerate(ODD):
                a, b = Zr[NO + i][2 * NO + j], zp * colC[m]
                if not a.overlaps(b):
                    bad.append(f"jac cross (C column): rev {a.mid().str(8)} and b5_formulas {b.mid().str(8)} do not overlap")
                worst = max(worst, fl(abs(a.mid() - b.mid())) / (1 + fl(abs(b.mid()))))
    print(f"   second implementation of the Jacobian blocks (rev.eval_Z against b5_formulas.jac_blocks) at {npts} cell midpoints of gamma'({t}): "
          f"all balls overlap: {not bad}; largest difference of midpoints {worst:.2e}")
    return bad


def planted_recursion(inner, J2, sd, t, c, dh=0.0025):
    """planted truth for the recursion: the same constant gains (the sampled sector sups at Z = t, j1_h2_M3.sector_data) in every gain cell, run through
    this upper sum and through j1_h2_M3.volterra (trapezoid rule, numpy, 3000 points): x at the target must agree within a few percent, the
    ball value above the double one up to the trapezoid error"""
    import numpy as np
    gam, _, fo = J2.sector_data(t, 0.3)
    gb = J2.blocks_of(gam)
    cst = {k: [[A(float(v)) for v in row] for row in gb[k]] for k in ("FP", "FF", "FC", "CP", "CC", "Cv")}
    cst.update(lP=A(0), lF=A(0), lC=A(0), lv=A(0), RPhi=A(fo["R_phi"]), RC=A(fo["R_C"]), TF=A(fo["T_F"]), vt_lip=A(0))
    P = Path(t, Z0PATH, KAPPA, c)
    cells = path_cells(P, inner, 0.05)
    xs = [sd["x"][i] for i in range(len(COMPS))]
    vf = volterra(inner, P, cells, [cst] * len(cells), xs, forcing=True, dhmax=dh)
    z, s_, sphi = J2.make_path(t, float(Z0PATH), 0.3, c)
    Xd = J2.volterra(z, s_, sphi, gb, np.array([fl(v) for v in xs]), fo, forcing=True)[-1]
    out, bad = {}, []
    for key, idx in (("P", IP), ("F", IF), ("C", IC)):
        rb, rd = max(fl(vf["X"][key][k]) for k in range(len(idx))), max(Xd[i] for i in idx)
        out[key] = rb / rd
        if not 0.995 <= rb / rd <= 1.03:      # the upper sum converges to the trapezoid value as dh -> 0: 1.127, 1.061, 1.029, 1.014 at dh = 0.02, 0.01, 0.005, 0.0025
            bad.append(f"planted recursion: ball / double of x_{key} = {rb / rd:.4f} outside [0.995, 1.03]")
    print(f"   planted truth, same constant gains (t = {t}): x at the target ball / trapezoid of j1_h2_M3.volterra: "
          + ", ".join(f"{k} {v:.4f}" for k, v in out.items()))
    return bad


def bridge_vs_double(inner, J2):
    """the ball bridge from B5's anchor Z = 0.0027 against j1_h2_M3.bridge_from (doubles, sampled sups, forcing of the sector at u*): the ball
    amplitudes must not lie below half of the double ones, and are printed with their ratio"""
    frame = label_frame(inner)
    sd = b5_superdata(inner, "0.0027", KAPPA, n_r=12, d_theta=0.03)
    u = A("0.00855")
    s0 = (A("0.0027") * la.cos(A(KAPPA))).lower()
    xs = {k: max(sd["x"][i] for i, c in enumerate(COMPS) if c[0] == k) for k in "PFCv"}
    cells = real_consts(inner, real_grid(s0, u, 30), A("1e-12"), frame)
    zg = [A(v) for v in ("0.003", "0.0035", "0.004")]
    eps = A(1)
    br = bridge(frame, sups_from(cells, s0), s0, xs, u, zg, eps)
    Sd = J2.label_setup()
    fo = J2.sector_data(0.00855, 0.3)[2]
    dd = J2.bridge_from(fl(s0), {k: fl(v) for k, v in xs.items()}, fo, 0.00855, Sd, [fl(z) for z in zg])
    bad = []
    for b, d in zip(br, dd):
        rF, rP = fl(b["F"]) / d["F"], fl(b["P"]) / d["P"]
        print(f"   bridge from Z = 0.0027 to z = {fl(b['z']):.4f}: x_Phi ball {fl(b['F']):.4g}, double {d['F']:.4g} (ratio {rF:.3f}); x_P ball {fl(b['P']):.4g}, double {d['P']:.4g} (ratio {rP:.3f})")
        if rF < 0.5 or rP < 0.5:
            bad.append(f"bridge below half of the double one at z = {fl(b['z']):.4f}")
    return bad


def int_g(inner, u, pad=0.0, ncell=60):
    """int_0^u g of B_chain 2.3 as b5_label.run forms it, enclosed over ncell uniform real cells, the first one [0, u/ncell]"""
    frame = label_frame(inner)
    dl = frame["delta"]
    ua = A(repr(u))
    edges = [A(0)] + [ua * j / ncell for j in range(1, ncell + 1)]
    I = A(0)
    for i in range(ncell):
        t1, t2 = edges[i], edges[i + 1]
        cf = real_cell_consts(inner, t1, t2, A(pad), frame)
        if i == 0:
            lin, cubic = la.pow_arb(t2, 1 - dl) / (1 - dl), la.pow_arb(t2, 3 - dl) / (3 - dl)
        else:
            lin, cubic = (t2 - t1) * la.pow_arb(t1, -dl), (la.pow_arb(t2, 3 - dl) - la.pow_arb(t1, 3 - dl)) / (3 - dl)
        I = I + (cf["gF"] + cf["gP"]) * lin + 2 * cf["gC"] * cf["kP"] * la.exp(cf["kC"] * t2) * cubic
    return fl(I)


def cmd_csv():
    """one row per target: the ball path bound against the sampled one of j1_h2_M3.py (its path --json, the same targets, c by its own rule)"""
    import csv
    rows = load_rows(OPTS["path"])
    smp = {round(r["t"], 8): r for f in OPTS["sampled"].split(",") for r in json.load(open(f))["rows"]}
    cols = ["M", "t", "c", "domain_ratio_max", "gain_cells", "quad_cells", "E_vol_ball", "E_vol_sampled", "sum_xPhi_ball", "sum_xPhi_sampled",
            "ratio_sum_xPhi", "xP_ball", "xPhi_ball", "xC_ball", "xv_ball", "x_max_ball", "gamma_FP", "gamma_FF", "gamma_FC", "R_Phi", "R_C", "T_F"]
    with open(OPTS["csv"], "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in rows:
            s_ = smp.get(round(r["t"], 8))
            w.writerow([M, r["t"], r["c"], f"{r['domain_ratio']:.6f}", r["ncells"], r["nquad"], f"{r['E_vol']:.4f}",
                        f"{s_['E_vol']:.4f}" if s_ else "", f"{r['sum_xPhi']:.5g}", f"{s_['x_Phi_sum']:.5g}" if s_ else "",
                        f"{r['sum_xPhi'] / s_['x_Phi_sum']:.3f}" if s_ else "", f"{r['x_end']['P']:.5g}", f"{r['x_end']['F']:.5g}",
                        f"{r['x_end']['C']:.5g}", f"{r['x_end']['v']:.5g}", f"{r['x_max']:.5g}", f"{r['gam']['FP']:.4f}", f"{r['gam']['FF']:.4f}",
                        f"{r['gam']['FC']:.4f}", f"{r['sups']['R_phi']:.3f}", f"{r['sups']['R_C']:.3f}", f"{r['sups']['TF']:.3f}"])
    print(f"wrote {OPTS['csv']}: {len(rows)} rows")
    return 0


if __name__ == "__main__":
    sys.exit({"path": cmd_path, "bridge": cmd_bridge, "check": cmd_check, "csv": cmd_csv}[CMD]())
