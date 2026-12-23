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
          QUADRATURE CELLS whose size is set by the kernel (change of Re 1/z <= 0.04) and by the gains (ds gamma / |z| <= 0.01); the
          recursion is the monotone upper sum: on a quadrature cell the kernel is bounded by exp((max h_j - min h_i)/2), h = Re 1/z,
          the integrand by the gain cell's sups, and the unknown by its sup on its own cell (the self term is solved).
          Start data: B5(1)(3)'s super-solution x0 = (I - L)^-1 (F + delta) with the sups enclosed over the sector |z| <= Z0 =
          z0 / cos kappa (b5_bounds cells, finer than b5sups), delta = (H8) as an input.
  bridge  Part 4. The label bridge of j1_h2.py on the real axis with V, Lambda of the generator (rev.generator, rev.eigen_frame), the
          sups of gF, gP, gC, kP, kC over real cells with the state widened by pad, and the real-axis sups of R_Phi, R_C, T_F.

    python3 j1_h2_path_M3.py path    [--M=3] [--targets=0.0045,0.006,...] [--c=auto|0.03] [--json=f] [--csv=f] [--mutate=NAME]
    python3 j1_h2_path_M3.py bridge  --path=f.json [--lnn=82,89,100] [--pad=5e-8,1e-12] [--json=f]
    python3 j1_h2_path_M3.py check   [--M=3|1]    controls (a) to (d)
    python3 j1_h2_path_M3.py csv     --path=f.json [--bridge=f.json] --csv=solver/proof/data/j1_h2_path_M3.csv
    --mutate=loopsign (the Phi <- P and Phi <- C gains dropped), fastsign (the fast kernel's sign), cell (cell radii halved): `check` exits 1
Needs python-flint 0.9.0 and the sibling scripts. No 80-bit longdouble. Exit 0 when the run closes or the checks pass, 1 otherwise.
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
from flint import acb, acb_mat, arb, ctx  # noqa: E402
import la  # noqa: E402
import b5_numeric as BN  # noqa: E402  (sets b5_system's M)
import b5_formulas as BF  # noqa: E402
import b5_bounds as BB  # noqa: E402
import j1_labelflow_M3_rev as R  # noqa: E402
sys.argv = _ARGV

ODD, EVEN = BB.ODD, BB.EVEN
NO, NE = len(ODD), len(EVEN)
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
XBALL = arb(OPTS.get("xball", "1e14"))                   # the bootstrap ball 2x <= XBALL (an input; the run checks max x against it)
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
        return [a + (b - a) * i / n for i in range(n + 1)]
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
    good = all(bool(x > 0) for x in xa)
    if good:
        for i in range(n):
            lhs = b[i] + sum((L[i][j] * xa[j] for j in range(n)), A(0))
            if not lhs < xa[i]:
                good = False
    lam = A(0)
    return dict(ok=good, x=xa, b=b, L=L, sups=sups, why=None if good else "b + L x < x fails")
