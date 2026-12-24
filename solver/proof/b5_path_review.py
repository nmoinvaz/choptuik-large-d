#!/usr/bin/env python3
"""Independent second implementation of B_chain.md 17.6 (#366): Lemma L' (eps_flow) and Theorem F' (the flow sum) at u* = 0.00919681.
Review notes: proof/B1_path_review.md. Written blind to 17.6, b5_flow.py and b5_labelflow.py (read afterwards, in that note).

Shares with b5_flow.py and b5_labelflow.py: python-flint, the equations of B5_inner.md 1.2 and Lemma 2 (typed again here), the centre of
the zero's box (fixed_point.A_STAR, WF_STAR), lemma S's stored numbers (the eta ball, rerun with b5_bounds.inner_rep at rp = 0.141,
box 2e-6, 1e-6 by `series`; its domain D, A_certify.md 11.3), B5(1)'s forcing constants (R_Phi, R_C, T_F, ell, vt_lip of
b5_bounds_k0.3_Z0.0092_rp0.141.json, the start data of b5_bounds_k0.3_Z0.0020936_L79_Kf_rp0.141.json, the (H8) deltas of
b8m_h8_K4_L73.89_d0_1e7_zb0.0092.json) and lemma L's coefficient sups (b5_label.py, as stored in b5_labelflow_u0.00919681.json:
gamma_F, gamma_P, gamma_C, kappa_P, kappa_C, delta, ||V||, ||V^-1||). It imports none of b5_flow, b5_labelflow, b5_label, b5_jump, b7_ift;
b5_bounds only inside `series` (to write the eta ball). The Jacobian is by forward-mode jets in ball arithmetic (nested for the Hessian).
Different method: (1) the panels of the nominal transfer matrix come from the Taylor polynomial of K (ball coefficients, so the
p-box K_f is in the radii), exact recursion, exact majorant tail e^nu - partial sum; (2) the tube, the p-box and the series remainder
are never in the panel: they are E(s), |E_ij| <= Eb_ij at the real points of the panel, and enter through the comparison theorem for
the Metzler matrix |K| + Eb (one-sided: d|V_i|/ds <= Re K_ii |V_i| + sum_j (|K_ij| + Eb_ij) |V_j| + gamma_i; no derivative of E, only
its modulus) and through X_true - X_nom = int X_nom(end <- t) E X_true dt entrywise (the profile |X_true| from the same comparison);
(3) the cumulative products of the nominal matrices keep their cancellation between panels. No Lemma Pi, no Cauchy in the state.

    python3 b5_path_review.py domain [--below=0.05]   1. the path (ray, spiral, real segment, closed end) lies in D       exit 0 (1)
    python3 b5_path_review.py tube --out=FILE [--ball=tight --L0=62.5 --rp=0.139]   lemma S's eta file of this run (1 s); flow and label read it with --eta=FILE
    python3 b5_path_review.py selfcheck               jets against differences, series residual, G and its eigenvalues
    python3 b5_path_review.py series [--mutate=myseries]   my formal series against lemma S's polynomials (215 coefficient balls)
    python3 b5_path_review.py planted [--mutate=sign] the engine and the flow majorant on systems with a known answer
    python3 b5_path_review.py label --h=4 --numax=13 [--json=b5_path_review_label_u0.00919681.json --chain=b5_path_review_labelchain_u0.00919681.json --mutate=dropP|sign --tube=1e12]
        Lemma L': eps_flow (3 min)
    python3 b5_path_review.py flow [--json=b5_path_review_flow_u0.00919681.json --chain=b5_path_review_flowchain_Kf_u0.00919681.json --mutate=dropP|sign --tube=1e12
     --eta=<lemma S eta json, lemma_s_make(path, box)>]  (5 min)
    python3 b5_path_review.py flow --box=1.01e-6,1e-6 --start=b5_bounds_k0.3_Z0.0020936_L79_box_rp0.141.json
        --json=b5_path_review_flow_box_u0.00919681.json --chain=b5_path_review_flowchain_box_u0.00919681.json
    python3 b5_path_review.py reviewT [--cache=npz]   writes b5_path_review_rvT.json from b5_flow_review.run_flow (the review's numerical T)
The chain (B_chain.md 17.5 with my files): b5_jump.py --cont --b5=b5_bounds_k0.3_Z0.0092_rp0.141.json --label=b5_path_review_labelchain_u0.00919681.json
--ustar=0.00919681 --h8log=b8m_h8_K4_L73.89_d0_1e7_zb0.0092.json --flow=b5_path_review_flowchain_Kf_u0.00919681.json --json=b5_path_review_jump_Kf_u0.00919681.json
(and the same with --flow=b5_path_review_flowchain_box_u0.00919681.json for b5_path_review_jump_box_u0.00919681.json), then b7_ift.py --rp=0.141 --adj=b7_adjoint_u0.00919681.json
--label=b5_path_review_labelchain_u0.00919681.json --jump=b5_path_review_jump_Kf_u0.00919681.json --ce_deriv=b5_path_review_jump_box_u0.00919681.json --step=5
--json=b5_path_review_ift_u0.00919681.json.
The label --chain file is the stored label record of b5_labelflow.py (the Groenwall fields b7_ift.py reads) with epsL, flow_pt, flow_psC and ok
replaced by mine. Exit 0 when every check passes, 1 when one fails (a control is a mutated run: exit 1 means caught). Needs no 80-bit np.longdouble. Nice 10.

Options for another u* (B1_ustar.md; every default is the stored u* = 0.00919681, r_p = 0.141, kappa = 0.3, r1 = 0.008695, c = 0.03): --ustar, --rp (lemma S's
r_p; its eta ball goes to b5_path_review_lemmaS_rp<rp>.json), --kappa, --r1 (the spiral starts there), --c (alone: r1 = u* e^{-c alpha}), --b5 (B5(1)'s constants,
b1_ustar_table.py consts), --start, --h8, --labrec (a b5_labelflow.py record: lemma L's sups), --xball, and for the comparisons with the review's numerical runs
--rvlabel, --rvflow, --rvT (b5_flow_review.py label / flow, reviewT); without them at another u* the run is a value, not a checked one. A path outside D is refused
(exit 1) by label and flow. `bash b1_ustar_chain.sh` runs the whole chain with these options.
"""
import json
import math
import os
import sys
import time

from flint import acb, acb_mat, acb_series, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
CMD = next((a for a in sys.argv[1:] if not a.startswith("--")), "")
PREC = int(OPTS.get("prec", "320"))                                        # transport
SERPREC = 640                                                             # formal series (each pass loses ~6 bits per order)

ODD = (1, -1)
EVEN = (0, 2, -2)
A_STAR, WF_STAR, W0 = "2.5421480475", "0.7769940136", "1.64389375"     # fixed_point.A_STAR, WF_STAR; krawczyk.normalization
RP = OPTS.get("rp", "0.141")                                              # lemma S's radius parameter: R+ = rp^2 (--rp)
U_STAR = OPTS.get("ustar", "0.00919681")                                  # --ustar
BALL = OPTS.get("ball", "default")                                        # lemma S's ball (b5_bounds.py --ball): the tube file must be made with it
if BALL not in ("default", "tight"):
    raise SystemExit(f"--ball={BALL}: expected default or tight")
KAPPA = OPTS.get("kappa", "0.3")                                          # alpha = pi/2 + kappa (--kappa)
Z0 = "0.002"                                                              # start of the path (B5(1)'s fixed outer edge)
Z1 = "0.0005"                                                             # lemma L' starts the transport here
R1 = OPTS.get("r1", "0.008695")                                           # the ray ends here (--r1; the record's r1)
CSP = OPTS.get("c", "0.03")                                               # spiral |z| = u* e^{-c theta} (--c)
if "c" in OPTS and "r1" not in OPTS:                                      # --c alone: the ray ends where the spiral starts, r1 = u* e^{-c alpha}
    R1 = f"{float(U_STAR) * math.exp(-float(CSP) * (math.pi / 2 + float(KAPPA))):.10g}"
DEFAULT_PATH = (RP, U_STAR, KAPPA, R1) == ("0.141", "0.00919681", "0.3", "0.008695")   # the stored records' u*, r_p, kappa, r1


def omega(wf):
    return 2 * arb.pi() / arb(W0) * wf


# ----------------------------------------------------------------------------------------------------------------------
# 1. Forward-mode jets: value + 7 tangents; nested for the second derivative
# ----------------------------------------------------------------------------------------------------------------------
class J:
    __slots__ = ("v", "d")

    def __init__(s, v, d):
        s.v, s.d = v, d

    def __add__(s, o):
        if isinstance(o, J):
            return J(s.v + o.v, [a + b for a, b in zip(s.d, o.d)])
        return J(s.v + o, s.d)

    __radd__ = __add__

    def __sub__(s, o):
        if isinstance(o, J):
            return J(s.v - o.v, [a - b for a, b in zip(s.d, o.d)])
        return J(s.v - o, s.d)

    def __rsub__(s, o):
        return J(o - s.v, [-a for a in s.d])

    def __neg__(s):
        return J(-s.v, [-a for a in s.d])

    def __mul__(s, o):
        if isinstance(o, J):
            return J(s.v * o.v, [s.v * b + a * o.v for a, b in zip(s.d, o.d)])
        return J(s.v * o, [a * o for a in s.d])

    __rmul__ = __mul__

    def inv(s):
        iv = 1 / s.v
        return J(iv, [-(a * iv) * iv for a in s.d])

    def __truediv__(s, o):
        if isinstance(o, J):
            return s * o.inv()
        return J(s.v / o, [a / o for a in s.d])

    def __rtruediv__(s, o):
        return s.inv() * o


def seed(vals, zero):
    """first-order jets of the 7 state values (tangents are unit vectors)"""
    one = zero + 1
    return [J(v, [one if i == j else zero for j in range(len(vals))]) for i, v in enumerate(vals)]
    # note: for i == j one is 1 in the ring of v


def seed2(vals, zero):
    """second-order jets: a jet whose values are jets"""
    n = len(vals)
    out = []
    for i, v in enumerate(vals):
        inner = J(v, [zero + (1 if i == j else 0) for j in range(n)])
        d = [J(zero + (1 if i == j else 0), [zero] * n) for j in range(n)]
        out.append(J(inner, d))
    return out


# ----------------------------------------------------------------------------------------------------------------------
# 2. The inner field of B5_inner.md Lemma 2 at eps = 0, in the state (P, Phi, C); harmonic algebra of the M = 1 model
# ----------------------------------------------------------------------------------------------------------------------
def op_c(C, X):
    """[C X]: C on {0, +-2} acting on the odd pair X = {1: x1, -1: x-1}"""
    return {1: C[0] * X[1] + C[2] * X[-1], -1: C[-2] * X[1] + C[0] * X[-1]}


def op_ee(A, B):
    """[A B]: even x even -> even set {0, +-2}"""
    return {0: A[0] * B[0] + A[2] * B[-2] + A[-2] * B[2], 2: A[0] * B[2] + A[2] * B[0], -2: A[0] * B[-2] + A[-2] * B[0]}


def e0hat(P):
    """E0 = [P P]/2 on the even set"""
    return {0: P[1] * P[-1], 2: P[1] * P[1] / 2, -2: P[-1] * P[-1] / 2}


def c_inverse(C, X):
    """the odd pair Q with [C Q] = X"""
    det = C[0] * C[0] - C[2] * C[-2]
    return {1: (C[0] * X[1] - C[2] * X[-1]) / det, -1: (C[0] * X[-1] - C[-2] * X[1]) / det}


class Model:
    """the harmonic constants s_m = i m w; D = 1 + s, D2 = 2 + s"""

    def __init__(self, w):
        self.w = w
        self.s = {m: acb(0, 1) * m * w for m in ODD}

    def two_z2_g0(self, z, P, Phi, C):
        """2 z^2 G0 of Lemma 2: (C^2 - I) Phi + z C (B0 P - D2 Q0) + 2 z^2 [C0' Q0] - z D Phi"""
        E0 = e0hat(P)
        CE = op_ee(C, E0)
        PhiDP = {m: Phi[m] + (1 + self.s[m]) * P[m] for m in ODD}
        Q0 = c_inverse(C, PhiDP)
        B0P = op_c(CE, P)
        inner = op_c(C, {m: B0P[m] - (2 + self.s[m]) * Q0[m] for m in ODD})
        Ct = {0: C[0] - 1, 2: C[2], -2: C[-2]}                  # C - 1: (C^2 - I) Phi = 2 [Ct Phi] + [Ct [Ct Phi]], no cancelling terms
        CtPhi = op_c(Ct, Phi)
        C2m = {m: 2 * CtPhi[m] + v for m, v in op_c(Ct, CtPhi).items()}
        C0p = {k: CE[k] / 2 for k in EVEN}
        CpQ = op_c(C0p, Q0)
        return {m: C2m[m] + z * inner[m] + 2 * z * z * CpQ[m] - z * (1 + self.s[m]) * Phi[m] for m in ODD}

    def field(self, z, Y):
        """(P', Phi', C') for Y = [P+1, P-1, Phi+1, Phi-1, C0, C2, C-2], with the 1/z singularities written out"""
        P = {1: Y[0], -1: Y[1]}
        Phi = {1: Y[2], -1: Y[3]}
        C = {0: Y[4], 2: Y[5], -2: Y[6]}
        g = self.two_z2_g0(z, P, Phi, C)
        CE = op_ee(C, e0hat(P))
        zi = 1 / z
        return [Phi[1] * zi / 2, Phi[-1] * zi / 2,
                (Phi[1] + g[1]) * zi * zi / 2, (Phi[-1] + g[-1]) * zi * zi / 2,
                CE[0] / 2, CE[2] / 2, CE[-2] / 2]

    def jac(self, z, Y, zero):
        """(F, A) with A[i][j] = dF_i/dY_j: forward-mode jets of the field"""
        out = self.field(z, seed(Y, zero))
        return [o.v for o in out], [o.d for o in out]

    def hess(self, z, Y, zero):
        """H[i][j][k] = d2 F_i / dY_j dY_k"""
        out = self.field(z, seed2(Y, zero))
        return [[[out[i].d[j].d[k] for k in range(7)] for j in range(7)] for i in range(7)]


# ----------------------------------------------------------------------------------------------------------------------
# 3. The formal series Y_N of the inner solution (eps = 0): Phi = 2 z^2 Phi' - 2 z^2 G0, P' = Phi/(2z), C' = [C E0]/2
# ----------------------------------------------------------------------------------------------------------------------
def formal_series(A, wf, N):
    """P, Phi, C as acb_series of N terms for the parameters (A, wf) (acb or acb balls). P(0) = -+ i A, C(0) = 1, Phi(0) = 0."""
    ctx.cap = N
    ctx.prec = SERPREC
    mod = Model(omega(wf))
    z = acb_series([0, 1])
    Pm = {1: acb_series([-acb(0, 1) * A]), -1: acb_series([acb(0, 1) * A])}
    P = dict(Pm)
    Phi = {m: acb_series([0]) for m in ODD}
    C = {0: acb_series([1]), 2: acb_series([0]), -2: acb_series([0])}
    for it in range(N + 2):
        g = mod.two_z2_g0(z, P, Phi, C)
        Phi = {m: _cut(2 * z * z * Phi[m].derivative() - g[m], N) for m in ODD}
        P = {m: _cut(acb_series([Pm[m][0]]) + _int_over_z(Phi[m], N) / 2, N) for m in ODD}
        CE = op_ee(C, e0hat(P))
        C = {k: _cut(acb_series([1 if k == 0 else 0]) + (CE[k] / 2).integral(), N) for k in EVEN}
    out = dict(P=P, Phi=Phi, C=C, w=omega(wf), N=N)
    ctx.prec = PREC
    return out


def _cut(s, N):
    return acb_series([s[k] for k in range(N)])


def _int_over_z(s, N):
    """integral of s/z for s(0) = 0: sum s_k z^k / k"""
    return acb_series([acb(0)] + [s[k] / k for k in range(1, N)])


def series_residual(Ys, order):
    """the ODEs in their singularity-free form, 2 z P' = Phi, 2 z^2 Phi' = Phi + 2 z^2 G0, C' = [C E0]/2: the first `order`
    coefficients of every residual must contain 0; returns the largest |coefficient| among them"""
    ctx.cap = Ys["N"]
    mod = Model(Ys["w"])
    z = acb_series([0, 1])
    P, Phi, C = Ys["P"], Ys["Phi"], Ys["C"]
    g = mod.two_z2_g0(z, P, Phi, C)
    CE = op_ee(C, e0hat(P))
    res = []
    for m in ODD:
        res.append(2 * z * P[m].derivative() - Phi[m])
        res.append(2 * z * z * Phi[m].derivative() - Phi[m] - g[m])
    for k in EVEN:
        res.append(C[k].derivative() - CE[k] / 2)
    worst = 0.0
    for r in res:
        for k in range(order):
            worst = max(worst, float(abs(r[k]).upper()))
    return worst


def poly_at(cs, z):
    """sum cs[k] z^k (Horner), z an acb or an acb_series"""
    acc = cs[-1]
    for c in reversed(cs[:-1]):
        acc = acc * z + c
    return acc


def state_at(Ys, z):
    """Y_N(z) as a list of 7 (z an acb, acb ball or acb_series): P+1, P-1, Phi+1, Phi-1, C0, C2, C-2"""
    N = Ys["N"]
    comps = [Ys["P"][1], Ys["P"][-1], Ys["Phi"][1], Ys["Phi"][-1], Ys["C"][0], Ys["C"][2], Ys["C"][-2]]
    return [poly_at([c[k] for k in range(N)], z) for c in comps]


# ----------------------------------------------------------------------------------------------------------------------
# 4. Lemma S: the stored eta ball (A_certify.md 11.3), and the polynomials it was built around
# ----------------------------------------------------------------------------------------------------------------------
LS_JSON = os.path.join(HERE, "b5_path_review_lemmaS.json" if RP == "0.141" else f"b5_path_review_lemmaS_rp{RP}.json")


def lemma_s_make(path=LS_JSON, box=("2e-6", "1e-6")):
    """rerun lemma S's numbers with b5_bounds.inner_rep (--rp, k = 12, box 2e-6, 1e-6; ~1 s) and write the eta ball; the file carries
    the ball, r_p, the box and (with --L0) the L0 it was made for, which `lemma_s_refuse` compares with the reader's"""
    import b5_bounds as BB
    ctx.prec = 320
    rep = BB.inner_rep(RP, 12, box[0], box[1])
    if rep["ball"] != BALL:
        raise SystemExit(f"lemma S ran with the ball {rep['ball']}, not {BALL}: b5_bounds read another argv")
    out = {"rp": RP, "box": list(box), "ball": BALL, "N": rep["N"], "lip": float(rep["lip"].upper()), "ok": bool(rep["ok"]), "eta": {}}
    if "L0" in OPTS:
        out["L0"] = OPTS["L0"]
    for (kind, m), (coef, ex) in rep["eta"].items():
        man, e = coef.upper().man_exp()
        out["eta"][f"{kind}{m:+d}"] = [str(man), int(e), int(ex)]
    json.dump(out, open(path, "w"), indent=1)
    ctx.prec = PREC
    return rep, out


def lemma_s_differs(d):
    """the entries of the tube file `d` that lemma S, run now with this run's ball and r_p over the file's box, does not give bit for bit
    (1 s): a file edited, scaled or made by another code is refused"""
    import b5_bounds as BB
    keep = ctx.prec
    ctx.prec = 320
    rep = BB.inner_rep(RP, 12, d["box"][0], d["box"][1])
    ctx.prec = keep
    bad = [] if rep["ball"] == BALL else [f"lemma S ran with the ball {rep['ball']}"]
    for (kind, m), (coef, ex) in rep["eta"].items():
        man, e = coef.upper().man_exp()
        if d["eta"].get(f"{kind}{m:+d}") != [str(man), int(e), int(ex)]:
            bad.append(f"eta {kind}{m:+d}")
    return bad


def lemma_s_refuse(d, path, flow_box):
    """the reasons (a list; empty = accepted) why the lemma S file `d` is not the reader's own: its ball, r_p and L0 must equal the reader's,
    its box must contain the reader's parameter box, and lemma S must have passed. A file without a ball is of the default ball (the stored
    files of chains A to E4); without an L0 it is accepted only for the default ball"""
    bad = []
    if d.get("ball", "default") != BALL:
        bad.append(f"ball {d.get('ball', 'default')} != {BALL}")
    if d.get("rp") != RP:
        bad.append(f"r_p {d.get('rp')} != {RP}")
    own = OPTS.get("L0")
    if "L0" in d and own is not None:
        if float(d["L0"]) != float(own):
            bad.append(f"L0 {d['L0']} != {own}")
    elif BALL != "default" and ("L0" not in d or own is None):
        bad.append(f"L0 missing (file {d.get('L0')}, reader {own})")
    bre, _, bim = flow_box.partition(",")
    fre, fim = float(d["box"][0]), float(d["box"][1])
    if not (float(bre) <= fre and float(bim or bre) <= fim):
        bad.append(f"the reader's box {flow_box} is not inside the file's {d['box']}")
    if not d.get("ok"):
        bad.append("lemma S did not pass")
    return bad


def lemma_s_load(path=LS_JSON):
    d = json.load(open(path))
    eta = {}
    for key, (man, e, ex) in d["eta"].items():
        eta[key] = (arb(int(man)) * arb(2) ** int(e), int(ex))
    return d, eta


# ----------------------------------------------------------------------------------------------------------------------
# 5. The path in the U = 1/z plane, and the matrix K(s) = dU/ds * (frame-transformed -z^2 dF/dY)
# ----------------------------------------------------------------------------------------------------------------------
def up_abs(x):
    """upper bound of |x| as an arb"""
    return arb(abs(x).upper())


class Piece:
    """a stretch of the path, U(s) analytic in the real parameter s in [0, S]. 'ray': U = e^{-i a}(t0 - s) (z = e^{i a}/(t0 - s),
    |z| grows with s; a = 0 is the real axis). 'spiral': U = exp((c - i)(alpha - s))/ustar, i.e. z = ustar e^{-c theta} e^{i theta},
    theta = alpha - s."""

    def __init__(self, kind, S, **kw):
        self.kind, self.S, self.kw = kind, arb(S), kw
        if kind == "ray":
            self.ph = (acb(0, -1) * arb(kw["a"])).exp()
            self.t0 = arb(kw["t0"])
        else:
            self.ci = acb(arb(kw["c"]), -1)
            self.alpha, self.ustar = arb(kw["alpha"]), arb(kw["ustar"])

    def U_Up(self, sb, tau):
        """U(sb - tau) and dU/ds(sb - tau) for tau in any ring (acb, acb ball, acb_series)"""
        if self.kind == "ray":
            return self.ph * (self.t0 - sb + tau), -self.ph + 0 * tau
        Ub = (self.ci * (self.alpha - sb)).exp() / self.ustar
        U = Ub * (self.ci * tau).exp()
        return U, -self.ci * U

    def z_at(self, s):
        U, _ = self.U_Up(arb(s), acb(0))
        return 1 / U


class Frame:
    """the coordinates of the matrix K: 'phi' (e^{1/(2z)} psi, the secant system of Lemma L') with the rotation of the Phi block
    by U^Lambda V^-1 and slow rows scaled by U^a; 'W' (the flow of W = Y_out - Y_in) with Phi rows divided by z"""

    def __init__(self, kind, G=None, kp=14, kc=30):
        self.kind = kind
        self.kp, self.kc = acb(kp), acb(kc)          # constant row scalings of the W frame (balance the entries of K)
        if kind == "lab":
            lam, V = eig2(G)
            self.lam, self.V = lam, V
            self.Vinv = inv2(V)
            lr = lam[0].real
            self.aP, self.aC = lr + 1, lr + 3
            self.shift = True
        else:
            self.shift = False

    def build(self, U, zero):
        """S, S^-1 as 7x7 lists (None = 0) and the diagonal D = (dS/dU) S^-1 as a list of 7 (ring elements)"""
        S = [[None] * 7 for _ in range(7)]
        Si = [[None] * 7 for _ in range(7)]
        if self.kind == "W":
            for i in (0, 1, 4, 5, 6):
                kk = self.kp if i < 2 else self.kc
                S[i][i] = zero + kk
                Si[i][i] = zero + 1 / kk
            S[2][2] = S[3][3] = U
            Si[2][2] = Si[3][3] = 1 / U
            return S, Si, [zero, zero, 1 / U, 1 / U, zero, zero, zero]
        up, uc = U ** self.aP, U ** self.aC
        S[0][0] = S[1][1] = up
        Si[0][0] = Si[1][1] = 1 / up
        for i in (4, 5, 6):
            S[i][i] = uc
            Si[i][i] = 1 / uc
        pw = [U ** self.lam[0], U ** self.lam[1]]
        pwi = [1 / pw[0], 1 / pw[1]]
        for i in range(2):
            for j in range(2):
                S[2 + i][2 + j] = pw[i] * self.Vinv[i][j]
                Si[2 + i][2 + j] = self.V[i][j] * pwi[j]
        iu = 1 / U
        return S, Si, [self.aP * iu, self.aP * iu, self.lam[0] * iu, self.lam[1] * iu, self.aC * iu, self.aC * iu, self.aC * iu]


def eig2(G, ref=None):
    """eigenvalues and unit-length eigenvectors (columns) of a 2 x 2 acb matrix G = [[a, b], [c, d]]. The discriminant here is a
    negative real number (a complex pair), so its root is i sqrt(-disc): a ball around it never straddles the cut of the square
    root. `ref` (the eigenvalues of the centre) fixes the order."""
    a, b, c, d = G[0][0], G[0][1], G[1][0], G[1][1]
    tr2 = (a + d) / 2
    disc = (((a - d) / 2) ** 2 + b * c)
    nd = -disc
    if nd.real.lower() > 0:
        sq = acb(0, 1) * nd.sqrt()
    else:
        sq = disc.sqrt()
    lam = [tr2 + sq, tr2 - sq]
    if ref is not None and abs(lam[0].mid() - ref[0].mid()) > abs(lam[0].mid() - ref[1].mid()):
        lam = lam[::-1]
    cols = []
    for l in lam:
        v = [b, l - a]
        nrm = (abs(v[0]) ** 2 + abs(v[1]) ** 2).sqrt()
        cols.append([v[0] / nrm, v[1] / nrm])
    V = [[cols[0][0], cols[1][0]], [cols[0][1], cols[1][1]]]
    return lam, V


def inv2(V):
    det = V[0][0] * V[1][1] - V[0][1] * V[1][0]
    return [[V[1][1] / det, -V[0][1] / det], [-V[1][0] / det, V[0][0] / det]]


def generator(Ys):
    """G = lim z (A_PhiPhi - 1/(2 z^2)) = [C1 .] - 3/2 - s on the odd pair, C1 = z-coefficient of the series C"""
    mod = Model(Ys["w"])
    C1 = {k: Ys["C"][k][1] for k in EVEN}
    G = [[C1[0], C1[2]], [C1[-2], C1[0]]]
    for i, m in enumerate(ODD):
        G[i][i] = G[i][i] - acb(3) / 2 - mod.s[m]
    return G


def K_matrix(mod, Ys, piece, sb, tau, frame, zero):
    """K = dU/ds (S M S^-1 + D), M = shift - z^2 dF/dY, as a 7 x 7 list of ring elements"""
    U, Up = piece.U_Up(sb, tau)
    z = 1 / U
    Y = state_at(Ys, z)
    _, A = mod.jac(z, Y, zero)
    z2 = z * z
    M = [[-(z2 * A[i][j]) for j in range(7)] for i in range(7)]
    if frame.shift:
        for i in range(7):
            M[i][i] = M[i][i] + 0.5
    S, Si, D = frame.build(U, zero)
    SM = [[None] * 7 for _ in range(7)]
    for i in range(7):
        for k in range(7):
            if S[i][k] is None:
                continue
            for j in range(7):
                t = S[i][k] * M[k][j]
                SM[i][j] = t if SM[i][j] is None else SM[i][j] + t
    K = [[None] * 7 for _ in range(7)]
    for i in range(7):
        for j in range(7):
            acc = None
            for k in range(7):
                if SM[i][k] is None or Si[k][j] is None:
                    continue
                t = SM[i][k] * Si[k][j]
                acc = t if acc is None else acc + t
            if i == j:
                acc = D[i] if acc is None else acc + D[i]
            K[i][j] = Up * (acc if acc is not None else zero)
    return K


# ----------------------------------------------------------------------------------------------------------------------
# 6. The transport engine: dX/ds = K(s) X on panels, expanded about the right end s_b: R(tau) = X(s_b <- s_b - tau),
#    dR/dtau = R K(s_b - tau), R_0 = I. K is replaced by its Taylor polynomial of L terms (the nominal system, a polynomial
#    matrix, whose transfer matrix is enclosed with the exact majorant tail exp(nu) - partial sum); what K has beyond the
#    polynomial, the p-box and the tube are the perturbation E, bounded on the path only (section 7).
# ----------------------------------------------------------------------------------------------------------------------
def ident(n=7):
    return acb_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)])


def norm_inf_up(M):
    """upper bound of the max row sum of |entries|"""
    best = arb(0)
    for i in range(M.nrows()):
        row = arb(0)
        for j in range(M.ncols()):
            row += up_abs(M[i, j])
        if row > best:
            best = row
    return arb(best.upper())


def absmat_up(M):
    """entrywise upper bounds of |M| as a list of lists of arb"""
    return [[up_abs(M[i, j]) for j in range(M.ncols())] for i in range(M.nrows())]


def series_K(mod, Ys, piece, sb, frame, L, builder=None):
    ctx.cap = L
    tau = acb_series([0, 1])
    zero = acb_series([0])
    K = (builder or (lambda p, s, t, z: K_matrix(mod, Ys, p, s, t, frame, z)))(piece, sb, tau, zero)
    return [acb_mat(7, 7, [K[i][j][m] for i in range(7) for j in range(7)]) for m in range(L)]


def disc_sup(mod, Ys, piece, sb, frame, rho, builder=None):
    """entrywise upper bounds of |K(s_b - tau)| for the complex square |Re tau|, |Im tau| <= rho (holomorphic continuation of the
    nominal field: the formal series Y_N has no tube, so no domain question)"""
    tau = acb(arb(0, rho), arb(0, rho))
    zero = acb(0)
    K = (builder or (lambda p, s, t, z: K_matrix(mod, Ys, p, s, t, frame, z)))(piece, sb, tau, zero)
    out = [[up_abs(K[i][j]) for j in range(7)] for i in range(7)]
    for r in out:
        for v in r:
            if not (v.is_finite()):
                raise ArithmeticError("disc evaluation not finite: a singularity inside the disc")
    return out


def nominal_transfer(Kmid, h, LR=80):
    """T = X(s_b <- s_b - h) of the polynomial system K(s_b - tau) = sum Kmid[j] tau^j, with the Taylor coefficients R_m,
    the tail (in the infinity norm, so on every entry), nu = int ||K||, and the sup of ||R(tau)|| over [0, h]"""
    L = len(Kmid)
    n = [norm_inf_up(M) for M in Kmid]
    R = [ident()]
    r = [arb(1)]
    for m in range(LR - 1):
        acc = None
        racc = arb(0)
        for j in range(min(m, L - 1) + 1):
            t = R[m - j] * Kmid[j]
            acc = t if acc is None else acc + t
            racc += r[m - j] * n[j]
        R.append(acc * (acb(1) / (m + 1)))
        r.append(arb(racc.upper()) / (m + 1))
    nu = arb(0)
    for j in range(L):
        nu += n[j] * arb(h) ** (j + 1) / (j + 1)
    part = arb(0)
    hp = arb(1)
    for m in range(LR):
        part += r[m] * hp
        hp *= arb(h)
    tail = nu.exp() - part
    tail = arb(abs(tail).upper()) if tail.contains(0) or tail > 0 else arb(0)
    if tail.upper() > 1e-25:
        raise ArithmeticError(f"transfer tail {float(tail.upper()):.2e} too large: panel too long (nu = {float(nu.mid()):.2f})")
    T = acb_mat(7, 7)
    hp = arb(1)
    for m in range(LR):
        T = T + R[m] * hp
        hp = hp * arb(h)
    bal = acb(arb(0, tail.upper()), arb(0, tail.upper()))
    T = acb_mat(7, 7, [T[i, j] + bal for i in range(7) for j in range(7)])
    # sup of the norm of R(tau) on [0, h], and of the entrywise |R(tau)|: sum of coefficient norms and moduli
    g = arb(0)
    hp = arb(1)
    AR = [[arb(0)] * 7 for _ in range(7)]
    AI = [[arb(0)] * 7 for _ in range(7)]       # int_0^h |R(tau)| dtau, entrywise upper bound
    for m in range(LR):
        g += norm_inf_up(R[m]) * hp
        am = absmat_up(R[m])
        for i in range(7):
            for j in range(7):
                AR[i][j] += am[i][j] * hp
                AI[i][j] += am[i][j] * hp * arb(h) / (m + 1)
        hp = hp * arb(h)
    g = arb((g + tail).upper())
    AR = [[arb((v + tail).upper()) for v in row] for row in AR]
    AI = [[arb((v + tail * arb(h)).upper()) for v in row] for row in AI]
    return dict(T=T, R=R, tail=tail, nu=nu, g=g, AR=AR, AI=AI)


def panel_chain(pieces, hmax, frame, mod, Ys_mid, Ys_ball, tube_fn=None, builder=None, builder_disc=None, Lser=60,
                rho_fac=4, nu_max=None, verbose=False):
    """transfer matrices of dX/ds = K X along the pieces, panel by panel (forward order). For each panel: the nominal T (ball), g,
    the entrywise int|R|, and the perturbation E (entrywise upper bounds on the path: Taylor remainder + p-box + tube)."""
    nu_max = float(OPTS.get("numax", "8")) if nu_max is None else nu_max
    panels = []
    for pi, piece in enumerate(pieces):
        s = arb(0)
        hm = arb(hmax[pi])
        while True:
            rem = piece.S - s
            if rem <= 0 or (rem.upper() < 1e-80):
                break
            h = hm
            while True:
                last = bool(rem <= h)
                hh = rem if last else h
                sb = piece.S if last else s + hh
                # sb must be exact: for the last panel it is S itself
                rho = hh * rho_fac
                try:
                    Kb = series_K(mod, Ys_ball, piece, sb, frame, Lser, builder)
                    Kmid = [acb_mat(7, 7, [Kb[m][i, j].mid() for i in range(7) for j in range(7)]) for m in range(Lser)]
                    nt = nominal_transfer(Kmid, hh)
                    if float(nt["nu"].upper()) > nu_max:
                        raise ArithmeticError("nu")
                    M = disc_sup(mod, Ys_ball, piece, sb, frame, rho, builder_disc or builder)
                except ArithmeticError:
                    h = h / 2
                    if h < 1e-9:
                        raise
                    continue
                break
            # perturbation: remainder of the Taylor polynomial + the p-box (radii of the series coefficients)
            q = hh / rho
            qL = q ** Lser / (1 - q)
            Eb = [[arb(0)] * 7 for _ in range(7)]
            hp = arb(1)
            for m in range(Lser):
                for i in range(7):
                    for j in range(7):
                        Eb[i][j] += (arb(Kb[m][i, j].real.rad()) + arb(Kb[m][i, j].imag.rad())) * hp
                hp = hp * hh
            for i in range(7):
                for j in range(7):
                    Eb[i][j] = arb((Eb[i][j] + M[i][j] * qL).upper())
            Etube = tube_fn(piece, sb, hh, frame) if tube_fn else None
            if Etube is not None:
                for i in range(7):
                    for j in range(7):
                        Eb[i][j] = arb((Eb[i][j] + Etube[i][j]).upper())
            # Metzler majorant of the nominal K on the panel: off-diagonal sup |K_ij|, diagonal sup Re K_ii (both over tau in [0, h])
            Mmet = [[arb(0)] * 7 for _ in range(7)]
            hp = arb(1)
            for m in range(Lser):
                for i in range(7):
                    for j in range(7):
                        if m == 0 and i == j:
                            Mmet[i][j] += arb(Kb[0][i, j].real.upper())
                        else:
                            Mmet[i][j] += up_abs(Kb[m][i, j]) * hp
                hp = hp * hh
            for i in range(7):
                for j in range(7):
                    Mmet[i][j] = arb((Mmet[i][j] + M[i][j] * qL).upper())
            nt.update(dict(piece=pi, sa=sb - hh, sb=sb, h=hh, E=Eb, Mdisc=M, Mmet=Mmet))
            panels.append(nt)
            if verbose and len(panels) % 20 == 0:
                print(f"  panel {len(panels)} piece {pi} s = {float(sb.mid()):.5f} h = {float(hh.mid()):.4f} nu = {float(nt['nu'].mid()):.2f}"
                      f" g = {float(nt['g'].mid()):.3g}", flush=True)
            s = sb
            if last:
                break
    return panels


def chain_products(panels):
    """S_k = X(end <- s_k) (ball matrices), S_K = I; and X(s_k <- start)"""
    K = len(panels)
    Sk = [None] * (K + 1)
    Sk[K] = ident()
    for k in range(K - 1, -1, -1):
        Sk[k] = Sk[k + 1] * panels[k]["T"]
    return Sk


def _amat(L):
    from flint import arb_mat
    return arb_mat(len(L), len(L[0]), [v for row in L for v in row])


def _alist(M):
    return [[arb(M[i, j].upper()) for j in range(M.ncols())] for i in range(M.nrows())]


def _exp_up(L, h):
    """entrywise upper bounds of exp(h L) for a real 7 x 7 matrix of arb"""
    A = acb_mat(7, 7, [L[i][j] * h for i in range(7) for j in range(7)]).exp()
    return [[arb(A[i, j].real.upper()) for j in range(7)] for i in range(7)]


def comparison_profiles(panels, start, gam=None):
    """Valid entrywise upper bounds of |V(s)| for any solution of V' = (K + E) V + g, |E| <= Eb, |g_i| <= gam_k on panel k, by
    the comparison theorem for the Metzler matrix M_k = (off-diagonal |K_ij|, diagonal Re K_ii) + Eb on the panel: |V|' <= M |V|
    + gam. Between nodes v(s_{k+1}) <= exp(M_k h)(v + 0) + h exp(M+_k h) gam, M+ the diagonal clipped at 0; inside panel k the sup
    is exp(M+_k h)(v_k + h gam). `start` is a vector (a list of 7) or a matrix (list of columns as 7 x 7); returns the node
    values and the panel sups. No derivative of E and no norm of the transfer matrices enters."""
    nodes, sups = [start], []
    mat = isinstance(start[0], (list, tuple))
    for k, p in enumerate(panels):
        Mk = [[p["Mmet"][i][j] + p["E"][i][j] for j in range(7)] for i in range(7)]
        Mp = [[Mk[i][j] if (i != j or Mk[i][j].upper() > 0) else arb(0) for j in range(7)] for i in range(7)]
        h = p["h"]
        Ee = _exp_up(Mk, h)
        Ep = _exp_up(Mp, h)
        v = nodes[-1]
        g = gam[k] if gam is not None else [arb(0)] * 7
        if mat:
            Vm = _amat(v)
            sup = _alist(_amat(Ep) * Vm)
            nxt = _alist(_amat(Ee) * Vm)
        else:
            vv = _amat([[x] for x in v])
            gg = _amat([[x * h] for x in g])
            sup = [r[0] for r in _alist(_amat(Ep) * (vv + gg))]
            nxt = [r[0] for r in _alist(_amat(Ep) * gg + _amat(Ee) * vv)]
        sups.append(sup)
        nodes.append(nxt)
    return nodes, sups


# ----------------------------------------------------------------------------------------------------------------------
# 7. The tube: |eta| <= eta_coef |z|^k (lemma S) turned into the state (P, Phi, C), and its effect on K on the path only
# ----------------------------------------------------------------------------------------------------------------------
def tube_radii(mod, Ys, eta, zball, extra=0):
    """radii of the 7 state components at the z-ball: |eta_P|, |eta_Phi|, |eta_C| (+ extra on all, the state ball of W).
    eta_Q = eta_v + D eta_P and Phi = [C Q] - D P give |eta_Phi| <= |eta_C| |Q| + |C| |eta_Q| + |eta_C||eta_Q| + |D| |eta_P|."""
    r = up_abs(zball)
    rp = eta["p+1"][0] * r ** eta["p+1"][1]
    rv = eta["v+1"][0] * r ** eta["v+1"][1]
    rc = max((eta[k][0] * r ** eta[k][1] for k in ("c+0", "c+2", "c-2")), key=lambda x: float(x.upper()))
    Dm = max(up_abs(1 + mod.s[m]) for m in ODD)
    rq = rv + Dm * rp
    Y = state_at(Ys, zball)
    P = {1: Y[0], -1: Y[1]}
    Phi = {1: Y[2], -1: Y[3]}
    C = {0: Y[4], 2: Y[5], -2: Y[6]}
    Q = c_inverse(C, {m: Phi[m] + (1 + mod.s[m]) * P[m] for m in ODD})
    qmax = max(up_abs(Q[m]) for m in ODD)
    cs = up_abs(C[0]) + up_abs(C[2])
    rphi = (2 * rc) * qmax + cs * rq + 2 * rc * rq + Dm * rp
    rad = [rp, rp, rphi, rphi, rc, rc, rc]
    return [arb((x + extra).upper()) for x in rad]


def make_tube_fn(mod, Ys_ball, eta, extra=0, scale=1):
    """E_tube(piece, s_b, h, frame): entrywise upper bounds of |dK| over tau in [0, h] caused by Y = Y_N + tube in the state; dK
    = dU/ds S (-z^2 dA) S^-1 with |dA_ij| <= sum_k sup|d2F_i/dY_j dY_k| r_k over the ball (Y_N(z) + the tube)."""
    def fn(piece, sb, hh, frame):
        tau = acb(arb(hh / 2, hh / 2), 0)
        U, Up = piece.U_Up(sb, tau)
        z = 1 / U
        rad = tube_radii(mod, Ys_ball, eta, z, extra)
        rad = [r * scale for r in rad]
        Y = state_at(Ys_ball, z)
        Yb = [Y[i] + acb(arb(0, rad[i].upper()), arb(0, rad[i].upper())) for i in range(7)]
        H = mod.hess(z, Yb, acb(0))
        dA = [[sum((up_abs(H[i][j][k]) * rad[k] for k in range(7)), arb(0)) for j in range(7)] for i in range(7)]
        S, Si, _ = frame.build(U, acb(0))
        zz = up_abs(z) ** 2
        upn = up_abs(Up)
        out = [[arb(0)] * 7 for _ in range(7)]
        for i in range(7):
            for a in range(7):
                if S[i][a] is None:
                    continue
                sa = up_abs(S[i][a])
                for b in range(7):
                    for j in range(7):
                        if Si[b][j] is None:
                            continue
                        out[i][j] += sa * zz * dA[a][b] * up_abs(Si[b][j])
        return [[arb((v * upn).upper()) for v in row] for row in out]
    return fn


# ----------------------------------------------------------------------------------------------------------------------
# 8. Setting up: the parameter ball K_f, the centre, lemma S's eta, the frame; the path pieces
# ----------------------------------------------------------------------------------------------------------------------
def setup(box="1.2e-9"):
    """(Ys_mid at the centre x_hat, Ys_ball over K_f = box of half-width 1.2e-9 in Re and Im, mod, eta, N)"""
    ctx.prec = SERPREC
    A0, W0_ = acb(arb(A_STAR)), acb(arb(WF_STAR))
    path = OPTS.get("eta", LS_JSON)
    if "eta" not in OPTS and BALL != "default":
        print(f"the ball {BALL} needs --eta=FILE, the tube file written by this run (`tube --out=FILE`): refused")
        sys.exit(1)
    if "eta" not in OPTS and not os.path.exists(LS_JSON):
        lemma_s_make()
        ctx.prec = SERPREC                  # lemma_s_make leaves PREC: the series below would be formed at 320 bits, not 640
    ls, eta = lemma_s_load(path)
    bad = lemma_s_refuse(ls, path, box)
    if not bad and "eta" in OPTS:
        bad = [b_ + " differs from lemma S rerun" for b_ in lemma_s_differs(ls)]
    if bad:
        print(f"the lemma S file {path} is not this run's: " + "; ".join(bad) + ": refused")
        sys.exit(1)
    N = ls["N"]
    bre, _, bim = box.partition(",")
    bre, bim = arb(bre), arb(bim or bre)
    Ab = acb(arb(A_STAR, bre), arb(0, bim))
    Wb = acb(arb(WF_STAR, bre), arb(0, bim))
    Ys_mid = formal_series(A0, W0_, N)
    Ys_ball = formal_series(Ab, Wb, N)
    ctx.prec = PREC
    return Ys_mid, Ys_ball, Model(Ys_mid["w"]), eta, ls


def mid_mat(G):
    return [[g.mid() for g in r] for r in G]


def alpha_val():
    return arb.pi() / 2 + arb(KAPPA)


def path_pieces(r1=R1, c=None):
    """the ray arg z = alpha from |z| = z0 to r1, then the spiral |z| = u* e^{-c theta} down to theta = 0"""
    a = alpha_val()
    t0 = 1 / arb(Z0)
    ray = Piece("ray", t0 - 1 / arb(r1), a=a, t0=t0)
    cc = (arb(U_STAR) / arb(r1)).log() / a if c is None else arb(c)
    sp = Piece("spiral", a, c=cc, alpha=a, ustar=arb(U_STAR))
    return ray, sp


def slow_data_constants():
    """lemma L's constants over (0, Z_L] (b5_label.py's sups, as stored by the record of u* = 0.00919681) and eps1"""
    d = json.load(open(os.path.join(HERE, OPTS.get("labrec", "b5_labelflow_u0.00919681.json"))))     # --labrec: a b5_labelflow.py record
    cs = d["coef_sup"]
    delta = arb(d["delta"])
    out = dict(gF=arb(cs["gF"]), gP=arb(cs["gP"]), gC=arb(cs["gC"]), kP=arb(cs["kP"]), kC=arb(cs["kC"]), delta=delta,
               V_norm=arb(d["V_norm"]), Vinv_norm=arb(d["Vinv_norm"]))
    z1 = arb(Z1)
    # int_0^{z1} g, g(t) = t^-delta (gF + gP) + 2 gC kP e^{kC t} t^{2 - delta}
    integ = (out["gF"] + out["gP"]) * z1 ** (1 - delta) / (1 - delta)
    integ += 2 * out["gC"] * out["kP"] * (out["kC"] * z1).exp() * z1 ** (3 - delta) / (3 - delta)
    out["int_g"] = arb(integ.upper())
    out["eps1"] = arb((integ.exp() - 1).upper())
    return out


def cmd_label():
    t0 = time.time()
    ctx.prec = PREC
    if not path_in_D():
        print("the real segment or the path leaves lemma S's domain D (rerun `domain` for the number): refused (exit 1)")
        return 1
    Ys_mid, Ys_ball, mod, eta, ls = setup()
    Gc = mid_mat(generator(Ys_mid))
    frame = Frame("lab", Gc)
    tube = make_tube_fn(mod, Ys_ball, eta, scale=float(OPTS.get("tube", "1")))
    ustar = arb(U_STAR)
    ray = Piece("ray", 1 / arb(Z1) - 1 / ustar, a=arb(0), t0=1 / arb(Z1))
    mutate_builder = None
    if MUT == "dropP":
        def mutate_builder(p, s, t, z):
            K = K_matrix(mod, Ys_ball, p, s, t, frame, z)
            for i in (2, 3):
                for j in (0, 1):
                    K[i][j] = z * 0
            return K
    elif MUT == "sign":
        def mutate_builder(p, s, t, z):
            K = K_matrix(mod, Ys_ball, p, s, t, frame, z)
            for i in range(7):
                K[i][i] = K[i][i] - (1 if i in (0, 1, 4, 5, 6) else 0) * p.U_Up(s, t)[1]       # +1/2 dU -> -1/2 dU on the stiff rows
            return K
    panels = panel_chain([ray], [float(OPTS.get("h", "4"))], frame, mod, Ys_mid, Ys_ball, tube_fn=tube,
                         builder=mutate_builder, builder_disc=mutate_builder, verbose=True)
    print(f"{len(panels)} panels, {time.time() - t0:.0f} s", flush=True)
    Sk = chain_products(panels)
    T = Sk[0]
    # the perturbation: |X_true - X_nom| <= sum_k (|S_{k+1}| AI_k) Eb_k Y_k entrywise, Y_k the comparison sup of |X_true(t <- a)|
    ident_a = [[arb(1 if i == j else 0) for j in range(7)] for i in range(7)]
    nodes, sups = comparison_profiles(panels, ident_a)
    dX = _amat([[arb(0)] * 7 for _ in range(7)])
    for k, p in enumerate(panels):
        dX = dX + _amat(absmat_up(Sk[k + 1])) * _amat(p["AI"]) * _amat(p["E"]) * _amat(sups[k])
    dXl = _alist(dX)
    if not all(v.is_finite() for r in dXl for v in r) or not all(v.is_finite() for r in nodes[-1] for v in r):
        print("the perturbation bound is not finite: the tube is too large for the comparison bound (exit 1)")
        return 1
    Y_end = nodes[-1]
    print(f"perturbation max entry {max(float(v.upper()) for r in dXl for v in r):.3e}; comparison bound of |X_true| entries up to "
          f"{max(float(v.upper()) for r in Y_end for v in r):.3g}; |T| entries up to {max(float(abs(T[i, j]).upper()) for i in range(7) for j in range(7)):.3g}")
    T = acb_mat(7, 7, [T[i, j] + acb(arb(0, dXl[i][j].upper()), arb(0, dXl[i][j].upper())) for i in range(7) for j in range(7)])
    pert = dict(bound=max(max(r) for r in dXl), Kmax=arb(0), m=arb(0))
    # the Phi block in the centre frame, then the p-dependence of lambda, V: Q_z(p) = z^-Lambda(p) V(p)^-1 V0 z^Lambda0
    lam0, V0 = eig2(Gc)
    Gb = generator(Ys_ball)
    lamp, Vp = eig2(Gb, lam0)
    Vpi = inv2(Vp)

    def Qz(z):
        zl_p = [(acb(z).log() * (-lamp[k])).exp() for k in range(2)]
        zl_0 = [(acb(z).log() * lam0[k]).exp() for k in range(2)]
        M1 = [[zl_p[i] * Vpi[i][j] for j in range(2)] for i in range(2)]
        # (V0 z^Lambda0)_{ij} = V0_ij z^lam0_j
        M2 = [[V0[i][j] * zl_0[j] for j in range(2)] for i in range(2)]
        return acb_mat(2, 2, [sum((M1[i][k] * M2[k][j] for k in range(2)), acb(0)) for i in range(2) for j in range(2)])

    Qs, Q1 = Qz(ustar), Qz(arb(Z1))
    Hc = acb_mat(2, 2, [T[2 + i, 2 + j] for i in range(2) for j in range(2)])
    H1 = Qs * Hc * Q1.inv()
    HmI = H1 - acb_mat(2, 2, [1, 0, 0, 1])
    n_HmI = norm_inf_up(HmI)
    n_H1 = norm_inf_up(H1)
    sc = slow_data_constants()
    eps1 = sc["eps1"]
    # slow data at z1 per unit |a(0)|: |P^| <= ||V|| A z1^(-delta), |C^| <= 2 kP e^{kC z1} A z1^(-delta), A <= 1 + eps1
    A = 1 + eps1
    Phat = sc["V_norm"] * A * arb(Z1) ** (-sc["delta"])
    Chat = 2 * sc["kP"] * (sc["kC"] * arb(Z1)).exp() * A * arb(Z1) ** (-sc["delta"])
    H2s = arb(0)
    for i in range(2):
        row = arb(0)
        for j in (0, 1):
            row += up_abs(T[2 + i, j]) * Phat
        for j in (4, 5, 6):
            row += up_abs(T[2 + i, j]) * Chat
        if row > H2s:
            H2s = row
    qn = norm_inf_up(Qs)                    # Q_u* is the identity to 1e-8 (the p-dependence of Lambda, V)
    H2s = arb((H2s * qn).upper())
    eps_flow = arb((n_HmI + n_H1 * eps1 + H2s).upper())
    # the slow components at u*, per unit |a(0)|: ||V^-1 phi_P(u*)|| <= pt, |phi_C(u*)| <= psC (phi_P = u*^(lr + 1) P^, phi_C = u*^(lr + 3) C^)
    lr_lo = min(float(l.real.lower()) for l in lamp)
    def slow_end(rows, cols_slow, sl_const):
        best = arb(0)
        for i in rows:
            r = sum((up_abs(T[i, j]) for j in (2, 3)), arb(0)) * (1 + eps1)
            r += sum((up_abs(T[i, j]) * (Phat if j in (0, 1) else Chat) for j in cols_slow), arb(0))
            if r > best:
                best = r
        return best
    sl = slow_end((0, 1), (0, 1, 4, 5, 6), None)
    sc_ = slow_end((4, 5, 6), (0, 1, 4, 5, 6), None)
    ustar_a = arb(U_STAR)
    pt = arb((sl * ustar_a ** (arb(lr_lo) + 1) * sc["Vinv_norm"] * arb("1.000001")).upper())
    psC = arb((sc_ * ustar_a ** (arb(lr_lo) + 3) * arb("1.000001")).upper())
    res = dict(ustar=U_STAR, z1=Z1, panels=len(panels), eps1=float(eps1.upper()), pt=float(pt.upper()), psC=float(psC.upper()), HmI=float(n_HmI.upper()), H1=float(n_H1.upper()),
               H2s=float(H2s.upper()), eps_flow=float(eps_flow.upper()), kmax=float(pert["Kmax"].upper()),
               perturbation=float(pert["bound"].upper()), int_E=float(pert["m"].upper()),
               H1_entries=[[H1[i, j].mid().str(8) for j in range(2)] for i in range(2)],
               H1_rad=max(float(H1[i, j].rad()) for i in range(2) for j in range(2)),
               lam=[l.mid().str(10) for l in lamp], mutate=MUT, sec=time.time() - t0, flint="0.9.0")
    print(json.dumps(res, indent=1))
    ref = 0.0857
    ok = abs(res["eps_flow"] - ref) / ref < 0.2 if DEFAULT_PATH else math.isfinite(res["eps_flow"])
    # the review's double-precision label variation R(z0 -> 0) = 0.060587 (b5_flow_review_label.json): ||H1 - I|| differs from it by at
    # most ||H1|| eps1 (the part of the variation on (0, z1]), and eps_flow bounds it. At another u*: --rvlabel=<b5_flow_review.py label --ustar=U
    # --json=...>; without it the run is a value, not a checked one
    rvf = OPTS.get("rvlabel", "b5_flow_review_label.json" if DEFAULT_PATH else None)
    if rvf:
        rrev = json.load(open(os.path.join(HERE, rvf)))["rows"][-1]["R"]
        near = abs(res["HmI"] - rrev) <= res["H1"] * res["eps1"]
        print(f"review's numeric label variation {rrev:.5f}; | ||H1 - I|| - it | = {abs(res['HmI'] - rrev):.5f} <= ||H1|| eps1 = {res['H1'] * res['eps1']:.5f}: {near}; "
              f"eps_flow >= it: {res['eps_flow'] >= rrev}")
        ok = ok and near and res["eps_flow"] >= rrev
        if not DEFAULT_PATH:
            res["checked"] = True
    else:
        print("no comparison with the review's numerical label variation (give --rvlabel): unchecked value")
        res["checked"] = False
    res["ok"] = bool(ok)
    out = OPTS.get("json")
    if out:
        json.dump(res, open(out, "w"), indent=1)
    if OPTS.get("chain"):                        # a label record in the shape b5_jump.py and b7_ift.py read: the stored one with my values
        d = json.load(open(os.path.join(HERE, OPTS.get("labrec", "b5_labelflow_path_u0.00919681.json"))))
        d["ok"] = bool(ok)
        d["epsL"] = res["eps_flow"]
        d["flow_pt"], d["flow_psC"] = res["pt"], res["psC"]
        d["flow_record"] = dict(source="b5_path_review.py label", **{k: res[k] for k in ("eps_flow", "eps1", "HmI", "H1", "H2s", "pt", "psC")})
        json.dump(d, open(OPTS["chain"], "w"), indent=1)
    print(f"eps_flow = {res['eps_flow']:.5f} (record 0.08568; within 20 %: {ok})")
    return 0 if ok else 1



# ----------------------------------------------------------------------------------------------------------------------
# 9. Step 1: the path lies in lemma S's domain D = {1/z in U0 + K}, U0 = sqrt2/R+, R+ = rp^2, K = {-3 pi/4 <= arg w <= 0}
# ----------------------------------------------------------------------------------------------------------------------
def _margins(inv, U0):
    w = inv - U0
    return (-w.imag, w.real - w.imag)


def cmd_domain():
    below = arb(OPTS.get("below", "0"))
    a = alpha_val()
    u, r1 = arb(U_STAR), arb(R1)
    Rp = arb(RP) ** 2
    c = (u / r1).log() / a
    ok = True
    print(f"R+ = {float(Rp.mid()):.6f}  U0 = {float((arb(2).sqrt() / Rp).mid()):.3f}  alpha = {float(a.mid()):.6f}  c = {float(c.mid()):.6f}")
    # (a) the real segment (0, u*]: theta = 0, rho <= u* <= R+ sin(pi/4)
    m = Rp * (arb.pi() / 4).sin() - u
    print(f"real segment (0, u*]: R+/sqrt2 - u* = {float(m.mid()):.3e}  {'ok' if m > 0 else 'FAIL'}")
    ok &= bool(m > 0)
    # (b) the ray theta = alpha, rho from z0 to r1: need r1 <= R+ sin(alpha + pi/4)
    m = Rp * (a + arb.pi() / 4).sin() - r1
    print(f"ray arg z = alpha, |z| <= r1: R+ sin(alpha + pi/4) - r1 = {float(m.mid()):.3e} (relative {float((m / r1).mid()):.3f})  {'ok' if m > 0 else 'FAIL'}")
    ok &= bool(m > 0)
    # (c) the spiral rho = u* e^{-c theta}, theta in [0, alpha]: f(theta) = ln(R+ sin(theta + pi/4)) - ln u* + c theta is concave
    #     (ln sin is concave on (0, pi) and c theta is linear), so f >= min(f(0), f(alpha)); alpha + pi/4 < pi
    def f(th):
        return (Rp * (th + arb.pi() / 4).sin()).log() - u.log() + c * th
    f0, fa = f(arb(0)), f(a)
    okc = bool(f0 > 0) and bool(fa > 0) and bool(a + arb.pi() / 4 < arb.pi())
    print(f"spiral: f(0) = {float(f0.mid()):.4f}, f(alpha) = {float(fa.mid()):.4f} (f concave, so f >= min > 0)  {'ok' if okc else 'FAIL'}")
    ok &= okc
    # (d) sampled check of the definition itself (no algebra): Re w - Im w >= 0 on 4000 cells of the whole path (balls in theta);
    #     Im w = -sin(theta)/rho <= 0 needs theta in [0, pi]: the path's theta range is [-below, alpha], a subset iff below = 0
    n = 4000
    lo_th = -below
    worst = None
    for k in range(n):
        th = a - (a - lo_th) * (arb(k) + arb(1) / 2) / n
        thb = th.mid() + arb(0, float(((a - lo_th) / n / 2).upper()) * (1 + 1e-12))
        rho = u * (-c * thb).exp()
        m1, m2 = _margins(((acb(0, -1) * thb).exp() / rho), arb(2).sqrt() / Rp)
        lo = float(m2.lower())
        worst = lo if worst is None else min(worst, lo)
    okd = worst >= 0 and bool(lo_th >= 0) and bool(a < arb.pi())
    print(f"definition on 4000 theta-cells, theta in [{float(lo_th.mid()):.3f}, alpha] (spiral): min(Re w - Im w) = {worst:.3e}; "
          f"Im w <= 0 needs theta >= 0 (theta range is a subset of [0, pi]: {bool(lo_th >= 0)})  {'ok' if okd else 'FAIL'}")
    ok &= okd
    # (e) the same for the ray: the point nearest to the boundary is the end r1 (rho increases); sampled
    worst = None
    n = 2000
    for k in range(n):
        rho = arb(Z0) + (r1 - arb(Z0)) * (arb(k) + arb(1) / 2) / n
        rb = arb(rho.mid(), (r1 - arb(Z0)) / n / 2)
        m1, m2 = _margins(((acb(0, -1) * a).exp() / rb), arb(2).sqrt() / Rp)
        lo = min(float(m1.lower()), float(m2.lower()))
        worst = lo if worst is None else min(worst, lo)
    print(f"definition on 2000 cells of the ray: min margin = {worst:.3e}  {'ok' if worst >= 0 else 'FAIL'}")
    ok &= worst >= 0
    print("path in D:", ok)
    return 0 if ok else 1



def path_in_D():
    """cmd_domain's test without its printing: True when the path (ray, spiral, real segment) lies in D"""
    import contextlib
    import io
    with contextlib.redirect_stdout(io.StringIO()):
        return cmd_domain() == 0


# ----------------------------------------------------------------------------------------------------------------------
# 10. Theorem F': the flow of W = Y_out - Y_in along the path, entrywise majorant from the cumulative nominal transfer matrices
# ----------------------------------------------------------------------------------------------------------------------
B5_Z = OPTS.get("b5", "b5_bounds_k0.3_Z0.0092_rp0.141.json")                  # R_Phi, R_C, T_F, ell, vt_lip over |z| <= Z_B = 0.0092 (B5(1) at Z_B); --b5
B5_START = "b5_bounds_k0.3_Z0.0020936_L79_Kf_rp0.141.json"    # B5(1) at the outer edge z0: unit data bounds (--start)
H8_JSON = OPTS.get("h8", "b8m_h8_K4_L73.89_d0_1e7_zb0.0092.json")             # (H8): the data deltas at the matching point (--h8)
XBALL = float(OPTS.get("xball", "2e7"))                                   # --xball
NAMES = ["P+1", "P-1", "F+1", "F-1", "C+0", "C+2", "C-2"]


def b5_constants():
    z = json.load(open(os.path.join(HERE, B5_Z)))[0]
    st = json.load(open(os.path.join(HERE, OPTS.get("start", B5_START))))[0]
    for nm, rec in (("--b5", z), ("--start", st)):
        if rec.get("ball", "default") != BALL:
            print(f"the {nm} record was made with the lemma S ball {rec.get('ball', 'default')}, this run has {BALL}: refused")
            sys.exit(1)
    h8 = json.load(open(os.path.join(HERE, H8_JSON)))
    ss = st["supersolution"]
    dl = {"P": h8["delta"]["P"], "F": h8["delta"]["Phi"], "C": h8["delta"]["C"], "v": h8["delta"]["th"]}
    allk = ["P+1", "P-1", "F+1", "F-1", "C+0", "C+2", "C-2", "v+0", "v+2", "v-2"]
    x0 = {}
    for k in allk:
        x0[k] = arb(ss["forcing"]["x"][k]) + sum((arb(dl[g]) * arb(ss["unit_" + g]["x"][k]) for g in "PFCv"), arb(0))
    ell = z["ell"]
    sell = 2 * ell["P"] + 2 * ell["F"] + 3 * ell["C"] + 3 * ell["v"]
    return dict(R_Phi=arb(z["R_phi"]), R_C=arb(z["R_C"]), T_F=arb(z["TF"]), vt_lip=arb(z["vt_lip"]), sum_ell=arb(sell),
                x0=x0, start_ok=bool(ss["data"]["ok"]), delta=dl)


def assemble_flow(panels, Sk, xa, gams):
    """|V(end)| <= |S_0| x_a + sum_k (|S_{k+1}| AI_k)(gam_k + Eb_k y_k): the nominal cumulative transfer matrices (cancellation between
    panels is kept), the integral of the entrywise |R| on each panel, and the tube as forcing Eb y with y the comparison sup of |V|"""
    absS0 = absmat_up(Sk[0])
    data = [sum((absS0[i][j] * xa[j] for j in range(7)), arb(0)) for i in range(7)]
    nodes, sups = comparison_profiles(panels, xa, gams)
    force = [arb(0)] * 7
    tube = [arb(0)] * 7
    for k, p in enumerate(panels):
        absSn = _amat(absmat_up(Sk[k + 1]))
        AI = _amat(p["AI"])
        gk = _amat([[v] for v in gams[k]])
        ey = _amat(p["E"]) * _amat([[v] for v in sups[k]])
        tg = absSn * AI * gk
        te = absSn * AI * ey
        for i in range(7):
            force[i] += tg[i, 0]
            tube[i] += te[i, 0]
    x_end = [arb((data[i] + force[i] + tube[i]).upper()) for i in range(7)]
    return dict(x_end=x_end, force=force, tube=tube, data=data, nodes=nodes, sups=sups)


def cmd_flow():
    t0 = time.time()
    ctx.prec = PREC
    if not path_in_D():
        print("the path leaves lemma S's domain D (rerun `domain` for the number): refused (exit 1)")
        return 1
    Ys_mid, Ys_ball, mod, eta, ls = setup(OPTS.get("box", "1.2e-9"))
    frame = Frame("W")
    kp, kc = frame.kp, frame.kc
    L0 = arb(OPTS.get("L0", "79"))
    eps0 = (-L0).exp()
    extra = arb(XBALL) * eps0                                  # the state ball of W: |W| <= 2 x m/n with 2x <= XBALL
    scale = float(OPTS.get("tube", "1"))
    tube = make_tube_fn(mod, Ys_ball, eta, extra=extra, scale=scale)
    ray, sp = path_pieces(c=OPTS.get("c") if "r1" in OPTS else None)    # --c alone sets r1 (above), so the path is continuous
    builder = None
    if MUT == "dropP":
        def builder(p, s, t, z):
            K = K_matrix(mod, Ys_ball, p, s, t, frame, z)
            for i in (2, 3):
                for j in (0, 1):
                    K[i][j] = z * 0
            return K
    elif MUT == "sign":
        def builder(p, s, t, z):
            K = K_matrix(mod, Ys_ball, p, s, t, frame, z)
            for i in (2, 3):
                K[i][i] = K[i][i] + p.U_Up(s, t)[1]                # the stiff Phi term -1/2 dU -> +1/2 dU
            return K
    hmax = [float(OPTS.get("h", "4")), float(OPTS.get("hs", "0.04"))]
    panels = panel_chain([ray, sp], hmax, frame, mod, Ys_mid, Ys_ball, tube_fn=tube, builder=builder, builder_disc=builder, verbose=True)
    print(f"{len(panels)} panels, {time.time() - t0:.0f} s", flush=True)
    Sk = chain_products(panels)
    cst = b5_constants()
    c_sp = sp.kw["c"]
    sinphi_sp = c_sp / (1 + c_sp * c_sp).sqrt()
    x0v = max(cst["x0"][k] for k in ("v+0", "v+2", "v-2"))
    # b-mode: W_th(s) = K W_th(s0) + int K Xi, |K| = (rho_t/rho_s)^{(n+1)/2}, a convex combination: n|W_th| <= max(start, 2 T_F/sin(phi) + ...)
    lip = 2 * eps0 * cst["vt_lip"] * arb(XBALL)
    xth_ray = max(x0v, 2 * cst["T_F"] + lip)
    xth_sp = max(xth_ray, 2 * cst["T_F"] / sinphi_sp + lip / sinphi_sp)
    print(f"x_theta: ray {float(xth_ray.upper()):.2f} (start {float(x0v.upper()):.2f}), spiral {float(xth_sp.upper()):.2f}")
    # start vector (frame order P+1, P-1, F+1, F-1, C0, C2, C-2)
    xa = [cst["x0"][k] for k in NAMES]
    xa = [arb(v.upper()) for v in xa]
    scl = [kp, kp, arb(1), arb(1), kc, kc, kc]
    scl = [arb(v.real) if not isinstance(v, arb) else v for v in scl]
    xa_phys = list(xa)
    xa = [xa[i] * scl[i] for i in range(7)]            # the frame's coordinates: P and C scaled by kp, kc
    Gam_Phi = cst["R_Phi"] + cst["sum_ell"] * arb(XBALL)
    # forcing over each panel, in the frame: Phi rows |U'| Gam_Phi, C rows |U'||z|^2 Gam_C, Gam_C = R_C + 11 eps0 sum x + 1/2 |C| x_theta
    # the forcing per panel, in the frame: Phi rows |U'| Gam_Phi, C rows kc |U'||z|^2 Gam_C
    gams = []
    for k, p in enumerate(panels):
        sb, h = p["sb"], p["h"]
        tau = acb(arb(h / 2, h / 2), 0)
        piece = (ray, sp)[p["piece"]]
        U, Up = piece.U_Up(sb, tau)
        z = 1 / U
        upn = up_abs(Up)
        zz = up_abs(z)
        Y = state_at(Ys_ball, z)
        csum = up_abs(Y[4]) + up_abs(Y[5]) + up_abs(Y[6]) + 3 * arb(eta["c+0"][0]) * zz ** eta["c+0"][1] + 6 * extra
        xth = xth_ray if p["piece"] == 0 else xth_sp
        Gam_C = cst["R_C"] + 11 * eps0 * 7 * arb(XBALL) + arb(1) / 2 * csum * xth + eps0 * arb(XBALL) * xth   # last: C x theta product
        gam = [arb(0), arb(0), upn * Gam_Phi, upn * Gam_Phi] + [upn * zz * zz * Gam_C * kc.real] * 3
        gams.append([arb(g.upper()) for g in gam])
    asm = assemble_flow(panels, Sk, xa, gams)
    x_end, force_part, tube_part, data_part, nodes = asm["x_end"], asm["force"], asm["tube"], asm["data"], asm["nodes"]
    node_x = [max(float((v / scl[i]).upper()) for i, v in enumerate(nd)) for nd in nodes]
    if not all(v.is_finite() for v in x_end):
        print("the flow bound is not finite: the tube (or a wrong sign) is too large for the comparison bound (exit 1)")
        return 1
    x_end = [x_end[i] / scl[i] for i in range(7)]
    xs = [float(v.upper()) for v in x_end]
    xphi = xs[2] + xs[3]
    ball_ok = 20 * max(node_x) <= XBALL
    res = dict(ustar=U_STAR, panels=len(panels), x_end=dict(zip(NAMES, xs)), xPhi_sum=xphi, xPhi=[xs[2], xs[3]],
               x_start={k: float(v.upper()) for k, v in zip(NAMES, xa_phys)}, x_theta_ray=float(xth_ray.upper()), x_theta_spiral=float(xth_sp.upper()),
               tube_part=[float((v / scl[i]).upper()) for i, v in enumerate(tube_part)], data_part=[float((v / scl[i]).upper()) for i, v in enumerate(data_part)],
               S0=[[[float(Sk[0][i, j].real.mid()), float(Sk[0][i, j].imag.mid())] for j in range(7)] for i in range(7)], scl=[float(v.upper()) for v in scl],
               crude_max_x=max(node_x), xball=XBALL, ball_ok=bool(ball_ok),
               Gam_Phi=float(Gam_Phi.upper()), R_C=float(cst["R_C"].upper()), spiral_c=float(c_sp.mid()), mutate=MUT, sec=time.time() - t0,
               flint="0.9.0")
    rec = 17404.703872465085
    ok = (xphi <= 2 * rec) and ball_ok if DEFAULT_PATH else ball_ok
    # (i) my x at the end bounds the review's true flow row by row (b5_flow_review_flow.json, last row, in V units). At another u*:
    #     --rvflow=<b5_flow_review.py flow --ustar=U --r1=R --json=...> and --rvT=<b5_path_review.py reviewT --ustar=U --r1=R --json=...>, 
    rvflow = OPTS.get("rvflow", "b5_flow_review_flow.json" if DEFAULT_PATH else None)
    if not DEFAULT_PATH:
        res["checked"] = bool(rvflow)
    if not rvflow:
        print("no comparison with the review's numerical flow (give --rvflow and --rvT): unchecked value")
        res["ok"] = bool(ok)
        print(json.dumps(res, indent=1))
        if OPTS.get("json"):
            json.dump(res, open(OPTS["json"], "w"), indent=1)
        if OPTS.get("chain"):
            json.dump(dict(ok=bool(ok), ustar=float(arb(U_STAR).mid()), xPhi=[xs[3], xs[2]], xPhi_sum=xphi, source="b5_path_review.py flow (unchecked)",
                           box=OPTS.get("box", "1.2e-9")), open(OPTS["chain"], "w"), indent=1)
        print(f"x_Phi sum = {xphi:.1f} (unchecked against the review's flow; ball_ok {ball_ok})")
        return 0 if ok else 1
    rv = json.load(open(os.path.join(HERE, rvflow)))
    true_last = rv["true_bound"][-1]
    ust = float(arb(U_STAR).mid())
    true_x = [true_last[i] / (ust if i in (2, 3) else 1) for i in range(7)]
    row_ok = all(xs[i] >= true_x[i] for i in range(7))
    print(f"my x_end against the review's true flow, rows P+1 P-1 F+1 F-1 C0 C2 C-2: min ratio {min(xs[i] / true_x[i] for i in range(7)):.2f} (>= 1: {row_ok})")
    ok = ok and row_ok
    # (ii) my nominal transfer matrix against the review's numerical one (b5_path_review_rvT.json, made by `reviewT`), in V units
    rvt = os.path.join(HERE, OPTS.get("rvT", "b5_path_review_rvT.json"))
    if os.path.exists(rvt) and (DEFAULT_PATH or "rvT" in OPTS):
        Trv = json.load(open(rvt))["T"]
        U0, Ue = 1 / float(arb(Z0).mid()), 1 / ust
        sc_ = [float(v.upper()) for v in scl]
        Dn = [sc_[0], sc_[1], sc_[2] * Ue, sc_[3] * Ue, sc_[4], sc_[5], sc_[6]]
        D0 = [sc_[0], sc_[1], sc_[2] * U0, sc_[3] * U0, sc_[4], sc_[5], sc_[6]]
        dev, mx = 0.0, 0.0
        for i in range(7):
            for j in range(7):
                mine_ij = complex(float(Sk[0][i, j].real.mid()), float(Sk[0][i, j].imag.mid())) * D0[j] / Dn[i]
                dev = max(dev, abs(abs(mine_ij) - abs(complex(*Trv[i][j]))))
                mx = max(mx, abs(complex(*Trv[i][j])))
        print(f"my |T| against the review's numerical |T| (entrywise, relative to the largest entry): {dev / mx:.2e}")
        res["T_dev_vs_review"] = dev / mx
        ok = ok and dev / mx < 3e-3
    res["ok"] = bool(ok)
    print(json.dumps(res, indent=1))
    if OPTS.get("json"):
        json.dump(res, open(OPTS["json"], "w"), indent=1)
    if OPTS.get("chain"):                        # the shape b5_jump.py --flow reads: ok, ustar, xPhi = [x_Phi,-1, x_Phi,+1]
        json.dump(dict(ok=bool(ok), ustar=float(arb(U_STAR).mid()), xPhi=[xs[3], xs[2]], xPhi_sum=xphi, source="b5_path_review.py flow", box=OPTS.get("box", "1.2e-9")),
                  open(OPTS["chain"], "w"), indent=1)
    print(f"x_Phi sum = {xphi:.1f} (record {rec:.1f}; review's true flow 856.2; bar [856, {2 * rec:.0f}]: {ok})")
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------------------------------------
# 11. Checks: AD against differences, my series against lemma S's polynomials, the engine on a planted system
# ----------------------------------------------------------------------------------------------------------------------
def cmd_selfcheck():
    import random
    ctx.prec = SERPREC
    Ys = formal_series(acb(arb(A_STAR)), acb(arb(WF_STAR)), 31)
    ctx.prec = SERPREC
    mod = Model(Ys["w"])
    random.seed(1)
    z = acb("0.007", "0.003")
    Y = [acb(random.uniform(-3, 3), random.uniform(-3, 3)) for _ in range(7)]
    Y[4] = acb(1.0, 0.1)
    F, A = mod.jac(z, Y, acb(0))
    h = arb("1e-100")
    w1 = w2 = 0.0
    for j in range(7):
        Yp, Ym = list(Y), list(Y)
        Yp[j] = Yp[j] + h
        Ym[j] = Ym[j] - h
        Fp, Fm = mod.field(z, Yp), mod.field(z, Ym)
        for i in range(7):
            if abs(A[i][j]).mid() > 1e-30:
                w1 = max(w1, float(abs((Fp[i] - Fm[i]) / (2 * h) - A[i][j]).upper() / abs(A[i][j]).mid()))
    Hs = mod.hess(z, Y, acb(0))
    for k in range(7):
        Yp, Ym = list(Y), list(Y)
        Yp[k] = Yp[k] + h
        Ym[k] = Ym[k] - h
        _, Ap = mod.jac(z, Yp, acb(0))
        _, Am = mod.jac(z, Ym, acb(0))
        for i in range(7):
            for j in range(7):
                a = abs(Hs[i][j][k]).mid()
                if a > 1e-30:
                    w2 = max(w2, float(abs((Ap[i][j] - Am[i][j]) / (2 * h) - Hs[i][j][k]).upper() / a))
    print(f"Jacobian (forward-mode jets) against central differences (step 1e-100, 640 bits): max relative {w1:.1e}")
    print(f"Hessian (nested jets) against differences of the Jacobian: max relative {w2:.1e}")
    ok = w1 < 1e-80 and w2 < 1e-80
    # the series' residual and the generator
    res = series_residual(Ys, 25)
    print(f"series residual over the first 25 orders of the three ODEs: {res:.1e}")
    ok &= res < 1e-100
    G = generator(Ys)
    zz = acb("1e-14")
    Yz = state_at(Ys, zz)
    _, Az = mod.jac(zz, Yz, acb(0))
    dev = max(float(abs((Az[2 + i][2 + j] - (1 / (2 * zz * zz) if i == j else 0)) * zz - G[i][j]).upper()) for i in range(2) for j in range(2))
    lam, V = eig2(G)
    print(f"G = lim z (A_PhiPhi - 1/(2z^2)) = [C1 .] - 3/2 - s: deviation of the Jacobian's value at z = 1e-14: {dev:.1e}; "
          f"eigenvalues {lam[0].mid().str(8)}, {lam[1].mid().str(8)}")
    ok &= dev < 1e-10 and abs(lam[0].real.mid() - 1.7313) < 1e-3
    print("selfcheck:", ok)
    return 0 if ok else 1


def cmd_tube():
    """write lemma S's eta file of this run (ball --ball, r_p --rp, L0 --L0, box 2e-6,1e-6) to --out; never into the repository's stored one"""
    out = OPTS.get("out")
    if not out or os.path.realpath(out) == os.path.realpath(LS_JSON):
        print("tube needs --out=FILE, not the repository's stored lemma S file")
        return 2
    rep, d = lemma_s_make(out)
    print(f"lemma S, r_p = {RP}, ball {BALL}, L0 {OPTS.get('L0')}, box {d['box']}: lip {d['lip']:.5f}, ok {d['ok']}; written to {out}")
    return 0 if d["ok"] else 1


def cmd_series():
    ls, rep = None, None
    ctx.prec = PREC
    rep, out = lemma_s_make()
    ctx.prec = SERPREC
    Ys = formal_series(acb(arb(A_STAR)), acb(arb(WF_STAR)), out["N"])
    ctx.prec = SERPREC
    if MUT == "myseries":
        c = Ys["P"][1]
        cs = [c[k] for k in range(Ys["N"])]
        cs[5] = cs[5] * (1 + acb("0.5"))
        Ys["P"][1] = acb_series(cs)
    bad = tot = 0
    for m in ODD:
        a = rep["P"][m].coeffs()
        for k in range(len(a)):
            tot += 1
            bad += not a[k].overlaps(Ys["P"][m][k])
    for kk in EVEN:
        a = rep["C"][kk].coeffs()
        for k in range(len(a)):
            tot += 1
            bad += not a[k].overlaps(Ys["C"][kk][k])
    Q = {}
    # lemma S's Q = C^-1 (Phi + D P): mine from the series
    mod = Model(Ys["w"])
    ctx.cap = Ys["N"]
    z = acb_series([0, 1])
    Qm = c_inverse(Ys["C"], {m: Ys["Phi"][m] + (1 + mod.s[m]) * Ys["P"][m] for m in ODD})
    for m in ODD:
        a = rep["Q"][m].coeffs()
        for k in range(min(len(a), Ys["N"] - 1)):
            tot += 1
            bad += not a[k].overlaps(Qm[m][k])
    print(f"coefficient balls of lemma S's P, C, Q (N = {out['N']}, box 2e-6) that contain my centre value: {tot - bad} of {tot}")
    print(f"lemma S: contraction {out['lip']:.4f} ok {out['ok']}; eta coefficients (x |z|^k): p {float(arb(int(out['eta']['p+1'][0])) * arb(2) ** out['eta']['p+1'][1]):.3e}"
          f" k = {out['eta']['p+1'][2]}")
    ok = bad == 0 and out["ok"]
    print("series:", ok)
    ctx.prec = PREC
    return 0 if ok else 1


def cmd_planted():
    """the engine against exp(M0 (U_end - U_start)) for a constant 7 x 7 matrix, along the ray and the spiral of the flow path"""
    import random
    random.seed(5)
    ctx.prec = PREC
    scale = 0.02 if MUT is None else 0.02
    M0 = [[acb(random.uniform(-scale, scale), random.uniform(-scale, scale)) for _ in range(7)] for _ in range(7)]
    M0m = acb_mat(7, 7, [M0[i][j] for i in range(7) for j in range(7)])
    sign = -1 if MUT == "sign" else 1

    def builder(piece, sb, tau, zero):
        U, Up = piece.U_Up(sb, tau)
        return [[sign * Up * M0[i][j] + zero * 0 for j in range(7)] for i in range(7)]

    ray, sp = path_pieces()
    pan = panel_chain([ray, sp], [4, 0.1], None, None, None, None, None, builder=builder, builder_disc=builder, Lser=40)
    Sk = chain_products(pan)
    Us = ray.ph * (1 / arb(Z0))
    Ue = 1 / arb(U_STAR)
    ex = (M0m * (Ue - Us)).exp()
    d = Sk[0] - ex
    dev = max(float(abs(d[i, j]).upper()) for i in range(7) for j in range(7))
    mid = max(float(abs(Sk[0][i, j].mid() - ex[i, j].mid())) for i in range(7) for j in range(7))
    size = max(float(abs(ex[i, j]).mid()) for i in range(7) for j in range(7))
    print(f"{len(pan)} panels (ray + spiral); |X| up to {size:.3e}; enclosure of X - exp(M0 dU): {dev:.2e} (centres differ by {mid:.1e}); "
          f"contains the exact value: {all(Sk[0][i, j].overlaps(ex[i, j]) for i in range(7) for j in range(7))}")
    ok = dev < 1e-30 * size and all(Sk[0][i, j].overlaps(ex[i, j]) for i in range(7) for j in range(7))
    # the flow majorant against closed forms. (b) growth, K = +1/2 on the real ray U = t0 - s (exact: the coefficients of the
    # transfer series all have one sign, so int |R| is the true value): |V(end)| = e^{S/2} x0 + 2 g (e^{S/2} - 1) exactly.
    sg = 1 if MUT == "sign" else -1
    S_ = arb(20)
    real = Piece("ray", S_, a=arb(0), t0=500)

    def builder_g(piece, sb, tau, zero):
        U, Up = piece.U_Up(sb, tau)
        return [[(sg * acb(1) / 2) * Up + zero * 0 if i == j else zero * 0 for j in range(7)] for i in range(7)]

    pan_g = panel_chain([real], [2], None, None, None, None, None, builder=builder_g, builder_disc=builder_g, Lser=40)
    Sg = chain_products(pan_g)
    asm_g = assemble_flow(pan_g, Sg, [arb(1)] * 7, [[arb(1)] * 7 for _ in pan_g])
    exact_g = (S_ / 2).exp() * 1 + 2 * ((S_ / 2).exp() - 1)
    mine_g = asm_g["x_end"][0]
    rel_g = float(abs(mine_g / exact_g - 1).upper())
    print(f"(b) growth K = +1/2: engine {float(mine_g.mid()):.12g}, closed form {float(exact_g.mid()):.12g}, relative difference {rel_g:.1e}")
    ok &= rel_g < 1e-10
    # (c) decay K = -U'/2 along the flow's path: the majorant is an upper bound of the exact worst-phase integral (not equal:
    # int |R| uses the coefficients' moduli, which overstate a decaying R by up to e^{|a| h} per panel)
    def builder2(piece, sb, tau, zero):
        U, Up = piece.U_Up(sb, tau)
        return [[(sg * acb(1) / 2) * Up + zero * 0 if i == j else zero * 0 for j in range(7)] for i in range(7)]

    pan2 = panel_chain([ray, sp], [4, 0.01], None, None, None, None, None, builder=builder2, builder_disc=builder2, Lser=40)
    Sk2 = chain_products(pan2)
    asm = assemble_flow(pan2, Sk2, [arb(1)] * 7, [[arb(1)] * 7 for _ in pan2])
    import mpmath
    mpmath.mp.prec = 200
    Ue_ = mpmath.mpf(1) / mpmath.mpf(U_STAR)

    def Ufun(piece, s):
        U, _ = piece.U_Up(arb(str(s)), acb(0))
        return mpmath.mpc(U.real.mid().str(50, radius=False), U.imag.mid().str(50, radius=False))

    total = mpmath.exp(-mpmath.re(Ue_ - Ufun(ray, 0)) / 2)
    for piece in (ray, sp):
        S2 = float(piece.S.mid())
        total += mpmath.quad(lambda s: mpmath.exp(-mpmath.re(Ue_ - Ufun(piece, s)) / 2), mpmath.linspace(0, S2, 80))
    mine = float(asm["x_end"][0].upper())
    print(f"(c) decay K = -U'/2 on the path ({len(pan2)} panels): engine {mine:.6g} >= exact worst-phase integral {float(total):.6g} "
          f"(ratio {mine / float(total):.2f})")
    ok &= mine >= float(total) * (1 - 1e-12) and mine <= 10 * float(total)
    print("planted:", ok)
    return 0 if ok else 1


def cmd_reviewT():
    """run the review's numerical transport (b5_flow_review.run_flow: BDF on cubic splines of the Jacobian, double precision) and
    write its transfer matrix X(u* <- z0) and the forced solution Vf at the end of the path, in V units (8 min the first time)"""
    import numpy as np
    sys.argv[1:] = ["--cache=" + OPTS.get("cache", os.path.join(os.path.expanduser("~"), "rv_grid.npz"))] + \
        [f"--{k}={OPTS[k]}" for k in ("ustar", "r1") if k in OPTS]          # b5_flow_review.run_flow's own options
    import b5_flow_review as R
    res = R.run_flow()
    tl = np.array([res["taus"][-1]])
    T = np.zeros((7, 7), complex)
    for j in range(7):
        T[:, j] = R._eval_col(res, j, tl)[0, :7]
    Vf = R._eval_col(res, 7, tl)[0, :7]
    out = dict(T=[[[float(T[i, j].real), float(T[i, j].imag)] for j in range(7)] for i in range(7)],
               Vf=[[float(v.real), float(v.imag)] for v in Vf], source="b5_flow_review.run_flow, default options")
    json.dump(out, open(OPTS.get("json", os.path.join(HERE, "b5_path_review_rvT.json")), "w"), indent=1)
    print("written")
    return 0


def cmd_collect():
    """collect the controls' logs (each a run of this script with a mutation, its exit code written last as `exit N`) into a json:
    --dir=<folder with ctl_*.log, domain_below.log, series_mut.log, planted_mut.log> --json=b5_path_review_controls.json"""
    d = OPTS["dir"]
    names = {
        "ctl_label_tube": "label --tube=1e12", "ctl_label_dropP": "label --mutate=dropP", "ctl_label_sign": "label --mutate=sign",
        "ctl_flow_tube": "flow --tube=1e12", "ctl_flow_dropP": "flow --mutate=dropP", "ctl_flow_sign": "flow --mutate=sign",
        "domain_below": "domain --below=0.05", "series_mut": "series --mutate=myseries", "planted_mut": "planted --mutate=sign"}
    out = {}
    for f, cmd in names.items():
        lines = open(os.path.join(d, f + ".log")).read().strip().splitlines()
        code = [l for l in lines if l.startswith("exit ")]
        key = [l for l in lines if any(t in l for t in ("eps_flow =", "x_Phi sum", "not finite", "path in D", "series:", "planted:", "(b) growth"))]
        out[cmd] = dict(exit=int(code[-1].split()[1]) if code else None, decisive=(key[-1] if key else lines[-1]).strip()[:230])
    json.dump(out, open(OPTS.get("json", "b5_path_review_controls.json"), "w"), indent=1)
    for k, v in out.items():
        print(k, v["exit"], v["decisive"])
    return 0


if __name__ == "__main__":
    ctx.prec = PREC
    if CMD == "collect":
        sys.exit(cmd_collect())
    if CMD == "reviewT":
        sys.exit(cmd_reviewT())
    if CMD == "selfcheck":
        sys.exit(cmd_selfcheck())
    if CMD == "tube":
        sys.exit(cmd_tube())
    if CMD == "series":
        sys.exit(cmd_series())
    if CMD == "planted":
        sys.exit(cmd_planted())
    if CMD == "label":
        sys.exit(cmd_label())
    if CMD == "domain":
        sys.exit(cmd_domain())
    if CMD == "flow":
        sys.exit(cmd_flow())
