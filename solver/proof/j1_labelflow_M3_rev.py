#!/usr/bin/env python3
"""Second implementation of the label flow of Lemma J1 at M harmonics (review of proof/J1_flow_M3.md section 6, #364).

Written from B5_inner.md 1.1-1.3 (Lemma 2: the inner limit), B_chain.md 2 and 17 and J1_lemma.md, without any import from
j1_labelflow_M3.py, b5_labelflow.py, b5_flow.py, b5_formulas.py, b5_bounds.py, b5_label.py or b5_system.py. The one thing taken from
the repository is lemma S's solution: lemma6_sector_M.lemma_S_M (its series Y_N in (P, Q, C), its weights rho / w_j and exponents
k_j, its ok flags) and the frequency; la.py supplies only exp, log and powers of balls (check_la_sites.py).

What differs from the author's code:
  * the vector field zG0 is written here from Lemma 2 (operators C, Ct, B0 on the odd harmonics) and its Jacobian comes from
    forward-mode differentiation over power series (class Du), not from hand-derived blocks. `model_check` compares the vector
    field with the (P, V, C) system of A_certify.md 4.4 (the system lemma S itself solves) at random complex states, and the
    Jacobian with central differences, and the series Y_N against the equations: all must fail under --mutate (see below);
  * lemma S's tube enters as a ball added to the constant coefficient of the state series, so every Taylor coefficient of the
    secant matrix carries it (pointwise inclusion over the real points of the panel). No Cauchy estimate in the state, no polydisc;
  * the transport on a panel of U = 1/z is the Taylor solution of the adjoint X' = X Z, Z = z^2 A (rows only: the 4 label rows
    are carried), the perturbation of the series tail and of the tube is bounded by variation of constants with the propagator
    norm exp(m sigma) (no X^-1, no lemma Pi): |X - Xbar| <= exp(m s)(exp(eps s) - 1);
  * the products are formed on the 4 x 13 rows in the label variables diag(I, N(z), I).

    python3 j1_labelflow_M3_rev.py check --M=3                       the model against the (P,V,C) system, the Jacobian by differences,
                                                                       the series against the equations (exit 0/1)
    python3 j1_labelflow_M3_rev.py flow --M=3 --ustar=0.00855 --z1=5.042898757493765e-4 [--box=0] [--compare=lf.json] [--json=out.json]
    python3 j1_labelflow_M3_rev.py flow --M=1 --ustar=0.00919681 --z1=0.0005 --rp=0.141 --control=b5_labelflow_path_u0.00919681.json
    --mutate=dropP|stiff|gen   one coupling dropped / the stiff exponent's sign / one entry of G changed by 1 %: with --compare
                               the run must exit 1; --mutate=model (z [C0' Q0] off by 1 %) makes `check` exit 1; --mutate=epsL
                               (the integral of g a tenth) makes `p4` exit 1
    python3 j1_labelflow_M3_rev.py eps --M=3 --z1=5.042898757493765e-4,1e-4    lemma L's Groenwall bound eps_L(z1) (Taylor model at z = 0)
    python3 j1_labelflow_M3_rev.py p4 --M=3 --a=flow_a.json --b=flow_b.json     the change of the label between two starts against that bound
    python3 j1_labelflow_M3_rev.py rho --M=3                                    lemma S's rho over a box and at points of the box

No 80-bit longdouble: arb and float64 only. Exit 0 when the checks pass, 1 when one fails or the run refuses.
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
if MUT not in (None, "dropP", "stiff", "gen", "model", "epsL"):
    print(f"unknown mutation {MUT}")
    sys.exit(2)
M = int(OPTS.get("M", "3"))
from flint import arb, acb, acb_mat, acb_series, acb_poly, ctx  # noqa: E402
from flint import __version__ as FLINT_VERSION  # noqa: E402
import la  # noqa: E402     elementary functions only (exp, log, powers), as check_la_sites.py asks; no flow code

PREC = int(OPTS.get("prec", "192"))
ctx.prec = PREC
ODD = [m for m in range(-M, M + 1) if m % 2]
EVEN = [n for n in range(-(M + 1), M + 2) if n % 2 == 0]
NO, NE = len(ODD), len(EVEN)
NY = 2 * NO + NE
IP, IF, IC = list(range(NO)), list(range(NO, 2 * NO)), list(range(2 * NO, NY))      # rows/columns: P, Phi, C
I_ = acb(0, 1)
HALF = acb(0.5)


def upper(x):
    """arb upper bound of |x| for an arb or acb"""
    if isinstance(x, acb):
        return arb(abs(x).upper())
    return arb(abs(x).upper())


def ball(r):
    """the complex box |Re|, |Im| <= r"""
    r = arb(r.upper())
    return acb(arb(0, r), arb(0, r))


# ======================================================================================================================
# forward-mode differentiation over series (or plain balls): Du = (value, {direction: tangent})
# ======================================================================================================================
class Du:
    __slots__ = ("v", "d")

    def __init__(self, v, d=None):
        self.v, self.d = v, (d if d is not None else {})

    def __add__(self, o):
        if not isinstance(o, Du):
            return Du(self.v + o, self.d)
        d = dict(self.d)
        for k, t in o.d.items():
            d[k] = d[k] + t if k in d else t
        return Du(self.v + o.v, d)

    __radd__ = __add__

    def __neg__(self):
        return Du(-self.v, {k: -t for k, t in self.d.items()})

    def __sub__(self, o):
        if not isinstance(o, Du):
            return Du(self.v - o, self.d)
        d = dict(self.d)
        for k, t in o.d.items():
            d[k] = d[k] - t if k in d else -t
        return Du(self.v - o.v, d)

    def __rsub__(self, o):
        return Du(o - self.v, {k: -t for k, t in self.d.items()})

    def __mul__(self, o):
        if not isinstance(o, Du):
            return Du(self.v * o, {k: t * o for k, t in self.d.items()})
        d = {}
        for k, t in self.d.items():
            d[k] = t * o.v
        for k, t in o.d.items():
            d[k] = d[k] + self.v * t if k in d else self.v * t
        return Du(self.v * o.v, d)

    __rmul__ = __mul__

    def inv(self):
        iv = 1 / self.v
        iv2 = iv * iv
        return Du(iv, {k: -(t * iv2) for k, t in self.d.items()})

    def __truediv__(self, o):
        return self * o.inv()


def conv(X, Y, tgt, zero):
    """[X Y] on the harmonics tgt: sum over a + b = t of X_a Y_b, projected (harmonics outside the dicts are absent = 0)"""
    out = {}
    for t in tgt:
        acc = None
        for a, xa in X.items():
            b = t - a
            if b in Y:
                p = xa * Y[b]
                acc = p if acc is None else acc + p
        out[t] = acc if acc is not None else zero
    return out


def vadd(*vs):
    out = {}
    for k in vs[0]:
        acc = vs[0][k]
        for v in vs[1:]:
            acc = acc + v[k]
        out[k] = acc
    return out


def vscale(c, v):
    return {k: x * c for k, x in v.items()}


def solve_C(C, rhs, zero):
    """q with [C q]_odd = rhs (C: dict on even harmonics, entries Du): Gaussian elimination without pivoting; the operator is
    I + z Ct, so the pivots are invertible series"""
    n = len(ODD)
    A = [[C[a - b] if (a - b) in C else zero for b in ODD] for a in ODD]
    b = [rhs[a] for a in ODD]
    for c in range(n):
        ip = A[c][c].inv()
        for r in range(c + 1, n):
            f = A[r][c] * ip
            for k in range(c, n):
                A[r][k] = A[r][k] - f * A[c][k]
            b[r] = b[r] - f * b[c]
    x = [None] * n
    for r in range(n - 1, -1, -1):
        acc = b[r]
        for k in range(r + 1, n):
            acc = acc - A[r][k] * x[k]
        x[r] = acc * A[r][r].inv()
    return dict(zip(ODD, x))


def vector_field(z, w, P, Phi, Ct, zero, one, ii=I_, half=HALF):
    """F = z G0 (the odd part, B5_inner.md 1.3 Lemma 2, times z) and Crow = C' = [C E0]/2, as functions of the state
    (P, Phi, Ct) with Phi = 2 z P_z, C = 1 + z Ct. Inputs: dicts of Du on ODD (P, Phi) and EVEN (Ct); z a series or ball (Du).
        zG0 = Ct Phi + (z/2) Ct (Ct Phi)  [= (C^2 - I) Phi / (2z)]  +  C (B0 P - D2 Q0) / 2  +  z [C0' Q0]  -  D Phi / 2,
        Q0 = C^-1 (Phi + D P),  B0 X = [[C E0] X],  C0' = [C E0] / 2,  E0 = [P P] / 2,  C X = [C X]_odd = X + z [Ct X]_odd"""
    D = {m: 1 + ii * m * w for m in ODD}
    D2 = {m: 2 + ii * m * w for m in ODD}
    C = {n: z * Ct[n] + (one if n == 0 else zero) for n in EVEN}
    Cop = lambda X: conv(C, X, ODD, zero)
    Ctop = lambda X: conv(Ct, X, ODD, zero)
    E0 = vscale(half, conv(P, P, EVEN, zero))
    CE = conv(C, E0, EVEN, zero)
    Crow = vscale(half, CE)
    B0P = conv(CE, P, ODD, zero)
    DP = {m: P[m] * D[m] for m in ODD}
    Q0 = solve_C(C, vadd(Phi, DP), zero)
    t1a = Ctop(Phi)
    t1 = vadd(t1a, {m: z * x * half for m, x in Ctop(t1a).items()})
    inner = {m: B0P[m] - Q0[m] * D2[m] for m in ODD}
    t2 = vscale(half, Cop(inner))
    t3 = {m: z * x for m, x in conv(vscale(half, CE), Q0, ODD, zero).items()}
    if MUT == "model":                                      # mutation: the z [C0' Q0] term off by 1 %
        t3 = {m: x * (half * 2 - half / 50) for m, x in t3.items()}
    t4 = {m: Phi[m] * D[m] * (-half) for m in ODD}
    F = vadd(t1, t2, t3, t4)
    return F, Crow


def seeds(P, Phi, Ct, zero1):
    """tangent seeds in the order P (NO), Phi (NO), Ct (NE): each input gets a unit tangent in its own direction"""
    Pd = {m: Du(P[m], {i: zero1}) for i, m in enumerate(ODD)}
    Fd = {m: Du(Phi[m], {NO + i: zero1}) for i, m in enumerate(ODD)}
    Cd = {n: Du(Ct[n], {2 * NO + i: zero1}) for i, n in enumerate(EVEN)}
    return Pd, Fd, Cd


# ======================================================================================================================
# check 1: the vector field against the (P, V, C) system of A_certify.md 4.4, at random complex states (mpmath, 40 digits)
# ======================================================================================================================
def mp_reference(z, w, P, Phi, C):
    """d/dz of (P, Phi, C) from A_certify 4.4: P' = W/(2z), C' = [C E]/2, V' = V/(2z^2) + ([(C-1)Q] + [(C-1)W])/(2z^2)
    + (-(2+s)Q - (1+s)W + [[C E] P])/(2z), Q = V + (1+s) P, W = Phi = V + [(C-1)Q]; Phi' = W' by the product rule"""
    import mpmath as mp
    s = {m: 1j * m * w for m in ODD}
    D = {m: 1 + s[m] for m in ODD}
    D2 = {m: 2 + s[m] for m in ODD}

    def cv(X, Y, tgt):
        return {t: sum((X[a] * Y[t - a] for a in X if (t - a) in Y), mp.mpc(0)) for t in tgt}

    Cm1 = dict(C)
    Cm1[0] = C[0] - 1
    # V = Cop^-1 (W - [(C-1) D P])
    DP = {m: D[m] * P[m] for m in ODD}
    rhs = {m: Phi[m] - x for m, x in cv(Cm1, DP, ODD).items()}
    A = mp.matrix(NO, NO)
    for i, a in enumerate(ODD):
        for j, b in enumerate(ODD):
            A[i, j] = C.get(a - b, mp.mpc(0))
    sol = mp.lu_solve(A, mp.matrix([rhs[m] for m in ODD]))
    V = {m: sol[i] for i, m in enumerate(ODD)}
    Q = {m: V[m] + DP[m] for m in ODD}
    E = {k: v / 2 for k, v in cv(P, P, EVEN).items()}
    CE = cv(C, E, EVEN)
    Cp = {k: v / 2 for k, v in CE.items()}
    CQ1 = cv(Cm1, Q, ODD)
    CW1 = cv(Cm1, Phi, ODD)
    CEP = cv(CE, P, ODD)
    Vp = {m: V[m] / (2 * z * z) + (CQ1[m] + CW1[m]) / (2 * z * z) + (-D2[m] * Q[m] - D[m] * Phi[m] + CEP[m]) / (2 * z) for m in ODD}
    Pp = {m: Phi[m] / (2 * z) for m in ODD}
    Qp = {m: Vp[m] + D[m] * Pp[m] for m in ODD}
    t1 = cv(C, Vp, ODD)                        # [C V'] = V' + [(C-1) V']
    t2 = cv(Cp, Q, ODD)
    t3 = cv(Cm1, {m: D[m] * Pp[m] for m in ODD}, ODD)
    Phip = {m: t1[m] + t2[m] + t3[m] for m in ODD}
    return Pp, Phip, Cp


def mine_mp(z, w, P, Phi, C):
    """the same derivatives from vector_field (Du over mpc)"""
    import mpmath as mp
    zero, one = Du(mp.mpc(0)), Du(mp.mpc(1))
    Ct = {n: (C[n] - (1 if n == 0 else 0)) / z for n in EVEN}
    Pd = {m: Du(P[m]) for m in ODD}
    Fd = {m: Du(Phi[m]) for m in ODD}
    Cd = {n: Du(Ct[n]) for n in EVEN}
    F, Crow = vector_field(Du(z), w, Pd, Fd, Cd, zero, one, ii=mp.mpc(0, 1), half=mp.mpf(1) / 2)
    Pp = {m: Phi[m] / (2 * z) for m in ODD}
    Phip = {m: Phi[m] / (2 * z * z) + F[m].v / z for m in ODD}
    Cp = {n: Crow[n].v for n in EVEN}
    return Pp, Phip, Cp


def check_model(nsamp=3):
    import mpmath as mp
    import random
    mp.mp.dps = 40
    random.seed(7)
    worst = 0.0
    for _ in range(nsamp):
        rc = lambda sc: mp.mpc(random.uniform(-1, 1) * sc, random.uniform(-1, 1) * sc)
        w = mp.mpf("2.96977670855")
        z = mp.mpc(random.uniform(0.002, 0.01), random.uniform(-0.002, 0.002))
        P = {m: rc(2) for m in ODD}
        Phi = {m: z * rc(2) for m in ODD}
        C = {n: (1 if n == 0 else 0) + z * rc(2) for n in EVEN}
        a = mp_reference(z, w, P, Phi, C)
        b = mine_mp(z, w, P, Phi, C)
        for i in range(3):
            for k in a[i]:
                worst = max(worst, float(abs(a[i][k] - b[i][k]) / (1 + abs(a[i][k]))))
    return worst


# ======================================================================================================================
# lemma S's solution
# ======================================================================================================================
def lemma_S(rp, box, tube="centre", tubefac="1"):
    """lemma S's solution: Y_N (ball coefficients over the box) and the tube. tube = 'box': the tube lemma S proves over the box (rho 2.2e19
    at +-1e-9: the weighted residual of the series is a ball of radius ~2e28 x box, since the order-N residual is nearly 0 only at the
    zero); tube = 'centre': rho, weights, exponents of lemma S at the box centre (the zero) times tubefac (what j1_labelflow_M3.py
    does over a box, without saying so in the note), a convention, not a proof over the box"""
    import lemma6_sector_M as L6
    import fixed_point_M as FPM
    if "x" in OPTS:                                   # --x=A,wf,B3,C3: another centre of the box (decimal strings), as lemma6_sector_M.py --x
        FPM.ZEROS[M] = OPTS["x"].split(",")
    ctx.prec = 320
    out = L6.lemma_S_M(M, rp, 12, box=box, verbose=False)
    ok = bool(out["ok"]) and bool(out.get("centre_ok", True))
    sa = out["sa"]
    S = dict(ok=ok, w=acb(sa.w), P=out["P"], Q=out["Q"], C=out["C"], rho=out["rho"], wts=out["wts"], comps=out["comps"], kw=out["kw"],
             N=out["N"], R=out["R"], rp=rp, lip=out["lip"], tube=("box" if box in ("0", None) else tube), tubefac=tubefac)
    assert sa.odd == ODD and sa.even == EVEN
    if box not in ("0", None) and tube == "centre":
        c0 = L6.lemma_S_M(M, rp, 12, box="0", verbose=False)
        S["ok"] = ok and bool(c0["ok"]) and bool(c0.get("centre_ok", True))
        S["rho"] = c0["rho"] * arb(tubefac)
        S["wts"], S["comps"], S["kw"] = c0["wts"], c0["comps"], c0["kw"]
    ctx.prec = PREC
    return S


def tube_radii(S, zt):
    """|eta_j(z)| <= rho / w_j z^k_j on the real points z <= zt (lemma S on D, |z| <= R); as arb upper bounds"""
    zt = arb(zt.upper())
    return {cp: arb((S["rho"] / arb(S["wts"][i]) * la.pow_arb(zt, arb(S["kw"][cp]))).upper()) for i, cp in enumerate(S["comps"])}


def poly_at(poly, z, zero):
    """Horner of an acb_poly (coefficients) at z (a series, a ball or a Du): the polynomial Y_N"""
    cs = poly.coeffs()
    acc = zero + cs[-1]
    for c in reversed(cs[:-1]):
        acc = acc * z + c
    return acc


def state_from_S(S, z, iz, zt, notube=False, poly=None):
    """P, Phi, Ct (plain objects: series or balls) of lemma S's state at z (series in sigma, or a ball): Y_N + the tube as a ball in the
    constant coefficient. Y_N = (P_N, Q_N, C_N); V = Q - D P; Phi = V + z [Ct Q]; Ct = (C - 1)/z (as z^-1 times a polynomial with exact
    zero constant term). zt: the largest real z the tube is read at; iz = 1/z (a series or a ball). Returns dict(P, Phi, Ct) over ODD, ODD, EVEN"""
    w = S["w"]
    zero = z * 0
    tr = tube_radii(S, zt)
    if notube:
        tr = {k: arb(0) for k in tr}
    D = {m: 1 + I_ * m * w for m in ODD}
    P, Vv, Cm1 = {}, {}, {}
    for m in ODD:
        Pn = poly_at(S["P"][m], z, zero)
        Qn = poly_at(S["Q"][m], z, zero)
        Vn = Qn - Pn * D[m]
        P[m] = Pn + ball(tr[("p", m)])
        Vv[m] = Vn + ball(tr[("v", m)])
    Ct = {}
    for n in EVEN:
        Cn = poly_at(S["C"][n], z, zero)
        Cm1[n] = Cn - (1 if n == 0 else 0)
        Ct[n] = Cm1[n] * iz + ball(arb((tr[("c", n)] / arb(zt.upper())).upper()))      # C - 1 = O(z): |eta_c| / z <= rad(zt) / zt
    Q = {m: Vv[m] + P[m] * D[m] for m in ODD}
    # Phi = V + [(C - 1) Q] = V + z [Ct Q]
    Phi = {}
    for t in ODD:
        acc = zero
        for a in EVEN:
            b = t - a
            if b in Q:
                acc = acc + Ct[a] * Q[b]
        Phi[t] = Vv[t] + z * acc
    if poly is not None:                               # the polydisc of radius poly in (P, Phi/z, Ct)
        rr = ball(arb(poly))
        P = {m: x + rr for m, x in P.items()}
        Ct = {n: x + rr for n, x in Ct.items()}
        Phi = {m: x + z * rr for m, x in Phi.items()}
    return dict(P=P, Phi=Phi, Ct=Ct, Q=Q)


def check_series(S, zpt="0.004"):
    """the polynomial Y_N against the equations at a real point: P' - Phi/(2z), Phi' - Phi/(2z^2) - F/z, C' - Crow (the residual of
    the truncated series; ~ z^(N-1)). With the tube off. Uses Du with no tangents and ball z; derivatives of the polynomials exactly."""
    ctx.prec = PREC
    z = acb(arb(zpt))
    zero1 = acb(0)
    w = S["w"]
    D = {m: 1 + I_ * m * w for m in ODD}
    P = {m: S["P"][m](z) for m in ODD}
    Q = {m: S["Q"][m](z) for m in ODD}
    Cn = {n: S["C"][n](z) for n in EVEN}
    dP = {m: S["P"][m].derivative()(z) for m in ODD}
    dC = {n: S["C"][n].derivative()(z) for n in EVEN}
    dQ = {m: S["Q"][m].derivative()(z) for m in ODD}
    V = {m: Q[m] - D[m] * P[m] for m in ODD}
    Ct = {n: (Cn[n] - (1 if n == 0 else 0)) / z for n in EVEN}
    Phi = {}
    for t in ODD:
        acc = acb(0)
        for a in EVEN:
            b = t - a
            if b in Q:
                acc = acc + (Cn[a] - (1 if a == 0 else 0)) * Q[b]
        Phi[t] = V[m] if False else V[t] + acc
    # Phi' by the product rule from the polynomial derivatives
    dV = {m: dQ[m] - D[m] * dP[m] for m in ODD}
    dPhi = {}
    for t in ODD:
        acc = acb(0)
        for a in EVEN:
            b = t - a
            if b in Q:
                acc = acc + dC[a] * Q[b] + (Cn[a] - (1 if a == 0 else 0)) * dQ[b]
        dPhi[t] = dV[t] + acc
    Zr, One = Du(zero1), Du(acb(1))
    F, Crow = vector_field(Du(z), w, {m: Du(P[m]) for m in ODD}, {m: Du(Phi[m]) for m in ODD}, {n: Du(Ct[n]) for n in EVEN}, Zr, One)
    r1 = max(float(upper(dP[m] - Phi[m] / (2 * z))) for m in ODD)
    r2 = max(float(upper(dPhi[m] - Phi[m] / (2 * z * z) - F[m].v / z)) for m in ODD)
    r3 = max(float(upper(dC[n] - Crow[n].v)) for n in EVEN)
    return r1, r2, r3


def check_jacobian(S, zpt="0.004", hh="1e-30"):
    """the forward-mode tangents of vector_field against central differences (step 1e-30 at 192 bits) in every one of the NY directions, at
    a real point with Y_N (no tube); returns the largest entry difference"""
    ctx.prec = PREC
    z = acb(arb(zpt))
    st = state_from_S(S, z, 1 / z, arb(zpt), notube=True)
    zero, one = acb(0), acb(1)
    w = S["w"]
    base = {**{("P", m): st["P"][m] for m in ODD}, **{("F", m): st["Phi"][m] for m in ODD}, **{("C", n): st["Ct"][n] for n in EVEN}}
    keys = list(base)

    def run(vals, tang):
        Pd = {m: Du(vals[("P", m)], {i: one} if tang else {}) for i, m in enumerate(ODD)}
        Fd = {m: Du(vals[("F", m)], {NO + i: one} if tang else {}) for i, m in enumerate(ODD)}
        Cd = {n: Du(vals[("C", n)], {2 * NO + i: one} if tang else {}) for i, n in enumerate(EVEN)}
        F, Crow = vector_field(Du(z), w, Pd, Fd, Cd, Du(zero), Du(one))
        return F, Crow

    F0, C0 = run(base, True)
    h = acb(arb(hh))
    worst = 0.0
    for idx, key in enumerate(keys):
        vp, vm = dict(base), dict(base)
        vp[key] = base[key] + h
        vm[key] = base[key] - h
        Fp, Cp = run(vp, False)
        Fm, Cm = run(vm, False)
        for a in ODD:
            d = (Fp[a].v - Fm[a].v) / (2 * h)
            worst = max(worst, float(upper(d - F0[a].d.get(idx, zero))))
        for n in EVEN:
            d = (Cp[n].v - Cm[n].v) / (2 * h)
            worst = max(worst, float(upper(d - C0[n].d.get(idx, zero))))
    return worst


def cmd_check():
    ok = True
    e = check_model()
    print(f"model vs (P,V,C) system of A_certify 4.4 at random complex states (mpmath 40 digits): largest relative difference {e:.2e}")
    ok &= e < 1e-30
    S = lemma_S(OPTS.get("rp", "0.110" if M == 3 else "0.141"), "0")
    print(f"lemma S (M = {M}, r_p = {S['rp']}): ok {S['ok']}, N = {S['N']}")
    for zpt in ("0.002", "0.004", "0.0085"):
        r1, r2, r3 = check_series(S, zpt)
        print(f"series Y_N against the equations at z = {zpt}: residuals P {r1:.1e}, Phi {r2:.1e}, C {r3:.1e}")
        ok &= max(r1, r2, r3) < 1e-20
    jw = check_jacobian(S)
    print(f"Jacobian by forward differentiation against central differences (h = 1e-30), all {NY} directions: largest entry difference {jw:.2e}")
    ok &= jw < 1e-20
    print("checks: PASS" if ok else "checks: FAIL")
    return 0 if ok else 1


# ======================================================================================================================
# the scaled secant system on a panel of U = 1/z:  X' = X Z,  Z = z^2 A  (phi = e^{1/(2z)} psi, d/dU = -z^2 d/dz)
# ======================================================================================================================
def assemble_Z(z, F, Crow, zero):
    """NY x NY (rows/columns P, Phi, C) of Z = z^2 A in T-values (series or balls):
    Z_PP = -1/2, Z_P,Phi = z/2, Z_Phi,P = z J_P, Z_Phi,Phi = z J_F, Z_Phi,C = z J_C = dF/dCt, Z_C,P = z^2 K_P, Z_C,C = -1/2 + z^2 K_C
    with z^2 K_C = z dCrow/dCt. J = dF/d(P, Phi, C); the columns of C are those of Ct = (C - 1)/z divided by z"""
    tg = lambda x, k: x.d.get(k, zero)
    Z = [[zero for _ in range(NY)] for _ in range(NY)]
    half = acb(0.5)
    stiff = (-1 if MUT != "stiff" else 1) * half
    for i in range(NO):
        Z[i][i] = zero + stiff
        if MUT != "dropP":
            Z[i][NO + i] = z * half
    for i, m in enumerate(ODD):
        for j in range(NO):
            Z[NO + i][j] = z * tg(F[m], j)
            Z[NO + i][NO + j] = z * tg(F[m], NO + j)
        for j in range(NE):
            Z[NO + i][2 * NO + j] = tg(F[m], 2 * NO + j)
    for i, n in enumerate(EVEN):
        for j in range(NO):
            Z[2 * NO + i][j] = z * z * tg(Crow[n], j)
        for j in range(NE):
            Z[2 * NO + i][2 * NO + j] = z * tg(Crow[n], 2 * NO + j) + (stiff if i == j else zero)
    return Z


def eval_Z(S, z, iz, zt, notube=False, poly=None):
    zero = z * 0
    unit = zero + 1
    st = state_from_S(S, z, iz, zt, notube=notube, poly=poly)
    Pd = {m: Du(st["P"][m], {i: unit}) for i, m in enumerate(ODD)}
    Fd = {m: Du(st["Phi"][m], {NO + i: unit}) for i, m in enumerate(ODD)}
    Cd = {n: Du(st["Ct"][n], {2 * NO + i: unit}) for i, n in enumerate(EVEN)}
    F, Crow = vector_field(Du(z), S["w"], Pd, Fd, Cd, Du(zero), Du(unit))
    return assemble_Z(z, F, Crow, zero)


def mid_of(x):
    return acb(x.real.mid(), x.imag.mid())


def coef_list(s, L):
    cs = s.coeffs() if isinstance(s, acb_series) else [s]
    return [cs[m] if m < len(cs) else acb(0) for m in range(L)]


def mat_from(rows):
    return acb_mat([[x for x in r] for r in rows])


def inf_norm_up(Mx):
    """upper bound of the row-sum norm of an acb_mat (entries by modulus)"""
    best = arb(0)
    for i in range(Mx.nrows()):
        acc = arb(0)
        for j in range(Mx.ncols()):
            acc = acc + upper(Mx[i, j])
        if acc > best:
            best = acc
    return arb(best.upper())


def psi_blocks(lam, V, Vi, z):
    """Psi(z) = diag(I, N(z), I) and Psi(z)^-1 = diag(I, V z^Lambda, I) as NY x NY, N = z^-Lambda V^-1; z an arb ball > 0"""
    lz = la.log(z)
    Dm, Dp = acb_mat(NO, NO), acb_mat(NO, NO)
    for j in range(NO):
        Dm[j, j] = la.cexp(-lam[j] * lz)
        Dp[j, j] = la.cexp(lam[j] * lz)
    Nz, Vz = Dm * Vi, V * Dp
    A, B = acb_mat(NY, NY), acb_mat(NY, NY)
    for i in range(NY):
        A[i, i] = acb(1)
        B[i, i] = acb(1)
    for i in range(NO):
        for j in range(NO):
            A[NO + i, NO + j] = Nz[i, j]
            B[NO + i, NO + j] = Vz[i, j]
    return A, B


def abs_sums(Mx, axis):
    """arb upper bounds of the sums of |entries| over rows (axis 1) or columns (axis 0)"""
    n, m = Mx.nrows(), Mx.ncols()
    if axis == 1:
        return [arb(sum((upper(Mx[i, j]) for j in range(m)), arb(0)).upper()) for i in range(n)]
    return [arb(sum((upper(Mx[i, j]) for i in range(n)), arb(0)).upper()) for j in range(m)]


class Panel:
    """the Taylor transfer of one panel [U_e, U_e + h] of U: X(sigma) with X' = X Z, enclosed (entrywise radius beta(sigma)) for the
    true secant matrix (lemma S's tube included) at every real sigma in [0, h]"""

    def __init__(self, S, Ue, h, vl, Lser=None, rc_fac=4, kcap=400):
        ctx.prec = PREC
        self.Ue, self.h = Ue, h
        hb = arb(h.upper())
        Rc = rc_fac * hb
        if not Ue - arb(2) * Rc > 0:
            raise RuntimeError("the series disc reaches U = 0")
        # series length: tail (h/Rc)^L / (1 - h/Rc) below 1e-34 (relative to the sup of Z on the disc)
        L = Lser or int(math.ceil(34 * float(la.log(arb(10)).mid()) / float(la.log(arb(rc_fac)).mid()))) + 2
        ctx.cap = L
        ue = acb(Ue)
        sig = acb_series([ue, acb(1)])
        z = sig.inv()
        zt = arb((1 / (Ue - arb(2) * Rc)).upper())
        # the secant matrix without the tube: the parameter box (and the rounding) stay in the balls of the coefficients, constant in
        # sigma; the tube and the series tail are the perturbation E(sigma), bounded entrywise
        Zs = eval_Z(S, z, sig, zt, notube=True)
        sb = acb(arb(0, Rc), arb(0, Rc))
        Zb = eval_Z(S, 1 / (ue + sb), ue + sb, zt, notube=True)
        sr = acb(arb(hb / 2, hb / 2))                   # the real segment [0, h] of sigma as a ball
        rY = arb(OPTS.get("rY", "0.05"))
        Zp = eval_Z(S, 1 / (ue + sr), ue + sr, zt, notube=True, poly=rY)
        stp = state_from_S(S, 1 / (ue + sr), ue + sr, zt, notube=True)   # (zt only names the tube, off here)
        ztr = arb((1 / Ue).upper())                     # the tube is read at the real points of the panel: z <= 1/U_e
        tr = tube_radii(S, ztr)
        w_ = S["w"]
        Dmax = max((upper(1 + I_ * m * w_) for m in ODD), key=lambda x: float(x))
        ep = max((tr[("p", m)] for m in ODD), key=float)
        ev = max((tr[("v", m)] for m in ODD), key=float)
        ect = max((arb((tr[("c", n)] / ztr).upper()) for n in EVEN), key=float)
        Qsum = arb(sum((upper(stp["Q"][m]) for m in ODD), arb(0)).upper())
        Csum = arb(sum((upper(stp["Ct"][n]) for n in EVEN), arb(0)).upper())
        e_pt = ev / ztr + Qsum * ect + Csum * (ev + Dmax * ep) + (NE * ect) * (ev + Dmax * ep)
        esum = arb((NO * ep + NO * e_pt + NE * ect).upper())              # sum of the tube's sizes in (P, Phi/z, Ct)
        self.L = L
        h_pow = [arb(1)]
        for m in range(1, L + 1):
            h_pow.append(arb((h_pow[-1] * hb).upper()))
        qt = arb((hb / Rc).upper())
        tailfac = arb((la.pow_arb(qt, arb(L)) / (1 - qt)).upper())
        Zc = [acb_mat(NY, NY) for _ in range(L)]
        eps = [[arb(0) for _ in range(NY)] for _ in range(NY)]
        for i in range(NY):
            for j in range(NY):
                cl = coef_list(Zs[i][j], L)
                for m in range(L):
                    Zc[m][i, j] = cl[m]
                tube_ij = upper(Zp[i][j]) * esum / rY                 # Cauchy in the state: |dZ/dY_k| <= M / rY
                eps[i][j] = arb((upper(Zb[i][j]) * tailfac + tube_ij).upper())
        self.eps1 = arb(max((sum((eps[i][j] for j in range(NY)), arb(0)) for i in range(NY)), key=lambda x: float(x.upper())).upper())
        beta = [inf_norm_up(Zc[m]) for m in range(L)]
        self.mnorm = arb(sum((beta[m] * h_pow[m] for m in range(L)), arb(0)).upper())
        Htot = sum((beta[m] * h_pow[m] * hb / (m + 1) for m in range(L)), arb(0))
        X = [acb_mat(NY, NY)]
        for i in range(NY):
            X[0][i, i] = acb(1)
        psi = [arb(1)]
        K = 0
        while True:
            k = K
            acc = acb_mat(NY, NY)
            pacc = arb(0)
            for m in range(0, min(k, L - 1) + 1):
                acc = acc + X[k - m] * Zc[m]
                pacc = pacc + psi[k - m] * beta[m]
            X.append(acc * acb(arb(1) / (k + 1)))
            psi.append(pacc / (k + 1))
            K += 1
            if K >= 6:
                part = sum((psi[j] * h_pow[j] if j < len(h_pow) else psi[j] * la.pow_arb(hb, arb(j)) for j in range(K + 1)), arb(0))
                tail = la.exp(Htot) - part
                if tail < arb("1e-30") or K > kcap:
                    break
        if not tail < arb("1e-20"):
            raise RuntimeError(f"Taylor solution of a panel did not converge (K = {K}, int|Z| = {float(Htot.upper()):.3g})")
        self.X, self.K, self.tailK = X, K, arb(tail.upper())
        self.vl = vl
        self.Zc = Zc
        self.Zb_max = max(float(upper(Zb[i][j])) for i in range(NY) for j in range(NY))

    def beta(self, sb):
        """entrywise radius of X(sigma) - Xbar_K(sigma), sigma <= sb: the Taylor tail, and the variation of constants bound
        |X - Xbar| <= exp(m s)(exp(eps1 s) - 1) (Duhamel with the propagator of Z-bar, |propagator| <= exp(m (s - t)), and |X(t)| <= exp((m + eps1) t))"""
        sb = arb(sb.upper())
        return arb((self.tailK + la.exp(self.mnorm * sb) * (la.exp(self.eps1 * sb) - 1)).upper())

    def poly(self, sig):
        acc = self.X[self.K]
        for k in range(self.K - 1, -1, -1):
            acc = acc * acb(sig) + self.X[k]
        return acc

    def label_transfer(self, sig, sup_sigma):
        """T^(sigma) = Psi(U_e) X(sigma) Psi(U_e + sigma)^-1 for sigma an arb (a ball inside [0, h] for a piece, or the point h),
        radius added; the label frame"""
        lam, V, Vi = self.vl
        Ue = self.Ue
        Pe, _ = psi_blocks(lam, V, Vi, 1 / Ue)
        _, Pi_s = psi_blocks(lam, V, Vi, 1 / (Ue + sig))
        Xm = self.poly(sig)
        T = Pe * Xm * Pi_s
        b = self.beta(sup_sigma)
        ri = abs_sums(Pe, 1)
        cj = abs_sums(Pi_s, 0)
        for i in range(NY):
            for j in range(NY):
                T[i, j] = T[i, j] + ball(ri[i] * cj[j] * b)
        return T


# ======================================================================================================================
# the transport generator G = J_F(0) and its eigen frame
# ======================================================================================================================
def generator(S):
    """G = dF/dPhi at z = 0 (forward differentiation of the vector field, state Y_N(0): Phi = 0, Ct = C_N'(0)), and the closed form
    [Ct(0) .] - (3/2 + s) (B_chain 2.1) from the series coefficients of C_N; returns both"""
    ctx.prec = PREC
    zero, one = acb(0), acb(1)
    w = S["w"]
    P = {m: S["P"][m].coeffs()[0] for m in ODD}
    Ct0 = {n: (S["C"][n].coeffs()[1] if len(S["C"][n].coeffs()) > 1 else acb(0)) for n in EVEN}
    Pd = {m: Du(P[m], {i: one}) for i, m in enumerate(ODD)}
    Fd = {m: Du(zero, {NO + i: one}) for i, m in enumerate(ODD)}
    Cd = {n: Du(Ct0[n], {2 * NO + i: one}) for i, n in enumerate(EVEN)}
    F, _ = vector_field(Du(zero), w, Pd, Fd, Cd, Du(zero), Du(one))
    G = acb_mat(NO, NO)
    Gf = acb_mat(NO, NO)
    for i, a in enumerate(ODD):
        for j, b in enumerate(ODD):
            G[i, j] = F[a].d.get(NO + j, zero)
            Gf[i, j] = (Ct0.get(a - b, zero)) - ((acb(3) / 2 + I_ * a * w) if a == b else zero)
    return G, Gf


def eigen_frame(G):
    """G = V Lambda V^-1 by acb_mat.eig (Rump: eigenvalues must be isolated), columns by decreasing real part and of unit 2-norm"""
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
    gap = min((upper(lam[i] - lam[j]) if False else abs(lam[i] - lam[j]).lower() for i in range(NO) for j in range(i)), key=float)
    if not gap > 0:
        raise RuntimeError("the eigenvalues of the generator are not separated")
    return lam, V, V.inv(), gap


# ======================================================================================================================
# the flow
# ======================================================================================================================
def make_edges(Ua, Uu, hmax, ratio):
    """panel edges in U from Uu = 1/u* up to Ua = 1/z1: h = min(hmax, ratio * U_e)"""
    edges = [Uu]
    while float(edges[-1].mid()) + 1e-12 < float(Ua.mid()):
        he = min(float(hmax), float(ratio) * float(edges[-1].lower()))
        he = float(arb(he).mid())
        nxt = edges[-1] + arb(he)
        if float(nxt.mid()) >= float(Ua.mid()) - 1e-9:
            nxt = Ua
        edges.append(nxt)
    return edges


def cmd_flow():
    t00 = time.time()
    rp = OPTS.get("rp", "0.110" if M == 3 else "0.141")
    box = OPTS.get("box", "0")
    ustar = OPTS.get("ustar", "0.0045")
    z1s = OPTS.get("z1", "5.042898757493765e-4")
    hmax = float(OPTS.get("h", "1"))
    ratio = float(OPTS.get("ratio", "0.125"))
    piece = float(OPTS.get("piece", "0.25"))
    ctx.prec = PREC
    S = lemma_S(rp, box, OPTS.get("tube", "centre"), OPTS.get("tubefac", "1"))
    print(f"lemma S: ok {S['ok']}, tube = {S['tube']} (rho {S['rho'].str(4)}, factor {S['tubefac']}), box {box}")
    if not S["ok"]:
        print("FAIL: lemma S does not close")
        return 1
    ustar_a, z1a = arb(ustar), arb(z1s)
    Uu, U1 = 1 / ustar_a, 1 / z1a
    U0 = arb(2).sqrt() / (arb(rp) ** 2)
    if not Uu > U0:
        print("FAIL: u* is outside lemma S's domain on the real axis")
        return 1
    G, Gf = generator(S)
    dG = max(float(upper(G[i, j] - Gf[i, j])) for i in range(NO) for j in range(NO))
    print(f"generator: AD at z = 0 against the closed form [Ct(0).] - (3/2 + s): largest difference {dG:.2e}")
    if MUT == "gen":
        G[0, 1] = G[0, 1] * acb(1.01)
    lam, V, Vi, gap = eigen_frame(G)
    print("eigenvalues: " + ", ".join(f"{float(l.real.mid()):.4f}{float(l.imag.mid()):+.4f}i" for l in lam) + f"; least gap {float(gap.lower()):.3f}")
    # the panels' product is formed in the frame of the midpoints of V and Lambda (exact numbers): over a parameter box the balls of V and
    # Lambda would be multiplied in at every panel and wrap; the true frame enters only at the two ends (true_maps)
    lam_c = [mid_of(l) for l in lam]
    Vc = acb_mat([[mid_of(V[i, j]) for j in range(NO)] for i in range(NO)])
    Vic = Vc.inv()
    vl = (lam_c, Vc, Vic)

    def true_maps(zb):
        lz = la.log(zb)
        Dt_m, Dt_p, Dc_m, Dc_p = acb_mat(NO, NO), acb_mat(NO, NO), acb_mat(NO, NO), acb_mat(NO, NO)
        for j in range(NO):
            Dt_m[j, j], Dt_p[j, j] = la.cexp(-lam[j] * lz), la.cexp(lam[j] * lz)
            Dc_m[j, j], Dc_p[j, j] = la.cexp(-lam_c[j] * lz), la.cexp(lam_c[j] * lz)
        return (Dt_m * Vi) * Vc * Dc_p, (Dc_m * Vic) * V * Dt_p      # A(z) = N(z) V_c z^Lc,  B(z) = N_c(z) V z^L

    def to_true(Rrows, A_u, B_s):
        """rows Phi of Psi(u*) T Psi(s)^-1 in the true frame from those in the midpoint frame"""
        out = acb_mat(NO, NY)
        Rp = acb_mat([[Rrows[i, j] for j in IP] for i in range(NO)])
        Rf = acb_mat([[Rrows[i, j] for j in IF] for i in range(NO)])
        Rc = acb_mat([[Rrows[i, j] for j in IC] for i in range(NO)])
        Rp, Rf, Rc = A_u * Rp, A_u * Rf * B_s, A_u * Rc
        for i in range(NO):
            for j in range(NO):
                out[i, j] = Rp[i, j]
                out[i, NO + j] = Rf[i, j]
            for j in range(NE):
                out[i, 2 * NO + j] = Rc[i, j]
        return out

    A_u, _ = true_maps(ustar_a)
    edges = make_edges(U1, Uu, hmax, ratio)
    print(f"{len(edges) - 1} panels from U = {float(Uu.mid()):.2f} to {float(U1.mid()):.2f} (h <= {hmax}, ratio {ratio})", flush=True)
    R = acb_mat(NO, NY)
    for i in range(NO):
        R[i, NO + i] = acb(1)
    sup = dict(Theta=arb(0), Xi=arb(0), wP=arb(0))
    argsup = dict(Theta=None, Xi=None, wP=None)
    stats = dict(K=0, eps1=arb(0), beta=arb(0), maxrad=arb(0))
    npc = 0
    theta_tail = []
    for kk in range(len(edges) - 1):
        Ue = edges[kk]
        h = edges[kk + 1] - Ue
        pn = Panel(S, Ue, h, vl)
        stats["K"] = max(stats["K"], pn.K)
        stats["eps1"] = max(stats["eps1"], pn.eps1, key=float)
        pc = float(OPTS.get("piece_far", piece)) if float(Ue.mid()) > float(OPTS.get("U_far", "1e9")) else piece
        npcs = max(1, int(math.ceil(float(h.upper()) / pc)))
        for q in range(npcs):
            sa, sb = h * q / npcs, h * (q + 1) / npcs
            sig = arb(((sa + sb) / 2).mid(), ((sb - sa) / 2).upper() + ((sa + sb) / 2).rad())
            T = pn.label_transfer(sig, sb)
            sball = 1 / (Ue + sig)
            _, B_s = true_maps(sball)
            Rs = to_true(R * T, A_u, B_s)
            for key, cols in (("Theta", IF), ("Xi", IC), ("wP", IP)):
                sub = acb_mat([[Rs[i, j] for j in cols] for i in range(NO)])
                nv = inf_norm_up(sub)
                if key == "Theta" and "dump_tail" in OPTS and float(Ue.mid()) > float(OPTS["dump_tail"]):
                    subm = acb_mat([[mid_of(sub[i, j]) for j in range(NO)] for i in range(NO)])
                    theta_tail.append((float(sball.mid()), float(inf_norm_up(subm).upper()), float(nv.upper())))
                if nv > sup[key]:
                    sup[key], argsup[key] = nv, float(sball.mid())
            npc += 1
        Th = pn.label_transfer(h, h)
        R = R * Th
        rad = max(float(max(R[i, j].real.rad(), R[i, j].imag.rad())) for i in range(NO) for j in range(NY))
        stats["maxrad"] = max(stats["maxrad"], arb(rad), key=float)
        if kk % 50 == 0 or kk == len(edges) - 2:
            print(f"panel {kk}/{len(edges) - 1} U = {float(Ue.mid()):.1f} h = {float(h.mid()):.3f} K = {pn.K} eps1 = {float(pn.eps1.upper()):.1e} "
                  f"|Z| = {float(pn.mnorm.upper()):.2f} radius(R) = {rad:.1e} sup Theta {float(sup['Theta'].upper()):.4f} [{time.time() - t00:.0f} s]", flush=True)
    ctx.prec = PREC
    _, B_1 = true_maps(z1a)
    R = to_true(R, A_u, B_1)
    RP = acb_mat([[R[i, j] for j in IP] for i in range(NO)])
    RF = acb_mat([[R[i, j] for j in IF] for i in range(NO)])
    RC = acb_mat([[R[i, j] for j in IC] for i in range(NO)])
    lz = la.log(z1a)
    Zs = acb_mat(NO, NO)
    for j in range(NO):
        Zs[j, j] = la.cexp(lam[j] * lz)
    IR = RF + RP * V * Zs * acb(z1a)                      # fast-type start u_P = z1 u_Phi, u_C = 0
    H1 = RF
    Id = acb_mat(NO, NO)
    for i in range(NO):
        Id[i, i] = acb(1)
    nR = inf_norm_up(IR - Id)
    IRinv = IR.inv()
    ninv = inf_norm_up(IRinv)
    raw = V * IR * Vi
    res = dict(M=M, ustar=ustar, z1=z1s, box=box, tube=S["tube"], tubefac=S["tubefac"], rho_tube=float(S["rho"].upper()), rp=rp, h=hmax, ratio=ratio, piece=piece, piece_far=OPTS.get("piece_far"), U_far=OPTS.get("U_far"), prec=PREC, panels=len(edges) - 1,
               maxK=stats["K"], max_eps1=float(stats["eps1"].upper()), max_radius_R=float(stats["maxrad"].upper()),
               norm_R=float(nR.upper()), norm_IR_inv=float(ninv.upper()), H1m_norm=float(inf_norm_up(H1 - Id).upper()),
               H1_norm=float(inf_norm_up(H1).upper()), Sigma=float(sup["Theta"].upper()), Sigma_at_s=argsup["Theta"],
               sup_Xi=float(sup["Xi"].upper()), sup_wP=float(sup["wP"].upper()), Xi_at_z1=float(inf_norm_up(RC).upper()),
               wP_at_z1=float(inf_norm_up(RP).upper()), pieces=npc, flint=FLINT_VERSION,
               time_utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()), mutate=MUT)
    res["theta_tail"] = theta_tail                  # (s, norm of the centre, norm of the enclosure) of Theta on the pieces past --dump_tail
    res["IR_mid"] = [[[float(IR[i, j].real.mid()), float(IR[i, j].imag.mid())] for j in range(NO)] for i in range(NO)]
    res["IR_rad"] = [[float(max(IR[i, j].real.rad(), IR[i, j].imag.rad())) for j in range(NO)] for i in range(NO)]
    res["raw_mid"] = [[[float(raw[i, j].real.mid()), float(raw[i, j].imag.mid())] for j in range(NO)] for i in range(NO)]
    res["raw_rad"] = [[float(max(raw[i, j].real.rad(), raw[i, j].imag.rad())) for j in range(NO)] for i in range(NO)]
    rawH1 = V * H1 * Vi
    res["rawH1_mid"] = [[[float(rawH1[i, j].real.mid()), float(rawH1[i, j].imag.mid())] for j in range(NO)] for i in range(NO)]
    res["rawH1_rad"] = [[float(max(rawH1[i, j].real.rad(), rawH1[i, j].imag.rad())) for j in range(NO)] for i in range(NO)]
    res["lam"] = [[l.real.str(15), l.imag.str(15)] for l in lam]
    res["sec"] = round(time.time() - t00, 1)
    print(f"||R~|| <= {res['norm_R']:.6f}, ||(I+R~)^-1|| <= {res['norm_IR_inv']:.6f}, Sigma = sup||Theta|| <= {res['Sigma']:.6f} (at s = {res['Sigma_at_s']:.3e}), "
          f"sup||Xi|| <= {res['sup_Xi']:.4e}, sup||w_P|| <= {res['sup_wP']:.4e}, ||H1-I|| = {res['H1m_norm']:.5f}, ||H1|| = {res['H1_norm']:.5f}; "
          f"radius of I+R~ {max(max(r) for r in res['IR_rad']):.2e}  [{res['sec']} s]", flush=True)
    ok = True
    if "compare" in OPTS:
        ok &= compare(res)
    if "control" in OPTS:
        ok &= control(res)
    if "json" in OPTS:
        json.dump(res, open(OPTS["json"], "w"), indent=1)
    if MUT:
        print(f"MUTATION {MUT}: a check must FAIL: {'caught (exit 1)' if not ok else 'NOT caught'}")
        return 1 if not ok else 3
    print("checks: PASS" if ok else "checks: FAIL")
    return 0 if ok else 1


def control(res):
    """M = 1: the stored b5_labelflow record (flow_record): its raw label matrix (a ball of radius 4.6e-3, the wrapped product of 316 panels)
    must overlap ours, entry by entry, for I + R~ and for H1 (zero slow start)"""
    rec = json.load(open(OPTS["control"]))["flow_record"]
    ok = True
    th_m = [[complex(*c) for c in row] for row in rec["raw_label_mid"]]
    th_r = rec["raw_label_rad"]
    for key in ("raw", "rawH1"):
        mm = [[complex(*c) for c in row] for row in res[key + "_mid"]]
        mr = res[key + "_rad"]
        worst = -1.0
        for i in range(NO):
            for j in range(NO):
                d = max(abs(mm[i][j].real - th_m[i][j].real), abs(mm[i][j].imag - th_m[i][j].imag))
                worst = max(worst, d - (mr[i][j] + th_r[i][j]))
        print(f"control {key}: record's raw label matrix (radius {max(max(r) for r in th_r):.1e}) against ours (radius {max(max(r) for r in mr):.1e}): "
              f"overlap in every entry: {worst <= 0} (largest centre distance beyond the radii {worst:.2e}); largest centre distance "
              f"{max(max(abs(mm[i][j] - th_m[i][j]) for j in range(NO)) for i in range(NO)):.2e}")
        ok &= worst <= 0
    h1 = [[complex(*c) for c in row] for row in rec["H1_mid"]]
    print(f"record: ||H1 - I|| {rec['H1m_norm']:.6f}, ||H1|| {rec['H1_norm']:.6f}, eps_L {rec['eps1']:.6f}; ours ||H1 - I|| {res['H1m_norm']:.6f}, ||H1|| {res['H1_norm']:.6f}")
    return ok


def compare(res):
    """the author's balls (json of j1_labelflow_M3.py): raw label matrices V (I+R~) V^-1 overlap entry by entry (real and imaginary
    parts), and the norms of I+R~ and of its inverse and Sigma"""
    a = json.load(open(OPTS["compare"]))
    ok = True
    for key, label in (("raw", "raw V(I+R)V^-1"),):
        mine_m = [[complex(*c) for c in row] for row in res[key + "_mid"]]
        mine_r = res[key + "_rad"]
        th_m = [[complex(*c) for c in row] for row in a[key + "_mid"]]
        th_r = a[key + "_rad"]
        worst, ov = 0.0, True
        for i in range(NO):
            for j in range(NO):
                d = max(abs(mine_m[i][j].real - th_m[i][j].real), abs(mine_m[i][j].imag - th_m[i][j].imag))
                gap = d - (mine_r[i][j] + th_r[i][j])
                worst = max(worst, gap)
                if gap > 0:
                    ov = False
        print(f"compare {label}: balls overlap in every entry: {ov} (largest gap beyond the radii {worst:.2e}); radii ours "
              f"{max(max(r) for r in mine_r):.2e}, theirs {max(max(r) for r in th_r):.2e}")
        ok &= ov
    for k in ("norm_R", "norm_IR_inv", "Sigma", "H1_norm", "H1m_norm"):
        if k in a:
            print(f"compare {k}: ours {res[k]:.6f}, theirs {a[k]:.6f}")
    return ok


# ======================================================================================================================
# lemma L's Groenwall bound on (0, z1] (B_chain 2.3): a Taylor model in z at z = 0 of the secant blocks
# ======================================================================================================================
def poly_list_at(cl, z, zero):
    acc = zero + cl[-1]
    for c in reversed(cl[:-1]):
        acc = acc * z + c
    return acc


def state_z0(S, z, zt, kind, rY=None):
    """(P, Phi, Ct) near z = 0 with Phi = z Pt and Ct divided exactly by z (series with exact zero constant terms shifted):
    kind 'none' (Y_N only), 'tube' (lemma S's tube at zt) or 'poly' (a polydisc of radius rY in P, Pt, Ct). Pt = Vz + [Ct Q],
    Vz = V_N / z with V_N(0) = 0 (the first recursion step of the series gives Q_0 = D P_0 exactly)"""
    w = S["w"]
    zero = z * 0
    tr = tube_radii(S, zt)
    zt = arb(zt.upper())
    D = {m: 1 + I_ * m * w for m in ODD}
    if kind == "none":
        eP = {m: arb(0) for m in ODD}
        eV = dict(eP)
        eC = {n: arb(0) for n in EVEN}
    elif kind == "tube":
        eP = {m: tr[("p", m)] for m in ODD}
        eV = {m: arb((tr[("v", m)] / zt).upper()) for m in ODD}
        eC = {n: arb((tr[("c", n)] / zt).upper()) for n in EVEN}
    else:
        eP = {m: arb(rY) for m in ODD}
        eV = dict(eP)
        eC = {n: arb(rY) for n in EVEN}
    P, Vz, Ct = {}, {}, {}
    for m in ODD:
        pn, qn = S["P"][m].coeffs(), S["Q"][m].coeffs()
        n = max(len(pn), len(qn))
        pn = pn + [acb(0)] * (n - len(pn))
        qn = qn + [acb(0)] * (n - len(qn))
        P[m] = poly_list_at(pn, z, zero) + ball(eP[m])
        vn = [qn[k] - D[m] * pn[k] for k in range(1, n)]               # V_N / z, the constant term V_N(0) = 0 dropped
        Vz[m] = poly_list_at(vn, z, zero) + ball(eV[m])
    for k_ in EVEN:
        cn = S["C"][k_].coeffs()
        Ct[k_] = poly_list_at(cn[1:] if len(cn) > 1 else [acb(0)], z, zero) + ball(eC[k_])
    Q = {m: z * Vz[m] + P[m] * D[m] for m in ODD}
    Pt = {}
    for t in ODD:
        acc = zero
        for a in EVEN:
            if (t - a) in Q:
                acc = acc + Ct[a] * Q[t - a]
        Pt[t] = Vz[t] + acc
    return dict(P=P, Phi={m: z * Pt[m] for m in ODD}, Ct=Ct)


def blocks_z0(S, z, zt, kind, rY=None):
    """J_P, J_F, (dF/dCt), K_P, (dCrow/dCt) as dicts of NO x NO (NO x NE, NE x NO, NE x NE) lists of T-values"""
    zero = z * 0
    unit = zero + 1
    st = state_z0(S, z, zt, kind, rY)
    Pd = {m: Du(st["P"][m], {i: unit}) for i, m in enumerate(ODD)}
    Fd = {m: Du(st["Phi"][m], {NO + i: unit}) for i, m in enumerate(ODD)}
    Cd = {n: Du(st["Ct"][n], {2 * NO + i: unit}) for i, n in enumerate(EVEN)}
    F, Crow = vector_field(Du(z), S["w"], Pd, Fd, Cd, Du(zero), Du(unit))
    tg = lambda x, k: x.d.get(k, zero)
    JP = [[tg(F[a], j) for j in range(NO)] for a in ODD]
    JF = [[tg(F[a], NO + j) for j in range(NO)] for a in ODD]
    JCr = [[tg(F[a], 2 * NO + j) for j in range(NE)] for a in ODD]
    KP = [[tg(Crow[n], j) for j in range(NO)] for n in EVEN]
    KCr = [[tg(Crow[n], 2 * NO + j) for j in range(NE)] for n in EVEN]
    return dict(JP=JP, JF=JF, JC=JCr, KP=KP, KC=KCr)


def shift_series(s):
    """s / z for a series whose constant coefficient is zero (or a ball around the exact zero of an identity: V_N(0) = 0, J_F(Y_N)(0) = G)"""
    cs = s.coeffs()
    return acb_series(cs[1:] if len(cs) > 1 else [acb(0)])


def eps_L(S, z1s, vl, Lz=44, rc_fac=4, rY="0.05"):
    """lemma L's Groenwall bound: eps_L(z1) = exp(int_0^z1 g) - 1, g(t) = t^-delta (gF + gP) + 2 gC kP exp(kC t) t^(2 - delta), the sups gF,
    gP, gC, kP, kC taken over (0, z1] (one cell) from the Taylor model at z = 0: sum |c_m| z1^m plus the Cauchy tail on |z| <= rc z1.
    The tube enters the divided blocks J_C, K_C exactly (constant balls in Ct, V/z) and (J_F - G)/z through a Cauchy estimate in
    the state (polydisc rY in P, Pt, Ct). Returns the dict of constants"""
    ctx.prec = PREC
    lam, V, Vi = vl
    z1 = arb(z1s)
    rc = rc_fac * z1
    ctx.cap = Lz
    z = acb_series([acb(0), acb(1)])
    zt = arb(z1.upper())
    tube = blocks_z0(S, z, zt, "tube")
    none = blocks_z0(S, z, zt, "none")
    box = acb(arb(0, rc), arb(0, rc))
    bx = blocks_z0(S, box, rc, "poly", rY)              # the polydisc state on the whole disc: sup |entries|
    G, _ = generator(S)
    qt = arb((z1 / rc).upper())
    tailfac = arb((la.pow_arb(qt, arb(Lz)) / (1 - qt)).upper())
    z1p = [arb(1)]
    for m in range(1, Lz + 1):
        z1p.append(arb((z1p[-1] * z1).upper()))

    def conj_norm(B, kind):
        """sup over (0, z1] of || V^-1 B V || (kind 'FF'), || V^-1 B || ('FC': B is NO x NE), || B V || ('CF': NE x NO), || B || ('CC')"""
        nr, nc = len(B), len(B[0])
        cl = [[coef_list(B[i][j], Lz) for j in range(nc)] for i in range(nr)]
        tot = arb(0)
        for m in range(Lz):
            Mm = acb_mat([[cl[i][j][m] for j in range(nc)] for i in range(nr)])
            if kind == "FF":
                Mm = Vi * Mm * V
            elif kind == "FC":
                Mm = Vi * Mm
            elif kind == "CF":
                Mm = Mm * V
            tot = tot + inf_norm_up(Mm) * z1p[m]
        return arb(tot.upper())

    def tail_norm(Mraw, kind, divide):
        """crude bound of the Taylor tail of a block: (sum over entries of M_ij) times tailfac (/ rc if the block is divided by z),
        times the conjugating norms"""
        nr, nc = len(Mraw), len(Mraw[0])
        e = max((sum((upper(Mraw[i][j]) for j in range(nc)), arb(0)) for i in range(nr)), key=lambda x: float(x.upper()))
        e = e * tailfac
        if divide:
            e = e / rc
        if kind in ("FF", "FC"):
            e = e * inf_norm_up(Vi)
        if kind in ("FF", "CF"):
            e = e * inf_norm_up(V)
        return arb(e.upper())

    # J_P, J_C (divided: shift), K_P, K_C (divided) from the tube series; J_F - G from the tube-free series (exact shift) plus the state term
    JCs = [[shift_series(tube["JC"][i][j]) for j in range(NE)] for i in range(NO)]
    KCs = [[shift_series(tube["KC"][i][j]) for j in range(NE)] for i in range(NE)]
    HF = [[shift_series(none["JF"][i][j] - (G[i, j] if True else 0)) for j in range(NO)] for i in range(NO)]
    # (the constant term of J_F(Y_N) - G is the ball ~1e-57 around zero: dropped by the shift; J_F(Y_N)(0) = G is B_chain 2.1)
    gP = conj_norm(tube["JP"], "FF") + tail_norm(bx["JP"], "FF", False)
    gC = conj_norm(JCs, "FC") + tail_norm(bx["JC"], "FC", True)
    kP = conj_norm(tube["KP"], "CF") + tail_norm(bx["KP"], "CF", False)
    kC = conj_norm(KCs, "CC") + tail_norm(bx["KC"], "CC", True)
    gF0 = conj_norm(HF, "FF") + tail_norm([[bx["JF"][i][j] + abs(G[i, j]) for j in range(NO)] for i in range(NO)], "FF", True)
    # state term of (J_F(tube) - J_F(Y_N))/z : (M_J / rY) * sum_k e_k(z1) / z1 with the entrywise sup M_J over the polydisc (Cauchy)
    tr = tube_radii(S, zt)
    ek = sum((tr[("p", m)] + tr[("v", m)] + tr[("v", m)] for m in ODD), arb(0)) + sum((tr[("c", n)] for n in EVEN), arb(0))
    ek = ek / z1 / z1
    MJ = max((sum((upper(bx["JF"][i][j]) for j in range(NO)) , arb(0)) for i in range(NO)), key=lambda x: float(x.upper()))
    dF = MJ / arb(rY) * ek * inf_norm_up(V) * inf_norm_up(Vi)
    gF = arb((gF0 + dF).upper())
    lamre = [l.real for l in lam]
    delta = arb(max((abs(a - b).upper() for a in lamre for b in lamre), key=float))
    mu_lo = min((x.lower() for x in lamre), key=float)
    mu_hi = max((x.upper() for x in lamre), key=float)
    one_m = 1 - delta
    I1 = (gF + gP) * la.pow_arb(z1, one_m) / one_m
    I2 = 2 * gC * kP * la.exp(kC * z1) * la.pow_arb(z1, 3 - delta) / (3 - delta)
    Itot = arb((I1 + I2).upper())
    eps = arb((la.exp(Itot) - 1).upper())
    A1 = la.exp(Itot)                                         # sup |a| <= exp(int g) |a(z1)| on the interval
    muex = arb(mu_lo.lower()) + 1                             # |p_j| <= A e^{-1/2z} z^(Re lambda_j + 1): z < 1, so the least exponent
    sP = inf_norm_up(V) * A1 * la.pow_arb(z1, muex)           # |u_P(z1)| <= sP |a|, u = e^{1/2z} psi, zero slow start from s < z1
    sC = 2 * la.exp(kC * z1) * kP * A1 * la.pow_arb(z1, muex + 2)
    return dict(epsL=eps, sP=arb(sP.upper()), sC=arb(sC.upper()), int_g=Itot, gF=gF, gP=gP, gC=gC, kP=kP, kC=kC, delta=delta, mu_lo=arb(mu_lo), mu_hi=arb(mu_hi),
                V_norm=inf_norm_up(V), Vinv_norm=inf_norm_up(Vi), gF_state_term=arb(dF.upper()))


def cmd_eps():
    rp = OPTS.get("rp", "0.110" if M == 3 else "0.141")
    S = lemma_S(rp, OPTS.get("box", "0"))
    G, _ = generator(S)
    lam, V, Vi, gap = eigen_frame(G)
    out = {}
    for z1s in OPTS.get("z1", "5.042898757493765e-4,1e-4").split(","):
        t = time.time()
        r = eps_L(S, z1s, (lam, V, Vi), Lz=int(OPTS.get("Lz", "44")))
        d = {k: float(v.upper()) for k, v in r.items()}
        d["mu_lo"] = float(r["mu_lo"].lower())
        out[z1s] = d
        print(f"z1 = {z1s}: eps_L = {d['epsL']:.6g}, int g = {d['int_g']:.6g}; sups gF {d['gF']:.5g}, gP {d['gP']:.5g}, gC {d['gC']:.5g}, kP {d['kP']:.5g}, kC {d['kC']:.5g}; "
              f"s_P {d['sP']:.3e}, s_C {d['sC']:.3e}, delta {d['delta']:.5g}, ||V|| {d['V_norm']:.4f}, ||V^-1|| {d['Vinv_norm']:.4f}, state term of gF {d['gF_state_term']:.2e} [{time.time() - t:.0f} s]")
    if "json" in OPTS:
        json.dump(out, open(OPTS["json"], "w"), indent=1)
    return 0


def load_IR(path, V, Vi):
    """the label matrix I + R~ (label frame) from a flow record's raw matrix, as balls"""
    d = json.load(open(path))
    raw = acb_mat(NO, NO)
    for i in range(NO):
        for j in range(NO):
            (a, b), r = d["raw_mid"][i][j], d["raw_rad"][i][j]
            raw[i, j] = acb(arb(a, r), arb(b, r))
    return Vi * raw * V, d


def cmd_p4():
    """Part 4: the start. Two flow records a (start z1a) and b (start z1b < z1a) at the same u*: E = (I + R~_a)^-1 (I + R~_b) - I is the
    label change of the fast-type solution between z1b and z1a seen from the end, to be compared with the Groenwall bound of lemma L
    on [z1b, z1a]: (exp(G(z1a)) - exp(G(z1b))) / (1 - (exp(G(z1b)) - 1)) (proved below for a zero slow start from s)"""
    rp = OPTS.get("rp", "0.110")
    S = lemma_S(rp, "0")
    G, _ = generator(S)
    lam, V, Vi, gap = eigen_frame(G)
    IRa, da = load_IR(OPTS["a"], V, Vi)
    IRb, db = load_IR(OPTS["b"], V, Vi)
    Id = acb_mat(NO, NO)
    for i in range(NO):
        Id[i, i] = acb(1)
    E = IRa.inv() * IRb - Id
    nE = inf_norm_up(E)
    ea = eps_L(S, da["z1"], (lam, V, Vi), Lz=44)
    eb = eps_L(S, db["z1"], (lam, V, Vi), Lz=44)
    sc = arb(0.1) if MUT == "epsL" else arb(1)                       # mutation: the integral of g a tenth
    Ga, Gb = la.exp(ea["int_g"] * sc), la.exp(eb["int_g"] * sc)
    bound = (Ga - Gb) / (1 - (Gb - 1))
    print(f"u* = {da['ustar']}: flows from z1 = {da['z1']} and {db['z1']}")
    print(f"||(I+R~_a)^-1 (I+R~_b) - I|| = {float(nE.upper()):.6f} (balls); ||R~_a|| {da['norm_R']:.6f}, ||R~_b|| {db['norm_R']:.6f}; "
          f"||(I+R~)^-1||: a {da['norm_IR_inv']:.6f}, b {db['norm_IR_inv']:.6f}")
    print(f"eps_L({da['z1']}) = {float(ea['epsL'].upper()):.6f}, eps_L({db['z1']}) = {float(eb['epsL'].upper()):.6f}; Groenwall bound of the label change "
          f"between the starts (exp G_a - exp G_b)/(2 - exp G_b) = {float(bound.upper()):.6f}")
    ok = bool(nE < bound)
    print(f"observed change below the bound: {ok}")
    out = dict(E_norm=float(nE.upper()), bound=float(bound.upper()), epsL_a=float(ea["epsL"].upper()), epsL_b=float(eb["epsL"].upper()),
               a=OPTS["a"], b=OPTS["b"])
    if "json" in OPTS:
        json.dump(out, open(OPTS["json"], "w"), indent=1)
    print("checks: PASS" if ok else "checks: FAIL")
    return 0 if ok else 1


def cmd_rho():
    """the tube of lemma S (its rho) over a box and at points of the box: lemma S over x +- b proves rho = 2.2e28 b (the weighted residual of
    Y_N is a ball of that radius: the order-N residual is nearly 0 only at the zero), while lemma S at random points x + b (+-1, ..., +-1)
    gives rho ~ 1.5e15 b. The tube of the flow over a box is then not proved by lemma S over the box; the convention of the author's box
    runs (the centre's rho, 339) is below both"""
    import lemma6_sector_M as L6
    import fixed_point_M as FPM
    import random
    rp = OPTS.get("rp", "0.110")
    ctx.prec = 320
    x0 = list(FPM.ZEROS[M])
    random.seed(int(OPTS.get("seed", "3")))
    rows = []
    c0 = L6.lemma_S_M(M, rp, 12, box="0", verbose=False)
    rho0 = float(c0["rho"].mid())
    print(f"centre: ok {c0['ok']}, rho {rho0:.5g}")
    for b in OPTS.get("boxes", "1e-12,1e-10,1e-9,1e-8,1e-7").split(","):
        ob = L6.lemma_S_M(M, rp, 12, box=b, verbose=False)
        pts = []
        for _ in range(int(OPTS.get("n", "6"))):
            sg = [random.choice((-1, 1)) for _ in x0]
            FPM.ZEROS[M] = ["%.17g" % (float(v) + sgn * float(b)) for v, sgn in zip(x0, sg)]
            o = L6.lemma_S_M(M, rp, 12, box="0", verbose=False)
            pts.append((bool(o["ok"]) and bool(o.get("centre_ok", True)), float(o["rho"].mid())))
        FPM.ZEROS[M] = x0
        rows.append(dict(box=b, rho_box=float(ob["rho"].mid()), box_ok=bool(ob["ok"]), pts_ok=all(t[0] for t in pts),
                         rho_pts_min=min(t[1] for t in pts), rho_pts_max=max(t[1] for t in pts)))
        r = rows[-1]
        print(f"box {b}: lemma S over the box: ok {r['box_ok']}, rho {r['rho_box']:.4g} (x{r['rho_box'] / rho0:.3g} the centre's); at {len(pts)} points of the box: "
              f"ok {r['pts_ok']}, rho {r['rho_pts_min']:.4g} .. {r['rho_pts_max']:.4g} (x{r['rho_pts_max'] / rho0:.3g})")
    if "json" in OPTS:
        json.dump(dict(rho_centre=rho0, rows=rows), open(OPTS["json"], "w"), indent=1)
    return 0


def cmd_sens():
    """soundness of a box run: the raw label matrices of point runs at points of the box (--pts=a.json,b.json) lie in the balls of the box run
    (--box=box.json); --centre=c.json (the run at the box centre) gives the observed change per unit of shift"""
    def raw(path):
        d = json.load(open(path))
        return d, [[complex(*c) for c in row] for row in d["raw_mid"]], d["raw_rad"]
    db, mb, rb = raw(OPTS["box"])
    dc, mc, _ = raw(OPTS["centre"]) if "centre" in OPTS else (None, None, None)
    ok = True
    print(f"box run {OPTS['box']}: box {db['box']}, tube factor {db['tubefac']}, radius of the raw matrix {max(max(r) for r in rb):.3e}")
    for pth in OPTS["pts"].split(","):
        dp, mp_, rp_ = raw(pth)
        gap = max(max(abs(mp_[i][j].real - mb[i][j].real), abs(mp_[i][j].imag - mb[i][j].imag)) - (rb[i][j] + rp_[i][j]) for i in range(NO) for j in range(NO))
        ch = max(max(abs(mp_[i][j] - mc[i][j]) for j in range(NO)) for i in range(NO)) if mc else float("nan")
        print(f"  point {os.path.basename(pth)}: largest centre distance beyond the radii {gap:.3e} ({'inside' if gap <= 0 else 'OUTSIDE'}); change against the centre run {ch:.3e}")
        ok &= gap <= 0
    print("checks: PASS" if ok else "checks: FAIL")
    return 0 if ok else 1


def cmd_table():
    """the tables of proof/J1_flow_M3_review.md from the records: --raw=<folder of the rev_*.json> --auth=<folder of the author's lf_*.json>"""
    raw, auth = OPTS["raw"], OPTS["auth"]
    rad = lambda d: max(max(r) for r in d["IR_rad"])
    sig = OPTS.get("sigma")
    print("| u\\* | ‖R̃‖ | ‖(I+R̃)⁻¹‖ mine / theirs | Σ mine, pieces 0.25 below U 1900 / 0.01 above 1000 / theirs | radius of I+R̃ mine / theirs | ‖H₁‖ |")
    print("|---|---|---|---|---|---|")
    for u in ("0.0045", "0.0072", "0.00855"):
        a = json.load(open(os.path.join(auth, f"lf_M3_u{u}.json")))
        b = json.load(open(os.path.join(raw, f"rev_M3_u{u}.json")))
        sf = json.load(open(os.path.join(sig, f"rev_M3_u{u}.json")))["Sigma"] if sig else float("nan")
        print(f"| {u} | {b['norm_R']:.6f} | {b['norm_IR_inv']:.6f} / {a['norm_IR_inv']:.6f} | {b['Sigma']:.6f} / {sf:.6f} / {a['Sigma']:.6f} | "
              f"{rad(b):.1e} / {rad(a):.1e} | {b['H1_norm']:.6f} |")
    print()
    print("| box (tube factor) | ‖(I+R̃)⁻¹‖ mine / theirs | Σ mine / theirs | radius of I+R̃ mine / theirs |")
    print("|---|---|---|---|")
    for bx in ("1e-9", "1e-7"):
        a = json.load(open(os.path.join(auth, f"lf_M3_u0.00855_box{bx}.json")))
        b = json.load(open(os.path.join(raw, f"rev_M3_u0.00855_box{bx}.json")))
        print(f"| ±{bx} ({b['tubefac']}) | {b['norm_IR_inv']:.6f} / {a['norm_IR_inv']:.6f} | {b['Sigma']:.6f} / {a['Sigma']:.6f} | {rad(b):.1e} / {rad(a):.1e} |")
    c = json.load(open(os.path.join(raw, "rev_M3_u0.00855_z1_1e-4.json")))
    b = json.load(open(os.path.join(raw, "rev_M3_u0.00855.json")))
    print()
    print(f"z1 = 1e-4: ||R|| {c['norm_R']:.6f}, ||(I+R)^-1|| {c['norm_IR_inv']:.6f}, Sigma {c['Sigma']:.6f} at s = {c['Sigma_at_s']:.4e}, radius {rad(c):.1e}")
    print(f"z1 = 5.04e-4, u* = 0.00855: Xi at z1 {b['Xi_at_z1']:.4e}, wP at z1 {b['wP_at_z1']:.4e}, sup Xi {b['sup_Xi']:.4e}, sup wP {b['sup_wP']:.4e}, "
          f"||H1|| {b['H1_norm']:.6f}, Sigma {b['Sigma']:.6f}")
    e = json.load(open(os.path.join(raw, "rev_eps_M3.json")))["5.042898757493765e-4"]
    h2 = b["wP_at_z1"] * e["sP"] + b["Xi_at_z1"] * e["sC"]
    print(f"slow start at z1: s_P {e['sP']:.4e}, s_C {e['sC']:.4e}, ||w_P|| s_P + ||Xi|| s_C = {h2:.3e}; effect on ||(I+R)^-1|| <= {h2 * b['norm_IR_inv'] ** 2:.2e}")
    z1 = 5.042898757493765e-4
    bound = b["wP_at_z1"] * z1 * e["V_norm"] * float(la.pow_arb(arb(z1), arb(e["mu_lo"])).mid())
    print(f"||IR - H1|| <= ||w_P(z1)|| z1 ||V|| z1^mu = {bound:.2e} (start u_P = z1 u_Phi against zero); measured ||R|| - ||H1 - I|| = {b['norm_R'] - b['H1m_norm']:.2e}")
    return 0


if __name__ == "__main__":
    if POS and POS[0] == "check":
        sys.exit(cmd_check())
    if POS and POS[0] == "flow":
        try:
            rc = cmd_flow()
        except (RuntimeError, ValueError, ZeroDivisionError) as ex:
            print(f"FAIL: {ex}")
            print(f"MUTATION {MUT}: caught (exit 1)" if MUT else "run refused")
            rc = 1
        sys.exit(rc)
    if POS and POS[0] == "eps":
        sys.exit(cmd_eps())
    if POS and POS[0] == "table":
        sys.exit(cmd_table())
    if POS and POS[0] == "sens":
        sys.exit(cmd_sens())
    if POS and POS[0] == "rho":
        sys.exit(cmd_rho())
    if POS and POS[0] == "p4":
        sys.exit(cmd_p4())
    print(__doc__)
