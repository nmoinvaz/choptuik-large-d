#!/usr/bin/env python3
"""Review of item (M) of proof/B1_ustar.md (#366): the crude Groenwall constant G of (S1) in ball arithmetic.
proof/B1_ustar_M_review.md; the proof under review is proof/B1_ustar_M.md.

(S1) of B1_ustar_M.md: there are n1 and a constant G, finite and independent of n >= e^{L0}, with: for every ray from the arc
|z| = s0 (arg z = theta in [0, alpha], alpha = pi/2 + kappa) out to g(theta) = u* e^{-c theta} the solution W = Y+ - Y_in of the
exact outer system stays in half the state ball for n >= n1. Here G is computed, not guessed.

Method. Along z = rho e^{i theta} put u_P = |W_P|, u_F = |W_Phi|/rho, u_C = |W_C|, u_v = |W_vartheta| (per harmonic) and
N(rho) = max over the rows P, F, C of u_j / w_j(rho), weights w_F = 1, w_P = c_P rho, w_C = c_C rho (the weights cancel the 1/rho^2
couplings Phi <- P, C, which a plain norm integrates to (1/s0 - 1/u*) J_FP = 570 and more). From B5_inner.md 2, Lemma 3, 5:
  P row     u_P' <= u_F / 2
  F row     u_F' <= (cos(theta)/(2 rho^2) - 1/rho) u_F + (1/rho^2)(J_FP u_P + J_FC u_C) + (J_FF/rho) u_F
                    + eps-part (1/rho^2)(l_P u_P + l_C u_C + l_v u_v) + (l_F/rho^2) u_F + R_Phi eps / rho^2
  C row     u_C' <= (J_CP(1+eps0) + eps0) u_P + (J_CC(1+eps0) + eps0) u_C + (J_Cv(1+eps0) + eps0) u_v + R_C eps
  v row     u_v(rho) <= u_v(s0) + 2/(n+1) (T_F + Lip_P u_P* + Lip_F u_F* + Lip_C u_C*)    (the b-mode kernel (t/rho)^{(n+1)/2} <= 1
            on a radial path, B5_inner.md Lemma 5), u_j* = sup over [s0, rho]
with the Jacobian entries J = sup |d(z G0)/dY| over the state ball Y_in + (r_j/2) (nonlinear terms included, mean value
theorem), the eps-part l_j by Schwarz in tau = eps/z and Cauchy in Y on the ball r_j (b5_bounds.cell_eps_part), R_Phi, R_C, T_F
the residuals on the cell. Row sums with the weights give mu_i; mu <= stiff+ + max_i rest_i and G(theta) = int mu+ d rho (every
piece of the bound is nonnegative, so a part of a ray is below the whole). Then N(rho) <= e^G (N_arc + int forcing) and the ray
stays in the half ball when this is below N_ball = min_j r_j / (2 w_j(rho_max)). n1 = e^G (n N_arc + n int forcing) / N_ball.
The whole bound is nonincreasing in n (every eps-term and the b-mode terms fall with n), so its value at e^{L0} serves all n >= e^{L0}.

    python3 b1_ustar_M_rev.py [--chains=A,B,C,D] [--nth=96] [--nr=4] [--sample_every=19] [--json=out.json] [--mutate=stiff|domain|ball|jac]
Every 19th cell (--sample_every) is also compared with the double precision derivative at 40 states on the boundary of the half ball.
Exit 0 when for every chain: R_out in D, the ball is inside the field's domain, the half-ball bound closes at e^{L0} or n1 is
reported, and the planted amplification test (numeric.py's check) stays below e^G. Exit 1 when one fails.
--mutate=stiff: the stiff term of the Phi row with the wrong sign (the planted amplification check must then fail);
--mutate=domain: u* = 1.02 r_p^2/sqrt2 (rays past lemma S's edge: a cell leaves D); --mutate=ball: the ball radii times 100 (the
field is no longer analytic on it: |C - 1| < 1/2 fails); --mutate=jac: the Phi <- P Jacobian block divided by 100 (a cell's
bound falls below the double-precision derivative).
Needs python-flint 0.9.0, numpy. No 80-bit longdouble. Run under nice -n 10.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
from flint import acb, arb, ctx  # noqa: E402
import la  # noqa: E402

CPLAIN = [a for a in sys.argv[1:] if a.startswith("--")]
sys.argv = [sys.argv[0]] + ([f"--ball={OPTS['ball']}"] if "ball" in OPTS else [])      # b5_bounds parses argv at import; lemma S's ball goes on
import b5_bounds as BB  # noqa: E402
import b5_formulas as BF  # noqa: E402

ODD, EVEN = BB.ODD, BB.EVEN
up, ball = BB.up, BB.ball
ctx.prec = 200
KAPPA = arb("0.3")
ALPHA = arb.pi() / 2 + KAPPA
Z_B5 = arb("0.0089")
RAD0 = {"P": arb("0.2"), "F": arb("2"), "C": arb("0.01"), "v": arb("0.2")}      # the ball of B1_ustar_M.md (b5_bounds.cell_eps_part)
CELL_COUNTER = [0]
SAMPLE_EVERY = int(OPTS.get("sample_every", "19"))      # the sampled comparison of jacobian_sampled on every 19th cell (0: none)
CP, CC = arb("0.5"), arb("0.01")               # weights w_P = CP rho, w_C = CC rho, w_F = 1


def load(name):
    d = json.load(open(os.path.join(HERE, name)))
    return d[0] if isinstance(d, list) else d


def rad():
    k = arb(100) if MUT == "ball" else arb(1)
    return {key: v * k for key, v in RAD0.items()}


def region_in_D(u, c, rp, ch, fails, N=2000):
    """R_out in D: g(theta) = u* e^{-c theta} <= r_p^2 sin(theta + pi/4) on 2000 slices of [0, alpha] (g decreases, sin is concave);
    returns the largest ratio"""
    Rp = rp * rp
    worst = arb(0)
    for i in range(N):
        t1, t2 = ALPHA * i / N, ALPHA * (i + 1) / N
        g = u * la.exp(-c * t1)
        h = Rp * min(la.sin(t1 + arb.pi() / 4), la.sin(t2 + arb.pi() / 4), key=float)
        worst = max(worst, g / h, key=float)
    if not bool(worst < 1):
        fails.append(f"{ch}: R_out leaves lemma S's domain D (largest g/(r_p^2 sin(theta + pi/4)) = {float(worst.upper()):.4f})")
        return None
    return float(worst.upper())


def cells_of(u, c, s0, nth, nr):
    """polar cells whose boxes cover R_out: nth slices in theta, nr in rho; the box of slice i is [s0, g(theta_1)] x [theta_1, theta_2]
    (the box may stick out of D: the enclosure of Y_in over it holds at the points of R_out, which are in D by region_in_D)"""
    out = []
    for i in range(nth):
        t1, t2 = ALPHA * i / nth, ALPHA * (i + 1) / nth
        top = u * la.exp(-c * t1)
        row = []
        for j in range(nr):
            rlo = s0 + (top - s0) * j / nr
            rhi = s0 + (top - s0) * (j + 1) / nr
            rm, rr = (rlo + rhi) / 2, (rhi - rlo) / 2
            tm, tr = (t1 + t2) / 2, (t2 - t1) / 2
            rb = arb(rm.mid(), (rr + rm.rad() + rr.rad()).upper())
            tb = arb(tm.mid(), (tr + tm.rad() + tr.rad()).upper())
            row.append((acb(rb * la.cos(tb), rb * la.sin(tb)), rlo, rhi, t1, t2))
        out.append(row)
    return out


def padded(q, R, rlo):
    """the cell's state with the half ball added: P, Pt, C by r/2, Ct = (C - 1)/z by (r_C/2)/rho_lo"""
    h = {k: v / 2 for k, v in R.items()}
    q2 = dict(q)
    q2["P"] = {m: v + ball(h["P"]) for m, v in q["P"].items()}
    q2["Pt"] = {m: v + ball(h["F"]) for m, v in q["Pt"].items()}
    q2["C"] = {k: v + ball(h["C"]) for k, v in q["C"].items()}
    q2["Ct"] = {k: v + ball(h["C"] / rlo) for k, v in q["Ct"].items()}
    return q2


def domain_ok(q, R, fails, ch):
    """the field is analytic on the ball: |C - 1| < 1/2 (the Neumann series of the operator C and of M, E, B5_inner.md 1.2)"""
    s = sum((up(v - (1 if k == 0 else 0)) for k, v in q["C"].items()), arb(0)) + sum((R["C"] for _ in q["C"]), arb(0))
    if not bool(s < arb("0.5")):
        fails.append(f"{ch}: |C - 1| over the ball is {float(s.upper()):.3g}, not below 1/2: the field is not shown analytic on the ball")
        return False
    return True


def row_sum(J, rows, cols):
    """largest over the rows of the sum of J[(row, col)] over the columns of the given kinds; rows, cols: lists of (kind, harmonic)"""
    best = arb(0)
    for r in rows:
        s = sum((J.get((r, c), arb(0)) for c in cols), arb(0))
        best = max(best, s, key=float)
    return best


def cell_data(o, rep, dp, cell, R, eps0, t0, fails, ch):
    z, rlo, rhi, t1, t2 = cell
    q = BB.cell_inner(rep, dp, z, up(rhi), 0)
    if not domain_ok(q, R, fails, ch):
        return None
    q2 = padded(q, R, rlo)
    J = BB.cell_jac(o, q2)
    for key in list(J):                             # C' = [C (E0 + vartheta)]/2: d/dC carries [dC vartheta]/2, vartheta in its half ball
        if key[0][0] == "C" and key[1][0] == "C":
            J[key] = J[key] + 3 * R["v"] / 4
    if MUT == "jac":
        for key in list(J):
            if key[0][0] == "F" and key[1][0] == "P":
                J[key] = J[key] / 100
    jr = jacobian_vs_numeric(rep, J, z)
    if SAMPLE_EVERY and (CELL_COUNTER[0] % SAMPLE_EVERY == 0):
        jr = min(jr, jacobian_sampled(rep, J, z, R))
    CELL_COUNTER[0] += 1
    if jr < 1:
        fails.append(f"{ch}: a Jacobian bound is below the numeric derivative at a cell centre (ratio {jr:.3g})")
    rph, rc, tf = BB.cell_residual(o, q, eps0, t0)                  # on the inner solution itself (W = 0)
    # eps-part: Schwarz in tau, Cauchy on the full ball R
    ell, Gc = BB.cell_eps_part(o, q, t0, rad=R)
    # the v-row's Lipschitz coefficients by Cauchy (components P, Pt, C, v): sup |z Xi| over the ball / (r_j / 2)
    e = acb(arb(eps0 / 2, eps0 / 2))
    tb = acb(arb(0, t0), arb(0, t0))
    Pb = {m: q["P"][m] + ball(R["P"]) for m in ODD}
    Ptb = {m: q["Pt"][m] + ball(R["F"]) for m in ODD}
    Cb = {k: q["C"][k] + ball(R["C"]) for k in EVEN}
    vb = {k: ball(R["v"]) for k in EVEN}
    sup = BB.amax(BB.vt_integrand(o, z, e, tb, Pb, Ptb, Cb, vb))
    lipv = {key: sup / (R[key] / 2) for key in "PFCv"}
    return dict(jr=jr, J=J, R_phi=rph, R_C=rc, TF=tf, ell=ell, lipv=lipv, rlo=rlo, rhi=rhi, t1=t1, t2=t2, sup=sup)



# ----------------------------------------------------------------------------------------------------------------------
# the planted amplification check: the linear variational flow of the inner (eps = 0) system along rays, in double precision,
# from formulas written here from B5_inner.md Lemma 2 (not b5_formulas.py), against e^{G}
# ----------------------------------------------------------------------------------------------------------------------
def np_series(rep):
    import numpy as np
    def mids(poly):
        return np.array([complex(float(c.real.mid()), float(c.imag.mid())) for c in poly.coeffs()])
    w = complex(float(rep["w"].real.mid()), float(rep["w"].imag.mid()))
    P = {m: mids(rep["P"][m]) for m in ODD}
    Q = {m: mids(rep["Q"][m]) for m in ODD}
    C = {k: mids(rep["C"][k]) for k in EVEN}
    return w, P, Q, C


def np_rates0(w, z, y):
    """(P', Phi', C') of the inner system at state y = (P_-1, P_1, Phi_-1, Phi_1, C_-2, C_0, C_2); B5_inner.md 1.2, Lemma 2:
    Phi_z = Phi/(2z^2) + G0, G0 = (Cop^2 - I) Phi/(2z^2) + Cop (B0 P - D2 Q0)/(2z) + [C0' Q0] - D Phi/(2z), Q0 = Cop^{-1} (Phi + D P),
    B0 X = [[C E0] X], C0' = [C E0]/2, E0 = [PP]/2;  P_z = Phi/(2z);  C_z = [C E0]/2"""
    import numpy as np
    P = {-1: y[0], 1: y[1]}
    Ph = {-1: y[2], 1: y[3]}
    C = {-2: y[4], 0: y[5], 2: y[6]}
    s = {m: 1j * m * w for m in (-1, 1)}
    cget = lambda d, k: d.get(k, 0)
    Cop = lambda X: {a: sum(cget(C, a - b) * X[b] for b in (-1, 1)) for a in (-1, 1)}
    E0 = {0: P[1] * P[-1], 2: P[1] ** 2 / 2, -2: P[-1] ** 2 / 2}
    CE = {k: sum(cget(C, k - j) * E0[j] for j in (-2, 0, 2) if abs(k - j) <= 2) for k in (-2, 0, 2)}
    B0 = lambda X: {a: sum(cget(CE, a - b) * X[b] for b in (-1, 1)) for a in (-1, 1)}
    A = np.array([[cget(C, a - b) for b in (-1, 1)] for a in (-1, 1)])
    rhs = np.array([Ph[m] + (1 + s[m]) * P[m] for m in (-1, 1)])
    Q0v = np.linalg.solve(A, rhs)
    Q0 = {-1: Q0v[0], 1: Q0v[1]}
    CC2 = Cop(Cop(Ph))
    t1 = {m: (CC2[m] - Ph[m]) / (2 * z * z) for m in (-1, 1)}
    inner = {m: B0(P)[m] - (2 + s[m]) * Q0[m] for m in (-1, 1)}
    t2 = {m: Cop(inner)[m] / (2 * z) for m in (-1, 1)}
    CE2 = {k: v / 2 for k, v in CE.items()}
    t3 = {a: sum(cget(CE2, a - b) * Q0[b] for b in (-1, 1)) for a in (-1, 1)}
    t4 = {m: -(1 + s[m]) * Ph[m] / (2 * z) for m in (-1, 1)}
    dP = [Ph[m] / (2 * z) for m in (-1, 1)]
    dPh = [Ph[m] / (2 * z * z) + t1[m] + t2[m] + t3[m] + t4[m] for m in (-1, 1)]
    dC = [CE2[k] for k in (-2, 0, 2)]
    return np.array(dP + dPh + dC)


def np_state(w, P, Q, C, z):
    import numpy as np
    Pz = {m: np.polyval(P[m][::-1], z) for m in P}
    Qz = {m: np.polyval(Q[m][::-1], z) for m in Q}
    Cz = {k: np.polyval(C[k][::-1], z) for k in C}
    Cop = lambda X: {a: sum(Cz.get(a - b, 0) * X[b] for b in (-1, 1)) for a in (-1, 1)}
    CQ = Cop(Qz)
    Phi = {m: CQ[m] - (1 + 1j * m * w) * Pz[m] for m in (-1, 1)}
    return np.array([Pz[-1], Pz[1], Phi[-1], Phi[1], Cz[-2], Cz[0], Cz[2]])



def numeric_jacobian(w, P, Q, C, z):
    """the 7 x 7 matrix d rates / d state at Y_N(z) by central differences (double precision), rows/columns in the order
    P_-1, P_1, Phi_-1, Phi_1, C_-2, C_0, C_2"""
    import numpy as np
    y = np_state(w, P, Q, C, z)
    M = np.zeros((7, 7), complex)
    for j in range(7):
        h = 1e-6 * max(abs(y[j]), 1.0)
        yp, ym = y.copy(), y.copy()
        yp[j] += h
        ym[j] -= h
        M[:, j] = (np_rates0(w, z, yp) - np_rates0(w, z, ym)) / (2 * h)
    return M, y


def jacobian_vs_numeric(rep, J, z):
    """every entry of the cell's Jacobian bound is at least the modulus of the double-precision derivative at the cell's centre:
    Phi row: z d(Phi')/dY_j (minus the stiff term Phi/(2z) for Phi), C row: d(C')/dY_j. Returns the smallest ratio J / numeric"""
    import numpy as np
    w, P, Q, C = np_series(rep)
    zc = complex(float(z.real.mid()), float(z.imag.mid()))
    M, y = numeric_jacobian(w, P, Q, C, zc)
    idx = {("P", -1): 0, ("P", 1): 1, ("F", -1): 2, ("F", 1): 3, ("C", -2): 4, ("C", 0): 5, ("C", 2): 6}
    worst = float("inf")
    for (ri, ci), v in J.items():
        if ri[0] == "F":
            num = zc * M[idx[ri], idx[ci]] - ((1 / (2 * zc)) if ri == ci else 0)
        elif ri[0] == "C" and ci[0] in ("P", "C"):
            num = M[idx[ri], idx[ci]]
        else:
            continue
        worst = min(worst, float(v.lower()) / max(abs(num), 1e-300))
    return worst



def jacobian_sampled(rep, J, z, R, nsamp=40, seed=1):
    """the same comparison at nsamp random states of the half ball about Y_in(z) (P at distance r_P/2, Phi/z at r_F/2, C at r_C/2: the polydisc's corners):
    returns the smallest J / numeric derivative over the entries and the samples"""
    import numpy as np
    w, P, Q, C = np_series(rep)
    zc = complex(float(z.real.mid()), float(z.imag.mid()))
    y0 = np_state(w, P, Q, C, zc)
    rng = np.random.default_rng(seed)
    h = {k: float(v.mid()) / 2 for k, v in R.items()}
    idx = {("P", -1): 0, ("P", 1): 1, ("F", -1): 2, ("F", 1): 3, ("C", -2): 4, ("C", 0): 5, ("C", 2): 6}
    worst = float("inf")
    for _ in range(nsamp):
        y = y0.copy()
        r = np.exp(2j * np.pi * rng.uniform(0, 1, 7))                  # on the boundary of the half ball: the polydisc's corners
        y[0:2] += h["P"] * r[0:2]
        y[2:4] += zc * h["F"] * r[2:4]
        y[4:7] += h["C"] * r[4:7]
        M = np.zeros((7, 7), complex)
        for j in range(7):
            step = 1e-6 * max(abs(y[j]), 1.0)
            yp, ym = y.copy(), y.copy()
            yp[j] += step
            ym[j] -= step
            M[:, j] = (np_rates0(w, zc, yp) - np_rates0(w, zc, ym)) / (2 * step)
        for (ri, ci), v in J.items():
            if ri[0] == "F":
                num = zc * M[idx[ri], idx[ci]] - ((1 / (2 * zc)) if ri == ci else 0)
            elif ri[0] == "C" and ci[0] in ("P", "C"):
                num = M[idx[ri], idx[ci]]
            else:
                continue
            worst = min(worst, float(v.lower()) / max(abs(num), 1e-300))
    return worst


def inner_residual(rep, z=0.002):
    """the transcription of the rates against the series: max |Y_N' - f(Y_N)| / max |f| at |z| = 0.002 on an angle; must be small"""
    import numpy as np
    w, P, Q, C = np_series(rep)
    zz = z * np.exp(0.4j)
    h = 1e-6 * z
    d = (np_state(w, P, Q, C, zz + h) - np_state(w, P, Q, C, zz - h)) / (2 * h)
    f = np_rates0(w, zz, np_state(w, P, Q, C, zz))
    return float(np.max(np.abs(d - f)) / np.max(np.abs(f)))


def planted_amplification(rep, u, c, s0, theta, nsteps=None):
    """the 7 x 7 flow of the variational equation W' = A(z) W along the ray from s0 e^{i theta} to g(theta); returns
    max_i sum_j |Phi_ij| omega_j(s0) / omega_i(end) with the weights of N (P: cP rho, Phi: rho, C: cC rho)"""
    import numpy as np
    from scipy.integrate import solve_ivp
    w, P, Q, C = np_series(rep)
    cP, cC = float(CP.mid()), float(CC.mid())
    g = float((u * la.exp(-c * theta)).mid())
    s0f = float(s0.mid())
    e = np.exp(1j * theta)

    def A(rho):
        z = rho * e
        y = np_state(w, P, Q, C, z)
        M = np.zeros((7, 7), complex)
        for j in range(7):
            h = 1e-6 * max(abs(y[j]), 1.0)
            yp, ym = y.copy(), y.copy()
            yp[j] += h
            ym[j] -= h
            M[:, j] = (np_rates0(w, z, yp) - np_rates0(w, z, ym)) / (2 * h)
        return M

    def rhs(rho, v):
        return (e * (A(rho) @ v.reshape(7, 7))).ravel()
    sol = solve_ivp(rhs, (s0f, g), np.eye(7, dtype=complex).ravel(), method="DOP853", rtol=1e-9, atol=1e-14)
    Phi = sol.y[:, -1].reshape(7, 7)
    om = lambda r: np.array([cP * r, cP * r, r, r, cC * r, cC * r, cC * r])
    a0, a1 = om(s0f), om(g)
    return float(np.max([sum(abs(Phi[i, j]) * a0[j] for j in range(7)) / a1[i] for i in range(7)]))


def chain_G(ch, nth, nr, fails):
    p = load(f"b1_ustar_{ch}_b5_path.json")
    h2 = load(f"b1_ustar_{ch}_j1_h2.json")
    u, r1, c, rp = arb(p["path"]["ustar"]), arb(p["path"]["r1"]), arb(p["path"]["c"]), arb(p["rp"])
    if MUT == "domain":
        u = 1.02 * rp * rp / arb(2).sqrt()
        c = la.log(u / r1) / ALPHA
    L0 = float(p["n0exp"])
    s0 = Z_B5 * la.cos(KAPPA)
    R = rad()
    ratio = region_in_D(u, c, rp, ch, fails)
    if ratio is None:
        return dict(chain=ch, ok=False)
    cells = cells_of(u, c, s0, nth, nr)
    ctx.prec = BB.PREC
    t_start = time.time()
    rep = BB.inner_rep(p["rp"], 12, "2e-6", "1e-6")
    dp = BB.derived_polys(rep)
    ctx.prec = BB.PREC
    if not (rep["ok"] and dp["ok"]):
        fails.append(f"{ch}: lemma S or the derived polynomials failed")
    o = BB.acb_ops(rep["w"])
    eps0 = la.exp(arb(-L0))
    t0 = la.exp(arb(-2 * 0.3 * L0))
    xb = {k: arb(h2["x_b5"][k]) for k in "PFCv"}                     # B5(1) on the arc, the same record H2 reads
    cP, cC = CP, CC
    stiff_sign = -1 if MUT == "stiff" else 1
    slices, Gs = [], []
    allJ = {}
    jrmin = float('inf')
    vconst, vcoup = arb(0), arb(0)
    for row in cells:
        Gth = arb(0)
        Fint = arb(0)                                               # int of the forcing / weight (units of eps: at eps0)
        for cell in row:
            d = cell_data(o, rep, dp, cell, R, eps0, t0, fails, ch)
            if d is None:
                return dict(chain=ch, ok=False)
            J, ell, lv = d["J"], d["ell"], d["lipv"]
            jrmin = min(jrmin, d["jr"])
            rlo, rhi, t1 = d["rlo"], d["rhi"], d["t1"]
            for key, v in J.items():
                allJ[key] = v if key not in allJ else max(allJ[key], v, key=float)
            Fs = [("F", m) for m in ODD]
            Ps = [("P", m) for m in ODD]
            Cs = [("C", k) for k in EVEN]
            Vs = [("v", k) for k in EVEN]
            JFP, JFC, JFF = row_sum(J, Fs, Ps), row_sum(J, Fs, Cs), row_sum(J, Fs, Fs)
            JCP, JCC, JCv = row_sum(J, Cs, Ps), row_sum(J, Cs, Cs), row_sum(J, Cs, Vs)
            nP, nC, nV = len(ODD), len(EVEN), len(EVEN)
            # row sums with the weights (per 1/rho, 1/rho^2 and constant parts)
            # F row: A/rho + B/rho^2
            AF = -1 + JFF + JFP * cP + JFC * cC + ell["P"] * nP * cP + ell["C"] * nC * cC
            BF_ = ell["F"] * nP + ell["v"] * nV * 0                  # u_v enters through the slaved bound below
            # P row: (1/(2 cP) - 1)/rho
            AP = 1 / (2 * cP) - 1
            # C row: constant part J_CP cP/cC + J_CC + ..., minus 1/rho
            e1 = 1 + eps0
            KC = (JCP * e1 + eps0 * nP) * cP / cC + (JCC * e1 + eps0 * nC)
            AC = arb(-1)
            Amax = max(AF, AP, AC, key=float)
            Bmax = BF_
            Cmax = KC
            if float(Amax.upper()) < 0:
                Amax = arb(0)
            # slaved b-mode: the coupling u_v* <= V0 + 2 eps0 (T_F + sum_j lip_j w_j(rho_max) N*) enters the F and C rows;
            # its coefficient (x eps0) is added to the constant part, the forcing part to the forcing
            wmax = {"P": cP * up(rhi), "F": arb(1), "C": cC * up(rhi)}
            Av = lv["P"] * nP * wmax["P"] + lv["F"] * nP * wmax["F"] + lv["C"] * nC * wmax["C"]
            selfv = 1 - 2 * eps0 * lv["v"] * nV                      # u_v also feeds its own Lipschitz term: u_v (1 - 2 eps0 lip_v 3) <= the rest
            if not bool(selfv > arb("0.5")):
                fails.append(f"{ch}: the b-mode row does not contract (2 eps0 lip_v = {float((1 - selfv).upper()):.3g})")
            coupl_v = 2 * eps0 * Av / selfv
            JFv = ell["v"] * nV
            Cv_row = (JCv * e1 + eps0 * nV) * coupl_v / (cC * rlo)             # C row, in units of N (u_v / w_C at rho_lo)
            Fv_row = JFv * coupl_v / rlo ** 2
            Cmax = Cmax + Cv_row + Fv_row
            dr = rhi - rlo
            integ = Amax * la.log(rhi / rlo) + Bmax * (1 / rlo - 1 / rhi) + max(Cmax, arb(0), key=float) * dr
            Gth = Gth + max(integ, arb(0), key=float)
            # forcing: F row R_Phi eps/rho^2 (u_F, weight 1); C row R_C eps/(cC rho) (+ the v-row's forcing through J_Cv);
            # v row's constants (V0 + 2 eps0 T_F) go through J_Cv/(cC rho) and ell_v/rho^2
            V0 = (xb["v"] * eps0 + 2 * eps0 * d["TF"]) / selfv
            vconst, vcoup = max(vconst, V0, key=float), max(vcoup, coupl_v, key=float)
            fF = d["R_phi"] * eps0 * (1 / rlo - 1 / rhi) + JFv * V0 * (1 / rlo - 1 / rhi)
            fC = (d["R_C"] * eps0 + (JCv * e1 + eps0 * nV) * V0) / cC * la.log(rhi / rlo)
            Fint = Fint + fF + fC
        # stiff term: int cos(theta)/(2 rho^2) over [s0, g(theta_1)] with the largest cos on the slice
        t1 = row[0][3]
        g1 = u * la.exp(-c * t1)
        cth = la.cos(t1)
        stiff = max(arb(0), cth, key=float) * (1 / s0 - 1 / g1) / 2 * stiff_sign
        Gth = Gth + stiff
        slices.append((t1, Gth, Fint, g1))
    # arc data in the units of N: u_j(s0)/w_j(s0)
    Narc = max(xb["P"] * eps0 / (cP * s0), xb["F"] * eps0, xb["C"] * eps0 / (cC * s0), key=float)
    Gmax = max((s[1] for s in slices), key=float)
    Fmax = max((s[2] for s in slices), key=float)
    rhomax = max((s[3] for s in slices), key=float)
    Nball = min(R["P"] / (2 * cP * rhomax), R["F"] / 2, R["C"] / (2 * cC * rhomax), key=float)
    # N(rho) <= e^G (N_arc + F) at n = e^{L0}; everything scales with eps (the v-row constants too), so at n = e^{L0 + t}: e^{-t}
    bound0 = la.exp(Gmax) * (Narc + Fmax)
    ln_n1 = float((la.log(bound0 / Nball) + arb(L0)).mid())            # n1 = e^{L0} * bound0 / Nball
    # the b-mode bound stays in its half ball: u_v <= (x_v + 2 T_F) eps0 + 2 eps0 sum_j lip_j w_j(rho_max) N
    ok = bool(bound0 < Nball)
    uv = vconst + vcoup * bound0
    ok_v = bool(uv < R["v"] / 2)
    if not ok_v:
        fails.append(f"{ch}: the b-mode bound {float(uv.upper()):.3g} is not inside its half ball {float((R['v'] / 2).mid()):.3g}")
    jfp = max(allJ[k] for k in allJ if k[0][0] == "F" and k[1][0] == "P")
    jfc = max(allJ[k] for k in allJ if k[0][0] == "F" and k[1][0] == "C")
    # what the same rows give without the weights w_P = c_P rho, w_C = c_C rho (a plain norm): the 1/rho^2 couplings integrate to
    # (J_FP + J_FC)(1/s0 - 1/u*); the same arithmetic as the main sum, as an estimate (not a bound that is used)
    g_plain = float(((jfp + jfc) * (1 / s0 - 1 / u) + max(slices, key=lambda s_: float(s_[1]))[1]).upper())
    stiff_exact = [float(((1 / s0 - 1 / s[3]) / 2 * max(arb(0), la.cos(s[0]), key=float)).mid()) for s in slices]
    out = dict(chain=ch, L0=L0, u=float(u.mid()), c=float(c.mid()), rp=p["rp"], ncells=sum(len(r) for r in cells), max_ratio_D=ratio, G=float(Gmax.upper()),
               G_stiff_max=max(stiff_exact), G_plain_estimate=g_plain, N_arc_eps=float(Narc.upper()), F_int=float(Fmax.upper()), N_ball=float(Nball.lower()),
               ln_bound_over_ball_at_L0=float(la.log(bound0 / Nball).mid()), ln_n1=ln_n1, closes_at_L0=ok,
               J_FP=float(max(allJ[k] for k in allJ if k[0][0] == "F" and k[1][0] == "P").upper()),
               J_FC=float(max(allJ[k] for k in allJ if k[0][0] == "F" and k[1][0] == "C").upper()),
               J_FF=float(max(allJ[k] for k in allJ if k[0][0] == "F" and k[1][0] == "F").upper()),
               jac_ratio_min=jrmin, slices=[(float(s[0].mid()), float(s[1].upper())) for s in slices], sec=time.time() - t_start,
               weights=dict(cP=float(cP.mid()), cC=float(cC.mid())), radii={k: float(v.mid()) for k, v in R.items()})
    # planted amplification check on a few rays
    pl = []
    res = inner_residual(rep)
    for th in [float(x) for x in OPTS.get("rays", "0,0.4,0.8,1.2,1.6,1.8708").split(",")]:
        i = min(nth - 1, int(th / float((ALPHA / nth).mid())))
        amp = planted_amplification(rep, u, c, s0, min(th, float(ALPHA.lower())))
        Gi = float(slices[i][1].upper())
        pl.append(dict(theta=th, ln_amp=math.log(amp), G=Gi, ok=bool(amp <= math.exp(Gi))))
    out["inner_residual"] = res
    out["planted"] = pl
    if res > 1e-8:
        fails.append(f"{ch}: the transcription of the inner rates has residual {res:.2e} against the series")
    for r_ in pl:
        if not r_["ok"]:
            fails.append(f"{ch}: planted amplification e^{r_['ln_amp']:.2f} at theta {r_['theta']} exceeds e^G = e^{r_['G']:.2f}")
    print(f"{ch}: inner rates against the series: residual {res:.1e}; planted amplification ln A vs G: " +
          ", ".join(f"theta {r_['theta']}: {r_['ln_amp']:.2f} <= {r_['G']:.2f}" for r_ in pl))
    print(f"{ch}: L0 {L0}, u* {out['u']:.8f}, c {out['c']:.4f}, {out['ncells']} cells [{out['sec']:.0f} s]  G = {out['G']:.3f} "
          f"(its stiff part {out['G_stiff_max']:.3f}; without the weights about {out['G_plain_estimate']:.0f}), J_FP {out['J_FP']:.2f}, J_FC {out['J_FC']:.2f}, J_FF {out['J_FF']:.2f}")
    print(f"     N_arc eps = {out['N_arc_eps']:.3e}, forcing {out['F_int']:.3e}, N_ball {out['N_ball']:.3g}: "
          f"ln(bound/ball) at e^{{L0}} = {out['ln_bound_over_ball_at_L0']:.2f}; ln n1 = {ln_n1:.2f} (L0 = {L0}): closes at L0: {ok}; smallest J / numeric derivative at the cell centres {jrmin:.2f}")
    return out


def main():
    chains = OPTS.get("chains", "A,B,C,D").split(",")
    nth, nr = int(OPTS.get("nth", "96")), int(OPTS.get("nr", "4"))
    fails, rows = [], []
    for ch in chains:
        r = chain_G(ch, nth, nr, fails)
        rows.append(r)
        if r.get("ok") is False:
            continue
        if not r["closes_at_L0"]:
            fails.append(f"{ch}: the crude bound does not close at e^{{L0}}: n1 = e^{r['ln_n1']:.2f} (not an error: (M) then needs the continuation in n)")
    if "json" in OPTS:
        json.dump(dict(rows=rows, fails=fails, mutate=MUT, flint="0.9.0"), open(OPTS["json"], "w"), indent=1)
    if fails:
        print("FAILED:", "; ".join(fails))
        return 1
    print("all checks pass")
    return 0


if __name__ == "__main__":
    sys.exit(main())
