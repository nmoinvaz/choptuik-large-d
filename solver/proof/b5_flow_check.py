#!/usr/bin/env python3
"""A second computation of the exact-flow bound of b5_flow.py (B_chain.md section 16; review #366).

What it is. A VALUE with an error estimate (a step-halving difference), not a certificate. It shares with b5_flow.py none of
its code: not the formal series, the Jacobian, the integrator, the path or the panel arithmetic. It uses python-flint's acb ball
numbers at 256 bits only as a number type.
  model   the inner system of B5_inner.md section 1 at eps = 0, written from the equations (not from b5_formulas.py):
              P_z = Phi/(2z),  Phi = C Q - D P,  2 z^2 Q_z = C Phi + z (B0 P - D2 Q),  C_z = [C E0]/2,  E0 = [P P]/2,
          so  Phi_z = [C_z Q] + C Q_z - D P_z. State (P-1, P+1, Phi-1, Phi+1, C-2, C0, C+2).
  Y_in    the formal series of this system (own recursion), P(0) = 2F with F_{+-1} = -+ i A/2, C(0) = 1, evaluated as a
          polynomial of N terms (the truncation error is printed: the last term at |z| = u*)
  Jacobian  central differences of the vector field (step 1e-40 at 256 bits), no formulas
  flow    W' = J(z) z'(q) W along the path, by Gauss-Legendre collocation (10 stages, order 20), substeps with
          int ||J z'|| <= --hmax, and again with twice as many steps for the error estimate
  path    the ray arg z = pi/2 + 0.3 from |z| = z0 to u*, then the arc |z| = u* down to arg z = 0, its own panel count
Two numbers come out, both for  sum_mu x_Phi,mu / u*:
  chain   x_{k+1} = |T_k| x_k + int |X_k| Fb ds, panel by panel with the panels of b5_flow.py (|T| of the exact transition matrix
          of each panel): the recursion of the record, without its interval inflation
  fine    x = |M_total| x_0 + int |M_total M(p)^{-1}| Fb dp, the absolute value taken only once, at the end (the exact-flow bound;
          this is what n0_flow.py's sup row computes)
Shared inputs (data, read from the records): x_0 at z0 (B5(1) at the outer radius, the record's xs_data), the forcing constants
R_tot and RC_tot of B5(1), and the (H8) data and crude ball for the ThetaC term. Nothing of the integration.

    python3 b5_flow_check.py --out=/path/check.json [--ustar=0.00850084] [--flow=b5_flow_u0.0085.json]
                             [--jump=b5_jump_flow_u0.0085.json] [--b5=b5_bounds_k0.3_Z0.0089.json] [--nohalf] [--x0=7 values]
        exit 0 when the record's sum lies in [chain, 1.20 chain] (a bound above the value, and not loose: the bar 1.20 was set
        after the first run, which gave 1.149), the exact-flow sum is at most the record's, the step-halving change of
        both sums is below 1e-6, the series is converged and the path has no hole. Exit 1 otherwise. For u* = 0.0081 pass
        --ustar=0.0081 --flow=b5_flow_u0.0081.json --jump=b5_jump_flow.json --b5=b5_bounds_k0.3_Z0.0085.json
    --mutate=fastsign   sign of the fast term (Phi_z gets -Phi/(2z^2)):                    must exit 1
    --mutate=noforce    the Phi forcing density dropped:                                    must exit 1
    --mutate=dropP      the P <- Phi entries of the Jacobian zeroed (a wrong derivative):   must exit 1
    --mutate=hole       the panel list loses one panel (the path has a hole):               must exit 1
"""
import json
import math
import os
import sys
import time

from flint import acb, acb_mat, arb, ctx

import la  # the shared exp/pow of the proof folder (a number routine, none of b5_flow's code)

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
if MUT not in (None, "fastsign", "noforce", "dropP", "hole"):
    print(f"unknown mutation {MUT}")
    sys.exit(2)
ctx.prec = 256
I = acb(0, 1)
A_STAR, WF_STAR = "2.5421480475", "0.7769940136"        # the centre of Theorem A's box (stored values)
OMEGA = arb(WF_STAR) * 2 * arb.pi() / arb("1.64389375")
ODD, EVEN = (-1, 1), (-2, 0, 2)
S_ = {m: I * m * OMEGA for m in ODD}
D1 = {m: 1 + S_[m] for m in ODD}
D2 = {m: 2 + S_[m] for m in ODD}
KAPPA = arb("0.3")
ALPHA = arb.pi() / 2 + KAPPA


# ---------------------------------------------------------------------------------------------------------------------
# the model, from the equations
# ---------------------------------------------------------------------------------------------------------------------
def op_odd(Cc, X):
    """(C X)_mu = sum_nu C_nu X_{mu - nu}, mu = -+1, nu in {-2, 0, 2}: the product projected onto the odd harmonics"""
    return {1: Cc[0] * X[1] + Cc[2] * X[-1], -1: Cc[0] * X[-1] + Cc[-2] * X[1]}


def even_prod(a, b):
    """[a b] on the even harmonics -2, 0, 2 (the +-4 term is dropped)"""
    return {-2: a[-2] * b[0] + a[0] * b[-2], 0: a[0] * b[0] + a[-2] * b[2] + a[2] * b[-2], 2: a[2] * b[0] + a[0] * b[2]}


def E0_of(P):
    return {2: P[1] * P[1] / 2, 0: P[1] * P[-1], -2: P[-1] * P[-1] / 2}


def field(z, Y):
    """dY/dz of the eps = 0 system, Y = [P-1, P+1, Phi-1, Phi+1, C-2, C0, C+2]"""
    P = {-1: Y[0], 1: Y[1]}
    Ph = {-1: Y[2], 1: Y[3]}
    Cc = {-2: Y[4], 0: Y[5], 2: Y[6]}
    E0 = E0_of(P)
    CE = even_prod(Cc, E0)
    Cz = {k: CE[k] / 2 for k in EVEN}
    # Q = C^{-1}(Phi + D P): 2 x 2 solve
    rhs = {m: Ph[m] + D1[m] * P[m] for m in ODD}
    a, b, c, d = Cc[0], Cc[2], Cc[-2], Cc[0]               # [[ (1,1), (1,-1) ], [ (-1,1), (-1,-1) ]] acts on (X1, X-1)
    det = a * d - b * c
    Q = {1: (d * rhs[1] - b * rhs[-1]) / det, -1: (a * rhs[-1] - c * rhs[1]) / det}
    CPh = op_odd(Cc, Ph)
    B0P = op_odd(CE, P)
    Qz = {m: (CPh[m] + z * (B0P[m] - D2[m] * Q[m])) / (2 * z * z) for m in ODD}
    Pz = {m: Ph[m] / (2 * z) for m in ODD}
    CzQ = op_odd(Cz, Q)
    CQz = op_odd(Cc, Qz)
    Phz = {m: CzQ[m] + CQz[m] - D1[m] * Pz[m] for m in ODD}
    if MUT == "fastsign":
        for m in ODD:
            Phz[m] = Phz[m] - 2 * Ph[m] / (2 * z * z)        # Phi/(2z^2) enters with the wrong sign
    return [Pz[-1], Pz[1], Phz[-1], Phz[1], Cz[-2], Cz[0], Cz[2]]


def jac(z, Y):
    h = arb("1e-40")
    out = acb_mat(7, 7)
    for k in range(7):
        Yp, Ym = list(Y), list(Y)
        Yp[k] = Yp[k] + h
        Ym[k] = Ym[k] - h
        fp, fm = field(z, Yp), field(z, Ym)
        for i in range(7):
            out[i, k] = (fp[i] - fm[i]) / (2 * h)
    if MUT == "dropP":                                       # the P <- Phi coupling of the Jacobian removed
        out[0, 2] = acb(0)
        out[1, 3] = acb(0)
    return out


# ---------------------------------------------------------------------------------------------------------------------
# the formal series
# ---------------------------------------------------------------------------------------------------------------------
def series(A, N):
    """coefficients d_j[mu], s_j[mu], g_j[nu], j < N, of P, Q, C in z (z = xi^2)"""
    d = [dict.fromkeys(ODD, acb(0)) for _ in range(N)]
    s = [dict.fromkeys(ODD, acb(0)) for _ in range(N)]
    g = [dict.fromkeys(EVEN, acb(0)) for _ in range(N)]
    d[0] = {1: -I * A, -1: I * A}
    g[0] = {-2: acb(0), 0: acb(1), 2: acb(0)}
    s[0] = {m: D1[m] * d[0][m] for m in ODD}

    def conv_C_X(j, Xs, imax, jmin):
        """sum_{i} g_{j-i} (x) X_i for i in [jmin, imax], projected odd"""
        out = {1: acb(0), -1: acb(0)}
        for i in range(jmin, imax + 1):
            r = op_odd(g[j - i], Xs[i])
            for m in ODD:
                out[m] = out[m] + r[m]
        return out

    def E0_coef(jj):                                        # coefficient jj of E0 = [P P]/2
        o = {k: acb(0) for k in EVEN}
        for i in range(jj + 1):
            e = E0_of_pair(d[i], d[jj - i])
            for k in EVEN:
                o[k] = o[k] + e[k]
        return o

    def CE_coef(jj, E0c):                                   # coefficient jj of [C E0]
        o = {k: acb(0) for k in EVEN}
        for i in range(jj + 1):
            e = even_prod(g[i], E0c[jj - i])
            for k in EVEN:
                o[k] = o[k] + e[k]
        return o

    def B0P_coef(jj, CEc):                                  # coefficient jj of [[C E0] P] (odd)
        o = {1: acb(0), -1: acb(0)}
        for i in range(jj + 1):
            r = op_odd(CEc[i], d[jj - i])
            for m in ODD:
                o[m] = o[m] + r[m]
        return o

    E0c, CEc = [], []
    for j in range(1, N):
        # C_z = [C E0]/2: j g_j = [C E0]_{j-1}/2
        E0c.append(E0_coef(j - 1))
        CEc.append(CE_coef(j - 1, E0c))
        for k in EVEN:
            g[j][k] = CEc[j - 1][k] / (2 * j)
        # 2 j d_j = 2 (j-1) s_{j-1} - sum_{i=1}^{j-1} g_{j-i} (x) Phi_i - (B0 P)_{j-1} + D2 s_{j-1},  Phi_i = 2 i d_i
        Phis = [{m: 2 * i * d[i][m] for m in ODD} for i in range(j)]
        acc = conv_C_X(j, Phis, j - 1, 1)
        b0 = B0P_coef(j - 1, CEc)
        for m in ODD:
            d[j][m] = (2 * (j - 1) * s[j - 1][m] - acc[m] - b0[m] + D2[m] * s[j - 1][m]) / (2 * j)
        # Phi = C Q - D P at order j:  s_j = (D + 2j) d_j - sum_{i<j} g_{j-i} (x) s_i
        accs = conv_C_X(j, s, j - 1, 0)
        for m in ODD:
            s[j][m] = (D1[m] + 2 * j) * d[j][m] - accs[m]
    return d, s, g


def E0_of_pair(p, q):
    """coefficient pairing of [P P]/2: the product P_i P_k of two coefficient dicts, halved"""
    return {2: p[1] * q[1] / 2, 0: (p[1] * q[-1] + p[-1] * q[1]) / 2, -2: p[-1] * q[-1] / 2}


def poly_eval(coefs, z):
    out = {k: acb(0) for k in coefs[0]}
    for c in reversed(coefs):
        for k in out:
            out[k] = out[k] * z + c[k]
    return out


def Y_in(ser, z, N):
    d, s, g = ser
    P = poly_eval(d[:N], z)
    C = poly_eval(g[:N], z)
    # Phi = 2 z P_z
    dd = [{m: 2 * j * d[j][m] for m in ODD} for j in range(N)]
    Ph = poly_eval(dd, z)
    return [P[-1], P[1], Ph[-1], Ph[1], C[-2], C[0], C[2]]


# ---------------------------------------------------------------------------------------------------------------------
# Gauss-Legendre collocation
# ---------------------------------------------------------------------------------------------------------------------
def ipow(x, n):
    out = x * 0 + 1
    for _ in range(n):
        out = out * x
    return out


def gl_tables(s):
    import mpmath as mp
    mp.mp.dps = 90
    from flint import arb as _arb
    ctx_prec = ctx.prec
    ctx.prec = 300
    xs = [mp.mpf(_arb.legendre_p_root(s, k).mid().str(80, radius=False)) for k in range(s)]
    ctx.prec = ctx_prec
    xs = sorted(xs)
    c = [(x + 1) / 2 for x in xs]
    # weights and a_ij from the Lagrange basis on the nodes c (monomial coefficients by a Vandermonde solve)
    V = mp.matrix(s, s)
    for i in range(s):
        for k in range(s):
            V[i, k] = ipow(c[i], k)
    Vinv = V ** -1                                           # column j of Vinv: coefficients of l_j
    a = [[sum(Vinv[k, j] * ipow(c[i], k + 1) / (k + 1) for k in range(s)) for j in range(s)] for i in range(s)]
    b = [sum(Vinv[k, j] / (k + 1) for k in range(s)) for j in range(s)]
    tof = lambda v: arb(mp.nstr(v, 60))
    return [tof(v) for v in c], [[tof(v) for v in row] for row in a], [tof(v) for v in b]


class Path:
    def __init__(self, z0, ustar, hU, hth):
        self.ea = la.cexp(I * ALPHA)
        self.Ua, self.Uu, self.u = 1 / arb(z0), 1 / arb(ustar), arb(ustar)
        nr = max(1, int(math.ceil(float(self.Ua - self.Uu) / hU)))
        na = max(1, int(math.ceil(float(ALPHA) / hth)))
        self.panels = [("ray", self.Ua - (self.Ua - self.Uu) * k / nr, self.Ua - (self.Ua - self.Uu) * (k + 1) / nr) for k in range(nr)]
        self.panels += [("arc", ALPHA - ALPHA * k / na, ALPHA - ALPHA * (k + 1) / na) for k in range(na)]
        if MUT == "hole":
            del self.panels[len(self.panels) // 3]

    def zq(self, panel, q):
        """z and dz/dq at q in [0, 1] of a panel"""
        kind, va, vb = panel
        if kind == "ray":
            U = va + (vb - va) * q
            return self.ea / U, -self.ea / (U * U) * (vb - va)
        th = va + (vb - va) * q
        z = self.u * la.cexp(I * th)
        return z, I * z * (vb - va)


TRACE = []


def absm(M):
    return [[float(abs(M[i, j]).mid()) for j in range(7)] for i in range(7)]


def main():
    t0 = time.time()
    ustar = OPTS.get("ustar", "0.00850084")
    z0 = OPTS.get("z0", "0.002")
    N = int(OPTS.get("N", "40"))
    flow = json.load(open(os.path.join(HERE, OPTS.get("flow", "b5_flow_u0.0085.json"))))
    jump = json.load(open(os.path.join(HERE, OPTS.get("jump", "b5_jump_flow_u0.0085.json"))))
    b5 = json.load(open(os.path.join(HERE, OPTS.get("b5", "b5_bounds_k0.3_Z0.0089.json"))))[0]
    # shared inputs
    x0 = [float(v) for v in flow["xs_data"][:7]]
    x0[2] *= float(z0)
    x0[3] *= float(z0)
    if "x0" in OPTS:
        x0 = [float(v) for v in OPTS["x0"].split(",")]       # data at z0 given directly (7 values, Phi already times z0)
    Rtot, RCt = flow["R_tot"], flow["RC_tot"]
    delta = jump["delta"]
    ss = b5["supersolution"]
    xv = max(float(ss["forcing"]["x"][c]) + sum(delta[b] * float(ss[f"unit_{b}"]["x"][c]) for b in "PFCv") for c in ("v-2", "v+0", "v+2"))
    pad = float(OPTS.get("cpad", "0.6"))                      # B5(1)'s cell adds 0.2 to each of the 3 C components
    path = Path(z0, ustar, float(OPTS.get("dU", "16")), float(OPTS.get("dth", "0.15")))
    gap = 0.0
    for p1, p2 in zip(path.panels, path.panels[1:]):
        gap = max(gap, float(abs(path.zq(p1, arb(1))[0] - path.zq(p2, arb(0))[0]).mid()))
    gap = max(gap, float(abs(path.zq(path.panels[-1], arb(1))[0] - arb(ustar)).mid()))
    gap = max(gap, float(abs(path.zq(path.panels[0], arb(0))[0] - path.ea * arb(z0)).mid()))
    A = arb(A_STAR)
    ser = series(A, N)
    zmax = arb(ustar)
    last = max(float(abs(ser[0][N - 1][m]).mid()) for m in ODD) * float(la.pow_arb(zmax, arb(N - 1)).mid())
    print(f"series: N = {N}, last term at |z| = u*: {last:.2e}  (P scale ~ 2.5)  [{time.time() - t0:.0f} s]", flush=True)
    # the series satisfies the field: P_z = Phi/(2z) and the residual of Q at a test point
    zt = acb("0.004", "0.003")
    Yt = Y_in(ser, zt, N)
    Yt2 = Y_in(ser, zt, N - 4)
    dif = max(float(abs(a - b).mid()) for a, b in zip(Yt, Yt2))
    print(f"series: N vs N - 4 at a test point: {dif:.2e}", flush=True)
    # derivative of the polynomial against the field (the series solves the ODE)
    ht = arb("1e-30")
    Yp, Ym = Y_in(ser, zt + ht, N), Y_in(ser, zt - ht, N)
    fd = [(a - b) / (2 * ht) for a, b in zip(Yp, Ym)]
    fv = field(zt, Yt)
    res = max(float(abs(a - b).mid()) / (1 + float(abs(b).mid())) for a, b in zip(fd, fv))
    print(f"series: |dY/dz - field(Y)| relative at a test point: {res:.2e}", flush=True)
    c_, a_tab, b_tab = gl_tables(10)
    hmax = float(OPTS.get("hmax", "1.5"))
    ns = len(c_)

    def run(mult):
        xchain = list(x0)
        Mtot = acb_mat(7, 7)
        for i in range(7):
            Mtot[i, i] = 1
        nodes = []                                           # (M_global at a node, weight, density vector)
        trace = []
        for pk, panel in enumerate(path.panels):
            hn = 0.0
            for q in (0, 0.5, 1):
                z, dz = path.zq(panel, arb(q))
                Jm = jac(z, Y_in(ser, z, N)) * dz
                hn = max(hn, max(sum(float(abs(Jm[i, j]).mid()) for j in range(7)) for i in range(7)))
            m = max(1, int(math.ceil(hn / hmax))) * mult
            T = acb_mat(7, 7)
            for i in range(7):
                T[i, i] = 1
            Mloc = []
            for st in range(m):
                qa, hq = arb(st) / m, arb(1) / m
                Bs = []
                for i in range(ns):
                    z, dz = path.zq(panel, qa + hq * c_[i])
                    Bs.append((jac(z, Y_in(ser, z, N)) * dz, z, dz))
                # stage equations  M_i = T + h sum_j a_ij B_j M_j : one (7 ns) solve with 7 right-hand sides
                G = acb_mat(7 * ns, 7 * ns)
                for i in range(ns):
                    for j in range(ns):
                        blk = Bs[j][0] * (hq * a_tab[i][j])
                        for r in range(7):
                            for cc in range(7):
                                G[7 * i + r, 7 * j + cc] = (1 if (i == j and r == cc) else 0) - blk[r, cc]
                rhs = acb_mat(7 * ns, 7)
                for i in range(ns):
                    for r in range(7):
                        for cc in range(7):
                            rhs[7 * i + r, cc] = T[r, cc]
                Ssol = G.solve(rhs)
                Tn = acb_mat(T)
                for j in range(ns):
                    Mj = acb_mat(7, 7)
                    for r in range(7):
                        for cc in range(7):
                            Mj[r, cc] = Ssol[7 * j + r, cc]
                    Tn = Tn + Bs[j][0] * Mj * (hq * b_tab[j])
                    Mloc.append((Mj, hq * b_tab[j], Bs[j][1], Bs[j][2]))
                T = Tn
            hk = [0.0] * 7
            nodes_p = []
            for (Mj, w, z, dz) in Mloc:
                X = T * Mj.inv()                             # X(end <- node)
                dz_abs, zabs = float(abs(dz).mid()), float(abs(z).mid())
                cA = Rtot * dz_abs / zabs
                Csum = sum(float(abs(v).mid()) for v in Y_in(ser, z, N)[4:7]) + pad
                RcC = RCt + xv * Csum / 2
                dens = [0.0, 0.0, cA, cA, RcC * dz_abs, RcC * dz_abs, RcC * dz_abs]
                if MUT == "noforce":
                    dens[2] = dens[3] = 0.0
                Xa, wf = absm(X), float(w.mid())
                for i in range(7):
                    hk[i] += wf * sum(Xa[i][j] * dens[j] for j in range(7))
                nodes_p.append((Mj, wf, dens))
            Ta = absm(T)
            xchain = [sum(Ta[i][j] * xchain[j] for j in range(7)) + hk[i] for i in range(7)]
            nodes.append(([(T * Mj.inv(), wf, dens) for (Mj, wf, dens) in nodes_p], T))
            Mtot = T * Mtot
            trace.append([float(v) for v in xchain])
            if mult == 1 and (pk % 6 == 0 or pk == len(path.panels) - 1):
                print(f"  panel {pk + 1}/{len(path.panels)} {panel[0]}  steps {m}  int|A| {hn:.1f}  x_Phi {xchain[2]:.5g} {xchain[3]:.5g}  [{time.time() - t0:.0f} s]", flush=True)
        Ma = absm(Mtot)
        xf = [sum(Ma[i][j] * x0[j] for j in range(7)) for i in range(7)]
        suf = acb_mat(7, 7)                                  # product of the later panels' transition matrices
        for i in range(7):
            suf[i, i] = 1
        for (plist, Tk) in reversed(nodes):
            for (Xk, wf, dens) in plist:
                Ka = absm(suf * Xk)
                for i in range(7):
                    xf[i] += wf * sum(Ka[i][j] * dens[j] for j in range(7))
            suf = suf * Tk
        TRACE[:] = trace
        return xchain, xf

    us = float(ustar)
    xc1, xf1 = run(1)
    print(f"mult 1 done [{time.time() - t0:.0f} s]", flush=True)
    xc2, xf2 = run(2) if "nohalf" not in OPTS else (xc1, xf1)
    sumc = lambda x: (x[2] + x[3]) / us
    rec_sum = flow["xPhi_sum"]
    out = dict(ustar=us, N=N, series_last_term=last, series_N_vs_N4=dif, series_field_residual=res, panels=len(path.panels),
               chain=sumc(xc1), chain_half=sumc(xc2), fine=sumc(xf1), fine_half=sumc(xf2),
               chain_comps=[x / us if i in (2, 3) else x for i, x in enumerate(xc1)], x0=x0, Rtot=Rtot, RCt=RCt, xv=xv,
               record_sum=rec_sum, record_over_chain=rec_sum / sumc(xc1), record_over_fine=rec_sum / sumc(xf1),
               halving_change=max(abs(sumc(xc1) - sumc(xc2)) / sumc(xc1), abs(sumc(xf1) - sumc(xf2)) / sumc(xf1)),
               trace=TRACE, sec=round(time.time() - t0, 1), mutate=MUT, time_utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()))
    bad = []
    if not out["halving_change"] < 1e-6:
        bad.append(f"step halving changes the sums by {out['halving_change']:.2e}")
    if not (1.0 <= out["record_over_chain"] <= 1.20):
        bad.append(f"the record's sum is {out['record_over_chain']:.4f} times the chain value (bar: in [1, 1.20])")
    if not out["record_over_fine"] >= 1.0:
        bad.append(f"the record's sum is below the fine bound ({out['record_over_fine']:.4f})")
    if not (last < 1e-20 and res < 1e-15 and dif < 1e-15):
        bad.append("the series is not converged enough")
    if gap > 1e-30:
        bad.append(f"the path has a hole: endpoints differ by {gap:.2e}")
    out["ok"] = not bad
    if "out" in OPTS:
        json.dump(out, open(OPTS["out"], "w"), indent=1)
    for k in ("chain", "chain_half", "fine", "fine_half", "record_sum", "record_over_chain", "record_over_fine", "halving_change"):
        print(f"{k}: {out[k]:.8g}")
    if bad:
        for b in bad:
            print("FAIL: " + b)
        print(f"MUTATION {MUT}: caught (exit 1)" if MUT else "checks: FAIL")
        return 1
    print("checks: PASS" + (f"   [MUTATION {MUT}: NOT caught]" if MUT else ""))
    return 3 if MUT else 0


if __name__ == "__main__":
    sys.exit(main())
