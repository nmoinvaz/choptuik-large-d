#!/usr/bin/env python3
"""One window of the cone flow in ball arithmetic (proof/EXISTENCE_CONE.md, stage 3): a Taylor candidate in the time
variable tau with Chebyshev coefficients in s, and an enclosure of its residual on E_eta_a x [0, w].

x(tau) = sum_{i<=K} x_i tau^i, x_i = (q_i, W_i). The candidate is built order by order (x_{i+1} = (Lg x_i + N_i)/(i+1),
N_i from the cone functions of x_0..x_i, each solved at the midpoints with the order-0 operators). The enclosure pass then
recomputes every cone function as a series of ball polynomials, bounds each candidate's defect by the lemmas B4(a)-(c)
and B6 of the note, and evaluates the residual  r = d/dtau x - Lg x - N(x).  The norm of a series is
sum_i ||f_i|| w^i + rt, with ||f_i|| the sup bound on E_eta_a of cone_cert_window.F; rt bounds what the series leaves out
(orders above K and the lemma bounds).

Needs only python-flint 0.9.0 (arb) and numpy; cone_core (float64) is used for the comparison only.

From solver/proof:
  python3 cone_cert_series.py --D=4 --n=100 --K=8 --cut=12 --npz=PATH [--prec=256] [--wscale=1] [--n2=N2]
Controls (exit 1 with a FAIL line): --mutate=coef (a coefficient of the equations off by 1e-6), --mutate=tail (the
remainder of every product dropped; needs --n2), and an npz of another D.
"""
import os
import sys
import time

import numpy as np
from flint import arb, arb_mat, arb_poly, ctx, fmpq, fmpq_mat
import flint

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cone_cert_window as cw  # noqa: E402
from cone_cert_window import F, Space, arg, fail, frac, mulmat, up  # noqa: E402

MUT = cw.MUT


# ------------------------------------------------------------------------------------------- midpoint helpers
def zeros(n1):
    return [arb(0)] * n1


def mid(v):
    return [arb(x.mid()) for x in v]


def vadd(a, b):
    return [x + y for x, y in zip(a, b)]


def vsub(a, b):
    return [x - y for x, y in zip(a, b)]


def vscale(a, s):
    return [x * s for x in a]


def mv(M, v):
    return mid((M * arb_mat(len(v), 1, v)).entries())


def pmul(S, a, b):
    """Truncated Chebyshev product of two coefficient lists at the midpoints."""
    n = S.n
    if all(x == 0 for x in a) or all(x == 0 for x in b):
        return zeros(n + 1)

    def lau(c):
        L = [arb(0)] * (2 * n + 1)
        L[n] = c[0]
        for m in range(1, n + 1):
            L[n + m] = c[m] / 2
            L[n - m] = c[m] / 2
        return arb_poly(L)

    P = lau(a) * lau(b)
    return mid([P[2 * n]] + [2 * P[2 * n + m] for m in range(1, n + 1)])


def conv(S, a, b, i, lo=0):
    """sum_{m=lo}^{i} a_m b_{i-m} (lists of coefficient lists)."""
    out = zeros(S.n + 1)
    for m in range(lo, i + 1):
        out = vadd(out, pmul(S, a[m], b[i - m]))
    return out


class Ops:
    """Exact operator matrices of a Space, as arb_mats, and the midpoint multiplications by s."""

    def __init__(self, S):
        self.S = S
        n1 = S.n + 1
        k = S.k
        self.A = lambda p: S.A(p)
        sc, h = arb(S.sc.p) / S.sc.q, arb(S.h.p) / S.h.q
        self.s = [sc, h] + [arb(0)] * (n1 - 2)
        self.Ms = mulmat(S, self.s)
        self.A1, self.A0 = S.A(fmpq(1)), S.A(fmpq(0))
        self.Ak2, self.Akh, self.Akk, self.Akk1 = S.A(k - 2), S.A(k / 2 - 1), S.A(k), S.A(k - 1)
        self.sA0 = self.Ms * self.A0
        # Lg = d/ds((1 - s) x) = (1 - s) x' - x, exact in the power basis
        Dp, Up = fmpq_mat(n1, n1), fmpq_mat(n1, n1)
        for j in range(1, n1):
            Dp[j - 1, j] = j
        Sh = fmpq_mat(n1, n1)
        for j in range(n1 - 1):
            Sh[j + 1, j] = 1
        I = fmpq_mat(n1, n1)
        for j in range(n1):
            I[j, j] = 1
        self.Lg = arb_mat(S.P2C * ((I - Sh) * Dp - I) * S.B)

    def times_s(self, v):
        return mv(self.Ms, v)


def divs_mid(S, ops, v):
    """(v - v(0)) / s at the midpoints."""
    v0 = S.at0(v)
    c = list(v)
    c[0] = c[0] - v0
    return mv(S.divs_mat(), c)


def lu_mat(n1, diag_add, M):
    """I*diag_add + M as an arb_mat."""
    R = arb_mat(n1, n1)
    for i in range(n1):
        R[i, i] = arb(diag_add)
    return R + M


def solve_vec(M, rhs):
    n1 = M.nrows()
    return mid(M.solve(arb_mat(n1, 1, rhs)).entries())


def sweep(S, ops, x0q, x0W, K, chat0):
    """The candidate x_0..x_K and the cone-function series of the midpoints; returns a dict of lists of vectors."""
    n1 = S.n + 1
    k = S.k
    pk = arb(k.p) / k.q
    kq = lambda z: arb(z.p) / z.q
    q, W = [x0q], [x0W]
    P, PP, sPP, ch, c, kap, chi, w, beta, Z, Mh, PB, Q = ([] for _ in range(13))
    one = [arb(1)] + zeros(n1 - 1)
    t0 = time.time()
    for i in range(K + 1):
        P.append(mv(ops.A1, q[i]))
        PP.append(conv(S, P, P, i))
        sPP.append(ops.times_s(PP[i]))
        if i == 0:
            cc = list(chat0)
            for it in range(40):
                sc_ = ops.times_s(cc)
                rhs = mv(ops.A1, vsub(vadd(W[0], ops.times_s(pmul(S, W[0], cc))),
                                      vadd(vscale(sPP[0], 2 / pk), ops.times_s(pmul(S, cc, cc)))))
                res = vsub(rhs, cc)
                Mk = mulmat(S, vsub(W[0], vscale(cc, 2)))
                J = lu_mat(n1, 1, -(ops.A1 * ops.Ms * Mk))
                d = solve_vec(J, res)
                cc = vadd(cc, d)
                if max(abs(float(e)) for e in d) < 1e-60 and it > 2:
                    break
            ch.append(cc)
        else:
            ch.append(zeros(n1))
            u = vadd(W[i], ops.times_s(vsub(conv(S, W, ch, i), vadd(vscale(PP[i], 2 / pk), conv(S, ch, ch, i)))))
            ch[i] = solve_vec(J0r, mv(ops.A1, u))
        if i == 0:
            kap0 = vsub(W[0], vscale(ch[0], 2))
            J0r = lu_mat(n1, 1, -(ops.A1 * ops.Ms * mulmat(S, kap0)))
        c.append(ops.times_s(ch[i]))
        kap.append(vsub(W[i], vscale(ch[i], 2)))
        # chi
        if i == 0:
            L2 = lu_mat(n1, 1, -(ops.sA0 * mulmat(S, kap[0])))
            chi.append(solve_vec(L2, one))
        else:
            chi.append(zeros(n1))
            chi[i] = solve_vec(L2, mv(ops.sA0, conv(S, kap, chi, i, lo=1)))
        # beta
        if i == 0:
            L3 = lu_mat(n1, 1, ops.Ak2 * mulmat(S, c[0]) * pk)
        r3 = vscale(mv(ops.Ak2, chi[i]), pk - 1)
        if i > 0:
            beta.append(zeros(n1))
            r3 = vsub(r3, vscale(mv(ops.Ak2, conv(S, c, beta, i, lo=1)), pk))
            beta[i] = solve_vec(L3, r3)
        else:
            beta.append(solve_vec(L3, r3))
        # Z
        if i == 0:
            L4 = lu_mat(n1, 1, ops.Akh * mulmat(S, c[0]) * (pk / 2))
        bP_i = conv(S, beta, P, i)
        r4 = vscale(mv(ops.Akh, bP_i), pk / 2)
        Z.append(zeros(n1))
        if i > 0:
            r4 = vsub(r4, vscale(mv(ops.Akh, conv(S, c, Z, i, lo=1)), pk / 2))
        Z[i] = solve_vec(L4, r4)
        # 1/chi
        if i == 0:
            Mchi0 = mulmat(S, chi[0])
            w.append(solve_vec(Mchi0, one))
        else:
            w.append(zeros(n1))
            w[i] = solve_vec(Mchi0, vscale(conv(S, chi, w, i, lo=1), -1))
        PB.append(conv(S, PP, beta, i))
        Q.append(conv(S, PB, w, i))
        if i == 0:
            L5 = lu_mat(n1, 1, ops.Akk * mulmat(S, c[0]) * (pk - 1))
        r5 = vscale(mv(ops.Akk, Q[i]), 2 / pk)
        Mh.append(zeros(n1))
        if i > 0:
            r5 = vsub(r5, vscale(mv(ops.Akk, conv(S, c, Mh, i, lo=1)), pk - 1))
        Mh[i] = solve_vec(L5, r5)
        # N_i
        kc = conv(S, kap, chi, i)
        chihat_i = mv(ops.A0, kc)
        cb_i = conv(S, ch, beta, i)
        betahat_i = mv(ops.Akk1, vsub(vscale(chihat_i, pk - 1), vscale(cb_i, pk)))
        betap_i = vsub(vscale(vsub(chihat_i, betahat_i), pk - 1), vscale(cb_i, pk))
        if i == 0:
            hats = dict(chihat=[], betahat=[], betap=[], cp=[], G=[], qm2P=[])
        hats["chihat"].append(chihat_i)
        hats["betahat"].append(betahat_i)
        hats["betap"].append(betap_i)
        cp_i = vsub(vsub(vadd(W[i], conv(S, W, c, i)), vscale(sPP[i], 2 / pk)), vadd(ch[i], conv(S, ch, c, i)))
        hats["cp"].append(cp_i)
        G_i = vsub(vsub(bP_i, Z[i]), conv(S, c, Z, i))
        hats["G"].append(G_i)
        qm = vsub(q[i], vscale(P[i], 2))
        hats["qm2P"].append(qm)
        Zp_i = divs_mid(S, ops, vscale(G_i, pk / 2))
        Pp_i = divs_mid(S, ops, qm)
        coefN = 1 + (arb("1e-6") if MUT == "coef" else 0)
        inner = vsub(vadd(conv(S, hats["betap"], P, i), conv(S, hats["betahat"], hats["qm2P"], i)),
                     vadd(conv(S, hats["cp"], Z, i), vscale(conv(S, ch, hats["G"], i), pk / 2)))
        Nq_i = vadd(vscale(inner, pk / 2 * coefN), vscale(vsub(Pp_i, Zp_i), pk / 2 - 1))
        NW_i = vadd(vscale(conv(S, Z, P, i), -2), vscale(conv(S, chi, Mh, i), pk * (pk - 1)))
        if i < K:
            q.append(vscale(vadd(mv(ops.Lg, q[i]), Nq_i), arb(1) / (i + 1)))
            W.append(vscale(vadd(mv(ops.Lg, W[i]), NW_i), arb(1) / (i + 1)))
    return dict(q=q, W=W, P=P, ch=ch, chi=chi, beta=beta, Z=Z, Mh=Mh, w=w, time=time.time() - t0)


# ------------------------------------------------------------------------------------------- series of F
class TF:
    """sum_{i<=K} f_i tau^i + (unknown function bounded by rt), tau in [0, wl]; norm sum ||f_i|| wl^i + rt."""

    def __init__(self, S, wl, f, rt=None):
        self.S, self.wl = S, wl
        self.f = f
        self.rt = arb(0) if rt is None else rt
        self._n = None

    @property
    def K(self):
        return len(self.f) - 1

    def wp(self):
        return [(self.wl ** i).upper() for i in range(self.K + 1)]

    def terms(self):
        if self._n is None:
            ws = self.wp()
            self._n = [(fi.norm() * ws[i]).upper() for i, fi in enumerate(self.f)]
        return self._n

    def norm(self):
        t = arb(0)
        for x in self.terms():
            t += x
        return (t + self.rt).upper()

    def pnorm(self):
        ws = self.wp()
        t = arb(0)
        for i, fi in enumerate(self.f):
            t += fi.pnorm() * ws[i]
        return t.upper()

    def mk(self, f, rt):
        return TF(self.S, self.wl, f, rt.upper())

    def __add__(self, o):
        if not isinstance(o, TF):
            f = list(self.f)
            f[0] = f[0] + o
            return self.mk(f, self.rt)
        return self.mk([a + b for a, b in zip(self.f, o.f)], self.rt + o.rt)

    __radd__ = __add__

    def __neg__(self):
        return self.mk([-a for a in self.f], self.rt)

    def __sub__(self, o):
        return self + (-o if isinstance(o, TF) else -arb(o))

    def scale(self, a):
        a = a if isinstance(a, arb) else arb(a)
        return self.mk([x.scale(a) for x in self.f], up(a) * self.rt)

    def op(self, p):
        nrm = (1 / (arb(p.p) / p.q + 1)).upper()
        return self.mk([x.op(p) for x in self.f], nrm * self.rt)

    def times_s(self):
        return self.mk([x.times_s() for x in self.f], self.S.sbar * self.rt)

    def divs(self):
        m = self.S.min_abs_s()
        return self.mk([x.divs() for x in self.f], self.rt / m)

    def __mul__(self, o):
        if not isinstance(o, TF):
            return self.scale(o)
        K = self.K
        out = []
        for i in range(K + 1):
            acc = None
            for a in range(i + 1):
                t = self.f[a] * o.f[i - a]
                acc = t if acc is None else acc + t
            out.append(acc)
        na, nb = self.terms(), o.terms()
        Na, Nb = sum(na, arb(0)), sum(nb, arb(0))
        pairs = arb(0)
        for a in range(K + 1):
            for b in range(K + 1 - a, K + 1):
                pairs += na[a] * nb[b]
        rest = (pairs + self.rt * Nb + Na * o.rt + self.rt * o.rt).upper()
        if MUT == "tail":
            rest = arb(0)
        return self.mk(out, rest)

    __rmul__ = __mul__


def tf_of(S, wl, series, rt=None):
    return TF(S, wl, [F(S, v) for v in series], rt)


def enclose(S, ops, wl, sw):
    """Defect-bounded cone functions and the residual of the candidate; returns a dict of TF and the report."""
    K = len(sw["q"]) - 1
    k = S.k
    pk = arb(k.p) / k.q
    kq = lambda z: arb(z.p) / z.q
    q, W = tf_of(S, wl, sw["q"]), tf_of(S, wl, sw["W"])
    Psi = q.op(fmpq(1))
    PP = Psi * Psi
    sPP = PP.times_s()
    A1 = fmpq(1)
    ch_t = tf_of(S, wl, sw["ch"])
    sch = ch_t.times_s()
    dRic = (W * (sch + 1) - sPP.scale(2 / pk) - sch * ch_t).op(A1) - ch_t
    kapt = W - ch_t.scale(2)
    Gk = (2 * kapt.op(fmpq(0)).times_s().norm()).exp().upper()
    AA = (dRic.norm() * (1 + S.sbar * kapt.norm() * Gk / 3)).upper()
    BB = (S.sbar * Gk / 3).upper()
    cond = (4 * AA * BB).upper()
    if not cond < 1:
        fail("riccati_cond", f"4AB = {float(cond):.3e} (|d| {float(dRic.norm()):.3e})")
    rep = dict(riccati_defect=dRic.norm(), riccati_cond=cond)
    chat = tf_of(S, wl, sw["ch"], (2 * AA).upper())
    c = chat.times_s()
    kap = W - chat.scale(2)
    chi_t = tf_of(S, wl, sw["chi"])
    d_chi = (kap * chi_t).op(fmpq(0)).times_s() + 1 - chi_t
    Gk2 = (2 * kap.op(fmpq(0)).times_s().norm()).exp().upper()
    e_chi = (d_chi.norm() * (1 + S.sbar * kap.norm() * Gk2)).upper()
    chi = tf_of(S, wl, sw["chi"], e_chi)
    Ga = (2 * chat.op(fmpq(0)).times_s().norm()).exp().upper()
    cn = c.norm()

    def bound(j, ell, g, yt):
        lq = arb(ell.p) / ell.q
        pj = arb(j.p) / j.q
        d = (g - c * yt.scale(lq)).op(j) - yt
        return (d.norm() * (1 + lq * cn * (Ga ** lq) / (pj + 1))).upper()

    kk = k
    km2, kh, kk1 = k - 2, k / 2 - 1, k - 1
    bt = tf_of(S, wl, sw["beta"])
    e_b = bound(km2, kk, chi.scale(pk - 1), bt)
    beta = tf_of(S, wl, sw["beta"], e_b)
    Zt = tf_of(S, wl, sw["Z"])
    e_Z = bound(kh, k / 2, (beta * Psi).scale(pk / 2), Zt)
    Zc = tf_of(S, wl, sw["Z"], e_Z)
    wt = tf_of(S, wl, sw["w"])
    dw = (chi * wt - 1).norm()
    if not dw < 1:
        fail("inv_chi", f"defect {float(dw):.3e}")
    e_w = (wt.pnorm() * dw / (1 - dw)).upper()
    ichi = tf_of(S, wl, sw["w"], e_w)
    Mt = tf_of(S, wl, sw["Mh"])
    e_M = bound(kk, kk1, (PP * beta * ichi).scale(2 / pk), Mt)
    Mc = tf_of(S, wl, sw["Mh"], e_M)
    chihat = (kap * chi).op(fmpq(0))
    betahat = (chihat.scale(pk - 1) - (chat * beta).scale(pk)).op(kk1)
    betap = (chihat - betahat).scale(pk - 1) - (chat * beta).scale(pk)
    cp = W * (c + 1) - sPP.scale(2 / pk) - chat * (c + 1)
    G = beta * Psi - (c + 1) * Zc
    qm = q - Psi.scale(2)
    Zp = G.scale(pk / 2).divs()
    Pp = qm.divs()
    coefN = arb(1) + (arb("1e-6") if MUT == "coef" else 0)
    Nq = (betap * Psi + betahat * qm - cp * Zc - (chat * G).scale(pk / 2)).scale(pk / 2 * coefN) + (Pp - Zp).scale(pk / 2 - 1)
    NW = -(Zc * Psi).scale(2) + (chi * Mc).scale(pk * (pk - 1))
    # d/dtau x - Lg x - N: the polynomial x_i with exact time derivative
    def dt_minus_L(xs, Nf):
        f = []
        for i in range(K + 1):
            di = xs[i + 1].scale(i + 1) if i < K else F(S, zeros(S.n + 1))
            Lx = F(S, mv(ops.Lg, xs[i].c))
            f.append(di - Lx)
        return TF(S, wl, f)

    rq = dt_minus_L([F(S, v) for v in sw["q"]], None) - Nq
    rW = dt_minus_L([F(S, v) for v in sw["W"]], None) - NW
    rep.update(e_chat=(2 * AA).upper(), e_chi=e_chi, e_beta=e_b, e_Z=e_Z, e_M=e_M, e_w=e_w, r_q=rq.norm(), r_W=rW.norm(),
               terms_q=[float(x) for x in rq.terms()], terms_W=[float(x) for x in rW.terms()], rt_q=rq.rt)
    tfs = dict(q=q, W=W, Psi=Psi, chat=chat, kap=kap, chi=chi, beta=beta, Z=Zc, Mh=Mc, ichi=ichi, betahat=betahat,
               betap=betap, cp=cp, G=G, qm=qm)
    return dict(rq=rq, rW=rW, Nq=Nq, NW=NW, tfs=tfs), rep


def eval_poly_tau(series, tau):
    """sum x_i tau^i at the midpoints (arb)."""
    out = zeros(len(series[0]))
    p = arb(1)
    for v in series:
        out = vadd(out, vscale(v, p))
        p = p * tau
    return out


def main():
    D = arg("D", "4")
    n = int(arg("n", "60"))
    K = int(arg("K", "6"))
    n2 = int(arg("n2", "0"))
    cut = int(arg("cut", "12"))
    ctx.prec = int(arg("prec", "256"))
    wscale = float(arg("wscale", "1"))
    npz = arg("npz", "")
    win = int(arg("window", "0"))
    print(f"python-flint {flint.__version__}, FLINT {getattr(flint, '__FLINT_VERSION__', '?')}, prec {ctx.prec}")
    sa, sb, q, W = cw.data_from_file(npz, D, win, cut)
    z = np.load(npz)
    wl = arb(float(z["T"])) / 70 * wscale
    S = Space(frac(D), n, sa, sb)
    t0 = time.time()
    ops = Ops(S)
    t_ops = time.time() - t0
    import cone_core as cc
    cone = cc.Cone(float(frac(D)), n, float(sa), float(sb))
    xs = (cone.s - float(S.sc)) / float(S.h)
    qn = np.polynomial.chebyshev.chebval(xs, [float(x) for x in q])
    Wn = np.polynomial.chebyshev.chebval(xs, [float(x) for x in W])
    ch0 = cw.from_nodal(S, cone.cone_funcs(qn, Wn)["chat"].v, cone.s)
    q0 = list(q) + [arb(0)] * (n + 1 - len(q))
    W0 = list(W) + [arb(0)] * (n + 1 - len(W))
    sw = sweep(S, ops, q0, W0, K, ch0)
    t1 = time.time()
    enc, rep = enclose(S, ops, wl, sw)
    t_enc = time.time() - t1
    print(f"D {D} n {n} K {K} w {float(wl):.6f}: operators {t_ops:.1f} s, sweep {sw['time']:.1f} s, enclosure {t_enc:.1f} s")
    for kx, v in rep.items():
        if not isinstance(v, list):
            print(f"  {kx:15s} {float(v):.3e}")
    print("  residual terms by order (q):", " ".join("%.1e" % x for x in rep["terms_q"]))
    # window end against the float64 flow
    qe = eval_poly_tau(sw["q"], wl)
    We = eval_poly_tau(sw["W"], wl)
    qn_e = np.polynomial.chebyshev.chebval(xs, [float(x) for x in qe])
    Wn_e = np.polynomial.chebyshev.chebval(xs, [float(x) for x in We])
    xf = cone.flow(np.r_[qn, Wn], float(wl), float(wl) / 400)
    n1 = n + 1
    dfl = max(np.abs(xf[:n1] - qn_e).max(), np.abs(xf[n1:] - Wn_e).max())
    print(f"  Taylor x(w) against the float64 flow (Lawson-RK4, 400 steps): {dfl:.3e}")
    sample = 0.0
    for fr in (0.0, 0.5, 1.0):
        tau = wl * fr
        xq = np.polynomial.chebyshev.chebval(xs, [float(x) for x in eval_poly_tau(sw["q"], tau)])
        xW = np.polynomial.chebyshev.chebval(xs, [float(x) for x in eval_poly_tau(sw["W"], tau)])
        out = []
        for key, xv in (("q", xq), ("W", xW)):
            dser = [sw[key][i + 1] for i in range(K)]
            dv = np.polynomial.chebyshev.chebval(xs, [float(x) for x in eval_poly_tau(
                [vscale(dser[i], arb(i + 1)) for i in range(K)], tau)])
            out.append((dv, xv))
        Nq, NW = cone.N(xq, xW)
        for (dv, xv), Nv in zip(out, (Nq.v, NW.v)):
            Lx = (1.0 - cone.s) * (cone.Dm @ xv) - xv
            sample = max(sample, float(np.abs(dv - Lx - Nv).max()))
    print(f"  float64 residual sampled at tau = 0, w/2, w: {sample:.3e}")
    eps = float(rep["r_q"] + rep["r_W"])
    print(f"  eps_r = ||r||_q + ||r||_W = {eps:.3e}")
    pol = max(rep["terms_q"][K], rep["terms_W"][K])
    noise = 2e-14 * n * n  # float64 rounding of the differentiation matrix at degree n times max|N| of about 20
    if sample > noise + 10 * pol:
        fail("residual_sample", f"float64 residual {sample:.3e} above the order-K residual term {pol:.3e} (+{noise:.1e})")
    if dfl > 1e-9 + 10 * float(wl) * sample:
        fail("float64_flow", f"difference {dfl:.3e} above 1e-9 + 10 w (sampled residual {sample:.3e})")
    if n2 > n:
        S2 = Space(frac(D), n2, sa, sb)
        ops2 = Ops(S2)
        cone2 = cc.Cone(float(frac(D)), n2, float(sa), float(sb))
        xs2 = (cone2.s - float(S2.sc)) / float(S2.h)
        qn2 = np.polynomial.chebyshev.chebval(xs2, [float(x) for x in q])
        Wn2 = np.polynomial.chebyshev.chebval(xs2, [float(x) for x in W])
        ch2 = cw.from_nodal(S2, cone2.cone_funcs(qn2, Wn2)["chat"].v, cone2.s)
        sw2 = sweep(S2, ops2, list(q) + [arb(0)] * (n2 + 1 - len(q)), list(W) + [arb(0)] * (n2 + 1 - len(W)), K, ch2)
        enc2, rep2 = enclose(S2, ops2, wl, sw2)
        dd = arb(0)
        for key in ("q", "W"):
            a, b = eval_poly_tau(sw[key], wl), eval_poly_tau(sw2[key], wl)
            for m in range(n2 + 1):
                am = a[m] if m <= n else arb(0)
                dd += cw.up(am - b[m]) * S2.cosh[m]
        bound = float(rep["r_q"] + rep["r_W"] + rep2["r_q"] + rep2["r_W"]) * float(wl)
        print(f"  degree {n} against {n2}: l1 distance of x(w) {float(dd):.3e}, residual bounds times w {bound:.3e}")
        if float(dd) > 10 * bound:
            fail("higher_degree", f"distance {float(dd):.3e} above 10 w (eps_n + eps_n2) = {10 * bound:.3e}")
    print("PASS series")


if __name__ == "__main__":
    main()
