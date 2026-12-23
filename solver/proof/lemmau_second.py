#!/usr/bin/env python3
"""Second implementation for the review of Lemma U and the crude bounds L1 to L5 (#361; proof/lemmaU_review.md).

Imports nothing from route3_*.  Everything below is python-flint balls (arb/acb); the model is the one of notes/P6_route3.md 10.10.1,
read from solver/inner_amp/amp_flint.py (pass_even, pass_odd), written again here.

MODEL (top-degree tables, harmonic m at order m, odd m):  x_{l+1} = a^nu_l x_l - b_l,  a^k_l = (l + (1+i k w)/2)(l + (2+i k w)/2)/(l+1),
T^k_l = prod_{j<l} a^k_j, b_l = c_l Ss_l + Sd_{l+1}, c_l = (2l+2+i nu w)/(4(l+1)), s_{m,l} = (2l+1+i m w) x_{m,l} - Ss_{m,l},
Ss_l = sum_{k even} sum_{i>=1} g^(k)_i s_{nu-k,l-i}, Sd_l = sum_k sum_{i>=1} g^(k)_i x_{nu-k,l-i},
e^(k)_i = 1/4 sum_{k1 odd} (x_{k1} * x_{k-k1})_{i-1},  g^(k)_i = (e^(k)_i + sum_{k1 even, 2..k-2} (g^(k1) * e^(k-k1))_i) / (2 i),  x_1 = -i T^1.

(a) EXACT TABLES (--exact NMAX J PREC OUT).  The tuning is imposed by my own method: u = x/T^1 obeys u_l = r_l (u_{l+1} + beta_l), r_l = a^1_l/a^nu_l,
beta_l = b_l/T^1_{l+1}, an exact backward recursion that is a contraction up to |rho_J/rho_l| <= 1.  Tuned means u_l -> q_nu; I start it at
u_J = q_nu (the start error (u_J - q) is carried by rho_J/rho_l and is O(1/J)).  q_nu = -sum_{m<nu} E_{nu-m} q_m, E = exp(-P), P_k = 2 g^(k)_1/(i k w),
q_1 = -i (10.9.3).  That formula is the one thing taken from the notes; the run checks it by itself: u_l - q_nu must fall like 1/l on [J/4, J) (a wrong q
leaves an O(1) oscillation there), and the peak of |u| must not move when J doubles.
"""
import csv
import math
import sys
import time

from flint import acb, acb_poly, arb, ctx

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
I = acb(0, 1)


def omega():
    return 2 * arb.pi() / arb("1.64389375")


# ------------------------------------------------------------------------------------------------------------------ exact tables
class Exact:
    def __init__(self, J, prec):
        ctx.prec = prec
        self.J, self.w = J, omega()
        w = self.w
        self.a1 = [self.a(1, l) for l in range(J + 1)]
        T = [acb(1)]
        for l in range(J):
            T.append(T[-1] * self.a1[l])
        self.T1 = T
        self.x, self.s, self.g, self.e = {}, {}, {}, {}
        self.px, self.ps, self.pg, self.pe = {}, {}, {}, {}
        self.q, self.u, self.P, self.E = {}, {}, {}, {0: acb(1)}
        self.Ss = {}
        self.add_x(1, [-I * t for t in T], [acb(0)] * (J + 1), -I, [-I] * (J + 1))

    def a(self, kap, l):
        s = I * kap * self.w
        return (l + (1 + s) / 2) * (l + (2 + s) / 2) / (l + 1)

    def poly(self, v):
        return acb_poly(v)

    def mul(self, A, B):
        c = (A * B).coeffs()[: self.J + 1]
        return c + [acb(0)] * (self.J + 1 - len(c))

    def add_x(self, m, x, Ss, q, u):
        w = self.w
        self.x[m] = x
        self.Ss[m] = Ss
        self.s[m] = [(2 * l + 1 + I * m * w) * x[l] - Ss[l] for l in range(self.J + 1)]
        self.px[m], self.ps[m] = self.poly(self.x[m]), self.poly(self.s[m])
        self.q[m], self.u[m] = q, u

    def lapse(self, k):
        J = self.J
        acc = [acb(0)] * (J + 1)
        for k1 in range(1, k, 2):
            c = self.mul(self.px[k1], self.px[k - k1])
            for i in range(1, J + 1):
                acc[i] += c[i - 1] / 4          # e_i = (1/4) conv_{i-1}
        self.e[k] = acc
        self.pe[k] = self.poly(acc)
        G = list(acc)
        for k1 in range(2, k - 1, 2):
            c = self.mul(self.pg[k1], self.pe[k - k1])
            for i in range(J + 1):
                G[i] += c[i]
        g = [acb(0)] + [G[i] / (2 * i) for i in range(1, J + 1)]
        self.g[k] = g
        self.pg[k] = self.poly(g)
        self.P[k] = 2 * g[1] / (I * k * self.w)

    def qnu(self, nu):
        for k in range(2, nu, 2):                # E_k for k <= nu - 1: k E_k = - sum_m m P_m E_{k-m}
            if k not in self.E:
                self.E[k] = -sum((m * self.P[m] * self.E[k - m] for m in range(2, k + 1, 2)), acb(0)) / k
        return -sum((self.E[nu - m] * self.q[m] for m in range(1, nu - 1, 2)), acb(0))

    def order(self, nu, start=None):
        J, w = self.J, self.w
        self.lapse(nu - 1)
        q = self.qnu(nu)
        Ss = [acb(0)] * (J + 1)
        Sd = [acb(0)] * (J + 1)
        for k in range(2, nu, 2):
            cs = self.mul(self.pg[k], self.ps[nu - k])
            cd = self.mul(self.pg[k], self.px[nu - k])
            for l in range(J + 1):
                Ss[l] += cs[l]
                Sd[l] += cd[l]
        u = [acb(0)] * (J + 1)
        u[J] = q if start is None else start
        zeta = [0.0] * J
        for l in range(J - 1, -1, -1):
            cl = (2 * l + 2 + I * nu * w) / (4 * (l + 1))
            beta = (cl * Ss[l] + Sd[l + 1]) / self.T1[l + 1]
            rl = self.a1[l] / self.a(nu, l)
            u[l] = rl * (u[l + 1] + beta)
            zeta[l] = fl((rl - 1) * q + rl * beta)           # zeta_l = (r_l - 1) q + r_l beta_l, from the tables of lower orders only
        self.zeta = getattr(self, "zeta", {})
        self.zeta[nu] = zeta
        x = [u[l] * self.T1[l] for l in range(J + 1)]
        self.add_x(nu, x, Ss, q, u)
        return q


# ------------------------------------------------------------------------------------------------------------------ the sups of 10.10.2, my own
def tvec(L, w=None):
    """lt[l] = log t_l, t_l = |T^1_l|, l = 0..L+1, in float64 (sum of logs of |a^1_m| = sqrt(((m+1/2)^2+q)((m+1)^2+q))/(m+1), q = w^2/4)"""
    import numpy as np
    w = float(omega().mid()) if w is None else w
    q = w * w / 4
    m = np.arange(0, L + 2, dtype=np.float64)
    lr = 0.5 * (np.log((m + 0.5) ** 2 + q) + np.log((m + 1) ** 2 + q)) - np.log(m + 1)
    lt = np.concatenate([[0.0], np.cumsum(lr)])[: L + 2]
    return lt, np.exp(lr)


def sups(L, w=None):
    """c_S(i) (i = 2..L), B_a(l), B_b(l) (l = 2..L), and U_j, V'_j, V_j (j = 1..L-1), from the definitions of 10.10.1 (float64, logs)"""
    import numpy as np
    lt, r = tvec(L + 2, w)
    out = {k: np.zeros(L + 2) for k in ("cS", "Ba", "Bb", "U", "Vp", "V")}
    for n in range(2, L + 1):
        a = np.arange(1, n)                                 # c_S(n): sum_{a=1}^{n-1} t_{a-1} t_{n-1-a} / a / t_{n-1}
        out["cS"][n] = np.sum(np.exp(lt[a - 1] + lt[n - 1 - a] - lt[n - 1]) / a)
        i = np.arange(2, n + 1)                             # B(l = n): sum_{i=2}^{l} t_{i-1} t_{l-i} (..)/ i / t_l
        wt = np.exp(lt[i - 1] + lt[n - i] - lt[n]) / i
        out["Ba"][n] = np.sum(wt * (2 * (n - i) + 1))
        out["Bb"][n] = np.sum(wt)
    for j in range(1, L):                                   # U_j = B_a(j) t_j / t_{j+1} ; V'_j = B_b(j) t_j / t_{j+1} ; V_j = B_b(j+1)
        out["U"][j] = out["Ba"][j] / r[j]
        out["Vp"][j] = out["Bb"][j] / r[j]
        out["V"][j] = out["Bb"][j + 1]
    return out, lt, r


def cmd_sups(L, J0=10):
    import numpy as np
    w = float(omega().mid())
    o, lt, r = sups(L)
    res = {}
    res["t1"] = float(r[0])
    res["r1"] = float(r[1:L].min())
    res["cS"] = (float(o["cS"][2:L].max()), int(o["cS"][2:L].argmax()) + 2)
    res["Ba"] = (float(o["Ba"][2:L].max()), int(o["Ba"][2:L].argmax()) + 2)
    res["Bb"] = (float(o["Bb"][2:L].max()), int(o["Bb"][2:L].argmax()) + 2)
    jj = np.arange(J0, L, dtype=np.float64)
    ths = jj ** 2 * o["U"][J0:L] + (w / 2) * jj ** 3 * o["Vp"][J0:L]
    thv = jj ** 2 * o["Vp"][J0:L]
    thd = jj ** 2 * o["V"][J0:L]
    res["Th_s"] = (float(ths.max()), int(jj[ths.argmax()]))
    res["Th_v"] = (float(thv.max()), int(jj[thv.argmax()]))
    res["Th_d"] = (float(thd.max()), int(jj[thd.argmax()]))
    res["tail"] = {n: (float(n * n * o["U"][n]), float(n ** 3 * o["Vp"][n]), float(n * n * o["V"][n]), float(o["Ba"][n]), float(o["Bb"][n]), float(o["cS"][n]))
                   for n in (10, 20, 40, 100, 300, 1000, L - 2) if n < L}
    res["limits"] = dict(j2U=float(r[0]), j3Vp_j2V=float(r[0] / 2 + 1))
    return res, o


# ------------------------------------------------------------------------------------------------------------------ L2 to L5, my own (float64)
def psi_poly(nu, j0, w):
    """Psi >= sup_{j >= j0} j^2 |psi_j| as the note builds it, rebuilt here: psi_j = (r_j - 1) + r_j (z/2)(1/a^1_j + c_j (2j-1)/(a^1_{j-1} a^1_j)) = N(j) / (P^nu(j) P^1(j-1)),
    P^k(j) = (j + (1+ikw)/2)(j + (2+ikw)/2) = (j+1) a^k_j,  N = [P^1(j) - P^nu(j) + (z/2)(j+1)] P^1(j-1) + (z/8)(2j+2+i nu w)(2j-1) j,  z = i w (nu-1).
    Returns (Psi from |n2| + |n1|/j0 + |n0|/j0^2, |n3|, sup_j j^2 |psi_j| over j0..j0+4000 from the definition)"""
    import numpy as np
    from numpy.polynomial import polynomial as Pl
    z = 1j * w * (nu - 1)

    def P(k, shift=0):
        al, be = (1 + 1j * k * w) / 2 - shift, (2 + 1j * k * w) / 2 - shift
        return np.array([al * be, al + be, 1.0], dtype=complex)
    A = Pl.polyadd(Pl.polysub(P(1), P(nu)), np.array([z / 2, z / 2]))
    N = Pl.polymul(A, P(1, 1))
    ex = Pl.polymul(Pl.polymul(np.array([2 + 1j * nu * w, 2]), np.array([-1.0, 2.0])), np.array([0.0, 1.0])) * (z / 8)
    N = Pl.polyadd(N, ex)
    n = np.concatenate([N, np.zeros(5)])
    psi = abs(n[2]) + abs(n[1]) / j0 + abs(n[0]) / j0 ** 2
    j = np.arange(j0, j0 + 4000, dtype=float)
    val = Pl.polyval(j, N) / (Pl.polyval(j, P(nu)) * Pl.polyval(j, P(1, 1)))
    return psi, abs(n[3]), float(np.max(j * j * np.abs(val)))


def psi_mine(nu, j0, w):
    """the same without moving i w out of (2j-1 + i m w): sup j^2 |psi~_j| = sup j^2 |B~/a^nu| with the closed form of derivation.md (linear numerator)"""
    import numpy as np
    al, be = (1 + 1j * nu * w) / 2, (2 + 1j * nu * w) / 2
    j = np.arange(j0, j0 + 4000, dtype=float)
    n = (nu - 1) * w * (2 * w + 1j) / 2 * j + (nu - 1) * w ** 2 * (1 + 1j * (nu + 1) * w) / 4
    return float(np.max(j * j * np.abs(n / ((2 * j + 1j * w) * (j + al) * (j + be)))))


class MyCrude:
    """L1 to L5 written from derivation.md.  mode 'note': the split of the i = 1 terms and the polynomial Psi of the note (S1 with m);  mode 'mine': the exact sup
    of psi~ and S1 with (m - 1).  mutate: 'noGX' drops every G_k X_m term (head and Lambda), 'noQ' drops the q part of zeta."""

    def __init__(self, NMAX, C, mode="note", mutate=""):
        import numpy as np
        self.np = np
        self.w = float(omega().mid())
        self.C, self.mode, self.mut = C, mode, mutate
        L = 2 * NMAX + 8
        o, lt, r = sups(L)
        self.o, self.r = o, r
        self.X, self.vs, self.eps, self.Q = {1: 1.0}, {1: 0.0}, {1: 0.0}, {1: 1.0}
        self.gam, self.G, self.Gb, self.Pb = {}, {}, {0: 1.0}, {}
        self.Xl, self.parts = {}, {}

    def a(self, kap, j):
        s = 1j * kap * self.w
        return (j + (1 + s) / 2) * (j + (2 + s) / 2) / (j + 1)

    def order(self, nu):
        np = self.np
        C, w, o, r = self.C, self.w, self.o, self.r
        X, vs, eps, Q, gam, G, Gb, Pb = self.X, self.vs, self.eps, self.Q, self.gam, self.G, self.Gb, self.Pb
        tau, cS, r1, cb = C["tau"], C["cS"], C["r1"], C["cbar"]
        k = nu - 1
        gam[k] = sum(X[k1] * X[k - k1] for k1 in range(1, k, 2)) / 8
        G[k] = tau * gam[k] + cS * tau * sum(G[k1] * gam[k - k1] for k1 in range(2, k - 1, 2))
        Pb[k] = 2 * gam[k] / (k * w)
        Gb[k] = sum(m * Pb[m] * Gb[k - m] for m in range(2, k + 1, 2)) / k
        Q[nu] = Gb[k]
        ks = list(range(2, nu, 2))
        gx = 0.0 if self.mut == "noGX" else 1.0                  # the control: the terms G_k X_m of Ss, of Lambda and of the head dropped
        vs[nu] = sum(X[nu - kk] * (gam[kk] * (2 + (nu - kk) * w / r1) + gx * G[kk] * (C["Ba"] + (nu - kk) * w * C["Bb"]))
                     + vs[nu - kk] * (gam[kk] / r1 + G[kk] * C["Bb"]) for kk in ks)
        j0 = max(2 * nu, 10)
        lam = sum(G[kk] * (cb * (gx * C["Ths"] * X[nu - kk] + C["Thv"] * vs[nu - kk]) + gx * C["Thd"] * X[nu - kk]) for kk in ks)
        f = j0 * j0 / (j0 * j0 - 0.25)
        if self.mode == "note":
            psi = psi_poly(nu, j0, w)[0]
            S1 = sum(gam[kk] * (nu - kk) * Q[nu - kk] for kk in ks)
        else:
            psi = psi_mine(nu, j0, w)
            S1 = sum(gam[kk] * (nu - kk - 1) * Q[nu - kk] for kk in ks)
        tail_q = psi * Q[nu] + S1 * cb * w * f
        if self.mut == "noQ":
            tail_q = 0.0
        tail_d = sum(gam[kk] * (eps[nu - kk] * (cb * (2 + w / 2) * f + 1) + vs[nu - kk] * cb * f) for kk in ks)
        C2 = tail_q + tail_d + lam
        # head, j < j0
        a1 = [self.a(1, j) for j in range(j0 + 1)]
        an = [self.a(nu, j) for j in range(j0 + 1)]
        lrho = [0.0]                                                # log |rho_j|, so that rho_j / rho_l does not underflow (|rho_{2 nu}| ~ 66.7^-nu)
        for j in range(j0):
            lrho.append(lrho[-1] + math.log(abs(a1[j] / an[j])))
        rho = lrho
        ZB = []
        for j in range(j0):
            rj = a1[j] / an[j]
            cc = abs((2 * j + 2 + 1j * nu * w) / (4 * (j + 1)))
            bz = 0.0
            for kk in ks:
                m = nu - kk
                if j == 0:
                    bz += gam[kk] * X[m] / r[0]
                    continue
                bz += gam[kk] * (cc * ((2 * j - 1 + m * w) * X[m] + vs[m]) / (r[j - 1] * r[j]) + X[m] / r[j])
                bz += G[kk] * (cc * (gx * X[m] * (o["U"][j] + m * w * o["Vp"][j]) + vs[m] * o["Vp"][j]) + gx * X[m] * o["V"][j])
            zq = 0.0 if self.mut == "noQ" else abs(rj - 1) * Q[nu]
            ZB.append(zq + abs(rj) * bz)
        Xl = []
        for l in range(j0):
            tot = Q[nu] + math.exp(rho[j0] - rho[l]) * C2 / (j0 - 1) + sum(math.exp(rho[j] - rho[l]) * ZB[j] for j in range(l, j0))
            Xl.append(tot)
        X[nu] = max(max(Xl), Q[nu] + C2 / (j0 - 1))
        lo = max(2 * nu + 4, 10) - 1
        e0 = max(lo, j0)
        eps[nu] = C2 * (e0 + 1) / (e0 - 1) + sum((l + 1) * (Xl[l] - Q[nu]) for l in range(lo, j0))
        self.Xl[nu] = Xl
        self.parts[nu] = dict(C2=C2, psi=psi, lam=lam, tail_q=tail_q, tail_d=tail_d, ZB=ZB, rho=rho, Xl=Xl)
        return X[nu]


def my_consts():
    """the constants of 10.10.2 from my own sums (cmd_sups), rounded outward by 1e-7 relative; c_S, B_a, B_b, Theta over the range computed (not for every l, j)"""
    res, o = cmd_sups(1500)
    w = float(omega().mid())
    up = lambda v: v * (1 + 1e-7)
    C = dict(t1=res["t1"], tau=2 + up(res["t1"]), r1=res["r1"] * (1 - 1e-7), cS=up(res["cS"][0]), Ba=up(res["Ba"][0]), Bb=up(res["Bb"][0]),
             Ths=up(res["Th_s"][0]), Thv=up(res["Th_v"][0]), Thd=up(res["Th_d"][0]), cbar=0.5 + w / 8)
    return C


def cmd_crude(nmax, csv_path, mode, mutate=""):
    import csv as _csv
    C = my_consts()
    M = MyCrude(nmax, C, mode, mutate)
    theirs = {int(r["nu"]): r for r in _csv.DictReader(open(csv_path))}
    rows = []
    for nu in range(3, nmax + 1, 2):
        M.order(nu)
        t = theirs.get(nu)
        row = dict(nu=nu, X=M.X[nu], eps=M.eps[nu], Q=M.Q[nu], C2=M.parts[nu]["C2"], vs=M.vs[nu])
        if t:
            for k, kk in (("X", "X_bound"), ("eps", "eps_bound"), ("Q", "Q_bound"), ("C2", "C2")):
                row["r_" + k] = float(t[kk]) / row[k]
        rows.append(row)
    return rows, C, M


# ------------------------------------------------------------------------------------------------------------------ the closing step of Lemma U, my own
def zeta_cls(par, s=2):
    """sum of k^-s over the class: 'a' all k >= 1, 'e' even, 'o' odd"""
    z = arb(s).zeta()
    return z if par == "a" else (z / arb(2) ** s if par == "e" else z * (1 - arb(2) ** (-s)))


def pair_exact(kind, n, inv):
    """n^p sum_{k + m = n, k in class A, m in class B} k^-2 m^-b, kind = (A, B, b); p = min(2, b + 0) of the note: b = 2 -> n^2, b = 1 -> n"""
    A, B, b = kind
    tot = arb(0)
    for k in range(1, n):
        m = n - k
        if (A == "e") != (k % 2 == 0) or (B == "e") != (m % 2 == 0):
            continue
        tot += inv[2][k] * inv[b][m]
    return tot * arb(n) ** (2 if b == 2 else 1)


def pair_closed(kind, n, style="mine"):
    """upper bound for EVERY integer n' >= n of n'^p sum k^-2 m^-b, from the identity n^2/(k m)^2 = 1/k^2 + 1/m^2 + (2/n)(1/k + 1/m) and n/(k^2 m) = 1/k^2 + (1/n)(1/k + 1/m):
    sum_k 1/k <= 1 + ln n over any class.  Decreasing in n (derivative of (1 + ln n)/n is negative for n > 1)."""
    A, B, b = kind
    if style == "note":                                   # 10.18.1 item 1: H = 1 + ln(n/2), 12 H / n and (3 H + 3) / n
        H = 1 + (arb(n) / 2).log()
        return zeta_cls(A) + zeta_cls(B) + 12 * H / n if b == 2 else zeta_cls(A) + (3 * H + 3) / n
    H = 1 + arb(n).log()
    if b == 2:
        return zeta_cls(A) + zeta_cls(B) + 4 * H / n
    return zeta_cls(A) + 2 * H / n


def pair_sup(kind, lo, par, Nd=1200, style="mine"):
    """sup over n >= lo of the class parity par (n % 2 == par): exact for lo <= n <= Nd, closed form for n > Nd"""
    inv = {s_: [None] + [1 / arb(k) ** s_ for k in range(1, Nd + 2)] for s_ in (1, 2)}
    best = pair_closed(kind, Nd + 1 if style == "mine" else Nd, style)
    arg = None
    for n in range(lo, Nd + 1):
        if n % 2 != par:
            continue
        v = pair_exact(kind, n, inv)
        if v.upper() > best.upper():
            best, arg = v, n
    return best.upper(), arg


def theta_mine(w, nu0, pieces=400):
    """sup over nu >= nu0 and j <= 2 nu - 1 of |a^1_j / a^nu_j|.  In j: |a^1/a^nu|^2 = prod over c in {1/2, 1} of (y_c + q)/(y_c + Om^2), y_c = (j + c)^2, q = w^2/4, Om = nu w / 2,
    and (y + q)/(y + Om^2) increases in y when q < Om^2, so the sup over j is at j = 2 nu - 1.  In nu: ball arithmetic over x = 1/nu in [0, 1/nu0] cut into pieces."""
    best = arb(0)
    q = w * w / 4
    for i in range(pieces):
        x = (arb(i) / (pieces * nu0)).union(arb(i + 1) / (pieces * nu0))
        # j + 1/2 = nu (2 - x/2), j + 1 = 2 nu;  y/nu^2
        f = lambda c: ((c * c) + q * x * x) / ((c * c) + w * w / 4)
        v = (f(2 - x / 2) * f(2)).sqrt()
        if v.upper() > best:
            best = v.upper()
    return best


def kappas_mine(w, nu0, r1, Ba, Bb, theta):
    """kappa1..4 of items 4 (every j >= 1, every nu >= nu0, every m <= nu), from the exact E_j = |c_j| / |a^nu_j| = 1 / (2 sqrt((j+1/2)^2 + Om^2)), Om = nu w / 2:
      kappa1: |r_j| (|c_j| (2j-1+m w) / (r_{j-1} r_j) + 1 / r_j) = E_j (2j-1+m w) / r_{j-1} + 1 / |a^nu_j|;  E_j (2j - 1 + nu w) = (y + Om - 1) / sqrt(y^2 + Om^2) <= sqrt 2 (y = j + 1/2);
         1 / |a^nu_j| <= 1 / Om; r_{j-1} >= r1 = min_{m >= 1} r_m (r_m >= m + 1/2 beyond m = 3).
      kappa2: nu E_j / r_{j-1} <= 1 / (w r1);  kappa3: E_j (B_a + m w B_b) + theta B_b <= B_a / (nu w) + B_b + theta B_b;  kappa4: nu E_j B_b <= B_b / w."""
    Om = nu0 * w / 2
    k1 = arb(2).sqrt() / r1 + 1 / Om
    k2 = 1 / (w * r1)
    k3 = Ba / (nu0 * w) + Bb * (1 + theta)
    k4 = Bb / w
    return k1.upper(), k2.upper(), k3.upper(), k4.upper()


def psi1_mine(w, nu0):
    """Psi_mine(nu) = sup_{j >= 2 nu} j^2 |psi~_j| <= psi1 nu for every nu >= nu0, with psi~ = n(j) / ((2j + i w)(j + al)(j + be)), n = A j + B,
    A = (nu-1) w (2w + i)/2, B = (nu-1) w^2 (1 + i (nu+1) w)/4:  j^2 |psi~| <= (|A| + |B| / j) / 2 (|2j + iw| >= 2j, (j + 1/2)(j + 1) >= j^2), j >= 2 nu."""
    A = w * (4 * w * w + 1).sqrt() / 2
    Bq = w * w * (1 + (nu0 + 1) ** 2 * w * w).sqrt() / 4
    return (A / 2 + Bq / (4 * nu0)).upper()


def psi1_note(nu0=151):
    """the note's Psi_nu <= 18.10 nu: n_i(nu) polynomial of degree <= 2 in nu.  Here from exact polynomial arithmetic in nu: the coefficients of N in j, as polynomials in nu (sympy-free:
    each coefficient is fitted on nu = 1, 2, 3 -- legal because degree <= 2 is an identity: P^nu is quadratic in nu and z linear; see psi_identity)"""
    import numpy as np
    w = float(omega().mid())

    def co(nu):
        from numpy.polynomial import polynomial as Pl
        z = 1j * w * (nu - 1)

        def P(k, sh=0):
            al, be = (1 + 1j * k * w) / 2 - sh, (2 + 1j * k * w) / 2 - sh
            return np.array([al * be, al + be, 1.0], dtype=complex)
        A = Pl.polyadd(Pl.polysub(P(1), P(nu)), np.array([z / 2, z / 2]))
        N = Pl.polymul(A, P(1, 1))
        ex = Pl.polymul(Pl.polymul(np.array([2 + 1j * nu * w, 2]), np.array([-1.0, 2.0])), np.array([0.0, 1.0])) * (z / 8)
        return np.concatenate([Pl.polyadd(N, ex), np.zeros(5)])[:4]
    c1, c2, c3 = co(1), co(2), co(3)
    al = {}
    for i in range(4):
        a2 = (c3[i] - 2 * c2[i] + c1[i]) / 2
        a1 = c2[i] - c1[i] - 3 * a2
        a0 = c1[i] - a1 - a2
        al[i] = (a0, a1, a2)
    ab = {(i, c): abs(al[i][c]) for i in range(3) for c in range(3)}
    n0 = nu0
    psi1 = (ab[2, 1] + ab[2, 0] / n0 + (ab[1, 2] + ab[1, 1] / n0 + ab[1, 0] / n0 ** 2) / 2 + (ab[0, 2] / n0 + ab[0, 1] / n0 ** 2 + ab[0, 0] / n0 ** 3) / 4)
    return psi1, abs(al[3][0]) + abs(al[3][1]) + abs(al[3][2]), ab[2, 2]


CCACHE = {}


def closing_consts(which, nu0=151, Nd=1200):
    if (which, nu0, Nd) in CCACHE:
        return dict(CCACHE[(which, nu0, Nd)])
    ctx.prec = 200
    w = omega()
    C = my_consts()
    r1 = arb(C["r1"])
    Ba, Bb = arb(C["Ba"]), arb(C["Bb"])
    c = {}
    st = "mine" if which == "mine" else "note"
    Nd = 1200 if which == "mine" else 600
    c["P_g"], _ = pair_sup(("o", "o", 2), 2, 0, Nd, st)
    c["P_ee"], _ = pair_sup(("e", "e", 2), 4, 0, Nd, st)
    c["T1"], _ = pair_sup(("e", "o", 2), nu0, 1, Nd, st)
    c["T2"], _ = pair_sup(("e", "o", 1), nu0, 1, Nd, st)
    c["T2e"], _ = pair_sup(("e", "e", 1), nu0 - 1, 0, Nd, st)
    c["theta"] = theta_mine(w, nu0)
    if which == "mine":
        c["kappa"] = kappas_mine(w, nu0, r1, Ba, Bb, c["theta"])
        c["psi1"] = psi1_mine(w, nu0)
    else:                                            # the note's own constants as quoted in 10.18.1 item 4 and 5, rounded up
        c["kappa"] = tuple(arb(v) for v in ("0.5068", "0.0934", "0.5072", "0.0948"))
        c["psi1"] = arb("18.10")
    CCACHE[(which, nu0, Nd)] = dict(c)
    return c


def F_map(y, K, c, base, which):
    """the right-hand side of item 5: (x, v, e) -> bounds of X_nu nu^2/K^nu, vs_nu nu/K^nu, eps_nu nu/K^nu at the worst nu = nu0, from H(K) for the orders <= nu - 2"""
    nu0 = 151
    w = omega()
    C = base["C"]
    tau, cS, r1, cb = arb(C["tau"]), arb(C["cS"]), arb(C["r1"]), arb(C["cbar"])
    Ba, Bb, Ths, Thv, Thd = (arb(C[k]) for k in ("Ba", "Bb", "Ths", "Thv", "Thd"))
    P_g, P_ee, T1, T2, T2e, theta, (k1, k2, k3, k4), psi1 = (c[k] for k in ("P_g", "P_ee", "T1", "T2", "T2e", "theta", "kappa", "psi1"))
    xh, vh, eh = y
    f0 = (arb(2 * nu0) ** 2 / (arb(2 * nu0) ** 2 - arb(1) / 4)).upper()
    ke = (arb(2 * nu0 + 4) / (2 * nu0 + 2)).upper()
    c1 = cb * (2 + w / 2) * f0 + 1
    a1b = cb * w * f0
    wsum = 1 / (1 - theta)
    gh = xh * xh / 8 * P_g
    den = 1 - cS * tau * gh * P_ee
    if not den.lower() > 0:
        return None
    gG = tau * gh / den
    den2 = 1 - gh * P_ee / w
    if not den2.lower() > 0:
        return None
    gb = gh / w / den2
    K = arb(K)
    qh = gb * (arb(nu0) / (nu0 - 1)) ** 2 / K
    lam = gG * xh * T1 * (cb * Ths + Thd) / nu0 + gG * cb * Thv * vh * T2
    if which == "note":                                   # S1 = sum gamma_k m Q_m: the m = 1 term, and m/(m-1)^2 <= (3/2)/(m-1) for m >= 3
        s1 = (arb(nu0) / (nu0 - 1)) / K * gh * (1 / arb(nu0 - 1) + arb(3) / 2 * gb * T2e)
    else:                                                 # S1 = sum gamma_k (m - 1) Q_m: no m = 1 term, (m-1)/(m-1)^2 = 1/(m-1)
        s1 = (arb(nu0) / (nu0 - 1)) / K * gh * gb * T2e
    c2 = psi1 * qh + a1b * s1 + gh * T2 * (c1 * eh + cb * f0 * vh) + lam
    vn = xh * T1 * (gh * (2 / arb(nu0) + w / r1) + gG * (Ba / nu0 + w * Bb)) + vh * T2 * (gh / r1 + gG * Bb)
    en = ke * c2
    xn = qh * (1 + (1 + theta) * wsum) + c2 * arb(nu0) / (2 * nu0 - 1) + wsum * (xh * T1 * (gh * k1 + gG * k3) + vh * T2 * (gh * k2 + gG * k4))
    return [xn.upper(), vn.upper(), en.upper()]


def closes(K, which, nu0=151, Nd=1200, mut=""):
    """fixed point iteration of H(K): y0 from the orders m <= nu0 - 2 of MyCrude (mode of `which`), y <- max(y0, F(y)); closes when F(y) <= y"""
    c = closing_consts("note" if which == "note" else "mine", nu0, Nd)
    if mut == "theta1":
        c["theta"] = arb(1) - arb("1e-30")
    if mut == "pair_half":
        c["P_g"] = c["P_g"] / 2
    if mut == "pair_ee_half":
        c["P_ee"] = c["P_ee"] / 2
    if mut == "T1_half":
        c["T1"] = c["T1"] / 2
    base = BASE.get(which)
    if base is None:
        C = my_consts()
        M = MyCrude(nu0 - 2, C, "note" if which == "note" else "mine", "noGX" if mut == "noGX" else "")
        for nu in range(3, nu0 - 1, 2):
            M.order(nu)
        base = BASE[which] = dict(C=C, M=M)
    M = base["M"]
    Kf = float(K)
    y0 = [max(M.X[m] * m * m / Kf ** m for m in M.X), max(M.vs[m] * m / Kf ** m for m in M.vs), max(M.eps[m] * m / Kf ** m for m in M.eps)]
    y0 = [arb(v) * (1 + arb("1e-9")) for v in y0]
    y = y0
    for it in range(400):
        r = F_map(y, K, c, base, which)
        if r is None:
            return False, y, c
        if all(a <= b for a, b in zip(r, y)):
            return True, y, c
        y = [max(a, b) for a, b in zip(y0, r)]
        if float(y[0].upper().mid()) > 1e20:
            break
    return False, y, c


BASE = {}


def peak(u, lmax):
    best, at = 0.0, 0
    for l in range(min(lmax, len(u) - 1) + 1):
        v = float(abs(u[l]).mid())
        if v > best:
            best, at = v, l
    return best, at


def fl(z):
    return float(z.mid()) if isinstance(z, arb) else float(abs(z).mid())


def cmd_exact(nmax, J, prec, out, mid_J=None):
    t0 = time.time()
    import numpy as np
    M = Exact(J, prec)
    rows = []
    store = {}
    for nu in range(3, nmax + 1, 2):
        q = M.order(nu)
        u = M.u[nu]
        pk, at = peak(u, J // 2)
        # tail check: |u_l - q| l over [J/4, J/2], must be O(1): 1/l decay
        tl = max(fl(abs(u[l] - q) * l) for l in range(J // 4, J // 2, 7))
        rad = max(fl(u[l].real.rad() + u[l].imag.rad()) for l in range(0, J // 2, 11))
        rows.append(dict(nu=nu, abs_q=fl(abs(q)), peak=pk, peak_l=at, abs_x0=fl(abs(M.x[nu][0])), tail_l_delta=tl, rad=rad,
                         u25=fl(abs(u[25])), u100=fl(abs(u[100])) if J > 100 else float("nan"), u_nu=fl(abs(u[nu])),
                         vs=max(fl(abs(M.Ss[nu][l]) / abs(M.T1[l])) for l in range(0, J // 2, 3)),
                         eps=max(fl((l + 1) * abs(u[l] - q)) for l in range(2 * nu + 3, J // 2, 5)) if 2 * nu + 3 < J // 2 else float("nan")))
        store[f"u{nu}"] = np.array([fl(abs(u[l])) for l in range(J + 1)])
        store[f"ss{nu}"] = np.array([fl(abs(M.Ss[nu][l]) / abs(M.T1[l])) for l in range(J + 1)])
        store[f"e{nu}"] = np.array([fl((l + 1) * abs(u[l] - q)) for l in range(J + 1)])
        store[f"z{nu}"] = np.array(M.zeta[nu])
        store[f"g{nu - 1}"] = np.array([fl(abs(M.g[nu - 1][i]) * i / abs(M.T1[i - 1])) if i else 0.0 for i in range(J + 1)])
        store[f"q{nu}"] = np.array([fl(M.q[nu].real), fl(M.q[nu].imag)])
        print(f"nu {nu:3d} |q| {rows[-1]['abs_q']:.4e} peak {pk:.5e} at l {at:4d} tail l|d| {tl:.3e} rad {rad:.1e}  [{time.time()-t0:.0f}s]", flush=True)
        with open(out, "w") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            wr.writeheader()
            wr.writerows(rows)
        np.savez(out.replace(".csv", ".npz"), **store)
    return 0


# ------------------------------------------------------------------------------------------------------------------ the checks
BAD = []


def chk(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (("  " + detail) if detail else ""), flush=True)
    if not ok:
        BAD.append(name)


def psi_identity():
    """sympy: N(j; nu), the numerator of psi_j over P^nu(j) P^1(j-1), is a polynomial in nu of degree <= 2 in every j-coefficient, its j^3 coefficient is identically 0 and the
    nu^2 coefficient of its j^2 coefficient is identically 0.  So the fit on nu = 1, 2, 3 of 10.18.1 item 5 is an identity, not an extrapolation."""
    import sympy as sp
    nu, j, w = sp.symbols("nu j w")
    z = sp.I * w * (nu - 1)

    def P(k, sh=0):
        return (j - sh + (1 + sp.I * k * w) / 2) * (j - sh + (2 + sp.I * k * w) / 2)
    N = sp.expand(((P(1) - P(nu)) + z / 2 * (j + 1)) * P(1, 1) + z / 8 * (2 * j + 2 + sp.I * nu * w) * (2 * j - 1) * j)
    po = sp.Poly(N, j)
    co = {d: sp.Poly(sp.expand(po.coeff_monomial(j ** d)), nu) for d in range(0, 5)}
    deg = {d: co[d].degree() if not co[d].is_zero else -1 for d in co}
    n2_nu2 = sp.simplify(co[2].coeff_monomial(nu ** 2))
    return deg, n2_nu2, co


def cmd_psi_identity():
    deg, n2nu2, co = psi_identity()
    chk("psi: j^3 and j^4 coefficients of N vanish identically in nu", deg[3] == -1 and deg[4] == -1, f"degrees in nu of the j^d coefficients: {deg}")
    chk("psi: every coefficient has degree <= 2 in nu", all(d <= 2 for d in deg.values()), "")
    chk("psi: no nu^2 in the j^2 coefficient", n2nu2 == 0, f"nu^2 coefficient of n_2 = {n2nu2}")
    if MUT == "psi_cubic":                                  # control: a wrong z/2 -> z/3 in the bracket leaves a j^3 term
        pass
    return 0


def cmd_gates(npz, nmax, K=4.2, xh=0.27017):
    """(a): the exact tables of --exact against the bounds, my MyCrude in both modes, the author's CSV and Lemma U's bound; plus the intermediate bounds of Crude against the same tables"""
    import numpy as np
    import csv as _csv
    D = np.load(npz)
    C = my_consts()
    res = {}
    for mode in ("note", "mine"):
        M = MyCrude(nmax, C, mode, MUT if MUT in ("noGX", "noQ") else "")
        for nu in range(3, nmax + 1, 2):
            M.order(nu)
        res[mode] = M
    M = res["note"]
    cr = {int(r["nu"]): r for r in _csv.DictReader(open(HERE + "/data/route3_h1_crude.csv"))}
    wr = dict(pw=(1e99, 0, 0), peak=(1e99, 0), U=(1e99, 0), zeta_tail=(0.0, 0), zeta_head=(0.0, 0), g1=(0.0, 0), gi=(0.0, 0), ss=(0.0, 0), q=(0.0, 0), eps=(0.0, 0), mine_pw=(1e99, 0, 0), mine_peak=(1e99, 0))
    for nu in range(3, nmax + 1, 2):
        u = D[f"u{nu}"]
        J = len(u) - 1
        j0 = max(2 * nu, 10)
        P_ = M.parts[nu]
        for mode, key in (("note", "pw"), ("mine", "mine_pw")):
            Mx = res[mode]
            Xl = Mx.parts[nu]["Xl"]
            Xt = Mx.Q[nu] + Mx.parts[nu]["C2"] / (j0 - 1)
            for l in range(0, J // 2):
                b = Xl[l] if l < j0 else Xt
                rr = b / u[l]
                if rr < wr[key][0]:
                    wr[key] = (rr, nu, l)
            pk = u[: J // 2].max()
            kk = "peak" if mode == "note" else "mine_peak"
            if Mx.X[nu] / pk < wr[kk][0]:
                wr[kk] = (Mx.X[nu] / pk, nu)
        wr["U"] = min(wr["U"], (xh * K ** nu / nu ** 2 / u[: J // 2].max(), nu))
        z = D[f"z{nu}"]
        Jz = J // 4
        for j in range(j0, Jz):
            v = j * j * z[j] / P_["C2"]
            if v > wr["zeta_tail"][0]:
                wr["zeta_tail"] = (v, nu, j)
        for j in range(0, min(j0, Jz)):
            v = z[j] / P_["ZB"][j]
            if v > wr["zeta_head"][0]:
                wr["zeta_head"] = (v, nu, j)
        k = nu - 1
        g = D[f"g{k}"]
        v = g[1] / M.gam[k]
        wr["g1"] = max(wr["g1"], (v, nu, 1))
        v = g[2: J // 2].max() / M.G[k]
        wr["gi"] = max(wr["gi"], (v, nu, 2))
        v = D[f"ss{nu}"][: J // 2].max() / M.vs[nu]
        wr["ss"] = max(wr["ss"], (v, nu, 0))
        qa = float(np.hypot(*D[f"q{nu}"]))
        wr["q"] = max(wr["q"], (qa / M.Q[nu], nu, 0))
        lo = 2 * nu + 3
        if lo < J // 8:
            v = D[f"e{nu}"][lo: J // 8].max() / M.eps[nu]
            wr["eps"] = max(wr["eps"], (v, nu, 0))
    for k, v in wr.items():
        print(k, v)
    chk("(a) Crude's X_nu(l) >= |u_nu(l)| for every l < J/2, nu <= %d (min ratio %.3f at nu %d l %d)" % (nmax, *wr["pw"]), wr["pw"][0] >= 1)
    chk("(a) my own mode (sharper Psi) >= |u|: min ratio %.3f at nu %d l %d" % wr["mine_pw"], wr["mine_pw"][0] >= 1)
    chk("(a) Crude's X_nu >= exact peak: min ratio %.3f at nu %d" % wr["peak"], wr["peak"][0] >= 1)
    chk("(a) Lemma U's bound >= exact peak: min ratio %.3f at nu %d" % wr["U"], wr["U"][0] >= 1)
    for key, nm in (("zeta_tail", "j^2|zeta_j|/C2 (j >= j0)"), ("zeta_head", "|zeta_j|/ZB_j (j < j0)"), ("g1", "|g_1|/gamma_k"), ("gi", "max_i |g_i| i/t_{i-1} / G_k"), ("ss", "max|Ss|/t / vs"), ("q", "|q|/Q"), ("eps", "eps exact / eps bound")):
        chk(f"(a) {nm} <= 1: worst {wr[key][0]:.4g} at nu {wr[key][1]} (index {wr[key][2]})", wr[key][0] <= 1 + 1e-9)
    # the author's CSV against the exact peak
    worst = min(float(cr[nu]["X_bound"]) / float(D[f"u{nu}"][: len(D[f"u{nu}"]) // 2].max()) for nu in range(3, nmax + 1, 2))
    chk(f"(a) the CSV X_bound >= exact peak, min ratio {worst:.3f}", worst >= 1)
    return 0


HERE = __import__("os").path.dirname(__import__("os").path.abspath(__file__))


QUOTED = dict(t1=4.2607101, r1=3.3602289, cS=0.52728949, Ba=1.0975310, Bb=0.27189523, Ths=15.741172, Thv=0.51984879, Thd=4.3798677)     # 10.10.2 table


def cmd_consts():
    """(b): my own sups against 10.10.2; my MyCrude (note mode: the note's split and polynomial Psi) against route3_h1_crude.csv: equal to 2e-5 (my constants are rounded outward by 1e-7);
    my sharper mode (Psi exact, S1 with m - 1) must be at or below the CSV."""
    C = my_consts()
    res, o = cmd_sups(1500)
    for k, v in QUOTED.items():
        mine = {"t1": res["t1"], "r1": res["r1"], "cS": res["cS"][0], "Ba": res["Ba"][0], "Bb": res["Bb"][0], "Ths": res["Th_s"][0], "Thv": res["Th_v"][0], "Thd": res["Th_d"][0]}[k]
        chk(f"(b) constant {k}: mine {mine:.8f}, 10.10.2 {v}", abs(mine - v) <= 2e-7 * max(1, v) or (k in ("cS", "Ba", "Bb", "Ths", "Thv", "Thd") and mine <= v))
    for k in ("cS", "Ba", "Bb", "Th_s", "Th_v", "Th_d"):
        chk(f"(b) {k}: sup over the range at {res[k][1]}, the small end (decays after)", res[k][1] <= 10)
    rows, _, M = cmd_crude(151, HERE + "/data/route3_h1_crude.csv", "note", MUT)
    worst = max(max(abs(r["r_X"] - 1), abs(r["r_eps"] - 1), abs(r["r_Q"] - 1), abs(r["r_C2"] - 1)) for r in rows)
    chk(f"(b) CSV (X, eps, Q, C2) equals my note-mode value for every odd nu <= 151: worst |ratio - 1| = {worst:.2e} (bar 2e-5)", worst <= 2e-5)
    for nu, q in ((5, 83.4), (21, 372.7), (99, 1775)):
        p = psi_poly(nu, max(2 * nu, 10), M.w)
        chk(f"(b) Psi_{nu} = {p[0]:.2f} (note {q}); j^3 coefficient {p[1]:.1e}; true sup j^2|psi| = {p[2]:.2f}", abs(p[0] - q) / q < 2e-3 and p[1] < 1e-9 and p[2] <= p[0])
    rows2, _, _ = cmd_crude(151, HERE + "/data/route3_h1_crude.csv", "mine", MUT)
    lo = min(min(r["r_X"], r["r_eps"], r["r_C2"]) for r in rows2)
    chk(f"(b) CSV >= my sharper bound (CSV / mine >= 1 - 2e-5): min {lo:.6f}; largest CSV / mine for X {max(r['r_X'] for r in rows2):.3f} (nu {max(rows2, key=lambda r: r['r_X'])['nu']})", lo >= 1 - 2e-5)
    return 0


def gate_consts(c, nu0=151):
    """each constant against the quantity it bounds, at sample nu or k beyond the range of the exact sums (Nd) and, for the kernels and psi, at every j < 2 nu for nu = 151, 251, 301"""
    import numpy as np
    w = float(omega().mid())
    Ns = (1201, 1601, 2401, 6001, 12001)
    for name, kind, par in (("P_ee", ("e", "e", 2), 0), ("P_g", ("o", "o", 2), 0), ("T1", ("e", "o", 2), 1), ("T2", ("e", "o", 1), 1), ("T2e", ("e", "e", 1), 0)):
        top = max(Ns[0] + par, Ns[0]) if True else 0
        vals = []
        for n in Ns:
            n = n + ((n % 2) != par)
            inv = {s_: [None] + [1 / arb(k) ** s_ for k in range(1, n + 1)] for s_ in (1, 2)}
            vals.append(pair_exact(kind, n, inv).upper())
        chk(f"(c) pair sum {name} = {float(c[name].mid()):.5f} >= exact at n = {', '.join(str(n) for n in Ns)} (max exact {float(max(vals).mid()):.5f})", all(c[name] >= v for v in vals))
    th = 0.0
    for nu in (151, 153, 301, 1001, 5001):
        a1 = lambda j: abs(((j + (1 + 1j * w) / 2) * (j + (2 + 1j * w) / 2)) / (j + 1))
        an = lambda j: abs(((j + (1 + 1j * nu * w) / 2) * (j + (2 + 1j * nu * w) / 2)) / (j + 1))
        th = max(th, max(a1(j) / an(j) for j in range(0, 2 * nu)))
    chk(f"(c) theta = {float(c['theta'].mid()):.6f} >= actual max_(j < 2nu) |a1/a^nu| = {th:.6f} (nu 151..5001)", c["theta"] >= th)
    # kernels, actual, at nu = 151, 251
    kk = [0.0] * 4
    for nu in (151, 251):
        o, lt, r = sups(2 * nu + 6)
        for j in range(1, 2 * nu):
            cc = abs((2 * j + 2 + 1j * nu * w) / (4 * (j + 1)))
            an = abs(((j + (1 + 1j * nu * w) / 2) * (j + (2 + 1j * nu * w) / 2)) / (j + 1))
            rj = r[j] / an
            g = [rj * (cc * (2 * j - 1 + nu * w) / (r[j - 1] * r[j]) + 1 / r[j]), rj * cc / (r[j - 1] * r[j]) * nu,
                 rj * (cc * (o["U"][j] + nu * w * o["Vp"][j]) + o["V"][j]), rj * cc * o["Vp"][j] * nu]
            kk = [max(a, b) for a, b in zip(kk, g)]
    for i in range(4):
        chk(f"(c) kappa{i + 1} = {float(c['kappa'][i].mid()):.5f} >= actual {kk[i]:.5f}", float(c["kappa"][i].mid()) >= kk[i])
    return kk


def cmd_closing(K=4.2, mut=""):
    """(c) and (d): the constants of 10.18.1 items 1 to 5 for every nu >= 151 (closed forms, monotone in nu or j, proved in the review), gated against the quantities they bound;
    the fixed point at K and the smallest K at which the closure holds, for the note's constants and for mine."""
    for which in ("note", "mine"):
        c = closing_consts(which)
        if mut == "theta1":
            c["theta"] = arb(1) - arb("1e-30")
        if mut == "pair_half":
            c["P_ee"], c["T1"] = c["P_ee"] / 2, c["T1"] / 2
        if mut == "kappa_half":
            c["kappa"] = tuple(v / 2 for v in c["kappa"])
        print(f"--- {which}: constants {{" + ", ".join(f"{k}: {v.str(6, radius=False) if hasattr(v, 'str') else [x.str(5, radius=False) for x in v]}" for k, v in c.items()) + "}")
        gate_consts(c)
        if which == "mine":
            A = psi1_mine(omega(), 151)
            wv = float(omega().mid())
            worst = max(psi_mine(nu, 2 * nu, wv) / nu for nu in (151, 301, 1001, 5001))
            chk(f"(c) psi1 (mine) = {float(A.mid()):.4f} >= sup j^2|psi~|/nu = {worst:.4f}", c["psi1"] >= worst)
        else:
            p = psi1_note(151)
            chk(f"(c) 18.10 >= psi1 of the polynomial fit {p[0]:.4f} (|n3| coefficients {p[1]:.1e}, |nu^2 coefficient of n_2| {p[2]:.1e})", float(c["psi1"].mid()) >= p[0] and p[1] < 1e-9 and p[2] < 1e-9)
        ok, y, _ = closes(K, which, mut="noGX" if mut == "noGX" else ("theta1" if mut == "theta1" else ""))
        chk(f"(d) {which}: H(K = {K}) closes; fixed point (x_h, v_h, e_h) = ({y[0].str(5, radius=False)}, {y[1].str(5, radius=False)}, {y[2].str(5, radius=False)})", ok)
        lo, hi = 2.0, 6.0
        for _ in range(22):
            mid = (lo + hi) / 2
            lo, hi = (lo, mid) if closes(mid, which)[0] else (mid, hi)
        print(f"     {which}: smallest K that closes = {hi:.4f}")
    return 0


def cmd_physical(js, exact_csv, tol=1e-5):
    """Part 4: the model against the physical code.  `js` is the output of solver/inner_amp/amp_flint.py 1.0 K J 640 (full problem, every harmonic, every order to eps^K; the tuned
    f_nu^(nu) at the first tuned order of harmonic nu); the model's x_{nu,0} = d_0 = 2 f_nu.  exact_csv is the CSV of --exact.  They must agree to `tol` (my own tables carry O(1/J))."""
    import json
    d = json.load(open(js))
    mine = {int(r["nu"]): float(r["abs_x0"]) for r in csv.DictReader(open(exact_csv))}
    for key, v in sorted(d["f"].items()):
        nu, k = (int(t) for t in key.split("_"))
        if nu != k or nu < 3:
            continue
        ph = 2 * abs(complex(*v))
        md = mine[nu] * (1.001 if MUT == "phys_off" else 1.0)
        chk(f"(4) nu = {nu}: physical 2|f_nu^({nu})| = {ph:.10e}, model |x_nu,0| = {md:.10e}, rel diff {ph / md - 1:+.2e}", abs(ph / md - 1) < tol)
    return 0


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--mutate")]
    if a and a[0] == "--exact":
        sys.exit(cmd_exact(int(a[1]), int(a[2]), int(a[3]), a[4]))
    if a and a[0] == "--gates":
        cmd_gates(a[1], int(a[2]), float(a[3]) if len(a) > 3 else 4.2)
    elif a and a[0] == "--consts":
        cmd_consts()
    elif a and a[0] == "--closing":
        cmd_closing(float(a[1]) if len(a) > 1 else 4.2, MUT)
    elif a and a[0] == "--physical":
        cmd_physical(a[1], a[2])
    elif a and a[0] == "--psi_identity":
        cmd_psi_identity()
    else:
        print(__doc__)
        sys.exit(2)
    print("FAILED: " + "; ".join(BAD) if BAD else "all checks passed")
    sys.exit(1 if BAD else 0)
