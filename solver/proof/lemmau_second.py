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
        for l in range(J - 1, -1, -1):
            cl = (2 * l + 2 + I * nu * w) / (4 * (l + 1))
            beta = (cl * Ss[l] + Sd[l + 1]) / self.T1[l + 1]
            u[l] = self.a1[l] / self.a(nu, l) * (u[l + 1] + beta)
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
        if self.mut == "noGX":
            G[k] = tau * gam[k] * 0 + 0.0
        Pb[k] = 2 * gam[k] / (k * w)
        Gb[k] = sum(m * Pb[m] * Gb[k - m] for m in range(2, k + 1, 2)) / k
        Q[nu] = Gb[k]
        ks = list(range(2, nu, 2))
        vs[nu] = sum(X[nu - kk] * (gam[kk] * (2 + (nu - kk) * w / r1) + G[kk] * (C["Ba"] + (nu - kk) * w * C["Bb"]))
                     + vs[nu - kk] * (gam[kk] / r1 + G[kk] * C["Bb"]) for kk in ks)
        j0 = max(2 * nu, 10)
        lam = sum(G[kk] * (cb * (C["Ths"] * X[nu - kk] + C["Thv"] * vs[nu - kk]) + C["Thd"] * X[nu - kk]) for kk in ks)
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
        rho = [1.0]
        for j in range(j0):
            rho.append(rho[-1] * abs(a1[j] / an[j]))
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
                if self.mut != "noGX":
                    bz += G[kk] * (cc * (X[m] * (o["U"][j] + m * w * o["Vp"][j]) + vs[m] * o["Vp"][j]) + X[m] * o["V"][j])
                else:
                    bz += G[kk] * (cc * vs[m] * o["Vp"][j])
            zq = 0.0 if self.mut == "noQ" else abs(rj - 1) * Q[nu]
            ZB.append(zq + abs(rj) * bz)
        Xl = []
        for l in range(j0):
            tot = Q[nu] + rho[j0] / rho[l] * C2 / (j0 - 1) + sum(rho[j] / rho[l] * ZB[j] for j in range(l, j0))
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
    M = Exact(J, prec)
    rows = []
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
        print(f"nu {nu:3d} |q| {rows[-1]['abs_q']:.4e} peak {pk:.5e} at l {at:4d} tail l|d| {tl:.3e} rad {rad:.1e}  [{time.time()-t0:.0f}s]", flush=True)
        with open(out, "w") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            wr.writeheader()
            wr.writerows(rows)
    return 0


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--mutate")]
    if a and a[0] == "--exact":
        sys.exit(cmd_exact(int(a[1]), int(a[2]), int(a[3]), a[4]))
    print(__doc__)
