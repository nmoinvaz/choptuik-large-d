#!/usr/bin/env python3
"""P6 route 3: hypothesis (B) of the 1/j identity for every tuned order, with explicit constants
(notes/P6_route3.md section 10.10, #361).

THE STATEMENT (hand proof in the note; this script evaluates the constants and checks them)
Target (nu, nu), nu odd >= 3. Inputs: the top-degree tables x_m = d^(m)[m], s_m = s^(m)[m], m = 1, 3, .., nu - 2, and the
top-degree lapses g^(k) = g^(k)[k], e^(k) = e^(k)[k], k even <= nu - 1 (pass_even / pass_odd of amp_flint). t_l = |T^1_l|,
r_m = t_{m+1}/t_m, t_1 = r_0, tau = 2 + t_1, X_m = sup_l |x_{m,l}| / t_l.
  Lemma C  (D_entire.md 6.3)   sum_{l=0}^n t_l t_{n-l} <= tau t_n, so the interior sum_{l=1}^{n-1} <= t_1 t_n (n >= 2).
  B8       |g^(k)_1| <= gamma_k = (1/8) sum X_{k1} X_{k-k1};  |g^(k)_i| <= G_k t_{i-1} / i for all i >= 1, with
           G_k = tau gamma_k + c_S tau sum_{k1 even, 2 <= k1 <= k-2} G_{k1} gamma_{k-k1},
           c_S = sup_{i >= 2} (sum_{a=1}^{i-1} t_{a-1} t_{i-1-a} / a) / t_{i-1}.
           (sum over the ordered odd pairs k1 + k2 = k.)
  B8s      |Ss_{m,l}| <= vs_m t_l and |s_{m,l}| <= (2l + 1 + m w) X_m t_l + vs_m t_l, vs_1 = 0,
           vs_m = sum_{k even <= m-1} { X_{m'} [gamma_k (2 + W/r_1) + G_k (B_a + W B_b)] + vs_{m'} [gamma_k / r_1 + G_k B_b] },
           m' = m - k, W = m' w, B_a = sup_{l >= 2} sum_{i=2}^l t_{i-1} t_{l-i} (2(l-i) + 1) / (i t_l), B_b = the same without
           the factor (2(l-i) + 1).
  B9       for j >= j0 = max(kappa nu, J0), the rest of Delta R_j / K_nu (every term of Ss_j and Sd_{j+1} but the i = 1 ones)
           obeys |rest_j| <= |rho_{j+1}| Lam_nu / j^2 <= C^rest_nu / j^2, where rho = T^1 / T^nu,
           Lam_nu = sum_{k even <= nu-1} G_k [cbar (Theta_s X_m + Theta_v vs_m) + Theta_d X_m], m = nu - k, cbar = 1/2 + w / (4 kappa),
           Theta_s = sup_{j >= J0} (j^2 U_j + (w/kappa) j^3 V'_j), Theta_v = sup_{j >= J0} j^2 V'_j, Theta_d = sup_{j >= J0} j^2 V_j,
           U_j = sum_{i=2}^j t_{i-1} t_{j-i} (2(j-i) + 1) / (i t_{j+1}), V'_j = the same without (2(j-i) + 1),
           V_j = sum_{i=2}^{j+1} t_{i-1} t_{j+1-i} / (i t_{j+1}),
           C^rest_nu = rho-bar_nu Lam_nu, rho-bar_nu = |rho^1_{j0}| (B2(i): |rho_j| decreases).
The sups over the small j are exact sums in arb; beyond L0 they are the grouped bound (i = 2, 3, 4 <= i <= n - 3, n - 2, n - 1,
n, by log-convexity, as D_entire.md 6.3 and B5), as an interval in x = 1/j on dyadic ranges, proved for n >= 7.

MODES
    python3 route3_rest.py --consts          the constants (arb, 128 bits; upper ends), with Lemma C, the grouping and the
                                             leading limits checked against the exact sums
    python3 route3_rest.py --symbolic        sympy: G_k of B8 = the series of tau Gamma / (1 - c_S tau Gamma), Gamma = X(e)^2 / 8,
                                             k <= 10, X_1..X_9, tau, c_S symbols
    python3 route3_rest.py K J [--out=F]     the tables of amp_flint_par (phys fit, 640 bits) through order K at J terms: B8, B8s, B9
                                             at every nu = 3..K, the table of C^rest_nu, the growth readings
    python3 route3_rest.py --diag F DUMP     where the bound loses: the peak of |x_m|/t against its late value, rho-bar against rho_J
    python3 route3_rest.py --units F DUMP    the true sup and C^rest in the units of section 10.8 (over nu X-bar^late), DUMP a route3_split --dump
    python3 route3_rest.py --growth F        the growth of C^rest_nu from the X_m of a --out file and, for nu > K, from the
                                             hypothesis X_m <= theta^(m-1), theta = 1/3 (a stated assumption, not a result)

RULES (fixed before the K = 11 run; the stored X_m, nothing else of this script's output, had been seen)
 1. B8 (gating): for every nu = 3..K, every even k <= nu - 1 and i = 1..J: |g_i| <= G_k t_{i-1} / i, and |g_1| <= gamma_k.
    A violation is |actual| > bound (1 + 1e-30) + 8 (radius of the ball). The worst ratio actual/bound is printed.
 2. B8s (gating): for every odd m <= K - 2 and l = 0..J: |Ss_{m,l}| <= vs_m t_l and |s_{m,l}| <= (2l + 1 + m w) X_m t_l + vs_m t_l. Ss is the
    table's (2l + 1 + i m w) x_{m,l} - s_{m,l}, the defining identity of s.
 3. B9 (gating): for every nu = 3..K and j0 <= j <= J - 1: |rest_j| <= C^rest_nu / j^2, with rest_j formed from the tables
    (lapses with g_0 = g_1 = 0, convolved with s_m and x_m, over T^nu_{j+1}). Also against the version without rho-bar
    (|rest_j| <= Lam_nu / j^2) and the table-Sigma version (the s-bound replaced by (2l + 1 + m w) Sigma_m t_l, Sigma_m = sup_l |s_{m,l}| / ((2l + 1 + m w) t_l), vs dropped).
 4. Constants (gating): Lemma C for n <= 3000 in arb; grouped >= exact for every 10 <= j <= 400 and every sum; the leading limits
    j^2 U_j -> t_1, j^3 V'_j -> t_1 / 2 + 1, j^2 V_j -> t_1 / 2 + 1 (the i = 2 term and the far end i = j, j + 1) within 50 / j at j = 2*10^4; r_m increasing for 1 <= m <= 200.
 5. Growth (a reading, not a gate): s = least-squares slope of ln C^rest_nu on nu over the tuned nu = 3..K, c = e^s, against
    the e^{0.736} of the route (section 11). Three versions: with rho-bar and the a-priori vs; without rho-bar and the a-priori vs;
    with rho-bar and the table Sigma. True sup of j^2 |DR_j / K_nu| over [J/2, J) is printed beside (total of route3_tuned).
 6. Controls (each must exit 1): --mutate=plant (3 x the B9 bound added at five j per nu), Gsmall (G_k / 100), thsmall (Theta / 100),
    gam (gamma_k / 2), tau2 (tau = 2 in G and in Lemma C), group (the interior term dropped from the grouped bound),
    cS (c_S / 3 in the symbolic check), nested (the nested term of G dropped in the symbolic check).
 7. Precision: the tables are acb balls at 640 bits, mp at 60 digits for the comparisons; the constants are arb at 128 bits,
    every printed bound its upper end. mp's 40-digit rounding of the constants is above their upper ends (rounded up).
"""
import json
import os
import sys
import time

import mpmath as mp
from flint import acb, acb_poly, arb, ctx

from outward import lo_str, up_str

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
KAPPA, J0, L0 = 2, 10, 60
THETA_X = mp.mpf(1) / 3 if MUT != "theta" else mp.mpf(1) / 10      # the stated hypothesis of --growth
DIG = 40


def ub(z):
    return float(z.mid().str(20, radius=False))


def maxub(zs):
    return max(zs, key=ub)


def arbl(x):
    """an arb as an mp number, its lower end (rounded down at DIG digits), for a quantity that is divided by"""
    u = x.lower()
    m, e = u.mid().man_exp()
    return mp.ldexp(mp.mpf(int(m)), int(e)) * (1 - mp.power(10, -DIG + 2))


def arbs(x):
    """an arb as an mp number, its upper end (rounded up at DIG digits)"""
    u = x.upper()
    m, e = u.mid().man_exp()
    v = mp.ldexp(mp.mpf(int(m)), int(e))
    return v * (1 + mp.power(10, -DIG + 2))


# ---------------------------------------------------------------------- the constants (arb)

class Consts:
    def __init__(self, N=20100):
        ctx.prec = 128
        self.w = 2 * arb.pi() / arb("1.64389375")
        w2 = self.w * self.w / 4
        self.r = [((arb(m) + arb(1) / 2) ** 2 + w2).sqrt() * ((arb(m) + 1) ** 2 + w2).sqrt() / (m + 1) for m in range(N + 2)]
        self.t = [arb(1)]
        for m in range(N + 1):
            self.t.append(self.t[-1] * self.r[m])
        self.t1 = self.t[1]
        self.tau = 2 + self.t1 if MUT != "tau2" else arb(2)
        self.r1 = self.r[1]

    def ratio(self, nu, j0):
        """rho-bar = |rho^1_{j0}| = prod_{m < j0} |a^1_m| / |a^nu_m|, an arb (upper end used)"""
        w2 = self.w * self.w / 4
        p = arb(1)
        for m in range(j0):
            a1 = (((arb(m) + arb(1) / 2) ** 2 + w2) * ((arb(m) + 1) ** 2 + w2)).sqrt()
            an = (((arb(m) + arb(1) / 2) ** 2 + nu * nu * w2) * ((arb(m) + 1) ** 2 + nu * nu * w2)).sqrt()
            p *= a1 / an
        return p

    # exact sums over 2 <= i <= n of w_i t_{i-1} t_{n-i} / t_M
    def S(self, n, M, kind):
        t = self.t
        tot = arb(0)
        for i in range(2, n + 1):
            wi = arb(2 * (n - i) + 1) / i if kind == "a" else arb(1) / i
            tot += wi * t[i - 1] * t[n - i]
        return tot / t[M]

    def grouped(self, kind, d, dM, p, x):
        """upper bound of j^p S(n = j + d, M = j + dM, kind) for j in 1/x, x an arb ball in [0, 1/L0] (n >= 7)"""
        t1, t2, t3 = self.t[1], self.t[2], self.t[3]

        def term(coef, nums, dens, extra):
            e = p + len(nums) - len(dens) + extra                # power of j
            assert e <= 0, e
            v = coef
            for c in nums:
                v = v * (1 + c * x)
            for c in dens:
                v = v / (1 + c * x)
            for _ in range(-e):
                v = v * x
            return v

        def inv(k):                                              # t_{n-k} / t_M <= prod_{q=1}^{c} 1 / (M - q + 1/2), j-power -c
            c = dM - d + k
            return [dM - q + arb(1) / 2 for q in range(1, c + 1)], c

        def one(coef, i_const, kw, kt, cnt=False):
            """term with weight at i = i_const (a number) or n - kw (i_const None), t_{n-kt}"""
            dens, c = inv(kt)
            nums = []
            if i_const is not None:
                wc = (arb(2) / i_const if kind == "a" else arb(1) / i_const)
                if kind == "a":
                    nums.append(d - i_const + arb(1) / 2)
            else:
                wc = arb(2 * kw + 1) if kind == "a" else arb(1)
                dens = dens + [arb(d - kw)]
            if cnt:
                nums.append(arb(d - 6))
            if MUT == "group" and cnt:
                return arb(0)
            return term(coef * wc, nums, dens, 0)

        tot = (one(t1, 2, None, 2) + one(t2, 3, None, 3) + one(t3, 4, None, 4, cnt=True)
               + one(t2, None, 2, 3) + one(t1, None, 1, 2) + one(arb(1), None, 0, 1))
        return tot

    def sup_grouped(self, f):
        """upper end of f(x) over x in [0, 1/(L0 + 1)]: dyadic ranges of j in [a, 2a], then the tail [2^14 a, oo)"""
        best, a = None, L0 + 1
        for _ in range(14):
            v = f((arb(1) / (2 * a)).union(arb(1) / a)).upper()
            best = v if best is None or ub(v) > ub(best) else best
            a *= 2
        v = f(arb(0).union(arb(1) / a)).upper()
        return v if ub(v) > ub(best) else best

    def consts(self, kappa=KAPPA, J0_=J0, L0_=L0):
        t, r, w = self.t, self.r, self.w
        out = {}
        for k in range(1, 201):                                 # r_m increasing for m >= 1 (D_entire.md 6.3)
            assert r[k + 1] > r[k], k
        # Theta_s, Theta_d
        ex = []
        for j in range(J0_, L0_ + 1):
            ex.append(j * j * self.S(j, j + 1, "a") + (w / kappa) * j * j * j * self.S(j, j + 1, "b"))
        gs = self.sup_grouped(lambda x: self.grouped("a", 0, 1, 2, x) + (w / kappa) * self.grouped("b", 0, 1, 3, x))
        out["Theta_s"] = maxub([e.upper() for e in ex] + [gs])
        ex = [j * j * self.S(j, j + 1, "b") for j in range(J0_, L0_ + 1)]
        gv = self.sup_grouped(lambda x: self.grouped("b", 0, 1, 2, x))
        out["Theta_v"] = maxub([e.upper() for e in ex] + [gv])
        ex = [j * j * self.S(j + 1, j + 1, "b") for j in range(J0_, L0_ + 1)]
        gd = self.sup_grouped(lambda x: self.grouped("b", 1, 1, 2, x))
        out["Theta_d"] = maxub([e.upper() for e in ex] + [gd])
        # B_a, B_b: sup over l >= 2 of S(l, l, kind)
        for kind, name in (("a", "B_a"), ("b", "B_b")):
            ex = [self.S(l, l, kind).upper() for l in range(2, L0_ + 1)]
            gg = self.sup_grouped(lambda x, kind=kind: self.grouped(kind, 0, 0, 0, x))
            out[name] = maxub(ex + [gg])
        # c_S: sup over i >= 2 of S_i / t_{i-1}, S_i = sum_{a=1}^{i-1} t_{a-1} t_{i-1-a} / a
        vals = []
        for i in range(2, L0_ + 1):
            s = sum(t[a - 1] * t[i - 1 - a] / a for a in range(1, i))
            vals.append((s / t[i - 1]).upper())
        tail = (1 + self.t1 / 2 + arb(1) / L0_) / (L0_ - arb(1) / 2)
        out["c_S"] = maxub(vals + [tail.upper()])
        out["t1"], out["tau"], out["r1"] = self.t1.upper(), self.tau.upper(), self.r1
        out["cbar"] = (arb(1) / 2 + w / (4 * kappa)).upper()
        out["w"] = w
        return out

    def lemmas(self):
        """rule 4"""
        t, r = self.t, self.r
        ok = True
        worst = arb(0)
        for n in range(2, 3001):                                 # Lemma C: the interior sum <= t_1 t_n, and the whole <= tau t_n
            s = sum(t[l] * t[n - l] for l in range(1, n))
            q = (s / (self.t1 * t[n])).upper()
            worst = maxub([worst, q])
            if not (s <= self.t1 * t[n] if MUT != "tau2" else s + 2 * t[n] <= self.tau * t[n]):
                ok = False
        print(f"  Lemma C, n = 2..3000: worst (interior sum) / (t_1 t_n) = {float(worst):.6g}  {'ok' if ok else 'FAILS'}")
        r0, r1_, r2_ = self.r[0], self.r[1], self.r[2]
        small = [(self.S(2, 3, "a"), 1 / (2 * r1_ * r2_)),                       # U_2: i = 2 only, (2(j-i)+1) = 1
                 (self.S(2, 3, "b"), 1 / (2 * r1_ * r2_)),                       # V'_2
                 (self.S(3, 3, "b"), r0 / (2 * r1_ * r2_) + 1 / (3 * r2_)),      # V_2: i = 2, 3
                 (self.S(2, 2, "a"), 1 / (2 * r1_))]                              # B_a at l = 2
        sm_ok = all((a - b).abs_upper() < 1e-30 for a, b in small)
        print(f"  smallest cases of U, V', V, B_a against their closed forms in r_0, r_1, r_2: {'ok' if sm_ok else 'FAILS'}")
        ok = ok and sm_ok
        gw, gok = 0.0, True
        for kind, d, dM, p in (("a", 0, 1, 2), ("b", 0, 1, 3), ("b", 1, 1, 2), ("a", 0, 0, 0), ("b", 0, 0, 0)):
            for j in range(10, 401):
                ex = self.S(j + d, j + dM, kind) * self._pw(arb(j), p)
                gr = self.grouped(kind, d, dM, p, arb(1) / j)
                if not gr.lower() >= ex.upper():
                    gok = False
                    print(f"    grouped < exact: {kind} d={d} dM={dM} j={j}")
                    break
                gw = max(gw, ub(ex / gr))
        print(f"  grouped bound >= exact sum, j = 10..400, five sums: worst exact/grouped = {gw:.4f}  {'ok' if gok else 'FAILS'}")
        j = 20000
        t1 = ub(self.t1)
        U = ub(self.S(j, j + 1, "a") * self._pw(arb(j), 2))
        Vp = ub(self.S(j, j + 1, "b") * self._pw(arb(j), 3))
        V = ub(self.S(j + 1, j + 1, "b") * self._pw(arb(j), 2))
        lim = abs(U - t1) <= 50 / j and abs(Vp - t1 / 2 - 1) <= 50 / j and abs(V - t1 / 2 - 1) <= 50 / j
        print(f"  leading limits at j = 20000: j^2 U = {U:.6f}, j^3 V' = {Vp:.6f}, j^2 V = {V:.6f} against t_1 = {t1:.6f}, "
              f"t_1/2 + 1 = {t1 / 2 + 1:.6f}  {'ok' if lim else 'FAILS'}")
        return ok and gok and lim

    @staticmethod
    def _pw(j, p):
        v = arb(1)
        for _ in range(p):
            v = v * j
        return v


def show(C, c):
    print("constants (upper ends, 128-bit arb; w = 2 pi / 1.64389375):")
    for k in ("t1", "tau", "r1", "cbar", "c_S", "B_a", "B_b", "Theta_s", "Theta_v", "Theta_d"):
        print(f"  {k:8s} = {up_str(c[k], 8) if k != 'r1' else lo_str(c[k], 8) + ' (lower end)'}")


# ---------------------------------------------------------------------- the recursions for G, gamma, Y

def make_G(X, c, ks):
    """gamma_k, G_k (B8) for even k in ks from X = {odd m: X_m} (mp numbers), c the mp constants"""
    tau, cS = c["tau"], c["c_S"]
    gam, G = {}, {}
    for k in ks:
        gam[k] = sum(X[k1] * X[k - k1] for k1 in range(1, k, 2)) / 8
        if MUT == "gam":
            gam[k] /= 2
    for k in ks:
        G[k] = tau * gam[k] + cS * tau * sum(G[k1] * gam[k - k1] for k1 in range(2, k - 1, 2))
        if MUT == "Gsmall":
            G[k] /= 100
    return gam, G


def make_vs(X, gam, G, c, ms):
    """vs_m (B8s) for odd m in ms"""
    w = c["w"]
    vs = {1: mp.mpf(0)}
    for m in ms:
        if m == 1:
            continue
        v = mp.mpf(0)
        for k in range(2, m, 2):
            mp_ = m - k
            W = mp_ * w
            v += X[mp_] * (gam[k] * (2 + W / c["r1"]) + G[k] * (c["B_a"] + W * c["B_b"])) + vs[mp_] * (gam[k] / c["r1"] + G[k] * c["B_b"])
        vs[m] = v
    return vs


def lam_nu(nu, X, vs, G, c):
    th_s, th_v, th_d = c["Theta_s"], c["Theta_v"], c["Theta_d"]
    if MUT == "thsmall":
        th_s, th_v, th_d = th_s / 100, th_v / 100, th_d / 100
    return sum(G[k] * (c["cbar"] * (th_s * X[nu - k] + th_v * vs[nu - k]) + th_d * X[nu - k]) for k in range(2, nu, 2))


# ---------------------------------------------------------------------- --consts, --symbolic

def run_consts():
    C = Consts()
    print("checks of the lemmas used by the constants")
    ok = C.lemmas()
    c = C.consts()
    show(C, c)
    return ok


def run_symbolic():
    import sympy as sp
    e = sp.Symbol("e")
    tau, cS = sp.symbols("tau c_S")
    if MUT == "cS":
        cS_used = cS / 3
    else:
        cS_used = cS
    N = 10
    X = {m: sp.Symbol(f"X{m}") for m in range(1, N, 2)}
    gam = {k: sum(X[k1] * X[k - k1] for k1 in range(1, k, 2)) / 8 for k in range(2, N + 1, 2)}
    G = {}
    for k in range(2, N + 1, 2):
        nested = 0 if MUT == "nested" else sum(G[k1] * gam[k - k1] for k1 in range(2, k - 1, 2))
        G[k] = sp.expand(tau * gam[k] + cS_used * tau * nested)
    Xs = sum(X[m] * e ** int(m) for m in X)
    Gam = sp.expand(Xs ** 2 / 8)
    ser = sp.series(tau * Gam / (1 - cS * tau * Gam), e, 0, N + 1).removeO()
    ok = True
    for k in range(2, N + 1, 2):
        d = sp.expand(ser.coeff(e, k) - G[k])
        good = d == 0
        ok &= good
        print(f"  k = {k}: G_k - [e^k] tau Gamma/(1 - c_S tau Gamma) = {d if not good else 0}  {'ok' if good else 'FAILS'}")
    print("  G_2 =", G[2], "; G_4 =", sp.factor(G[4]))
    return ok


# ---------------------------------------------------------------------- the tables

def bi(x):
    import route3_tuned as RT
    return RT.AF.to_mp(x)


def cv(u, v, n):
    c = (acb_poly(u[:n + 1]) * acb_poly(v[:n + 1])).coeffs()
    return c[:n + 1] + [acb(0)] * (n + 1 - len(c))


def run_tables(K, J, out):
    import route3_tuned as RT
    AF = RT.AF
    t0 = time.time()
    mp.mp.dps = 60
    Cn = Consts()
    c_arb = Cn.consts()
    c = {k: (arbs(v) if k != "w" else mp.mpf(0)) for k, v in c_arb.items() if k != "w"}
    c["r1"] = arbl(c_arb["r1"])
    show(Cn, c_arb)
    print(f"[{time.time() - t0:.0f} s] constants")
    mp.mp.dps = 60
    prec = 640
    if RT.BASE is AF.Amp:
        raise SystemExit("needs amp_flint_par (drop --serial)")
    A = RT.Seq(1.0, K, J, prec=prec, dps=60, fit="phys")
    A.run(verbose=False)
    print(f"[{time.time() - t0:.0f} s] amp_flint to order {K}, J = {J}, phys fit, {prec} bits", flush=True)
    w = A.wmp                                                    # the tables' omega, 60 digits
    c["w"] = w
    H = A.H
    t1l = RT.kummer(1, A.w, J + 3)
    tt = [abs(bi(z)) for z in t1l]                               # t_l, l = 0..J+2
    assert abs(tt[1] - c["t1"]) / tt[1] < mp.mpf("1e-25"), "t_1 of the tables and of the constants differ"
    xt = {m: [row[H + m] for row in A.d[m]] for m in range(1, K - 1, 2)}
    st = {m: [row[H + m] for row in A.s[m]] for m in range(1, K - 1, 2)}
    gt = {k: [row[H + k] for row in A.g[k]] for k in range(2, K, 2)}
    X, Sg = {}, {}
    for m in xt:
        X[m] = max(abs(bi(xt[m][l])) / tt[l] for l in range(J + 1))
        Sg[m] = max(abs(bi(st[m][l])) / ((2 * l + 1 + m * w) * tt[l]) for l in range(J + 1))
    print("table constants: X_m = max_l |x_m,l| / t_l, Sigma_m = max_l |s_m,l| / ((2l + 1 + m w) t_l)")
    print("| m | X_m | Sigma_m |\n|---|---|---|")
    for m in X:
        print(f"| {m} | {mp.nstr(X[m], 6)} | {mp.nstr(Sg[m], 6)} |")
    ok = True
    ks = list(range(2, K, 2))
    gam, G = make_G(X, c, ks)
    vs = make_vs(X, gam, G, c, list(range(1, K - 1, 2)))
    # ---- rule 1: B8
    print("\nB8 (rule 1): worst actual/bound over i = 1..J")
    print("| k | gamma_k | G_k | worst |g_1|/gamma_k | worst |g_i| i / (G_k t_{i-1}) (at i) |\n|---|---|---|---|---|")
    b8 = True
    for k in ks:
        rad = lambda z: RT.rad_mp(z)
        r1 = abs(bi(gt[k][1])) / gam[k]
        best, ib = mp.mpf(0), 0
        for i in range(1, J + 1):
            a = abs(bi(gt[k][i])) * i / (G[k] * tt[i - 1])
            if a > best:
                best, ib = a, i
        viol = r1 > 1 + mp.mpf("1e-30") + 8 * rad(gt[k][1]) / gam[k] or best > 1 + mp.mpf("1e-30") + mp.mpf("1e-50")
        b8 &= not viol
        print(f"| {k} | {mp.nstr(gam[k], 5)} | {mp.nstr(G[k], 5)} | {mp.nstr(r1, 4)} | {mp.nstr(best, 4)} ({ib}) |")
    print(f"B8 {'holds' if b8 else 'FAILS'}")
    ok &= b8
    # ---- rule 2: B8s
    print("\nB8s (rule 2): worst actual/bound over l = 0..J")
    print("| m | vs_m | worst \\|Ss\\|/(vs_m t_l) | worst \\|s\\|/(((2l+1+m w) X_m + vs_m) t_l) | true max \\|Ss\\|/t_l |\n|---|---|---|---|---|")
    b8s = True
    for m in X:
        wr1, wr2, wr3 = mp.mpf(0), mp.mpf(0), mp.mpf(0)
        for l in range(J + 1):
            ssv = (2 * l + 1 + 1j * m * w) * bi(xt[m][l]) - bi(st[m][l])
            wr3 = max(wr3, abs(ssv) / tt[l])
            if m > 1:
                wr1 = max(wr1, abs(ssv) / (vs[m] * tt[l]))
            wr2 = max(wr2, abs(bi(st[m][l])) / (((2 * l + 1 + m * w) * X[m] + vs[m]) * tt[l]))
        viol = wr1 > 1 + mp.mpf("1e-30") or wr2 > 1 + mp.mpf("1e-30")
        b8s &= not viol
        print(f"| {m} | {mp.nstr(vs[m], 5)} | {mp.nstr(wr1, 4) if m > 1 else '—'} | {mp.nstr(wr2, 4)} | {mp.nstr(wr3, 4)} |")
    print(f"B8s {'holds' if b8s else 'FAILS'}")
    ok &= b8s
    # ---- rule 3: B9, and the growth table
    print("\nB9 (rule 3) at the first tuned order (nu, nu)")
    vz = {m: mp.mpf(0) for m in X}
    rows, rec = [], {"K": K, "J": J, "X": {str(m): str(X[m]) for m in X}, "Sigma": {str(m): str(Sg[m]) for m in Sg}, "nu": {}}
    print("| ν | j0 | ρ̄_ν | Λ_ν | C^rest (a priori vs, ρ̄) | C^rest (Σ table, ρ̄) | no ρ̄, a priori vs | worst actual/C^rest at j | worst actual/Λ | worst actual/(\\|ρ_{j+1}\\|Λ/j²) | "
          "true sup j²\\|ΔR/K\\|, j ≥ j0 | over [J/2, J) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for nu in range(3, K + 1, 2):
        j0 = max(KAPPA * nu, J0)
        rb = arbs(Cn.ratio(nu, j0))
        ms = list(range(1, nu - 1, 2))
        Lam = lam_nu(nu, X, vs, G, c)
        Lam_t = lam_nu(nu, Sg, vz, G, c) + sum(G[k] * c['Theta_d'] * (X[nu - k] - Sg[nu - k]) for k in range(2, nu, 2))
        Crest = rb * Lam
        Crest_t = rb * Lam_t
        T = RT.kummer(nu, A.w, J + 2)
        cj = {j: (2 * j + 2 + acb(0, nu) * A.w) / (4 * (j + 1)) for j in range(2, J)}
        rest = {j: acb(0) for j in range(2, J)}
        for k in range(2, nu, 2):
            m = nu - k
            gg = [acb(0), acb(0)] + gt[k][2:J + 1]
            SS, SD = cv(gg, st[m], J), cv(gg, xt[m], J)
            for j in range(2, J):
                rest[j] += -(cj[j] * SS[j] + SD[j + 1]) / T[j + 1]
        bound = {j: Crest / j ** 2 for j in range(j0, J)}
        if MUT == "plant":
            for j in (j0 + 3, j0 + 50, j0 + 100, J // 2, J - 2):
                rest[j] = rest[j] + acb(float(3 * bound[j]))
        worst, jw = mp.mpf(0), 0
        wl, ws = mp.mpf(0), mp.mpf(0)
        viol = 0
        for j in range(j0, J):
            a = abs(bi(rest[j]))
            q = a / bound[j]
            if q > worst:
                worst, jw = q, j
            wl = max(wl, a * j ** 2 / Lam)
            ws = max(ws, a * j ** 2 / (tt[j + 1] / abs(bi(T[j + 1])) * Lam))
            if q > 1 + mp.mpf("1e-30") + 8 * RT.rad_mp(rest[j]) / bound[j]:
                viol += 1
        ys, invK, errs = A.R_seq(nu, nu)
        tot = {j: abs((ys[j - 1] - ys[j - 2]) * invK) * j * j for j in range(2, J)}
        sup_all = max(tot[j] for j in range(j0, J))
        sup_late = max(tot[j] for j in range(J // 2 + 1, J))
        good = viol == 0 and ws <= 1 + mp.mpf("1e-30")
        ok &= good
        rows.append((nu, Crest, Crest_t, rb * 0 + Lam))
        rec["nu"][str(nu)] = {"rho_bar": str(rb), "Lam": str(Lam), "C": str(Crest), "C_table": str(Crest_t), "worst": str(worst),
                              "sup_all": str(sup_all), "sup_late": str(sup_late)}
        print(f"| {nu} | {j0} | {mp.nstr(rb, 4)} | {mp.nstr(Lam, 5)} | {mp.nstr(Crest, 5)} | {mp.nstr(Crest_t, 5)} | {mp.nstr(Lam, 5)} | "
              f"{mp.nstr(worst, 4)} ({jw}) | {mp.nstr(wl, 4)} | {mp.nstr(ws, 4)} | {mp.nstr(sup_all, 4)} | {mp.nstr(sup_late, 4)} |"
              f"{'' if good else '  VIOLATIONS: ' + str(viol)}", flush=True)
    print(f"B9 {'holds' if ok else 'FAILS'} [{time.time() - t0:.0f} s]")
    # ---- rule 5: growth
    nus = [r[0] for r in rows]
    print("\ngrowth over the tuned nu (rule 5): s = slope of ln v on nu, c = e^s; the route affords e^0.736 = 2.09")
    for name, idx in (("C^rest, a priori vs, with rho-bar", 1), ("C^rest, table Sigma, with rho-bar", 2), ("Lam (no rho-bar), a priori vs", 3)):
        vals = [(r[0], r[idx]) for r in rows]
        sl = slope(vals)
        print(f"  {name}: values {', '.join(mp.nstr(v, 4) for _, v in vals)}; s = {sl:.4f}, c = {float(mp.exp(sl)):.4f}")
    if out:
        json.dump(rec, open(out, "w"))
    return ok


def slope(vals):
    n = len(vals)
    xs = [mp.mpf(v[0]) for v in vals]
    ys = [mp.log(v[1]) for v in vals]
    mx, my = sum(xs) / n, sum(ys) / n
    return float(sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs))


def run_growth(path):
    rec = json.load(open(path))
    mp.mp.dps = 50
    Cn = Consts()
    ca = Cn.consts()
    c = {k: (arbs(v) if k != "w" else mp.mpf(0)) for k, v in ca.items() if k != "w"}
    c["r1"] = arbl(ca["r1"])
    c["w"] = 2 * mp.pi / mp.mpf("1.64389375")
    K = rec["K"]
    X = {int(m): mp.mpf(v) for m, v in rec["X"].items()}
    meas = max(X)
    print(f"measured X_m, m = 1..{meas}; ratio to theta^(m-1), theta = 1/3 (the assumption must hold on them):")
    print("  " + ", ".join(f"{m}: {mp.nstr(X[m] / THETA_X ** int(m - 1), 4)}" for m in X))
    assert all(X[m] <= THETA_X ** int(m - 1) for m in X), "the hypothesis fails on the measured X_m"
    NU = 41
    for m in range(meas + 2, NU, 2):
        X[m] = THETA_X ** int(m - 1)
    ks = list(range(2, NU, 2))
    gam, G = make_G(X, c, ks)
    vs = make_vs(X, gam, G, c, list(range(1, NU - 1, 2)))
    print("\nC^rest_nu under X_m <= theta^(m-1) for m > %d (an assumption; values for nu <= %d are the measured ones):" % (meas, meas + 2))
    print("| ν | ρ̄_ν | Λ_ν | C^rest = ρ̄ Λ | Λ_ν / Λ_{ν-2} |\n|---|---|---|---|---|")
    vals, vl = [], []
    prev = None
    for nu in range(3, NU, 2):
        j0 = max(KAPPA * nu, J0)
        rb = arbs(Cn.ratio(nu, j0))
        Lam = lam_nu(nu, X, vs, G, c)
        vals.append((nu, rb * Lam))
        vl.append((nu, Lam))
        print(f"| {nu} | {mp.nstr(rb, 4)} | {mp.nstr(Lam, 5)} | {mp.nstr(rb * Lam, 5)} | {mp.nstr(Lam / prev, 4) if prev else '—'} |")
        prev = Lam
    for name, v in (("C^rest", vals), ("Lam (no rho-bar)", vl)):
        for lo in (3, 11, 21):
            vv = [x for x in v if x[0] >= lo]
            print(f"  {name}, slope of ln v on nu over nu = {lo}..{NU - 1}: s = {slope(vv):.4f}, c = {float(mp.exp(slope(vv))):.4f}")
    # the pole of 1/(1 - c_S tau Gamma): c_S tau X(e)^2 / 8 = 1
    f = lambda e: c["c_S"] * c["tau"] * sum(X[m] * e ** int(m) for m in X) ** 2 / 8 - 1
    es = mp.findroot(f, 1.0)
    print(f"  pole of tau Gamma/(1 - c_S tau Gamma): e* = {mp.nstr(es, 5)}, so G_k ~ {mp.nstr(1 / es, 5)}^k (per unit of k)")
    # the homogeneous part of the vs recursion, vs_m = sum_k a_k vs_{m-k} + source: its root 1 = sum_k a_k e^k
    a = {k: gam[k] / c["r1"] + G[k] * c["B_b"] for k in ks}
    ev = mp.findroot(lambda e: sum(a[k] * e ** int(k) for k in a) - 1, 1.1)
    print(f"  root of 1 = sum_k a_k e^k (a_k = gamma_k / r_1 + G_k B_b, the homogeneous part of vs): e = {mp.nstr(ev, 5)}, "
          f"vs_m ~ {mp.nstr(1 / ev, 5)}^m")
    print(f"  so Lam_nu falls like at most max(1/e*, 1/e_vs)^nu = {mp.nstr(max(1 / es, 1 / ev), 5)}^nu, "
          f"if X_m <= theta^(m-1) for every m")
    return True


def run_units(path, dump):
    """C^rest_nu and the true sup of j^2 |DR_j / K_nu| over [J/2, J) in the units of section 10.7/10.8: divided by nu and by the
    late envelope X-bar^late_{nu-2} (max over [J/2, J] of |x_l| / |T^{nu-2}_l|) of a route3_split.py --dump=F file"""
    mp.mp.dps = 30
    rec = json.load(open(path))
    xl = json.load(open(dump))
    print("| ν | X̄^late_{ν−2} | true sup over [J/2, J) / (ν X̄^late) | C^rest / (ν X̄^late) | C^rest / true sup (all j ≥ j0) |\n|---|---|---|---|---|")
    for nu in range(5, rec["K"] + 1, 2):
        r = rec["nu"][str(nu)]
        xlate = mp.mpf(xl[str(nu)]["xlate"])
        late = mp.mpf(r["sup_late"]) / (nu * xlate)
        cr = mp.mpf(r["C"]) / (nu * xlate)
        print(f"| {nu} | {mp.nstr(xlate, 4)} | {mp.nstr(late, 4)} | {mp.nstr(cr, 4)} | {mp.nstr(mp.mpf(r['C']) / mp.mpf(r['sup_all']), 4)} |")
    return True


def run_diag(path, dump):
    """where the bound loses (rule 5): the peak X_m against the late amplitude of x_m, and rho-bar against rho at j = J, from a
    route3_split --dump=F file (x_{nu-2} at every l) and the --out file of the table run"""
    import route3_tuned as RT
    mp.mp.dps = 40
    rec = json.load(open(path))
    d = json.load(open(dump))
    J = d["J"]
    w = acb(arb(mp.nstr(2 * mp.pi / mp.mpf("1.64389375"), 45)))
    ctx.prec = 200
    cx = lambda q: mp.mpc(mp.mpf(q[0]), mp.mpf(q[1]))
    T1 = [abs(AFto(z)) for z in RT.kummer(1, w, J + 2)]
    print("| ν | m = ν−2 | X_m (peak of \\|x\\|/t) | late \\|x_J\\|/t_J | X_m / late | ρ̄_ν | \\|ρ_J\\| | ρ̄_ν / \\|ρ_J\\| | \\|ρ_J\\| Λ_ν / (ν X̄^late) |\n|---|---|---|---|---|---|---|---|---|")
    for nu in range(5, rec["K"] + 1, 2):
        X = [cx(q) for q in d[str(nu)]["X"]]
        pk = max(abs(X[l]) / T1[l] for l in range(J + 1))
        late = abs(X[J]) / T1[J]
        Tn = RT.kummer(nu, w, J + 2)
        rho = T1[J] / abs(AFto(Tn[J]))
        rb = mp.mpf(rec["nu"][str(nu)]["rho_bar"])
        print(f"| {nu} | {nu - 2} | {mp.nstr(pk, 4)} | {mp.nstr(late, 4)} | {mp.nstr(pk / late, 4)} | {mp.nstr(rb, 4)} | "
              f"{mp.nstr(rho, 4)} | {mp.nstr(rb / rho, 4)} | "
              f"{mp.nstr(rho * mp.mpf(rec['nu'][str(nu)]['Lam']) / (nu * mp.mpf(d[str(nu)]['xlate'])), 4)} |")
    return True


def AFto(z):
    import route3_tuned as RT
    return RT.AF.to_mp(z)


def main():
    if "--diag" in sys.argv:
        a = [x for x in sys.argv[1:] if not x.startswith("--")]
        return run_diag(a[0], a[1])
    if "--units" in sys.argv:
        a = [x for x in sys.argv[1:] if not x.startswith("--")]
        return run_units(a[0], a[1])
    if "--consts" in sys.argv:
        return run_consts()
    if "--symbolic" in sys.argv:
        return run_symbolic()
    if "--growth" in sys.argv:
        return run_growth(next(a for a in sys.argv[1:] if not a.startswith("--")))
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    out = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--out=")), None)
    return run_tables(int(args[0]), int(args[1]), out)


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    good = main()
    print("PASS" if good else "FAIL")
    sys.exit(0 if good else 1)
