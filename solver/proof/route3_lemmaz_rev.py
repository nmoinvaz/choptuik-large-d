#!/usr/bin/env python3
"""Independent review of Lemma Z for every order (notes/P6_route3.md 10.16, 10.19, 10.20; issue #361; proof/lemmaZ_review.md).  A second implementation: no import from route3_super.py.

REBUILT, READ, SHARED
  rebuilt   the exact majorant table X_r(l), odd r <= N0 (`--rebuild`): the lapses e, g and S-hat of 10.10.1 and the backward step X(l) = (X(l+1) + beta(l)) / |a_l| of 10.15.1, with
            arb_poly products.  Written without the author's loops: the aggregated recursion uses G = exp(sum E_i z^i / (2 i)) - 1 and Sa = Sb / (2 - exp(..)) (Newton exp and inverse),
            checked against plain loops (`--check_series`).  The tables of N0 = 99 (l <= 2910), 21 and 41 (l <= 6000) are made here; N0 = 99 and 21 equal the author's pickles byte for byte.
  read      Crude's levels (`crude351.pkl`: the late-level inputs of H1, not reviewed here), and, for comparison only, the author's tables.  Numbers of notes/P6_route3.md 10.20.2 are copied into
            REF below, as reference values.
  shared    the model (|a^nu_l|, |c_j|, S-hat's slot), omega = 2 pi / 1.64389375, the template constants of 10.19 (mu = 9/10, q = 35/1000, rho = 13/10, u~ = 1.02, c = 1.81), the aggregated
            recursion of 10.16.1 step 2 (H, E, G, S-hat, beta with eps^r), Crude's levels.
  The B-values below are evaluations at midpoints (the table's own radii, 1e-59 relative, would swamp the n >= 3 parts), not enclosures.

MODES (python-flint arb; each prints `exit 0|1`)
  --rebuild N0 LMAX CRUDE OUT [--crude53]   the majorant table.  --crude53 reads Crude's levels at 53 bits as the author's exact_fast does (it widens each level by 1e-16, upward); only then is the
                                           result bit for bit the author's.
  --cmp_table A B [N0]                      worst relative difference of two tables (gate 1e-30)
  --check_series TABLE                      series (exp, inverse by Newton) against the plain loops, nu = 553
  --weights                                 item 5 by numbers: sum over compositions of prod w_m against n^3 W^(n-1) w_M (n = 2..6, M < 3201), S_w, rho^-s (nu/M)^2
  --lemma TABLE NU,NU,.. [N0]               B1/D' (whole recursion and refined kernels), B2/D' (10.19) and B2'/D' (weighted) on the diagonal and a spread of l, with the note's values as gates
  --direct TABLE NU L                       the order-resolved template run (X_m = theta T_m, m >= N0 + 2; exact table below): the n-tail parts by a theta-polynomial and by two classes of orders,
                                           the composition sum at l = 0 written out, and direct against the weighted bound; --direct_l0 TABLE NU,.. : the trend in nu at l < 3
  --env TABLE N0                            the convolution lemma on planted sequences, and the envelope constants of 10.20.1 items 1, 2 rebuilt from the lemmas, gated on (1002, L)
  --monotone TABLE                          the closed bound of items 3, 4 over odd nu in [1437, 10^6 + 1], the refined B1/D' over the band, fixed-l monotonicity, the join at 1435 / 2598
  --direct_cut TABLE CRUDE NU L [N0]        the order-resolved run with the cut (X_m = T_m below l = ceil(1.81 m), U_m t_l above), n-tail parts against B1 refined, B2 and B2'
  --cut_groups TABLE CRUDE NU [L]           pairs (grid) and triples (coarse grid) of tails with the cut: group profile against the group slot of order nu, which 10.19.1 needs; --mutate=cut fails
  --cut_slots TABLE CRUDE                   10.19.1's 'a cut tail is below the slot': it is, for the slot of order nu, and not for the slot of order m (first l, per m)
  --all T99 T21 T41 [A99 A21 [CRUDE]]       every gate above (about 10 minutes with CRUDE); --mutate=order | weight | lapse | env | cut each makes it exit 1

RUN, from solver/proof, under nice -n 10 (the tables take 10 min, 2 min and 7 min; crude351.pkl is the author's, 10.19):
  python3 route3_lemmaz_rev.py --rebuild 99 2910 crude351.pkl t99.pkl --crude53 ; ... --rebuild 21 6000 ... t21.pkl --crude53 ; ... --rebuild 41 6000 ... t41.pkl --crude53
  python3 route3_lemmaz_rev.py --all t99.pkl t21.pkl t41.pkl [exf99_2910.pkl exf21_6000.pkl [crude351.pkl]]

This script needs no 80-bit np.longdouble (arb and float64 only), so it also runs on ARM Macs.
"""
import math
import pickle
import sys
import time

from flint import arb, arb_poly, ctx

MUT = ""
PREC = 300


def setprec(p=PREC):
    ctx.prec = p


def omega():
    return 2 * arb.pi() / arb("1.64389375")


# ----------------------------------------------------------------------------------------------------------------- model
def amod(nu, l, w):
    """|a^nu_l| (10.14), the modulus of the multiplier of T^nu"""
    w2 = (nu * w / 2) ** 2
    return (((l + arb(1) / 2) ** 2 + w2) * ((l + 1) ** 2 + w2)).sqrt() / (l + 1)


def cmod(nu, j, w):
    return (((2 * j + 2) ** 2) + (nu * w) ** 2).sqrt() / (4 * (j + 1))


def tvec(N, w):
    t = [arb(1)]
    for l in range(N - 1):
        t.append(t[-1] * amod(1, l, w))
    return t


def tup(v):
    m, e = v.mid().man_exp()
    r, re = v.rad().man_exp()
    return (int(m), int(e), int(r), int(re))


def unt(t):
    m, e, r, re = t
    return arb(m) * arb(2) ** e + arb(0, arb(r) * arb(2) ** re)


def mul(a, b, n):
    """first n coefficients of a * b, as an arb_poly"""
    return (a * b).truncate(n)


def coeffs(p, n):
    c = p.coeffs()
    return c[:n] + [arb(0)] * (n - len(c))


# ----------------------------------------------------------------------------------------------------------------- series: inverse and exp (Newton)
def inv_series(f, n):
    """1 / f mod z^n, f[0] != 0"""
    g = arb_poly([1 / f.coeffs()[0]])
    m = 1
    while m < n:
        m = min(2 * m, n)
        g = (g * (2 - mul(f, g, m))).truncate(m)
    return g


def log_series(f, n):
    """log f mod z^n for f[0] = 1"""
    return mul(f.derivative(), inv_series(f, n), n - 1).integral().truncate(n)


def exp_series(h, n):
    """exp h mod z^n for h[0] = 0"""
    g = arb_poly([1])
    m = 1
    while m < n:
        m = min(2 * m, n)
        g = mul(g, 1 + h.truncate(m) - log_series(g, m), m)
    return g


# ----------------------------------------------------------------------------------------------------------------- the majorant (10.10.1, 10.15.1)
class Maj:
    """X_nu(l) for odd nu, l < N; lapses e^(k), g^(k) (even k); S-hat_m.  Coefficient lists are arb_poly truncated to N terms."""

    def __init__(self, L0, N=None):
        self.w = omega()
        self.L0 = L0
        self.N = L0 + 3 if N is None else N
        self.t = tvec(self.N, self.w)
        self.X = {1: arb_poly(self.t[:self.N])}
        self.Sh, self.e, self.g = {}, {}, {}
        self.shat(1)
        self.lapse(2)

    def shat(self, m):
        """S-hat_m(l) = |2l + 1 + i m w| X_m(l) + sum_k (g^(k) * S-hat_{m-k})(l)"""
        N, w = self.N, self.w
        xc = coeffs(self.X[m], N)
        acc = arb_poly([(((2 * l + 1) ** 2 + (m * w) ** 2)).sqrt() * xc[l] for l in range(N)])
        for k in range(2, m, 2):
            acc = acc + mul(self.g[k], self.Sh[m - k], N)
        self.Sh[m] = acc.truncate(N)

    def lapse(self, k):
        """e^(k)_i = (1/4) sum_{k1 odd} (X_k1 * X_{k-k1})_{i-1};  g^(k)_i = (e_i + sum_{k1 even, 2 <= k1 <= k-2} (g^(k1) * e^(k-k1))_i) / (2 i)"""
        N = self.N
        acc = arb_poly([0])
        for k1 in range(1, k, 2):
            acc = acc + mul(self.X[k1], self.X[k - k1], N)
        c = coeffs(acc, N)
        e = [arb(0)] + [c[i - 1] / 4 for i in range(1, N)]
        self.e[k] = arb_poly(e)
        nest = arb_poly([0])
        for k1 in range(2, k - 1, 2):
            nest = nest + mul(self.g[k1], self.e[k - k1], N)
        nc = coeffs(nest, N)
        self.g[k] = arb_poly([arb(0)] + [(e[i] + nc[i]) / (2 * i) for i in range(1, N)])

    def beta(self, nu, L):
        """beta_nu(j), j < L: |c_j| sum_k (g^(k) * S-hat_{nu-k})_j + sum_k (g^(k) * X_{nu-k})_{j+1}"""
        p1, p2 = arb_poly([0]), arb_poly([0])
        for k in range(2, nu, 2):
            p1 = p1 + self.g[k] * self.Sh[nu - k]
            p2 = p2 + self.g[k] * self.X[nu - k]
        c1, c2 = coeffs(p1, L + 2), coeffs(p2, L + 2)
        return [cmod(nu, j, self.w) * c1[j] + c2[j + 1] for j in range(L)]

    def put(self, nu, xs):
        self.X[nu] = arb_poly(xs)
        self.shat(nu)
        self.lapse(nu + 1)

    def order(self, nu, Y):
        """the backward step from the level X(l) = Y t_l (l >= L0)"""
        L0, N, w = self.L0, self.N, self.w
        be = self.beta(nu, L0)
        xs = [arb(0)] * N
        for l in range(L0, N):
            xs[l] = Y * self.t[l]
        for l in range(L0 - 1, -1, -1):
            xs[l] = (xs[l + 1] + be[l]) / amod(nu, l, w)
        self.put(nu, xs)
        return xs


def load_crude(path):
    d = pickle.load(open(path, "rb"))
    return {nu: {"j0": v["j0"], "Q": unt(v["Q"]), "C2": unt(v["C2"]), "Xl": [unt(x) for x in v["Xl"]]} for nu, v in d.items()}


def xbd(Cd, nu, l):
    P = Cd[nu]
    return P["Xl"][l] if l < P["j0"] else P["Q"] + P["C2"] / (l - 1)


def rebuild(N0, Lmax, crude_path, out, crude_prec=200):
    """crude_prec: the precision at which Crude's pickled levels are read.  The author's exact_fast reads them at the default 53 bits (before FM sets 200), which
    widens each level by 1e-16 relative, upward: sound, and the reason `--cmp_table` needs `--crude53` to agree to 1e-30."""
    t0 = time.time()
    setprec(crude_prec)
    Cd = load_crude(crude_path)
    setprec(200)                         # the same working precision as the table it is compared with
    M = Maj(Lmax)
    tab = {}
    for nu in range(3, N0 + 1, 2):
        xs = M.order(nu, xbd(Cd, nu, Lmax).upper())
        tab[nu] = [tup(v) for v in xs]
        if nu % 20 == 1 or nu == N0:
            print(f"[{time.time() - t0:.0f} s] nu = {nu}, X(0) = {xs[0].upper().str(8, radius=False)}", flush=True)
    pickle.dump({"N0": N0, "Lmax": Lmax, "X": tab, "prec": 200}, open(out, "wb"))
    return True


def load_table(path, N0=None):
    d = pickle.load(open(path, "rb"))
    return {r: [unt(t) for t in v] for r, v in d["X"].items() if N0 is None or r <= N0}, d["Lmax"]


def cmp_table(pa, pb, N0=None, tol=1e-30):
    A, La = load_table(pa, N0)
    B, Lb = load_table(pb, N0)
    worst, where = 0.0, None
    for r in A:
        n = min(len(A[r]), len(B[r]))
        for l in range(n):
            a, b = A[r][l], B[r][l]
            d = abs(float(((a - b) / b).mid())) if b != 0 else 0.0
            if d > worst:
                worst, where = d, (r, l)
    print(f"cmp_table: orders {len(A)}, worst relative difference {worst:.3e} at (r, l) = {where}; gate {tol:g}")
    return worst <= tol



# ----------------------------------------------------------------------------------------------------------------- the aggregated bound of 10.16.1 (unit world), by series
class Par:
    """the template of 10.19: mu = 9/10, q = 35/1000, rho = 13/10, u-tilde = 1.02, N0 = 99; C = X_N0(0) q^(-N0/2), eps = rho q^(-1/2), kappa0 = mu w^2 / 4"""

    def __init__(self, tab, N0=99, mu="9/10", q="35/1000", rho="13/10", ut="1.02"):
        self.w = omega()
        self.N0 = N0
        f = lambda s: arb(s.split("/")[0]) / arb(s.split("/")[1]) if "/" in s else arb(s)
        self.mu, self.q, self.rho, self.ut = f(mu), f(q), f(rho), f(ut)
        self.k0 = self.mu * self.w * self.w / 4
        self.D0 = (1 - self.mu) * self.w * self.w / 4
        self.C = tab[N0][0].upper() * self.q.sqrt() ** (-N0)
        self.eps = self.rho / self.q.sqrt()
        self.W = arb(N0) / 2                       # N0^2 / (2 N0) = 49.5; the exact sum is 49.003 (--weights)
        nl = len(next(iter(tab.values())))
        tab = dict(tab)
        tab[1] = tvec(nl, self.w)                    # order 1 is x_1 = d_0 T^1: X_1(l) = t_l, not stored in the table
        self.rs = sorted(r for r in tab if r <= N0 and r % 2 == 1)
        self.tab = {r: [arb(x.mid()) for x in v] for r, v in tab.items()}      # midpoints: these are values, not enclosures (the table's own radii, 1e-59, would swamp the n >= 3 parts)

    def Sw(self, nu):
        """the one-tail sum over the exact order s: 4/(rho^2 - 1) + nu^3 rho^(-nu//2) / (2 (N0 + 2)^2)  (10.16.1 item 3 with the shape of 10.19)"""
        return 4 / (self.rho ** 2 - 1) + arb(nu) ** 3 * self.rho ** (-(nu // 2)) / (2 * (self.N0 + 2) ** 2)

    def u(self, L):
        out = [self.ut]
        for l in range(L):
            out.append(out[-1] * self.k0 / (l + 1))
        return out

    def sources(self, n):
        """H_ex(l) = sum_r eps^r X_r(l),  Sb_ex(l) = sum_r |2l + 1 + i r w| eps^r X_r(l), l < n"""
        w, eps = self.w, self.eps
        H = [sum((self.tab[r][l] * eps ** r for r in self.rs), arb(0)) for l in range(n)]
        S = [sum(((((2 * l + 1) ** 2 + (r * w) ** 2)).sqrt() * self.tab[r][l] * eps ** r for r in self.rs), arb(0)) for l in range(n)]
        return H, S


def plist(c, n):
    return arb_poly(c[:n])


def agg_series(P, nu, n, H0, S0, H1, S1, dual=True):
    """beta_j, j < n - 1, of the aggregated recursion (lz_eval of 10.16.1 step 2) by series identities.  Inputs are the value series (H0, S0) and, if dual, the first
    order parts (H1, S1) of a formal tail amplitude: H = H0 + e H1, S-hat source = S0 + e S1.  Returns (beta0, beta1, P1_1, P2_1) as coefficient lists.
        E = z H^2 / 4,  F = 1 + G = exp(sum_i E_i z^i / (2 i)),  Sa = Sb / (2 - F),  P1 = G Sa,  P2 = G H,  beta_j = c_j P1_j + P2_{j+1}"""
    w = P.w
    one = arb_poly([1])

    def lap(E):
        c = coeffs(E, n)
        return arb_poly([arb(0)] + [c[i] / (1 if MUT == "lapse" else 2 * i) for i in range(1, n)])

    H0p, S0p = plist(H0, n), plist(S0, n)
    E0 = arb_poly([0, 1]) * mul(H0p, H0p, n) * (arb(1) / 4)
    E0 = E0.truncate(n)
    F0 = exp_series(lap(E0), n)
    G0 = F0 - one
    Inv0 = inv_series(2 - F0, n)
    Sa0 = mul(S0p, Inv0, n)
    P10 = mul(G0, Sa0, n)
    P20 = mul(G0, H0p, n)
    cc = [(2 * j + 2 + nu * w) / (4 * (j + 1)) for j in range(n)]
    c10, c20 = coeffs(P10, n), coeffs(P20, n)
    b0 = [cc[j] * c10[j] + c20[j + 1] for j in range(n - 1)]
    if not dual:
        return b0
    H1p, S1p = plist(H1, n), plist(S1, n)
    E1 = (arb_poly([0, 1]) * mul(H0p, H1p, n) * (arb(1) / 2)).truncate(n)
    F1 = mul(F0, lap(E1), n)
    Inv1 = mul(mul(Inv0, Inv0, n), F1, n)
    Sa1 = mul(S1p, Inv0, n) + mul(S0p, Inv1, n)
    P11 = mul(F1, Sa0, n) + mul(G0, Sa1, n)
    P21 = mul(F1, H0p, n) + mul(G0, H1p, n)
    c11, c21 = coeffs(P11, n), coeffs(P21, n)
    b1 = [cc[j] * c11[j] + c21[j + 1] for j in range(n - 1)]
    return b0, b1, c11, c21


def beta_loop(P, nu, n, H, S):
    """the same beta_j by the plain loops (G_i = (E_i + sum G_a E_{i-a}) / (2 i), Sa_l = Sb_l + sum G_i Sa_{l-i}), for the cross-check at small n"""
    w = P.w
    E = [arb(0)] + [sum((H[a] * H[i - 1 - a] for a in range(i)), arb(0)) / 4 for i in range(1, n)]
    G = [arb(0)] * n
    for i in range(1, n):
        G[i] = (E[i] + sum((G[a] * E[i - a] for a in range(1, i)), arb(0))) / (2 * i)
    Sa = []
    for l in range(n):
        Sa.append(S[l] + sum((G[i] * Sa[l - i] for i in range(1, l + 1)), arb(0)))
    out = []
    for j in range(n - 1):
        c = (2 * j + 2 + nu * w) / (4 * (j + 1))
        out.append(c * sum((G[i] * Sa[j - i] for i in range(1, j + 1)), arb(0)) + sum((G[i] * H[j + 1 - i] for i in range(1, j + 2)), arb(0)))
    return out


def relerr(a, b):
    return max([abs(float(((x.mid() - y.mid()) / y.mid()).mid())) for x, y in zip(a, b) if y != 0] + [0.0])


def check_series(tab, n=60):
    """series identities against the loops, nu = 553, n terms, with a tail of the template shape in both slots"""
    setprec(300)
    P = Par(tab)
    nu = 553
    Hx, Sx = P.sources(n + 2)
    u = P.u(n + 2)
    tau = [u[l] * arb(nu) ** (2 * l) for l in range(n + 2)]
    lam = P.C * P.W
    H = [Hx[l] + lam * tau[l] for l in range(n + 2)]
    S = [Sx[l] + lam * tau[l] * (2 * l + 1 + nu * P.w) for l in range(n + 2)]
    a = agg_series(P, nu, n + 2, H, S, None, None, dual=False)
    b = beta_loop(P, nu, n + 2, H, S)
    e = relerr(a[:n], b[:n])
    ov = all(x.overlaps(y) for x, y in zip(a[:n], b[:n]))
    print(f"check_series: series (exp/inverse by Newton) against the loops, nu = {nu}, j < {n}: worst relative difference of the midpoints {e:.2e} (gate 1e-12), "
          f"every pair of balls overlaps: {ov}")
    return e < 1e-12 and ov


def Dprime(P, nu, l, u):
    """D'_l = u_l [(1 - mu) w^2 / 4 + (l + 1/2)^2 / nu^2] / (l + 1)  (10.19)"""
    return u[l] * (P.D0 + (arb(l) + arb(1) / 2) ** 2 / (arb(nu) * nu)) / (l + 1)


def full_direct(P, nu, L):
    """B0/D', B1/D', B2old/D' for every l < L from the whole aggregated recursion (no kernels): tail tau_l = u_l nu^(2l) in the direct slot and tau_l (2l + 1 + nu w) in S-hat's"""
    n = L + 2
    Hx, Sx = P.sources(n)
    u = P.u(n)
    nuA = arb(nu)
    tau = [u[l] * nuA ** (2 * l) for l in range(n)]
    tauS = [tau[l] * (2 * l + 1 + nuA * P.w) for l in range(n)]
    lam = P.C * P.W
    b0, b1, _, _ = agg_series(P, nu, n, Hx, Sx, tau, tauS)
    full = agg_series(P, nu, n, [Hx[l] + lam * tau[l] for l in range(n)], [Sx[l] + lam * tauS[l] for l in range(n)], None, None, dual=False)
    wnu = (arb(P.N0) / nu) ** 2
    Sw = P.Sw(nu)
    out = []
    for l in range(L):
        den = nuA ** (2 * l + 2)
        Dp = Dprime(P, nu, l, u)
        r = full[l] - b0[l] - lam * b1[l]
        out.append((b0[l] * P.rho ** (-nu) / (P.C * wnu * den) / Dp, Sw * b1[l] / den / Dp, r / (P.C * wnu * den) / Dp))
    return out


def kernels(P, nu, J):
    """the unit-tail kernels at index 0 (10.20.1 item 3): kSL_j, kH_j (a tail in the direct slot H, through the lapse or directly) and R_j (a tail in S-hat's slot), j < J;
    exact table indices < J + 3 only"""
    n = J + 3
    Hx, Sx = P.sources(n)
    z = [arb(0)] * n
    one = [arb(1)] + [arb(0)] * (n - 1)
    _, _, kSL, kHp = agg_series(P, nu, n, Hx, Sx, one, z)
    _, _, Rr, _ = agg_series(P, nu, n, Hx, Sx, z, one)
    return [kSL[j] for j in range(J)], [kHp[j + 1] for j in range(J)], [Rr[j] for j in range(J)]


def refined_B1(P, nu, l, ker, J):
    """B1/D' at (nu, l) from the kernels: S_w (l + 1) / (nu^2 Delta_l) sum_{j'} (l)_{j'} (kappa0 nu^2)^-j' B_{j'}, B_{j'} = c(l') (kSL + s(l') R) + kH, l' = l - j'"""
    kSL, kH, Rr = ker
    nuA, w = arb(nu), P.w
    tot, ff = arb(0), arb(1)
    for jp in range(min(l, J - 1) + 1):
        lp = l - jp
        cb = (2 * lp + 2 + nuA * w) / (4 * (lp + 1))
        sb = 2 * lp + 1 + nuA * w
        tot += ff * (cb * (kSL[jp] + sb * Rr[jp]) + kH[jp])
        ff = ff * (l - jp) / (P.k0 * nuA * nuA)
    Dl = P.D0 + (arb(l) + arb(1) / 2) ** 2 / (nuA * nuA)
    return P.Sw(nu) * (l + 1) / (nuA * nuA * Dl) * tot


def unit_two(P, nu, J, nmax=6):
    """the unit-world kernels of the n-tail parts, j < J: every tail a unit tail at index 0 (amplitude lam~ = C W u~, S-hat's slot nu w + 1), beta(theta lam~) at theta = 0..nmax
    and the n-th coefficients by exact Vandermonde solve (arb at 700 bits); returns [r_n(j) lam~^n] for n = 0..nmax"""
    old = ctx.prec
    setprec(max(700, 300 + 130 * nmax))
    n = J + 3
    Hx, Sx = P.sources(n)
    lam = P.C * P.W * P.ut
    vals = []
    for th in range(nmax + 1):
        H = [Hx[0] + th * lam] + Hx[1:]
        S = [Sx[0] + th * lam * (1 + arb(nu) * P.w)] + Sx[1:]
        vals.append(agg_series(P, nu, n, H, S, None, None, dual=False))
    from flint import arb_mat
    V = arb_mat([[arb(th) ** k for k in range(nmax + 1)] for th in range(nmax + 1)])
    Vi = V.inv()
    out = []
    for k in range(nmax + 1):
        out.append([sum((Vi[k, th] * vals[th][j] for th in range(nmax + 1)), arb(0)) for j in range(J)])
    setprec(old)
    return out


def B2_from_unit(P, nu, l, parts, J, weighted):
    """B2/D' (10.19.1, weights W^n) or B2'/D' (10.20 item 5, the n-th term times 4 n^3 w_nu / W) at (nu, l): sum_j K_{l-j} r(j), K_m = (kappa0 e^g nu^2)^m / m!, g = 2/(nu w + 1)"""
    nuA = arb(nu)
    g = 2 / (nuA * P.w + 1)
    kk = P.k0 * g.exp() * nuA * nuA
    lamt = P.C * P.W * P.ut
    rj = [sum(((n ** 3 if weighted else 1) * parts[n][j] for n in range(2, len(parts))), arb(0)) for j in range(J)]
    tot = arb(0)
    for j in range(min(l, J - 1) + 1):
        m = l - j
        tot += kk ** m / arb(math.factorial(m)) * rj[j] if m < 2000 else (m * kk.log() - arb(m + 1).lgamma() + rj[j].log()).exp()
    u = P.u(l + 1)
    Dp = Dprime(P, nu, l, u)
    if weighted:
        return 4 * tot / (P.W * P.C * nuA ** (2 * l + 2) * Dp)
    wnu = (arb(P.N0) / nu) ** 2
    return tot / (P.C * wnu * nuA ** (2 * l + 2) * Dp)


# values of notes/P6_route3.md 10.20.2 (read from the note, not computed here): (N0, nu, l) -> (direct B1/D', refined B1/D')
REF = {(99, 1501, 2714): (0.19986, 0.2771268811), (99, 1501, 2715): (0.19986, 0.277105374), (99, 1501, 2716): (0.19986, 0.2770838833),
       (21, 3001, 5429): (0.098987, 0.13710), (21, 3001, 5430): (0.098987, 0.13710), (21, 3001, 5431): (0.098987, 0.13710)}
B2P_BOUND = 3.866e-24                                     # the note's bound on B2'/D' at nu = 1437 (10.20.2); every value of mine must lie below it
B2OLD_REF = {(99, 553, 1000): 7.7e-23, (99, 1437, 2600): 5.0e-22}   # 10.20's B2/D' of 10.19 on the diagonal, and the direct table row of 10.19.1


def lemma(tabpath, nus, N0=99, J=48, full_max=6000):
    ok = True
    setprec(300)
    tab, Lmax = load_table(tabpath)
    P = Par(tab, N0=N0)
    print(f"table {tabpath}: orders <= {max(tab)}, l <= {Lmax}; N0 = {N0}, C = {float(P.C.mid()):.6e}, W = 49.5 (exact sum {49.003367}), eps = {float(P.eps.mid()):.5f}")
    print("| nu | l | B1/D' direct (whole recursion) | B1/D' kernels (refined) | ratio | B2old/D' direct | B2old/D' unit | B2'/D' unit weighted | B0/D' |")
    print("|---|---|---|---|---|---|---|---|---|")
    for nu in nus:
        L0 = int(math.ceil(1.81 * nu))
        ker = kernels(P, nu, J)
        parts = unit_two(P, nu, J)
        ls = sorted({0, 10, L0 // 4, L0 // 2, int(1.17 * nu), L0 - 3, L0 - 2, L0 - 1})
        direct = None
        if L0 + 2 <= Lmax:
            setprec(300)
            direct = full_direct(P, nu, L0)
        for l in ls:
            r1 = refined_B1(P, nu, l, ker, J)
            b2o = B2_from_unit(P, nu, l, parts, J, False)
            b2w = B2_from_unit(P, nu, l, parts, J, True)
            d = direct[l] if direct else None
            ratio = float((r1 / d[1]).mid()) if d else float("nan")
            if d:
                ok &= bool(r1.upper() >= d[1].lower()) and ratio < 3.0
            key = (N0, nu, l)
            if key in REF and d:
                rd, rr = REF[key]
                g = abs(float(d[1].mid()) / rd - 1) < 1e-4 and abs(float(r1.mid()) / rr - 1) < 1e-4 + 1e-6
                ok &= g
                print(f"  reference {key}: direct {rd}, refined {rr} (note 10.20.2): {'agree' if g else 'DISAGREE'}")
            if key in B2OLD_REF:
                g = abs(float(b2o.mid()) / B2OLD_REF[key] - 1) < 0.02
                ok &= g
                print(f"  reference {key}: B2/D' {B2OLD_REF[key]:.2e} (note): mine {float(b2o.mid()):.3e}: {'agree' if g else 'DISAGREE'}")
            if N0 == 99 and l >= L0 - 3:
                g = float(b2w.upper().mid()) < B2P_BOUND and float(b2w.mid()) > B2P_BOUND / 6
                ok &= g
                print(f"  B2'/D' at ({nu}, {l}) = {float(b2w.mid()):.3e} against the note's bound {B2P_BOUND:.3e}: {'below, ratio ' + format(B2P_BOUND / float(b2w.mid()), '.2f') if g else 'OUT OF RANGE'}")
            print(f"| {nu} | {l} | {float(d[1].mid()) if d else float('nan'):.6g} | {float(r1.mid()):.6g} | {ratio:.4f} | "
                  f"{float(d[2].mid()) if d else float('nan'):.3g} | {float(b2o.mid()):.3g} | {float(b2w.mid()):.3g} | {float(d[0].mid()) if d else float('nan'):.3g} |", flush=True)
    return ok


# ----------------------------------------------------------------------------------------------------------------- the order-resolved template run (item 5, directly)
def template(P, m, N, scale=1, mutw=False):
    """T_m(l) = C q^(m/2) w_m u~ (kappa0 m^2)^l / l!   (the pure exponential template of 10.19), l < N"""
    wm = (arb(P.N0) / m) ** 2
    if MUT == "weight" and mutw and m == P.N0 + 4:
        wm = wm * arb("1.01")                  # one weight 1% off, in the class runs only
    out = [P.C * P.q.sqrt() ** m * wm * P.ut * scale]
    for l in range(N - 1):
        out.append(out[-1] * P.k0 * m * m / (l + 1))
    return out


def cut_template(P, m, N, theta, Cd, t):
    """the template with the cut of 10.19: T_m(l) for l < L0(m) = ceil(1.81 m), U_m t_l beyond; U_m = sup_{l >= L0(m)} of Crude's pointwise bound (m <= 351) or Lemma U (10.18),
    x_h 4.2^m / m^2 with x_h = 0.27018"""
    base = template(P, m, N, theta)
    L0m = math.ceil(arb("1.81") * m).unique_fmpz() if False else int(math.ceil(1.81 * m))
    if m <= 351:
        c = Cd[m]
        U = c["Q"] + c["C2"] / (max(L0m, c["j0"]) - 1)
        for l in range(L0m, c["j0"]):
            U = max(U, c["Xl"][l])
        U = U.upper()
    else:
        U = arb("0.27018") * arb("4.2") ** m / (m * m)
    return [base[l] if l < L0m else theta * U * t[l] for l in range(N)]


def direct_beta(P, tab, nu, L, tails, thetas, mutw=False, Cd=None):
    """beta_nu(l), l < L, of the order-resolved majorant recursion (10.10.1, 10.15.1; class Maj) with the exact table for the orders <= N0 and, for each odd m in 101..nu-2, the
    template theta_m T_m (theta_m = thetas[m] if m in tails else 0).  Everything at the current precision."""
    M = Maj(L)
    N = M.N
    for r in range(3, nu - 1, 2):
        if r <= P.N0:
            xs = [arb(x.mid()) for x in tab[r][:N]]
        elif r in tails:
            xs = template(P, r, N, thetas[r], mutw) if Cd is None else cut_template(P, r, N, thetas[r], Cd, M.t)
        else:
            xs = [arb(0)] * N
        M.put(r, xs)
    return M.beta(nu, L)


def vander_solve(vals, pts, deg):
    from flint import arb_mat
    V = arb_mat([[arb(p) ** k for k in range(deg + 1)] for p in pts])
    Vi = V.inv()
    return [[sum((Vi[k, i] * vals[i][j] for i in range(len(pts))), arb(0)) for j in range(len(vals[0]))] for k in range(deg + 1)]


def direct(tabpath, nu, L, split=None, nmax=None, N0=99):
    """the n-tail parts of the true beta_nu(l): all tail orders at once (theta-polynomial, degree nmax = floor(nu / 101)), and by the two classes A = {101..split}, B = {the rest}
    (bivariate grid): c_20 + c_11 + c_02 must equal the n = 2 part of the all-at-once run.  Then n = 1, 2, 3 against the bounds B1, B2'/n-th term."""
    ok = True
    t0 = time.time()
    m0 = N0 + 2
    split = m0 + 50 if split is None else split
    nmax = nu // m0 if nmax is None else nmax
    setprec(700 + 350 * max(0, nmax - 3))          # the n-tail part is ~1e-27 n below the no-tail part: 700 bits resolve n <= 3
    tab, Lmax = load_table(tabpath)
    P = Par(tab, N0=N0)
    allm = [m for m in range(m0, nu - 1, 2)]
    tails = list(allm)
    if MUT == "order":
        tails = [m for m in allm if m != m0]               # a tail order left out (of the all-at-once run only)
    A = {m for m in allm if m <= split}
    B = {m for m in allm if m > split}
    one = {m: arb(1) for m in allm}
    pts = list(range(nmax + 1))
    vals = [direct_beta(P, tab, nu, L, set(allm), {m: arb(th) for m in allm}) for th in pts] if MUT != "order" else \
           [direct_beta(P, tab, nu, L, set(tails), {m: arb(th) for m in tails}) for th in pts]
    print(f"[{time.time() - t0:.0f} s] all-at-once runs done ({len(pts)} of them)", flush=True)
    co = vander_solve(vals, pts, nmax)                                   # co[n][l] = n-tail part of beta_nu(l)
    # classes: bivariate polynomial in (theta_A, theta_B) of total degree <= nmax; the grid theta in 0..nmax
    grid = {}
    for a in pts:
        for b in pts:
            if a + b > nmax:
                continue
            ta = {m: arb(a) for m in A}
            ta.update({m: arb(b) for m in B})
            grid[(a, b)] = direct_beta(P, tab, nu, L, A | B, ta, True)
    print(f"[{time.time() - t0:.0f} s] class runs done ({len(grid)} of them)", flush=True)
    # solve for c_ab on the triangle a + b <= nmax (square Vandermonde in the monomials theta_A^a theta_B^b)
    from flint import arb_mat
    keys = sorted(grid)
    mon = [(a, b) for a in range(nmax + 1) for b in range(nmax + 1 - a)]
    V = arb_mat([[arb(ka) ** a * arb(kb) ** b for (a, b) in mon] for (ka, kb) in keys])
    Vi = V.inv()
    cab = {mon[k]: [sum((Vi[k, i] * grid[keys[i]][j] for i in range(len(keys))), arb(0)) for j in range(L)] for k in range(len(mon))}
    worst = 0.0
    for l in range(L):
        s2 = sum((cab[(a, b)][l] for (a, b) in mon if a + b == 2), arb(0))
        d = abs(float(((s2 - co[2][l]) / co[2][l]).mid())) if co[2][l] != 0 else 0.0
        worst = max(worst, d)
    print(f"  composition classes: c20 + c11 + c02 against the n = 2 part of the all-at-once run, worst relative difference {worst:.2e} (gate 1e-30)")
    ok &= worst < 1e-30
    ok &= compositions_l0(P, tab, nu, co)
    # bounds
    J = min(L, 48)
    parts = unit_two(P, nu, J, nmax=max(6, nmax))
    wnu = (arb(P.N0) / nu) ** 2
    u = P.u(L + 1)
    print("| nu | l | n | direct (normalised) | old bound W^n | weighted bound 4 n^3 w_nu/W | direct/weighted |")
    print("|---|---|---|---|---|---|---|")
    for n in range(1, nmax + 1):
        for l in sorted({0, 5, L // 3, L // 2, L - 2, L - 1}):
            if l >= L or n > 2 * l + 3:                   # beta_l is a polynomial of degree 2 l + 3 in the tail amplitude (F5): the n-tail part is zero above it
                continue
            nuA = arb(nu)
            Dp = Dprime(P, nu, l, u)
            dn = co[n][l] / (P.C * P.q.sqrt() ** nu * wnu * nuA ** (2 * l + 2) * Dp)
            if n == 1:
                ker = kernels(P, nu, J)
                old = refined_B1(P, nu, l, ker, J) / P.Sw(nu) * (P.Sw(nu))          # B1 bound, with S_w
                wt_ = old
            else:
                only = [parts[k] if k == n else [arb(0)] * J for k in range(len(parts))]
                old = B2_from_unit(P, nu, l, only, J, False) if n >= 2 else None
                wt_ = B2_from_unit(P, nu, l, only, J, True)
            r = float((dn / wt_).mid()) if wt_ != 0 else float("nan")
            good = bool(dn.upper() <= wt_.lower()) if n >= 2 else bool(dn.upper() <= wt_.lower())
            ok &= good
            print(f"| {nu} | {l} | {n} | {float(dn.mid()):.4g} | {float(old.mid()):.4g} | {float(wt_.mid()):.4g} | {r:.4g}{'' if good else ' FAILS'} |")
    return ok


# ----------------------------------------------------------------------------------------------------------------- items 1, 2: the envelope, rebuilt from the lemmas
class Env:
    """u_i <= uh t_i (i + 1) for i >= N (t_i = |T^1_i|).  Convolution lemma (m >= I0 = 2 N + 1):
        (f g)_m <= t_m (m + 1) [gh Lam(f) + fh Lam(g) + fh gh kC],  Lam(f) = sum_{a < N} f_a zeta_a,  zeta_a = (I0 - a + 1/2)^-a,
        kC = t_N (I0 - 2 N + 1) (I0 + 2)^2 (I0 - N + 1/2)^-N / (4 (I0 + 1)).
    Proof: a < N, g in the envelope: t_{m-a} (m - a + 1) <= t_m (m + 1) (m - a + 1/2)^-a <= t_m (m + 1) zeta_a, since t_m >= t_{m-a} prod_{j = m-a}^{m-1} (j + 1/2) (r_j >= j + 1/2) and m >= I0;
    symmetric for m - a < N; N <= a <= m - N: both in the envelope, t_a t_{m-a} <= t_N t_{m-N} (log t convex for indices >= 1, r_j increasing), at most m - 2N + 1 terms, (a + 1)(m - a + 1) <= (m + 2)^2 / 4,
    t_{m-N} <= t_m (m - N + 1/2)^-N, and the product is decreasing in m.
    Recursion lemma: u_m = d (s_m + sum_{a >= 1} P_a u_{m-a}), s <= sh t (m+1), P in the envelope (Ph): the same split gives u_m <= t_m (m + 1) d [sh + Ph Lam(u) + uh (Lam_1(P) + Ph kC)], which is
    <= uh t_m (m + 1) when uh >= d (sh + Ph Lam(u)) / (1 - d (Lam_1(P) + Ph kC)), the denominator positive; induction on m from the table on [N, I0 + 1]."""

    def __init__(self, w, N=500, kc_scale=1):
        self.N, self.I0 = N, 2 * N + 1
        self.w = w
        self.t = None
        self.kc_scale = kc_scale

    def setup(self, n):
        self.t = tvec(n, self.w)
        N, I0 = self.N, self.I0
        self.zeta = [arb(1) if a == 0 else (arb(I0 - a) + arb(1) / 2) ** (-a) for a in range(N)]
        self.kC = self.t[N] * (I0 - 2 * N + 1) * (I0 + 2) ** 2 * (arb(I0 - N) + arb(1) / 2) ** (-N) / (4 * (I0 + 1)) * self.kc_scale

    def Lam(self, f, lo=0):
        lo = max(lo, 1) if MUT == "env" else lo            # control: the a = 0 term (f_0 against the envelope of g) left out of Lambda
        return sum((f[a] * self.zeta[a] for a in range(lo, self.N)), arb(0))

    def tabmax(self, u, hi):
        best = arb(0)
        for i in range(self.N, hi + 1):
            best = max(best, (u[i] / (self.t[i] * (i + 1))).upper())
        return best

    def conv(self, fh, f, gh, g):
        return gh * self.Lam(f) + fh * self.Lam(g) + fh * gh * self.kC

    def rec(self, d, sh, Ph, P, u):
        den = 1 - d * (self.Lam(P, 1) + Ph * self.kC)
        assert den.lower() > 0, "recursion does not close"
        self.contr = getattr(self, "contr", []) + [float((1 - den).mid())]
        return d * (sh + Ph * self.Lam(u)) / den


def series_mul(a, b, n):
    return coeffs(mul(arb_poly(a[:n]), arb_poly(b[:n]), n), n)


def kernel_sequences(P, n):
    """H, Sb, E, G, R, Sa, Eb, Gb, GbSa, kSL, kH' (= Gb H + G), bS, bH' (= G H), each as a list of n coefficients (series identities of agg_series)"""
    Hx, Sx = P.sources(n)
    H, Sb = plist(Hx, n), plist(Sx, n)
    zp = arb_poly([0, 1])
    E = (zp * mul(H, H, n) * (arb(1) / 4)).truncate(n)
    c = coeffs(E, n)
    F = exp_series(arb_poly([arb(0)] + [c[i] / (2 * i) for i in range(1, n)]), n)
    G = F - arb_poly([1])
    R = inv_series(2 - F, n)
    Sa = mul(Sb, R, n)
    Eb = (zp * H * (arb(1) / 2)).truncate(n)
    ce = coeffs(Eb, n)
    Gb = mul(F, arb_poly([arb(0)] + [ce[i] / (2 * i) for i in range(1, n)]), n)
    GbSa = mul(Gb, Sa, n)
    out = {"H": H, "Sb": Sb, "E": E, "G": G, "R": R, "Sa": Sa, "Eb": Eb, "Gb": Gb, "GbSa": GbSa, "kSL": mul(R, GbSa, n),
           "kH": mul(Gb, H, n) + G, "bS": mul(G, Sa, n), "bH": mul(G, H, n)}
    return {k: coeffs(v, n) for k, v in out.items()}


def env_test(tabpath, N0, n=None, N=500, hi=None):
    """the envelope constants from the table on [N, I0 + 1] and the lemmas, then the gate on (I0 + 1, n): actual / envelope <= 1 for every sequence"""
    ok = True
    setprec(300)
    tab, Lmax = load_table(tabpath)
    P = Par(tab, N0=N0)
    n = Lmax - 20 if n is None else n
    S = kernel_sequences(P, n)
    Z = Env(P.w, N, kc_scale=1)
    Z.setup(n + 2)
    T = Z.I0 + 1 if hi is None else hi
    h = {}
    # H and Sb are the data of the table: their constants are the table maximum over the whole range (beyond the table the envelope is Crude's level, 10.20.2); only the derived sequences
    # are extrapolated from [N, T] by the lemmas, and those are what the gate on (T, n) tests.
    h["H"] = Z.tabmax(S["H"], n - 1)
    h["Sb"] = Z.tabmax(S["Sb"], n - 1)
    h["E"] = Z.conv(h["H"], S["H"], h["H"], S["H"]) / 4
    d = 1 / arb(2 * (T + 1))
    h["G"] = Z.rec(d, h["E"], h["E"], S["E"], S["G"])
    h["R"] = Z.rec(arb(1), arb(0), h["G"], S["G"], S["R"])
    h["Sa"] = Z.conv(h["R"], S["R"], h["Sb"], S["Sb"])
    h["Eb"] = h["H"] / 2
    hs = h["Eb"] + Z.conv(h["G"], S["G"], h["Eb"], S["Eb"])
    h["Gb"] = Z.rec(d, hs, h["E"], S["E"], S["Gb"])
    h["GbSa"] = Z.conv(h["Gb"], S["Gb"], h["Sa"], S["Sa"])
    h["kSL"] = Z.conv(h["R"], S["R"], h["GbSa"], S["GbSa"])
    h["kH"] = Z.conv(h["Gb"], S["Gb"], h["H"], S["H"]) + h["G"]
    h["bS"] = Z.conv(h["G"], S["G"], h["Sa"], S["Sa"])
    h["bH"] = Z.conv(h["G"], S["G"], h["H"], S["H"])
    print(f"envelope of {tabpath} (N0 = {N0}), N = {N}, base table on [{N}, {T}], gate on ({T}, {n}); kC = {float(Z.kC.mid()):.3e}; "
          f"contractions d (Lam1 + Ph kC) of G, R, Gb: " + ", ".join(f"{c:.3g}" for c in Z.contr))
    print("| sequence | envelope constant | table max on [N, T] | worst actual / envelope beyond T | at i |")
    print("|---|---|---|---|---|")
    for k in ("H", "Sb", "E", "G", "R", "Sa", "Eb", "Gb", "GbSa", "kSL", "kH", "bS", "bH"):
        u = S[k]
        worst, at = arb(0), 0
        for i in range(T + 1, n):
            r = (u[i] / (Z.t[i] * (i + 1))).upper()
            if r > worst:
                worst, at = r, i
        rel = float((worst / h[k]).mid())
        tabm = Z.tabmax(u, T)
        good = rel <= 1.0
        ok &= good
        print(f"| {k} | {float(h[k].mid()):.4e} | {float(tabm.mid()):.4e} | {rel:.4f}{'' if good else ' FAILS'} | {at} |")
    return ok


def planted_conv(N=500, trials=1):
    """the convolution lemma against sequences that saturate the envelope: f_a = fh t_a (a + 1) for a >= N, table values below N planted (zero and random), every m in [I0, I0 + 2400]"""
    import random
    setprec(200)
    w = omega()
    Z = Env(w, N, kc_scale=1)
    nn = Z.I0 + 2400
    Z.setup(nn + 2)
    ok = True
    rng = random.Random(7)
    for kind in ("zero", "random"):
        f = [arb(0)] * nn
        g = [arb(0)] * nn
        for a in range(nn):
            if a >= N:
                f[a] = Z.t[a] * (a + 1)
                g[a] = Z.t[a] * (a + 1) * 2
            elif kind == "random":
                f[a] = arb(rng.random()) * Z.t[a] * (a + 1)
                g[a] = arb(rng.random()) * Z.t[a] * (a + 1)
        fg = series_mul(f, g, nn)
        worst = 0.0
        for m in range(Z.I0, nn):
            bd = Z.t[m] * (m + 1) * Z.conv(arb(1), f, arb(2), g)
            worst = max(worst, float((fg[m] / bd).mid()))
        print(f"planted convolution lemma ({kind} table below N): worst (f g)_m / bound = {worst:.4f} over m in [{Z.I0}, {nn})  (gate <= 1)")
        ok &= worst <= 1.0 + 1e-12
    return ok


# ----------------------------------------------------------------------------------------------------------------- Part 4: monotone in nu
def b1_bound(P, ker, nu, c=arb("1.81"), J=60):
    """the closed bound of 10.20.1 items 3, 4 on B1/D' for every odd nu' >= nu and 1.81 (nu' - 2) <= l < 1.81 nu', as a function of nu (j' <= J only; the part j' > J is geometric, see the note):
    S_w(nu) (c nu + 1) / (nu^2 Dlo) sum_j' (c / (kappa0 nu))^j' [c(l'_lo) (kSL + sbar R) + kH],  c(l'_lo) = 1/2 + nu w / (4 (c nu - 2 c - j' + 1)),  sbar = (2c + w) nu + 1"""
    nuA, w = arb(nu), P.w
    x = c / (P.k0 * nuA)
    Dlo = P.D0 + (c - (2 * c - arb(1) / 2) / nuA) ** 2
    pref = P.Sw(nu) * (c * nuA + 1) / (nuA * nuA * Dlo)
    sbar = (2 * c + w) * nuA + 1
    kSL, kH, Rr = ker
    tot = arb(0)
    for jp in range(J):
        cb = arb(1) / 2 + nuA * w / (4 * (c * nuA - 2 * c - jp + 1))
        tot += x ** jp * (cb * (kSL[jp] + (sbar * Rr[jp] if jp >= 1 else arb(0))) + kH[jp])
    return pref * tot


def monotone(tabpath, N0=99, J=60):
    """(1) the closed bound is nonincreasing over odd nu >= 1437 (grid), and bounds the refined B1/D' at every (nu, l) with 1.81 (nu - 2) <= l < 1.81 nu and l >= 2598;
    (2) at fixed l, the direct B1/D' and B2'/D' are nonincreasing in nu (the reduction of 10.19.1); (3) the join: every (nu, l) with l < ceil(1.81 nu) is either l < 2598 or nu >= 1437."""
    ok = True
    setprec(300)
    tab, Lmax = load_table(tabpath)
    P = Par(tab, N0=N0)
    ker = kernels(P, 1, J)
    parts = unit_two(P, 1437, J)
    c = arb("1.81")
    nus = list(range(1437, 4001, 2)) + [5001, 7001, 10001, 20001, 50001, 100001, 1000001]
    prev = None
    worst_over, worst_nu = arb(0), 0
    b1_at_1437 = b1_bound(P, ker, 1437, c, J)
    for nu in nus:
        b = b1_bound(P, ker, nu, c, J)
        if prev is not None and b.lower() > prev.upper():
            ok = False
            print(f"  closed bound rises at nu = {nu}: {float(b.mid())} > {float(prev.mid())}")
        prev = b
        lo = max(2598, int(math.ceil(1.81 * (nu - 2))))
        hi = int(math.ceil(1.81 * nu)) - 1
        if nu <= 4001 or nu in (5001, 10001, 100001):
            for l in sorted({lo, (lo + hi) // 2, hi - 1, hi}):
                if lo <= l <= hi:
                    r = refined_B1(P, nu, l, ker, J)
                    if r > worst_over:
                        worst_over, worst_nu = r, (nu, l)
                    if r.lower() > b1_at_1437.upper():
                        ok = False
                        print(f"  refined B1/D' {float(r.mid())} above the bound at 1437 ({float(b1_at_1437.mid())}) at (nu, l) = ({nu}, {l})")
    print(f"closed bound (j' < {J}): at 1437 {float(b1_at_1437.mid()):.5f} (author: 0.2906), nonincreasing on {len(nus)} odd nu in [1437, 10^6+1]: {ok}; "
          f"largest refined B1/D' over the sampled (nu, l): {float(worst_over.mid()):.5f} at {worst_nu}")
    # (2) fixed l
    print("fixed l: direct B1/D' (whole recursion) and B2'/D' (unit world) against nu")
    print("| l | nu | B1/D' | B2'/D' |")
    print("|---|---|---|---|")
    for l in (500, 1500, 2597):
        last1 = last2 = None
        for nu in (1303, 1437, 1501, 2001, 3001, 5001):
            if nu * 1.0 < 0:
                continue
            d = full_direct(P, nu, l + 1)[l]
            b1 = d[1]
            b2 = B2_from_unit(P, nu, l, unit_two(P, nu, J), J, True)
            good = (last1 is None or b1.upper() <= last1.lower() * (1 + arb("1e-9"))) and (last2 is None or b2.upper() <= last2.lower() * (1 + arb("1e-9")))
            last1, last2 = b1, b2
            ok &= bool(good)
            print(f"| {l} | {nu} | {float(b1.mid()):.6g} | {float(b2.mid()):.4g}{'' if good else ' RISES'} |")
    # (3) the join
    bad = [(nu, l) for nu in range(553, 20001, 2) for l in (int(math.ceil(1.81 * nu)) - 1,) if not (l < 2598 or nu >= 1437)]
    print(f"join: odd nu in [553, 20001] with the top l = ceil(1.81 nu) - 1 >= 2598 and nu < 1437: {len(bad)} (gate 0); largest nu with L0 <= 2598: "
          f"{max(nu for nu in range(553, 3000, 2) if int(math.ceil(1.81 * nu)) <= 2598)}; 1.81 * 1435 = {1.81 * 1435:.2f}, 1.81 * 1437 = {1.81 * 1437:.2f}")
    ok &= not bad
    return ok

# ----------------------------------------------------------------------------------------------------------------- everything

def run_all(t99, t21, t41, a99=None, a21=None, crude=None):
    """every gate, one exit code.  t99, t21, t41: tables made by --rebuild (N0 = 99 to l = 2910, 21 and 41 to l = 6000); a99, a21: the author's, if given, compared bit for bit"""
    ok = True
    steps = []

    def step(name, f):
        nonlocal ok
        t0 = time.time()
        print(f"\n== {name}", flush=True)
        r = bool(f())
        steps.append((name, r, time.time() - t0))
        ok &= r
    step("weights (item 5)", weights)
    step("series against loops", lambda: check_series(load_table(t99)[0]))
    if a99:
        step("table N0 = 99 against the author's", lambda: cmp_table(t99, a99))
    if a21:
        step("table N0 = 21 against the author's", lambda: cmp_table(t21, a21))
    step("B1, B2' at nu = 553, 1437, 1501 (N0 = 99)", lambda: lemma(t99, [553, 1437, 1501], 99))
    step("B1, B2' at nu = 3001 (N0 = 21, table past l = 2910)", lambda: lemma(t21, [3001], 21))
    step("direct composition run, nu = 303", lambda: direct(t99, 303, 24))
    if crude:
        step("direct run with the cut, nu = 205, l < 260", lambda: direct_cut(t99, crude, 205, 260))
        step("cut tail against the slots (10.19.1)", lambda: cut_slots(t99, crude))
        step("pairs with cut tails against the group slot, nu = 553 and 1437", lambda: cut_groups(t99, crude, 553) & cut_groups(t99, crude, 1437))
    step("envelope, N0 = 99", lambda: planted_conv() & env_test(t99, 99))
    step("envelope, N0 = 21", lambda: env_test(t21, 21))
    step("envelope, N0 = 41", lambda: env_test(t41, 41))
    step("monotone in nu", lambda: monotone(t99))
    print("\nSUMMARY")
    for n, r, dt in steps:
        print(f"  {'PASS' if r else 'FAIL'}  {n}  ({dt:.0f} s)")
    return ok


def direct_l0(tabpath, nus, L=3, N0=99):
    """the trend in nu of direct / weighted bound at l < L for n = 1, 2, 3: the order-resolved run with all tail orders, theta = 0..3 (a cubic fit; the n >= 4 parts are 1e-27 n below)"""
    ok = True
    setprec(1000)
    tab, Lmax = load_table(tabpath)
    P = Par(tab, N0=N0)
    print("| nu | n | l | direct (normalised) | weighted bound | direct / weighted |")
    print("|---|---|---|---|---|---|")
    for nu in nus:
        allm = list(range(P.N0 + 2, nu - 1, 2))
        pts = [0, 1, 2, 3]
        vals = [direct_beta(P, tab, nu, L, set(allm), {m: arb(th) for m in allm}) for th in pts]
        co = vander_solve(vals, pts, 3)
        J = min(L + 2, 48)
        parts = unit_two(P, nu, J)
        wnu = (arb(P.N0) / nu) ** 2
        u = P.u(L + 1)
        for n in (2, 3):
            only = [parts[k] if k == n else [arb(0)] * J for k in range(len(parts))]
            for l in range(L):
                Dp = Dprime(P, nu, l, u)
                dn = co[n][l] / (P.C * P.q.sqrt() ** nu * wnu * arb(nu) ** (2 * l + 2) * Dp)
                wb = B2_from_unit(P, nu, l, only, J, True)
                g = bool(dn.mid() <= wb.lower())
                ok &= g
                print(f"| {nu} | {n} | {l} | {float(dn.mid()):.4g} | {float(wb.mid()):.4g} | {float((dn / wb).mid()):.4g}{'' if g else ' FAILS'} |", flush=True)
    return ok


def compositions_l0(P, tab, nu, co):
    """at l = 0 the recursion is beta_nu(0) = G_1 H_0-type: beta_nu(0) = (1/8) sum over ordered triples (a, b, c) of odd orders, a + b + c = nu, of X_a(0) X_b(0) X_c(0).  The n-tail part
    (n of the three orders >= 101, the template T_m(0) = C q^(m/2) w_m u~, the others the exact table, X_1(0) = 1) is (1/8) C(3, n) [z^nu] A^(3-n) B^n, A, B the generating
    polynomials of the exact and the tail orders: the composition sum of item 5, written out.  Compared with the order-resolved run (co[n][0])."""
    ok = True
    A = arb_poly([arb(1) if r == 1 else (tab[r][0] if r in tab else arb(0)) for r in range(0, P.N0 + 1)])
    A = arb_poly([arb(0) if r % 2 == 0 else (arb(1) if r == 1 else arb(tab[r][0].mid())) for r in range(0, P.N0 + 1)])
    B = arb_poly([template(P, m, 1)[0] if (m % 2 == 1 and P.N0 + 2 <= m <= nu - 2) else arb(0) for m in range(0, nu + 1)])
    for n in (1, 2, 3):
        poly = arb_poly([1])
        for _ in range(3 - n):
            poly = (poly * A).truncate(nu + 1)
        for _ in range(n):
            poly = (poly * B).truncate(nu + 1)
        pred = math.comb(3, n) * poly.coeffs()[nu] / 8
        d = abs(float(((pred - co[n][0]) / co[n][0]).mid()))
        print(f"  composition sum at l = 0, n = {n}: (1/8) C(3,{n}) [z^nu] A^{3 - n} B^{n} = {float(pred.mid()):.6e}, run {float(co[n][0].mid()):.6e}, relative difference {d:.1e} (gate 1e-30)")
        ok &= d < 1e-30
    return ok


def direct_cut(tabpath, crude_path, nu, L, N0=99, lsel=None):
    """the order-resolved run with the cut (X_m = T_m below l = ceil(1.81 m), U_m t_l above) for the tail orders m >= N0 + 2: the n-tail parts of beta_nu(l), l < L, against the
    unit-world bounds B1 (refined), B2 (10.19, weights W^n) and B2' (10.20).  The aggregated bounds replace each tail by the template slot; for a cut tail U_m t_l is above the slot of
    order m (not of order nu) from about l = 2.85 m, so this is the case the multinomial identity of 10.19.1 does not cover pointwise"""
    ok = True
    t0 = time.time()
    m0 = N0 + 2
    nmax = nu // m0
    setprec(700 + 350 * max(0, nmax - 3))
    tab, Lmax = load_table(tabpath)
    P = Par(tab, N0=N0)
    Cd = load_crude(crude_path)
    allm = set(range(m0, nu - 1, 2))
    pts = list(range(nmax + 1))
    vals = []
    for th in pts:
        vals.append(direct_beta(P, tab, nu, L, allm, {m: arb(th) for m in allm}, Cd=Cd))
        print(f"[{time.time() - t0:.0f} s] theta = {th}", flush=True)
    co = vander_solve(vals, pts, nmax)
    J = 48
    parts = unit_two(P, nu, J, nmax=max(6, nmax))
    ker = kernels(P, nu, J)
    wnu = (arb(P.N0) / nu) ** 2
    u = P.u(L + 1)
    ls = sorted({0, 50, 100, L // 4, L // 3, L // 2, 2 * L // 3, L - 20, L - 1}) if lsel is None else lsel
    print("| nu | l | n | direct with cut (normalised) | B1 refined / B2 old (W^n) | weighted 4 n^3 w_nu/W | direct / old | direct / weighted |")
    print("|---|---|---|---|---|---|---|---|")
    for n in range(1, nmax + 1):
        only = [parts[k] if k == n else [arb(0)] * J for k in range(len(parts))]
        for l in ls:
            if l >= L or n > 2 * l + 3:
                continue
            Dp = Dprime(P, nu, l, u)
            dn = co[n][l] / (P.C * P.q.sqrt() ** nu * wnu * arb(nu) ** (2 * l + 2) * Dp)
            if n == 1:
                old = wt_ = refined_B1(P, nu, l, ker, J)
            else:
                old = B2_from_unit(P, nu, l, only, J, False)
                wt_ = B2_from_unit(P, nu, l, only, J, True)
            g = bool(dn.mid() <= old.lower())
            ok &= g
            print(f"| {nu} | {l} | {n} | {float(dn.mid()):.4g} | {float(old.mid()):.4g} | {float(wt_.mid()):.4g} | {float((dn / old).mid()):.3g}{'' if g else ' EXCEEDS'} | {float((dn / wt_).mid()):.3g}{'' if bool(dn.mid() <= wt_.lower()) else ' EXCEEDS'} |", flush=True)
    return ok


def cut_slots(tabpath, crude_path, nu=1437):
    """10.19.1: 'a cut tail U_m t_l is below the slot for L0(m) <= l < L0(nu)'.  The slot of order nu (the one the check (l+1)|a_l| <= kappa0 nu^2 gives) holds; the slot of order m
    (kappa0 m^2), the one the multinomial identity of two or more tails needs, does not: the first l at which U_m t_l exceeds it, per m (gate: it exists for every m listed, so this
    prints the counterexample; the nu-slot gate is that the ratio stays below 1 up to L0(nu))"""
    ok = True
    setprec(300)
    tab, _ = load_table(tabpath)
    P = Par(tab, N0=99)
    Cd = load_crude(crude_path)
    t = tvec(2700, P.w)
    print("| m | L0(m) | first l with U_m t_l > slot of order m | log10 cut/slot_m at L0(m) | at l = 366 | at 2600 | log10 cut/slot_nu at L0(m), at 2600 (nu = %d) |" % nu)
    print("|---|---|---|---|---|---|---|")
    for m in (101, 103, 151, 201, 301, 351):
        L0m = int(math.ceil(1.81 * m))
        c = Cd[m]
        U = c["Q"] + c["C2"] / (max(L0m, c["j0"]) - 1)
        for l in range(L0m, c["j0"]):
            U = max(U, c["Xl"][l])
        U = U.upper()
        amp = P.C * P.q.sqrt() ** m * (arb(99) / m) ** 2 * P.ut
        sm, sn = amp, amp
        first, rm, rn = None, {}, {}
        for l in range(0, 2601):
            if l > 0:
                sm = sm * P.k0 * m * m / l
                sn = sn * P.k0 * nu * nu / l
            if l >= L0m:
                if first is None and U * t[l] > sm:
                    first = l
                if l in (L0m, 366, 2600):
                    rm[l] = float((U * t[l] / sm).log().mid()) / math.log(10)
                    rn[l] = float((U * t[l] / sn).log().mid()) / math.log(10)
                ok &= bool(U * t[l] < sn)                       # the slot of order nu holds on the whole range
        ok &= first is not None
        print(f"| {m} | {L0m} | {first} | {rm[L0m]:.1f} | {rm.get(366, float('nan')):.1f} | {rm[2600]:.1f} | {rn[L0m]:.1f}, {rn[2600]:.1f} |")
    return ok


def cut_groups(tabpath, crude_path, nu=1437, step=20, nmaxl=None):
    """the group lemma that 10.19.1 needs and does not prove, tested for pairs: for orders m_a, m_b >= N0 + 2 with m_a + m_b <= nu - 1 (and every index sum L < L0(nu)), the convolution of the
    two tails' index profiles f_m(l) = X_m(l) / (C q^(m/2) w_m), uncut u~ (kappa0 e^g m^2)^l / l!, cut (l >= L0(m)) U_m t_l e^(g l), against the group slot u~ (kappa0 e^g nu^2)^L / L!.
    Float64 in logs (values up to e^+-10^4).  Gate: the maximum over pairs and L of log(group / slot) <= 0"""
    import numpy as np
    from math import lgamma
    setprec(300)
    tab, _ = load_table(tabpath)
    P = Par(tab, N0=99)
    Cd = load_crude(crude_path)
    L0nu = int(math.ceil(1.81 * nu))
    t = tvec(L0nu + 3, P.w)
    logt = np.array([float(x.log().mid()) for x in t])
    lk0 = float(P.k0.log().mid())
    gam = float((2 / (arb(nu) * P.w + 1)).mid())
    lut = math.log(1.02)

    def Um(m):
        L0m = int(math.ceil(1.81 * m))
        if m <= 351:
            c = Cd[m]
            U = c["Q"] + c["C2"] / (max(L0m, c["j0"]) - 1)
            for l in range(L0m, c["j0"]):
                U = max(U, c["Xl"][l])
            return float(U.upper().log().mid())
        return math.log(0.27018) + m * math.log(4.2) - 2 * math.log(m)

    def logamp(m):
        return float((P.C * P.q.sqrt() ** m * (arb(99) / m) ** 2 * P.ut).log().mid())

    L = L0nu if nmaxl is None else nmaxl
    lg = np.array([lgamma(l + 1) for l in range(L + 1)])
    ls = np.arange(L + 1)

    def prof(m):
        L0m = int(math.ceil(1.81 * m))
        f = lut + ls * (lk0 + 2 * math.log(m) + gam) - lg
        cut = Um(m) + logt[:L + 1] - logamp(m) + gam * ls
        if MUT == "cut":                                     # control: the cut tail bounded by the slot of order nu (what 10.19.1's check proves)
            cut = lut + ls * (lk0 + 2 * math.log(nu) + gam) - lg
        return np.where(ls >= L0m, cut, f)

    slot = 2 * lut + ls * (lk0 + 2 * math.log(nu) + gam) - lg           # (C W u~)^2 of the unit world: u~ per tail
    ms = [m for m in range(101, nu - 100, step) if m % 2 == 1]
    ms = sorted(set(ms + [101, 103, 105, 111, 151, 201, 301, 351, 353, 401, 501, 701, 901, 1001, 1201, 1301, 1335]))
    profs = {m: prof(m) for m in ms if m <= nu - 102}
    def lconv(fa, fb):
        out = np.empty(L + 1)
        for Lq in range(L + 1):
            x = fa[:Lq + 1] + fb[Lq::-1][:Lq + 1]
            mx = x.max()
            out[Lq] = mx + math.log(np.exp(x - mx).sum())
        return out

    worst, arg = -1e300, None
    worst1, arg1 = -1e300, None
    for i, a in enumerate(ms):
        for b in ms[i:]:
            if a + b > nu - 1 or a not in profs or b not in profs:
                continue
            g = lconv(profs[a], profs[b])
            r = g - slot
            for Lq in range(L + 1):
                if r[Lq] > worst:
                    worst, arg = r[Lq], (a, b, Lq)
                if Lq >= 1 and r[Lq] > worst1:
                    worst1, arg1 = r[Lq], (a, b, Lq)
    # triples on a coarse grid: the group slot has u~^3
    mt = [m for m in ms if m in (101, 103, 111, 151, 201, 301, 351, 353, 401, 501, 701)]
    w3, a3 = -1e300, None
    for i, a in enumerate(mt):
        for j in range(i, len(mt)):
            b = mt[j]
            if a + b > nu - 102:
                continue
            gab = lconv(profs[a], profs[b])
            for c in mt[j:]:
                if a + b + c > nu - 1 or c not in profs:
                    continue
                g = lconv(gab, profs[c])
                r = g - (slot + lut)
                k = int(np.argmax(r[1:])) + 1
                if r[k] > w3:
                    w3, a3 = r[k], (a, b, c, k)
    print(f"  triples (coarse grid, L >= 1): max ln(group / slot) = {w3:.4g} at {a3}")
    worst1 = max(worst1, w3)
    print(f"cut_groups nu = {nu}: pairs of orders >= 101 with m_a + m_b <= nu - 1 on a grid of {len(ms)} orders, every L <= {L}: max log(group / slot) = {worst:.3g} at (m_a, m_b, L) = {arg} (L = 0 is the equality), over L >= 1: {worst1:.4g} at {arg1}")
    return worst <= 1e-9

# ----------------------------------------------------------------------------------------------------------------- item 5: the composition weights
N0_ = 99
RHO_ = 1.3


def wt(m):
    """w_m = (N0/m)^2 of the template; MUT=weight changes the weight of order 103 by 1% in the polynomial route only"""
    return (N0_ / m) ** 2


def weights(Mmax=3201, nmax=6):
    """sum over ordered tuples of odd orders >= 101 with sum M of prod w, against n^3 W^(n-1) w_M (10.20.1 item 5), and rho^-s (nu/M)^2 <= 4 over every (nu, s) that occurs"""
    import numpy as np
    ok = True
    Wex = float(N0_ ** 2 * (arb.pi() ** 2 / 8 - sum(1 / arb(m) ** 2 for m in range(1, N0_ + 1, 2))))
    print(f"W = sum_(odd m >= 101) w_m = {Wex:.6f} (author's W = 49.5): {'<= 49.5' if Wex <= 49.5 else 'ABOVE 49.5'}")
    # the one-tail sum S_w(nu) >= sum_{s = 2, 4, .., nu - 101} rho^-s (nu / (nu - s))^2   (10.16.1 item 3)
    setprec(200)
    rho = arb(13) / 10
    for nu in (103, 201, 305, 553, 1437, 5001):
        ex = sum((rho ** (-s) * (arb(nu) / (nu - s)) ** 2 for s in range(2, nu - 100, 2)), arb(0))
        Sw = 4 / (rho ** 2 - 1) + arb(nu) ** 3 * rho ** (-(nu // 2)) / (2 * 101 ** 2)
        g = bool(Sw >= ex)
        ok &= g
        print(f"  S_w({nu}) = {float(Sw.mid()):.5f} >= exact sum {float(ex.mid()):.5f}: {g}")
    ok &= Wex <= 49.5
    f = np.zeros(Mmax)
    for m in range(101, Mmax, 2):
        f[m] = wt(m) * (1.01 if (MUT == "weight" and m == 103) else 1.0)
    worst = {}
    P = f.copy()
    for n in range(2, nmax + 1):
        P = np.convolve(P, f)[:Mmax]
        r = 0.0
        for M in range(101 * n, Mmax):
            if P[M] > 0:
                r = max(r, P[M] / (n ** 3 * 49.5 ** (n - 1) * wt(M)))
        worst[n] = r
        if n == 2:
            # the same sum by double loop over the compositions, for the equality gate (MUT=order leaves out the tail order 101)
            Q = np.zeros(Mmax)
            for m1 in range(101, Mmax, 2):
                if MUT == "order" and m1 == 101:
                    continue
                for m2 in range(101, Mmax - m1, 2):
                    Q[m1 + m2] += wt(m1) * wt(m2)
            eq = float(np.max(np.abs(P - Q)[:Mmax] / np.maximum(P, 1e-300)[:Mmax] * (P > 0)))
            print(f"  n = 2: convolution against the double loop over compositions, worst relative difference {eq:.2e} (gate 1e-12)")
            ok &= eq < 1e-12
    print("  worst sum / (n^3 W^(n-1) w_M), M >= 101 n (gate <= 1):  " + ", ".join(f"n={n}: {v:.4f}" for n, v in worst.items()))
    ok &= all(v <= 1 for v in worst.values())
    # how much of the bound is the n^2 of 'the largest is >= M/n': the same ratio against n W^(n-1) w_M alone
    wr = 0.0
    for nu in range(101, 6001, 2):
        for s in range(0, nu - 201):
            if (nu - s) % 2 == 0 and s % 2 == 1 or (nu - s) % 2 == 1 and s % 2 == 0:
                pass
            M = nu - s
            wr = max(wr, RHO_ ** (-s) * (nu / M) ** 2)
    print(f"  max over odd nu in [101, 6000] and every s with nu - s >= 202 of rho^-s (nu/M)^2 = {wr:.4f} (gate <= 4)")
    ok &= wr <= 4
    return ok


if __name__ == "__main__":
    argv = [a for a in sys.argv[1:] if not a.startswith("--mutate=") and a != "--crude53"]
    for a in sys.argv[1:]:
        if a.startswith("--mutate="):
            MUT = a.split("=", 1)[1]
    mode = argv[0] if argv else ""
    if mode == "--rebuild":
        ok = rebuild(int(argv[1]), int(argv[2]), argv[3], argv[4], 53 if "--crude53" in sys.argv else 200)
    elif mode == "--check_series":
        tab, _ = load_table(argv[1])
        ok = check_series(tab)
    elif mode == "--lemma":
        ok = lemma(argv[1], [int(x) for x in argv[2].split(",")], int(argv[3]) if len(argv) > 3 else 99)
    elif mode == "--direct":
        ok = direct(argv[1], int(argv[2]), int(argv[3]), N0=int(argv[4]) if len(argv) > 4 else 99)
    elif mode == "--env":
        ok = planted_conv() & env_test(argv[1], int(argv[2]))
    elif mode == "--monotone":
        ok = monotone(argv[1])
    elif mode == "--all":
        ok = run_all(*argv[1:7])
    elif mode == "--direct_l0":
        ok = direct_l0(argv[1], [int(x) for x in argv[2].split(",")], N0=int(argv[3]) if len(argv) > 3 else 99)
    elif mode == "--direct_cut":
        ok = direct_cut(argv[1], argv[2], int(argv[3]), int(argv[4]), N0=int(argv[5]) if len(argv) > 5 else 99)
    elif mode == "--cut_slots":
        ok = cut_slots(argv[1], argv[2])
    elif mode == "--cut_groups":
        ok = cut_groups(argv[1], argv[2], int(argv[3]), nmaxl=int(argv[4]) if len(argv) > 4 else None)
    elif mode == "--weights":
        ok = weights()
    elif mode == "--cmp_table":
        ok = cmp_table(argv[1], argv[2], int(argv[3]) if len(argv) > 3 else None)
    else:
        print(__doc__)
        ok = False
    print(f"exit {0 if ok else 1}")
    sys.exit(0 if ok else 1)
