#!/usr/bin/env python3
"""sigma_1 as a pairing of the order-2 lapse in the Borel plane of z = 2 xi^2 (proof/P5_scope.md section 6, #363).

The recursion of solver/inner_amp/amp_flint.py in generating functions of z = 2 xi^2, Y = sum_j d~_j z^j, s = w d_theta:

    4 (C Y)' = (2 z D + 2 + s) C^-1 (2 z D + 1 + s) Y,     C = exp(Lambda),     Lambda = (1/8) int_0^z Y^2 dz'.

At order 3 the amplitude enters only through the order-2 lapse Lambda_nu = sum_m g[nu]_m z^m in channel nu = 0, 2 (g as
in exact_sigma.py; D_entire.md 6.1). Exchanging the two sums of the exact Darboux formula writes sigma_1 as a linear
functional of g:

    sigma_1 = V+ + V- + B0 + B2,      B_nu = -(1/d0) sum_{m >= 2} g[nu]_m L_m^(mu),     (nu, mu) = (0, +1), (2, -1),
    L_m^(mu) = d0_mu sum_{n >= 0} (T^mu_n / T^+_{n+m}) ((n + a_mu) / (n + m + a) + 1).

The m = 1 terms grow like log J. The psi normalization regularizes the +1 one, V+ = (psi(a) + 1)/2, and the de-mixing
the -1 one, V- = -(1/8) (rho_0/(i w) + sum_n rho_n (R(n) + phi(n)/(i w))). In the Borel plane, with the order-1
transforms F+-(t) = 2F1(a+-, b+-; 1; t) and the lapse transform lambda_nu(tau) = sum_m g[nu]_m tau^(m-1)/(m-1)!:

    lambda_0(tau) = (1/4) int_0^1 F+(tau s) F-(tau (1 - s)) ds,     lambda_2(tau) = -(1/8) int_0^1 F+(tau s) F+(tau (1 - s)) ds,
    1/T_{i+1} = ((i+1)/i!) int_0^1 tau^i w(tau) dtau,   w(tau) = B(a, b) (1 - tau)^(a+b-1) 2F1(a, b; a+b; 1 - tau),
    L_m^(+) / d0 = (m/(m-1)!) int int_[0,1]^2 u^(a-1) (1 + u) v^(b-1) r^(m-1) (1 - u v)^-2 du dv,   r = (1-u)(1-v)/(1-uv),
    B0 = -int_0^1 kappa(r) ((r lambda_0)'(r) - lambda_0(0)) dr,   kappa(r) = int_0^(1-r) v^(b-1) (1-v)^-2 u^(a-1) (1+u) dv.

kappa(r) ~ 2/r at the vertex r = 0, where lambda_0(0) = g[0]_1 = 1/4, the exponent shift, sits: the log divergence that
the normalization removes. B0 and B2 are sums over m whose tails go like 1/m^2 with a factor m^(-2 i w): the partial
sums to m = 800 are extrapolated by an mpmath least-squares fit (QR at 30 digits, not float64) in 1/M and M^(-2 i w)/M^p;
the spread over two fit windows is printed as the extrapolation's error estimate (a spread over fit choices, not a bound).

    python3 order3_borel.py check [--mutate=NAME]    identities C1-C7 at w_inf, exit 1 if one fails (about 2 min)
    python3 order3_borel.py controls                 runs check under every mutation; each must fail (about 14 min)
    python3 order3_borel.py kernel                   lambda_nu on [0, 1] and M at wf 0.99, 1.00, 1.01 (about 2 min)
    python3 order3_borel.py compare                  P1-P3 of P5_scope.md 6.1 against the stored sigma_k (about 1 min)
    python3 order3_borel.py density                  the pairing density of B0 over r, and its quarters (about 5 min)

Mutations (each must make check fail): gen (2zD + 1 + s in place of 2zD + 2 + s in the order-3 forcing), lapse
(F-(tau s) in place of F-(tau (1 - s))), adjoint (2F1(a, b; a+b+1; 1 - tau)), beta ((1 + v) in place of (1 + u)),
bracket (the "+ 1" of L_m dropped), pfrac (1 + s in place of 1 - s in a partial fraction), vertex
(V+ = (psi(a) + psi(b))/4), drop2 (B2 left out).
Floating point (mpmath) throughout: nothing here is an enclosure.

Reference: the Euler-Maclaurin formula of em_sum, DLMF section 2.10(i), https://dlmf.nist.gov/2.10.
"""
import json
import os
import sys
import time

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
AMP = os.path.join(HERE, "..", "inner_amp")
FILE_INF = os.path.join(AMP, "scan49J1500", "sigF_w1.0000_K49_J1500_p1280.json")
FILES_NODES = {"0.99": os.path.join(AMP, "scan45J1250", "sigF_w0.9900_K45_J1250_p1280.json"),
               "1.0": FILE_INF,
               "1.01": os.path.join(AMP, "scan45J1250", "sigF_w1.0100_K45_J1250_p1280.json")}
MUTS = ("gen", "lapse", "adjoint", "beta", "bracket", "pfrac", "vertex", "drop2")
MUT = None
for _a in list(sys.argv[1:]):
    if _a.startswith("--mutate="):
        MUT = _a.split("=", 1)[1]
        sys.argv.remove(_a)
        if MUT not in MUTS:
            raise SystemExit(f"--mutate must be one of {', '.join(MUTS)}")


class P:
    """the order-1 parameters at wf: s = i w, a = (1 + s)/2, b = (2 + s)/2 (harmonic +1) and their conjugates (-1)"""

    def __init__(self, wf):
        self.wf = mp.mpf(wf)
        self.w = self.wf * 2 * mp.pi / mp.mpf("1.64389375")
        self.I = mp.mpc(0, 1)
        self.s = self.I * self.w
        self.a, self.b = (1 + self.s) / 2, (2 + self.s) / 2
        self.ac, self.bc = mp.conj(self.a), mp.conj(self.b)
        self.d0p, self.d0m = -self.I, self.I
        self.crho = mp.gamma(self.a) * mp.gamma(self.b) / (mp.gamma(self.ac) * mp.gamma(self.bc))

    def rho(self, n):
        """rho_n = T^-_n / T^+_n, analytic in n"""
        lg = mp.loggamma
        return self.crho * mp.exp(lg(n + self.ac) + lg(n + self.bc) - lg(n + self.a) - lg(n + self.b))

    def ratio(self, n, m):
        """T^+_n / T^+_{n+m}, analytic in n"""
        lg = mp.loggamma
        return mp.exp(lg(n + m + 1) - lg(n + 1) + lg(n + self.a) - lg(n + m + self.a) + lg(n + self.b) - lg(n + m + self.b))


def sequences(p, N):
    """T^+_l, T^-_l (l <= N + 1) and the order-2 lapse g[0]_m, g[2]_m (1 <= m <= N; index 0 unused)"""
    Tp, Tm = [mp.mpc(1)], [mp.mpc(1)]
    for l in range(N + 1):
        Tp.append(Tp[-1] * (l + p.a) * (l + p.b) / (l + 1))
        Tm.append(Tm[-1] * (l + p.ac) * (l + p.bc) / (l + 1))
    g0, g2 = [mp.mpc(0)], [mp.mpc(0)]
    for m in range(1, N + 1):
        c0 = mp.fsum(Tp[l] * Tm[m - 1 - l] for l in range(m))     # pairs (1, -1) and (-1, 1): d0+ d0- = 1 each
        c2 = mp.fsum(Tp[l] * Tp[m - 1 - l] for l in range(m))     # pair (1, 1): d0+ d0+ = -1
        g0.append(2 * p.d0p * p.d0m * c0 / (8 * m))
        g2.append(p.d0p * p.d0p * c2 / (8 * m))
    return Tp, Tm, g0, g2


def forcing_b(p, Tp, Tm, g0, g2, J):
    """b_j, j < J, of d~3_{j+1} = a_j d~3_j - b_j, from the order-3 forcing in generating functions:
    4 Y3' - (2zD+2+s)(2zD+1+s) Y3 = F3 = -(2zD+2+s)(Lambda Sigma1) - 4 (Lambda Y1)',  [z^j] F3 = -4 (j+1) b_j"""
    Y = {1: [p.d0p * t for t in Tp], -1: [p.d0m * t for t in Tm]}
    sm = {1: p.s, -1: -p.s}
    Sig = {mu: [(2 * j + 1 + sm[mu]) * Y[mu][j] for j in range(len(Y[mu]))] for mu in (1, -1)}
    lam = {0: g0, 2: g2}
    chan = ((0, 1), (2, -1))

    def prod(A, B, j):
        return mp.fsum(A[i] * B[j - i] for i in range(1, j + 1))   # A has no constant term

    out = []
    for j in range(J):
        p1 = mp.fsum(prod(lam[nu], Sig[mu], j) for nu, mu in chan)
        p2 = mp.fsum(prod(lam[nu], Y[mu], j + 1) for nu, mu in chan)
        c = (2 * j + 1 + p.s) if MUT == "gen" else (2 * j + 2 + p.s)
        F3 = -c * p1 - 4 * (j + 1) * p2
        out.append(-F3 / (4 * (j + 1)))
    return out


def to_mp(z):
    """midpoint of an acb ball as an mpmath complex (exact, no transcendental)"""
    def r(x):
        m, e = x.mid().man_exp()
        return mp.ldexp(mp.mpf(int(m)), int(e))
    return mp.mpc(r(z.real), r(z.imag))


def lam(p, tau):
    """the lapse kernel (lambda_0, lambda_2) at tau, as simplex averages of two order-1 Borel transforms"""
    if tau == 0:
        return mp.mpf(1) / 4, -mp.mpf(1) / 8
    Fp = lambda t: mp.hyp2f1(p.a, p.b, 1, t)
    Fm = lambda t: mp.hyp2f1(p.ac, p.bc, 1, t)
    other = (lambda s_: tau * s_) if MUT == "lapse" else (lambda s_: tau * (1 - s_))
    l0 = mp.quad(lambda s_: Fp(tau * s_) * Fm(other(s_)), [0, 0.5, 1]) / 4
    l2 = -mp.quad(lambda s_: Fp(tau * s_) * Fp(tau * (1 - s_)), [0, 0.5, 1]) / 8
    return l0, l2


def w_closed(p, t):
    c = p.a + p.b + (1 if MUT == "adjoint" else 0)
    return mp.beta(p.a, p.b) * mp.power(1 - t, p.a + p.b - 1) * mp.hyp2f1(p.a, p.b, c, 1 - t)


def w_int(p, t):
    return mp.quad(lambda x: mp.power(1 - x, p.a - 1) * mp.power(1 - t / x, p.b - 1) / x, [t, (1 + t) / 2, 1])


def em_sum(f, N0=40):
    """sum_{n >= 0} f(n) for f smooth and decaying at least like n^-2: N0 terms, then Euler-Maclaurin"""
    head = mp.fsum(f(n) for n in range(N0))
    tail = (mp.quad(f, [N0, 2 * N0, 8 * N0, mp.inf]) + f(N0) / 2 - mp.diff(f, N0) / 12 + mp.diff(f, N0, 3) / 720
            - mp.diff(f, N0, 5) / 30240)
    return head + tail


def L_terms(p, m):
    """(L_m^(+)/d0+, L_m^(-)/d0-): the responses to the m-th lapse coefficient, m >= 2"""
    one = 0 if MUT == "bracket" else 1
    fp = lambda n: p.ratio(n, m) * ((n + p.a) / (n + m + p.a) + one)
    fm = lambda n: p.rho(n) * p.ratio(n, m) * ((n + p.ac) / (n + m + p.a) + one)
    return em_sum(fp), em_sum(fm)


def V_plus(p):
    if MUT == "vertex":
        return (mp.digamma(p.a) + mp.digamma(p.b)) / 4
    return (mp.digamma(p.a) + 1) / 2


def V_minus(p):
    R = lambda n: 2 * (n + 1) ** 2 / ((n + p.a) * (n + p.b) * (n + 1 + p.a))
    phi = lambda n: (n + p.ac) * (n + p.bc) / ((n + p.a) * (n + p.b)) - 1
    tot = p.rho(0) / (p.I * p.w) + em_sum(lambda n: p.rho(n) * (R(n) + phi(n) / (p.I * p.w)))
    return -tot / 8


def bulk(p, M=800, verbose=False):
    """B0, B2 (sigma units) by the m-sum to M and a fitted tail; returns (B0, B2, spread over two fit windows)"""
    _, _, g0, g2 = sequences(p, M)
    t0, t2 = [], []
    for m in range(2, M + 1):
        Lp, Lm = L_terms(p, m)
        t0.append(-g0[m] * Lp)                      # -(1/d0) g L^(+), L^(+) = d0 Lp
        t2.append(-(p.d0m / p.d0p) * g2[m] * Lm)    # -(1/d0) g L^(-), L^(-) = d0- Lm
        if verbose and m in (2, 3, 10, 100, M):
            print(f"    m {m}: m^2 terms {mp.nstr(m * m * t0[-1], 6)}, {mp.nstr(m * m * t2[-1], 6)}", flush=True)
    res = []
    for t in (t0, t2):
        ps, acc = [], mp.mpc(0)
        for x in t:
            acc += x
            ps.append(acc)
        est = []
        for lo, nP, nQ in ((M // 2, 4, 3), (M // 4, 5, 4)):
            rows, y = [], []
            for i, v in enumerate(ps):
                Mi = i + 2
                if Mi < lo:
                    continue
                osc = mp.exp(-2 * p.I * p.w * mp.log(Mi))
                rows.append([mp.mpc(1)] + [mp.power(Mi, -q) for q in range(1, nP + 1)]
                            + [mp.power(Mi, -q) * osc for q in range(1, nQ + 1)])
                y.append(v)
            c, _ = mp.qr_solve(mp.matrix(rows), mp.matrix(y))
            est.append(c[0])
        res.append(est)
    B0, B2 = res[0][0], res[1][0]
    spread = max(abs(res[0][0] - res[0][1]), abs(res[1][0] - res[1][1]))
    return B0, B2, spread


def stored_sigma(fn):
    r = json.load(open(fn))
    return [mp.mpc(mp.mpf(u), mp.mpf(v)) for u, v in r["sigma_str"]]


# ---------------------------------------------------------------- the checks
def check():
    mp.mp.dps = 30
    p = P(1)
    ok = True
    t_start = time.time()

    def verdict(name, err, tol):
        nonlocal ok
        good = err <= tol
        ok = ok and good
        print(f"  {name}: {'OK' if good else 'FAIL'} (largest difference {mp.nstr(err, 3)}, bar {mp.nstr(tol, 2)})", flush=True)

    print(f"order3_borel check at w_inf (w = {mp.nstr(p.w, 12)}), mutation: {MUT}")
    # C1: the generating-function form against the recursion of exact_sigma.py (itself checked against AmpPar's R_j)
    from flint import acb, arb, ctx
    import exact_sigma
    ctx.prec = 200
    J = 15
    wb = acb(arb(1) * 2 * arb.pi() / arb("1.64389375"))
    _, _, _, _, d3 = exact_sigma.sequences(wb, J + 1)
    d3 = [to_mp(z) for z in d3]
    b_rec = [(j + p.a) * (j + p.b) / (j + 1) * d3[j] - d3[j + 1] for j in range(J)]
    Tp, Tm, g0, g2 = sequences(p, J + 2)
    b_gen = forcing_b(p, Tp, Tm, g0, g2, J)
    verdict("C1 generating-function form = recursion, b_j for j < 15 (relative)",
            max(abs(x - y) / abs(y) for x, y in zip(b_gen, b_rec)), mp.mpf(10) ** -25)
    # C2: the lapse kernel as a simplex average = its series
    _, _, g0s, g2s = sequences(p, 140)
    err = mp.mpf(0)
    for tau in (mp.mpf("0.3"), mp.mpf("0.6")):
        l0, l2 = lam(p, tau)
        s0 = mp.fsum(g0s[m] * mp.power(tau, m - 1) / mp.factorial(m - 1) for m in range(1, 141))
        s2 = mp.fsum(g2s[m] * mp.power(tau, m - 1) / mp.factorial(m - 1) for m in range(1, 141))
        err = max(err, abs(l0 - s0), abs(l2 - s2))
    verdict("C2 lambda_nu as a simplex average of F+- = sum g_m tau^(m-1)/(m-1)! at tau 0.3, 0.6", err,
            mp.mpf(10) ** -20)
    # C3: the adjoint weight in closed form, and its moments i!/T_{i+1}
    err = max(abs(w_closed(p, t) - w_int(p, t)) for t in (mp.mpf("0.2"), mp.mpf("0.6"), mp.mpf("0.9")))
    verdict("C3a w(tau) closed form = its defining integral at tau 0.2, 0.6, 0.9", err, mp.mpf(10) ** -10)
    err = mp.mpf(0)
    for i in (0, 1, 5, 12):
        mom = mp.quad(lambda t: w_closed(p, t) * (i + 1) * mp.power(t, i), [0, 0.5, 0.9, 1])
        err = max(err, abs(mom - mp.factorial(i) / Tp[i + 1]) / abs(mp.factorial(i) / Tp[i + 1]))
    verdict("C3b int_0^1 w(tau) (i+1) tau^i dtau = i!/T_{i+1}, i = 0, 1, 5, 12 (relative)", err, mp.mpf(10) ** -14)
    # C4: L_m^(+) as a Beta integral over the unit square = its n-sum
    old = mp.mp.dps
    mp.mp.dps = 20
    err = mp.mpf(0)
    for m in (2, 3):
        Lp, _ = L_terms(p, m)
        sq = lambda u, v: (mp.power(u, p.a - 1) * (1 + (v if MUT == "beta" else u)) * mp.power(v, p.b - 1)
                           * mp.power((1 - u) * (1 - v) / (1 - u * v), m - 1) / (1 - u * v) ** 2)
        beta = m / mp.factorial(m - 1) * mp.quad(sq, [0, 0.5, 1], [0, 0.5, 1])
        err = max(err, abs(beta - Lp) / abs(Lp))
    mp.mp.dps = old
    verdict("C4 L_m^(+)/d0 Beta integral = n-sum, m = 2, 3 (relative)", err, mp.mpf(10) ** -9)
    # C5: the exchange of the Darboux sums, exactly at finite J (cutoffs n <= J-m-1 and n <= J-m)
    J = 40
    Tp, Tm, g0, g2 = sequences(p, J + 2)
    b = forcing_b(p, Tp, Tm, g0, g2, J)
    lhs = mp.fsum(b[i] / Tp[i + 1] for i in range(J))
    one = 0 if MUT == "bracket" else 1
    rhs = mp.mpc(0)
    for nu, mu, g, T, am, d0 in ((0, 1, g0, Tp, p.a, p.d0p), (2, -1, g2, Tm, p.ac, p.d0m)):
        for m in range(1, J + 1):
            Ls = mp.fsum(T[n] / Tp[n + m] * (n + am) / (n + m + p.a) for n in range(J - m))
            Ld = mp.fsum(T[n] / Tp[n + m] for n in range(J - m + 1))
            rhs += g[m] * d0 * (Ls + one * Ld)
    verdict("C5 sum_{i<J} b_i/T_{i+1} = sum_nu sum_{m<=J} g_m L_m(J) at J = 40 (relative)", abs(lhs - rhs) / abs(lhs),
            mp.mpf(10) ** -25)
    # C6: the +1 vertex: partial fractions (sympy), the log J coefficient 2, and the finite part
    n_, s_ = sp.symbols("n s")
    a_, b_ = (1 + s_) / 2, (2 + s_) / 2
    pf_s = sp.apart((n_ + 1) / ((n_ + b_) * (n_ + 1 + a_)), n_)
    pf_d = sp.apart((n_ + 1) / ((n_ + a_) * (n_ + b_)), n_)
    want_s = -s_ / (n_ + b_) + (1 + s_) / (n_ + 1 + a_)
    want_d = ((1 + s_) if MUT == "pfrac" else (1 - s_)) / (n_ + a_) + s_ / (n_ + b_)
    sym_ok = sp.simplify(pf_s - want_s) == 0 and sp.simplify(pf_d - want_d) == 0 and sp.simplify((-s_ + 1 + s_) + (1 - s_ + s_) - 2) == 0
    print(f"  C6a partial fractions of the m = 1 summands, log J coefficient 2 (times g[0]_1 = 1/4: 1/2): "
          f"{'OK' if sym_ok else 'FAIL'} (sympy)")
    ok = ok and sym_ok
    Jv = 4000
    part = mp.fsum((n + 1) / ((n + p.b) * (n + 1 + p.a)) for n in range(Jv - 1)) + \
        mp.fsum((n + 1) / ((n + p.a) * (n + p.b)) for n in range(Jv))
    fin = part - mp.digamma(p.a + Jv) - mp.digamma(p.b + Jv)
    verdict("C6b finite part at J = 4000, less its 1/J term (s - 1/2)/J, against -(1+s) psi(1+a) - (1-s) psi(a) = -4 V+",
            abs(fin + 4 * V_plus(p) - (p.s - mp.mpf(1) / 2) / Jv), mp.mpf(50) / Jv ** 2)
    # C7: the split against the stored sigma_1
    sig1 = stored_sigma(FILE_INF)[1]
    Vp, Vm = V_plus(p), V_minus(p)
    B0, B2, spread = bulk(p)
    if MUT == "drop2":
        B2 = 0
    tot = Vp + Vm + B0 + B2
    print(f"    V+ {mp.nstr(Vp, 12)}, V- {mp.nstr(Vm, 12)}, B0 {mp.nstr(B0, 12)}, B2 {mp.nstr(B2, 12)}, "
          f"extrapolation spread {mp.nstr(spread, 2)}")
    print(f"    sum {mp.nstr(tot, 15)}; stored sigma_1 {mp.nstr(sig1, 15)} ({os.path.relpath(FILE_INF, HERE)})")
    verdict("C7 V+ + V- + B0 + B2 = stored sigma_1", abs(tot - sig1), mp.mpf(10) ** -9)
    print(f"order3_borel check: {'PASS' if ok else 'FAIL'} ({time.time() - t_start:.0f} s)")
    return ok


def controls():
    global MUT
    bad = []
    for m in MUTS:
        MUT = m
        print(f"\n=== control --mutate={m} (must FAIL) ===")
        if check():
            bad.append(m)
    MUT = None
    print(f"\ncontrols: {'PASS, every mutation fails' if not bad else 'FAIL, these pass: ' + ', '.join(bad)}")
    return not bad


# ---------------------------------------------------------------- the kernel, M, and the comparison
def kernel_M(wf, verbose=True):
    mp.mp.dps = 15
    p = P(wf)
    grid = [mp.mpf(k) / 400 for k in range(401)]
    vals = []
    for t in grid:
        l0, l2 = lam(p, t)
        vals.append((t, l0, l2, abs(l0) + abs(l2)))
    best = max(vals, key=lambda v: v[3])
    if verbose:
        print(f"wf {wf}: lambda_0, lambda_2 and |lambda_0| + |lambda_2| on [0, 1] (401 points; every 20th printed)")
        for t, l0, l2, n in vals[::20]:
            print(f"  tau {mp.nstr(t, 3):>5}  {mp.nstr(l0, 6):>28}  {mp.nstr(l2, 6):>28}  {mp.nstr(n, 6)}")
        peaks = [vals[i] for i in range(1, len(vals) - 1) if vals[i - 1][3] < vals[i][3] >= vals[i + 1][3]]
        second = max(peaks, key=lambda v: v[3])
        print(f"  M = {mp.nstr(best[3], 8)} at tau = {mp.nstr(best[0], 4)}; the largest interior local maximum is "
              f"{mp.nstr(second[3], 6)} at tau = {mp.nstr(second[0], 4)}; the value at tau = 1 is {mp.nstr(vals[-1][3], 4)}")
    return best[3], best[0]


def kernel():
    for wf in ("0.99", "1.0", "1.01"):
        kernel_M(wf)


def compare():
    out = {}
    print("P1, P2 (P5_scope.md 6.1): M^k/(k-1)! against the stored |sigma_k|, each node with its own M")
    for wf, fn in FILES_NODES.items():
        M, at = kernel_M(wf, verbose=False)
        sig = stored_sigma(fn)
        rows = []
        for k in range(1, len(sig)):
            bound = mp.power(M, k) / mp.factorial(k - 1)
            rows.append((k, abs(sig[k]), bound))
        fails = [k for k, s_, bd in rows if s_ > bd]
        need = max(mp.power(s_ * mp.factorial(k - 1), mp.mpf(1) / k) for k, s_, bd in rows)
        print(f"  wf {wf}: M = {mp.nstr(M, 6)} (at tau = {mp.nstr(at, 3)}), k = 1..{rows[-1][0]} from "
              f"{os.path.relpath(fn, HERE)}")
        for k, s_, bd in rows:
            if k <= 3 or k % 6 == 0 or k == rows[-1][0]:
                print(f"    k {k:2d}: |sigma_k| {mp.nstr(s_, 4):>10}  M^k/(k-1)! {mp.nstr(bd, 4):>10}  "
                      f"{'holds' if s_ <= bd else 'fails'}")
        print(f"    P1: {'PASS' if not fails else 'FAIL'}, fails at {len(fails)} of {len(rows)} orders "
              f"(first k = {fails[0] if fails else '-'}); the smallest M the stored orders allow is "
              f"max_k (|sigma_k| (k-1)!)^(1/k) = {mp.nstr(need, 5)}")
        p2 = mp.mpf("1.6") <= M <= mp.mpf("2.7")
        print(f"    P2: {'PASS' if p2 else 'FAIL'} (M = {mp.nstr(M, 5)} against 1.6 <= M <= 2.7)")
        out[wf] = {"M": float(M), "P1_fails": fails, "M_needed": float(need), "P2": bool(p2)}
    # P3: the unregularized order-3 sum diverges like -(1/2) log J (sigma units)
    mp.mp.dps = 20
    p = P(1)
    J = 800
    Tp, Tm, g0, g2 = sequences(p, J + 2)
    b = forcing_b(p, Tp, Tm, g0, g2, J)
    acc, part = mp.mpc(0), {}
    for i in range(J):
        acc += -b[i] / Tp[i + 1] / p.d0p
        if i + 1 in (100, 200, 400, 800):
            part[i + 1] = acc
    print("P3: the order-3 multiplier without the normalization, S(J) = -sum_{i<J} b_i/T_{i+1}/d0 (sigma units), at "
          "w_inf; the +1 vertex alone gives S(2J) - S(J) -> -(1/2) log 2 = " + mp.nstr(-mp.log(2) / 2, 6) + ", and the -1 "
          "vertex adds an oscillation of size 1/(8 w) = " + mp.nstr(1 / (8 * p.w), 3))
    for J1 in (100, 200, 400, 800):
        print(f"    J {J1:4d}: S(J) {mp.nstr(part[J1], 8):>30}   S(J) + (1/2) log J {mp.nstr(part[J1] + mp.log(J1) / 2, 8):>30}")
    print("    P3: FAIL. The order-3 pairing is not absolutely convergent at the vertex: the coefficient of log J is "
          "-2 g[0]_1 = -1/2 (C6a), kappa(r) ~ 2/r meets lambda_0(0) = 1/4 (`density`), and the psi normalization and "
          "the de-mixing remove the divergence")
    return out


def density():
    """the B0 pairing density -kappa(r) ((r lambda_0)'(r) - 1/4) over the Borel variable r, and its integral by quarters"""
    mp.mp.dps = 15
    p = P(1)
    Fm = lambda t: mp.hyp2f1(p.ac, p.bc, 1, t)
    dFp = lambda t: p.a * p.b * mp.hyp2f1(p.a + 1, p.b + 1, 2, t)

    def kappa(r):
        e = 1 - r

        def h(t):
            u = e * (1 - t) / (1 - (1 - r * r) * t)
            return mp.power(e * t, p.b - 1) * mp.power(u, p.a - 1) * (1 + u) / (1 - e * t) ** 2
        return e * mp.quad(h, [0, 0.5, 1])

    def dlam0(r):        # (r lambda_0)'(r) = (1/4) (F-(r) + int_0^r F+'(t) F-(r - t) dt)
        return (Fm(r) + r * mp.quad(lambda x: dFp(r * x) * Fm(r * (1 - x)), [0, 0.5, 1])) / 4

    dens = lambda r: -kappa(r) * (dlam0(r) - mp.mpf(1) / 4)
    print("r, r kappa(r) (-> 2 at the vertex r = 0), (r lambda_0)'(r) - 1/4, and the B0 density")
    for r in ("0.001", "0.01", "0.1", "0.2", "0.3", "0.5", "0.7", "0.9", "0.99", "0.9999"):
        r = mp.mpf(r)
        k = kappa(r)
        print(f"  {mp.nstr(r, 5):>7}  {mp.nstr(r * k, 6):>24}  {mp.nstr(dlam0(r) - mp.mpf(1) / 4, 6):>24}  "
              f"{mp.nstr(-k * (dlam0(r) - mp.mpf(1) / 4), 6):>24}", flush=True)
    parts = [mp.quad(dens, [lo, hi]) for lo, hi in ((0, 0.25), (0.25, 0.5), (0.5, 0.75))]
    parts.append(mp.quad(lambda y: dens(1 - mp.exp(-y)) * mp.exp(-y), [mp.log(4), 3, 6, 10, 16, 25]))
    for (lo, hi), v in zip(((0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1)), parts):
        print(f"  B0 from r in [{lo}, {hi}]: {mp.nstr(v, 8)}")
    print(f"  sum {mp.nstr(sum(parts), 10)} (r > 1 - e^-25 left out); the m-sum gives B0 in `check` (C7)")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "check":
        sys.exit(0 if check() else 1)
    elif cmd == "controls":
        sys.exit(0 if controls() else 1)
    elif cmd == "kernel":
        kernel()
    elif cmd == "compare":
        compare()
    elif cmd == "density":
        density()
    else:
        raise SystemExit("usage: order3_borel.py check | controls | kernel | compare | density [--mutate=NAME]")
