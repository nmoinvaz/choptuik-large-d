"""Form S at negative n = D - 2 (#1107 step 1): what changes sign, and whether the self-similar problem survives.

Form S (hp/src/form_s.rs; d/dtau = omega d/dtheta, horizon (SSH) at x = 1 where c = 1, B = 1/a^2 slaved):

  E1 = x c_x - G,                                   G = (n-1) c (1/B - 1)
  E3 = x (x - c) p_x + omega x p_th - G p + c p - (n/2) c (p + m)
  E4 = x (x + c) m_x + omega x m_th + G m - c m + (n/2) c (p + m)
  E5 = omega B_th - [(n-1) + q] B + (n-1),          q = ((x - c) p^2 + (x + c) m^2) / x

Checks, each printed with PASS/FAIL (exit status 1 on any FAIL):
  1. the coupling: for ds^2 = -alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega_n^2 and a scalar with T_ab = d_a phi d_b phi
     - g_ab (d phi)^2/2, the Einstein tensor at n = 1, 2, 3, 4 (D = 3..6) gives form A's a_r equation and the
     momentum constraint exactly when G_ab = kappa T_ab with kappa = 2n. With x = r/(-t), tau = -ln(-t) and
     c = alpha/a they give E5 for symbolic n. So form S's fields carry the factor sqrt(n): G_ab = 2 T_ab(sqrt(n) phi)
  2. the rescaled field P = sqrt(n) p, M = sqrt(n) m: E3 and E4 are homogeneous of degree 1 in (p, m), and E1, E5
     see (p, m) only through q, homogeneous of degree 2. So in (P, M, c, B) the system is form S with q -> Q/n,
     Q = q(P, M): its coefficients (n - 1, n/2, 1/n) are rational in n, with no sqrt(n)
  3. the leading-order slow solution (notes/LARGE_D_BASICS.md 3.2) in P, M at n -> -infinity: with
     K(theta) = 2 P1^2/n, V = P - M = 2 P1 x/sqrt(1 + K x^2), c = sqrt((1 + K x^2)/(1 + K)),
     P + M = (x^2 V_x + omega x V_th)/(n c), (n-1)(a^2 - 1) = V^2/(2n), the residuals of E1, E5 and those of E3,
     E4 relative to P1 fall like 1/|n| at fixed K, for real P1 at n < 0, where K < 0, and at n > 0, where K > 0
  4. the centre: form S is invariant under x -> -x, p <-> m (c, B even), so the regular solution has U = p + m even
     and V = p - m odd in x. The order-k part of E3 - E4 is -c0 (k - 1 + n) U_k and of E3 + E4 is -c0 (k - 1) V_k.
     So U_k (k even) carries 1/(k - 1 + n): resonances at n = 1 - k = -1, -3, -5, ... (the recursion, omega = 0,
     to order 8 shows 1/(n+1), 1/(n+3), 1/(n+5), 1/(n+7) entering at U_2, U_4, U_6, U_8)
  5. the SSH: p = u^sigma q(theta) (u = 1 - x, c = 1 - g u) has sigma = (n/2 - 1 + g)/(1 - g) for any n, and on
     the slow solution g = K/(1 + K). At n < 0 with K > -1, Re sigma < 0: the non-analytic SSH mode is unbounded

Controls: --mutate=N (N = 1..5) breaks check N on purpose; that check must FAIL.
  1: kappa = n;  2: a term p^3 in E3 (a matter self-interaction);  3: K = +|2 P1^2/n| at n < 0 (real p, not P);
  4: (n/2) -> (n/2)(1 + x) in E4's coupling only;  5: the slow solution's g = K (not K/(1 + K)) in sigma's sign.

Usage: python3 negn_derive.py [--mutate=N]
"""
import sys

import sympy as sp

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
MUT = int(opts.get("mutate", 0))
results = []


def report(k, name, ok):
    results.append(ok)
    print("%d. %-78s %s" % (k, name, "PASS" if ok else "FAIL"), flush=True)


n, w, th, x, u = sp.symbols("n omega theta x u")


def form_s(p, m, c, B, xx=x, mut4=False):
    """residuals E1, E3, E4, E5 of form S for given expressions in (xx, theta)"""
    G = (n - 1) * c * (1 / B - 1)
    q = ((xx - c) * p ** 2 + (xx + c) * m ** 2) / xx
    cpl4 = (n / 2) * (1 + xx) if mut4 else n / 2
    E1 = xx * sp.diff(c, xx) - G
    E3 = xx * (xx - c) * sp.diff(p, xx) + w * xx * sp.diff(p, th) - G * p + c * p - (n / 2) * c * (p + m)
    E4 = xx * (xx + c) * sp.diff(m, xx) + w * xx * sp.diff(m, th) + G * m - c * m + cpl4 * c * (p + m)
    E5 = w * sp.diff(B, th) - ((n - 1) + q) * B + (n - 1)
    return E1, E3, E4, E5


# ---------------------------------------------------------------------------------------------------------------
# 1. the coupling, from the Einstein tensor at D = 3..6
def einstein_tt_tr(nn):
    """G^t_t and G^t_r of ds^2 = -alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega_nn^2 (diagonal metric, direct computation)"""
    t, r = sp.symbols("t r", positive=True)
    ths = sp.symbols("th1:%d" % (nn + 1))
    al = sp.Function("alpha")(t, r)
    a = sp.Function("a")(t, r)
    X = [t, r] + list(ths)
    g = [-al ** 2, a ** 2]
    f = r ** 2
    for i in range(nn):
        g.append(f)
        f = f * sp.sin(ths[i]) ** 2
    N = len(X)
    Gam = [[[sp.Integer(0)] * N for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for j in range(N):
            for k in range(N):
                v = 0
                if i == j:
                    v += sp.diff(g[i], X[k])
                if i == k:
                    v += sp.diff(g[i], X[j])
                if j == k:
                    v -= sp.diff(g[j], X[i])
                Gam[i][j][k] = sp.simplify(v / (2 * g[i])) if v != 0 else 0

    def ric(j, k):
        s = 0
        for i in range(N):
            s += sp.diff(Gam[i][j][k], X[i]) - sp.diff(Gam[i][j][i], X[k])
            for p_ in range(N):
                s += Gam[i][i][p_] * Gam[p_][j][k] - Gam[i][k][p_] * Gam[p_][j][i]
        return s

    Rtt, Rtr = ric(0, 0), ric(0, 1)
    Rs = sum(ric(i, i) / g[i] for i in range(N))
    Gtt = sp.simplify(Rtt / g[0] - Rs / 2)
    Gtr = sp.simplify(Rtr / g[0])
    return Gtt, Gtr, t, r, al, a


ok1 = True
kap_of = (lambda nn: nn) if MUT == 1 else (lambda nn: 2 * nn)
for nn in (1, 2, 3, 4):
    Gtt, Gtr, t, r, al, a = einstein_tt_tr(nn)
    phi = sp.Function("phi")(t, r)
    pt, pr = sp.diff(phi, t), sp.diff(phi, r)
    Ttt = -(pt ** 2 / al ** 2 + pr ** 2 / a ** 2) / 2
    Ttr = -pt * pr / al ** 2
    kap = kap_of(nn)
    ar = sp.Symbol("ar")
    at = sp.Symbol("at")
    eqH = (Gtt - kap * Ttt).subs(sp.diff(a, r), ar)
    eqM = (Gtr - kap * Ttr).subs(sp.diff(a, t), at)
    ar_sol = sp.solve(eqH, ar)
    at_sol = sp.solve(eqM, at)
    Phi, Pi = pr, a / al * pt
    pp, mm = r * (Phi + Pi), r * (Phi - Pi)
    ar_formA = (a * (pp ** 2 + mm ** 2) + (nn - 1) * a * (1 - a ** 2)) / (2 * r)
    at_formS = 2 * r * a * pt * pr
    okH = len(ar_sol) == 1 and sp.simplify(ar_sol[0] - ar_formA) == 0
    okM = len(at_sol) == 1 and sp.simplify(at_sol[0] - at_formS) == 0
    print("   n = %d (D = %d): Hamiltonian -> form A's a_r %s, momentum -> a_t = 2 r a phi_t phi_r %s"
          % (nn, nn + 2, okH, okM))
    ok1 = ok1 and okH and okM
# symbolic n: a_r and a_t as verified (G^t_t (2 r^2 a^2)/n and G^t_r r a/n are linear in n for this metric, so four
# points fix them), the self-similar variables, and E5
a_, c_, p_, m_, x_ = sp.symbols("a c p m x", positive=True)
r_, mt = sp.symbols("r mt", positive=True)  # mt = -t > 0
Phi_, Pi_ = (p_ + m_) / (2 * r_), (p_ - m_) / (2 * r_)
ar_ = (a_ * 2 * r_ ** 2 * (Phi_ ** 2 + Pi_ ** 2) + (n - 1) * a_ * (1 - a_ ** 2)) / (2 * r_)
at_ = 2 * r_ * a_ * (c_ * Pi_) * Phi_  # phi_t = (alpha/a) Pi = c Pi
# (-t) d_t = d_tau + x d_x at fixed (tau, x) with r d_r = x d_x: a_tau = (-t) a_t - r a_r
a_tau = (mt * at_ - r_ * ar_).subs(r_, x_ * mt)
B_ = 1 / a_ ** 2
B_tau = -2 * a_tau / a_ ** 3
q_ = ((x_ - c_) * p_ ** 2 + (x_ + c_) * m_ ** 2) / x_
E5_ = sp.simplify(B_tau - (((n - 1) + q_) * B_ - (n - 1)))
ok1 = ok1 and E5_ == 0
report(1, "kappa = 2n at D = 3..6; with it the constraints give E5 for every n", ok1)

# ---------------------------------------------------------------------------------------------------------------
# 2. the rescaled field P = sqrt(n) p
s = sp.Symbol("s", positive=True)  # s = sqrt(n) for n > 0; the identities are polynomial, so they hold for any n
P = sp.Function("P")(x, th)
M = sp.Function("M")(x, th)
c = sp.Function("c")(x, th)
B = sp.Function("B")(x, th)
E1, E3, E4, E5 = form_s(P / s, M / s, c, B)
E1P, E3P, E4P, E5P = form_s(P, M, c, B)
if MUT == 2:
    E3 = E3 + (P / s) ** 3
q_P = ((x - c) * P ** 2 + (x + c) * M ** 2) / x
E5P_n = w * sp.diff(B, th) - ((n - 1) + q_P / n) * B + (n - 1)
E1P_n = E1P  # c's row sees p, m only through G = (n-1) c (1/B - 1), i.e. through B
ok2 = (sp.simplify(s * E3 - E3P) == 0 and sp.simplify(s * E4 - E4P) == 0
       and sp.simplify(E5.subs(s, sp.sqrt(n)) - E5P_n) == 0 and sp.simplify(E1 - E1P_n) == 0)
report(2, "in P = sqrt(n) p the system is form S with q -> Q/n (rational in n)", ok2)

# ---------------------------------------------------------------------------------------------------------------
# 3. slow solution in (P, M) at n -> -infinity (and +infinity)
Ksym = sp.Function("K")(th)
P1 = sp.Function("P1")(th)
Kx = 2 * P1 ** 2 / n
if MUT == 3:
    Kx = 2 * P1 ** 2 / sp.Abs(n)
V = 2 * P1 * x / sp.sqrt(1 + Kx * x ** 2)
cS = sp.sqrt((1 + Kx * x ** 2) / (1 + Kx))
U = (x ** 2 * sp.diff(V, x) + w * x * sp.diff(V, th)) / (n * cS)
PS, MS = (U + V) / 2, (U - V) / 2
a2 = 1 + (V ** 2 / (2 * n)) / (n - 1)
BS = 1 / a2
G = (n - 1) * cS * (1 / BS - 1)
qS = ((x - cS) * PS ** 2 + (x + cS) * MS ** 2) / (n * x)  # q = Q/n in P variables
R1 = x * sp.diff(cS, x) - G
R3 = x * (x - cS) * sp.diff(PS, x) + w * x * sp.diff(PS, th) - G * PS + cS * PS - (n / 2) * cS * (PS + MS)
R4 = x * (x + cS) * sp.diff(MS, x) + w * x * sp.diff(MS, th) + G * MS - cS * MS + (n / 2) * cS * (PS + MS)
R5 = w * sp.diff(BS, th) - ((n - 1) + qS) * BS + (n - 1)
ok3 = True
for sign in (-1, 1):
    # a K(theta) of the branch's sign: K = 2 P1^2/n, so P1 = sqrt(K n/2) is real when K and n share a sign
    Kv = sign * (sp.Rational(3, 10) + sp.Rational(1, 5) * sp.cos(2 * th))
    for nm, R in (("E1", R1), ("E3", R3), ("E4", R4), ("E5", R5)):
        vals = []
        for nn in (sign * 10 ** 3, sign * 10 ** 5):
            P1v = sp.sqrt(Kv * nn / 2)
            Rv = R.subs(P1, P1v).doit().subs({n: nn, w: sp.Rational(37, 10)})
            pt_ = {x: sp.Rational(6, 10), th: sp.Rational(4, 10)}
            val = Rv.subs(pt_).evalf(40)
            # E3, E4 are linear in (P, M) = O(sqrt|n|) at fixed K: their residual relative to P1
            scale = abs(complex(P1v.subs(pt_).evalf(40))) if nm in ("E3", "E4") else 1
            vals.append(abs(complex(val)) / scale)
        ok = vals[1] < 0.03 * vals[0] + 1e-30
        ok3 = ok3 and ok
        print("   n = %+.0e, %+.0e  %s residual (E3, E4 over |P1|) %.3e, %.3e" % (sign * 1e3, sign * 1e5, nm, vals[0], vals[1]))
report(3, "slow solution with K = 2 P1^2/n: residuals O(1/|n|) at n < 0 (K < 0) and n > 0", ok3)

# ---------------------------------------------------------------------------------------------------------------
# 4. the centre: parity, the order-k divisors, and the recursion's resonances
# the image under x -> -x, p(x) -> m(-x), m(x) -> p(-x), c(x) -> c(-x), B(x) -> B(-x), on generic test fields (no
# symmetry of their own; n symbolic): E1, E5 map to themselves at -x, E3 to -E4 at -x and E4 to -E3 at -x
pT = x + sp.Rational(3, 10) * x ** 2 * sp.sin(th) + sp.Rational(1, 7) * x ** 3 * sp.cos(th) ** 2 + x ** 4 / 5
mT = -x + sp.Rational(2, 9) * x ** 2 * sp.cos(th) - sp.Rational(1, 3) * x ** 3 * sp.sin(2 * th)
cT = 1 + sp.Rational(1, 5) * x * sp.cos(th) + sp.Rational(2, 7) * x ** 2 * sp.sin(th)
BT = 1 + sp.Rational(1, 9) * x * sp.sin(2 * th) + x ** 2 / 4
neg_x = lambda e: e.subs(x, -x)  # noqa: E731
Ea = form_s(pT, mT, cT, BT, mut4=(MUT == 4))
Eb = form_s(neg_x(mT), neg_x(pT), neg_x(cT), neg_x(BT), mut4=(MUT == 4))
targets = [neg_x(Ea[0]), -neg_x(Ea[2]), -neg_x(Ea[1]), neg_x(Ea[3])]
# the identity is checked at sample points in exact rationals (theta through sin/cos at 40 digits): simplify of a
# nonzero difference (the control) does not terminate in reasonable time
pts = [(sp.Rational(3, 10), sp.Rational(2, 7), sp.Rational(-37, 2), sp.Rational(19, 5)),
       (sp.Rational(-11, 20), sp.Rational(9, 5), sp.Rational(41, 3), sp.Rational(7, 3)),
       (sp.Rational(7, 10), sp.Rational(-4, 3), sp.Rational(-5, 7), sp.Rational(11, 2))]
dmax = 0.0
for i in range(4):
    for (xv, tv, nv, wv) in pts:
        dv = (Eb[i] - targets[i]).subs({x: xv, th: tv, n: nv, w: wv}).evalf(40)
        dmax = max(dmax, abs(complex(dv)))
ok4a = dmax < 1e-30
print("   parity: max |difference| at %d sample points: %.2e" % (len(pts), dmax))
print("   x -> -x, p <-> m maps (E1, E3, E4, E5) to (E1, -E4, -E3, E5) at -x: %s" % ok4a)
# order-k homogeneous part at x = 0 (c -> c0, G = O(x^2)): from -c0 x p_x + c0 p -+ (n/2) c0 (p + m)
k, c0, pk, mk = sp.symbols("k c0 p_k m_k")
e3k = -c0 * k * pk + c0 * pk - (n / 2) * c0 * (pk + mk)
e4k = c0 * k * mk - c0 * mk + (n / 2) * c0 * (pk + mk)
Uk, Vk = pk + mk, pk - mk
ok4b = (sp.simplify(e3k - e4k + c0 * (k - 1 + n) * Uk) == 0 and sp.simplify(e3k + e4k + c0 * (k - 1) * Vk) == 0)
print("   order k: E3 - E4 = -c0 (k-1+n) U_k, E3 + E4 = -c0 (k-1) V_k: %s" % ok4b)
# the recursion at omega = 0 (theta-free; B algebraic), to order 8, symbolic n, c0, P1
P1s = sp.Symbol("P1")
KO = 4 if MUT == 4 else 9  # under the control the parity break shows by order 2; higher orders only slow sympy
pc = sp.symbols("pc1:%d" % (KO + 1))
mc = sp.symbols("mc1:%d" % (KO + 1))
cc = sp.symbols("cc1:%d" % (KO + 1))
pser = sum(pc[i] * x ** (i + 1) for i in range(KO))
mser = sum(mc[i] * x ** (i + 1) for i in range(KO))
cser = c0 + sum(cc[i] * x ** (i + 1) for i in range(KO))
q0 = sp.expand(((x - cser) * pser ** 2 + (x + cser) * mser ** 2) / x)
cpl4 = (n / 2) * (1 + x) if MUT == 4 else n / 2
# omega = 0: B = (n-1)/((n-1) + q), so G = (n-1) c (1/B - 1) = c q exactly
Gser = cser * q0
E1s = sp.expand(x * sp.diff(cser, x) - Gser)
E3s = sp.expand(x * (x - cser) * sp.diff(pser, x) - Gser * pser + cser * pser - (n / 2) * cser * (pser + mser))
E4s = sp.expand(x * (x + cser) * sp.diff(mser, x) + Gser * mser - cser * mser + cpl4 * cser * (pser + mser))
sol = {pc[0]: P1s, mc[0]: -P1s}
dens = {}
for kk in range(1, KO + 1):
    e1 = sp.expand(E1s.coeff(x, kk).subs(sol))
    e3 = sp.expand(E3s.coeff(x, kk).subs(sol))
    e4 = sp.expand(E4s.coeff(x, kk).subs(sol))
    unk = [v for v in (pc[kk - 1], mc[kk - 1], cc[kk - 1]) if v not in sol]
    eqs = [e for e in (e1, e3, e4) if e != 0]
    if not unk:
        continue
    sk = sp.solve(eqs, unk, dict=True)
    if len(sk) != 1:
        print("   order %d: %d solutions" % (kk, len(sk)))
        dens = None
        break
    for v in unk:
        sol[v] = sp.factor(sk[0].get(v, 0))
    Uk_ = sp.factor(sol[pc[kk - 1]] + sol[mc[kk - 1]])
    Vk_ = sp.factor(sol[pc[kk - 1]] - sol[mc[kk - 1]])
    dens[kk] = (sp.factor(sp.denom(sp.together(Uk_))), sp.factor(sp.denom(sp.together(Vk_))), Uk_ == 0, Vk_ == 0)
ok4c = dens is not None
if ok4c:
    seen = set()
    for kk in sorted(dens):
        dU, dV, U0, V0 = dens[kk]
        fac = set(f for f, _ in sp.factor_list(dU * dV)[1] if f.has(n))
        new = fac - seen
        seen |= fac
        par_ok = (U0 if kk % 2 == 1 else V0)
        print("   order %d: U_k %s, V_k %s; new n-factors %s" % (kk, "0" if U0 else "!= 0", "0" if V0 else "!= 0",
                                                              sorted(str(f) for f in new)))
        ok4c = ok4c and par_ok
        if kk % 2 == 0:
            ok4c = ok4c and new == {n + kk - 1}
        else:
            ok4c = ok4c and not new
report(4, "centre: U even, V odd in x; U_k ~ 1/(n + k - 1): resonances n = -1, -3, -5, ...", ok4a and ok4b and ok4c)

# ---------------------------------------------------------------------------------------------------------------
# 5. the SSH exponent and its sign at n < 0
g, sig = sp.symbols("g sigma")
cx = 1 - g * u
xx = 1 - u
lhs = sp.expand(xx * (xx - cx) * (-sig / u))  # x (x - c) p_x / p for p = u^sigma q
e3s = sp.limit(lhs, u, 0) - g + 1 - n / 2  # theta-independent: -G + c - (n/2) c at u = 0, G = g, m = 0 part
sig_sol = sp.solve(e3s, sig)[0]
ok5 = sp.simplify(sig_sol - (n / 2 - 1 + g) / (1 - g)) == 0
# slow solution's g = x c_x / c at x = 1 (the gauge c(1) = 1)
Kk = sp.Symbol("K")
cK = sp.sqrt((1 + Kk * x ** 2) / (1 + Kk))
gK = sp.simplify((x * sp.diff(cK, x) / cK).subs(x, 1))
ok5 = ok5 and sp.simplify(gK - Kk / (1 + Kk)) == 0
gK_used = Kk if MUT == 5 else gK
sigK = sp.simplify(sig_sol.subs(g, gK_used))
# sign of Re sigma at n < 0 over K in (-1, 0) and at n > 2 over K > 0, sampled
neg = all(sigK.subs({n: nn, Kk: KK}) < 0 for nn in (-0.5, -5, -18, -100) for KK in (-0.9, -0.5, -0.1, 0.0))
pos = all(sigK.subs({n: nn, Kk: KK}) > 0 for nn in (3, 18, 100) for KK in (0.0, 0.1, 0.5, 2.0))
# the mutation: sigma's sign at n < 0 over K < -1/2 with g = K would wrongly flip (1 - g > 1 either way); use a
# stronger probe: the exact value at K = -0.5, n = -18 must be (n/2 - 1 + g)/(1 - g) with g = -1
probe = sp.nsimplify(sigK.subs({n: -18, Kk: sp.Rational(-1, 2)}))
ok5 = ok5 and neg and pos and probe == sp.Rational(-11, 2)
print("   sigma(K) = %s; Re sigma < 0 at n < 0, K in (-1, 0]: %s; > 0 at n > 2, K >= 0: %s; n -18, K -1/2: %s"
      % (sigK, neg, pos, probe))
report(5, "SSH: sigma = (n/2 - 1 + g)/(1 - g), g = K/(1+K); Re sigma < 0 at n < 0", ok5)

print("\nwhat changes sign at n < 0: (n - 1) in G and E5's source, (n/2) in the p-m coupling, kappa = 2n in the")
print("constraints (so p^2 = P^2/n < 0 on the branch with real P), the centre's second exponent 1 - n > 1, and Re sigma")
sys.exit(0 if all(results) else 1)
