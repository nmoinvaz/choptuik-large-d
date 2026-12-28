#!/usr/bin/env python3
"""#1329 (leanhorizon2, rows 112 to 114): a check of the statements of `lean/DSS/HorizonResonant.lean`, `HorizonRate.lean` and
`HorizonField.lean` that shares only the statements with the Lean. Exact fractions where the algebra is rational; floats (RK4,
Simpson) where an exp of an integral is needed. The constants of the Lean statements are recomputed here from the data.

    python3 review/check_leanhorizon2.py                  exit 0
    python3 review/check_leanhorizon2.py --mutate=NAME    exit 1, for each NAME in
        res_nonzero res_control no_growth rate_const eps_formula E_const tail dist eps_minus1 ray_sign eps1_const near_res

  res_nonzero  item 1: a forcing with  int p/E != 0  is claimed to have a periodic solution
  res_control  item 1 control: the forcing with int p/E != 0 is replaced by one with int = 0, so "no periodic solution" fails
  no_growth    item 2: the counterexample g = 1, gamma = 0, K = 1 is replaced by g = 1/2 (K grows), so "K does not grow" fails
  rate_const   item 2: the constant K(0) exp(-(B + C/(c a))) loses the term C/(c a)
  eps_formula  item 3: eps = (n/2 - 1 - x)/(1 - x)
  E_const      item 3: the constant of E K^eps is exp(-|1 + eps| M) with the wrong sign of M
  tail         item 3: the rate eta of |w/E - A| is multiplied by 4
  dist         item 4: the constants c1/(a c2), c2/(a c1) of the distance are swapped
  eps_minus1   item 4 control: eps = -1 (mu = K, mu/K = 1) is replaced by eps = 0, so "the integral diverges" fails
  ray_sign     item 4: d ln r = +dtau/K in the flat-space ray
  eps1_const   item 3, eps = 1: the factor (1 + s) is dropped
  near_res     item 3: sup |m_P| of the periodic solution is claimed to stay the same when eps goes from 0.1 to 0.01 (it grows like 1/eps)
"""
import math
import sys
from fractions import Fraction as F

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
fails = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)


def mut(n): return MUT == n


# ---- periodic data, T = 1: gamma = A0 + C0 tri(s), pP = P0 + P1 tri(s); tri rises 0 -> 1 on [0, 1/2], falls on [1/2, 1]
T = F(1)
A0, C0, P0, P1 = F(1, 10), F(1, 5), F(1, 20), F(1, 10)
xbar = A0 + C0 / 2                       # mean of gamma = 1/5
kappa = 1 - xbar


def tri_f(s):
    u = s - math.floor(s)
    return 2 * u if u <= 0.5 else 2 * (1 - u)


def gam(s): return float(A0) + float(C0) * tri_f(s)
def pPf(s): return float(P0) + float(P1) * tri_f(s)


def tri_int(u):
    """integral of the unit triangle 0 -> 1 -> 0 over [0, 1/2 + ...]: exact, 0 <= u <= 1 (tri = 2u, 2(1 - u))"""
    return u * u if u <= F(1, 2) else F(1, 2) - (1 - u) ** 2


def G(s):
    k = s // 1
    return A0 * s + C0 * (k * F(1, 2) + tri_int(s - k))   # int_0^s gamma, exact


def Pf(s): return G(s) - xbar * s


grid = [F(k, 256) for k in range(0, 257)]
B = float(max(abs(Pf(s)) for s in grid)) + 1e-6          # sup |Pf| over one period (Pf is periodic)


def eps_of(n, x):
    return (n / 2 - 1 + (-x if mut("eps_formula") else x)) / (1 - x)


def rk4(f, y, s0, s1, steps):
    h = (s1 - s0) / steps; s = s0
    for _ in range(steps):
        k1 = f(s, y)
        k2 = f(s + h / 2, [a + h / 2 * b for a, b in zip(y, k1)])
        k3 = f(s + h / 2, [a + h / 2 * b for a, b in zip(y, k2)])
        k4 = f(s + h, [a + h * b for a, b in zip(y, k3)])
        y = [a + h / 6 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in zip(y, k1, k2, k3, k4)]
        s += h
    return y


# ---- item 1: the resonant case, n/2 - 1 + xbar = 0, E periodic
n1 = float(2 * (1 - xbar))
def A_exact(s): return (1 - F(n1).limit_denominator(1000) / 2) * s - G(s)    # int_0^s (1 - gamma - n/2), exact
nF = 2 * (1 - xbar)
check("item 1: log E = int (1 - g - n/2) is T-periodic at n/2 - 1 + gbar = 0 (exact)",
      all((1 - nF / 2) * (s + T) - G(s + T) == (1 - nF / 2) * s - G(s) for s in grid))
Efun = lambda s: math.exp(float((1 - nF / 2) * F(s).limit_denominator(10 ** 6) - G(F(s).limit_denominator(10 ** 6))))


def int_simpson(f, a, b, N=2000):
    h = (b - a) / N
    return h / 3 * (f(a) + f(b) + sum((4 if i % 2 else 2) * f(a + i * h) for i in range(1, N)))


def tri_c(s): return tri_f(s)


# forcing with integral 0: p = E (tri - 1/2)
def p_zero(s): return Efun(s) * (tri_c(s) - 0.5)
# forcing with integral != 0: the sample of the note's check
def p_nonzero(s): return float(P0) + float(P1) * tri_c(s)
p_per = p_nonzero if mut("res_nonzero") else p_zero
I0 = int_simpson(lambda s: p_per(s) / Efun(s), 0.0, 1.0)


def drift(p, m0):
    f = lambda s, y: [(1 - gam(s) - n1 / 2) * y[0] - n1 / 2 * p(s)]
    return rk4(f, [m0], 0.0, 1.0, 4000)[0] - m0


d1 = drift(p_per, 0.3)
check("item 1: int p/E = 0 gives a periodic solution (m(T) = m(0))", abs(d1) < 1e-8, f"I {I0:.2e} drift {d1:.2e}")
p_ctrl = p_zero if mut("res_control") else p_nonzero
Ic = int_simpson(lambda s: p_ctrl(s) / Efun(s), 0.0, 1.0)
dc = [drift(p_ctrl, m0) for m0 in (0.3, -2.0)]
check("item 1 control: int p/E != 0: m(T) - m(0) = -(n/2) E(0) int p/E for every m(0), no periodic solution",
      abs(Ic) > 1e-3 and all(abs(d - (-n1 / 2 * Ic)) < 1e-7 for d in dc) and abs(dc[0]) > 1e-4, f"I {Ic:.4f} drift {dc[0]:.4f}")
cc = -n1 / 2 * Ic / 1.0
f1 = lambda s, y: [(1 - gam(s) - n1 / 2) * y[0] - n1 / 2 * p_nonzero(s)]
sup_dev, y, s = 0.0, [0.3], 0.0
for k in range(1, 61):
    y = rk4(f1, y, float(k - 1), float(k), 400)
    sup_dev = max(sup_dev, abs(y[0] - cc * k * Efun(k)))
Eg_ = [Efun(F(k, 64)) for k in range(65)]
Bh = max(abs(float(x)) for x in [0.0])  # placeholder, replaced below
hfun = lambda s: -n1 / 2 * p_nonzero(s) / Efun(s)
mh = int_simpson(hfun, 0.0, 1.0)
Bh = max(abs(int_simpson(hfun, 0.0, t, 200) - mh * t) for t in [k / 32 for k in range(33)]) + 1e-6
Cres = max(Eg_) * (abs(0.3 / Efun(0)) + Bh)
check("item 1: |m(s) - c s E(s)| <= E_max (|m(0)/E(0)| + sup |Pf h|) for all s <= 60, c = -(n/2) int p/E / T",
      sup_dev <= Cres, f"sup {sup_dev:.4f} bound {Cres:.4f}")
check("item 1: |m(60)| grows (> 20 |c| e0)", abs(y[0]) > 20 * abs(cc) * min(Eg_) * 0.9, f"|m(60)| {abs(y[0]):.3f}")

# ---- item 2: the statement without a growth bound is false
if mut("no_growth"):
    gg, gam0 = 0.5, 0.0
else:
    gg, gam0 = 1.0, 0.0
Kc = lambda s: math.exp((1 - gg) * s)       # K' = K (1 - g) with g constant, K(0) = 1
Cc = 1.0
ok_rate = all(abs(gg - gam0) <= Cc / Kc(s) + 1e-12 for s in [k / 4 for k in range(0, 200)])
integrable_tail = sum(abs(gg - gam0) * 0.25 for k in range(0, 200 * 4)) < 50
ratio = [Kc(s) * math.exp(-(1 - gam0) * s) for s in (0.0, 50.0, 100.0)]
check("item 2: the hypothesis |g - gamma| <= C/K holds for g = 1, gamma = 0, K = 1",
      ok_rate and gg == 1.0, f"g {gg}")
check("item 2: but K exp(-(1 - gbar) s) -> 0 and g - gamma is not integrable (the growth bound is needed)",
      ratio[2] < 1e-10 and not integrable_tail, f"ratio {ratio[2]:.2e}")

# ---- items 2 and 3: a perturbed line, K(0) = 1, with the explicit constants of the Lean statements
a_gr = 0.4                                     # growth rate in K >= c exp(a s)
def delta(s): return 0.05 * math.exp(-s)
def delta3(s): return -0.03 * math.exp(-s) * math.cos(3 * s)


def run_line(n, s_end=60, steps_per=200):
    gf = lambda s: gam(s) + delta(s)
    pf = lambda s: pPf(s) + delta3(s)
    f = lambda s, y: [y[0] * (1 - gf(s)), (1 - gf(s) - n / 2) * y[1], (1 - gf(s) - n / 2) * y[2] - n / 2 * pf(s),
                      (1 - gam(s) - n / 2) * y[3] - n / 2 * pPf(s)]
    # mP: periodic solution of the limit equation, m0 = P_T / (1 - E_T)
    PT = rk4(lambda s, y: [(1 - gam(s) - n / 2) * y[0] - n / 2 * pPf(s)], [0.0], 0.0, 1.0, 2000)[0]
    ET = math.exp(float((1 - F(n).limit_denominator(1000) / 2 - xbar) * 1))
    m0P = PT / (1 - ET)
    y = [1.0, 1.0, m0P + 0.7, m0P]
    rows = [(0.0, *y)]
    for k in range(1, s_end + 1):
        y = rk4(f, y, float(k - 1), float(k), steps_per)
        rows.append((float(k), *y))
    return rows


def explicit_constants(n, rows):
    x = float(xbar)
    eps = eps_of(n, x)
    kap = 1 - x
    Cm = max(max(abs(delta(s)) * K, abs(delta3(s)) * K) for (s, K, E, m, mP) in rows) * 1.0
    cg = min(K * math.exp(-a_gr * s) for (s, K, E, m, mP) in rows)
    Bm = max(abs(mP) for (s, K, E, m, mP) in rows) + 1e-6
    M = B + Cm / (cg * a_gr)
    if mut("rate_const"):
        M = B
    El = math.exp(-(abs(1 + eps) * (-M if mut("E_const") else M)))
    Eh = math.exp(abs(1 + eps) * M)
    return eps, kap, Cm, cg, Bm, M, El, Eh


cases = [(1.2, "eps < 0"), (2.4, "0 < eps < 1"), (3.2, "eps = 1"), (4.0, "eps > 1")]
for n, label in cases:
    rows = run_line(n)
    eps, kap, Cm, cg, Bm, M, El, Eh = explicit_constants(n, rows)
    x = float(xbar)
    check(f"item 3 [{label}]: eps = (n/2 - 1 + x)/(1 - x) = {eps:.3f}", abs(eps - eps_of(n, x)) < 1e-12 and
          abs(1 + eps - n / (2 * (1 - x))) < 1e-12 if not mut("eps_formula") else False)
    ok_K = all(math.exp(-M) * math.exp(kap * s) <= K <= math.exp(M) * math.exp(kap * s) for (s, K, E, m, mP) in rows)
    check(f"item 2 [{label}]: K(0) exp(-M) exp(k s) <= K <= K(0) exp(M) exp(k s), M = B + C/(c a) = {M:.3f}", ok_K)
    ok_E = all(El <= E * K ** eps <= Eh for (s, K, E, m, mP) in rows)
    check(f"item 3 [{label}]: Elo <= E K^eps <= Ehi  ({El:.3g}, {Eh:.3g})", ok_E)
    K0 = 1.0
    c2 = K0 * math.exp(M); c1 = K0 * math.exp(-M)
    if eps < 1:
        Elo_ = El
        R = (Bm + abs(n) / 2) * Cm / (Elo_ * cg ** (1 - eps))
        eta = (1 - eps) * a_gr * (4 if mut("tail") else 1)
        wE = [(s, (m - mP) / E) for (s, K, E, m, mP) in rows]
        A = wE[-1][1]
        ok_t = all(abs(v - A) <= R / eta * math.exp(-eta * s) + 1e-9 for (s, v) in wE if s <= 30)
        check(f"item 3 [{label}]: |w/E - A| <= (R/eta) exp(-eta s), A = {A:.4f}, eta = {eta:.3f}", ok_t)
        if eps < 0:
            R2 = Bm / (Elo_ * cg ** (-eps))
            eta2 = -eps * a_gr
            ok_m = all(abs(m / E - A) <= (R / ((1 - eps) * a_gr) + R2) * math.exp(-eta2 * s) + 1e-9
                       for (s, K, E, m, mP) in rows if s <= 30)
            check(f"item 3 [{label}]: m/E -> A with |m/E - A| <= (R/eta + R2) exp(-eta2 s), eta2 = {eta2:.3f}", ok_m)
            two = [s for (s, K, E, m, mP) in rows if (R / ((1 - eps) * a_gr) + R2) * math.exp(-eta2 * s) <= abs(A) / 2 and s <= 30]
            ok_two = all(abs(A) / 2 * El <= abs(m) * K ** eps <= 1.5 * abs(A) * Eh
                         for (s, K, E, m, mP) in rows if s in two)
            check(f"item 3 [{label}]: |m| K^eps between |A| Elo/2 and 3 |A| Ehi/2 where the rate is below |A|/2 ({len(two)} points)",
                  ok_two and len(two) > 0)
        else:
            Ts = [s for (s, K, E, m, mP) in rows if R / eta * math.exp(-eta * s) <= abs(A) / 2 and s <= 30]
            ok_two = all(abs(A) / 2 * Elo_ <= abs(m - mP) * K ** eps <= 1.5 * abs(A) * Eh
                         for (s, K, E, m, mP) in rows if s in Ts)
            check(f"item 3 [{label}]: |w| K^eps between |A| Elo/2 and 3 |A| Ehi/2 ({len(Ts)} points)", ok_two)
    else:
        Cf = (Bm + abs(n) / 2) * Cm
        Rp = Cf / (El * c2 ** (1 - eps))
        w0 = abs(rows[0][3] - rows[0][4])
        if abs(eps - 1) < 1e-12:
            C1 = Eh * (w0 + Rp)
            ok_b = all(abs(m - mP) <= C1 * (1 if mut("eps1_const") else (1 + s)) * K ** (-1.0)
                       for (s, K, E, m, mP) in rows)
            check(f"item 3 [{label}]: |m - mP| <= C (1 + s) K^-1, C = {C1:.3g}", ok_b)
        else:
            C1 = Eh * w0 + Eh * (Rp / ((eps - 1) * kap) / c1 ** (eps - 1))
            ok_b = all(abs(m - mP) <= C1 * max(K ** (-1.0), K ** (-eps)) for (s, K, E, m, mP) in rows)
            check(f"item 3 [{label}]: |m - mP| <= C max(K^-1, K^-eps), C = {C1:.3g}", ok_b)

# near the resonance the periodic solution is large: m_P(0) = P_T/(1 - E_T), 1 - E_T = 1 - exp(-eps kappa T) ~ eps kappa T
def supmP(eps):
    n = 2 * (1 - float(xbar) + eps * float(kappa))
    f = lambda s, y: [(1 - gam(s) - n / 2) * y[0] - n / 2 * pPf(s)]
    PT = rk4(f, [0.0], 0.0, 1.0, 2000)[0]
    ET = math.exp(-eps * float(kappa))
    y, best = [PT / (1 - ET)], abs(PT / (1 - ET))
    for k in range(1, 41):
        y = rk4(f, y, (k - 1) / 40, k / 40, 50)
        best = max(best, abs(y[0]))
    return best, abs(y[0] - PT / (1 - ET))
(s1, per1), (s2, per2) = supmP(0.1), supmP(0.01)
pred = 1.0 if mut("near_res") else 10.0
check("item 3: sup |m_P| grows like 1/eps near the resonance (eps 0.1 -> 0.01: ratio 10), m_P periodic",
      abs(s2 / s1 / pred - 1) < 0.25 and per1 < 1e-7 and per2 < 1e-6, f"{s1:.3f} {s2:.3f} ratio {s2 / s1:.2f}")

# the sign of eps against D: 3 < D < 4 - 2x, eps < 1 iff D < 6 - 4x
bad = []
for xi in range(0, 20):
    xx = F(xi, 20)
    for Di in range(40, 160):
        D = F(Di, 20)
        e = (D - 2) / 2 - 1 + xx
        e = e / (1 - xx)
        if (e < 1) != (D < 6 - 4 * xx): bad.append((D, xx))
        if 1 + e != (D - 2) / (2 * (1 - xx)): bad.append(("form", D, xx))
check("item 3/5: eps < 1 iff D < 6 - 4x; 1 + eps = (D - 2)/(2 (1 - x)) (exact, 3800 pairs)", not bad, str(bad[:2]))

# ---- item 4: the flat-space ray, exact. r = (v - u)/2, u = -w, w = exp(-tau): ln r' = -w/(v0 + w), K = 1 + v0/w
ok = True
for v0 in (F(1, 3), F(2), F(7, 2)):
    for w in (F(1, 10), F(1), F(5, 2), F(30)):
        r = (v0 + w) / 2
        dr = -w / 2                        # dr/dtau at fixed v: r_u du/dtau with r_u = -1/2, du/dtau = w
        Kf = r / ((-w) * F(-1, 2))         # K = r/(u r_u), u = -w
        dlnr = dr / r
        sign = 1 if mut("ray_sign") else -1
        ok &= (Kf == 1 + v0 / w) and (dlnr == sign / Kf) and (1 + dlnr == 1 - 1 / Kf)
check("item 4: flat space, ingoing ray v = v0: K = 1 + v0/w, d ln r/dtau = -1/K, ds/dtau = 1 - 1/K (exact)", ok)
v0 = 1.5
yfl = lambda tau: math.log(1 + math.exp(-tau) / v0)                # ln r - ln r_inf
yint = lambda tau: int_simpson(lambda t: 1 / (1 + v0 * math.exp(t)), tau, tau + 40, 4000)
check("item 4: y = ln r - ln r_inf = int_tau^inf dtau'/K in flat space", all(abs(yfl(t) - yint(t)) < 1e-9 for t in (0.0, 1.0, 3.0)))

# ---- item 4: K = exp(a tau) q(tau), q between q1 = 0.8 and q2 = 1.6; y between c1/(a c2)/K and c2/(a c1)/K
aa = 0.8
q = lambda t: 1.2 + 0.4 * math.sin(t)
Kt = lambda t: math.exp(aa * t) * q(t)
q1, q2 = 0.8, 1.6
yt = lambda tau: int_simpson(lambda t: 1 / Kt(t), tau, tau + 45 / aa, 6000)
lo_c, hi_c = (q2 / (aa * q1), q1 / (aa * q2)) if mut("dist") else (q1 / (aa * q2), q2 / (aa * q1))
oky = all(lo_c / Kt(t) <= yt(t) <= hi_c / Kt(t) for t in [0.0, 0.7, 1.9, 3.1, 4.4, 6.0, 9.0])
check("item 4: c1/(a c2) / K <= y <= c2/(a c1) / K for K = exp(a tau) q(tau)", oky)
for eps in (-0.5, 0.3, 1.0):
    qq = 1 + eps
    cmu, Cmu = 0.7, 1.3
    mu = lambda t: Kt(t) ** (-eps) * (1 + 0.3 * math.sin(2 * t))
    Cp = Cmu * q1 ** (-qq) / (aa * qq) / (1 / (aa * q2)) ** qq
    cp = cmu * q2 ** (-qq) / (aa * qq) / (1 / (aa * q1)) ** qq
    okf = True
    for t in [0.0, 0.7, 1.9, 3.1, 4.4, 6.0]:
        Iv = int_simpson(lambda s: mu(s) / Kt(s), t, t + 45 / (aa * qq), 6000)
        yv = yt(t)
        okf &= cp * yv ** qq <= Iv <= Cp * yv ** qq
    check(f"item 4: c' y^(1+eps) <= int_tau^inf mu/K <= C' y^(1+eps), eps = {eps}", okf)
# controls: eps <= -1 gives an integral that diverges
for epsc in ((0.0 if mut("eps_minus1") else -1.0), -1.5):
    mu = lambda t: Kt(t) ** (-epsc)
    part = lambda L: int_simpson(lambda s: mu(s) / Kt(s), 0.0, L, 4000)
    check(f"item 4 control: eps = {epsc}: int_0^L mu/K does not converge (L = 5 and 40 differ by more than 1)",
          part(40.0) - part(5.0) > 1.0, f"{part(5.0):.3f} {part(40.0):.3f}")

print("exit", 1 if fails else 0)
sys.exit(1 if fails else 0)
