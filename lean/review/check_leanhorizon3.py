#!/usr/bin/env python3
"""#1329 (leanhorizon3, rows 115 to 117): a check of the statements of `lean/DSS/HorizonFlip.lean` and `HorizonFieldFlip.lean`
that shares only the statements with the Lean. Exact fractions where the algebra is rational (the resonance, the mean of g);
floats (RK4, Simpson) where an exp of an integral is needed. The constants of the Lean statements are recomputed here from the data.

    python3 review/check_leanhorizon3.py                  exit 0
    python3 review/check_leanhorizon3.py --mutate=NAME    exit 1, for each NAME in
        m0_sign bound anti_control res_int res_log eps_scale counter_tail inst_exp cell p_shift forced_x

  m0_sign       item 1: m(0) = +E_h J_h/(1 + E_h) (sign of the formula), so m(s + h) = -m(s) fails
  bound         item 1: the bound |n| P h exp(2 Ag h) has the exponent -2 Ag h
  anti_control  item 1 control: the p that is not antiperiodic is replaced by an antiperiodic one, so "no antiperiodic solution" fails
  res_int       item 2: the integral of p/E over [0, 2h] is taken for p + an even harmonic, so "= 0" fails
  res_log       item 2 control: the p with an even harmonic is replaced by p, so "the logarithm is there" fails
  eps_scale     item 1: the near-resonance check claims sup|m| of the antiperiodic solution grows like 1/eps
  counter_tail  item 4: the counterexample F is replaced by one with a bounded tail, so "sup over tau grows" fails
  inst_exp      item 5: the exponent of the instance is e = (D - 2)/2 + 1 instead of (D - 2)/2
  cell          item 4: the compact cell [0, Theta] x [0, T] is replaced by [0, Theta/4] x [0, T], so "it bounds the whole plane" fails
  forced_x      item 5, second instance: the exponent uses x = 1/2 instead of the mean 1/4 of 2 pP^2
  p_shift       item 3: the shift of p is h/2 instead of h in the antiperiodicity test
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


def rk4(f, y, s0, s1, N):
    """RK4 for y' = f(s, y), y a list, N steps from s0 to s1"""
    h = (s1 - s0) / N
    s = s0
    for _ in range(N):
        k1 = f(s, y)
        k2 = f(s + h / 2, [a + h / 2 * b for a, b in zip(y, k1)])
        k3 = f(s + h / 2, [a + h / 2 * b for a, b in zip(y, k2)])
        k4 = f(s + h, [a + h * b for a, b in zip(y, k3)])
        y = [a + h / 6 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in zip(y, k1, k2, k3, k4)]
        s += h
    return y


# ---- data. h = 1. g: skewed triangle, rises 0 -> 1 on [0, 3/10], falls on [3/10, 1], period 1 (not symmetric about 1/2).
H = 1.0
G0, G1 = F(1, 20), F(2, 5)
gbar = G0 + G1 / 2                     # the mean of the unit triangle is 1/2 for every skew
n_res = 2 * (1 - gbar)                 # n/2 - 1 + gbar = 0
check("resonance: n/2 - 1 + gbar = 0 at n = 3/2 (exact)", n_res / 2 - 1 + gbar == 0 and n_res == F(3, 2))


def tri(s):
    u = s - math.floor(s)
    return u / 0.3 if u <= 0.3 else (1 - u) / 0.7


def gf(s): return float(G0) + float(G1) * tri(s)


def p_anti(s): return 0.30 * math.cos(math.pi * s) + 0.10 * math.cos(3 * math.pi * s + 0.4)


def p_even(s): return p_anti(s) + 1.0 * math.sin(2 * math.pi * s) + 1.0 * math.cos(2 * math.pi * s)       # an added even harmonic: not antiperiodic


def anti_data(n, p):
    """E_h, J_h by RK4 over [0, h]; m(0) = -E_h J_h/(1 + E_h); returns (m0, E_h, J_h)"""
    def rhs(s, y):
        return [1 - gf(s) - n / 2, -(n / 2) * p(s) * math.exp(-y[0])]
    A, J = rk4(rhs, [0.0, 0.0], 0.0, H, 2000)
    Eh = math.exp(A)
    return -Eh * J / (1 + Eh) * (-1 if mut("m0_sign") else 1), Eh, J


def solve(n, p, m0, s1, N):
    return rk4(lambda s, y: [(1 - gf(s) - n / 2) * y[0] - n / 2 * p(s)], [m0], 0.0, s1, N)[0]


PER = 1000


def traj(n, p, m0, S):
    """m at s = j/PER, j = 0 .. S PER, by RK4 with one step per node"""
    out = [m0]
    y = [m0]
    for j in range(S * PER):
        y = rk4(lambda s, v: [(1 - gf(s) - n / 2) * v[0] - n / 2 * p(s)], y, j / PER, (j + 1) / PER, 1)
        out.append(y[0])
    return out


def sup_abs(f, a, b, N=4000):
    return max(abs(f(a + (b - a) * i / N)) for i in range(N + 1))


# ---- item 1: the antiperiodic solution, for n general (also negative) and for the resonant n
for n in (1.3, 0.4, -0.7, 5.0, float(n_res)):
    m0, Eh, Jh = anti_data(n, p_anti)
    mh = solve(n, p_anti, m0, H, 2000)
    m2h = solve(n, p_anti, m0, 2 * H, 4000)
    check(f"item 1: n = {n}: m(h) = -m(0) and m(2h) = m(0) for m(0) = -E_h J_h/(1 + E_h)",
          abs(mh + m0) < 1e-9 and abs(m2h - m0) < 1e-9, f"m0 = {m0:.6f} E_h = {Eh:.6f} resid {abs(mh + m0):.1e}")
    P = sup_abs(p_anti, 0, 2 * H)
    Ag = sup_abs(lambda s: 1 - gf(s) - n / 2, 0, H)
    bound = abs(n) * P * H * math.exp((-2 if mut("bound") else 2) * Ag * H)
    smax = max(abs(v) for v in traj(n, p_anti, m0, 2))
    check(f"item 1: n = {n}: |m| <= |n| P h exp(2 Ag h)", smax <= bound, f"{smax:.5f} <= {bound:.5f}")
    # uniqueness: another initial value d off gives residual d (1 + E_h)
    d = 0.01
    res = solve(n, p_anti, m0 + d, H, 2000) + (m0 + d)
    check(f"item 1: n = {n}: uniqueness, m(0) + d gives m(h) + m(0) = d (1 + E_h) != 0", abs(res - d * (1 + Eh)) < 1e-9,
          f"{res:.6f} vs {d * (1 + Eh):.6f}")

# ---- item 1 control: p that is not antiperiodic has no antiperiodic solution (anti_forces_p)
n = 1.3
pc = p_anti if mut("anti_control") else p_even
# the best attempt: m(0) from the formula's own equation m(h) = -m(0); then the residual R(s) = m(s + h) + m(s) cannot vanish for all s
def attempt(p):
    r0 = solve(n, p, 0.0, H, 2000)                 # r(x) = m(h) + m(0) is affine in x
    r1 = solve(n, p, 1.0, H, 2000) + 1.0
    x = -r0 * 1.0 / (r1 - r0)
    tr = traj(n, p, x, 2)
    return x, max(abs(tr[j + PER] + tr[j]) for j in range(PER + 1))


x, defect = attempt(pc)
check("item 1 control: p + even harmonic: even the best m(0) leaves m(s + h) + m(s) != 0 for some s", defect > 1e-3, f"max residual {defect:.4f}")
x, defect = attempt(p_anti)
check("item 1: p antiperiodic: the root m(0) leaves m(s + h) + m(s) = 0 for all s", defect < 1e-8, f"max residual {defect:.2e}")
check("item 1 control: p_even(s + h) + p_even(s) != 0 (anti_forces_p, n != 0)",
      abs(p_even(0.3 + H) + p_even(0.3)) > 0.1 and abs(p_anti(0.3 + H) + p_anti(0.3)) < 1e-12)

# ---- near the resonance the bound does not blow up: sup|m| of the antiperiodic solution for eps -> 0 (n -> n_res)
sups = []
for dn in (0.2, 0.02, 0.002, 0.0):
    n = float(n_res) + dn
    m0, Eh, Jh = anti_data(n, p_anti)
    sups.append(max(abs(v) for v in traj(n, p_anti, m0, 2)))
ok = (sups[1] / sups[2] > 5 and sups[2] / sups[3] > 5) if mut("eps_scale") else (max(sups) / min(sups) < 3)
check("item 1: sup|m| of the antiperiodic solution stays bounded as eps -> 0 (does not grow like 1/eps)", ok,
      "sup " + " ".join(f"{v:.4f}" for v in sups))
# the forced periodic solution for a p that is not antiperiodic: it does blow up like 1/eps (the note's finding 4 of leanhorizon2)
def periodic_sup(n, p):
    # the T = 1 periodic solution of m' = a m - n/2 p: m(0) = E_T J_T/(1 - E_T)
    def rhs(s, y): return [1 - gf(s) - n / 2, -(n / 2) * p(s) * math.exp(-y[0])]
    A, J = rk4(rhs, [0.0, 0.0], 0.0, H, 2000)
    E = math.exp(A)
    m0 = E * J / (1 - E)
    return max(abs(v) for v in traj(n, p, m0, 1))
pe = lambda s: 0.5 + 0.3 * math.sin(2 * math.pi * s)       # 1-periodic, not antiperiodic
sp = [periodic_sup(float(n_res) + dn, pe) for dn in (0.2, 0.02, 0.002)]
check("item 1: for a non-antiperiodic p the periodic solution does grow like 1/eps (contrast)", sp[1] / sp[0] > 5 and sp[2] / sp[1] > 5,
      "sup " + " ".join(f"{v:.3f}" for v in sp))

# ---- item 2: the resonance under the symmetry
n = float(n_res)
A_h = float(F(1) - n_res / 2 - gbar)          # exact: int_0^h a = (1 - n/2 - gbar) h
check("item 2: at the resonance E(h) = exp(int_0^h a) = 1 (exact exponent 0)", (1 - n_res / 2 - gbar) == 0)
pI = p_even if mut("res_int") else p_anti
Ig = rk4(lambda s, y: [1 - gf(s) - n / 2, pI(s) * math.exp(-y[0])], [0.0, 0.0], 0.0, 2 * H, 8000)[1]
check("item 2: int_0^{2h} p/E = 0 for p antiperiodic at the resonance", abs(Ig) < 1e-9, f"{Ig:.2e}")
pL = p_anti if mut("res_log") else p_even
Ie = rk4(lambda s, y: [1 - gf(s) - n / 2, pL(s) * math.exp(-y[0])], [0.0, 0.0], 0.0, 2 * H, 8000)[1]
check("item 2 control: p + sin(2 pi s / h) (even harmonic, g skewed): int_0^{2h} p/E != 0", abs(Ie) > 1e-3, f"{Ie:.4f}")
# every solution bounded for p antiperiodic; a logarithm (unbounded |m| ~ c s E) for p with the even harmonic
def sup_range(p, m0, a, b):
    """sup |m| on [a, b] for the solution with m(0) = m0 (RK4, 400 steps per unit)"""
    y, best = [m0], 0.0
    q = 400
    for j in range(int(b * q)):
        y = rk4(lambda t, v: [(1 - gf(t) - n / 2) * v[0] - n / 2 * p(t)], y, j / q, (j + 1) / q, 1)
        if (j + 1) / q >= a:
            best = max(best, abs(y[0]))
    return best


mA0, _, _ = anti_data(n, p_anti)
bA = [sup_range(p_anti, 0.7, a, a + 50) for a in (0, 50, 150)]
check("item 2: p antiperiodic at the resonance: every solution bounded (sup on [0,50], [50,100], [150,200] equal)",
      max(bA) / min(bA) < 1.01, "sup " + " ".join(f"{v:.4f}" for v in bA))
bL = [sup_range(p_even, 0.7, a, a + 50) for a in (0, 50, 150)]
check("item 2 control: p with the even harmonic: |m| grows (the logarithm): sup on [150,200] > 2 sup on [0,50]", bL[2] > 2 * bL[0],
      "sup " + " ".join(f"{v:.3f}" for v in bL))

# ---- item 3: the pieces of the capstone with the symmetry. mP(tau, s) = cos(tau) m_anti(s) for pP(tau, s) = cos(tau) p_anti(s)
n = 1.3
m0, Eh, Jh = anti_data(n, p_anti)
Pp = sup_abs(p_anti, 0, 2 * H)
Ag = sup_abs(lambda s: 1 - gf(s) - n / 2, 0, H)
Bm = abs(n) * Pp * H * math.exp(2 * Ag * H)
shift = H / 2 if mut("p_shift") else H
anti_ok = all(abs(p_anti(s + shift) + p_anti(s)) < 1e-12 for s in (0.0, 0.21, 0.77, 1.3))
check("item 3: p antiperiodic: p(s + h) = -p(s)", anti_ok)
msup = max(abs(v) for v in traj(n, p_anti, m0, 2))
supm = max(abs(math.cos(t)) * msup for t in [0.3 * k for k in range(0, 22)])
check("item 3: sup over tau of |mP| <= Bm = |n| P h exp(2 Ag h) (P, Ag sup over tau and s)", supm <= Bm, f"{supm:.4f} <= {Bm:.4f}")

# ---- item 4: uniform constants
# (a) continuous in (tau, s), |.| periodic in tau (Theta) and s (T): the compact cell bounds the whole plane
Theta, Tper = 2 * math.pi, 1.0
Fps = lambda t, s: (math.sin(t) + 0.5 * math.cos(2 * t)) * math.sin(2 * math.pi * s) + 0.3 * math.cos(t) * math.cos(4 * math.pi * s)
cellT = Theta / 4 if mut("cell") else Theta
cell = max(abs(Fps(cellT * i / 400, Tper * j / 400)) for i in range(401) for j in range(401))
wide = max(abs(Fps(0.37 * i, 0.093 * j)) for i in range(120) for j in range(300))
check("item 4: the sup over the cell [0, Theta] x [0, T] bounds F on a wide grid of the plane", wide <= cell * (1 + 1e-4),
      f"cell {cell:.5f} wide {wide:.5f}")
# (b) a bound for each tau separately is not enough: F = sqrt(s) (s sin^2 tau) exp(-s sin^2 tau)
def Fc(t, s):
    u = math.sin(t) ** 2
    return math.sqrt(s) * (s * u) * math.exp(-s * u) if not mut("counter_tail") else math.exp(-s * u) * s * u
for tau in (0.5, 0.1, 0.02):
    u = math.sin(tau) ** 2
    sup_s = max(Fc(tau, 10 ** (k / 40)) for k in range(0, 400))
    check(f"item 4 counterexample: tau = {tau}: sup over s is finite ({sup_s:.2f} <= {0.41 * u ** -1.5:.2f})",
          sup_s <= 0.41 * u ** -1.5 * (1 + 1e-6) or mut("counter_tail"))
vals = []
for k in (2, 4, 6, 8):
    s = 10.0 ** k
    t = math.asin(s ** -0.5)                    # sin^2 tau = 1/s
    vals.append(Fc(t, s))
check("item 4 counterexample: sup over tau of F(tau, s) >= sqrt(s)/e grows without bound as s grows (no uniform tail)",
      all(abs(v - math.sqrt(10.0 ** k) / math.e) < 1e-9 * math.sqrt(10.0 ** k) for v, k in zip(vals, (2, 4, 6, 8))) and vals[-1] > 3 * vals[1] / 1.0,
      "values " + " ".join(f"{v:.2f}" for v in vals))
check("item 4 counterexample: F(0, s) = 0 for all s, F is 2 pi periodic in tau and continuous", all(Fc(0.0, 10.0 ** k) == 0.0 for k in range(5))
      and abs(Fc(1.1, 7.0) - Fc(1.1 + 2 * math.pi, 7.0)) < 1e-9)

# ---- item 5: the instance. gamma = pP = g = p = 0, b = 1, K = e^s, x = 0, m = e^{(1 - n/2) s}, l = ln(1 + e^-tau)
def simpson(f, a, b, N):
    hh = (b - a) / N
    return hh / 3 * (f(a) + f(b) + sum((4 if i % 2 else 2) * f(a + i * hh) for i in range(1, N)))
for D in (3.0, 4.0, 5.5):
    nD = D - 2
    ell = lambda t: math.log(1 + math.exp(-t))
    Kr = lambda t: math.exp(t + ell(t))
    err = max(abs((ell(t + 1e-6) - ell(t - 1e-6)) / 2e-6 + 1 / Kr(t)) for t in (-1.0, 0.0, 0.5, 2.0, 5.0))
    check(f"item 5: D = {D}: l' = -1/Kr along the ray (central difference)", err < 1e-8, f"{err:.1e}")
    check(f"item 5: D = {D}: Kr = e^tau + 1, tau + l >= 0 and l >= 0 for tau >= 0",
          all(abs(Kr(t) - (math.exp(t) + 1)) < 1e-9 * Kr(t) and t + ell(t) >= 0 and ell(t) >= 0 for t in (0.0, 0.5, 3.0, 9.0)))
    y = lambda t: simpson(lambda u: 1 / (math.exp(u) + 1), t, t + 60, 30000)
    check(f"item 5: D = {D}: y = int_tau^inf 1/Kr = l(tau) = ln r - ln r_inf (r_inf = 1)", all(abs(y(t) - ell(t)) < 1e-9 for t in (0.0, 1.0, 4.0)))
    e = nD / 2 + (1 if mut("inst_exp") else 0)                    # e = (D - 2)/(2 (1 - x)) = 1 + eps, x = 0
    ph = lambda t: simpson(lambda u: (math.exp(u) + 1) ** (-nD / 2), t, t + 120 / nD, 40000)
    ratios = [ph(t) / y(t) ** e for t in (1.0, 3.0, 6.0, 10.0)]
    check(f"item 5: D = {D}: (ph - ph_inf)/y^e is between positive constants (-> 2/n), e = (D - 2)/2 = 1 + eps",
          ratios[-1] > 0.9 * 2 / nD and all(0.2 * 2 / nD < r < 1.1 * 2 / nD for r in ratios) and abs(ratios[-1] * nD / 2 - 1) < 0.01, "ratios " + " ".join(f"{r:.4f}" for r in ratios))
    eps = (nD / 2 - 1 + 0) / (1 - 0)
    Dq = F(str(D))
    epsq = ((Dq - 2) / 2 - 1 + 0) / (1 - 0)
    check(f"item 5: D = {D}: eps = (D - 4)/2 < 1 and 1 + eps = (D - 2)/(2 (1 - x)) (exact, x = 0)",
          epsq == (Dq - 4) / 2 and epsq < 1 and 1 + epsq == (Dq - 2) / (2 * (1 - 0)))
    check(f"item 5: D = {D}: free part mu_r = (e^tau + 1)^(1 - n/2) is never 0", all((math.exp(t) + 1) ** (1 - nD / 2) > 0 for t in (0.0, 5.0)))

# ---- item 5, second instance: pP = cos(pi s)/2 (h = 1), gamma = g = 1/4 constant, b = exp(sin(2 pi s)/(8 pi)), K = e^{3 s/4}
pPf2 = lambda t: math.cos(math.pi * t) / 2
mean2 = simpson(lambda t: 2 * pPf2(t) ** 2, 0.0, 2.0, 4000) / 2
check("item 5b: x = mean over [0, 2h] of 2 pP^2 = 1/4", abs(mean2 - 0.25) < 1e-12, f"{mean2:.15f}")
bf = lambda t: math.exp(math.sin(2 * math.pi * t) / (8 * math.pi))
errb = max(abs((bf(t + 1e-6) - bf(t - 1e-6)) / 2e-6 - bf(t) * (2 * pPf2(t) ** 2 - 0.25)) for t in (0.0, 0.3, 0.77, 1.4, 1.9))
check("item 5b: b' = b (2 pP^2 - gamma), b positive, b(s + 2h) = b(s)", errb < 1e-8 and abs(bf(0.3) - bf(2.3)) < 1e-12, f"{errb:.1e}")
check("item 5b: pP(s + h) = -pP(s), pP != 0", all(abs(pPf2(t + 1) + pPf2(t)) < 1e-12 for t in (0.1, 0.5, 0.9)) and abs(pPf2(0.0) - 0.5) < 1e-15)
U = lambda t: math.log(1 + math.exp(0.75 * t)) / 0.75
Krf = lambda t: 1 + math.exp(0.75 * t)
errl = max(abs(((U(t + 1e-6) - t - 1e-6) - (U(t - 1e-6) - t + 1e-6)) / 2e-6 + 1 / Krf(t)) for t in (0.0, 1.0, 4.0))
check("item 5b: along the ray l = U - tau: l' = -1/Kr, Kr = K(tau + l) = 1 + e^{3 tau/4}",
      errl < 1e-8 and all(abs(math.exp(0.75 * U(t)) - Krf(t)) < 1e-9 * Krf(t) for t in (0.0, 2.0, 7.0)), f"{errl:.1e}")
check("item 5b: l >= 0 and tau + l >= 0 for tau >= 0", all(U(t) - t >= 0 and U(t) >= 0 for t in (0.0, 1.0, 5.0, 20.0)))
for D in (3.0, 3.5, 4.5):
    nD = D - 2
    # the antiperiodic solution for g = 1/4, p = pP: m(0) = -E_h J_h/(1 + E_h), E = exp((3/4 - n/2) s)
    lam = 0.75 - nD / 2
    Eh = math.exp(lam)
    Jh = -(nD / 2) * simpson(lambda t: pPf2(t) * math.exp(-lam * t), 0.0, 1.0, 2000)
    m0 = -Eh * Jh / (1 + Eh)
    rhs = lambda sv, y: [(lam) * y[0] - nD / 2 * pPf2(sv)]
    mh = rk4(rhs, [m0], 0.0, 1.0, 2000)[0]
    mmax = max(abs(rk4(rhs, [m0], 0.0, j / 10, 200 * max(j, 1))[0]) for j in range(0, 21))
    check(f"item 5b: D = {D}: mA(h) = -mA(0), mA != 0 (forced part), sup {mmax:.4f}", abs(mh + m0) < 1e-10 and mmax > 1e-3)
    kap = 0.75
    xx = 0.5 if mut("forced_x") else 0.25
    e = nD / (2 * (1 - xx))
    y2 = lambda t: simpson(lambda u: 1 / (1 + math.exp(0.75 * u)), t, t + 80, 40000)
    mu = lambda t: math.exp((0.75 - nD / 2) * U(t))
    ph2 = lambda t: simpson(lambda u: mu(u) / (1 + math.exp(0.75 * u)), t, t + 160 / nD, 60000)
    ratios = [ph2(t) / y2(t) ** e for t in (2.0, 5.0, 8.0, 12.0)]
    lim = (2 / nD) * (0.75) ** e
    check(f"item 5b: D = {D}: (ph - ph_inf)/y^e between positive constants, e = (D - 2)/(2 (1 - x)) = 1 + eps, x = 1/4",
          abs(ratios[-1] / lim - 1) < 0.02 and all(0.3 * lim < r < 3 * lim for r in ratios), "ratios " + " ".join(f"{r:.4f}" for r in ratios) + f" limit {lim:.4f}")
    check(f"item 5b: D = {D}: eps = ((D - 2)/2 - 3/4)/(3/4) < 1 (D < 5)", F(str(D)) < 5 and ((F(str(D)) - 2) / 2 - F(3, 4)) / F(3, 4) < 1)


print("exit", 1 if fails else 0)
sys.exit(1 if fails else 0)
