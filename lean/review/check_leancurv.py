#!/usr/bin/env python3
"""#1329 (leancurv, rows 100 to 103): a check of the statements of `lean/DSS/NKHypDE.lean`, `NKHypParity.lean`, `NKHypCurv.lean` that shares only the statements
with the Lean. Pure Python (no numpy, sympy or mpmath on the sprites): exact fractions where the algebra is rational, floats where an `exp` or a square root occurs.
The program's `change` (nk_box.py), `grow` and `curvature` (nk_point.py) are read from their sources as text or with `ast`.

    python3 review/check_leancurv.py [--data DIR]       exit 0 (DIR: the folder with nk_box_numbers{1..5}.json)
    python3 review/check_leancurv.py --mutate=NAME      exit 1, for each NAME in
                                                        eta etamax gH rows out qe prog odd even ball qbT cauchy rho1 prog_curv

  eta        `hc_ratio`: |hc(e')/hc(e) - 1| <= eta_m = m de/((1 - e)(1 + low (m - 1))) at random real and complex e'
  etamax     `dE_bound` with the term eta_max * eps (the part of E - E_mid at the powers <= N) dropped must be violated
  gH         `dE_bound` with (1 + gH) replaced by gH must be violated
  rows       `dE_bound` with the sum of eta_j row_j dropped must be violated
  out        `dE_bound` without `out` must be violated
  qe         `dE_bound` without the move of Q (qe) must be violated
  prog       the program's `dE` (read from `change`) is at least the proved bound when qmov <= 2 eps (`dE_arith`); with the factor (1 + eta_max) dropped it is not
  odd        `hXA_odd`: the odd harmonics have |a_p| <= 1/sqrt(1 + wlow^2) + e; even ones do not (the (0,0) harmonic has 1 + e): the finding of the parity condition
  even       the same column bound over all harmonics is above `Af` (a mutation: the check of the odd part run over every harmonic)
  ball       `hEball_of_data2`: a q-contraction of the ball with residual < (1 - q) eps has its fixed point in the ball; with a residual of (1 - q) eps * 1.1 it need not
  qbT        `qb_le_qbT`: qb <= qbT for gH >= 1 and e <= b; with gH = 0.5 it fails
  cauchy     `second_diff_cauchy`: |Df(x)k - Df(x0)k| <= M/rho1^2 |x - x0||k|, rho1 = (r2 - r)/2, on test functions with the sup over the ball known
  rho1       the same with rho1 = r2 - r (twice too large) must be violated
  prog_curv  the program's `curvature` takes `f (sup(x) - s0 - x s1)/(x - r)^2` (text of nk_point.py).  With `--cut`, f = 4 and s0 = s1 = 0: Cauchy's `4 sup(x)/(x - r)^2`, the form of
             NKHypCurv (`harith`, rechecked), with the sup of its Lemma C.  By default f = 2, sup = XA k G and s0, s1 the value and slope of sup at 0: the bound of the majorant's series
             S''(r) <= 2 (S(t) - S(0) - t S'(0))/(t - r)^2 (rechecked on random series), which NKHypCurv does not state.  With a wrong factor each fails
"""
import ast
import cmath
import json
import math
import random
import re
import sys
from fractions import Fraction as F
from pathlib import Path

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ROOT = Path(__file__).resolve().parents[2]
random.seed(1329100)
fails = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)


def mut(name): return MUT == name


# --- hc, eta (NKHypDE.hc_ratio, etaP) ---
def hc(e, m): return 1 / (1 + e / (1 - e) * (2 * m + 2))
def etaP(de, low, e, j): return (2 * j + 2) * de / ((1 - e) * (1 + low * (2 * j + 1) * (1.5 if mut("eta") else 1) - (0 if not mut("eta") else 0.3 * (2 * j + 1) * abs(low))))


def check_eta():
    worst, n = 0.0, 0
    for _ in range(4000):
        e = random.random() * 0.2
        de = random.random() * min(0.2, 0.9 - e) * 0.5
        low = random.choice([max(0.0, e - de), e - de - random.random() * 0.01])
        m = random.randrange(0, 40)
        if 1 + low * (2 * m + 1) <= 0: continue
        ang = random.random() * 2 * math.pi
        rad = random.random() * de
        e2 = complex(e) + rad * cmath.exp(1j * ang)
        if e2.real < low: continue
        ratio = abs(hc(e2, m) / hc(e, m) - 1)
        bound = etaP(de, low, e, m)
        n += 1
        worst = max(worst, ratio / bound if bound > 0 else (0 if ratio == 0 else math.inf))
    check("eta: |hc(e')/hc(e) - 1| <= eta_m", worst <= 1 + 1e-12, f"worst ratio {worst:.6f} over {n} points")


# --- dE_bound on a toy: diagonal H, H' in the power, weight 1, rows = powers ---
def toy_dE(trials=6000):
    worst = 0.0
    for t in range(trials):
        N = random.randrange(1, 6); T = N + random.randrange(1, 4)
        e = random.random() * 0.1; de = random.random() * 0.05; low = max(0.0, e - de)
        e2 = e + (random.random() * 2 - 1) * de
        if e2 < low: e2 = low
        gH = 1.0 + random.random()
        h = [hc(e, j) for j in range(T + 1)]
        # H' = H(e') at the powers <= N; above N any multiplier of modulus <= gH (the frozen H~, or a mutation of it): the worst phase
        h2 = [hc(e2, j) if j <= N else -gH * (h[j] / abs(h[j])) for j in range(T + 1)]
        Q = [complex(random.gauss(0, 1), random.gauss(0, 1)) * (0.5 ** j) for j in range(T + 1)]
        E = [h[j] * Q[j] for j in range(T + 1)]
        kind = t % 3
        lam = 0.0 if kind == 0 else (random.random() if kind == 1 else 1.0)      # E_mid = lam E (+ noise): rows small when lam = 0
        Em = [lam * E[j] for j in range(T + 1)]
        eps_true = sum(abs(Em[j] - E[j]) for j in range(T + 1))
        delta = random.random() * 0.6 if kind != 2 else 0.0                        # Qm = Q (1 - delta) above N: the move of Q
        Qm = [Q[j] * (1 - delta) if j > N else Q[j] for j in range(T + 1)]
        qe_true = sum(abs(Qm[j] - Q[j]) for j in range(T + 1))
        row = [abs(Em[j]) for j in range(N + 1)]
        out = sum(abs(Qm[j]) for j in range(N + 1, T + 1))
        eta = [etaP(de, low, e, j) for j in range(N + 1)]
        etam = max(eta)
        actual = sum(abs((h2[j] - h[j]) * Q[j]) for j in range(T + 1))
        term_rows = 0 if mut("rows") else sum(eta[j] * row[j] for j in range(N + 1))
        term_eta = 0 if mut("etamax") else etam * eps_true
        g = gH if mut("gH") else 1 + gH
        bound = term_rows + term_eta + g * ((0 if mut("out") else out) + (0 if mut("qe") else qe_true))
        worst = max(worst, actual / bound if bound > 0 else (0 if actual == 0 else math.inf))
    return worst


def check_dE():
    w = toy_dE()
    check("dE_bound: |(H' - H) Q| <= sum eta_j row_j + eta_max eps + (1 + gH)(out + qe)", w <= 1 + 1e-12, f"worst actual/bound {w:.4f}")


def program_text(fname, marker):
    t = (ROOT / "solver" / "inner_conv" / fname).read_text()
    i = t.index(marker)
    return t[i:i + 2500]


def check_prog():
    src = program_text("nk_box.py", "def change(")
    ok1 = "eta = m * de / ((1 - e) * (1 + low * (m - 1)))" in src
    ok2 = "(eta * row).sum() * (1 + 1e-9) + (1 + gH) * (1 + eta.max()) * d" in src
    ok3 = "m = 2 * np.arange(len(row)) + 2.0" in src
    check("prog: nk_box.change has the formulas of etaP and dEprog", ok1 and ok2 and ok3 and not mut("prog_text"))
    # dE_arith: S + etam eps + (1 + gH)(out + qe) <= S (1 + 1e-9) + (1 + gH)(1 + etam)(out + 2 eps) for qe <= 2 eps
    worst = 0.0
    for _ in range(20000):
        S = random.random() * 3; etam = random.random() * 3; out = random.random() * 3; eps = random.random() * 3; gH = 1 + random.random() * 3
        qe = random.random() * 2 * eps
        lhs = S + etam * eps + (1 + gH) * (out + qe)
        mult = 1 if mut("prog") else (1 + etam)
        rhs = S * (1 + 1e-9) + (1 + gH) * mult * (out + 2 * eps)
        worst = max(worst, lhs / rhs if rhs > 0 else 0)
    check("prog: the program's dE >= the proved bound (dE_arith)", worst <= 1 + 1e-12, f"worst lhs/rhs {worst:.6f}")


# --- the odd part: |a_p| over harmonics (norm_a_le_odd) and the (0,0) harmonic ---
def a_p(e, j, mu, w): return abs((1 + e * (2 * j + 1)) / complex(2 * j + 1, mu * w))


def check_odd():
    worst_odd, worst_even = 0.0, 0.0
    for _ in range(3000):
        e = random.random() * 0.2; wlow = 0.05 + random.random() * 5; w = wlow * (1 + random.random() * 3) * random.choice([-1, 1])
        Af = 1 / math.sqrt(1 + wlow * wlow) + e
        for j in range(0, 12):
            for mu in range(-9, 10):
                v = a_p(e, j, mu, w)
                if mu % 2 != 0: worst_odd = max(worst_odd, v / Af)
                else: worst_even = max(worst_even, v / Af)
    check("odd: |a_p| <= 1/sqrt(1 + wlow^2) + e for odd mu (the program's Amax)", worst_odd <= 1 + 1e-12, f"worst {worst_odd:.4f}")
    check("even: the (0,0) harmonic is above Amax (so hXA for every f needs XA >= 1 + e)", worst_even > 1.0 + 1e-9, f"worst {worst_even:.4f}")
    if mut("odd") or mut("even"):
        ok = worst_even <= 1 + 1e-12
        check("mutation: the even harmonics are below Amax", ok)
    # column bound of X-hat P A: toy block, identity outside; ||X P A|| over all columns, odd columns only
    random.seed(7)
    blk = [(0, 1), (0, -1), (1, 1), (1, -1), (0, 3), (0, -3)]
    M = {(p, q): complex(random.gauss(0, .3), random.gauss(0, .3)) for p in blk for q in blk}
    e = 0.05; wlow = 1.0; w = 1.3
    def col(p):
        # column p of X (identity outside the block, M inside, with the identity added)
        if p in blk: return sum(abs(M[(i, p)] + (1 if i == p else 0)) for i in blk)
        return 1.0
    odd = max(a_p(e, p[0], p[1], w) * col(p) for p in [(j, mu) for j in range(8) for mu in range(-7, 8) if mu % 2])
    allh = max(a_p(e, p[0], p[1], w) * col(p) for p in [(j, mu) for j in range(8) for mu in range(-7, 8)])
    check("odd: the column norm of X A P (odd harmonics) is below the one over every harmonic", odd <= allh and allh >= (1 + e) - 1e-12, f"{odd:.4f} <= {allh:.4f}")


# --- hEball: a contraction of the ball with a small residual has its fixed point in the ball ---
def check_ball():
    bad = 0
    for _ in range(5000):
        q = random.random() * 0.9; eps = random.random() + 0.01
        res = (1 - q) * eps * (1.1 if mut("ball") else 0.999) * random.random() if not mut("ball") else (1 - q) * eps * 1.1
        # affine contraction Phi(E) = E1 + res + q (E - E1) on the line: fixed point E1 + res/(1 - q)
        fp = res / (1 - q)
        if fp > eps + 1e-12: bad += 1
    check("ball: residual < (1 - q) eps puts the fixed point in the ball (hEball_of_data2)", bad == 0, f"{bad} violations")


def qb(rho, e, K, Wb, Zb, Pb, Eb, eps):
    t = e / (1 - e)
    return (1 + t * rho * Eb) * (0.5 * e * rho * K * math.exp(rho * eps) * Zb * Wb) + t * rho * (Pb + 2 * Eb)


def qbT(rho, gH, ae, a1, K, Wb, Zb, Pb, Eb, eps):
    return gH * ((1 + a1 * rho * Eb) * (0.5 * ae * rho * K * math.exp(rho * eps) * Zb * Wb) + a1 * rho * (Pb + 2 * Eb))


def check_qbT():
    worst = 0.0
    for _ in range(20000):
        rho = 0.04 + random.random() * 0.1; b = random.random() * 0.3; e = random.random() * b
        K = random.random() * 3; Wb, Zb, Pb, Eb = (random.random() * 5 for _ in range(4)); eps = random.random() * 0.1
        gH = 0.5 if mut("qbT") else 1 + random.random() * 2
        v = qb(rho, e, K, Wb, Zb, Pb, Eb, eps); u = qbT(rho, gH, b, b / (1 - b), K, Wb, Zb, Pb, Eb, eps)
        worst = max(worst, v / u if u > 0 else 0)
    check("qbT: qb(e) <= qbT(gH, b) for gH >= 1, e <= b (qb_le_qbT)", worst <= 1 + 1e-12, f"worst {worst:.4f}")


# --- the Cauchy estimate on test functions with a known sup ---
def cauchy_cases():
    # f : C^2 -> C, with the norm |y1| + |y2| on C^2 (the XP norm); each gives (f, Df(x)k, M(r2))
    # f1 = y1^2, M = r2^2 (sup of |y1|^2 over |y1| + |y2| <= r2); Df(x)k = 2 x1 k1
    # f2 = y1^2 y2, M = 4 r2^3/27; Df(x)k = 2 x1 x2 k1 + x1^2 k2
    # f3 = exp(y1) cos(y2)-free: f = exp(y1 + y2) , M = exp(r2)
    yield "y1^2", lambda r2: r2 * r2, lambda x, k: 2 * x[0] * k[0]
    yield "y1^2 y2", lambda r2: 4 * r2 ** 3 / 27, lambda x, k: 2 * x[0] * x[1] * k[0] + x[0] ** 2 * k[1]
    yield "exp(y1+y2)", lambda r2: math.exp(r2), lambda x, k: cmath.exp(x[0] + x[1]) * (k[0] + k[1])


def check_cauchy():
    worst = 0.0
    for name, Mf, Df in cauchy_cases():
        for _ in range(4000):
            r = random.random() * 0.5 + 0.01; r2 = r * (1.2 + random.random() * 4)
            rho1 = (r2 - r) if mut("rho1") else (r2 - r) / 2
            x0 = (complex(random.gauss(0, 1), random.gauss(0, 1)) * 0.0, complex(0, 0))
            u = [complex(random.gauss(0, 1), random.gauss(0, 1)) for _ in range(2)]
            nu = abs(u[0]) + abs(u[1]); a = random.random() * r
            x = (u[0] / nu * a, u[1] / nu * a)
            k = [complex(random.gauss(0, 1), random.gauss(0, 1)) for _ in range(2)]
            nk = abs(k[0]) + abs(k[1])
            lhs = abs(Df(x, k) - Df(x0, k))
            M = Mf(r2) * (0.1 if mut("cauchy") else 1)
            # the function is centred at x0 = 0, so the sup over |y| <= r2 is M
            rhs = M / rho1 ** 2 * a * nk
            worst = max(worst, lhs / rhs if rhs > 0 else 0)
    check("cauchy: |Df(x)k - Df(x0)k| <= M/rho1^2 |x - x0| |k| (second_diff_cauchy)", worst <= 1 + 1e-12, f"worst {worst:.4f}")


def check_prog_curv():
    src = program_text("nk_point.py", "def curvature(")
    ok1 = "f = (4 if CUT else 2)" in src and "(sup(x) - s0 - x * s1) / (x - r) ** 2" in src and "s0, s1 = (0.0, 0.0) if CUT else" in src
    ok2 = 'XA * k * g["G"]' in src and "k = 1 / (1 - r2 / w0)" in src
    check("prog_curv: nk_point.curvature is f (sup(x) - s0 - x s1)/(x - r)^2, f = 4 and s0 = s1 = 0 with --cut, else f = 2; sup = XA k G, k = 1/(1 - r2/w0)", ok1 and ok2 and not mut("prog_curv"))
    # harith: 1/(1 - r2/wlow) XA Gn/((r2 - r)/2)^2 = 4 XA k Gn/(r2 - r)^2
    for _ in range(1000):
        r2 = random.random(); r = r2 * random.random() * 0.4; wlow = r2 + random.random() + 0.1; XA = random.random() * 2; Gn = random.random() * 100
        k = 1 / (1 - r2 / wlow)
        a = k * XA * Gn / ((r2 - r) / 2) ** 2
        b = 4 * XA * k * Gn / (r2 - r) ** 2 * (1.5 if MUT == "prog_curv" else 1)
        if abs(a - b) > 1e-9 * max(1, abs(a)):
            break
    else:
        a = b
    check("prog_curv: harith equals 4 XA k Gn/(r2 - r)^2", abs(a - b) <= 1e-9 * max(1, abs(a)))
    # the default branch: S(t) = sum s_j t^j, s_j >= 0, S''(r) <= 2 (S(t) - S(0) - t S'(0))/(t - r)^2 for t > r
    worst = 0.0
    for _ in range(1000):
        s = [random.random() ** 3 * random.choice([0, 1, 1, 1]) for _ in range(random.randint(3, 14))]; r = random.random() * 0.5; t_ = r + 0.01 + random.random()
        S = lambda x: sum(c * x ** j for j, c in enumerate(s))
        lhs = sum(j * (j - 1) * c * r ** (j - 2) for j, c in enumerate(s) if j > 1)
        rhs = (0.5 if MUT == "prog_curv" else 2) * (S(t_) - S(0) - t_ * s[1]) / (t_ - r) ** 2
        worst = max(worst, lhs / rhs if rhs > 0 else 0)
    check("prog_curv: S''(r) <= 2 (S(t) - S(0) - t S'(0))/(t - r)^2 for series with s_j >= 0", worst <= 1 + 1e-12, f"worst {worst:.4f}")


def check_data():
    # qmov/eps on the stored far norms of boxes 1 to 5 (the arithmetic `qmov <= 2 eps` of NodeOK2): the slope of maj in E
    d = next((a.split("=", 1)[1] if a.startswith("--data=") else sys.argv[i + 1] for i, a in enumerate(sys.argv[1:], 0) if a.startswith("--data")), None)
    base = Path(d) if d else ROOT / "solver" / "inner_conv" / "data"
    for fn in (f"nk_box_numbers{i}.json" for i in (1, 2, 3, 4, 5)):
        p = base / fn
        if not p.exists():
            check(f"data: {fn}", False, "not found"); continue
        D = json.load(open(p)); rho = float(F(D["rho"])); b = float(F(D["e"][1]))
        worst = 0.0
        for nd in D["nodes"]:
            n = {k: float(v) for k, v in nd["n"].items()}
            tp = b / (1 - b)
            pp = lambda y, z: (y * y + b * rho * z * z) / 2
            maj = lambda y, z, E: pp(y, z) + tp * rho * E * (pp(y, z) + E)
            for eps in (1e-12, 1e-9, 1e-6, 1e-4):
                W = n["c"] * (math.exp(rho * eps / 2) * n["Y"] - n["Y"])
                z = n["Z"] + W / rho
                qm = maj(n["Y"], z, n["E"] + eps) - maj(n["Y"], n["Z"], n["E"])
                worst = max(worst, qm / eps)
        check(f"data: qmov/eps <= 2 on the stored norms of {fn}", worst <= 2.0, f"worst {worst:.4f}")


def main():
    check_eta(); check_dE(); check_prog(); check_odd(); check_ball(); check_qbT(); check_cauchy(); check_prog_curv(); check_data()
    if MUT and not fails:
        print("MUTATION NOT DETECTED:", MUT)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
