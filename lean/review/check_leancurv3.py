#!/usr/bin/env python3
"""#1329 (leancurv3, rows 123 to 130): a check of the statements of `lean/DSS/NKMajorantFix.lean`, `NKMajorantGrow.lean` and `NKHypCurv3.lean` that shares only the statements with the Lean.
Pure Python (no numpy), exact fractions (Gaussian rationals where a complex number occurs); floats only for `exp` and for the sums of `chain`.

    python3 review/check_leancurv3.py                   exit 0
    python3 review/check_leancurv3.py --mutate=NAME     exit 1, for each NAME in
                                                        D_low diff step_sign grow_k tight0 split_a ops_theta prog_text bridge_kone expdiff slope_q

  fix_iter      `fixed_point_majorant`: F(h, d) = sum f_ij h^i d^j (signed rational f_ij), phi_ij = |f_ij|. The iterates d_0 = 0, d_(m+1)(h) = F(h, d_m(h)) as series in h have
                |coefficient k of d_m| <= e^m_k, and |coefficient k of d_(m+1) - d_m| <= e^(m+1)_k - e^m_k, with e^(m+1) = Phi(X, e^m) (the iterates of `implicit_series`)
  fix_test      Phi(t, D) <= D gives sum_k e^m_k t^k <= D for every m (exact); the limit of the iterates is the fixed point of F(h, .) (contraction at h)
  fix_low       a D below the least fixed point of d -> Phi(t, d) is refused by the test, although the partial sums of the first iterates are below it (`--mutate=D_low` uses it as the D)
  grow_series   `grow_step_series`: the program's `step` (text of nk_point.py: y = Y + t, W, Z, p, maj, base) done on series in (t, d) with exact fractions has every coefficient >= 0 and, evaluated
                at a point, equals the program's float value (`--mutate=step_sign` makes E0 - d, `--mutate=grow_k` makes k = 1/(1 + t/w0): negative coefficients)
  grow_text     the formulas of `grow`, `curvature` in nk_point.py are those of `growStep`, `growG` (`--mutate=prog_text`)
  ops           `Aop_split`, `Bop_split`: the multiplier of A(w0 + z), B(w0 + z) is the one at w0 times 1/(1 + z g), g = i mu/(a + i mu w0), a = 2j + 1 and 2(j + 1) (exact Gaussian rationals);
                |g| <= 1/|w0| = theta, and the partial sums of sum (-z g)^k converge (`--mutate=split_a`: a = 2j for B, `--mutate=ops_theta`: theta halved)
  chain         `curvSer_sum_le`, `curvSer_zero`: the majorant of X'K built from e* (the least solution of E = Phi(X, E) for grow's Phi), c0 exp(rho/2 e*), (Y0, 1), the operator factor, G0 tight at
                k = 0: its value at t is at most XA k(t) G(t) of grow, its zeroth coefficient is XA G0 (`--mutate=tight0`: G0 replaced by c0 Z0 raises the sum above the program's bound)
"""
import math
import random
import sys
from fractions import Fraction as F
Fraction = F
from pathlib import Path

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ROOT = Path(__file__).resolve().parents[2]
random.seed(1329123)
fails = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)


def mut(name): return MUT == name


# ---------------------------------------------------------------- series in one variable (lists of Fractions, length K)
K = 9


def smul(a, b):
    out = [F(0)] * K
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if i + j < K: out[i + j] += x * y
    return out


def sadd(a, b): return [x + y for x, y in zip(a, b)]
def sconst(c): return [F(c)] + [F(0)] * (K - 1)
def spow(a, n):
    out = sconst(1)
    for _ in range(n): out = smul(out, a)
    return out


def sval(a, t): return sum(c * t ** k for k, c in enumerate(a))


def apply_F(f, d):
    """sum f_ij h^i d^j as a series in h, f = {(i, j): coefficient}"""
    out = [F(0)] * K
    dp = [spow(d, j) for j in range(0, 4)]
    for (i, j), c in f.items():
        term = [F(0)] * K
        for k in range(K - i): term[k + i] = c * dp[j][k]
        out = sadd(out, term)
    return out


def lfp(Phi):
    """the least fixed point of the scalar map d -> Phi(d) (the limit of the iterates from 0), as a rational with denominator at most 10^8"""
    S = F(0)
    for _ in range(300): S = Phi(S).limit_denominator(10 ** 8)
    return S


def check_fix():
    ok1 = ok2 = ok3 = True
    worst = F(0)
    for trial in range(6):
        f = {(0, 0): F(random.randint(-3, 3), 20), (1, 0): F(random.randint(-3, 3), 10), (2, 0): F(random.randint(-2, 2), 10), (0, 1): F(random.randint(-3, 3), 10),
             (1, 1): F(random.randint(-3, 3), 10), (0, 2): F(random.randint(-3, 3), 10), (1, 2): F(random.randint(-2, 2), 10)}
        f = {ij: c for ij, c in f.items() if c}
        phi = {ij: abs(c) for ij, c in f.items()}
        d = sconst(0); e = sconst(0)
        for m in range(5):
            dn = apply_F(f, d); en = apply_F(phi, e)
            for k in range(K):
                ok1 &= abs(dn[k]) <= en[k]
                diff = abs(dn[k] - d[k]); bound = en[k] - e[k] + (e[k] - (prev_e[k] if m else F(0)) if mut("diff") else 0) * 0
                if mut("diff"): bound = e[k] - (prev_e[k] if m else F(0))
                ok2 &= diff <= bound
            prev_e = e; d, e = dn, en
        # the test and the sums
        t = F(random.randint(1, 4), 10)
        Phi = lambda D: sum(c * t ** i * D ** j for (i, j), c in phi.items())
        S = lfp(Phi)
        if S > 3 or Phi(S) - S > F(1, 10 ** 5): continue
        D = S * F(101, 100) + F(1, 1000)
        if mut("D_low"): D = S * F(99, 100)
        test = Phi(D) <= D
        e = sconst(0)
        sums = []
        for m in range(5):
            e = apply_F(phi, e); sums.append(sval(e, t))
        ok3 &= test and all(s <= D for s in sums)
        worst = max(worst, max(sums) / D)
    check("fix_iter: |d_m| <= e^m_k and |d_(m+1) - d_m| <= e^(m+1)_k - e^m_k coefficientwise (6 random signed polynomials F, 5 iterates)", ok1 and ok2)
    check("fix_test: Phi(t, D) <= D gives sum_k e^m_k t^k <= D for the iterates", ok3, f"worst partial sum / D {float(worst):.4f}")
    # the low D
    phi = {(0, 0): F(1, 10), (1, 0): F(1, 5), (0, 2): F(1, 4), (1, 1): F(1, 10)}; t = F(1, 2)
    Phi = lambda D: sum(c * t ** i * D ** j for (i, j), c in phi.items())
    S = lfp(Phi)
    D = S * F(99, 100)
    e = sconst(0); part = []
    for m in range(2):
        e = apply_F(phi, e); part.append(sval(e, t))
    check("fix_low: a D below the least fixed point is refused by the test Phi(t, D) <= D, while the partial sums of the first two iterates pass it", not Phi(D) <= D and all(p <= D for p in part),
          f"Phi(D) - D = {float(Phi(D) - D):.2e}, partial sums {[round(float(p), 5) for p in part]} <= D = {float(D):.5f}")


# ---------------------------------------------------------------- series in (t, d)
N2 = 9


def mul2(a, b):
    out = {}
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            if i + k < N2 and j + l < N2: out[(i + k, j + l)] = out.get((i + k, j + l), F(0)) + x * y
    return out


def add2(a, b):
    out = dict(a)
    for ij, y in b.items(): out[ij] = out.get(ij, F(0)) + y
    return out


def sc2(c, a): return {ij: c * x for ij, x in a.items()}
def cst2(c): return {(0, 0): F(c)}


ETA = [F(0)]


def program_step_series(n, t_series_k):
    """the series in (t, d) of grow's step, from the program's text: every operation on series, the subtraction coefficientwise"""
    Y, c, Z0, E0, r, e, w, dE, gH = (n[x] for x in ("Y", "c", "Z", "E", "r", "e", "w", "dE", "gH"))
    tau = e / (1 - e)
    T = {(1, 0): F(1)}; Dv = {(0, 1): F(1)}
    y = add2(cst2(Y), T)
    Xe = {(0, j): (r / 2) ** j / math.factorial(j) for j in range(N2)}
    if t_series_k == "wrong":
        k = {(i, 0): (-1) ** i * (1 / w) ** i for i in range(N2)}
    else:
        k = {(i, 0): (1 / w) ** i for i in range(N2)}
    W = sc2(c, add2(mul2(Xe, y), sc2(-1, cst2(Y))))
    Zs = mul2(k, add2(cst2(Z0), sc2(1 / r, W)))
    p = lambda y_, z_: sc2(F(1, 2), add2(mul2(y_, y_), sc2(e * r, mul2(z_, z_))))
    Es = add2(cst2(E0), sc2(-1 if mut("step_sign") else 1, Dv))
    maj = lambda y_, z_, E_: add2(p(y_, z_), sc2(tau * r, mul2(E_, add2(p(y_, z_), E_))))
    base = maj(cst2(Y), cst2(Z0), cst2(E0))
    eta = F(1, 10 ** 12) * base[(0, 0)]
    step = add2(add2(cst2(dE), sc2(gH, add2(maj(y, Zs, Es), sc2(-1, base)))), cst2(eta))
    ETA[0] = eta
    return step


def program_step_float(n, t, d):
    """the program's text in floats: `grow` of nk_point.py with y1 = t, k = 1/(1 - t/w), de = 0"""
    r, e = float(n["r"]), float(n["e"])
    Y, c, Z0, E0 = float(n["Y"]), float(n["c"]), float(n["Z"]), float(n["E"])
    tt = lambda e: e / (1 - e); y = Y + t; p = lambda y, z, e: (y * y + e * r * z * z) / 2; maj = lambda y, z, E, e: p(y, z, e) + tt(e) * r * E * (p(y, z, e) + E)
    base = maj(Y, Z0, E0, e); k = 1 / (1 - t / float(n["w"]))
    W = lambda d: c * (math.exp(r * d / 2) * y - Y); Z = lambda d: k * (Z0 + W(d) / r)
    return float(n["dE"]) + float(n["gH"]) * (maj(y, Z(d), E0 + d, e) - base) + 1e-12 * base


SAMPLE = dict(Y=F(7, 10), c=F(13, 10), Z=F(2, 5), E=F(3, 10), r=F(1, 25), e=F(1, 20), w=F(9, 10), dE=F(0), gH=F(1))


def check_grow():
    n = SAMPLE
    ser = program_step_series(n, "wrong" if mut("grow_k") else "right")
    mn = min(ser.values())
    check("grow_series: every coefficient of grow's step as a series in (t, d) is >= 0 (exact fractions, degrees < %d)" % N2, mn >= 0, f"{len(ser)} coefficients, smallest {float(mn):.3e}")
    ok = True
    for t, d in ((0.01, 0.01), (0.03, 0.02), (0.06, 0.04)):
        val = sum(float(c) * t ** i * d ** j for (i, j), c in ser.items())
        ref = program_step_float(n, t, d)
        ok &= abs(val - ref) <= 1e-8 * max(1.0, abs(ref))
    check("grow_series: the series equals the program's `step` at three points (floats, relative 1e-8)", ok)
    src = (ROOT / "solver" / "inner_conv" / "nk_point.py").read_text(); i = src.index("def grow("); g = src[i:i + 2600]
    j = src.index("def curvature("); cu = src[j:j + 1500]
    eta = "1e-9" if mut("prog_text") else "1e-12"
    texts = ["maj = lambda y, z, E, e: p(y, z, e) + t(e) * r * E * (p(y, z, e) + E)", "p = lambda y, z, e: (y * y + e * r * z * z) / 2", 'lambda e: e / (1 - e)',
             'W = lambda d: n["c"] * (np.exp(r * d / 2) * y - n["Y"])', 'Z = lambda d: k * (n["Z"] + W(d) / r)',
             "step = lambda d: dE + gH * (maj(y, Z(d), n[\"E\"] + d, b) - base) + %s * base" % eta, 'base = maj(n["Y"], n["Z"], n["E"], e)',
             'G=(n["G"] + c * z - n["c"] * n["Z"]) * w', 'c, z, E = n["c"] * np.exp(r * d / 2), Z(d), n["E"] + d']
    check("grow_text: the formulas of `grow` are those of `growStep` and `growG`", all(s in g for s in texts), "missing " + str([s for s in texts if s not in g]))
    ctext = ["k = 1 / (1 - r2 / w0) if r2 < 0.99 * w0 else np.inf", 'g = grow(n, s.rf, e0, y1=r2, k=k) if k < np.inf else None; return XA * k * g["G"]']
    check("grow_text: `curvature` calls grow with y1 = r2, k = 1/(1 - r2/w0), de = dE = 0, gH = 1 and takes XA k G", all(s in cu for s in ctext), "missing " + str([s for s in ctext if s not in cu]))


# ---------------------------------------------------------------- the operator families, Gaussian rationals
def cmul(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def cadd(a, b): return (a[0] + b[0], a[1] + b[1])
def cinv(a): d = a[0] ** 2 + a[1] ** 2; return (a[0] / d, -a[1] / d)
def cabs2(a): return a[0] ** 2 + a[1] ** 2


def check_ops():
    ok_id = ok_th = ok_ser = True
    for _ in range(300):
        j = random.randint(0, 6); mu = random.choice([m for m in range(-8, 9)]); w0 = F(random.randint(1, 30), 7) * random.choice([1, -1])
        z = (F(random.randint(-5, 5), 40), F(random.randint(-5, 5), 40))
        for kind in ("A", "B"):
            a = F(2 * j + 1) if kind == "A" else F(2 * j) if mut("split_a") else F(2 * (j + 1))
            a_true = F(2 * j + 1) if kind == "A" else F(2 * (j + 1))
            den0 = (a_true, mu * w0); g = cmul((F(0), F(mu)), cinv(den0))
            mult = lambda w: (F(0), F(0)) if cabs2(cadd((a, F(0)), cmul((F(0), F(mu)), w))) == 0 else cinv(cadd((a, F(0)), cmul((F(0), F(mu)), w)))
            m_z = mult(cadd((w0, F(0)), z)); m0 = mult((w0, F(0)))
            denom = cadd((F(1), F(0)), cmul(z, g))
            if cabs2(denom) == 0: continue
            ok_id &= m_z == cmul(m0, cinv(denom)) if kind == "A" else cmul((a, F(0)), m_z) == cmul(cmul((a, F(0)), m0), cinv(denom))
            theta2 = (F(1) / w0 ** 2) / (4 if mut("ops_theta") else 1)
            ok_th &= cabs2(g) <= theta2
            zg = cmul(z, g)
            if cabs2(zg) < F(1, 4):
                s = (F(0), F(0)); p = (F(1), F(0))
                for _k in range(40): s = cadd(s, p); p = cmul(p, (-zg[0], -zg[1]))
                err = cabs2(cadd(s, (-cinv(denom)[0], -cinv(denom)[1])))
                ok_ser &= err <= F(1, 10 ** 20)
    check("ops: m(w0 + z) = m(w0)/(1 + z g) exactly for the multipliers of A (a = 2j+1) and B (a = 2(j+1), B's output index)", ok_id)
    check("ops: |g|^2 = mu^2/(a^2 + mu^2 w0^2) <= 1/w0^2 = theta^2", ok_th)
    check("ops: sum (-z g)^k converges to 1/(1 + z g) (40 terms, |z g| < 1/2)", ok_ser)


# ---------------------------------------------------------------- the chain
def cauchy(a, b, KK):
    return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(KK)]


def check_chain():
    n = dict(SAMPLE); n["G"] = F(1, 2)                                                                # G0 = 0.5 < c Z = 0.52: the zeroth coefficient is tight
    Kc = 12
    ser = program_step_series(n, "right")
    phi = {ij: float(c) for ij, c in ser.items()}
    r, w, XA = float(n["r"]), float(n["w"]), 2.0; t = 0.3; theta = 1 / w
    # grow's d: the iteration of the scalar step (the program's text), then its 1 + 1e-6
    d = 0.0
    for _ in range(400):
        new = program_step_float(n, t, d)
        if abs(new - d) < 1e-14: break
        d = new
    D = new * (1 + 1e-6)
    ok_test = program_step_float(n, t, D) <= D
    # e*: the iterates of E <- Phi(X, E), truncated at degree Kc
    def powk(a, m):
        o = [1.0] + [0.0] * (Kc - 1)
        for _ in range(m): o = cauchy(o, a, Kc)
        return o
    e = [0.0] * Kc
    for _ in range(40):
        pw = [powk(e, j) for j in range(N2)]
        new = [0.0] * Kc
        for (i, j), c in phi.items():
            for k in range(Kc - i): new[k + i] += c * pw[j][k]
        e = new
    se = sum(e[k] * t ** k for k in range(Kc))
    check("chain: grow's test step(D) <= D and the sum of e* at t (truncated at degree %d) is below D" % Kc, ok_test and se <= D * (1 + 1e-9), f"D {D:.6f}, sum e* {se:.6f}")
    # the majorants
    c0, Y0, Z0, G0 = float(n["c"]), float(n["Y"]), float(n["Z"]), float(n["G"])
    if mut("tight0"): G0 = c0 * Z0
    s = [r / 2 * x for x in e]
    cp = [1.0] + [0.0] * (Kc - 1); ex = [0.0] * Kc
    for m in range(30):
        ex = [a + b / math.factorial(m) for a, b in zip(ex, cp)]; cp = cauchy(s, cp, Kc)
    cS = [c0 * x for x in ex]
    yS = [Y0, 1.0] + [0.0] * (Kc - 2)
    wS = cauchy(cS, yS, Kc)
    v = [Z0] + [wS[k] / r for k in range(1, Kc)]
    zS = cauchy([theta ** k for k in range(Kc)], v, Kc)
    gS = [G0] + cauchy(cS, zS, Kc)[1:]
    kS = [XA * x for x in cauchy([theta ** k for k in range(Kc)], gS, Kc)]
    total = sum(kS[k] * t ** k for k in range(Kc))
    kk = 1 / (1 - theta * t)
    cD = c0 * math.exp(r * D / 2); W = c0 * (math.exp(r * D / 2) * (Y0 + t) - Y0); z = kk * (Z0 + W / r)
    growG = float(n["G"]) + cD * z - c0 * Z0
    prog = XA * kk * growG
    check("chain: the sum of the majorant of X'K at t is at most XA k(t) G(t) of grow (G = n[G] + c z - n[c] n[Z])", total <= prog * (1 + 1e-9), f"sum {total:.6f} <= {prog:.6f}")
    check("chain: the zeroth coefficient of the majorant is XA G0", abs(kS[0] - XA * G0) < 1e-12 and (G0 == float(n["G"]) or mut("tight0")))


def check_bridge():
    """`re_TE_eq`: the coefficients of sum phi_ij X^i E^j (phi from the program's step as a series in (t, d), E a series with E_0 = 0 and coefficients >= 0) are those of `stepPoly` of the atoms
    X, E, kone = sum_{k >= 1} theta^k X^k, xm = sum_{n >= 1} (r E/2)^n / n!, with the constants of `blk_Ffun` (exact fractions, degrees < K)"""
    n = SAMPLE
    ser = program_step_series(n, "right")
    E = [F(0)] + [F(random.randint(0, 5), 11) for _ in range(K - 1)]
    X = [F(0), F(1)] + [F(0)] * (K - 2)
    lhs = [F(0)] * K
    for (i, j), c in ser.items():
        term = smul(spow(X, i), spow(E, j))
        lhs = sadd(lhs, [c * x for x in term])
    r, e, w = n["r"], n["e"], n["w"]; tau = e / (1 - e); theta = 1 / w
    kone = [F(0)] + [theta ** k * (F(1, 2) if mut("bridge_kone") and k == 2 else 1) for k in range(1, K)]
    rE = [r / 2 * x for x in E]; xm = [F(0)] * K; pw = sconst(1)
    for m in range(1, K + 1):
        pw = smul(pw, rE); xm = sadd(xm, [x / math.factorial(m) for x in pw])
    Y, Z, E0, c, gH, de = n["Y"], n["Z"], n["E"], n["c"], n["gH"], n["dE"] + ETA[0]
    C = sconst
    one = sconst(1)
    zeta = sadd(smul(kone, C(Z)), smul(smul(sadd(one, kone), C(c / r)), sadd(smul(C(Y), xm), smul(X, sadd(one, xm)))))
    dp = [F(1, 2) * x for x in sadd(sadd(smul(C(2 * Y), X), smul(X, X)), smul(C(e * r), sadd(smul(C(2 * Z), zeta), smul(zeta, zeta))))]
    p0 = F(1, 2) * (Y * Y + e * r * Z * Z)
    inner = sadd(smul(C(E0), sadd(dp, E)), smul(E, sadd(sadd(sadd(C(p0), C(E0)), dp), E)))
    rhs = sadd(C(de), smul(C(gH), sadd(dp, smul(C(tau * r), inner))))
    check("bridge: the coefficients of sum phi_ij X^i E^j are those of stepPoly of the atoms of `blk_Ffun` (re_TE_eq; exact, degrees < %d)" % K, lhs == rhs)


def check_expdiff():
    """`hmP_exp_sub`: |coefficient k of exp f - exp g| <= (xm S - xm S')_k when |f| <= S, |g| <= S', |f - g| <= S - S' coefficientwise (f, g polynomials with f_0 = g_0 = 0)"""
    ok = True
    for _ in range(60):
        g = [F(0)] + [F(random.randint(-3, 3), 7) for _ in range(K - 1)]
        d = [F(0)] + [F(random.randint(-3, 3), 9) for _ in range(K - 1)]
        f = sadd(g, d)
        Sp = [abs(x) for x in g]; S = [abs(a) + abs(b) for a, b in zip(g, d)]            # S - S' = |d| bounds |f - g| and S >= |f|
        if mut("expdiff"): S = [abs(x) for x in f]                                       # S - S' too small
        def xm(a):
            out = [F(0)] * K; pw = sconst(1)
            for m in range(1, K + 1):
                pw = smul(pw, a); out = sadd(out, [x / math.factorial(m) for x in pw])
            return out
        def ex(a):
            out = [F(0)] * K; pw = sconst(1)
            for m in range(0, K + 1):
                out = sadd(out, [x / math.factorial(m) for x in pw]); pw = smul(pw, a)
            return out
        lhs = [abs(x - y) for x, y in zip(ex(f), ex(g))]
        rhs = [x - y for x, y in zip(xm(S), xm(Sp))]
        ok &= all(l <= r_ for l, r_ in zip(lhs, rhs))
    check("expdiff: |coefficient k of exp f - exp g| <= (xm S - xm S')_k, 60 random pairs", ok)


def check_slope():
    """`stepPhi_10_eq`, `stepPhi_01_eq`, `slope_le`: the coefficients of t and of d of grow's step (exact fractions) are the `a = f (Y + e r Z z)` and `q` of `slope` in nk_point.py (with gH = 1), and
    `XA slope <= curvSer 1` (floats, from the iterates of E <- Phi(X, E))"""
    n = SAMPLE; ser = program_step_series(n, "right")
    Y, c, Z, E, r, e, w = (n[x] for x in ("Y", "c", "Z", "E", "r", "e", "w")); tau = e / (1 - e); f = 1 + tau * r * E
    z = Z / w + c / r; zE = c * Y / 2
    a = f * (Y + e * r * Z * z)
    q = tau * r * ((Y * Y + e * r * Z * Z) / 2 + 2 * E) + (f if not mut("slope_q") else 1) * e * r * Z * zE
    check("slope: the coefficient of t in grow's step is f (Y + e r Z z) and the coefficient of d is q (exact)", ser[(1, 0)] == a and ser[(0, 1)] == q)
    src = (ROOT / "solver" / "inner_conv" / "nk_point.py").read_text(); i = src.index("def slope("); sl = src[i:i + 900]
    texts = ['t = e / (1 - e); f = 1 + t * r * E; z, zE = Z / w0 + c / r, c * Y / 2', 'q = t * r * ((Y * Y + e * r * Z * Z) / 2 + 2 * E) + f * e * r * Z * zE', 'if not q < 1: return 0.0',
             'dE = f * (Y + e * r * Z * z) / (1 - q); return (n["G"] / w0 + c * r * dE / 2 * Z + c * (z + zE * dE)) * (1 - 1e-12)']
    check("slope: the text of `slope` in nk_point.py is the formula of `slopeG`", all(t_ in sl for t_ in texts), "missing " + str([t_ for t_ in texts if t_ not in sl]))
    # the iterates: e*_1 >= a/(1 - q), and XA slope <= the coefficient of t of the majorant of X'K
    Kc = 8; fl = {ij: float(v) for ij, v in ser.items()}
    def powk(a_, m):
        o = [1.0] + [0.0] * (Kc - 1)
        for _ in range(m): o = cauchy(o, a_, Kc)
        return o
    es = [0.0] * Kc
    for _ in range(60):
        pw = [powk(es, j) for j in range(N2)]; new = [0.0] * Kc
        for (i_, j_), v in fl.items():
            for k in range(Kc - i_): new[k + i_] += v * pw[j_][k]
        es = new
    dE = float(a) / (1 - float(q)) if q < 1 else 0.0
    check("slope: the coefficient e*_1 of the least solution is at least a/(1 - q)", es[1] >= dE * (1 - 1e-9), f"e*_1 {es[1]:.6f}, a/(1-q) {dE:.6f}")
    rho, th, XA = float(r), 1 / float(w), 2.0
    G0 = float(Fraction(1, 2)) if False else 0.5
    c0, Y0, Z0 = float(c), float(Y), float(Z)
    s_ = [rho / 2 * x for x in es]; cp = [1.0] + [0.0] * (Kc - 1); ex = [0.0] * Kc
    for m in range(30):
        ex = [u + v / math.factorial(m) for u, v in zip(ex, cp)]; cp = cauchy(s_, cp, Kc)
    cS = [c0 * x for x in ex]; wS = cauchy(cS, [Y0, 1.0] + [0.0] * (Kc - 2), Kc)
    zS = cauchy([th ** k for k in range(Kc)], [Z0] + [wS[k] / rho for k in range(1, Kc)], Kc)
    gS = [G0] + cauchy(cS, zS, Kc)[1:]; kS = [XA * x for x in cauchy([th ** k for k in range(Kc)], gS, Kc)]
    slope = G0 * th + c0 * rho * dE / 2 * Z0 + c0 * (float(z) + float(zE) * dE)
    check("slope: XA slope <= curvSer 1 (the coefficient of t of the majorant of X'K)", XA * slope <= kS[1] * (1 + 1e-9), f"{XA * slope:.6f} <= {kS[1]:.6f}")


def main():
    check_fix(); check_grow(); check_ops(); check_chain(); check_bridge(); check_expdiff(); check_slope()
    if MUT and not fails:
        print("MUTATION NOT DETECTED:", MUT)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
