#!/usr/bin/env python3
"""#1329 (leansmooth, rows 73 to 75): a check of the statements of lean/DSS/NKSmoothFin, NKSmoothJoint, NKBoxArith, NKColumns and
NKIdFin that shares only the statements with the Lean. Pure Python (exact fractions, decimals, floats), no numpy, no Lean.

  gain      (1 + |μ|) |(1 + e(2j+1))/(2j+1+iμω)| ≤ (1 + e(2j+1)) (1 + 1/|ω|), and sup_j (1 + e(2j+1)) r^j ≤ (1+e)/(1−r) + 2e r/(1−r)²
            (`wfin_gain`, `exists_geom_bound`, `gain_bound`)
  cos       `cosLow θ 6 ≤ cos(πd/(2N))` for θ the rounded 3.1416 d/(2N 2⁶), every d < N ≤ 60, in 60-digit decimals
            (`cosLow_le`, `ezFactor_ge`), and the loss `cos − cosLow` is below 2e-5 for d ≤ N/2
  qb        `qb ≤ qbRat` (ν = exp(ρε) replaced by 1/(1 − ρε)) on random inputs (`qb_le_rat`)
  cols      ‖T‖ ≤ max over the columns of ‖T e_c‖/‖e_c‖ for the norm Σ|x_c| w_c on random matrices, tested on random vectors
            (`opNorm_le_columns`)
  idfin     rank(Σ_k T_k(s) X_k − 1) ≤ Σ rank(X_k − δ_{k0}) for random integer matrices, by exact elimination
            (`idPlusFinRank_chebPoly`)
  joint     the tails of the derivative series ∂_u^a ∂_θ^b Σ f_{jμ} u^j e^{iμθ} for f_{jμ} = 2^{-j}(1+|μ|)^{-12} on |u| ≤ 0.9
            are small for every order tested (`contDiffOn_series`)
  numbers   `gen_nk_box_numbers.py --selftest` on its invented data accepts, and the controls below are refused:
            ctl_eps, ctl_tau, ctl_cos: invented numbers that pass only without the term ε, τ or the factor cos.

    python3 review/check_leansmooth.py                exit 0
    python3 review/check_leansmooth.py --mutate=NAME  exit 1, for each NAME in
                                                      gain geom cospi qb cols idfin joint ctl_eps ctl_tau ctl_cos
"""
import cmath
import importlib.util
import math
import random
import sys
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
random.seed(1329)
ROOT = Path(__file__).resolve().parents[2]
fails = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)


# ------------------------------------------------------------------------------------------------ gain
bad = 0
for e in (Fraction(0), Fraction(1, 198), Fraction(1, 100), Fraction(1, 2)):
    for om in (Fraction(1, 3), Fraction(1), Fraction(37, 10), Fraction(8)):
        const = (1 / om) if MUT == "gain" else (1 + 1 / om)
        for j in range(0, 25):
            for mu in range(-40, 41):
                a = 1 + e * (2 * j + 1)
                d2 = (2 * j + 1) ** 2 + (mu * om) ** 2
                # (1+|mu|)^2 a^2 / d2 <= (a const)^2
                if (1 + abs(mu)) ** 2 * a ** 2 > (a * const) ** 2 * d2:
                    bad += 1
check("gain: (1+|μ|)|A_e multiplier| ≤ (1 + e(2j+1))(1 + 1/|ω|)", bad == 0, f"{bad} violations")
bad = 0
for e in (Fraction(1, 198), Fraction(1, 2), Fraction(3, 2)):
    for r in (Fraction(1, 2), Fraction(9, 10), Fraction(99, 100)):
        C = (1 + e) if MUT == "geom" else ((1 + e) / (1 - r) + 2 * e * r / (1 - r) ** 2)
        for j in range(0, 4000):
            if (1 + e * (2 * j + 1)) * r ** j > C:
                bad += 1
                break
check("gain: sup_j (1 + e(2j+1)) r^j ≤ (1+e)/(1−r) + 2er/(1−r)²", bad == 0, f"{bad} violations")

# ------------------------------------------------------------------------------------------------ cos
getcontext().prec = 60


def dcos(x):
    x = Decimal(x)
    term, s, n = Decimal(1), Decimal(1), 0
    while abs(term) > Decimal(10) ** -58:
        n += 2
        term = -term * x * x / (n * (n - 1))
        s += term
    return s


PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494")
PI_USED = Fraction(31, 10) if MUT == "cospi" else Fraction(31416, 10000)


def up6(x):
    s = Fraction(10) ** (6 - 1 - (len(str(x.numerator)) - len(str(x.denominator))))
    for e10 in range(-30, 5):
        s = Fraction(10) ** (6 - 1 - e10)
        if Fraction(10) ** 5 <= x * s < Fraction(10) ** 6:
            break
    import math as m
    return Fraction(m.ceil(x * s), 1) / s


def cos_low(theta, k):
    c = 1 - theta ** 2 / 2 - 5 * theta ** 4 / 96
    for _ in range(k):
        c = 2 * c * c - 1
    return c


worst, loss = 0, Decimal(0)
for N in range(2, 61):
    for d in range(1, N):
        theta = up6(PI_USED * d / (2 * N) / 64)
        low = cos_low(theta, 6)
        true = dcos(PI * d / (2 * N))
        low_d = Decimal(low.numerator) / Decimal(low.denominator)
        if low_d > true:
            worst += 1
        if 2 * d <= N:
            loss = max(loss, true - low_d)
check("cos: cosLow θ 6 ≤ cos(πd/2N) for every d < N ≤ 60", worst == 0, f"{worst} violations; largest loss {float(loss):.2e}")
check("cos: the loss is below 2e-5 for d ≤ N/2", loss < Decimal("2e-5"), f"{float(loss):.2e}")

# ------------------------------------------------------------------------------------------------ qb
rho = 41 / 1024


def qb(rho, e, K, Wb, Zb, Pb, Eb, eps, nu):
    e1 = e / (1 - e)
    return (1 + e1 * rho * Eb) * (0.5 * e * rho * K * nu * Zb * Wb) + e1 * rho * (Pb + 2 * Eb)


bad = 0
for _ in range(2000):
    e = random.uniform(0, 1 / 198)
    K, Wb, Zb, Pb, Eb = (random.uniform(0.5, 200) for _ in range(5))
    eps = 10 ** random.uniform(-14, -3)
    nu_true = math.exp(rho * eps)
    nu_q = 1.0 if MUT == "qb" else 1 / (1 - rho * eps)
    if qb(rho, e, K, Wb, Zb, Pb, Eb, eps, nu_true) > qb(rho, e, K, Wb, Zb, Pb, Eb, eps, nu_q) * (1 + 1e-15):
        bad += 1
check("qb: qb ≤ qbRat (exp(ρε) ≤ 1/(1 − ρε))", bad == 0, f"{bad} violations")

# ------------------------------------------------------------------------------------------------ cols
n = 6
bad = 0
for trial in range(60):
    w = [Fraction(41, 1024) ** (i // 2) for i in range(n)]
    T = [[Fraction(random.randint(-9, 9), random.randint(1, 5)) for _ in range(n)] for _ in range(n)]
    if MUT == "cols":
        for r in range(n):
            T[r][n - 1] *= 50
    col = [sum(abs(T[r][c]) * w[r] for r in range(n)) / w[c] for c in range(n)]
    Z = max(col[:-1]) if MUT == "cols" else max(col)
    for _ in range(60):
        x = [Fraction(random.randint(-9, 9), random.randint(1, 4)) for _ in range(n)]
        nx = sum(abs(x[c]) * w[c] for c in range(n))
        if nx == 0:
            continue
        y = [sum(T[r][c] * x[c] for c in range(n)) for r in range(n)]
        ny = sum(abs(y[r]) * w[r] for r in range(n))
        if ny > Z * nx:
            bad += 1
check("cols: ‖T‖ ≤ max column ratio", bad == 0, f"{bad} violations")


# ------------------------------------------------------------------------------------------------ idfin
def rank(M):
    M = [row[:] for row in M]
    r = 0
    for c in range(len(M[0])):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return r


def lowrank(n, r):
    cols = [[Fraction(random.randint(-5, 5)) for _ in range(n)] for _ in range(r)]
    rows = [[Fraction(random.randint(-5, 5)) for _ in range(n)] for _ in range(r)]
    return [[sum(cols[t][i] * rows[t][j] for t in range(r)) for j in range(n)] for i in range(n)]


bad = 0
n, K = 7, 5
for trial in range(25):
    ranks = [random.randint(0, 2) for _ in range(K)]
    Xs = [lowrank(n, ranks[k]) for k in range(K)]
    if MUT == "idfin":
        Xs[2] = [[Xs[2][i][j] + (1 if i == j else 0) for j in range(n)] for i in range(n)]
    s = Fraction(random.randint(-9, 9), 10)
    T = [Fraction(1), s]
    for k in range(2, K):
        T.append(2 * s * T[-1] - T[-2])
    S = [[sum(T[k] * Xs[k][i][j] for k in range(K)) - (1 if i == j else 0) * 0 for j in range(n)] for i in range(n)]
    X = [[S[i][j] + (1 if i == j else 0) for j in range(n)] for i in range(n)]
    Xm1 = [[X[i][j] - (1 if i == j else 0) for j in range(n)] for i in range(n)]
    if rank(Xm1) > sum(ranks):
        bad += 1
check("idfin: rank(Σ T_k X_k − 1) ≤ Σ rank X_k (X_0 = 1 + finite rank)", bad == 0, f"{bad} violations")

# ------------------------------------------------------------------------------------------------ joint
mexp = 2 if MUT == "joint" else 12


def tail_bound(a, b, J0, M0):
    """sum over j > J0 or |mu| > M0 of j^a |mu|^b 2^-j (1+|mu|)^-m 0.9^(j-a)... bound of the (a, b) derivative's tail on |u| <= 0.9"""
    t = 0.0
    for j in range(0, 400):
        for mu in range(-M0 * 4, M0 * 4 + 1):
            if j > J0 or abs(mu) > M0:
                t += (j ** a) * (abs(mu) ** b) * 0.5 ** j * (1 + abs(mu)) ** (-mexp) * 0.9 ** max(j - a, 0) / (0.9 ** a if a else 1)
    return t


ok = True
for a, b in ((0, 0), (1, 1), (2, 3), (3, 4)):
    ok = ok and tail_bound(a, b, 60, 60) < 1e-3
check("joint: derivative series of orders (a,b) have small tails on |u| ≤ 0.9", ok)

# ------------------------------------------------------------------------------------------------ numbers
spec = importlib.util.spec_from_file_location("gen", ROOT / "lean" / "tools" / "gen_nk_box_numbers.py")
gen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen)
st = gen.stored()
MUTGEN = {"ctl_eps": "eps", "ctl_tau": "tau", "ctl_cos": "cos"}


def val(m, tau, eps, c):
    return (m + tau + eps) / c + eps + tau


def control(kind):
    """TEST DATA (invented): box 1 with a node maximum such that the value is 1.001 box1.Z with the term `kind`, and below box1.Z without it"""
    boxes = {i: gen.invented(i) for i in range(1, 5)}
    claim = st["box1"]["Z"]
    b = boxes[1]
    d, vr, B = 3, 3.0, 0.9
    b["Z"] = {"rho": vr, "d": d, "B": B}
    eps = 2 * Fraction(B) * (1 / Fraction(vr)) ** d / (Fraction(vr) - 1)
    theta = gen.up(Fraction(31416, 10000) * d / (2 * b["N"]) / 64, 6)
    c = gen.cos_low(theta, 6)[-1]
    tau = Fraction(1, 100) if kind == "tau" else Fraction(1, 10 ** 12)
    target = claim * Fraction(1001, 1000)
    m = (target - eps - tau) * c - tau - eps
    for v in b["nodes"]:
        v["own"] = float(m)
        v["tV"] = float(tau)
    wo = {"eps": val(m, tau, 0, c), "tau": val(m, 0, eps, c), "cos": val(m, tau, eps, 1)}
    return boxes, val(m, tau, eps, c), wo[kind], claim


def gen_fails(boxes, mutate=None):
    return gen.derive(boxes, gen.invented_extra(), mutate)[1]


base = {i: gen.invented(i) for i in range(1, 5)}
base_fails = gen_fails(base)
check("numbers: the generator accepts its invented data (TEST DATA, not from a run)", not base_fails, str(base_fails))
for kind in ("eps", "tau", "cos"):
    boxes, full, without, claim = control(kind)
    check(f"numbers: control `{kind}` is meaningful ({float(full):.5f} > {float(claim):.5f} ≥ {float(without):.5f} without the term)",
          full > claim >= without)
    mut = kind if MUT == f"ctl_{kind}" else None
    f1 = gen_fails(boxes, mut)
    check(f"numbers: the generator refuses control `{kind}`", any(x.startswith("box1 Z: val") for x in f1), str(f1[:1]))

if fails:
    print(f"{len(fails)} FAILED:", ", ".join(fails))
    sys.exit(1)
print("all checks passed")
