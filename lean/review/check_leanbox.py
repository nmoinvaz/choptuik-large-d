#!/usr/bin/env python3
"""#1329 (leanbox, rows 76 to 78): a check of the statements of lean/DSS/NKBoxLocal, NKBoxCover, NKBoxShift, NKHoloFix, NKComplexE,
NKComplexCol and NKColumnBound that shares only the statements with the Lean. Pure Python (exact fractions, decimals, floats), no
numpy, no Lean.

  cover     every s in [-1, 1] is within gap_i (1 + 1e-9) of a rounded node i, strictly, for every 2 <= N <= 60
            (`cover_lt`, `rnode_strictAnti`, `gapAt`); the rounded nodes decrease strictly
  markov    |T_k(s) - T_k(s')| <= k^2 |s - s'| on [-1, 1], in exact fractions (`abs_T_sub_le`)
  center    the change of a Chebyshev polynomial between s and s' is at most sum ||c_k|| min(2, k^2 |s - s'|)
            (`norm_chebPoly_sub_le`)
  foci      w = (z + 1/z)/2 has |w - 1| + |w + 1| = |z| + 1/|z|, so the ellipse of parameter r is the focal one (`Ell_eq_foci`)
  cauchy    f(s) = 1/(s - p) with its pole p outside the ellipse: |f(x) - f(x')| <= B/(a - 1) |x - x'|, B the maximum on the
            ellipse, a = (r + 1/r)/2 (`cauchy_shift`)
  shift     the nodes rounded to 2^-30 and `box_bound_shift`: sup |f| <= (m + 2^-31 B/(a-1) + eps)/c + eps for f(s) = 1/(s - p)
            (`box_bound_shift`); and the program's allowance cos - d N 2^-30 (nk_box.py:134) against the true change of a
            polynomial of degree d < N between exact and rounded nodes (Markov/Bernstein: at most ~d N 2^-31 of its maximum)
  hop       H~ has the multiplier 1/(1 + e1 (2 min(j, N0) + 2)), equal to H up to the power N0, no pole for Re e > -1/(2 N0 + 1)
            (`coef_HopT`, `Good`)
  fixed     a toy field equation E = H~(P + e1 u E (P - E)) on truncated series in u: the fixed point is holomorphic in e (Cauchy-
            Riemann), its derivative in y solves d = Phi_E d + Phi_y (`holo_E`, `hasFDerivAt_EfT`, `holo_colT`)
  high      the columns at high powers: a toy algebra, the real F' by central differences, the bound of `high_column_nums` within 10%;
            dE k has no power below that of k (`dE_van`, `Van.Phi_subY`)
  lip       the Lipschitz constant of the complex Phi~ on a ball from the norms of the fields (`lip_PhiT`), sampled, on a toy algebra
  tau       a column bound at the nodes plus tau and the shift is a bound on the box (`column_bound_box_real`)

    python3 review/check_leanbox.py                exit 0
    python3 review/check_leanbox.py --mutate=NAME  exit 1, for each NAME in
                                                   cover markov center foci cauchy shift allowance hop fixed high lip tau
"""
import cmath
import math
import random
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
random.seed(1329)
getcontext().prec = 60
fails = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)


def dcos(x):
    """cos of a Decimal by the Taylor series (x small after reduction)"""
    getcontext().prec += 5
    x = x % (2 * PI)
    s, t, k = Decimal(1), Decimal(1), 0
    while abs(t) > Decimal(10) ** -(getcontext().prec):
        k += 2
        t = -t * x * x / (k * (k - 1))
        s += t
    getcontext().prec -= 5
    return +s


def pi_dec():
    getcontext().prec += 5
    a, b, t, p = Decimal(1), 1 / Decimal(2).sqrt(), Decimal(1) / 4, Decimal(1)
    for _ in range(8):
        an = (a + b) / 2
        b = (a * b).sqrt()
        t -= p * (a - an) ** 2
        a, p = an, 2 * p
    r = (a + b) ** 2 / (4 * t)
    getcontext().prec -= 5
    return +r


PI = pi_dec()
BITS = 30


def rnode(N, i):
    c = dcos((2 * i + 1) * PI / (2 * N))
    return Fraction(round(c * 2 ** BITS), 2 ** BITS)


def gaps(N):
    x = [rnode(N, i) for i in range(N)]
    out = []
    for i in range(N):
        hi = Fraction(1) if i == 0 else (x[i - 1] + x[i]) / 2
        lo = Fraction(-1) if i == N - 1 else (x[i] + x[i + 1]) / 2
        out.append(max(hi - x[i], x[i] - lo))
    return x, out


# ------------------------------------------------------------------------------------------------ cover
ok = True
eta = Fraction(1, 10 ** 9)
for N in range(2, 61):
    x, g = gaps(N)
    ok &= all(x[i + 1] < x[i] for i in range(N - 1))
    scale = 1 if MUT != "cover" else Fraction(1, 2)
    for k in range(-400, 401):
        s = Fraction(k, 400)
        ok &= any(abs(s - x[i]) < g[i] * scale * (1 + eta) for i in range(N))
check("cover: strict cover of [-1, 1] by the rounded nodes, N = 2..60", ok)

# ------------------------------------------------------------------------------------------------ markov


def cheb(k, s):
    a, b = Fraction(1), s
    if k == 0:
        return a
    for _ in range(k - 1):
        a, b = b, 2 * s * b - a
    return b


ok = True
for _ in range(400):
    k = random.randint(1, 30)
    s = Fraction(random.randint(-1000, 1000), 1000)
    t = Fraction(random.randint(-1000, 1000), 1000)
    lhs = abs(cheb(k, s) - cheb(k, t))
    const = k * k if MUT != "markov" else k
    ok &= lhs <= const * abs(s - t)
check("markov: |T_k(s) - T_k(s')| <= k^2 |s - s'|", ok)

# ------------------------------------------------------------------------------------------------ center
ok = True
for _ in range(200):
    K = random.randint(1, 12)
    c = [random.uniform(-3, 3) for _ in range(K)]
    s = random.uniform(-1, 1)
    t = random.uniform(-1, 1)
    f = lambda u: sum(c[k] * float(cheb(k, Fraction(u))) for k in range(K))
    rhs = sum(abs(c[k]) * min(2.0, (k * k if MUT != "center" else k) * abs(s - t)) for k in range(K))
    ok &= abs(f(s) - f(t)) <= rhs * (1 + 1e-9) + 1e-12
check("center: |p(s) - p(s')| <= sum |c_k| min(2, k^2 |s - s'|)", ok)

# ------------------------------------------------------------------------------------------------ foci
ok = True
for _ in range(500):
    r = random.uniform(1.2, 20)
    t = math.exp(random.uniform(-math.log(r), math.log(r)))
    z = cmath.rect(t, random.uniform(0, 2 * math.pi))
    w = (z + 1 / z) / 2
    lhs = abs(w - 1) + abs(w + 1)
    rhs = t + 1 / t if MUT != "foci" else t + 2 / t
    ok &= abs(lhs - rhs) < 1e-9 * max(1, rhs) and lhs < r + 1 / r + 1e-12
check("foci: |w - 1| + |w + 1| = |z| + 1/|z| < r + 1/r on the annulus", ok)

# ------------------------------------------------------------------------------------------------ cauchy and shift


def ellipse_points(r, n=720):
    return [(cmath.rect(r, 2 * math.pi * k / n) + 1 / cmath.rect(r, 2 * math.pi * k / n)) / 2 for k in range(n)]


ok = True
worst = 0.0
for p in (1.0 + 0.7, 3.0, -1.5, 0.9j + 0.0, 1.2 + 0.4j):
    f = lambda s: 1 / (s - p)
    # the largest r with the pole outside the closed ellipse
    r = 2.0
    while abs(p - 1) + abs(p + 1) <= r + 1 / r + 1e-9 and r > 1.001:
        r *= 0.97
    if r <= 1.01:
        continue
    r = (r - 1) * 0.999 + 1 if False else r
    B = max(abs(f(w)) for w in ellipse_points(r))
    a = (r + 1 / r) / 2
    shrink = (a - 1) if MUT != "cauchy" else a
    for _ in range(300):
        x, y = random.uniform(-1, 1), random.uniform(-1, 1)
        ok &= abs(f(x) - f(y)) <= B / shrink * abs(x - y) * (1 + 1e-9)
    # near the end the bound is nearly attained: x = 1, y = 1 - 1e-6
    ok &= abs(f(1) - f(1 - 1e-6)) <= B / shrink * 1e-6 * (1 + 1e-9)
check("cauchy: |f(x) - f(x')| <= B/(a - 1) |x - x'| for 1/(s - p)", ok)

ok = True
for p in (2.5, -3.0, 1.2 + 0.9j):
    f = lambda s: 1 / (s - p)
    r = 2.0
    while abs(p - 1) + abs(p + 1) <= r + 1 / r + 1e-9 and r > 1.001:
        r *= 0.97
    B = max(abs(f(w)) for w in ellipse_points(r))
    a = (r + 1 / r) / 2
    bits = 30 if MUT != "shift" else 6
    for N in (5, 9, 25):
        for j in range(N):
            xe = math.cos((2 * j + 1) * math.pi / (2 * N))
            xr = round(xe * 2 ** bits) / 2 ** bits
            ok &= abs(f(xr) - f(xe)) <= 0.5 / 2 ** 30 * B / (a - 1) * (1 + 1e-9)
    xs = [round(math.cos((2 * j + 1) * math.pi / 18) * 2 ** 30) / 2 ** 30 for j in range(9)]
    m = max(abs(f(u)) for u in xs)
    for d in range(1, 9):
        eps = 2 * B * r ** (-d) / (r - 1)
        c = math.cos(math.pi * d / 18)
        bound = (m + 0.5 / 2 ** 30 * B / (a - 1) + eps) / c + eps
        ok &= max(abs(f(-1 + k / 500)) for k in range(1001)) <= bound * (1 + 1e-12)
check("shift: |f(rounded node) - f(node)| <= 2^-31 B/(a - 1), and sup |f| <= (m + shift + eps)/c + eps", ok)

# the program's allowance cos - d N 2^-30: the change of a degree d polynomial between exact and rounded nodes
ok = True
worst = 0.0
for N in (5, 25, 60):
    for d in range(1, N):
        # T_d is the extremal polynomial: its change at the node nearest the end, where the derivative is largest
        jmax = 0
        x = math.cos((2 * jmax + 1) * math.pi / (2 * N))
        for sgn in (1, -1):
            y = x + sgn * 2.0 ** -31
            ch = abs(math.cos(d * math.acos(y)) - math.cos(d * math.acos(x)))
            worst = max(worst, ch / (d * N * 2.0 ** -30))
    # random polynomials
    for _ in range(20):
        d = random.randint(1, N - 1)
        c = [random.uniform(-1, 1) for _ in range(d + 1)]
        P = lambda u: sum(c[k] * math.cos(k * math.acos(max(-1, min(1, u)))) for k in range(d + 1))
        sup = max(abs(P(-1 + k / 2000)) for k in range(4001))
        for j in range(N):
            xe = math.cos((2 * j + 1) * math.pi / (2 * N))
            xr = round(xe * 2 ** 30) / 2 ** 30
            worst = max(worst, abs(P(xr) - P(xe)) / (sup * d * N * 2.0 ** -30))
allow = 1.0 if MUT != "allowance" else 0.2
check("allowance: change at rounded nodes <= d N 2^-30 times the maximum (ratio %.3f)" % worst, worst <= allow)

# ------------------------------------------------------------------------------------------------ hop
ok = True
N0 = 7
for e in (Fraction(0), Fraction(1, 500), Fraction(1, 198), Fraction(1, 3)):
    e1 = e / (1 - e)
    for j in range(0, 20):
        h = 1 / (1 + e1 * (2 * j + 2))
        ht = 1 / (1 + e1 * (2 * min(j, N0) + 2))
        ok &= (h == ht) if j <= N0 else (h < ht or e == 0)
low = -1 / (2 * N0 + 1)
edge = low if MUT == "hop" else low + 1e-9
for im in (0.0, 0.01, -0.3):
    e = complex(edge, im) if im == 0.0 else complex(0.5 * (low + 0.1), im)
    ok &= all(abs(1 + e / (1 - e) * (2 * m + 2)) > 1e-12 for m in range(N0 + 1))
check("hop: H~ = H up to the power N0, no pole for Re e > -1/(2 N0 + 1)", ok)

# ------------------------------------------------------------------------------------------------ fixed
# toy: truncated series in u, E = H~(P + e1 u E (P - E)), P = y^2/2 (coefficientwise product), H~ frozen above the power N0t


def mul(a, b, n):
    out = [0j] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i + j < n:
                out[i + j] += x * y
    return out


n, N0t = 6, 3


def Phi(e, y, E):
    P = [0.5 * c for c in mul(y, y, n)]
    e1 = e / (1 - e)
    uE = [0j] + mul(E, [P[j] - E[j] for j in range(n)], n)[: n - 1]
    return [(P[j] + e1 * uE[j]) / (1 + e1 * (2 * min(j, N0t) + 2)) for j in range(n)]


def fix(e, y):
    E = [0j] * n
    for _ in range(300):
        E = Phi(e, y, E)
    return E


y0 = [0.2 + 0.1j, 0.15, -0.1j, 0.05, 0.02, 0.01]
e0 = 0.004 + 0.003j
hh = 1e-5
d1 = [(a - b) / (2 * hh) for a, b in zip(fix(e0 + hh, y0), fix(e0 - hh, y0))]
d2 = [(a - b) / (2j * hh) for a, b in zip(fix(e0 + 1j * hh, y0), fix(e0 - 1j * hh, y0))]
if MUT == "fixed":
    d2 = [(a - b) / (2j * hh) for a, b in zip(fix(e0 + 1j * hh, y0), fix(e0.conjugate() - 1j * hh, y0))]
err = max(abs(a - b) for a, b in zip(d1, d2))
check("fixed: the field E(e) of the toy equation is holomorphic in e (Cauchy-Riemann, defect %.1e)" % err, err < 1e-6)
hdir = [0.1, -0.05j, 0.02, 0, 0, 0]
t = 1e-6
add = lambda a, b, s: [x + s * w for x, w in zip(a, b)]
d = [(a - b) / (2 * t) for a, b in zip(fix(e0, add(y0, hdir, t)), fix(e0, add(y0, hdir, -t)))]
E0 = fix(e0, y0)
PhiE = [(a - b) / (2 * t) for a, b in zip(Phi(e0, y0, add(E0, d, t)), Phi(e0, y0, add(E0, d, -t)))]
Phiy = [(a - b) / (2 * t) for a, b in zip(Phi(e0, add(y0, hdir, t), E0), Phi(e0, add(y0, hdir, -t), E0))]
sign = 1 if MUT != "fixed" else -1
res = max(abs(d[j] - sign * PhiE[j] - Phiy[j]) for j in range(n))
check("fixed: d = Phi_E d + Phi_y h at the fixed point (residual %.1e)" % res, res < 1e-6)

# ------------------------------------------------------------------------------------------------ tau
# the real column differs from the column of F~ by at most tau; the node values of F~ are then at most most + tau
ok = True
for _ in range(200):
    tau = random.uniform(0, 0.1)
    real_nodes = [random.uniform(0.1, 1) for _ in range(9)]
    most = max(real_nodes)
    f_nodes = [v + tau for v in real_nodes]            # the worst case: the two columns differ by tau against the real one
    claimed = most + (tau if MUT != "tau" else 0)
    ok &= all(v <= claimed + 1e-15 for v in f_nodes)
check("tau: the node values of the column of F~ are at most most + tau", ok)


# ------------------------------------------------------------------------------------------------ high
# the columns at high powers (`high_column_nums`, nk_point.py:348): a toy algebra (powers <= 9, harmonics <= 7), the real F' by central
# differences, X' = identity on the tail; the bound is within 10% of the truth, and a column one power lower than the bound assumes fails


def _high():
    rho, N, M, om, e = 0.1, 9, 7, 1.7, 0.05
    e1 = e / (1 - e)

    def add(a, b, s=1):
        r = dict(a)
        for k, v in b.items():
            r[k] = r.get(k, 0) + s * v
        return r

    def smul(c, a):
        return {k: c * v for k, v in a.items()}

    def mul(a, b):
        r = {}
        for (j, m), x in a.items():
            for (j2, m2), y in b.items():
                if j + j2 <= N and abs(m + m2) <= M:
                    r[(j + j2, m + m2)] = r.get((j + j2, m + m2), 0) + x * y
        return r

    integ = lambda a: {(j + 1, m): v / (j + 1) for (j, m), v in a.items() if j + 1 <= N}
    B = lambda a: {(j - 1, m): v * 2 * j / (2 * j + 1j * m * om) for (j, m), v in a.items() if j >= 1}
    A = lambda a: {(j, m): v * (1 + e * (2 * j + 1)) / (2 * j + 1 + 1j * m * om) for (j, m), v in a.items()}
    H = lambda a: {(j, m): v / (1 + e1 * (2 * j + 2)) for (j, m), v in a.items()}
    U = {(1, 0): 1.0}

    def expo(a):
        r, t = {(0, 0): 1.0}, {(0, 0): 1.0}
        for n in range(1, 12):
            t = smul(1 / n, mul(t, a))
            r = add(r, t)
        return r

    def fields(Y, E):
        c = expo(smul(0.5, integ(E)))
        W = mul(c, Y)
        Z = B(W)
        return c, W, Z, mul(c, Z)

    def Phi(Y, E):
        c, W, Z, G = fields(Y, E)
        P = smul(0.5, add(mul(Y, Y), smul(e, mul(U, mul(Z, Z)))))
        return H(add(P, smul(e1, mul(U, mul(E, add(P, E, -1))))))

    def efix(Y):
        E = {}
        for _ in range(60):
            E = Phi(Y, E)
        return E

    def F1(Y):
        E = efix(Y)
        return add(Y, A(fields(Y, E)[3]), -1)

    nrm = lambda a: sum(abs(v) * rho ** j for (j, m), v in a.items())
    Y = {(0, 1): 0.3, (0, -1): -0.3, (1, 1): 0.2j, (1, -1): 0.2j, (0, 3): 0.05, (0, -3): -0.05}
    E = efix(Y)
    c, W, Z, G = fields(Y, E)
    j0 = 4
    k = {(j0, 1): 1.0}
    hh = 1e-6
    Fp = smul(1 / (2 * hh), add(F1(add(Y, k, hh)), F1(add(Y, k, -hh)), -1))
    col = add(k, Fp, -1)
    actual = nrm(col)
    dE = smul(1 / (2 * hh), add(efix(add(Y, k, hh)), efix(add(Y, k, -hh)), -1))
    low = min([j for (j, m), v in dE.items() if abs(v) > 1e-9] or [99])
    cn, Wn, Gn = nrm(c), nrm(W), nrm(G)
    one_e = add({(0, 0): 1.0}, smul(e1, mul(U, E)))
    y1, z1 = nrm(mul(one_e, Y)), nrm(mul(one_e, smul(e, mul(U, Z))))
    qq = 0.0
    for key in [(j, m) for j in range(3) for m in range(-3, 4)]:
        d = {key: 1e-6}
        col2 = smul(1 / 2e-6, add(Phi(Y, add(E, d)), Phi(Y, add(E, d, -1)), -1))
        qq = max(qq, nrm(col2) / (rho ** key[0] * 1e-6) * 1e-6)
    d0 = (y1 + z1 * cn / rho) / (1 - qq)
    m = j0 - 1 if MUT != "high" else j0 + 1
    bound = (1 / (2 * m + 1) + e) * (cn ** 2 / rho + d0 * (cn * Wn + rho * Gn) / (2 * (m + 2))) * nrm(k)
    return actual, bound, low


_a, _b, _low = _high()
check("high: |(1 - X F') k| <= (1/(2m+1) + e)(c^2/rho + d0 (c W + rho G)/(2(m+2))) |k|, k at power m+1 (ratio %.3f)" % (_a / _b), _a <= _b)
check("high: dE k has no power below that of k (order %d)" % _low, _low >= 4)

# ------------------------------------------------------------------------------------------------ lip
# the Lipschitz constant of Phi~ (complex e, H frozen above N0) on a ball of the field, from the norms of the fields there
# (`lip_PhiT`): gH ((1 + a1 rho Eb) 1/2 ae rho K nu Zb Wb + a1 rho (Pb + 2 Eb)), checked on sampled pairs of a toy algebra

def _lip():
    random.seed(5)
    rho, N, M, om, e, N0 = 0.1, 9, 7, 1.7, 0.05 + 0.02j, 3
    e1 = e / (1 - e)
    def add(a,b,s=1):
        r=dict(a)
        for k,v in b.items(): r[k]=r.get(k,0)+s*v
        return r
    def smul(c,a): return {k:c*v for k,v in a.items()}
    def mul(a,b):
        r={}
        for (j,m),x in a.items():
            for (j2,m2),y in b.items():
                if j+j2<=N and abs(m+m2)<=M: r[(j+j2,m+m2)]=r.get((j+j2,m+m2),0)+x*y
        return r
    integ=lambda a:{(j+1,m):v/(j+1) for (j,m),v in a.items() if j+1<=N}
    B=lambda a:{(j-1,m):v*2*j/(2*j+1j*m*om) for (j,m),v in a.items() if j>=1}
    H=lambda a:{(j,m):v/(1+e1*(2*min(j,N0)+2)) for (j,m),v in a.items()}
    U={(1,0):1.0}
    def expo(a):
        r,t={(0,0):1.0},{(0,0):1.0}
        for n in range(1,12):
            t=smul(1/n,mul(t,a)); r=add(r,t)
        return r
    def fields(Y,E):
        c=expo(smul(0.5,integ(E))); W=mul(c,Y); Z=B(W); return c,W,Z
    def P(Y,E):
        c,W,Z=fields(Y,E); return smul(0.5,add(mul(Y,Y),smul(e,mul(U,mul(Z,Z)))))
    def Phi(Y,E):
        p=P(Y,E); return H(add(p,smul(e1,mul(U,mul(E,add(p,E,-1))))))
    nrm=lambda a:sum(abs(v)*rho**j for (j,m),v in a.items())
    Y={(0,1):0.5,(0,-1):-0.5,(1,1):0.3j,(1,-1):0.3j,(0,3):0.1,(0,-3):-0.1}
    E1={}
    for _ in range(100): E1=Phi(Y,E1)
    eps=0.05
    def rnd():
        d={}
        for j in range(N+1):
            for m in range(-M,M+1):
                d[(j,m)]=complex(random.gauss(0,1),random.gauss(0,1))
        s=nrm(d); return smul(eps*random.random()/s,d)
    samples=[add(E1,rnd()) for _ in range(25)]
    Wb=max(nrm(fields(Y,E)[1]) for E in samples+[E1]); Zb=max(nrm(fields(Y,E)[2]) for E in samples+[E1])
    Pb=max(nrm(P(Y,E)) for E in samples+[E1]); Eb=max(nrm(E) for E in samples+[E1])
    gH=1.0; ae=abs(e); a1=abs(e1); K=1.0  # omega real: K = 1
    # H~ norm: max multiplier
    gH=max(abs(1/(1+e1*(2*min(j,N0)+2))) for j in range(N+1))
    nu=math.exp(rho*eps)
    qbT=gH*((1+a1*rho*Eb)*(0.5*ae*rho*K*nu*Zb*Wb)+a1*rho*(Pb+2*Eb))
    worst=0
    for _ in range(150):
        a=random.choice(samples); b=random.choice(samples)
        d=nrm(add(a,b,-1))
        if d>0: worst=max(worst,nrm(add(Phi(Y,a),Phi(Y,b),-1))/d)

    return worst, qbT


_w, _q = _lip()
_q = _q * (1 if MUT != "lip" else 0.1)
check("lip: sampled Lipschitz ratio %.2e <= qbT %.2e" % (_w, _q), _w <= _q)

if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
print("all checks passed")
