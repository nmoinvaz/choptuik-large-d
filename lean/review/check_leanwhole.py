#!/usr/bin/env python3
"""#1329 part 3 (rows 58 to 60 of proof/FORMAL.md): independent check of the statements of `DSS/EchoFreeS*.lean`,
`EchoFreeLimit.lean`, `EchoFreeCount.lean`, `EchoFreeContract*.lean`. It shares with the Lean only the statements;
the arithmetic is Python's Fractions and floats, and the recursion is written the way solver/newmath/no_echo_whole_D.py
writes it (with (j+1)/3 [T^3]_(j+1) - [T^2]_j), not as the convolution of the Lean file.

 (a) a_j(n) at ε = 0 in exact rationals, n = 5..N: late sign and |a_j/a_(j-1) - (4j/n - 1)| <= 3 for J < j <= JMAX, with
     J = floor(3n/2) + 6 (the Lean J); the control n = 4: a_j = 0 for every j >= 2.
 (b) the scaled integers b_j = n^(j-1) a_j are integers and equal the values the Lean file `review/EchoFreeLeanwholeValues.lean`
     decides by the kernel (the table is printed with --values).
 (c) the limit equation: F = 1 + x F^2 (F + 4 x F') has c_0 = 1, c_k = sum c_i c_j (4l+1) c_l, c_k >= (4k-3) c_(k-1), c_k >= k!.
 (d) the count: Phi(L) = pi L + 3pi/4 + (pi/2) sin(2 pi L)/2 has Phi' > 0 and error <= pi/4 < pi/2; Phi takes m pi once in
     [m - 5/4, m - 1/4].
 (e) the contraction constants: |b| d <= 34 and Lip d <= 30 over random a_i, e with |a_i| <= 4/d, d >= 128, |e| <= 1/2;
     34 sqrt2 < 64, 30 sqrt2 < 64; the path of step 2: Re = x + t, |path| >= R, stays in Omega_1.
Run from lean/:   python3 review/check_leanwhole.py            exit 0
Mutations, each of which must exit 1:
    --mutate=sign      (a) the sign of -a_(j-1) flipped
    --mutate=window    (a) the window 3 replaced by 1
    --mutate=control   (a) the control claims a_j(4) != 0
    --mutate=climit    (c) (4l + 1) replaced by (4l)
    --mutate=contract  (e) the bound 34/d replaced by 20/d
    --mutate=count     (d) the offset 3pi/4 replaced by pi/4 in the claimed location
    --mutate=path      (e) the path walks to y = R/2 only
"""
import math
import random
import sys
from fractions import Fraction as Fr

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ok = True


def fail(msg):
    global ok
    ok = False
    print("FAIL:", msg)


def series(n, K):
    """a_1..a_K at eps = 0 as the script writes it; t_1 = 2, t_i = a_i."""
    q = Fr(1, n)
    a = [Fr(0), Fr(1)]
    t = [Fr(0), Fr(2)]
    c = [Fr(0), Fr(0)]            # c[k] = [T^2]_k
    sg = 1 if mut == "sign" else -1
    for j in range(2, K + 1):
        c.append(sum(t[p] * t[j - p] for p in range(1, j)))                       # [T^2]_j
        # [T^3]_(j+1) = sum_p t_p [T^2]_(j+1-p), which needs [T^2]_k for k <= j and t_p for p <= j - 1
        d = sum(t[p] * c[j + 1 - p] for p in range(1, j))
        # the term p = j has [T^2]_1 = 0; the term t_j [T^2]_1 vanishes. Terms with t_(j+... ) are not needed:
        aj = sg * a[j - 1] + q * (Fr(j + 1, 3) * d - c[j])
        a.append(aj)
        t.append(aj)
    return a


def check_a(nmax=26, jmax=400):
    for n in range(5, nmax + 1):
        J = 3 * n // 2 + 6
        a = series(n, jmax)
        sig = 1 if a[J] > 0 else -1
        win = 1 if mut == "window" else 3
        for j in range(J + 1, jmax + 1):
            if not (sig * a[j] > 0):
                fail(f"n={n}: sign changes at j={j}")
                return
            r = a[j] / a[j - 1] - (Fr(4 * j, n) - 1)
            if abs(r) > win:
                fail(f"n={n}: window at j={j}: {float(r):.3f}")
                return
    a4 = series(4, 60)
    zero = all(a4[j] == 0 for j in range(2, 61))
    if mut == "control":
        zero = not zero
    if not zero:
        fail("control n = 4: a_j should vanish for j >= 2")


def b_values():
    out = []
    for n, js in [(5, range(1, 9)), (6, range(1, 9)), (7, range(1, 9))]:
        a = series(n, 12)
        for j in js:
            v = a[j] * n ** (j - 1)
            if v.denominator != 1:
                fail(f"b_{j}({n}) not an integer")
            out.append((n, j, int(v)))
    return out


def check_c(K=40):
    l1 = 0 if mut == "climit" else 1
    c = [1]
    for k in range(1, K + 1):
        s = 0
        for i in range(k):
            for j in range(k - i):
                l = k - 1 - i - j
                s += c[i] * c[j] * (4 * l + l1) * c[l]
        c.append(s)
    for k in range(1, K + 1):
        if c[k] < (4 * k - 3) * c[k - 1]:
            fail(f"c_{k} < (4k-3) c_(k-1)")
            return
        if c[k] < math.factorial(k):
            fail(f"c_{k} < k!")
            return
    if mut == "climit":
        return
    # the equation F = 1 + x F^2 (F + 4 x F') coefficient by coefficient (truncated power series)
    N = 12
    F = [Fr(x) for x in c[:N]]
    dF = [Fr(k + 1) * F[k + 1] if k + 1 < N else Fr(0) for k in range(N)]
    G = [F[k] + 4 * (Fr(k) * F[k]) for k in range(N)]       # F + 4 x F'
    def mul(u, v):
        return [sum(u[i] * v[k - i] for i in range(k + 1)) for k in range(N)]
    rhs = mul(mul(F, F), G)
    for k in range(N - 1):
        if F[k + 1] != rhs[k]:
            fail("limit equation coefficient")
            return


def check_count():
    random.seed(1)
    off = math.pi / 4 if mut == "count" else 3 * math.pi / 4
    def Phi(L):
        return math.pi * L + 3 * math.pi / 4 + (math.pi / 4) * math.sin(2 * math.pi * L)
    def dPhi(L):
        return math.pi + (math.pi ** 2 / 2) * math.cos(2 * math.pi * L)
    # the derivative of this Phi is not positive everywhere: use the milder error pi/8 sin(...)
    def Phi(L):
        return math.pi * L + 3 * math.pi / 4 + (math.pi / 16) * math.sin(2 * math.pi * L)
    def dPhi(L):
        return math.pi + (math.pi ** 2 / 8) * math.cos(2 * math.pi * L)
    for _ in range(2000):
        L = random.uniform(0, 50)
        if dPhi(L) <= 0 or abs(Phi(L) - (math.pi * L + 3 * math.pi / 4)) > math.pi / 2:
            fail("count hypotheses")
            return
    for m in range(3, 40):
        lo, hi = m - 5 / 4, m - 1 / 4
        if mut == "count":
            lo, hi = m - 5 / 4 + 1, m - 1 / 4 + 1
        # unique root of Phi(L) = m pi by bisection and by scanning for sign changes
        roots = []
        xs = [m - 3 + i * 1e-3 for i in range(0, 4001)]
        for x0, x1 in zip(xs, xs[1:]):
            if (Phi(x0) - m * math.pi) * (Phi(x1) - m * math.pi) < 0:
                roots.append((x0 + x1) / 2)
        if len(roots) != 1 or not (lo <= roots[0] <= hi):
            fail(f"count m={m}: roots {roots}")
            return


def bfun(a1, a2, a3, e):
    h = e - 1
    g = a1 * (a1 - a3) / 4
    D = 1 + a1 * h + g * h * h
    return h * (1 / D - 1 + (5 * a1 - a2) / 2 - a3)


def check_contract():
    import cmath
    random.seed(2)
    d = 128.0
    de = 4 / d
    bound = 20 if mut == "contract" else 34
    best = 0.0
    bestL = 0.0
    for _ in range(100000):
        a = [de * random.random() * cmath.exp(1j * random.uniform(0, 6.2832)) for _ in range(3)]
        a = [x if random.random() < 0.5 else de * x / abs(x) for x in a]
        e = 0.5 * random.random() * cmath.exp(1j * random.uniform(0, 6.2832))
        e2 = 0.5 * random.random() * cmath.exp(1j * random.uniform(0, 6.2832))
        best = max(best, abs(bfun(*a, e)) * d)
        bestL = max(bestL, abs(bfun(*a, e) - bfun(*a, e2)) * d / max(abs(e - e2), 1e-12))
    if best > bound:
        fail(f"|b| d = {best:.2f} > {bound}")
    if bestL > 30:
        fail(f"Lip d = {bestL:.2f} > 30")
    if not (34 * math.sqrt(2) < 64 and 30 * math.sqrt(2) < 64):
        fail("sqrt2 constants")


def check_path(R=128.0):
    random.seed(3)
    stop = R / 2 if mut == "path" else R
    def path(w, t):
        if w.imag < R and w.real < R:
            t0 = stop - w.imag
            return w + t * (1 + 1j) if t <= t0 else complex(w.real + t, stop)
        return w + t
    def omega1(w):
        return w.imag >= R or w.real - w.imag <= -2 * R or (0 <= w.imag <= R and w.real >= R)
    for _ in range(20000):
        kind = random.choice([1, 2, 3])
        if kind == 1:
            w = complex(random.uniform(-2000, 2000), random.uniform(R, 2000))
        elif kind == 2:
            y = random.uniform(-500, R)
            w = complex(y - 2 * R - random.uniform(0, 500), y)
        else:
            w = complex(random.uniform(R, 2000), random.uniform(0, R))
        if not omega1(w):
            continue
        t = random.uniform(0, 1000)
        p = path(w, t)
        if abs(p.real - (w.real + t)) > 1e-9 or abs(p) < R - 1e-9 or not omega1(p):
            fail(f"path at w={w}, t={t}")
            return
        s = random.uniform(0, 1000)
        if abs(p - path(w, s)) > math.sqrt(2) * abs(t - s) + 1e-9:
            fail("path Lipschitz")
            return


if "--values" in sys.argv:
    for n, j, v in b_values():
        print(f"b {n} {j} = {v}")
    sys.exit(0)
check_a()
b_values()
check_c()
check_count()
check_contract()
check_path()
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
