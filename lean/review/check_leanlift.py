#!/usr/bin/env python3
"""Independent check of the statements of lean/DSS/EchoFreeLift*.lean (#1329, proof/FORMAL.md rows 97 to 99).

It shares only the statements with the Lean files: sympy and mpmath, no Lean code and no data of the repository.

(a) item 1, the inverse algebra: along w' = (1+w)(q-1)/x, psi' = n (1+w)(w-(1+w)psi)/(x w (w+2)) the fields
    c = x (1+w), b = 1 + q/(n-1), p = a psi/w, m = -a (2-psi)/(w+2), q = 2a^2 (2w(1-psi)-psi^2)/(w(w+2)) solve
    E1 to E4 and M = 0 (sympy, exact), and psi' is the plane field times w'.
(b) items 2 and 4, the lift of the analytic slow curve through the cone: psi_0 = w s(w) from the series recursion,
    x(w) = x_c exp(int_0^w G), G = 1/((1+w)(q-1)); the fields of x solve E1 to E4 and M = 0, also at w = 0 and w < 0,
    and E3 at the cone reduces to s(0) = N/(N-1).
(c) item 5, flatness: a function w^N (N not whole) is not C^K, K > N, while w^m (m whole) is.

Run: python3 check_leanlift.py            exit 0 when all hold
     python3 check_leanlift.py --mutate=NAME   exit 1 (e3, psi_sign, G_sign, kappa, cone, integerN, M_sign)
"""
import sys
import sympy as sp
import mpmath as mp

MUT = ""
for arg in sys.argv[1:]:
    if arg.startswith("--mutate="):
        MUT = arg.split("=", 1)[1]
fails = []


def check(name, ok):
    print(("ok   " if ok else "FAIL ") + name)
    if not ok:
        fails.append(name)


# (a) item 1 -------------------------------------------------------------------------------------------------------
x, w, psi, a, n = sp.symbols("x w psi a n", positive=True)
g = 2 * w * (1 - psi) - psi ** 2
q = 2 * a ** 2 * g / (w * (w + 2))
b = 1 + q / (n - 1)
c = x * (1 + w)
p = a * psi / w
m = -a * (2 - psi) / (w + 2)
if MUT == "M_sign":
    m = a * (2 - psi) / (w + 2)
wp = (1 + w) * (q - 1) / x
psip = n * (1 + w) * (w - (1 + w) * psi) / (x * w * (w + 2))
if MUT == "psi_sign":
    psip = -psip
D = lambda f: sp.diff(f, x) + sp.diff(f, w) * wp + sp.diff(f, psi) * psip
half = sp.Rational(1, 2) if MUT != "e3" else sp.Rational(1, 3)
zero = lambda e: sp.simplify(sp.together(e)) == 0
check("E1", zero(x * D(c) - (n - 1) * c * (b - 1)))
check("E2", zero(x * D(b) - b * (p ** 2 + m ** 2) + (n - 1) * b * (b - 1)))
check("E3", zero(x * (x - c) * D(p) - ((n - 1) * c * (b - 1) * p - c * p + n * half * c * (p + m))))
check("E4", zero(x * (x + c) * D(m) - (-(n - 1) * c * (b - 1) * m + c * m - n * half * c * (p + m))))
check("M=0", zero((n - 1) * (b - 1) - p ** 2 - m ** 2 + c / x * (p ** 2 - m ** 2)))
check("beta=a", zero(((c - x) * p - (c + x) * m) / (2 * x) - a))
# psi' is the plane field times w' (kappa = 2a^2/(1-2a^2), N = n/(2(1-2a^2)))
kap = 2 * a ** 2 / (1 - 2 * a ** 2)
NN = n / (2 * (1 - 2 * a ** 2))
field = 2 * NN * ((1 + w) * psi - w) / (w * (w + 2) + kap * (w + psi) ** 2)
check("psi' = planeField * w'", zero(psip - field * wp) if MUT != "psi_sign" else zero(-psip - field * wp) is False)

# (b) the lift through the cone -------------------------------------------------------------------------------------
mp.mp.dps = 50
nn = sp.Rational(2)
NNv = sp.Rational(5, 2)                      # n/2 < N, N not whole
av2 = (2 * NNv - nn) / (4 * NNv)             # a^2 = (2N - n)/(4N), so 2a^2 = 1 - n/(2N)
kapv = 2 * NNv / nn - 1
if MUT == "kappa":
    kapv = kapv + 1
J = 30
A = sp.symbols("A1:%d" % (J + 1))
W = sp.symbols("W")
psis = sum(A[j - 1] * W ** j for j in range(1, J + 1))
res = sp.expand((W * (W + 2) + kapv * (W + psis) ** 2) * sp.diff(psis, W) - 2 * NNv * ((1 + W) * psis - W))
sol = {}
for j in range(1, J + 1):
    cj = res.coeff(W, j).subs(sol)
    s_ = sp.solve(cj, A[j - 1])
    sol[A[j - 1]] = s_[0]
coef = [mp.mpf(0)] + [mp.mpf(sp.Rational(sol[A[j - 1]]).p) / mp.mpf(sp.Rational(sol[A[j - 1]]).q) for j in range(1, J + 1)]
if MUT == "cone":
    coef[1] = coef[1] * mp.mpf("1.01")
nf, Nf, af = mp.mpf(2), mp.mpf(5) / 2, mp.sqrt(mp.mpf(3) / 10)
S = lambda t: sum(coef[j + 1] * t ** j for j in range(J))
qs = lambda t: 2 * af ** 2 * (2 * (1 - t * S(t)) - t * S(t) ** 2) / (t + 2)
sgn = -1 if MUT == "G_sign" else 1
Gf = lambda t: sgn / ((1 + t) * (qs(t) - 1))
xc = mp.mpf(1)
xw = lambda t: xc * mp.exp(mp.quad(Gf, [0, t]))
cw_ = lambda t: xw(t) * (1 + t)
bw_ = lambda t: 1 + qs(t) / (nf - 1)
pw_ = lambda t: af * S(t)
mw_ = lambda t: -af * (2 - t * S(t)) / (t + 2)


def residuals(t):
    X = xw(t)
    dx = mp.diff(xw, t)
    d = lambda f: mp.diff(f, t) / dx
    C, B, P, M = cw_(t), bw_(t), pw_(t), mw_(t)
    e1 = X * d(cw_) - (nf - 1) * C * (B - 1)
    e2 = X * d(bw_) - B * (P ** 2 + M ** 2) + (nf - 1) * B * (B - 1)
    e3 = X * (X - C) * d(pw_) - ((nf - 1) * C * (B - 1) * P - C * P + nf / 2 * C * (P + M))
    e4 = X * (X + C) * d(mw_) - (-(nf - 1) * C * (B - 1) * M + C * M - nf / 2 * C * (P + M))
    mc = (nf - 1) * (B - 1) - P ** 2 - M ** 2 + C / X * (P ** 2 - M ** 2)
    be = ((C - X) * P - (C + X) * M) / (2 * X) - af
    return max(abs(e1), abs(e2), abs(e3), abs(e4), abs(mc), abs(be))


for t in ["-0.01", "-0.005", "0", "0.005", "0.01"]:
    r = residuals(mp.mpf(t))
    print("   residual", t, mp.nstr(r, 5))
    check("lift residual at w = %s < 1e-10" % t, r < mp.mpf("1e-10"))
check("s(0) = N/(N-1)", abs(coef[1] - Nf / (Nf - 1)) < mp.mpf("1e-30"))
check("x(w) decreasing through the cone (dx/dw < 0)", mp.diff(xw, mp.mpf(0)) < 0)

# (c) flatness ------------------------------------------------------------------------------------------------------
Nflat = 2 if MUT == "integerN" else mp.mpf("2.5")
K = 3
wz = sp.symbols("wz", positive=True)
d3 = sp.lambdify(wz, sp.diff(wz ** sp.nsimplify(str(Nflat)), wz, K), "mpmath")
check("w^N with N not whole is not C^K: |z'''| grows as w -> 0", abs(d3(mp.mpf("1e-10"))) > 100 * abs(d3(mp.mpf("1e-4"))))

print("exit", 1 if fails else 0)
sys.exit(1 if fails else 0)
