"""#1308: sympy check of the statements of lean/DSS/EEGProfile.lean (FORMAL.md row 25).

Shares no code with the Lean proof. Every form is written from notes/EEG_PROFILE.md §2, not from the Lean file, as an
exact rational function of z = e^{i theta}, s = e^{i delta/2} and q (conjugation on the unit circle is z -> 1/z,
s -> 1/s, with q, A real), and compared with exact sympy arithmetic:

  R   A (cos t + q cos(t + d)) / D,   D = 1 + q^2 + 2 q cos(2t + d)
  H   A Re[1 / h],  h = e^{-it} + q e^{id} e^{it};   h'' + h = 0;   g = 1/h:  g g'' = 2 g'^2 + g^2
  F   the first N = 5 terms of sum A (-q)^k cos((2k+1) t + k d), plus the exact remainder
      Re[A z (-w z^2)^N / (1 + w z^2)], w = q e^{id}, equal R
  E   A [(1+q) cos p cos(d/2) + (1-q) sin p sin(d/2)] / [(1+q)^2 cos^2 p + (1-q)^2 sin^2 p], p = t + d/2,
      and A Re[e^{-id/2} / (e^{-ip} + q e^{ip})]
  P   A (cos t + q cos(t + d)) P_q(2t + d + pi) / (1 - q^2),  P_r(x) = (1 - r^2) / (1 - 2 r cos x + r^2)
  ODE (d^2/dt^2 + 1) [D R] = 0

    python3 sympy_1308.py                 exit 0 when every check passes
    python3 sympy_1308.py --mutate=NAME   change one thing on purpose; must exit 1
"""
import sys

import sympy as sp

MUTATIONS = ("sign_q", "fourier_phase", "ellipse", "poisson", "ode", "nonlinear", "remainder")
mutate = None
for a in sys.argv[1:]:
    if a.startswith("--mutate="):
        mutate = a.split("=", 1)[1]
        if mutate not in MUTATIONS:
            sys.exit(f"unknown mutation {mutate}; one of {MUTATIONS}")

z, s, q, A = sp.symbols("z s q A", nonzero=True)
I = sp.I
failures = []


def check(name, ok):
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        failures.append(name)


def zero(expr):
    return sp.cancel(sp.together(expr)) == 0


def conj(x):
    return x.subs({z: 1 / z, s: 1 / s, I: -I}, simultaneous=True)


def Re(x):
    return (x + conj(x)) / 2


def cosx(u):  # cos of an angle whose exponential is u
    return (u + 1 / u) / 2


def sinx(u):
    return (u - 1 / u) / (2 * I)


e = s ** 2                       # e^{i delta}
w = q * e
qq = -q if mutate == "sign_q" else q

D = 1 + q ** 2 + 2 * q * cosx(z ** 2 * e)
num = cosx(z) + qq * cosx(z * e)
R = A * num / D

# H
h = 1 / z + w * z
H = A * Re(1 / h)
check("R = H", zero(R - H))

# F: partial sum plus exact remainder
N = 5
ph = 1 if mutate == "fourier_phase" else 0
Fsum = sum(A * (-q) ** k * cosx(z ** (2 * k + 1) * e ** (k + ph)) for k in range(N))
rem = Re(A * z * (-w * z ** 2) ** N / (1 + w * z ** 2))
if mutate == "remainder":
    rem = Re(A * z * (-w * z ** 2) ** (N + 1) / (1 + w * z ** 2))
check("R = F (5 terms) + exact remainder", zero(R - (Fsum + rem)))

# E
u = z * s                        # e^{i p}
c_p, s_p = cosx(u), sinx(u)
c_h, s_h = cosx(s), sinx(s)
sec = (1 + q) if mutate == "ellipse" else (1 - q)
E1 = A * ((1 + q) * c_p * c_h + sec * s_p * s_h) / ((1 + q) ** 2 * c_p ** 2 + (1 - q) ** 2 * s_p ** 2)
check("R = E (quotient)", zero(R - E1))
E2 = A * Re((1 / s) / (1 / u + q * u))
check("R = E (Re[e^{-id/2} G_q(p)])", zero(R - E2))

# P: cos(x + pi) = -cos x, so P_q(2t + d + pi) has +2q cos(2t + d) below
cx = cosx(z ** 2 * e) * (1 if mutate == "poisson" else -1)
P = (1 - q ** 2) / (1 - 2 * q * cx + q ** 2)
check("R = P", zero(R - A * num * P / (1 - q ** 2)))


# derivatives in theta: d/dt z = i z, s constant
def d(x):
    return sp.cancel(I * z * sp.diff(x, z))


DR = D * R
sgn = -1 if mutate == "ode" else 1
check("(d^2 + 1)[D R] = 0", zero(d(d(DR)) + sgn * DR))
check("h'' + h = 0", zero(d(d(h)) + h))
g = 1 / h
sg = -1 if mutate == "nonlinear" else 1
check("g g'' = 2 g'^2 + g^2", zero(g * d(d(g)) - (2 * d(g) ** 2 + sg * g ** 2)))

if failures:
    print("FAILED:", ", ".join(failures))
    sys.exit(1)
print("all checks pass")
