#!/usr/bin/env python3
"""The equations of outer_patch.py from the covariant ones, checked symbolically (sympy).

Metric -2 f du dv + r^2 dOmega_n with f, r and phi functions of u and v. Step 1 computes the Ricci tensor and the wave
operator from the metric for n = 2, 3, 4 and compares them with the forms in n below. Step 2, for a symbol n, puts
R_ab = 2 n d_a(phi) d_b(phi) and box(phi) = 0 into the four equations and the one left as a check.

usage: equations.py [--mutate=ricci|half|speed]   exit 1 when a line fails"""
import sys

import sympy as sp

u, v = sp.symbols("u v", real=True)
f, r, h = (sp.Function(c)(u, v) for c in "f r h".split())  # h: the scalar field
D = sp.diff
mutate = next((a[9:] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
bad = 0


def say(ok, text):
    global bad
    bad += not ok
    print("ok  " if ok else "FAIL", text)


def forms(n):
    """R_uu, R_uv, R_vv, R on the unit sphere's first angle, and box(h)"""
    ray = lambda a: -n / r * (D(r, a, 2) - D(r, a) * D(f, a) / f)  # noqa: E731
    uv = -n * D(r, u, v) / r - D(sp.log(f), u, v)
    ang = (n - 1) * (1 + 2 * D(r, u) * D(r, v) / f) + 2 * r * D(r, u, v) / f * (sp.Rational(3, 2) if mutate == "ricci" else 1)
    box = -2 / f * (D(h, u, v) + n / (2 * r) * (D(r, u) * D(h, v) + D(r, v) * D(h, u)))
    return ray(u), uv, ray(v), ang, box


def direct(n):
    th = sp.symbols(f"t1:{n + 1}")
    X = (u, v) + th
    g = sp.zeros(n + 2)
    g[0, 1] = g[1, 0] = -f
    w = r ** 2
    for i in range(n):
        g[i + 2, i + 2] = w
        w *= sp.sin(th[i]) ** 2
    gi = g.inv()
    N = range(n + 2)
    G = [[[sum(gi[a, d] * (D(g[d, b], X[c]) + D(g[d, c], X[b]) - D(g[b, c], X[d])) for d in N) / 2 for c in N] for b in N] for a in N]

    def ricci(b, c):
        return sum(D(G[a][b][c], X[a]) - D(G[a][b][a], X[c]) + sum(G[a][a][d] * G[d][b][c] - G[a][c][d] * G[d][b][a] for d in N) for a in N)
    root = f * r ** n
    box = sum(D(root * gi[a, b] * D(h, X[b]), X[a]) for a in (0, 1) for b in (0, 1)) / root
    return ricci(0, 0), ricci(0, 1), ricci(1, 1), ricci(2, 2), box


for n in (2, 3, 4):
    diff = [sp.simplify(a - b) for a, b in zip(direct(n), forms(sp.Integer(n)))]
    say(all(d == 0 for d in diff), f"n = {n}: R_uu, R_uv, R_vv, R_angle and the wave operator from the metric")

n = sp.symbols("n", positive=True)
half = n / 2 + (sp.Rational(1, 7) if mutate == "half" else 0)
_, _, _, ang, box = forms(n)
ruv = sp.solve(ang, D(r, u, v))[0]
huv = sp.solve(box, D(h, u, v))[0]
rvv = sp.solve(forms(n)[2] - 2 * n * D(h, v) ** 2, D(r, v, 2))[0]
ruu = sp.solve(forms(n)[0] - 2 * n * D(h, u) ** 2, D(r, u, 2))[0]


def on_shell(e):
    e = sp.expand(e.doit())
    for a, b in ((D(h, u, v), huv), (D(r, u, v), ruv), (D(r, v, 2), rvv), (D(r, u, 2), ruu)):
        e = e.subs(a, b)
    return sp.simplify(e)


b = -f / (2 * D(r, u) * D(r, v))
p, m = r * D(h, v) / D(r, v), r * D(h, u) / D(r, u)
g = (n - 1) * (b - 1)
K = r / (D(r, u) * u) * (2 if mutate == "speed" else 1)
out = lambda q: r / D(r, v) * D(q, v)  # noqa: E731  d/ds at fixed u
inn = lambda q: r / D(r, u) * D(q, u)  # noqa: E731  -K d/dtau + (1 - K) d/ds
for text, e in (("b_s = b (2 p^2 - g)", out(b) - b * (2 * p ** 2 - g)),
                ("m_s = m - g m - (n/2)(p + m)", out(m) - (m - g * m - half * (p + m))),
                ("K_s = K (1 - g)", out(K) - K * (1 - g)),
                ("(1 - K) p_s = K p_tau + p - g p - (n/2)(p + m)", inn(p) - (p - g * p - half * (p + m))),
                ("the one left out: (1 - K) b_s - K b_tau = b (2 m^2 - g)", inn(b) - b * (2 * m ** 2 - g))):
    say(on_shell(e) == 0, text)
s, tau = sp.log(r) - sp.log(-u), -sp.log(-u)
q = sp.Function("q")
y, z = sp.symbols("y z")
lhs = inn(q(s, tau)).doit()
rhs = ((1 - K) * D(q(y, z), y) - K * D(q(y, z), z)).subs({y: s, z: tau}).doit()
say(sp.simplify(lhs - rhs) == 0, "the ingoing derivative is (1 - K) d/ds - K d/dtau")
print("PASS" if not bad else f"{bad} FAILED")
sys.exit(bad > 0)
