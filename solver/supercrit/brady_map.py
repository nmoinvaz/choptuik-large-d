#!/usr/bin/env python3
"""The full coordinate map from this repository's CSS solutions at D = 4 (n = 2) to Brady's homothetic family
(P. R. Brady, PRD 51, 4168 (1995), gr-qc/9409035, Sec. II), checked symbolically.

Brady, retarded Bondi coordinates (Eq. (2.1)): ds^2 = -g gb du^2 - 2 g du dr + r^2 dOmega^2, x_B = r/|u| (u < 0),
psi = h(x_B) - kappa_B ln|u| (Eq. (2.8)), gamma = x_B h'(x_B) (Eq. (2.9)), G = 1 units (Eq. (2.3):
(ln g)_r = 4 pi r psi_r^2). His self-similar equations, with ' = d/dx_B:
    (2.10) (x gb)' = g     (2.11) x g' = 4 pi g gamma^2     (2.12) g - gb = 4 pi [2 kappa^2 x - (gb - 2x)(gamma^2 + 2 kappa gamma)]
    (2.13) x (gb - 2x) gamma' = 2 kappa x - gamma (g - 2x)
The overbars are lost in the arXiv PDF's text layer. They are restored here by consistency with his autonomous system
(2.16)-(2.20) (y = gb/g, z = x/gb: zdot = z(2 - 1/y), ydot = 1 - (4 pi gamma^2 + 1) y, (1 - 2z) gammadot =
2 kappa z - gamma (1/y - 2z)) and with his stationary point (2.24)/(3.1): g = 2x(1 + sqrt(4 pi) kappa),
gb = x(1 + sqrt(4 pi) kappa), y = 1/2, gamma = 1/sqrt(4 pi). This script checks that restoration too (part 1).

Ours (hp/src/model.rs, n = 2, d/dtau = 0): ds^2 = -alpha^2 dt^2 + b dr^2 + r^2 dOmega^2, x = r/(-t), c = alpha/sqrt(b),
    x c' = (n-1) c (b-1),  x b' = b (p^2+m^2) - (n-1) b (b-1),
    x (x-c) p' = G p - c p + (n/2) c (p+m),  x (x+c) m' = -G m + c m - (n/2) c (p+m),  G = (n-1) c (b-1),
with p + m = 2k r psi_r and p - m = 2k r (sqrt(b)/alpha) psi_t, k = sqrt(kappa_E/(2n)): the Hamiltonian constraint
G^t_t = kappa_E T^t_t in D = n + 2 gives this E2 exactly when p^2 + m^2 = (kappa_E/n) r^2 (psi_r^2 + b psi_t^2/alpha^2).
In Brady's units kappa_E = 8 pi, so k = sqrt(2 pi) at n = 2 (psi_here = sqrt(8 pi) psi_B, notes/SUPERCRITICAL.md 1).
A CSS field is psi_B = K tau + h(x), tau = -ln(-t).
E1-E4 do not contain the momentum constraint G_tr = kappa_E T_tr, n a_t/(r a) = kappa_E psi_t psi_r, which in these
variables is a_t = alpha (p^2 - m^2)/(2r) and, for CSS (a_t = x a_x/(-t)) with E2, the algebraic relation
    M = (n-1)(b-1) - p^2 - m^2 + (c/x)(p^2 - m^2) = 0.
Along E1-E4, x M' = -(n-1) b M (check 2b), so M = 0 is invariant and M != 0 is the mode M ~ x^-(n-1)b that grows
toward the centre: the self-similar "central mass" of notes/SUPERCRITICAL.md 3.5 violates the momentum constraint.

The map (derived by hand, checked here): u = -r F(x) with (ln x F)' = 1/(x + c), so that u is constant on outgoing
rays dr/dt = +c (dx/dtau = x + c); then
    x_B = 1/F,  gb = -1/u_r = 1/(F + x F'),  g = -alpha^2 u_r/u_t^2 = c^2 b (F + x F')/(x^4 F'^2),
    gamma = r d_r psi|_u = r psi_r + (r/c) psi_t = p/sqrt(2 pi),  kappa_B = K = [c (p - m)/x - (p + m)]/(2 sqrt(2 pi)).
F is fixed up to a constant factor, which is Brady's u -> lambda u symmetry (his Eq. (2.2) fixes it at a regular
centre).

Checks (exit 1 on failure):
 1. Brady's (3.1) solves (2.10)-(2.13) as restored, and (2.10)-(2.13) give his (2.18)-(2.20).
 2. kappa_B = K is constant on our CSS equations (the scalar's integrability condition).
 2b. x M' = -(n-1) b M along E1-E4 for every n (M as above).
 3. Under the map, (2.10)-(2.13) hold identically on our CSS equations with M = 0 (every CSS solution of the Einstein
    equations, any kappa). Without M = 0, (2.11) and (2.12) are left with residuals proportional to M (printed).
 4. Our stationary solution p = -m = 1/sqrt2, b = 2, c = kappa_c x maps to (3.1) with kappa_B = kappa_c/sqrt(4 pi).
 5. The field's sign flipped, p = -m = -1/sqrt2, maps to Brady's other stationary point (gamma_- = -1/sqrt(4 pi),
    gb = x_B (1 - sqrt(4 pi) kappa_B)) with kappa_B = -kappa_c/sqrt(4 pi) < 0, the image of (3.1) under psi -> -psi.

    python3 brady_map.py
    python3 brady_map.py --mutate=norm      # gamma = p/sqrt(4 pi) (wrong field normalization): must FAIL
    python3 brady_map.py --mutate=ingoing   # u constant on ingoing rays, (ln x F)' = 1/(x - c): must FAIL
"""
import sys
import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ok = True
pi = sp.pi
s4 = sp.sqrt(4 * pi)


def brady(xB, g, gb, gam, kap, d):
    """residuals of Brady's (2.10)-(2.13); d is d/dx_B"""
    return [d(xB * gb) - g,
            xB * d(g) - 4 * pi * g * gam ** 2,
            g - gb - 4 * pi * (2 * kap ** 2 * xB - (gb - 2 * xB) * (gam ** 2 + 2 * kap * gam)),
            xB * (gb - 2 * xB) * d(gam) - (2 * kap * xB - gam * (g - 2 * xB))]


# ---- 1. Brady's equations as restored: his stationary solution and his autonomous system
X, kB = sp.symbols("x_B kappa_B", positive=True)
A = 1 + s4 * kB
r1 = [sp.simplify(e) for e in brady(X, 2 * X * A, X * A, 1 / s4, kB, lambda e: sp.diff(e, X))]
print("1. Brady (3.1) in (2.10)-(2.13):", r1)
ok &= all(e == 0 for e in r1)
gf, gbf, gmf = (sp.Function(nm)(X) for nm in ("g", "gb", "gamma"))
R = brady(X, gf, gbf, gmf, kB, lambda e: sp.diff(e, X))
sol = sp.solve([R[0], R[1], R[3]], [sp.diff(gbf, X), sp.diff(gf, X), sp.diff(gmf, X)], dict=True)[0]
y, z = gbf / gf, X / gbf
ydot = sp.simplify((X * sp.diff(y, X)).subs(sol))
zdot = sp.simplify((X * sp.diff(z, X)).subs(sol))
gdot = sp.simplify((X * sp.diff(gmf, X)).subs(sol))
a1 = [sp.simplify(zdot - z * (2 - 1 / y)), sp.simplify(ydot - (1 - (4 * pi * gmf ** 2 + 1) * y)),
      sp.simplify((1 - 2 * z) * gdot - (2 * kB * z - gmf * (1 / y - 2 * z)))]
print("   (2.10), (2.11), (2.13) give (2.18)-(2.20):", a1)
ok &= all(e == 0 for e in a1)

# ---- our CSS equations at n = 2
x, kc = sp.symbols("x kappa_c", positive=True)
b, c, p, m, F = sp.symbols("b c p m F", positive=True)
n = 2
G = (n - 1) * c * (b - 1)
der = {c: (n - 1) * c * (b - 1) / x,
       b: (b * (p ** 2 + m ** 2) - (n - 1) * b * (b - 1)) / x,
       p: (G * p - c * p + sp.Rational(n, 2) * c * (p + m)) / (x * (x - c)),
       m: (-G * m + c * m - sp.Rational(n, 2) * c * (p + m)) / (x * (x + c))}
Lp = 1 / (x - c) if mut == "ingoing" else 1 / (x + c)       # (ln x F)'
der[F] = F * (Lp - 1 / x)


def D(e):
    """d/dx along a CSS solution (state variables b, c, p, m and F)"""
    return sp.diff(e, x) + sum(sp.diff(e, v) * dv for v, dv in der.items())


k = sp.sqrt(2 * pi)
K = (c * (p - m) / x - (p + m)) / (2 * k)
dK = sp.simplify(D(K))
print("2. d kappa_B/dx on our CSS equations:", dK)
ok &= dK == 0
nn = sp.Symbol("n", positive=True)
bn, cn, pn, mn = sp.symbols("b c p m", positive=True)
Gn = (nn - 1) * cn * (bn - 1)
dern = {cn: (nn - 1) * cn * (bn - 1) / x, bn: (bn * (pn ** 2 + mn ** 2) - (nn - 1) * bn * (bn - 1)) / x,
        pn: (Gn * pn - cn * pn + nn / 2 * cn * (pn + mn)) / (x * (x - cn)),
        mn: (-Gn * mn + cn * mn - nn / 2 * cn * (pn + mn)) / (x * (x + cn))}
Mn = (nn - 1) * (bn - 1) - pn ** 2 - mn ** 2 + (cn / x) * (pn ** 2 - mn ** 2)
dMn = sp.diff(Mn, x) + sum(sp.diff(Mn, v) * dv for v, dv in dern.items())
r2b = sp.simplify(x * dMn + (nn - 1) * bn * Mn)
print("2b. x M' + (n-1) b M along E1-E4, any n:", r2b)
ok &= r2b == 0

# ---- 3. the map
Fp = der[F]
xB = 1 / F
gb = 1 / (F + x * Fp)
g = c ** 2 * b * (F + x * Fp) / (x ** 4 * Fp ** 2)
gam = p / (sp.sqrt(4 * pi) if mut == "norm" else k)
dxB = D(xB)
dB = lambda e: D(e) / dxB
res3 = brady(xB, g, gb, gam, K, dB)
r3x = [sp.factor(sp.together(e)) for e in res3]
M2 = (n - 1) * (b - 1) - p ** 2 - m ** 2 + (c / x) * (p ** 2 - m ** 2)
print("3. without the momentum constraint, residual / M:", [sp.simplify(e / M2) for e in r3x])
bM = sp.solve(M2, b)[0]
r3 = [sp.simplify(sp.factor(sp.together(e.subs(b, bM)))) for e in res3]
print("   Brady (2.10)-(2.13) under the map, on our CSS equations with M = 0:", r3)
ok &= all(e == 0 for e in r3)

# ---- 4., 5. the stationary solution (exact at every n; here n = 2)
for sgn, want in ((1, 1 / s4), (-1, -1 / s4)):
    st = {p: sgn / sp.sqrt(2), m: -sgn / sp.sqrt(2), b: 2, c: kc * x}
    stat = [sp.simplify(sp.diff(st[v], x) - der[v].subs(st)) for v in (b, c, p, m)]
    stat.append(sp.simplify(M2.subs(st)))
    kb = sp.simplify(K.subs(st))
    # F for the stationary solution: (ln x F)' = 1/(x + kappa_c x) -> x F = x^{1/(1+kappa_c)}, F = x^{-kappa_c/(1+kappa_c)}
    Fs = x ** (-kc / (1 + kc))
    chkF = sp.simplify(sp.diff(sp.log(x * Fs), x) - Lp.subs(st))
    sub = dict(st)
    sub[F] = Fs
    gs, gbs, xBs = (sp.simplify(e.subs(sub)) for e in (g, gb, xB))
    yv, zv, gv = sp.simplify(gbs / gs), sp.simplify(xBs / gbs), sp.simplify(gam.subs(st))
    Av = 1 + sgn * s4 * kb                     # Brady's stationary points: gb = x_B (1 +- sqrt(4 pi) kappa_B)
    c31 = [sp.simplify(gs - 2 * xBs * Av), sp.simplify(gbs - xBs * Av)]
    print(f"{4 if sgn > 0 else 5}. stationary solution, p = -m = {sgn}/sqrt2: residuals of E1-E4 and M {stat}; (ln xF)' check {chkF};"
          f" kappa_B = {kb}; y = {yv}, z = {zv}, gamma = {gv}; g - 2x_B(1 +- sqrt(4pi) kappa_B), gb - x_B(...) = {c31}")
    ok &= all(e == 0 for e in stat) and chkF == 0 and sp.simplify(gv - want) == 0 and all(e == 0 for e in c31)
    ok &= sp.simplify(kb - sgn * kc / s4) == 0 and sp.simplify(yv - sp.Rational(1, 2)) == 0
    ok &= sp.simplify(zv - 1 / (1 + sgn * s4 * kb)) == 0
print("class boundary: 4 pi kappa_B^2 = 1  <=>  kappa_c^2 = 1")
print("PASS" if ok else "FAIL", f"(mutation: {mut})" if mut else "")
sys.exit(0 if ok else 1)
