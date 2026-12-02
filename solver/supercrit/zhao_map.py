#!/usr/bin/env python3
"""The stationary solution of notes/SUPERCRITICAL.md 1 against Zhao's D-dimensional type-k family (#359, item 6).

W. Zhao, arXiv:1503.00666, Sec. 2 and App. B, reduces the homothetic Einstein-scalar system in n_Z = D dimensions with
phi = int gamma(s)/s ds - k ln|u| (Bondi coordinates, ds^2 = -g gb du^2 - 2 g du dr) to an autonomous system in
x = log(r/|u|), y = gb/g, z = r/(u gb), Eqs. (2.11)-(2.14), with fixed points (2.17) and metric (B.3)-(B.4).
Ours (n = D - 2): p = -m = 1/sqrt2, b = n/(n-1), c = kappa x, psi = -sqrt(n) kappa ln(-t), i.e.
    ds^2 = -alpha^2 dt^2 + b dr^2,  alpha = kappa sqrt(b) r/(-t).
Part 1 maps it to Zhao's variables with the retarded coordinate |u| = (-t)^q r^(1-q), q = kappa/(1 + kappa), and checks
    (a) u is null and the metric takes Zhao's Bondi form,
    (b) g, gb are Zhao's (B.3) with u read as |u|, n_Z = n + 2, k = sqrt(n) kappa,
    (c) Zhao's phi with gamma = sqrt(n_Z - 2) equals psi,
    (d) Zhao's field equations (2.6)-(2.9), as transcribed, hold on the u < 0 patch,
    (e) (z, y, gamma) with z = r/(|u| gb) is the fixed point (2.17) and solves (2.11)-(2.13),
    (f) Zhao's characteristic polynomial (B.1) in lambda_Z = lambda/q is a constant times our bracket
        (1 - kappa^2) lambda^2 - kappa^2 n lambda - 2 kappa^2 n  (y1_modes.py), since r/|u| = (r/(-t))^q.
Part 2 reports three statements of the paper against its own equations (printed, not pass/fail on our side):
    the sign of (B.1)'s roots for k^2 < n_Z - 2, the printed root formula (B.2), and (2.20) against (2.18)-(2.19).
Exit 1 if a check of Part 1 fails or a Part 2 reading is not reproduced.

    python3 zhao_map.py
    python3 zhao_map.py --mutate=k    # k = kappa instead of sqrt(n) kappa: (b), (c), (e), (f) must FAIL
    python3 zhao_map.py --mutate=b    # b = (n+1)/n: (b), (d) and (e) must FAIL
"""
import sys
import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ok = True


def check(name, expr):
    global ok
    e = sp.simplify(sp.powsimp(sp.expand_power_base(expr, force=True), force=True))
    good = e == 0
    ok &= good
    print(f"   {name}: {'0' if good else e}")
    return good


n, kap, r = sp.symbols("n kappa r", positive=True)
u, t = sp.symbols("u t", negative=True)
lam = sp.Symbol("lambda")
nZ = n + 2
k = kap if mut == "k" else sp.sqrt(n) * kap
b = (n + 1) / n if mut == "b" else n / (n - 1)
q = kap / (1 + kap)

print("Part 1: the stationary solution in Zhao's variables (n_Z = n + 2, k = sqrt(n) kappa)")
# t(u, r) from |u| = (-t)^q r^(1-q), u < 0
T = -((-u) ** (1 / q) * r ** (1 - 1 / q))
alpha = kap * sp.sqrt(b) * r / (-T)
tu, tr = sp.diff(T, u), sp.diff(T, r)
g_uu, g_ur, g_rr = -alpha ** 2 * tu ** 2, -alpha ** 2 * tu * tr, -alpha ** 2 * tr ** 2 + b
check("(a) g_rr in (u, r) (u null)", g_rr)
g = sp.simplify(-g_ur)                                   # -2 g du dr
gb = sp.simplify(-g_uu / g)                              # -g gb du^2
gB3 = sp.sqrt(nZ - 2) / (nZ - 3) * (k + sp.sqrt(nZ - 2)) * r / (-u)
gbB3 = (k + sp.sqrt(nZ - 2)) / sp.sqrt(nZ - 2) * r / (-u)
check("(b) g - (B.3) with |u|", g - gB3)
check("(b) gb - (B.3) with |u|", gb - gbB3)
phi = sp.sqrt(nZ - 2) * sp.log(r / (-u)) - k * sp.log(-u)
psi = -sp.sqrt(n) * kap * sp.log(-T)
U = sp.Symbol("U", positive=True)                       # |u|, so that the logs stay on the real branch
check("(c) phi - psi", sp.expand_log(((phi - psi).subs(u, -U)), force=True))
pr, pu = sp.diff(phi, r), sp.diff(phi, u)
check("(d) (2.6)", (nZ - 2) * sp.diff(g, r) / (r * g) - pr ** 2)
check("(d) (2.7)", sp.diff(gb / g, u) - 2 * r / ((nZ - 2) * g) * (pu ** 2 - gb * pu * pr))
check("(d) (2.8)", sp.diff(r ** (nZ - 3) * gb, r) - (nZ - 3) * g * r ** (nZ - 4))
check("(d) (2.9)", sp.diff(r ** (nZ - 2) * gb * pr, r) - 2 * r ** (nZ - 2) * sp.diff(pu, r)
      - (nZ - 2) * r ** (nZ - 3) * pu)
z, y, gam = sp.simplify(r / (-u * gb)), sp.simplify(gb / g), sp.simplify(r * pr)
zf = sp.sqrt(nZ - 2) / (k + sp.sqrt(nZ - 2))
check("(e) z - z_f of (2.17)", z - zf)
check("(e) y - (n_Z - 3)/(n_Z - 2)", y - (nZ - 3) / (nZ - 2))
check("(e) gamma - sqrt(n_Z - 2)", gam - sp.sqrt(nZ - 2))
check("(e) (2.11) at the point", z * (nZ - 2 - (nZ - 3) / y))
check("(e) (2.12) at the point", nZ - 3 - (gam ** 2 / (nZ - 2) + nZ - 3) * y)
check("(e) (2.13) at the point", ((nZ - 2) * k * z - ((nZ - 3) / y - (nZ - 2) * z) * gam) / (1 - 2 * z))
lZ = sp.Symbol("lambda_Z")
PB1 = lZ ** 2 + (nZ - 2) * (1 - zf) / (1 - 2 * zf) * lZ + 2 * (nZ - 2) / (1 - 2 * zf)
ours = (1 - kap ** 2) * lam ** 2 - kap ** 2 * n * lam - 2 * kap ** 2 * n
ratio = sp.simplify(sp.factor(PB1.subs(lZ, lam / q) / ours))
good = not ratio.has(lam) and ratio != 0
ok &= good
print(f"   (f) (B.1)(lambda/q) / our bracket = {ratio}: {'independent of lambda' if good else 'DEPENDS on lambda'}")

print("Part 2: three statements of the paper against its own equations")
zz, NN, kk = sp.symbols("z n_Z k", positive=True)
c0 = 2 * (NN - 2) / (1 - 2 * zz)                         # product of (B.1)'s roots
zf2 = sp.sqrt(NN - 2) / (kk + sp.sqrt(NN - 2))
prod_sign = sp.sign(sp.simplify(c0.subs(zz, zf2).subs({NN: 6, kk: 1})))   # k^2 = 1 < n_Z - 2 = 4
rd = prod_sign == -1
print(f"   (B.1) at n_Z = 6, k = 1 (k^2 < n_Z - 2): product of the roots has sign {prod_sign}, so one root is "
      f"positive and one negative; the paper says 'both positive' -> {'disagrees' if rd else 'agrees'}")
PB1z = lZ ** 2 + (NN - 2) * (1 - zz) / (1 - 2 * zz) * lZ + c0
printed = (NN - 2) * (1 - zz) / (2 * (2 * zz - 1)) + sp.sqrt(((NN - 2) ** 2 * (1 - 2 * zz) + 8 * (NN - 2) * (2 * zz - 1))
                                                            / (4 * (1 - 2 * zz) ** 2))
fixed = (NN - 2) * (1 - zz) / (2 * (2 * zz - 1)) + sp.sqrt(((NN - 2) ** 2 * (1 - zz) ** 2 + 8 * (NN - 2) * (2 * zz - 1))
                                                          / (4 * (1 - 2 * zz) ** 2))
vals = {NN: 6, zz: sp.Rational(2, 3)}
r_pr = sp.N(PB1z.subs(lZ, printed).subs(vals))
r_fx = sp.N(PB1z.subs(lZ, fixed).subs(vals))
rd2 = abs(r_pr) > 1e-6 and abs(r_fx) < 1e-12
print(f"   (B.2) as printed in (B.1) at n_Z = 6, z = 2/3: residual {r_pr:.4g}; with (1 - z)^2 for (1 - 2z): "
      f"{r_fx:.2g} -> {'printed root formula does not solve (B.1)' if rd2 else 'NOT reproduced'}")
A = 4 * kk ** 2 * (NN - 3) / (NN - 2) ** 2
M = sp.Matrix([[0, -(NN - 2)], [A, -(5 * kk ** 2 / (NN - 2) + NN - 3)]])
det220 = sp.simplify(-(NN - 2) * A)
const = sp.factor((NN - 3) / (NN - 2) - kk ** 2 * (NN - 3) / (NN - 2) ** 2)
rd3 = sp.simplify(M.det() - det220) != 0
print(f"   (2.18)-(2.19): det of the linear part {sp.factor(M.det())}, product of (2.20)'s eigenvalues "
      f"{sp.factor(det220)}; constant term of (2.19) {const} (zero only at k^2 = n_Z - 2) -> "
      f"{'(2.20) is not their spectrum' if rd3 else 'NOT reproduced'}")
ok &= bool(rd and rd2 and rd3)
print("PASS" if ok else "FAIL", f"(mutation: {mut})" if mut else "")
sys.exit(0 if ok else 1)
