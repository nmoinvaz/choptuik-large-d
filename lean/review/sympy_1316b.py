#!/usr/bin/env python3
"""#1316: the split of the linearized system into fast and slow components behind Lemma B6' (proof/C_selection.md
12; proof/FORMAL.md row 15). Linear one-harmonic case (b = 1, c a constant, p = m = 0 in the background, harmonic mu,
s = i mu omega), where the linearized E3, E4 are

    x (x - c) p' = -s x p - c p + (n/2) c (p + m),      x (x + c) m' = -s x m + c m - (n/2) c (p + m).

With the fast component a = u = p + m, the note takes the slow component v = p - m and writes v' = R a + S v with R, S
bounded uniformly in n. Checks:
 (a) v' contains the term n c u/(x^2 - c^2): the coefficient R of a in v' = R a + S v is O(n), not bounded;
 (b) u' = n c^2 u/(x (x^2 - c^2)) + O(1), so the fast eigenvector has (du, dv) = (1, x/c)-direction (C_selection 3.2);
 (c) the shifted slow component w = v - (x/c) u has w' = R a + S w with R, S rational in x, s, c and free of n;
 (d) the shift is forced: w = v - kappa u has an n-free w' only for kappa = x/c.
Run from lean/:   ~/venv/bin/python review/sympy_1316b.py            exit 0
Mutations, each of which must exit 1:
    --mutate=literal    the note's literal v = p - m taken as the slow component in (c)
    --mutate=sign       w = v + (x/c) u
    --mutate=nodrop     (a) asserted false, i.e. that R is free of n for v = p - m
"""
import sys
import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
n, x, c, s, p, m, kap = sp.symbols("n x c s p m kappa")
ok = True


def check(name, cond):
    global ok
    print(("ok   " if cond else "FAIL ") + name)
    ok &= bool(cond)


pp = (-s * x * p - c * p + n / 2 * c * (p + m)) / (x * (x - c))
mp = (-s * x * m + c * m - n / 2 * c * (p + m)) / (x * (x + c))
u, v = p + m, p - m
up, vp = sp.simplify(pp + mp), sp.simplify(pp - mp)   # u', v' as linear forms in (p, m)

U, V, W = sp.symbols("U V W")                          # u, v, w as independent coordinates
back = {p: (U + V) / 2, m: (U - V) / 2}                # p, m in terms of (u, v)


def in_uv(expr):
    return sp.expand(sp.simplify(expr.subs(back, simultaneous=True)))


vp_uv = in_uv(vp)
Rv = vp_uv.coeff(U, 1)                                 # v' = Rv u + Sv v
Sv = vp_uv.coeff(V, 1)
check("(a) v' = R a + S v: R = n c/(x^2 - c^2) + (n-free), so R depends on n",
      sp.simplify(sp.diff(Rv, n) - c / (x ** 2 - c ** 2)) == 0)
if mut == "nodrop":
    check("(a) [mutation] R is free of n", sp.diff(Rv, n) == 0)
up_uv = in_uv(up)
check("(b) u' = n c^2 u/(x (x^2 - c^2)) + (n-free)",
      sp.simplify(sp.diff(up_uv, n) - c ** 2 * U / (x * (x ** 2 - c ** 2))) == 0)

shift = {"literal": 0, "sign": -x / c}.get(mut, x / c)   # w = v - shift_coef u
wp_uv = in_uv(vp - shift * up) - sp.diff(shift, x) * (U)   # w' = v' - shift u' - shift' u, as a form in (u, v)
# w = V - shift*U, so V = W + shift*U
wp_uw = sp.expand(wp_uv.subs(V, W + shift * U))
Rw, Sw = wp_uw.coeff(U, 1), wp_uw.coeff(W, 1)
rest = sp.simplify(wp_uw - Rw * U - Sw * W)
check("(c) w = v - (x/c) u: w' = R u + S w with R, S free of n",
      rest == 0 and sp.diff(Rw, n) == 0 and sp.diff(Sw, n) == 0)

# (d) the shift is forced: kappa symbolic, n-part of w' vanishes only for kappa = x/c
wk = in_uv(vp - kap * up) - sp.diff(kap, x) * U if False else in_uv(vp - kap * up)
npart = sp.simplify(sp.diff(wk, n))
sol = sp.solve(sp.Eq(sp.expand(npart.subs(V, W + kap * U)).coeff(U, 1), 0), kap)
check("(d) the n-part of w' vanishes only for kappa = x/c", sol == [x / c])
print("PASS" if ok else "FAIL", "(mutation: %s)" % mut if mut else "")
sys.exit(0 if ok else 1)
