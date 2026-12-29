#!/usr/bin/env python3
"""mode_reaction_check.py: the shift map at finite D leaves a remainder of order e (#1326; notes/MODE_REACTION.md, proof/A_all_modes_shift.md section 5).

Physical form: s = r^2/(2n), D = (1/c) d_t, kappa = D phi, zeta = phi_s, E = c_s/c, e = 1/(D - 2), e1 = e/(1 - e),
    D kappa = (1 + e) zeta + 2 e s zeta_s + 2 e s E zeta,                       (wave)
    E + 2 e1 (s E)_s = S/2 + 2 e1 s E (S/2 - E),  S = kappa^2 + 2 e s zeta^2,    (metric)
    D E = kappa zeta (1 - e + 2 e s E),                                          (momentum constraint)
and [d_s, D] = -E D.  A test field u obeys tau = D^2 u - (1 + e) u_s - 2 e s u_ss - 2 e s E u_s = 0.  The map of D = infinity,
    p = D f + kappa a,  g = D a + kappa f / 2,  f = D u,  a_s = (kappa^2 a + kappa D f - f D kappa) / 2,
gives, for the linearized wave equation rho1 and metric equation rho2 (p = delta phi, g = delta c / c, eps = g_s, dkappa = D p - g kappa),
    rho1 = D(dkappa) - g D kappa - [(1 + e) p_s + 2 e s p_ss + 2 e s (eps zeta + E p_s)] = D^2 tau + e R1,
    rho2 = eps + 2 e1 (eps + s eps_s) - [dS/2 + 2 e1 s (eps (S/2 - E) + E (dS/2 - eps))] = -kappa D tau / (2 (1 - e)) + e R2,
with R1, R2 polynomials in the jets of kappa, zeta, f = D u, w = D u_s, a and in E, s, e.  Jets: k_j = D^j kappa, z_j = D^j zeta, f_j = D^(j+1) u,
w_j = D^j u_s, a_j = D^j a, T(j, m) = D^j d_s^m tau.  The flow of each jet in s follows from [d_s, D] = -E D.

    mode_reaction_check.py                     the remainders of both equations after the tau parts are taken out are divisible by e; writes mode_reaction_R.txt; exit 0
                                               and [d_s, D] E = -E D E holds for the momentum constraint
    mode_reaction_check.py --mutate=sign|gauge|coef|mom   sign: g = D a - kappa f / 2; gauge: a_s without its last term; coef: p = 2 D f + kappa a; mom: the momentum
                                               constraint with (1 + e) in place of (1 - e): the integrability condition fails, exit 1
Checked symbolically (sympy)."""
import os
import pickle
import sys

import sympy as sp

mutate = next((v[9:] for v in sys.argv[1:] if v.startswith("--mutate=")), None)
assert mutate in (None, "sign", "gauge", "coef", "mom")
e, s = sp.symbols("e s", positive=True)
sig = sp.Rational(1, 2)
a2 = 2 * e / (1 - e)
Hs = sp.Symbol("H")


def sym(n, i): return sp.Symbol(f"{n}{i}")


def K(j): return sym("k", j)
def Z(j): return sym("z", j)
def F(j): return sym("f", j)
def W(j): return sym("w", j)
def A(j): return sym("a", j)
def T(j, m): return sp.Symbol(f"T{j}_{m}")


Fmom = K(0) * Z(0) * ((1 + e if mutate == "mom" else 1 - e) + 2 * e * s * Hs)
Sp = K(0) ** 2 + 2 * e * s * Z(0) ** 2
base = {
    K(0): Z(1) - Hs * K(0),
    Z(0): (K(1) - (1 + e) * Z(0) - 2 * e * s * Hs * Z(0)) / (2 * e * s),
    Hs: (Sp / 2 - (1 + a2) * Hs + a2 * s * Hs * (Sp / 2 - Hs)) / (a2 * s),
    F(0): W(1) - Hs * F(0),
    W(0): (F(1) - (1 + e) * W(0) - 2 * e * s * Hs * W(0) - T(0, 0)) / (2 * e * s),
    A(0): sig * (K(0) ** 2 * A(0) + K(0) * F(1) - (0 if mutate == "gauge" else 1) * F(0) * K(1)),
}


def Dsym(x):
    n = str(x)
    if x == Hs: return Fmom
    if n[0] in "kzfwa" and n[1:].isdigit(): return sym(n[0], int(n[1:]) + 1)
    if n[0] == "T": j, m = n[1:].split("_"); return T(int(j) + 1, int(m))
    raise ValueError(n)


def D(x):
    x = sp.sympify(x)
    return sum((sp.diff(x, v) * Dsym(v) for v in x.free_symbols if v not in (e, s)), sp.Integer(0))


cache = {}


def dsym(x):
    if x in cache: return cache[x]
    n = str(x)
    if x in base: r = base[x]
    elif n[0] == "T":
        j, m = map(int, n[1:].split("_")); r = T(0, m + 1) if j == 0 else D(dsym(T(j - 1, m))) - Hs * x
    else:
        j = int(n[1:]); r = D(dsym(sym(n[0], j - 1))) - Hs * x
    cache[x] = r
    return r


def ds(x):
    x = sp.sympify(x)
    return sp.diff(x, s) + sum((sp.diff(x, v) * dsym(v) for v in x.free_symbols if v not in (e, s)), sp.Integer(0))


def residuals():
    k0, k1, f0, f1, a0, z0 = K(0), K(1), F(0), F(1), A(0), Z(0)
    p = (2 if mutate == "coef" else 1) * f1 + k0 * a0
    g = A(1) + (-sig if mutate == "sign" else sig) * k0 * f0
    eps = ds(g)
    dk = D(p) - g * k0
    p_s = ds(p); p_ss = ds(p_s)
    rho1 = D(dk) - g * k1 - ((1 + e) * p_s + 2 * e * s * p_ss + 2 * e * s * (eps * z0 + Hs * p_s))
    e1 = e / (1 - e)
    dS = 2 * k0 * dk + 4 * e * s * z0 * p_s
    rho2 = eps + 2 * e1 * (eps + s * ds(eps)) - (dS / 2 + 2 * e1 * s * (eps * (Sp / 2 - Hs) + Hs * (dS / 2 - eps)))
    return rho1, rho2


def integrability():
    """d_s (D E) = D (d_s E) - E D E: the momentum constraint must be compatible with the metric equation and the wave equation"""
    r = sp.cancel(sp.together(ds(Fmom) - (D(dsym(Hs)) - Hs * Fmom)))
    print(f"  [{'ok' if r == 0 else 'FAIL'}] [d_s, D] E = -E D E holds for D E = kappa zeta (1 -/+ e + 2 e s E): residual {str(r)[:100]}")
    return r != 0


def main():
    rho1, rho2 = residuals()
    k0 = K(0)
    out, bad = [], int(integrability())
    for nm, rho, tpart in (("rho1", rho1, T(2, 0)), ("rho2", rho2, T(1, 0) * k0 / (2 * (e - 1)))):
        R = sp.expand(sp.cancel(sp.together(rho)))
        rest = sp.expand(sp.cancel(sp.together(R - tpart)))
        Tf = [v for v in rest.free_symbols if str(v)[0] == "T"]
        div = sp.cancel(sp.together(rest / e))
        ok = not Tf and sp.denom(div).subs(e, 0) != 0
        bad += not ok
        print(f"  [{'ok' if ok else 'FAIL'}] {nm} - (tau part) is divisible by e: {len(rest.args)} terms, T symbols left: {[str(v) for v in Tf]}")
        out.append((nm, rest))
    if mutate is None:
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "mode_reaction_R.txt"), "w") as f:
            f.write("# rho1 = D^2 tau + R1 and rho2 = -kappa D tau/(2(1 - e)) + R2, symbols k_j = D^j kappa, z_j = D^j zeta, f_j = D^(j+1) u, w_j = D^j u_s, a_j = D^j a, H = E\n")
            for nm, rest in out:
                f.write(f"{nm.replace('rho', 'R')} = {rest}\n")
                c1 = sp.expand(sp.cancel(sp.together(rest / e)).subs(e, 0))
                f.write(f"{nm.replace('rho', 'R')}_e1 = {c1}   # {len(c1.args)} terms, the coefficient of e at e -> 0\n")
    print("PASS" if not bad else f"{bad} FAILED")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
