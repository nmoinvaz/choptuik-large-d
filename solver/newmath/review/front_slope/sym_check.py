#!/usr/bin/env python3
"""sym_check.py: the point symmetries of phi_s = D^2 phi, c_s = sigma kappa^2 c, D = (1/c) d_t, kappa = D phi, by the prolongation formula (#1326 review).

    sym_check.py [--mutate=weight|eq|extra] [--show]

The system is phi_s = phi_tt/c^2 - phi_t c_t/c^3, c_s = sigma phi_t^2/c.  A vector field xi^t d_t + xi^s d_s + eta^phi d_phi + eta^c d_c has the prolonged
components eta^(phi,t^k) = D_t^k Q + xi^t p_(k+1) + xi^s D_t^k f1, eta^(phi,s) = D_s Q + xi^t D_t f1 + xi^s D_s f1 (Q the characteristic, mixed derivatives taken on the
system) and is a symmetry when pr X (phi_s - f1) = 0 and pr X (c_s - f2) = 0 on the system.  The equations are the coefficients of the jet monomials p1.., q1..
A general vector field is checked against the equations after the determining equations are reduced here in sympy by solving them one jet at a time
(the unknowns are functions of t, s, phi, c), without a list of generators taken from the note.  Exit 1 when a check fails; --mutate=extra adds d_c to the family, which must make it fail; --mutate=weight flips the sign of the c component of the relabeling; --mutate=eq changes the second equation to c_s = sigma phi_t^2/c^2, for which the family is not a symmetry."""
import sys

import sympy as sp

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
mut = kw.get("mutate")
t, s, sig = sp.symbols("t s sigma")
N = 6
p = sp.symbols(f"p0:{N + 1}"); q = sp.symbols(f"q0:{N + 1}")
XT, XS, EP, EC = (sp.Function(n)(t, s, p[0], q[0]) for n in ("XT", "XS", "EP", "EC"))
f1 = p[2] / q[0] ** 2 - p[1] * q[1] / q[0] ** 3
f2 = sig * p[1] ** 2 / (q[0] ** 2 if mut == "eq" else q[0])


def Dt(F):
    return sp.diff(F, t) + sum(sp.diff(F, p[k]) * p[k + 1] + sp.diff(F, q[k]) * q[k + 1] for k in range(N))


def Dtn(F, n):
    for _ in range(n): F = Dt(F)
    return F


F1 = [Dtn(f1, k) for k in range(N - 1)]; F2 = [Dtn(f2, k) for k in range(N - 1)]


def Ds(F):
    return sp.diff(F, s) + sum(sp.diff(F, p[k]) * F1[k] + sp.diff(F, q[k]) * F2[k] for k in range(N - 1))


def determining(XT, XS, EP, EC):
    Qp = EP - XT * p[1] - XS * f1; Qc = EC - XT * q[1] - XS * f2
    ep = lambda k: Dtn(Qp, k) + XT * p[k + 1] + XS * F1[k]
    ec = lambda k: Dtn(Qc, k) + XT * q[k + 1] + XS * F2[k]
    eps_ = Ds(Qp) + XT * Dt(f1) + XS * Ds(f1)
    ecs_ = Ds(Qc) + XT * Dt(f2) + XS * Ds(f2)
    L1 = eps_ - (sp.diff(f1, q[0]) * EC + sp.diff(f1, p[1]) * ep(1) + sp.diff(f1, p[2]) * ep(2) + sp.diff(f1, q[1]) * ec(1))
    L2 = ecs_ - (sp.diff(f2, q[0]) * EC + sp.diff(f2, p[1]) * ep(1))
    return L1, L2


def coefficients(L):
    num = sp.expand(sp.numer(sp.together(sp.expand(L))))
    jets = [x for x in list(p[1:N + 1]) + list(q[1:N + 1]) if num.has(x)]
    return [c for _, c in sp.Poly(num, *jets).terms()]


def refuted(rep):
    """True when the vector field with components rep is not a symmetry (some determining equation is nonzero)"""
    return any(sp.simplify(sp.expand(e.subs(rep).doit())) != 0 for e in EQS)


def main():
    global EQS
    bad = 0
    chk = lambda ok, txt: (print(f"  [{'ok' if ok else 'FAIL'}] {txt}"), ok)[1]
    L1, L2 = determining(XT, XS, EP, EC)
    EQS = [c for L in (L1, L2) for c in coefficients(L)]
    print(f"{len(EQS)} determining equations (coefficients of the monomials in p1..p{N}, q1..q{N})")
    # pass 1: every equation that is a unit multiple of one first or second derivative of an unknown
    sols = {}
    for e in sorted(EQS, key=lambda x: len(str(x))):
        e = sp.expand(e.subs(sols).doit())
        ds = sorted(e.atoms(sp.Derivative), key=str)
        if e != 0 and len(ds) == 1 and sp.Poly(e, ds[0]).degree() == 1 and e.count_ops() < 12:
            sols[ds[0]] = sp.solve(e, ds[0])[0]
    keys = {str(k) for k in sols if sols[k] == 0}
    need = {f"Derivative({U}(t, s, p0, q0), {v})" for U, vs in (("XT", ("p0", "s", "q0")), ("XS", ("p0", "q0", "t")), ("EP", ("q0", "t", "s", "(p0, 2)")), ("EC", ("p0", "s"))) for v in vs}
    bad += not chk(need <= keys, "pass 1: XT_p0 = XT_s = XT_c = 0, XS_p0 = XS_c = XS_t = 0, EP_c = EP_t = EP_s = EP_p0p0 = 0, EC_p0 = EC_s = 0 follow (so XT = f(t), XS = g(s), EP = a phi + b, EC = h(t, c))")
    f = sp.Function("f")(t); g = sp.Function("g")(s); h = sp.Function("h")(t, q[0]); a_, b_ = sp.symbols("a b")
    ans = {XT: f, XS: g, EP: a_ * p[0] + b_, EC: h}
    rest = [r for r in (sp.simplify(sp.expand(e.subs(ans).doit())) for e in EQS) if r != 0]
    print(f"  pass 2: {len(rest)} equations are left:")
    for r in rest: print("     ", sp.factor(r))
    hs = sp.solve(rest[2], h)[0]                                       # the c component of the weight equation
    print("     h =", hs)
    after = [sp.simplify(sp.expand(r.subs(h, hs).doit())) for r in rest]
    print("     the others then say:", [sp.factor(r) for r in after if r != 0])
    # h does not depend on s (EC_s = 0 from pass 1): g'' = 0; the last equation then gives a = 0
    bad += not chk(sp.simplify(sp.diff(hs, s)) == sp.diff(g, s, 2) / 2 * q[0], "h_s = c g''/2, so EC_s = 0 forces g'' = 0, g = lambda s + gamma")
    lam, gam, beta = sp.symbols("lambda gamma beta")
    last = sp.simplify(after[3].subs(g, lam * s + gam).doit()) if after[3] != 0 else 0
    bad += not chk(sp.simplify(last / (q[0] ** 2 * sig * q[0])) == -2 * a_, "the last equation is -2 a sigma c^3 = 0 once h is eliminated: a = 0")
    gen = {XT: f, XS: lam * s + gam, EP: beta, EC: q[0] * (lam / 2 - sp.diff(f, t))}
    if mut == "weight": gen[EC] = q[0] * (lam / 2 + sp.diff(f, t))
    if mut == "extra": gen[EC] = gen[EC] + 1
    bad += not chk(not refuted(gen), "the family f(t) d_t + (lambda s + gamma) d_s + beta d_phi + c (lambda/2 - f') d_c satisfies all the equations")
    for name, extra in (("+ d_c", {EC: gen[EC] + 1}), ("+ s d_t", {XT: f + s}), ("+ phi d_phi", {EP: beta + p[0]}), ("+ c d_c", {EC: gen[EC] + q[0]})):
        rep = dict(gen); rep.update(extra); bad += not chk(refuted(rep), f"the family {name} is refuted")
    S = (t, 2 * s, 0, 0); coords = (t, s, p[0], q[0]); m = sp.Symbol("m")
    for name, vec, w in (("d_s", (0, 1, 0, 0), 2), ("d_phi", (0, 0, 1, 0), 0), ("s d_s + c/2 d_c", (0, s, 0, q[0] / 2), 0), ("t^m d_t - m t^(m-1) c d_c", (t ** m, 0, 0, -m * t ** (m - 1) * q[0]), 1 - m)):
        br = [sum(S[j] * sp.diff(vec[i], coords[j]) - vec[j] * sp.diff(S[i], coords[j]) for j in range(4)) for i in range(4)]
        bad += not chk(all(sp.simplify(br[i] + w * vec[i]) == 0 for i in range(4)), f"[S, X] = -w X with w = {w} for {name}, S = t d_t + 2 s d_s")
    print("FAIL" if bad else "PASS", f"({bad} failed)")
    return bad


sys.exit(1 if main() else 0)
