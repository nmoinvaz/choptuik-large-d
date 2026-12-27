#!/usr/bin/env python3
"""shift_action.py: the two shifts of the equations acting on a stored state, and their derivatives at the state (#361, proof/A_all_modes_shifts.md).

The equations of A_all.md 1 in (tau, u), with Y, Z, E of weights 1, 2, 2 and c of weight 0, are invariant under the group of the maps
    (S_{b,s} f)(u, tau) = p^w f(p^2 u, tau + s + ln p),   p = 1/(1 + b e^tau),
b the blow-up time and s the phase of the echo (time translation t -> t - b and scaling, in the variables t = -e^-tau, R = u e^-2tau). At (b, s) = 0
    d/ds S f = f_tau,    d/db S f = -e^tau (2u f_u + w f + f_tau),
which for f = Y, Z are the modes lambda = 0 and lambda = 1 of A_all_modes_box.md 1. State of conv.py (float64, odd harmonics); E, c, Z from mode_pilot.fields.
Checks, each able to fail (exit 1):
  1 base      residual of the four equations on the unshifted state, at random points (the level the others are compared with)
  2 shifted   residual of the four equations for S_{b,s}(Y, Z, E, c) (the maps are symmetries), b, s = 0.07, 0.4: the fields are evaluated at the shifted point, their derivatives
              by a 5-point stencil of the shifted function itself, G, W, P formed from the shifted fields
  3 first     S_{eps b, eps s} f - f - eps (s f_tau - b e^tau (2u f_u + w f + f_tau)) is of order eps^2: the ratio of the errors at eps and eps/2 is 4
  4 linear    the two derivative fields satisfy the equations linearized about the state (own linearization, second derivatives of the series)
  5 domain    the cone and the flux at X' = 1.55 and 1.6: max c < X' on [0, X'], and the image of [0, X] under the dilation
  6 dilation  with (Pi, Psi) = (Y, e x Z), (Lambda_p y)(x) = p y(px): ||P_i Lambda_p y||^2 on [0, X'] = p^(2i + 1 - n) ||P_i y||^2 on [0, pX'] (exact, polynomials, n = 7)
    shift_action.py STATE.npz [--tol=1e-6] [--mutate=weight|lnp|bsign|one|nophase|dil]
weight: Z of weight 1 for the shift; lnp: time argument tau + s - ln p; bsign, one, nophase: the first-order formula with b e^tau of the wrong sign, without the
weight term w f, without f_tau in the b term; dil: the exponent n instead of n + 1 in the dilation identity. Float64; no np.longdouble."""
import sys
from math import comb

import numpy as np
from numpy.polynomial import polynomial as Pl

import conv
import mode_pilot as P

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); mut = kw.get("mutate"); tol = float(kw.get("tol", 1e-6)); bad = 0
assert mut in (None, "weight", "lnp", "bsign", "one", "nophase", "dil")


def check(name, val, bound):
    global bad
    ok = bool(val < bound); bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {name}: {val:.3e} (< {bound:.1e})", flush=True)


class Jet:
    """values and partial derivatives (d_u^a d_tau^b, a + b <= n) of a field at the sample points"""
    def __init__(s, n, d): s.n = n; s.d = d
    def __add__(s, o): n = min(s.n, o.n); return Jet(n, {k: s.d[k] + o.d[k] for k in s.d if k[0] + k[1] <= n})
    def __sub__(s, o): return s + o * -1.0
    def __mul__(s, o):
        if not isinstance(o, Jet): return Jet(s.n, {k: v * o for k, v in s.d.items()})
        n = min(s.n, o.n); out = {}
        for a in range(n + 1):
            for b in range(n + 1 - a):
                out[(a, b)] = sum(comb(a, i) * comb(b, k) * s.d[(i, k)] * o.d[(a - i, b - k)] for i in range(a + 1) for k in range(b + 1))
        return Jet(n, out)
    __rmul__ = __mul__
    def v(s): return s.d[(0, 0)]
    def u(s): return s.d[(1, 0)]
    def t(s): return s.d[(0, 1)]


def series(F, w, rho, u, tau, n):
    """jet of f = sum F[j, m] (u/rho)^j exp(i m w tau) at the points (u, tau)"""
    J, W = F.shape; L = W // 2; j = np.arange(J); m = np.arange(-L, L + 1); out = {}
    for a in range(n + 1):
        for b in range(n + 1 - a):
            fall = np.prod([np.maximum(j - i, 0) * (j >= i) for i in range(a)], axis=0) if a else np.ones(J)
            pw = np.where((j >= a)[None, :], (u[:, None] / rho) ** np.maximum(j - a, 0)[None, :], 0.0) * fall[None, :] / rho ** a
            out[(a, b)] = np.einsum("kj,jm,km->k", pw, F, np.exp(1j * m[None] * w * tau[:, None]) * (1j * m * w)[None] ** b)
    return Jet(n, out)


def fd_jet(fun, u, tau, hu=2e-4, ht=1e-3):
    """order-1 jet of fun(u, tau) by the 5-point central stencil (error ~ h^4 f^(5), about 1e-9 here)"""
    st = lambda f, h: (-f(2 * h) + 8 * f(h) - 8 * f(-h) + f(-2 * h)) / (12 * h)
    return Jet(1, {(0, 0): fun(u, tau), (1, 0): st(lambda d: fun(u + d, tau), hu), (0, 1): st(lambda d: fun(u, tau + d), ht)})


def base_jets(st, u, tau, n):
    q, x = conv.load(st); Dc, w = q.unpack(x); e = q.e; rho = q.rho; Y = Dc[:q.J + 1, :-1].astype(complex)
    E, c, Z, mu = P.fields(Y, w, e, rho); return dict(Y=Y, Z=Z, E=E, c=c), w, e, rho


def fields_at(C, w, rho, u, tau, n):
    return {k: series(C[k], w, rho, u, tau, n) for k in "YZEc"}


def residuals(Y, Z, E, c, u, e):
    """the four equations on jets of order >= 1; G, W, P from the fields"""
    e1 = e / (1 - e); G = c * Z; Wf = c * Y; Pf = (Y * Y + (Z * Z) * (e * u)) * 0.5
    two = lambda f: f.u() * (2 * u)
    r1 = two(Y) + Y.v() + Y.t() - (G.v() + e * (two(G) + G.v()))
    r2 = two(Z) + 2 * Z.v() + Z.t() - 2 * Wf.u()
    rE = E.v() + e1 * (two(E) + 2 * E.v()) - Pf.v() - e1 * u * E.v() * (Pf.v() - E.v())
    rc = c.u() - 0.5 * E.v() * c.v()
    return [np.abs(r).max() for r in (r1, r2, rE, rc)]


def main():
    st = [a for a in sys.argv[1:] if not a.startswith("--")][0]
    rng = np.random.default_rng(5); npt = 40
    C, w, e, rho = base_jets(st, None, None, 0); e1 = e / (1 - e); T = np.pi / w
    u = rng.uniform(5e-4, 0.012, npt); tau = rng.uniform(-0.6, 1.4, npt); print(f"state {st}: e = {e:.6g}, omega = {w:.9f}, T = {T:.6f}, rho = {rho}")
    print("1 base"); B = fields_at(C, w, rho, u, tau, 2); r0 = residuals(B["Y"], B["Z"], B["E"], B["c"], u, e); print("   residuals eq1, eq2, E, c:", ["%.2e" % r for r in r0])
    check("base residual", max(r0), tol)
    # 2 shifted state
    print("2 shifted by (b, s) = (0.07, 0.4)"); b, s = 0.07, 0.4; p = 1 / (1 + b * np.exp(tau)); sg = -1.0 if mut == "lnp" else 1.0
    ta = tau + s + np.log(p); ua = p ** 2 * u; print(f"   p in [{p.min():.4f}, {p.max():.4f}], shifted points: u' <= {ua.max():.5f}, tau' - tau in [{(ta - tau).min():.3f}, {(ta - tau).max():.3f}]; derivatives of the shifted fields by finite differences")
    wz = 1 if mut == "weight" else 2
    def Sfun(k, wt):
        def f(uu, tt):
            pp = 1 / (1 + b * np.exp(tt)); return pp ** wt * series(C[k], w, rho, pp ** 2 * uu, tt + s + sg * np.log(pp), 0).v().real
        return f
    Sh = {"Y": fd_jet(Sfun("Y", 1), u, tau), "Z": fd_jet(Sfun("Z", wz), u, tau), "E": fd_jet(Sfun("E", 2), u, tau), "c": fd_jet(Sfun("c", 0), u, tau)}
    r1 = residuals(Sh["Y"], Sh["Z"], Sh["E"], Sh["c"], u, e); print("   residuals eq1, eq2, E, c:", ["%.2e" % r for r in r1])
    check("shifted residual", max(r1), tol * 10)
    # 3 first order
    print("3 first order"); errs = {}
    for name, wt in (("Y", 1), ("Z", 2), ("E", 2), ("c", 0)):
        for eps in (4e-3, 2e-3):
            bb, ss = 0.7 * eps, 1.1 * eps; pp = 1 / (1 + bb * np.exp(tau)); a2 = fields_at(C, w, rho, pp ** 2 * u, tau + ss + np.log(pp), 0)
            ex = pp ** wt * a2[name].v(); f = B[name]; one = 0.0 if mut == "one" else 1.0; sb = -1.0 if mut == "bsign" else 1.0; ph = 0.0 if mut == "nophase" else 1.0
            lin = f.v() + ss * f.t() - sb * bb * np.exp(tau) * (2 * u * f.u() + one * wt * f.v() + ph * f.t()); errs[(name, eps)] = np.abs(ex - lin).max()
        r = errs[(name, 4e-3)] / errs[(name, 2e-3)]; fo = np.abs(B[name].t()).max() * 2e-3 * 1.1 + np.abs(2 * u * B[name].u()).max() * 2e-3 * 0.7; print(f"   {name}: error {errs[(name, 4e-3)]:.2e}, {errs[(name, 2e-3)]:.2e}, ratio {r:.3f}, first-order term {fo:.2e}")
        check(f"{name}: |ratio - 4|", abs(r - 4), 0.2); check(f"{name}: error / first-order term (eps = 0.002)", errs[(name, 2e-3)] / fo, 0.1)
    # 4 derivative fields satisfy the linearized equations
    print("4 linearization"); Wt = dict(Y=1, Z=2, E=2, c=0)
    for mode in ("s", "b"):
        D = {}
        for k in "YZEc":
            f = B[k]; d = {}
            for a in range(2):
                for bq in range(2 - a):
                    if mode == "s": d[(a, bq)] = f.d[(a, bq + 1)]
                    else:
                        ef = np.exp(tau); one = 0.0 if mut == "one" else 1.0; ph = 0.0 if mut == "nophase" else 1.0
                        g = lambda aa, bb: 2 * u * f.d[(aa + 1, bb)] + (2 * aa * f.d[(aa, bb)] if aa else 0) + one * Wt[k] * f.d[(aa, bb)] + ph * f.d[(aa, bb + 1)]
                        d[(a, bq)] = -ef * (g(a, bq) + (g(a, 0) if bq else 0))
            D[k] = Jet(1, d)
        Y, Z, E, c, dY, dZ, dE, dc = B["Y"], B["Z"], B["E"], B["c"], D["Y"], D["Z"], D["E"], D["c"]
        dG = dc * Z + c * dZ; dW = dc * Y + c * dY; P0 = (Y * Y + (Z * Z) * (e * u)) * 0.5; dP = (Y * dY + (Z * dZ) * (e * u))
        two = lambda f: f.u() * (2 * u)
        l1 = two(dY) + dY.v() + dY.t() - (dG.v() + e * (two(dG) + dG.v())); l2 = two(dZ) + 2 * dZ.v() + dZ.t() - 2 * dW.u()
        lE = dE.v() + e1 * (two(dE) + 2 * dE.v()) - dP.v() - e1 * u * (dE.v() * (P0.v() - E.v()) + E.v() * (dP.v() - dE.v())); lc = dc.u() - 0.5 * (dE.v() * c.v() + E.v() * dc.v())
        nrm = max(np.abs(x.v()).max() for x in (dY, dZ)); res = [np.abs(r).max() / nrm for r in (l1, l2, lE, lc)]
        print(f"   mode {'lambda = 0 (d/ds)' if mode == 's' else 'lambda = 1 (d/db)'}: relative residuals eq1, eq2, E, c:", ["%.2e" % r for r in res])
        check(f"linearized residual, mode {mode}", max(res), tol * 10)
    # 5 domain
    print("5 domain"); th = np.linspace(0, 2 * np.pi, 41)[:-1]; tau_g = th / w
    for X in (1.55, 1.6):
        xs = np.linspace(0, X, 60); uu, tt = np.meshgrid(e * xs ** 2, tau_g); cc = series(C["c"], w, rho, uu.ravel(), tt.ravel(), 0).v().real.reshape(uu.shape)
        mx = cc.max(); sl = (X - cc[:, -1]).min()
        print(f"   X' = {X}: e X'^2 = {e * X * X:.3e}, max c on [0, X'] = {mx:.5f}, min over theta of X' - c(X'): {sl:.4f}")
        check(f"max c < X' (X' = {X})", mx / X, 1.0)
    for bq in (-0.03, 0.03):
        print(f"   b = {bq:+.2f} at tau = 0: p = {1 / (1 + bq):.4f}; the image of [0, 1.6] under x -> x/p is [0, {1.6 / (1 / (1 + bq)):.4f}]; output domain (1 + b) X for data relative to blow-up b")
    print("6 dilation identity (energy.md 2, 4: P_i alternating d, d*; n = 7, polynomial data, exact integrals)")
    nn = 7; rg = np.random.default_rng(3); pw = 0.93; Xp = 1.4
    def Pi(coef, i):
        g = np.array(coef, float); odd = False                      # type S: even polynomial; the next level is d = d/dx, then d* = -(d/dx + n/x)
        for _ in range(i):
            if not odd: g = Pl.polyder(g); odd = True
            else: g = -(Pl.polyder(g) + nn * Pl.polydiv(g, [0, 1])[0]); odd = False
        return g
    def nrm(g, hi): q = Pl.polymul(g, g); q = Pl.polymul(q, [0.0] * nn + [1.0]); I = Pl.polyint(q); return Pl.polyval(hi, I)
    y = np.zeros(11); y[::2] = rg.normal(size=6); ys = y * pw ** (np.arange(11) + 1.0); worst = 0.0     # (Lambda_p y)(x) = p y(px): coefficient of x^m is p^(m+1) y_m
    for i in range(4):
        lhs = nrm(Pi(ys, i), Xp); rhs = pw ** (2 * i + 1 - (nn - 1 if mut == "dil" else nn)) * nrm(Pi(y, i), pw * Xp); worst = max(worst, abs(lhs / rhs - 1))
        print(f"   level {i}: {lhs:.10e} vs {rhs:.10e}")
    check("dilation identity, relative error", worst, 1e-10)
    print("shift_action:", "FAIL" if bad else "ok", f"({bad} failed)"); sys.exit(1 if bad else 0)


main()
