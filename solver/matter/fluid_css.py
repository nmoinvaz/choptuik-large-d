"""Spherically symmetric self-similar perfect fluid p = k rho in general relativity (G = c = 1), and its symbolic check.

    nice -n 10 python3 fluid_css.py check               the check against G = 8 pi T and div T = 0 (about 20 s)
    nice -n 10 python3 fluid_css.py check --mutate=NAME  a mutated claim; exit 1 is the wanted outcome (NAME below)

Coordinates.  Polar-areal ds^2 = -alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega^2, central proper time alpha(t, 0) = 1, singularity
at t = 0, s = -t > 0, x = r / s.  The fluid has density rho, p = k rho, and velocity v relative to the static observers,
u^t = Gamma / alpha, u^r = Gamma v / a, Gamma^2 = 1 / (1 - v^2).  Self-similar: alpha, a, v are functions of x and
rho = R(x) / (4 pi s^2).  Scale-free variables, L = x d/dx (the system is autonomous in ln x):

    w = x^2 R = 4 pi r^2 rho,   V = v,   z = a x / alpha (speed of the lines x = const relative to the static observers),
    q = a^2 = 1 / (1 - 2m/r)    (m the Misner-Sharp mass).

    L q = q (1 - q) + 2 q^2 w (1 + k V^2) / (1 - V^2)                                 (Hamiltonian constraint, G_tt)
    L z = z (2 - q + (1 - k) q w)                                                     (G_rr with the previous)
    L w = Nw / Dt,     L V = NV / (2 (1 + k) Dt)                                      (div T = 0)
    Dt = k (1 + V z)^2 - (V + z)^2                           (zero at the sonic point: fluid speed relative to the
                                                              lines x = const equals the sound speed sqrt(k))
    1/q = 1 - 2 w [(1 + k V^2) + (1 + k) V / z] / (1 - V^2)                           (momentum constraint, G_tr)

Nw and NV are the polynomials below.  The momentum constraint is preserved by the other four (checked below), so it
fixes q on the initial data.  Regular centre: w ~ R0 x^2, V ~ V1 x with V1 = -2 / (3 (1 + k)), z ~ x / alpha_0, q = 1 + O(x^2); the invariant
Lambda = w / z^2 = 4 pi rho_c tau_c^2 (tau_c the central proper time left) labels the one-parameter regular family.
The Newtonian limit k -> 0 at x = sqrt(k) y, V = sqrt(k) U, R = 2 R_N reproduces the isothermal equations of
solver/harmony/larson_penston (sonic condition y w_N = 1, with w_N = 1 + U/y).

The check (what it does):  1. brute force: the Einstein tensor of the metric by struct_common.einstein_diag and
G_ab - 8 pi T_ab for T = (rho + p) u u + p g with u as above (tt, tr, rr, thth), and nabla_mu T^mu_nu (nu = t, r) with
Christoffel symbols; 2. the similarity ansatz by the chain rule; 3. the claimed equations substituted for every first
derivative (and, by differentiating them, every second one): residuals of tt, rr, both fluid equations and thth must be
zero with the momentum constraint imposed, and tr must be proportional to the constraint; 4. the constraint's own
derivative along the claimed flow must vanish on the constraint.  Zero is tested by sp.cancel on rational functions.
Mutations: Lz (1-k -> 1+k), Nw (coefficient 8 -> 7), NV (a sign), Dt (an extra term k (V+z)^2 / 3), q (constraint sign).
"""
import sys
import sympy as sp

k = sp.symbols('k', positive=True)
x = sp.symbols('x', positive=True)
w, V, z, q = sp.symbols('w V z q')


def claimed(mutate=None):
    """The claimed system as sympy expressions in (w, V, z, q, k): Lq, Lz, Nw, NV, Dt and the constraint's 1/q."""
    G2 = 1 / (1 - V ** 2)
    Lq = q * (1 - q) + 2 * q ** 2 * w * (1 + k * V ** 2) * G2
    Lz = z * (2 - q + (1 - k) * q * w)
    Dt = k * (1 + V * z) ** 2 - (V + z) ** 2
    c8 = 7 if mutate == 'Nw' else 8
    Nw = (q * w ** 2 * (1 + k) * (k * V ** 2 * z ** 2 - V ** 2 - k + z ** 2)
          - q * w * (1 + k) * (1 - V ** 2) * (1 + z ** 2) / 2
          - w * (k * V ** 2 * z ** 2 - 3 * k * V ** 2 + V ** 2 * z ** 2 + V ** 2 - c8 * V * k * z - k * z ** 2
                 - 5 * k - z ** 2 - 1) / 2)
    NV = (-2 * V * q * w * (k ** 2 - 1) * (k * V ** 2 * z ** 2 + V ** 2 + 2 * V * k * z + 2 * V * z + k + z ** 2)
          - q * (V ** 2 - 1) * (k + 1) * (-V ** 2 * k * z - V ** 2 * z + V * k * z ** 2 - V * k - V * z ** 2 + V
                                          + k * z + z)
          + (V ** 2 - 1) * (3 * V ** 2 * k ** 2 * z - 2 * V ** 2 * k * z - V ** 2 * z + V * k ** 2 * z ** 2
                            + 3 * V * k ** 2 + 4 * V * k - V * z ** 2 + V + k ** 2 * z + 6 * k * z + z))
    invq = 1 - 2 * w * ((1 + k * V ** 2) + (1 + k) * V / z) * G2
    if mutate == 'Lz':
        Lz = z * (2 - q + (1 + k) * q * w)
    elif mutate == 'Nw':
        pass
    elif mutate == 'NV':
        NV = -NV
    elif mutate == 'Dt':
        Dt = k * (1 + V * z) ** 2 - (V + z) ** 2 + k * (V + z) ** 2 / 3
    elif mutate == 'q':
        invq = 1 + 2 * w * ((1 + k * V ** 2) + (1 + k) * V / z) * G2
    elif mutate is not None:
        raise SystemExit('unknown mutation %s' % mutate)
    return dict(Lq=Lq, Lz=Lz, Nw=Nw, NV=NV, Dt=Dt, invq=invq)


# ----------------------------------------------------------------------------------------------- brute force
def brute():
    """Residuals of G - 8 pi T (tt, tr, rr, thth) and nabla T (t, r) for generic alpha, a, rho, v of (t, r)."""
    from struct_common import t, r, polar_areal, einstein_diag
    X, g, al, a, th, nv = polar_areal(2)
    G = einstein_diag(X, g)
    rho = sp.Function('rho')(t, r)
    v = sp.Function('v')(t, r)
    Gm = 1 / sp.sqrt(1 - v ** 2)
    p = k * rho
    ut = [Gm / al, Gm * v / a, 0, 0]
    ul = [g[i] * ut[i] for i in range(4)]
    T = sp.zeros(4, 4)
    for i in range(4):
        for j in range(4):
            T[i, j] = (rho + p) * ul[i] * ul[j] + (p * g[i] if i == j else 0)
    ein = [sp.simplify(G[i, j] - 8 * sp.pi * T[i, j]) for (i, j) in [(0, 0), (0, 1), (1, 1), (2, 2)]]
    gi = [1 / gg for gg in g]
    Tup = sp.zeros(4, 4)
    for i in range(4):
        for j in range(4):
            Tup[i, j] = (rho + p) * ut[i] * ut[j] + (p * gi[i] if i == j else 0)
    sq = al * a * r ** 2 * sp.sin(th[0])
    Gam = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    for a_ in range(4):
        for b_ in range(4):
            for c_ in range(4):
                val = 0
                if a_ == c_:
                    val += sp.diff(g[a_], X[b_])
                if a_ == b_:
                    val += sp.diff(g[a_], X[c_])
                if b_ == c_:
                    val -= sp.diff(g[b_], X[a_])
                Gam[a_][b_][c_] = gi[a_] * val / 2
    cons = []
    for nu in (0, 1):
        e = sum(sp.diff(sq * Tup[mu, nu], X[mu]) for mu in range(4)) / sq
        e += sum(Gam[nu][mu][lam] * Tup[mu, lam] for mu in range(4) for lam in range(4))
        cons.append(sp.simplify(e))
    return ein + cons, (t, r, al, a, rho, v)


def similarity(res, syms):
    """Substitute alpha = A(x), a = Aa(x), rho = R(x) / (4 pi t^2), v = V(x), x = -r/t; derivatives by the chain rule.
    Returns residuals as expressions in x, A, Aa, R, V and the derivative symbols dA, dAa, dR, dV, ddA, ddAa."""
    t, r, al, a, rho, v = syms
    A, Aa, R, Vv = sp.symbols('A Aa R Vv')
    dA, dAa, dR, dV, ddA, ddAa, ddR, ddV = sp.symbols('dA dAa dR dV ddA ddAa ddR ddV')
    xe = -r / t
    xt, xr = sp.diff(xe, t), sp.diff(xe, r)
    xtt, xtr, xrr = sp.diff(xe, t, 2), sp.diff(xe, t, r), sp.diff(xe, r, 2)

    def rules(f, F, dF, ddF, scale=1):
        return {sp.Derivative(f, t): dF * xt * scale + F * sp.diff(scale, t),
                sp.Derivative(f, r): dF * xr * scale,
                sp.Derivative(f, (t, 2)): (ddF * xt ** 2 + dF * xtt) * scale + 2 * dF * xt * sp.diff(scale, t)
                + F * sp.diff(scale, t, 2),
                sp.Derivative(f, (r, 2)): (ddF * xr ** 2 + dF * xrr) * scale,
                sp.Derivative(f, t, r): (ddF * xt * xr + dF * xtr) * scale + dF * xr * sp.diff(scale, t)}
    dd = {}
    dd.update(rules(al, A, dA, ddA))
    dd.update(rules(a, Aa, dAa, ddAa))
    dd.update(rules(rho, R, dR, ddR, scale=1 / (4 * sp.pi * t ** 2)))
    dd.update(rules(v, Vv, dV, ddV))
    out = []
    for e in res:
        e = e.subs(dd).subs({al: A, a: Aa, rho: R / (4 * sp.pi * t ** 2), v: Vv})
        e = sp.simplify(e.subs(r, -x * t))
        out.append(e)
    return out, (A, Aa, R, Vv, dA, dAa, dR, dV, ddA, ddAa)


def check(mutate=None):
    ok_all = []

    def rep(label, expr):
        z0 = sp.cancel(sp.together(expr))
        ok = (z0 == 0)
        ok_all.append(ok)
        print("  [%s] %s" % ('ok' if ok else 'FAIL', label) + ('' if ok else ': residual %s' % str(z0)[:120]))

    res, syms = brute()
    res, (A, Aa, R, Vv, dA, dAa, dR, dV, ddA, ddAa) = similarity(res, syms)
    names = ['G_tt', 'G_tr', 'G_rr', 'G_thth', 'div T (t)', 'div T (r)']
    cl = claimed(mutate)
    # the claimed system in terms of (A, Aa, R, V): w = x^2 R, z = Aa x / A, q = Aa^2
    sb = {w: x ** 2 * R, V: Vv, z: Aa * x / A, q: Aa ** 2}
    kk = k
    Lq, Lz, Nw, NV, Dt, invq = [cl[n].subs(sb) for n in ('Lq', 'Lz', 'Nw', 'NV', 'Dt', 'invq')]
    # constraint C = 0, solved for A (it is linear in A)
    Ccon = invq - 1 / Aa ** 2
    Asol = sp.solve(Ccon, A)
    assert len(Asol) == 1, Asol
    A_c = sp.simplify(Asol[0])
    Lw = Nw / Dt
    LV = NV / (2 * (1 + kk) * Dt)
    # first derivatives from L f = x f_x
    d1 = {dAa: Lq / (2 * Aa * x),
          dR: (Lw - 2 * x ** 2 * R) / x ** 3,
          dV: LV / x,
          dA: A * (1 + x * (Lq / (2 * Aa * x)) / Aa - Lz / (Aa * x / A)) / x}
    # second derivatives of A, Aa by total differentiation along the claimed flow
    def Dx(e):
        return sp.diff(e, x) + sp.diff(e, A) * d1[dA] + sp.diff(e, Aa) * d1[dAa] + sp.diff(e, R) * d1[dR] \
            + sp.diff(e, Vv) * d1[dV]
    d2 = {ddA: Dx(d1[dA]), ddAa: Dx(d1[dAa])}
    print("claimed equations against the brute-force residuals (exact rational-function zero tests)")
    for i, nm in enumerate(names):
        e = res[i]
        e = e.subs(d2).subs(d1)           # derivative symbols, then second ones first (they contain dA etc.)
        if nm == 'G_tr':
            # proportional to the constraint: residual / (invq - 1/Aa^2) must be free of A-dependence beyond a factor
            rep("%s vanishes on the constraint surface" % nm, e.subs(A, A_c))
        else:
            rep("%s vanishes on the constraint surface" % nm, e.subs(A, A_c))
    # momentum constraint preserved: d/dx of A_c along the flow equals the claimed dA, on A = A_c
    Ac_dx = (sp.diff(A_c, x) + sp.diff(A_c, Aa) * d1[dAa].subs(A, A_c) + sp.diff(A_c, R) * d1[dR].subs(A, A_c)
             + sp.diff(A_c, Vv) * d1[dV].subs(A, A_c))
    rep("constraint preserved: d A_c / dx = claimed dA / dx", Ac_dx - d1[dA].subs(A, A_c))
    # tt and rr without imposing the constraint (they must hold for any A in the system as claimed)
    e_tt = res[0].subs(d2).subs(d1)
    e_rr = res[2].subs(d2).subs(d1)
    rep("G_tt holds identically (no constraint)", e_tt)
    rep("G_rr holds identically (no constraint)", e_rr)
    return all(ok_all)


if __name__ == '__main__':
    if len(sys.argv) < 2 or sys.argv[1] != 'check':
        print(__doc__)
        sys.exit(2)
    mut = None
    for arg in sys.argv[2:]:
        if arg.startswith('--mutate='):
            mut = arg.split('=', 1)[1]
    ok = check(mut)
    print('ALL OK' if ok else 'SOME CHECK FAILED')
    sys.exit(0 if ok else 1)
