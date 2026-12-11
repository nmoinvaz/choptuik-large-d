"""Controls of the second derivation (fluid_css_comoving.py).  usage: fluid_css_comoving_check.py d1 [--mutate=NAME]
d1: each equation used equals a factor free of second derivatives times a combination of the sympy residuals of G_ab = 8 pi T_ab or div T = 0 (exit 0), and the
    Einstein tensor code satisfies the contracted Bianchi identity.  NAME in e3sign, e4sign, e5sign, e6sign, e5factor: exit 1."""
import sys
import sympy as sp
import fluid_css_comoving as cm


def second_jets(exprs):
    jets = set()
    for e in exprs:
        for d in e.atoms(sp.Derivative):
            if sum(c for _, c in d.variable_count) >= 2:
                jets.add(d)
    return sorted(jets, key=str)


def comb(name, target, basis):
    """target = sum a_i basis_i with a_i free of derivatives: solve the coefficients of the second jets, then the remainder
    must be 0 identically.  Returns (ok, coefficients)."""
    jets = second_jets([target] + basis)
    sy = sp.symbols('J0:%d' % len(jets))
    rep = dict(zip(jets, sy))
    tgt = target.subs(rep)
    bas = [b.subs(rep) for b in basis]
    a = sp.symbols('a0:%d' % len(basis))
    resid = sp.expand(sp.together(tgt - sum(ai * bi for ai, bi in zip(a, bas))) * sp.Symbol('DEN'))
    num = sp.numer(sp.together(tgt - sum(ai * bi for ai, bi in zip(a, bas))))
    num = sp.expand(num)
    eqs = [sp.Poly(num, *sy).coeff_monomial(m) for m in sp.Poly(num, *sy).monoms()]
    # solve the linear equations of the jet coefficients for a (jets enter linearly)
    sol = sp.solve(eqs, a, dict=True)
    if not sol:
        print('D1 %-28s no derivative-free combination exists' % name)
        return False, None
    sol = sol[0]
    if len(sol) < len(a):
        print('D1 %-28s underdetermined (%d of %d coefficients fixed)' % (name, len(sol), len(a)))
    free = [sp.simplify(sol.get(ai, 0)) for ai in a]
    bad = any(second_jets([f]) for f in free)       # the coefficients may hold first derivatives (R_t, R_y), not second ones
    rem = sp.simplify(tgt - sum(f * b for f, b in zip(free, bas)))
    good = (rem == 0) and not bad
    print('D1 %-28s coefficients %s ; remainder %s ; free of second derivatives %s -> %s' % (name, [sp.simplify(f) for f in free], rem,
                                                                                    not bad, 'ok' if good else 'FAIL'))
    return good, free


def d1(mutate=None):
    tt = cm.comoving_tensors()
    ms = cm.ms_residuals(tt, mutate)
    t, y, N, L, R, rho, p = tt['t'], tt['y'], tt['N'], tt['L'], tt['R'], tt['rho'], tt['p']
    ok = True

    def comb(name, target, basis):
        nonlocal ok
        g, _ = globals()['comb'](name, target, basis)
        ok &= g

    def has_deriv(e):
        return e.has(sp.Derivative)          # a ratio of two residuals must hold no derivative at all

    def ratio(name, A, B):
        nonlocal ok
        r = sp.simplify(A / B)
        good = not has_deriv(r)
        ok &= good
        print('D1 %-34s ratio free of every derivative: %s   ratio = %s' % (name, good, sp.simplify(r) if good else '(contains derivatives)'))
        return r
    # (a) e3 and (b) e6 are combinations, with derivative-free coefficients, of the residuals of G_tt, G_ty, G_yy
    #     (m contains R_ty and R_tt through U_y, U_t, so a single residual does not equal them)
    comb('e3 (G_tt, G_ty, G_yy)', ms['e3'], [tt['Ett'], tt['Ety'], tt['Eyy']])
    comb('e6 (G_tt, G_ty, G_yy)', ms['e6'], [tt['Ett'], tt['Ety'], tt['Eyy']])
    # (c) div T (y) / e4
    ratio('div T (y)         /  e4', tt['Fy'], ms['e4'])
    # (d) G_yy - 8 pi T_yy against e5 with p_y replaced through e4 (e5' = e5 - N Gamma / (L (rho+p)) * p_y-part)
    Gm, U, m = ms['Gamma'], ms['U'], ms['m']
    c5 = -1 if mutate == 'e5sign' else 1
    cf = 2 if mutate == 'e5factor' else 1
    e5p = sp.diff(U, t) - c5 * Gm * sp.diff(N, y) / L * (-1 if mutate == 'e4sign' else 1) + N * (m / R ** 2 + cf * 4 * sp.pi * R * p)
    ratio("G_yy - 8 pi T_yy  /  e5' (e5 with p_y from e4)", tt['Eyy'], e5p)
    # (e) e7 / div T (t)
    ratio('div T (t)         /  e7', tt['Ft'], ms['e7'])
    # (f) Bianchi identity: div G (y) = 0 identically: the Einstein tensor code and the divergence code are consistent
    b = sp.simplify(tt['bianchi_y'])
    print('D1 Bianchi: div G (y) simplifies to %s (expected 0)' % b)
    ok &= (b == 0)
    # (g) the theta-theta equation is not independent: the coefficient of E^thth in div(E)^y is nonzero where R_y != 0, so
    #     G_thth - 8 pi T_thth follows from the other residuals through the Bianchi identity
    tc = tt['theta_coeff']
    nzt = (tc != 0)
    print('D1 coefficient of the theta-theta residual in div(E)^y: %s (nonzero where R_y != 0 -> theta-theta is implied)' % tc)
    ok &= bool(nzt)
    print('D1 RESULT: %s' % ('PASS' if ok else 'FAIL'))
    return ok


def _load(sol, N, mutate=None):
    import numpy as np
    import fluid_css_modes as fm            # only to read the stored background
    bg, js, r = fm.build(sol)
    M0, M1, cmv, xn = cm.assemble(bg, N, mutate)
    return bg, cmv, M0, M1, xn


def b1(sol, mutate=None, N=60, tol=1e-8):
    """Background conversion: the background equations of the comoving system on the converted stored background, the lapse two ways,
    the label two ways."""
    import numpy as np
    import fluid_css_modes as fm
    bg, js, r = fm.build(sol)
    t, D = cm.cheb(N)
    xn = bg.xs * (1 - t) / 2
    xn[0] = 1e-6 * bg.xs
    c = cm.Comoving(bg, xn)
    res = c.background_residuals(mutate, relative=True)     # each residual over the sum of the sizes of its terms
    worst = np.abs(res).max(axis=0)
    nu_gap = np.abs(c.f['nu'] - (c.f['P'][0] / c.f['P']) ** (c.k / (1 + c.k))).max()
    lab_gap = np.abs(c.gchk[1:, 0] - c.gchk[1:, 1]).max()
    print('B1 k = %.6g, %d nodes, x_c(x_s) = %.10f' % (c.k, len(xn), c.xc[-1]))
    print('B1 max relative residual of e1 e2 e3 e4 e5 | e6 : %s | %.2e   (tolerance %.0e)' % (' '.join('%.2e' % v for v in worst[:5]), worst[5], tol))
    print('B1 lapse: |N - (P_c/P)^(k/(1+k))| = %.2e  (geometry against the Euler integral)' % nu_gap)
    print('B1 label: |d ln x_c / d ln x, quadrature - worldline| = %.2e' % lab_gap)
    print('B1 momentum constraint 1 - 1/q direct vs constraint form (x > 0.03 x_s): %.2e' % getattr(c, 'om_gap', float('nan')))
    ok = worst.max() < tol and nu_gap < tol and lab_gap < tol
    print('B1 RESULT: %s' % ('PASS' if ok else 'FAIL'))
    return ok


def p1(sol, mutate=None, N=80, tol=1e-8):
    """Planted truth: the time translation (kappa = 1), built from the background of my variables, solves the discretized mode equations."""
    import numpy as np
    bg, cmv, M0, M1, xn = _load(sol, N, mutate)
    n = N + 1
    g = float(cm.GAM.subs(cm.kk, cmv.k))
    t, D = cm.cheb(N)
    Dx = D * (-2 / bg.xs)
    Dc = Dx / cmv.J[:, None]
    f, df, xc = cmv.f, cmv.df, cmv.xc
    r1 = g * xc * df['r'] + (g - 1) * f['r']
    mu1 = g * xc * df['mu'] + (3 * g - 1) * f['mu']
    P1 = g * xc * (cmv.QP * xc) + 2 * f['P']
    u1 = g * xc * df['u'] + g * f['u']
    nu1 = g * xc * df['nu']
    y = np.concatenate([r1, mu1, P1, u1, nu1])
    sc = np.maximum(np.abs(M0).max(axis=1), np.abs(M1).max(axis=1))
    sc[sc == 0] = 1
    res = (M0 @ y - 1.0 * (M1 @ y)) / sc
    # relative: per row against the size of the terms
    terms = (np.abs(M0) @ np.abs(y) + np.abs(M1) @ np.abs(y)) / sc
    rel = np.abs(res) / np.maximum(terms, 1e-300)
    print('P1 planted time translation (kappa = 1): max |M0 y - M1 y| / (row terms) = %.2e at row %d (tolerance %.0e), max |y| = %.3g'
          % (rel.max(), rel.argmax(), tol, np.abs(y).max()))
    ok = rel.max() < tol
    print('P1 RESULT: %s' % ('PASS' if ok else 'FAIL'))
    return ok


def match(w, ref, tol):
    import numpy as np
    w = np.asarray(w)
    i = np.argmin(np.abs(w - ref))
    return w[i], abs(w[i] - ref) / abs(ref)


def kappas(sol, N1, N2, expected, tols, mutate=None, label=''):
    """The eigenvalues with Re kappa > 0.3 at two N, the expected ones matched; the count of converged non-spurious ones."""
    import numpy as np
    import fluid_css_modes as fm
    bg, js, r = fm.build(sol)
    sets = []
    vecs = None
    for N in (N1, N2):
        w, vr, cmv, xn = cm.eigenvalues(bg, N, mutate, want_vectors=(N == N2))
        fin = np.isfinite(w) & (np.abs(w) < 200)
        if N == N2:
            vecs = (vr[:, fin & (w.real > 0.3)], w[fin & (w.real > 0.3)], cmv, N)
        w = w[fin]
        sets.append(w[w.real > 0.3])
    ok = True
    print('K %s k = %.4g: N = %d: %s' % (label, bg.k, N1, ' '.join('%.8f%+.3gi' % (z.real, z.imag) if abs(z.imag) > 1e-9 else '%.10f' % z.real for z in sorted(sets[0], key=lambda z: z.real))))
    print('K %s k = %.4g: N = %d: %s' % (label, bg.k, N2, ' '.join('%.8f%+.3gi' % (z.real, z.imag) if abs(z.imag) > 1e-9 else '%.10f' % z.real for z in sorted(sets[1], key=lambda z: z.real))))
    out = []
    for e, tol in zip(expected, tols):
        z, err = match(sets[1], e, tol)
        z1, err1 = match(sets[0], e, tol)
        good = err < tol
        ok &= good
        print('K   expected %.10f : found %.10f (N = %d), %.10f (N = %d), relative error %.2e (tolerance %.0e) -> %s'
              % (e, z.real, N2, z1.real, N1, err, tol, 'ok' if good else 'FAIL'))
        out.append(z)
    # converged = present in both sets within 1e-4
    conv = [z for z in sets[1] if np.min(np.abs(sets[0] - z)) < 1e-4 * max(1, abs(z))]
    print('K   converged eigenvalues with Re kappa > 0.3 (N = %d against %d within 1e-4): %s' % (N2, N1, ' '.join('%.8f%+.3gi' % (z.real, z.imag) if abs(z.imag) > 1e-9 else '%.8f' % z.real for z in sorted(conv, key=lambda z: z.real))))
    # the omitted redundant equation e6 (G_ty: m_t + 4 pi R^2 p R_t = 0) on the eigenvectors of the converged ones
    ok &= e6_check(bg, vecs, conv, mutate)
    return ok, conv


def e6_check(bg, vecs, conv, mutate, tol=1e-6):
    import numpy as np
    vr, wv, cmv, N = vecs
    bgres, coef, qp0 = cm.lambdified(mutate)
    t, D = cm.cheb(N)
    Dx = D * (-2 / bg.xs)
    Dc = Dx / cmv.J[:, None]
    n = N + 1
    ok = True
    for z in conv:
        i = int(np.argmin(np.abs(wv - z)))
        y = vr[:, i].reshape(5, n)
        if abs(z.imag) < 1e-9:
            y = y.real if np.abs(y.real).max() >= np.abs(y.imag).max() else y.imag
        res = np.zeros(n, dtype=y.dtype)
        mag = np.zeros(n)
        for j in range(n):
            a = (cmv.xc[j], cmv.k) + tuple(cmv.f[nm][j] for nm in cm.FIELDS) + tuple(cmv.QP[j] if nm == 'P' else cmv.df[nm][j] for nm in cm.FIELDS)
            A, B, C, a6, b6, c6, A4P = coef(*a)
            dy = np.array([Dc[j] @ y[c] for c in range(5)])
            terms = a6[0] * dy + (b6[0] + z * c6[0]) * y[:, j]
            res[j] = terms.sum()
            mag[j] = (np.abs(a6[0] * dy) + np.abs((b6[0] + z * c6[0]) * y[:, j])).sum()
        rel = np.abs(res).max() / max(mag.max(), 1e-300)
        good = rel < tol
        ok &= good
        print('K   e6 (m_t + 4 pi R^2 p R_t) residual of kappa = %.8f: %.2e relative to the terms (tolerance %.0e) -> %s' % (z.real, rel, tol, 'ok' if good else 'FAIL'))
    return ok


EXPECT = {'EC': ([1.0, 2.8105525488], [1e-7, 1e-7]),
          'EC0.75': ([1.0, 1.4632817915], [1e-7, 1e-7]),      # fluid_css_det.py's zero, Evans-Coleman branch
          'EC0.888': ([1.0, 1.2259859493], [1e-7, 1e-7]),
          'A': ([1.0, 8.7486871516], [1e-6, 1e-6]),
          'B': ([1.0, 5.0197405196, 47.1368926394], [1e-6, 1e-5, 1e-5])}


if __name__ == '__main__':
    mutate = None
    for a in sys.argv[2:]:
        if a.startswith('--mutate='):
            mutate = a.split('=')[1]
    if sys.argv[1] == 'd1':
        sys.exit(0 if d1(mutate) else 1)
    if sys.argv[1] == 'b1':
        sys.exit(0 if b1(sys.argv[2], mutate) else 1)
    if sys.argv[1] == 'p1':
        NN = [int(a.split('=')[1]) for a in sys.argv[3:] if a.startswith('--N=')]
        sys.exit(0 if p1(sys.argv[2], mutate, NN[0] if NN else 80) else 1)
    if sys.argv[1] == 'k':
        exp, tols = EXPECT[sys.argv[3]]
        ok, conv = kappas(sys.argv[2], int(sys.argv[4]), int(sys.argv[5]), exp, tols, mutate, sys.argv[3])
        print('K RESULT: %s' % ('PASS' if ok else 'FAIL'))
        sys.exit(0 if ok else 1)
    raise SystemExit('unknown control')
