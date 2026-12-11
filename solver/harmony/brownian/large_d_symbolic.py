"""Exact 1/D expansion of Brownian alpha_max through a_3, in sympy (companion of large_d_hierarchy.py, which does the same
hierarchy in ball arithmetic to any order).

    python3 large_d_symbolic.py [--mutate=geom|alpha1]

Equation (SC02 (97), the one sp_bvp2.py solves):  S'' = alpha S - D S^2 + x S' (1 - S) - (D+1) S'/x.
Steps (each is a check that prints ok or FAIL; the script exits 1 on a FAIL, and with --mutate exits 0 only if a check fires):
  1  scaling: S = eps sigma(eps x^2), D = 1/eps turns the equation into
       eps (4 w sigma_ww + 2 sigma_w) = alpha sigma - sigma^2 + 2 (w - 1 - eps - eps w sigma) sigma_w   (residual 0).
  2  y = (z-1) w / (1 + (z-1) w), sigma_0 = 2 z (1 - y) solves order 0; the order-k equations of the expansion in eps are
       2 (1-y)(z y - (z-1)) sigma_k' + 2 (1 - 2 z (1-y)) sigma_k = R_k(y)        (checked against the expansion, k = 1..3)
  3  alpha_1 from the absence of a simple pole at the turning point y_1 = (z-1)/z in R_1/((1-y)^2 (z y - z + 1)^2):
       alpha_1 = 4 (z-2)/z^2, maximal (1/2) at z = 4.                                       => a_1 = 1/2
  4  sigma_1 in closed form (ODE residual 0, sigma_1(0) = 0) and alpha_2 from the same condition at order 2:
       alpha_2(z) = 8 [5 z^3 - 26 z^2 + 31 z - 6 - (z-1)(z-2)(z-4) ln z] / z^4,  alpha_2(4) = 11/16.   => a_2 = 11/16
       z* = 4 + z_1 eps + ..., z_1 = -alpha_2'(4)/alpha_1''(4) = 41/2 - 6 ln 2.
  5  sigma_2 at z = 4 in closed form (ODE residual 0, sigma_2(0) = 0, regular at y_1), its Taylor series at y_1, and
       alpha_3(4) = -1713/128 + (123/16) ln 2 - (9/8) ln^2 2.
  6  a_3 = alpha_3(4) + alpha_2'(4) z_1 + alpha_1''(4) z_1^2/2 = -1/4  (the ln 2 and ln^2 2 cancel)
The expansion of the maximum is a_1 = alpha_1(4), a_2 = alpha_2(4), a_3 = alpha_3(4) + alpha_2'(4) z_1 + alpha_1''(4) z_1^2 / 2.
Stops at a_4: alpha_3'(4) is needed, and sigma_2(z) for z != 4 has a dilogarithm (the L = ln(1-y) coefficient of
R_2/((1-y)^2 (z y - z + 1)^2) has a simple pole at y_1 with factor (z-1)(z-2)(z-4)); sigma_3 at z = 4 has L^2 terms.
large_d_hierarchy.py gives a_4 .. a_14 numerically to 40 digits.
--mutate=geom puts D for D+1 in the equation of step 1 (the scaling check must fail); --mutate=alpha1 multiplies alpha_1 by
1 + 1/100 (the pole at the turning point must appear in step 3).
"""
import sys
import sympy as sp

MUT = None
z, y, eps, x = sp.symbols('z y epsilon x', positive=True)
lz = sp.Symbol('lz')
ok_all = True
fired = False


def check(name, cond):
    global ok_all, fired
    print('%-90s %s' % (name, 'ok' if cond else 'FAIL'))
    if not cond:
        ok_all = False
        fired = True


def main(argv):
    global MUT
    for a in argv:
        if a.startswith('--mutate='):
            MUT = a.split('=')[1]
    s = z - 1
    y1 = s/z
    # 1 scaling
    sig = sp.Function('sigma')
    al = sp.Symbol('alpha')
    w = sp.Symbol('w', positive=True)
    S = eps*sig(eps*x**2)
    D = 1/eps
    geo = D if MUT == 'geom' else D + 1
    orig = sp.diff(S, x, 2) - (al*S - D*S**2 + x*sp.diff(S, x)*(1 - S) - geo*sp.diff(S, x)/x)
    orig = sp.simplify(orig.doit().subs(x, sp.sqrt(w/eps)).doit())
    sw, sww = sp.diff(sig(w), w), sp.diff(sig(w), w, 2)
    scaled = eps*(eps*(4*w*sww + 2*sw) - (al*sig(w) - sig(w)**2 + 2*(w - 1 - eps - eps*w*sig(w))*sw))
    check('1  scaled equation equals SC02 (97) under S = eps sigma(eps x^2)', sp.simplify(orig - scaled) == 0)
    # 2 hierarchy
    K = 3
    sg = [sp.Function('s%d' % k)(y) for k in range(K + 1)]
    a = [sp.Integer(2)] + [sp.Symbol('a%d' % k) for k in range(1, K + 1)]
    sig0 = 2*z*(1 - y)
    Dw = lambda f: s*(1 - y)**2*sp.diff(f, y)
    ww = y/(s*(1 - y))
    sigma = sum(eps**k*(sig0 if k == 0 else sg[k]) for k in range(K + 1))
    alpha = sum(eps**k*a[k] for k in range(K + 1))
    sw_, sww_ = Dw(sigma), Dw(Dw(sigma))
    E = eps*(4*ww*sww_ + 2*sw_) - (alpha*sigma - sigma**2 + 2*(ww - 1 - eps - eps*ww*sigma)*sw_)
    E = sp.expand(sp.simplify(E))
    Ek = [sp.simplify(E.coeff(eps, k)) for k in range(K + 1)]
    check('2a order 0: sigma_0 = 2 z (1 - y) solves the leading equation', sp.simplify(Ek[0].subs(sg[1], 0)) == 0)
    sgl = [sig0] + sg[1:]
    P = 2*(1 - y)*(z*y - s)
    Q = 2*(1 - 2*z*(1 - y))

    def R0_of(k, sigl, alp):
        sk1 = sigl[k - 1]
        r = 4*s*(1 - y)**2*(y*(1 - y)*sp.diff(sk1, y, 2) - 2*y*sp.diff(sk1, y) + sp.diff(sk1, y))
        r += sum(2*y*(1 - y)*sigl[i]*sp.diff(sigl[k - 1 - i], y) for i in range(0, k))
        r += -sum(alp[j]*sigl[k - j] for j in range(1, k))
        r += sum(sigl[i]*sigl[k - i] for i in range(1, k))
        return r
    good = True
    for k in range(1, K + 1):
        lhs = P*sp.diff(sgl[k], y) + Q*sgl[k]
        good &= sp.simplify(sp.expand(Ek[k] - (R0_of(k, sgl, a) - a[k]*sig0 - lhs))) == 0
    check('2b orders 1..3 of the expansion equal  P sigma_k\' + Q sigma_k = R_k', good)
    # 3 alpha_1
    R10 = sp.factor(R0_of(1, [sig0], [None]))
    a1 = sp.Rational(1, 1)*4*(z - 2)/z**2
    if MUT == 'alpha1':
        a1 = a1*sp.Rational(101, 100)
    integrand = sp.apart(sp.simplify((R10 - a1*sig0)/((1 - y)**2*(z*y - s)**2)), y)
    res_y1 = sp.simplify(sp.residue(integrand, y, y1))   # a simple pole at y_1 would give sigma_1 a term (y - y_1) ln(y - y_1)
    check('3a  R_1/((1-y)^2 (zy-z+1)^2) has zero residue at the turning point, alpha_1 = 4(z-2)/z^2', res_y1 == 0)
    zst = sp.solve(sp.diff(a1, z), z)
    check('3b  alpha_1 is stationary at z = 4 with value 1/2 (a_1 = 1/2)', zst == [4] and sp.simplify(a1.subs(z, 4)) == sp.Rational(1, 2))
    if MUT == 'alpha1':
        print('mutated (alpha1): %s' % ('a check FAILS (control fires)' if not ok_all else 'all checks passed (control DOES NOT fire)'))
        return 0 if not ok_all else 1
    # 4 sigma_1, alpha_2
    R1 = sp.simplify(R10 - a1*sig0)
    h = (s - z*y)*(1 - y)
    check('4a  homogeneous solution h = (z-1-zy)(1-y)', sp.simplify(P*sp.diff(h, y) + Q*h) == 0)
    I = sp.integrate(integrand, y)
    I = I - I.subs(y, 0)
    sig1 = sp.simplify(-h/2*I)
    Lg = sp.log(1 - y)
    sig1 = sp.simplify(sig1.subs(sp.log(y - 1), Lg + sp.I*sp.pi))
    check('4b  sigma_1 closed form: ODE residual 0 and sigma_1(0) = 0', sp.simplify(P*sp.diff(sig1, y) + Q*sig1 - R1) == 0 and sp.simplify(sig1.subs(y, 0)) == 0)
    R20 = sp.simplify(R0_of(2, [sig0, sig1], [2, a1]))
    rho0 = sp.simplify(R20.subs(y, y1)); rho1 = sp.simplify(sp.diff(R20, y).subs(y, y1))
    a2 = sp.simplify((rho1 + 2*z*rho0)/(2*z))
    a2_expect = 8*(5*z**3 - 26*z**2 + 31*z - 6 - (z - 1)*(z - 2)*(z - 4)*sp.log(z))/z**4
    check('4c  alpha_2(z) = 8[5z^3-26z^2+31z-6-(z-1)(z-2)(z-4) ln z]/z^4', sp.simplify(sp.expand_log(a2 - a2_expect, force=True)) == 0)
    check('4d  a_2 = alpha_2(4) = 11/16', sp.simplify(a2.subs(z, 4)) == sp.Rational(11, 16))
    a2p = sp.simplify(sp.diff(a2_expect, z).subs(z, 4))
    a1pp = sp.diff(a1, z, 2).subs(z, 4)
    z1 = sp.simplify(-a2p/a1pp)
    check('4e  z_1 = -alpha_2\'(4)/alpha_1\'\'(4) = 41/2 - 6 ln 2', sp.simplify(z1 - (sp.Rational(41, 2) - 6*sp.log(2))) == 0)
    # 5 sigma_2 at z = 4
    sub4 = lambda e: e.subs(z, 4)
    s4 = sp.Integer(3); y14 = sp.Rational(3, 4)
    sig1_4 = sp.simplify(sub4(sig1))
    a1_4, a2_4 = sp.Rational(1, 2), sp.Rational(11, 16)
    sig0_4 = 8*(1 - y)
    P4 = sub4(P); Q4 = sub4(Q)

    def R0_4(k, sigl, alp):
        sk1 = sigl[k - 1]
        r = 4*s4*(1 - y)**2*(y*(1 - y)*sp.diff(sk1, y, 2) - 2*y*sp.diff(sk1, y) + sp.diff(sk1, y))
        r += sum(2*y*(1 - y)*sigl[i]*sp.diff(sigl[k - 1 - i], y) for i in range(0, k))
        r += -sum(alp[j]*sigl[k - j] for j in range(1, k))
        r += sum(sigl[i]*sigl[k - i] for i in range(1, k))
        return r
    R2 = sp.simplify(R0_4(2, [sig0_4, sig1_4], [2, a1_4]) - a2_4*sig0_4)
    G = R2/((1 - y)**2*(4*y - 3)**2)
    Ls = sp.Symbol('Ls')
    Gs = sp.together(sp.simplify(sp.simplify(G).subs(sp.log(1 - y), Ls)))
    num = sp.Poly(sp.expand(sp.numer(Gs)), Ls); den = sp.denom(Gs)
    F = 0
    for (j,), cj in num.terms():
        F += sp.integrate(sp.apart(sp.simplify(cj/den), y)*sp.log(1 - y)**j, y)
    F = sp.simplify(F.subs(sp.log(y - 1), sp.log(1 - y)))
    F0 = sp.limit(F, y, 0)
    h4 = (3 - 4*y)*(1 - y)
    sig2 = sp.simplify(-(h4/2)*(F - F0))
    check('5a  sigma_2(z=4) closed form: ODE residual 0 and sigma_2(0) = 0', sp.simplify(P4*sp.diff(sig2, y) + Q4*sig2 - R2) == 0 and sp.simplify(sig2.subs(y, 0)) == 0)
    tau = sp.Symbol('tau')
    ser = sp.expand(sp.series(sig2.subs(y, y14 + tau), tau, 0, 5).removeO())
    check('5b  sigma_2 is analytic at y_1 (series in tau = y - 3/4 has no log or pole)', ser.is_polynomial(tau) and not ser.has(sp.log(tau)))
    sig2_loc = ser.subs(tau, y - y14)
    R30 = sp.expand(R0_4(3, [sig0_4, sig1_4, sig2_loc], [2, a1_4, a2_4]))
    r0 = sp.simplify(R30.subs(y, y14)); r1 = sp.simplify(sp.diff(R30, y).subs(y, y14))
    a3_4 = sp.simplify((r1 + 8*r0)/8)
    a3_expect = -sp.Rational(1713, 128) + sp.Rational(123, 16)*sp.log(2) - sp.Rational(9, 8)*sp.log(2)**2
    check('5c  alpha_3(4) = -1713/128 + 123/16 ln 2 - 9/8 ln^2 2', sp.simplify(sp.expand(a3_4 - a3_expect)) == 0)
    # 6 a_3
    a3 = sp.expand(a3_4 + a2p*z1 + a1pp*z1**2/2)
    check('6   a_3 = alpha_3(4) + alpha_2\'(4) z_1 + alpha_1\'\'(4) z_1^2/2 = -1/4', sp.simplify(a3 + sp.Rational(1, 4)) == 0)
    print('a_1 = %s, a_2 = %s, a_3 = %s' % (a1_4, a2_4, sp.simplify(a3)))
    if MUT:
        print('mutated (%s): %s' % (MUT, 'a check FAILS (control fires)' if not ok_all else 'all checks passed (control DOES NOT fire)'))
        return 0 if not ok_all else 1
    print('symbolic derivation', 'complete: a_1, a_2, a_3 exact' if ok_all else 'FAILED')
    return 0 if ok_all else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
