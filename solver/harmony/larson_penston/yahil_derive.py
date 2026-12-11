"""Self-similar polytropic (Yahil) Euler-Poisson ODEs: derived from the PDEs with sympy, checked against lp_core.

PDEs (spherical, G = 1), tau = -t > 0, P = K rho^g:
  rho_t + (rho u)_r + 2 rho u / r = 0,   u_t + u u_r + K g rho^(g-2) rho_r + m / r^2 = 0,   m_r = 4 pi r^2 rho.
Ansatz: Kt = K (2 pi)^(1-g), y = r / (sqrt(Kt) tau^(2-g)), rho = R(y) / (2 pi tau^2), u = sqrt(Kt) tau^(1-g) U(y),
m = 2 Kt^(3/2) tau^(4-3g) M(y), M' = y^2 R,  w = (2-g) + U/y.  At g = 1 these are lp_core's variables (GHJ's y, R, w).
Lagrangian mass conservation m_t + u m_r = 0 gives (4-3g) M = y^3 w R: the identity that fails at g = 4/3.
Closed form checked here (S = g R^(g-1), a = 4 - 3g):
  D = S - y^2 w^2,   N = 2 w^2 + (g-1)(w - g + 2) - 2 w R / a,
  R' = y R N / D,   S' = (g-1) S y N / D,   w' = (a - 3 w)/y - y w N / D.
usage: python3 yahil_derive.py   (exit 0 only if every check holds and every control fires)"""
import sys
import sympy as sp
import mpmath as mp

y, tau = sp.symbols('y tau', positive=True)
g, Kt = sp.symbols('g Kt', positive=True)
r = sp.Symbol('r', positive=True)
R, U, M = sp.Function('R'), sp.Function('U'), sp.Function('M')
Rs, ws, Rp, wp = sp.symbols('Rs ws Rp wp')


def pde_residuals(gam, grav=2, press=1):
    """continuity, momentum, mass conservation as expressions in y with R(y), U(y), M(y) and their y-derivatives.
    grav multiplies m/r^2 (2 is right) and press the pressure term (1 is right): the controls."""
    Y = r / (sp.sqrt(Kt) * tau ** (2 - gam))
    rho = R(Y) / (2 * sp.pi * tau ** 2)
    u = sp.sqrt(Kt) * tau ** (1 - gam) * U(Y)
    m = 2 * Kt ** sp.Rational(3, 2) * tau ** (4 - 3 * gam) * M(Y)
    K = Kt * (2 * sp.pi) ** (gam - 1)
    cont = -sp.diff(rho, tau) + sp.diff(rho * u, r) + 2 * rho * u / r
    mom = -sp.diff(u, tau) + u * sp.diff(u, r) + press * K * gam * rho ** (gam - 2) * sp.diff(rho, r) \
        + sp.Rational(grav, 2) * m / r ** 2
    mass = -sp.diff(m, tau) + u * sp.diff(m, r)
    at = {r: y * sp.sqrt(Kt) * tau ** (2 - gam)}
    cont = (cont * tau ** 3 * 2 * sp.pi).subs(at).doit()
    mom = (mom * tau ** gam / sp.sqrt(Kt)).subs(at).doit()
    mass = (mass / (Kt ** sp.Rational(3, 2) * tau ** (3 - 3 * gam))).subs(at).doit()
    return [sp.simplify(e) for e in (cont, mom, mass)]


def closed_form(gam, N_coef=1, grav=1):
    """The hand-reduced (R', w') as functions of (y, R, w): returned with S eliminated (S = gam R^(gam-1))."""
    a = 4 - 3 * gam
    S = gam * Rs ** (gam - 1)
    D = S - y ** 2 * ws ** 2
    N = N_coef * (2 * ws ** 2 + (gam - 1) * (ws - gam + 2) - 2 * grav * ws * Rs / a)
    return y * Rs * N / D, (a - 3 * ws) / y - y * ws * N / D


def plug(gam, claimed, residuals, mfac=1):
    """Substitute claimed R', w' and M = y^3 w R/(4-3g), U = y (w-(2-g)) into the PDE residuals; return them."""
    Rpc, wpc = claimed
    a = 4 - 3 * gam
    sub_fun = {M(y): mfac * y ** 3 * ws * Rs / a, U(y): y * (ws - (2 - gam)), R(y): Rs}
    out = []
    for e in residuals:
        e = e.subs(sp.Derivative(M(y), y), y ** 2 * Rs)
        e = e.subs(sp.Derivative(U(y), y), (ws - (2 - gam)) + y * wpc)
        e = e.subs(sp.Derivative(R(y), y), Rpc)
        out.append(e.subs(sub_fun))
    return out


def numeric_zero(exprs, gam, trials=6):
    """max |expr| over random rational points, evaluated at 50 digits"""
    mp.mp.dps = 50
    worst = mp.mpf(0)
    import random
    rnd = random.Random(7)
    for _ in range(trials):
        pt = {y: sp.Rational(rnd.randint(5, 40), 17), Rs: sp.Rational(rnd.randint(3, 30), 11),
              ws: sp.Rational(rnd.randint(1, 30), 19), Kt: sp.Rational(rnd.randint(3, 9), 5),
              tau: sp.Rational(rnd.randint(3, 9), 4)}
        for e in exprs:
            v = sp.N(e.subs(pt), 50)
            worst = max(worst, abs(mp.mpf(str(v))))
    return worst


def lp_core_rhs():
    """lp_core's GHJ system (1.9)-(1.10)."""
    B = 1 - y ** 2 * ws ** 2
    return -2 * y * ws * Rs * (Rs - ws) / B, (1 - 3 * ws) / y + 2 * y * ws ** 2 * (Rs - ws) / B


def main():
    ok = True
    # 1. the closed form satisfies the PDE reduction, for several g (rational g make R^(g-1) exact)
    for gam in (sp.Rational(1), sp.Rational(11, 10), sp.Rational(5, 4), sp.Rational(13, 10)):
        res = pde_residuals(gam)
        pl = plug(gam, closed_form(gam), res)
        worst = numeric_zero(pl, gam)
        print('g = %s: |PDE residuals at the closed form| max = %s' % (gam, mp.nstr(worst, 3)))
        ok &= worst < mp.mpf(10) ** -40
    # 2. g = 1 equals lp_core symbolically
    Rpc, wpc = closed_form(sp.Integer(1))
    gR, gw = lp_core_rhs()
    dR, dw = sp.simplify(Rpc - gR), sp.simplify(wpc - gw)
    print("g = 1: R' - GHJ =", dR, "  w' - GHJ =", dw)
    ok &= (dR == 0 and dw == 0)
    # 3. mass identity: with M = y^3 w R/(4-3g), the mass-conservation residual vanishes at the closed form (g = 1.1)
    gam = sp.Rational(11, 10)
    mass_res = plug(gam, closed_form(gam), pde_residuals(gam))[2]
    wm = numeric_zero([mass_res], gam)
    print('mass-conservation residual at the closed form, g = 11/10: max = %s' % mp.nstr(wm, 3))
    ok &= wm < mp.mpf(10) ** -40
    wm_bad = numeric_zero([plug(gam, closed_form(gam), pde_residuals(gam), mfac=sp.Rational(1001, 1000))[2]], gam)
    print('control: M scaled by 1.001, mass residual', mp.nstr(wm_bad, 3), 'fires:', wm_bad > mp.mpf(10) ** -10)
    ok &= wm_bad > mp.mpf(10) ** -10
    # 4. controls: a wrong coefficient in the closed form, or in the PDEs, must be seen
    gam = sp.Rational(11, 10)
    res = pde_residuals(gam)
    for name, kw in (('N coefficient 1.001', dict(N_coef=sp.Rational(1001, 1000))),
                     ('2wR/a coefficient 1.001', dict(grav=sp.Rational(1001, 1000)))):
        w_bad = numeric_zero(plug(gam, closed_form(gam, **kw), res), gam)
        fired = w_bad > mp.mpf(10) ** -10
        print('control closed form with', name, ': residual', mp.nstr(w_bad, 3), 'fires:', fired)
        ok &= fired
    for name, kw in (('gravity 2.2', dict(grav=sp.Rational(22, 10))), ('pressure 1.1', dict(press=sp.Rational(11, 10)))):
        w_bad = numeric_zero(plug(gam, closed_form(gam), pde_residuals(gam, **kw)), gam)
        fired = w_bad > mp.mpf(10) ** -10
        print('control PDEs with', name, ': residual', mp.nstr(w_bad, 3), 'fires:', fired)
        ok &= fired
    print('OK' if ok else 'FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
