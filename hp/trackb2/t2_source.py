"""T2 of hp/trackb2/PLAN.md (#1148): the manufactured solution Y* of form S and its source R* = E(Y*), in sympy.

Separate from the path code (path.py, b2lib.py), which only receives R* as functions. With n = D - 2, z = x^2,
omega* = 2 pi / Delta*, Delta* = 1.645, kappa = 7.7 and P*(theta) = 2.72 sin theta + 0.15 sin 3 theta + 0.01 sin 5 theta
+ 0.001 sin 7 theta (exact decimals):

  v* = p* - m* = 2 p1*(theta) x e^(-kappa z/(2n)),  p1* = P*/n^(1/2)   (the slow manifold's v = 2 p1 x/(1 + K z)^(1/2),
                                                                       LARGE_D_BASICS 3.2, with the root an exponential)
  u* = p* + m* = (x^2 v*_x + omega* x v*_theta) / (n c0*)               (its u = (x^2 v_x + omega x v_theta)/(n c), c -> c0*)
  c* = c0* (1 + kappa z/(2n)),  c0* = 1/(1 + kappa/(2n)),  so c*(theta, 1) = 1
  B* = 1 - kappa z (1 + (3/10) cos 2 theta) / (n (n - 1))             (even in theta; harmonics 0 and 2 only, so the grid's
                                                                       d/dtheta is exact on it; G's pole lies at
                                                                       |z| >= n(n-1)/(1.3 kappa))

p*, m*, c* and B* are entire, real on the real axis, with harmonics up to 7 in p and m (exact on M >= 8 lanes), odd (p, m) and even (c, B) under theta -> theta + pi, with form S's centre
exponents (p - m = 2 p1 x + O(x^3), p + m = O(x^2)). The source, as form S writes the equations (b2lib docstring):

  R1 = x c_x - G,  G = (n - 1) c (1/B - 1)
  R3 = x (x - c) p_x + omega x p_th - G p + c p - (n/2) c (p + m)
  R4 = x (x + c) m_x + omega x m_th + G m - c m + (n/2) c (p + m)
  R5 = omega B_th - [(n - 1) + q] B + (n - 1),  q = ((x - c) p^2 + (x + c) m^2)/x

with omega = omega* throughout. make_source() returns callables f(x, theta, n) for Y* and R*, built by lambdify with every
constant passed as an arb, so that the same code runs on acb_series in x (exp, sin and cos map to their methods).

    python3 t2_source.py      prints R*'s low orders at x = 0 (they must vanish to order 0, and R3, R4 to order 1)
"""
import sympy as sp

x, th, n, kap, om = sp.symbols("x theta n kappa omega", positive=True)
a1, a3, a5, a7 = sp.symbols("a1 a3 a5 a7")
CONSTS = dict(kappa="7.7", Delta="1.645", a1="2.72", a3="0.15", a5="0.01", a7="0.001")


def fields():
    P = a1 * sp.sin(th) + a3 * sp.sin(3 * th) + a5 * sp.sin(5 * th) + a7 * sp.sin(7 * th)
    c0 = 1 / (1 + kap / (2 * n))
    vt = 2 * P / sp.sqrt(n) * sp.exp(-kap * x ** 2 / (2 * n))  # v/x
    ut = (x * sp.diff(x * vt, x) + om * sp.diff(x * vt, th)) / (n * c0)  # u/x
    pt, mt = (ut + vt) / 2, (ut - vt) / 2  # p/x and m/x, so that q needs no division by x
    c = c0 * (1 + kap * x ** 2 / (2 * n))
    B = 1 - kap * x ** 2 * (1 + sp.Rational(3, 10) * sp.cos(2 * th)) / (n * (n - 1))  # harmonics 0, 2: exact on the grid
    return dict(P=P, c0=c0, p=x * pt, m=x * mt, c=c, B=B, pt=pt, mt=mt)


def residuals(F):
    p, m, c, B = F["p"], F["m"], F["c"], F["B"]
    G = (n - 1) * c * (1 / B - 1)
    q = x * ((x - c) * F["pt"] ** 2 + (x + c) * F["mt"] ** 2)
    h = sp.Rational(1, 2)
    R1 = x * sp.diff(c, x) - G
    R3 = x * (x - c) * sp.diff(p, x) + om * x * sp.diff(p, th) - G * p + c * p - h * n * c * (p + m)
    R4 = x * (x + c) * sp.diff(m, x) + om * x * sp.diff(m, th) + G * m - c * m + h * n * c * (p + m)
    R5 = om * sp.diff(B, th) - ((n - 1) + q) * B + (n - 1)
    return dict(R1=R1, R3=R3, R4=R4, R5=R5)


def make_source(arb):
    """callables (x, theta, n) -> value, for Y* (P, c0, p, m, c, B) and R* (R1, R3, R4, R5); x may be an acb_series"""
    F = fields()
    R = residuals(F)
    syms = (x, th, n, kap, om, a1, a3, a5, a7)
    mods = [{"exp": lambda s: s.exp(), "sin": lambda t: t.sin(), "cos": lambda t: t.cos(), "sqrt": lambda t: t.sqrt()}]
    k = arb(CONSTS["kappa"])
    w = 2 * arb.pi() / arb(CONSTS["Delta"])
    cs = [arb(CONSTS[s]) for s in ("a1", "a3", "a5", "a7")]
    out = {}
    for name, e in [(a, b) for a, b in F.items() if a not in ("pt", "mt")] + list(R.items()):
        f = sp.lambdify(syms, e, modules=mods)
        out[name] = (lambda f: lambda xx, t, nn: f(xx, t, nn, k, w, *cs))(f)
    out["omega"], out["kappa"] = w, k
    return out


if __name__ == "__main__":
    F = fields()
    R = residuals(F)
    for name, e in R.items():
        s = sp.series(e, x, 0, 3).removeO()
        print(name, [sp.simplify(s.coeff(x, j)) for j in range(3)])
