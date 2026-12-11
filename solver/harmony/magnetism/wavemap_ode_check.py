"""Double-precision check of the threshold wave map f_1 and its mode lam_1 by shooting with scipy's DOP853.
It shares only the equations with wavemap_ss.py (no Taylor re-expansion, no mpmath): few-term starts at
r = r0 and at r = 1 - x0, integration to the matching point 0.5, fsolve for (f'(0), f'(1)), then the zero of
v_L v_R' - v_L' v_R in lam. Not valid at odd d = 5 (the right start is resonant there).
Usage: wavemap_ode_check.py d [a0 b0 lam0]    (start defaults: wavemap_ss.seed_f1 interpolation; prints JSON)
       wavemap_ode_check.py d ... --mutate=coef   scales the profile's (d-1)/2 by 1.01; the result must move.
"""
import sys, json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve, brentq

R0, X0, RM = 1e-3, 1e-6, 0.5
MUT = 1.0

def prof(d):
    k = (d - 1)*MUT
    def rhs(r, y):
        f, fp = y
        return [fp, (-((d-1)/r - 2*r)*fp + k*np.sin(2*f)/(2*r*r))/(1 - r*r)]
    return rhs

def lin(d, lam, f_of_r):
    def rhs(r, y):
        v, vp = y
        f = f_of_r(r)
        return [vp, (-((d-1)/r - 2*(lam+1)*r)*vp + ((d-1)*np.cos(2*f)/(r*r) + lam*(lam+1))*v)/(1 - r*r)]
    return rhs

def left_start(d, a):
    f3 = (a - (d-1)*a**3/3)/(d+2)
    return [a*R0 + f3*R0**3, a + 3*f3*R0**2]

def right_start(d, b):
    # f(1) from (d-3) f'(1) = (d-1) sin(2 f(1))/2, on the branch near pi/2; g1 = -b; first-order start in x
    k = (d-1)*MUT
    c = np.pi/2 - np.arcsin(2*(d-3)*b/k)/2
    g1 = -b
    g2 = g1*((7 - d) + k*np.cos(2*c))/(2*(5 - d))              # x^1 equation of the series in x = 1 - r
    # x^2 equation: (7-d) 3 g3 ... from P f_xx - Q f_x + R sin(2f) = 0 with P = 2x-5x^2+..., Q = (d-3)+(7-d)x-6x^2+...
    s2 = -2*g1*g1*np.sin(2*c) + 2*g2*np.cos(2*c)
    acc = -10*g2 - 2*(7 - d)*g2 + 6*g1 - (k/2)*s2
    g3 = -acc/(3*(7 - d))
    return c, [c + g1*X0 + g2*X0**2 + g3*X0**3, -(g1 + 2*g2*X0 + 3*g3*X0**2)]   # (f, f') at r = 1 - X0

def profile_mismatch(d, a, b):
    sl = solve_ivp(prof(d), (R0, RM), left_start(d, a), method='DOP853', rtol=1e-13, atol=1e-15, dense_output=True)
    c, y1 = right_start(d, b)
    sr = solve_ivp(prof(d), (1 - X0, RM), y1, method='DOP853', rtol=1e-13, atol=1e-15, dense_output=True)
    return sl, sr, c

def solve_profile(d, a0, b0):
    def F(u):
        sl, sr, c = profile_mismatch(d, *u)
        return [sl.y[0, -1] - sr.y[0, -1], sl.y[1, -1] - sr.y[1, -1]]
    u, info, ier, msg = fsolve(F, [a0, b0], xtol=1e-13, full_output=True)
    return u, ier

def lam_match(d, lam, sl, sr, c, a, bb):
    # background along each side: use dense output of each side's own range
    def f_left(r): return sl.sol(min(max(r, R0), RM))[0]
    def f_right(r): return sr.sol(min(max(r, RM), 1 - X0))[0]
    f3 = (a - (d-1)*a**3/3)/(d+2)
    v3 = ((lam+1)*(lam+2) - 2*(d-1)*a*a)/(2*d + 4)
    yl = [R0 + v3*R0**3, 1 + 3*v3*R0**2]
    L = solve_ivp(lin(d, lam, f_left), (R0, RM), yl, method='DOP853', rtol=1e-13, atol=1e-15)
    vp1 = ((d-1)*np.cos(2*c) + lam*(lam+1))/(d - 3 - 2*lam)       # v'(1) / v(1)
    A0 = d - 3 - 2*lam
    v1 = -vp1
    g1 = -bb
    C1 = -2*g1*np.sin(2*c)
    acc = -(4*lam + 4 - A0)*v1 - (d-1)*(np.cos(2*c)*v1 + C1) - lam*(lam+1)*(v1 - 2)
    v2 = -acc/(2*(2 - A0))
    R = solve_ivp(lin(d, lam, f_right), (1 - X0, RM), [1 + v1*X0 + v2*X0**2, -(v1 + 2*v2*X0)], method='DOP853',
                  rtol=1e-13, atol=1e-15)
    vL, vpL = L.y[0, -1], L.y[1, -1]; vR, vpR = R.y[0, -1], R.y[1, -1]
    w = (vL*vpR - vpL*vR)/(abs(vL*vpR) + abs(vpL*vR))
    k = 0
    while (d - 3)/2 - k > 0.01:       # poles of the right series at lam = (d-3)/2 - k: multiplied out
        w *= 2*k - (d - 3 - 2*lam); k += 1
    return w

def find_lam(d, a, b, lam0):
    sl, sr, c = profile_mismatch(d, a, b)
    f = lambda lam: lam_match(d, lam, sl, sr, c, a, b)
    xs = [lam0 + s for s in np.arange(-1.0, 1.0001, 0.05)]
    vals = [f(x) for x in xs]
    for x0, x1, v0, v1 in zip(xs, xs[1:], vals, vals[1:]):
        if v0*v1 < 0:
            return brentq(f, x0, x1, xtol=1e-13)
    raise ValueError('no sign change near lam0')

if __name__ == '__main__':
    args = [x for x in sys.argv[1:] if not x.startswith('--')]
    if '--mutate=coef' in sys.argv: MUT = 1.01
    d = float(args[0])
    if len(args) >= 4:
        a0, b0, lam0 = map(float, args[1:4])
    else:
        sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
        import wavemap_ss as w
        w.configure(args[0], 20, 60)
        a0, b0, lam0 = [float(x) for x in w.seed_f1(w.D)]
    (a, b), ier = solve_profile(d, a0, b0)
    lam = find_lam(d, a, b, lam0)
    print(json.dumps({'d': args[0], 'a': a, 'b': b, 'lambda1': lam, 'fsolve_ier': int(ier)}))
