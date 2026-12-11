"""Independent float64 check of the Yahil family: shares no code with yahil_core.py (no arb series, no (R, S, w)
variables, no closed form, no mass identity).  The ODEs in (R, U, M) come straight from the PDE reduction of
yahil_derive.pde_residuals (sympy), with M' = y^2 R integrated as its own equation.  Shooting from the origin with
scipy's DOP853: for a trial R0 the integration runs until the sonic denominator vanishes; the sign of the
R-numerator there says whether R0 is above or below the one that passes through (bisection).
usage: yahil_float_check.py <family.jsonl> <g1,g2,...>   (g dyadic and above 1.134: 1.1875, 1.25, ...)
Exit 0 only if every g agrees with the arb solution to 1e-6 for R0 and 1e-5 for y_s (relative; y_s is read off the near-critical trajectory, so it is the looser) and the control (a wrong gravity
coefficient 2.2) disagrees by more than 1e-3."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
import yahil_derive as yd

y = yd.y


def build(gam, grav=2, press=1):
    """lambdified (R', U', det) as functions of (y, R, U, M) for a rational g."""
    cont, mom, _ = yd.pde_residuals(gam, grav=grav, press=press)
    Rp, Up = sp.symbols('Rp Up'); Rs, Us, Ms = sp.symbols('Rs Us Ms')
    sub = lambda e: e.subs(sp.Derivative(yd.R(y), y), Rp).subs(sp.Derivative(yd.U(y), y), Up) \
        .subs({yd.R(y): Rs, yd.U(y): Us, yd.M(y): Ms})
    c, m = sub(cont), sub(mom)
    A, b = sp.linear_eq_to_matrix([c, m], [Rp, Up])
    det = A.det()
    num = A.adjugate() * b                    # Cramer: R' = num[0]/det, U' = num[1]/det; num does not blow up at det = 0
    f = sp.lambdify((y, Rs, Us, Ms), [num[0], num[1], det], 'numpy')
    return f


def shoot(f, gam, R0, y0=2e-6, ymax=200.0):
    """integrate from the origin; returns (y_event, sign of R' numerator there, state) or (None, 0, None) when the run
    ends without the sonic denominator vanishing (a NaN while locating the zero counts as an event at y = inf)."""
    g = float(gam)
    # small-y start: U = -2y/3, M = y^3 R0/3 (the regular family)
    state = [R0, -2 * y0 / 3, y0 ** 3 * R0 / 3]
    def rhs(t, s):
        nR, nU, det = f(t, s[0], s[1], s[2])
        return [nR / det, nU / det, t * t * s[0]]
    def ev(t, s):
        return f(t, s[0], s[1], s[2])[2]
    ev.terminal = True
    try:
        r = solve_ivp(rhs, [y0, ymax], state, method='DOP853', rtol=1e-13, atol=1e-15, events=ev)
    except ValueError:                                # NaN inside the event root-finder: the denominator vanishes there
        return float('inf'), 0, None
    if r.status == 1:
        ye = r.t_events[0][0]
        se = r.y_events[0][0]
        return ye, np.sign(f(ye, se[0], se[1], se[2])[0]), se
    return None, 0, None


def terminates(f, R0, y0, y_end):
    """True if the trajectory from the origin cannot be continued to y_end (the sonic denominator vanishes, or the
    integrator cannot step: a turning point near a singularity)."""
    state = [R0, -2 * y0 / 3, y0 ** 3 * R0 / 3]
    def rhs(t, s):
        nR, nU, det = f(t, s[0], s[1], s[2])
        return [nR / det, nU / det, t * t * s[0]]
    def ev(t, s):
        return f(t, s[0], s[1], s[2])[2]
    ev.terminal = True
    try:
        r = solve_ivp(rhs, [y0, y_end], state, method='DOP853', rtol=1e-13, atol=1e-15, events=ev)
    except ValueError:
        return True
    return r.status != 0


def critical(f, gam, R0_guess, ys_guess, width=1e-3, y0=2e-6):
    """Bisect on 'the trajectory cannot be continued to y = 1.3 y_hint': above the critical R0 it ends before the sonic
    point, below it it passes by (valid where the sonic point is a saddle, g above about 1.134: at a node a range
    of R0 ends at the sonic curve).  y_hint (the stored y_s) only sets the window, the value comes from the shooting."""
    y_end = 1.3 * ys_guess
    lo, hi = R0_guess * (1 - width), R0_guess * (1 + width)
    assert not terminates(f, lo, y0, y_end) and terminates(f, hi, y0, y_end), \
        'the bracket (%s, %s) does not straddle pass / terminate' % (lo, hi)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if terminates(f, mid, y0, y_end):
            hi = mid
        else:
            lo = mid
    # the sonic point is where the normalized denominator is smallest along the near-critical solution
    return 0.5 * (lo + hi), min(sonic_location(f, v, ymax=y_end) for v in (lo, hi))


def sonic_location(f, R0, y0=2e-6, ymax=50.0):
    """First local minimum of the normalized denominator along the near-critical trajectory (the near-passage of the
    sonic point); the later zero of the denominator, where the run ends, is not the sonic point.  ymax only limits the
    window of the integration (the stored y_s times 1.5), it does not enter the value."""
    from scipy.optimize import minimize_scalar
    state = [R0, -2 * y0 / 3, y0 ** 3 * R0 / 3]
    def rhs(t, s):
        nR, nU, det = f(t, s[0], s[1], s[2])
        return [nR / det, nU / det, t * t * s[0]]
    def ev(t, s):
        return f(t, s[0], s[1], s[2])[2]
    ev.terminal = True
    r = solve_ivp(rhs, [y0, ymax], state, method='DOP853', rtol=1e-13, atol=1e-15, events=ev, dense_output=True)
    def detn(t):
        R, U, M = r.sol(t)
        return abs(f(t, R, U, M)[2]) / (1.0 + U * U + R)
    d = np.array([detn(t) for t in r.t])
    # the sonic near-passage: the first local minimum of detn that falls below 1e-2 (after the origin region)
    for i in range(2, len(d) - 1):
        if r.t[i] > 0.05 and d[i] < 1e-2 and d[i] <= d[i - 1] and d[i] <= d[i + 1]:
            res = minimize_scalar(detn, bounds=(r.t[i - 1], r.t[i + 1]), method='bounded', options=dict(xatol=1e-13))
            return res.x
    return r.t[-1]


def main():
    rows = {round(float(json.loads(l)['g']), 9): json.loads(l) for l in open(sys.argv[1])}
    ok = True
    worst = 0.0
    for gs in sys.argv[2].split(','):
        gam = sp.nsimplify(gs, rational=True)
        row = rows[round(float(gam), 9)]
        R0a, ysa = float(row['R0']), float(row['ys'])
        f = build(gam)
        R0f, ysf = critical(f, gam, R0a, ysa)
        dR, dy = abs(R0f / R0a - 1), abs(ysf / ysa - 1)
        worst = max(worst, dR, dy)
        good = dR < 1e-6 and dy < 1e-5
        print('g = %s: arb R0 = %.12g, float R0 = %.12g (rel %.1e); arb y_s = %.12g, float y_s = %.12g (rel %.1e)  %s'
              % (gs, R0a, R0f, dR, ysa, ysf, dy, 'ok' if good else 'FAIL'))
        ok &= good
    # control: a wrong gravity coefficient must be seen
    gam = sp.nsimplify(sys.argv[2].split(',')[0], rational=True)
    row = rows[round(float(gam), 9)]
    fb = build(gam, grav=sp.Rational(22, 10))
    try:
        R0b, ysb = critical(fb, gam, float(row['R0']), float(row['ys']), width=0.5)
        dd = max(abs(R0b / float(row['R0']) - 1), abs(ysb / float(row['ys']) - 1))
    except AssertionError:
        dd = float('inf')
    fired = dd > 1e-3
    print('control gravity 2.2: change vs arb solution %.2e  %s' % (dd, 'fires' if fired else 'DOES NOT FIRE'))
    ok &= fired
    print('PASS' if ok else 'FAIL', '(worst relative disagreement %.1e)' % worst)
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
