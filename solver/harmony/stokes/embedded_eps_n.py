"""Homoclinic orbits of saddle-centers: the values eps_n where the oscillating tail of a localized wave vanishes.

Two systems, one method (python-flint arb as high-precision floats; nothing here is a rigorous enclosure):
 (B) BGP (Baldoma-Guardia-Pelinovsky, arXiv:2412.01563): eps^2 u'''' + (1 - eps^2) u'' - u + u^2 + 2 gamma u^3 = 0,
     gamma in (-1/9, 0). Eigenvalues of the origin +-1, +-i/eps. Their Theorem 1.1: eps_n ~ alpha/(n pi),
     alpha = arccosh(1/sqrt(1 + 9 gamma)).
 (M) the chi(2) normal form of Malomed-Wagenknecht-Champneys-Pearce (arXiv:nlin/0505012, Eq. 12):
     v'' = 2v + 2vw, w'' = -eps w - v^2.
     Eigenvalues +-sqrt 2, +-i sqrt eps. Their law eps_n = 3.27 n^(-6/5) (Eq. 37), fit 6e-5 + 2.8247 n^(-6/5) (Eq. 38).
Method. The decaying solution without oscillation is the 1-D stable manifold of the origin: y = P(s), s' = -lam s, a convergent
power series (coefficients by a linear recursion, no resonance since the other eigenvalues are not multiples of lam).
Start at s1 inside the radius, march back in x with a Taylor integrator to the k-th critical point of the first component
(u' = 0 for B, v' = 0 for M), and take the remaining condition there (u''' = 0 for B, w' = 0 for M): G_k(eps). The roots of G_k are
the eps_n, the k-th critical point being the centre of the even solution. Newton-type root finding (secant) on G_k in arb.
Reflection: the equations are even in x, so the marched variable t = x1 - x satisfies the same equations.

  python3 embedded_eps_n.py selftest                                         planted checks and controls (exit 1 on failure)
  python3 embedded_eps_n.py bgp --gamma=-1/18 --nmax=39 --procs=4 --out=bgp.json
  python3 embedded_eps_n.py normalscan --nmax=145 --procs=4 --dl=0.02 --emax=0.6 --emin=0.0058 --out=scan_a.json
  python3 embedded_eps_n.py normalscan --nmax=6 --procs=4 --dl=0.02 --emax=3.0 --emin=0.45 --out=scan_b.json   (k = 2..4)
  python3 embedded_eps_n.py normal --scan=scan_a.json,scan_b.json --ns=2,3,... --procs=4 --out=normal.json
  python3 embedded_eps_n.py csv bgp.json normal.json ... --out=data/embedded_eps_n.csv     every root, one row each
Both drivers refine every root at two precisions and exit 1 unless the two agree to 30 digits; --control=nl|K plants a bug in
the second run (the exit code must then be 1).
"""
import math
import os
import sys
import time
from operator import mul
from fractions import Fraction
from flint import arb, ctx

LN2 = math.log(2)
MUT = set()          # planted bugs, for the controls: ser_den, tay_lin (BGP series, Taylor), nrm_ser, nrm_tay (normal form)


def A(x):
    """arb from an int, a Fraction string like -1/18, or a decimal string"""
    if isinstance(x, arb):
        return x
    if isinstance(x, str) and "/" in x:
        f = Fraction(x)
        return arb(f.numerator) / arb(f.denominator)
    return arb(x)


def flog_abs(x):
    return float(abs(x).log())


# ---------------------------------------------------------------- model B: BGP's fourth-order equation
class BGP:
    name = "bgp"
    lam = 1

    def __init__(self, gamma, nl=1):
        self.gamma_s = gamma                  # kept as a string or Fraction: built at the working precision when used
        self.nl_s = nl                        # control: multiplies the nonlinear terms (1 = the equation)

    def g2(self):
        return 2 * A(self.gamma_s) * A(self.nl_s)

    def series(self, eps, K):
        """a[k], u = sum a_k s^k, s = e^(-x) c; a_1 = 1"""
        e2 = eps * eps
        g2 = self.g2()
        a = [arb(0), arb(1)]
        sq = [arb(0), arb(0)]
        for k in range(2, K + 1):
            sqk = sum(map(mul, a[1:k], a[k - 1:0:-1]))
            sq.append(sqk)
            cube = sum(map(mul, sq[2:k], a[k - 2:0:-1])) if k >= 3 else arb(0)
            a.append(-(sqk + g2 * cube) / ((k * k - (1.001 if 'ser_den' in MUT else 1)) * (e2 * k * k + 1)))
        return [a]

    def at(self, ser, s1):
        a = ser[0]
        out = [arb(0)] * 4
        pw = arb(1)
        for k in range(1, len(a)):
            pw = pw * s1
            t = a[k] * pw
            for m in range(4):
                out[m] += t * (-k) ** m
        return out                              # u, u', u'', u''' in x at x1

    def start(self, st):
        return [st[0], -st[1], st[2], -st[3]]    # in t = x1 - x

    def taylor(self, y0, eps, N, force=None):
        e2 = eps * eps
        g2 = self.g2()
        c = [y0[0], y0[1], y0[2] / 2, y0[3] / 6]
        sq = []
        for j in range(0, N - 3):
            r = c[j::-1]
            sqj = sum(map(mul, c[:j + 1], r))
            sq.append(sqj)
            cubej = sum(map(mul, sq[:j + 1], r))
            rhs = -(1 - e2) * (j + 2) * (j + 1) * c[j + 2] + (1.001 if 'tay_lin' in MUT else 1) * c[j] - sqj - g2 * cubej
            if force is not None:
                rhs += force(j)
            c.append(rhs / (e2 * (j + 4) * (j + 3) * (j + 2) * (j + 1)))
        return [c]

    def crit(self, cs):                          # polynomial whose zeros are the critical points: u'(t)
        return [(j + 1) * cs[0][j + 1] for j in range(len(cs[0]) - 1)]

    def second(self, cs, tau):                   # the second condition at the critical point: u'''(t)
        c = cs[0]
        d = [j * (j - 1) * (j - 2) * c[j] for j in range(3, len(c))]
        return horner(d, tau)


def horner(c, x):
    r = arb(0)
    for v in reversed(c):
        r = r * x + v
    return r


# ---------------------------------------------------------------- model M: the chi(2) normal form
class Normal:
    name = "normal"
    lam = None

    def __init__(self, epsmul=1):
        # control only: epsmul scales eps inside the equations (a scaling of the nonlinear terms alone is a rescaling of v, w
        # and leaves eps_n unchanged, so it is no control)
        self.em_s = epsmul

    @property
    def em(self):
        return A(self.em_s)

    def series(self, eps, K):
        """v = sum v_k s^k, w = sum w_k s^k, s = c e^(-sqrt2 x); v_1 = 1, w_1 = 0"""
        v = [arb(0), arb(1)]
        w = [arb(0), arb(0)]
        em = self.em
        for k in range(2, K + 1):
            vw = sum(map(mul, v[1:k], w[k - 1:0:-1]))
            vv = sum(map(mul, v[1:k], v[k - 1:0:-1]))
            v.append(vw / (k * k - (1.001 if 'nrm_ser' in MUT else 1)))
            w.append(-vv / (2 * k * k + eps * em))
        return [v, w]

    def at(self, ser, s1):
        lam = arb(2).sqrt()
        out = [arb(0)] * 4
        pw = arb(1)
        for k in range(1, len(ser[0])):
            pw = pw * s1
            f = -lam * k
            out[0] += ser[0][k] * pw
            out[1] += ser[0][k] * pw * f
            out[2] += ser[1][k] * pw
            out[3] += ser[1][k] * pw * f
        return out                              # v, v', w, w' in x at x1

    def start(self, st):
        return [st[0], -st[1], st[2], -st[3]]    # in t

    def taylor(self, y0, eps, N, force=None):
        v = [y0[0], y0[1]]
        w = [y0[2], y0[3]]
        em = self.em
        for j in range(0, N - 1):
            vw = sum(map(mul, v[:j + 1], w[j::-1]))
            vv = sum(map(mul, v[:j + 1], v[j::-1]))
            d = (j + 2) * (j + 1)
            v.append(((2.002 if 'nrm_tay' in MUT else 2) * v[j] + 2 * vw + (force[0](j) if force else 0)) / d)
            w.append((-eps * em * w[j] - vv + (force[1](j) if force else 0)) / d)
        return [v, w]

    def crit(self, cs):
        return [(j + 1) * cs[0][j + 1] for j in range(len(cs[0]) - 1)]

    def second(self, cs, tau):                   # w'(t) at the critical point
        return horner([(j + 1) * cs[1][j + 1] for j in range(len(cs[1]) - 1)], tau)

    def state(self, cs, tau):
        v, w = cs
        return [horner(v, tau), horner([(j + 1) * v[j + 1] for j in range(len(v) - 1)], tau),
                horner(w, tau), horner([(j + 1) * w[j + 1] for j in range(len(w) - 1)], tau)]


# BGP needs its own state(): y, y', y'', y''' from the Taylor coefficients c_j (y^(m) = sum j!/(j-m)! c_j tau^(j-m))
def _bgp_state(self, cs, tau):
    c = cs[0]
    out = []
    for m in range(4):
        coef = []
        for j in range(m, len(c)):
            f = 1
            for q in range(m):
                f *= (j - q)
            coef.append(f * c[j])
        out.append(horner(coef, tau))
    return out


BGP.state = _bgp_state


# ---------------------------------------------------------------- marching
def radius_series(ser):
    """radius of convergence in s: ratios of successive nonzero coefficients near the end (a component may have only odd
    or only even powers), the g-th root over a gap of g"""
    r = []
    for a in ser:
        nz = [k for k in range(len(a) - 14, len(a)) if k > 0 and a[k] != 0]
        for k0, k1 in zip(nz, nz[1:]):
            r.append(math.exp((flog_abs(a[k0]) - flog_abs(a[k1])) / (k1 - k0)))
    return min(r)


def step_size(cs, prec, hmax, hdiv=3.0):
    """h <= ratio of the last Taylor terms such that the truncation |c_j| h^j < 2^-(prec+6)"""
    N = len(cs[0]) - 1
    est = []
    for c in cs:
        for j in range(len(c) - 5, len(c)):
            if c[j] != 0:
                est.append(math.exp(-flog_abs(c[j]) / j))
    h = min(min(est) / hdiv, hmax)
    lim = -(prec + 6) * LN2
    while True:
        worst = max(flog_abs(c[j]) + j * math.log(h) for c in cs for j in range(len(c) - 4, len(c)) if c[j] != 0)
        if worst < lim:
            return h
        h *= 0.8


def find_tau(p, h, prec):
    """zero of the polynomial p (coefficients) in (0, h), sign change assumed: bisection to 1e-2 h then Newton"""
    lo, hi = arb(0), arb(h)
    flo = horner(p, lo)
    for _ in range(6):
        mid = ((lo + hi) / 2).mid()
        fm = horner(p, mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    tau = ((lo + hi) / 2).mid()
    dp = [(j + 1) * p[j + 1] for j in range(len(p) - 1)]
    eps_stop = arb(2) ** (-(prec - 12))
    for _ in range(60):
        d = (horner(p, tau) / horner(dp, tau)).mid()
        tau = (tau - d).mid()
        if abs(d) < eps_stop * (1 + abs(tau)):
            break
    return tau


def shoot(model, eps, kcrit, prec, sfrac=0.25, hdiv=3.0, K=None, hmax=0.9, tmax=60.0, detail=False, hcap=8.0):
    """G_kcrit(eps): the second condition at the kcrit-th critical point of the first component along the orbit on the
    stable manifold, marched back from s1 = sfrac * radius. Returns G (arb), or (G, info) if detail"""
    ctx.prec = prec
    eps = A(eps)
    if K is None:
        K = int((prec + 16) / math.log2(1 / sfrac)) + 12            # terms ~ sfrac^K: below 2^-(prec+16)
    ser = model.series(eps, K)
    rho = radius_series(ser)
    if model.name == "bgp":
        lam = arb(1)
    else:
        lam = arb(2).sqrt()
    s1 = arb(rho * sfrac)
    st = model.at(ser, s1)
    y0 = model.start(st)
    y0 = [x.mid() for x in y0]
    t = arb(0)
    count = 0
    steps = 0
    while float(t) < tmax:
        if steps > 4000:
            raise RuntimeError(f"shoot: more than 4000 steps at t = {float(t):.3f} (a blow-up of the orbit?)")
        hm = hmax
        if model.name == "bgp":
            hm = min(hmax, hcap * float(eps))          # a step of h sums terms up to e^(h/eps) of the oscillatory mode: ~h/eps nats lost
        # order for terms (h/rho)^N < 2^-(prec+10) with rho >= 3 (the step_size test below shrinks h if the guess was short)
        Ntay = int((prec + 10) * LN2 / math.log(max(1.5, 3.0 / hm))) + 12
        cs = model.taylor(y0, eps, Ntay)
        if model.name == "normal":
            wv = float(y0[2])
            om = math.sqrt(max(2.0 * (-1.0 - wv), 0.0)) + 1.0
            hm = min(hmax, 0.2 / om * 3.1415)
        h = step_size(cs, prec, hm, hdiv)
        p = model.crit(cs)
        p0 = p[0]
        ph = horner(p, arb(h))
        steps += 1
        if (p0 > 0) != (ph > 0):
            count += 1
            if count == kcrit:
                tau = find_tau(p, h, prec)
                G = model.second(cs, tau)
                info = {"T": float(t + tau), "x_star": float(-(t + tau)) + math.log(1.0), "steps": steps, "K": K,
                        "rho": rho, "s1": float(s1), "state": model.state(cs, tau)}
                return (G, info) if detail else G
        y0 = [x.mid() for x in model.state(cs, arb(h))]
        t = (t + h).mid()
    raise RuntimeError(f"critical point {kcrit} not reached by t = {tmax}")


# ---------------------------------------------------------------- the reduced equation u'' - u + u^2 + 2 gamma u^3 = 0 (planted case)
class Reduced(BGP):
    """eps -> 0 limit of BGP's equation: its homoclinic orbit is explicit, u0 = 3/(sqrt(1+9 gamma) cosh x + 1)"""
    name = "reduced"

    def taylor(self, y0, eps, N, force=None):
        g2 = self.g2()
        c = [y0[0], y0[1]]
        sq = []
        for j in range(0, N - 1):
            r = c[j::-1]
            sqj = sum(map(mul, c[:j + 1], r))
            sq.append(sqj)
            cubej = sum(map(mul, sq[:j + 1], r))
            c.append(((1.001 if 'tay_lin' in MUT else 1) * c[j] - sqj - g2 * cubej) / ((j + 2) * (j + 1)))
        return [c]

    def second(self, cs, tau):
        return arb(0)

    def state(self, cs, tau):
        c = cs[0]
        return [horner(c, tau), horner([j * c[j] for j in range(1, len(c))], tau), arb(0), arb(0)]


def march_to(model, y0, eps, T, prec, hdiv=3.0, hmax=0.9):
    """state at t = T (arb) from y0 at t = 0, by Taylor steps"""
    ctx.prec = prec
    N = int(prec * 0.62) + 50
    t = arb(0)
    y0 = [x.mid() for x in y0]
    while t < T:
        cs = model.taylor(y0, eps, N)
        h = step_size(cs, prec, hmax, hdiv)
        if t + h >= T:
            h = float(T - t) if float(T - t) > 0 else 0.0
            return model.state(cs, T - t)
        y0 = [x.mid() for x in model.state(cs, arb(h))]
        t = (t + h).mid()
    return y0


# ---------------------------------------------------------------- tests
def _tol(prec, slack=40):
    return arb(2) ** (-(prec - slack))


def selftest(verbose=True):
    """planted checks and controls; returns True when every check holds and every control fails"""
    results = []
    prec = 320

    def rec(name, ok, detail=""):
        results.append((name, bool(ok)))
        if verbose:
            print(f"{'ok  ' if ok else 'FAIL'} {name} {detail}")

    def battery():
        out = {}
        ctx.prec = prec
        # series residuals against the equations as written
        for nm, model, eps in (("bgp", BGP("-1/18"), A("0.3")), ("normal", Normal(), A("0.4"))):
            K = 160
            ser = model.series(eps, K)
            rho = radius_series(ser)
            s1 = arb(rho * 0.25)
            if nm == "bgp":
                a = ser[0]
                d = [sum(a[k] * (arb(-k)) ** m * s1 ** k for k in range(1, K + 1)) for m in range(5)]
                g = model.g2() / 2
                res = eps * eps * d[4] + (1 - eps * eps) * d[2] - d[0] + d[0] ** 2 + 2 * g * d[0] ** 3
            else:
                lam2 = arb(2)
                v, w = ser
                dv = [sum(v[k] * (arb(2).sqrt() * (-k)) ** m * s1 ** k for k in range(1, K + 1)) for m in (0, 2)]
                dw = [sum(w[k] * (arb(2).sqrt() * (-k)) ** m * s1 ** k for k in range(1, K + 1)) for m in (0, 2)]
                res = abs(dv[1] - 2 * dv[0] - 2 * dv[0] * dw[0]) + abs(dw[1] + eps * dw[0] + dv[0] ** 2)
            out["series_residual_" + nm] = abs(res) < _tol(prec)
        # forced Taylor: exact solution exp(a t) (BGP) and (exp(a t), exp(b t)) (normal form)
        eps = A("0.3")
        model = BGP("-1/18")
        a = arb("0.7")
        g2 = model.g2()
        lead = eps ** 2 * a ** 4 + (1 - eps ** 2) * a ** 2 - 1

        def fb(j):
            return (lead * a ** j + (2 * a) ** j + g2 * (3 * a) ** j) / arb.fac_ui(j) if False else \
                (lead * a ** j + (2 * a) ** j + g2 * (3 * a) ** j) / arb(math.factorial(j))
        N = 260
        cs = model.taylor([arb(1), a, a * a, a ** 3], eps, N, force=fb)
        tau = arb("0.4")
        out["forced_taylor_bgp"] = abs(horner(cs[0], tau) - (a * tau).exp()) < _tol(prec)
        nm_ = Normal()
        b = arb("-0.45")
        ev = A("0.4")
        fv = lambda j: ((a * a - 2) * a ** j - 2 * (a + b) ** j) / arb(math.factorial(j))
        fw = lambda j: ((b * b + ev) * b ** j + (2 * a) ** j) / arb(math.factorial(j))
        cs = nm_.taylor([arb(1), a, arb(1), b], ev, 200, force=(fv, fw))
        out["forced_taylor_normal"] = (abs(horner(cs[0], tau) - (a * tau).exp()) < _tol(prec)
                                       and abs(horner(cs[1], tau) - (b * tau).exp()) < _tol(prec))
        # the explicit homoclinic orbit of the reduced equation: first critical point of the marched orbit is the centre
        gam = "-1/18"
        red = Reduced(gam)
        Aq = (1 + 9 * A(gam)).sqrt()
        cc = 6 / Aq
        ser = red.series(arb(0), 200)
        rho = radius_series(ser)
        s1 = arb(rho * 0.25)
        x1 = (cc / s1).log()
        y0 = red.start(red.at(ser, s1))
        N = int(prec * 0.62) + 50
        t = arb(0)
        y0 = [x.mid() for x in y0]
        tstar = None
        for _ in range(50):
            cs = red.taylor(y0, arb(0), N)
            h = step_size(cs, prec, 0.9)
            p = red.crit(cs)
            if (p[0] > 0) != (horner(p, arb(h)) > 0):
                tau = find_tau(p, h, prec)
                tstar = t + tau
                ustar = horner(cs[0], tau)
                break
            y0 = [x.mid() for x in red.state(cs, arb(h))]
            t = (t + h).mid()
        out["reduced_centre_position"] = tstar is not None and abs(tstar - x1) < _tol(prec, 60)
        out["reduced_centre_height"] = tstar is not None and abs(ustar - 3 / (Aq + 1)) < _tol(prec, 60)
        # the stable-manifold point against a march from deeper in the tail (BGP and normal form)
        for nm, model, eps_, K in (("bgp", BGP("-1/18"), A("0.3"), 160), ("normal", Normal(), A("0.4"), 160)):
            ser = model.series(eps_, K)
            rho = radius_series(ser)
            lam = arb(1) if nm == "bgp" else arb(2).sqrt()
            s1 = arb(rho * 0.25)
            s0 = s1 * (arb(-1.5)).exp()
            Dt = arb("1.5") / lam * lam                 # s decays as e^(-lam x): s0 = s1 e^(-lam Dt) with lam Dt = 1.5 -> Dt = 1.5 / lam
            Dt = arb("1.5") / lam
            st0 = model.start(model.at(ser, s0))
            # marching backward in t from s0 moves up the orbit to s0 e^(+lam t): reach s1 at t = Dt
            stM = march_to(model, st0, eps_, Dt, prec)
            st1 = model.start(model.at(ser, s1))
            out["consistency_" + nm] = max(abs(x - y) for x, y in zip(stM, st1)) < _tol(prec, 60)
        return out

    base = battery()
    for k, v in base.items():
        rec(k, v)
    for mut in ("ser_den", "tay_lin", "nrm_ser", "nrm_tay"):
        MUT.clear(); MUT.add(mut)
        bad = battery()
        MUT.clear()
        fired = [k for k, v in bad.items() if not v]
        rec(f"control {mut}: at least one check fails", len(fired) > 0, f"({', '.join(fired)})")
    return all(ok for _, ok in results)


# ---------------------------------------------------------------- BGP: scan, refine, drivers
def bgp_alpha(gamma):
    g = float(Fraction(gamma))
    return math.acosh(1 / math.sqrt(1 + 9 * g))


def bgp_bits(eps, extra):
    """working bits: the tail oscillation is ~ e^(-pi/eps), so absolute accuracy 2^-bits must be far below it"""
    return int(math.pi / eps / LN2) + extra


def scan_bgp(gamma, nmax, th0=1.2, dth=math.pi / 8, extra=150):
    """brackets (theta_lo, theta_hi), theta = alpha/eps, of the sign changes of G_1 for eps >= alpha/(nmax pi)"""
    m = BGP(gamma)
    alpha = bgp_alpha(gamma)
    rows = []
    th = th0
    while th < (nmax + 0.5) * math.pi:
        eps = alpha / th
        try:
            G = shoot(m, repr(eps), 1, bgp_bits(eps, extra))
            rows.append((th, 1 if G.mid() > 0 else -1))
        except RuntimeError:                         # no critical point reached: no sign recorded at this eps
            rows.append((th, 0))
        th += dth
    return [(a[0], b[0]) for a, b in zip(rows, rows[1:]) if a[1] and b[1] and a[1] != b[1]]


def refine(model, kcrit, e_lo, e_hi, prec, sfrac, hdiv, tolbits, K=None, hcap=8.0):
    """root of G_kcrit in [e_lo, e_hi] (floats): 8 bisections then secant. Returns (eps arb, G at eps)"""
    f = lambda e: shoot(model, e, kcrit, prec, sfrac=sfrac, hdiv=hdiv, K=K, hcap=hcap).mid()
    ctx.prec = prec
    a, b = arb(e_lo), arb(e_hi)
    fa, fb = f(a), f(b)
    assert (fa > 0) != (fb > 0), "no sign change in the bracket"
    for _ in range(8):
        ctx.prec = prec
        c = ((a + b) / 2).mid()
        fc = f(c)
        if (fc > 0) == (fa > 0):
            a, fa = c, fc
        else:
            b, fb = c, fc
    e0, f0, e1, f1 = a, fa, b, fb
    for _ in range(40):
        ctx.prec = prec
        if f1 == f0:
            break
        e2 = (e1 - f1 * (e1 - e0) / (f1 - f0)).mid()
        e0, f0 = e1, f1
        e1, f1 = e2, f(e2)
        if abs(e1 - e0) < arb(2) ** (-tolbits) * abs(e1):
            break
    return e1, f1


RUNS = {"A": dict(extra=220, sfrac=0.25, hdiv=3.0, hcap=8.0), "B": dict(extra=380, sfrac=0.15, hdiv=4.5, hcap=5.0)}


def bgp_root(args):
    gamma, n, bracket, control = args
    try:
        os.nice(10)
    except Exception:
        pass
    alpha = bgp_alpha(gamma)
    e_lo, e_hi = alpha / bracket[1], alpha / bracket[0]
    out = {"n": n}
    for tag in ("A", "B"):
        r = RUNS[tag]
        prec = bgp_bits(e_lo, r["extra"])
        model = BGP(gamma)
        K = None
        if tag == "B" and control == "nl":
            model = BGP(gamma, nl="1.0001")
        if tag == "B" and control == "K":
            K = 12
        t0 = time.time()
        try:
            e, G = refine(model, 1, e_lo, e_hi, prec, r["sfrac"], r["hdiv"], tolbits=prec - 60, K=K, hcap=r["hcap"])
        except AssertionError:                       # a planted bug can remove the sign change: that is a disagreement
            out["B"] = {"eps": "nan", "G": "no sign change in the bracket", "prec": prec, "seconds": round(time.time() - t0, 1)}
            out["digits_agree"] = 0.0
            out["theta_minus_n_pi"] = float("nan")
            out.pop("A_arb", None)
            return out
        ctx.prec = prec
        out[tag] = {"eps": e.str(60, radius=False), "G": G.str(5, radius=False), "prec": prec, "seconds": round(time.time() - t0, 1)}
        out[tag + "_arb"] = e
    ctx.prec = 600
    d = out["A_arb"] - out["B_arb"]
    out["digits_agree"] = 999.0 if d == 0 else float(-(abs(d) / abs(out["A_arb"])).log() / math.log(10))
    ctx.prec = 600
    out["theta_minus_n_pi"] = float(alpha / out["B_arb"] - n * math.pi)
    del out["A_arb"], out["B_arb"]
    return out


def bgp_driver(gamma, nmax, procs, control, outpath, ns=None, th0=1.2):
    import concurrent.futures as cf
    import multiprocessing as mp
    import json
    t0 = time.time()
    brs = scan_bgp(gamma, nmax, th0=th0)
    print(f"scan: {len(brs)} sign changes in {time.time() - t0:.1f} s", flush=True)
    todo = [(gamma, i + 1, b, control) for i, b in enumerate(brs) if ns is None or (i + 1) in ns]
    res = []
    with cf.ProcessPoolExecutor(max_workers=procs, mp_context=mp.get_context("spawn")) as ex:
        for r in ex.map(bgp_root, todo):
            res.append(r)
            print(f"n={r['n']:3d} eps={r['B']['eps'][:48]} digits agree {r['digits_agree']:.1f} "
                  f"theta-n*pi={r['theta_minus_n_pi']:.6f} ({r['A']['seconds']}s, {r['B']['seconds']}s)", flush=True)
    json.dump({"gamma": gamma, "alpha": bgp_alpha(gamma), "control": control, "roots": res}, open(outpath, "w"), indent=1)
    worst = min(r["digits_agree"] for r in res)
    print(f"minimum agreement {worst:.1f} digits over {len(res)} roots; total {time.time() - t0:.0f} s")
    return worst

# ------------------------------------------------- normal form (Malomed-Wagenknecht-Champneys-Pearce, Eq. 12): collect, scan, refine
def collect(model, eps, kmax, prec, sfrac=0.25, hdiv=3.0, K=None, hmax=0.9, tmax=120.0, wh=1.0):
    """one march from the stable manifold back along the orbit; for each of the first kmax critical points of the first
    component (v' = 0) returns (G_k, t_k, v, w) with G_k = w' there. Returns the list (shorter if tmax is reached).
    Steps are limited so that omega h <= wh (omega = local frequency of v), which leaves at most one critical point per step"""
    ctx.prec = prec
    eps = A(eps)
    if K is None:
        K = int((prec + 16) / math.log2(1 / sfrac)) + 12
    ser = model.series(eps, K)
    rho = radius_series(ser)
    s1 = arb(rho * sfrac)
    y0 = [x.mid() for x in model.start(model.at(ser, s1))]
    t = arb(0)
    out = []
    nsteps = 0
    while float(t) < tmax and len(out) < kmax:
        nsteps += 1
        if nsteps > 20000:
            raise RuntimeError(f"collect: more than 20000 steps (t = {float(t):.3f}, {len(out)} critical points)")
        wv = float(y0[2])
        om = math.sqrt(max(2.0 * (-1.0 - wv), 0.0)) + 1.0
        hm = min(hmax, wh / om)
        Ntay = int((prec + 10) * LN2 / math.log(max(1.5, 2.0 / hm))) + 12      # (h/rho)^N < 2^-(prec+10), rho >= 2 assumed
        cs = model.taylor(y0, eps, Ntay)
        h = step_size(cs, prec, hm, hdiv)
        p = model.crit(cs)
        if (p[0] > 0) != (horner(p, arb(h)) > 0):
            tau = find_tau(p, h, prec)
            st = model.state(cs, tau)
            out.append((model.second(cs, tau), float(t + tau), st[0], st[2]))
        y0 = [x.mid() for x in model.state(cs, arb(h))]
        t = (t + h).mid()
    return out


def refine_normal(args):
    k, bracket, control = args
    try:
        os.nice(10)
    except Exception:
        pass
    out = {"k": k}
    for tag, extra in (("A", 0), ("B", 96)):
        prec = 192 + extra
        model = Normal(epsmul="1.0001" if (tag == "B" and control == "nl") else 1)
        K = 12 if (tag == "B" and control == "K") else None
        sfrac, hdiv = (0.25, 3.0) if tag == "A" else (0.15, 4.5)
        f = lambda e: collect(model, e, k, prec, sfrac=sfrac, hdiv=hdiv, K=K)[k - 1][0].mid()
        t0 = time.time()
        ctx.prec = prec
        a, b = arb(bracket[0]), arb(bracket[1])
        fa, fb = f(a), f(b)
        if (fa > 0) == (fb > 0):                   # a planted bug can remove the sign change: that is a disagreement
            out["B"] = {"eps": "nan", "G": "no sign change in the bracket", "prec": prec, "seconds": round(time.time() - t0, 1)}
            out["digits_agree"] = 0.0
            out.pop("A_arb", None)
            return out
        for _ in range(8):
            ctx.prec = prec
            c = ((a + b) / 2).mid()
            fc = f(c)
            if (fc > 0) == (fa > 0):
                a, fa = c, fc
            else:
                b, fb = c, fc
        e0, f0, e1, f1 = a, fa, b, fb
        for _ in range(40):
            ctx.prec = prec
            if f1 == f0:
                break
            e2 = (e1 - f1 * (e1 - e0) / (f1 - f0)).mid()
            e0, f0 = e1, f1
            e1, f1 = e2, f(e2)
            if abs(e1 - e0) < arb(2) ** (-(prec - 60)) * abs(e1):
                break
        g = collect(model, e1, k, prec, sfrac=sfrac, hdiv=hdiv, K=K)
        out[tag] = {"eps": e1.str(60, radius=False), "G": f1.str(5, radius=False), "prec": prec, "seconds": round(time.time() - t0, 1),
                    "t_centre": g[k - 1][1], "v_centre": float(g[k - 1][2]), "w_centre": float(g[k - 1][3])}
        out[tag + "_arb"] = e1
    ctx.prec = 600
    d = out["A_arb"] - out["B_arb"]
    out["digits_agree"] = 999.0 if d == 0 else float(-(abs(d) / abs(out["A_arb"])).log() / math.log(10))
    del out["A_arb"], out["B_arb"]
    return out


def _scan_work(args):
    eps_list, kmax, prec, tmax = args
    try:
        os.nice(10)
    except Exception:
        pass
    m = Normal()
    out = []
    for e in eps_list:
        g = collect(m, repr(e), kmax, prec, tmax=tmax)
        out.append((e, [bool(x[0].mid() > 0) for x in g]))
    return out


def normal_scan(kmax, procs, dl, emax, emin, outpath, prec=160, tmax=45.0):
    """signs of G_k (k <= kmax) on a log grid in eps from emax down to emin; brackets of the sign changes per k, written as json"""
    import multiprocessing as mp
    import json
    grid = []
    e = emax
    while e > emin:
        grid.append(e)
        e *= math.exp(-dl)
    chunks = [(grid[i::procs * 6], kmax, prec, tmax) for i in range(procs * 6)]
    t0 = time.time()
    with mp.get_context("spawn").Pool(procs) as pool:
        res = [r for part in pool.map(_scan_work, chunks) for r in part]
    res.sort(key=lambda r: -r[0])
    brs = {}
    for (e1, s1), (e2, s2) in zip(res, res[1:]):
        for k in range(min(len(s1), len(s2))):
            if s1[k] != s2[k]:
                brs.setdefault(k + 1, []).append((e2, e1))
    json.dump({"kmax": kmax, "dl": dl, "emax": emax, "emin": emin, "brackets": {str(k): v for k, v in brs.items()}}, open(outpath, "w"))
    print(f"scan: {len(res)} points, {sum(len(v) for v in brs.values())} sign changes over {len(brs)} values of k, {time.time() - t0:.0f} s")
    return brs


def normal_driver(kmax, procs, control, outpath, ks=None, scan=None):
    """refine the smallest-eps sign change of each G_k (the main branch) at two precisions; the brackets come from a scan file
    (the scan_par.py run: brackets per k, eps decreasing along each list) or from a scan made here"""
    import concurrent.futures as cf
    import multiprocessing as mp
    import json
    t0 = time.time()
    if scan:
        brs = {}
        for path in scan.split(","):
            for k, v in json.load(open(path))["brackets"].items():
                brs.setdefault(int(k), []).extend(tuple(b) for b in v)
        for k in brs:
            brs[k].sort(key=lambda b: -(b[0] + b[1]))           # eps decreasing: the last bracket is the smallest-eps root, the main branch
    else:
        sys.exit("normal needs --scan (the json of normalscan)")
    print(f"scan: {sum(len(v) for v in brs.values())} sign changes over {len(brs)} values of k", flush=True)
    todo = [(k, v[-1], control) for k, v in sorted(brs.items()) if ks is None or k in ks]
    res = []
    with cf.ProcessPoolExecutor(max_workers=procs, mp_context=mp.get_context("spawn")) as ex:
        for r in ex.map(refine_normal, todo):
            res.append(r)
            print(f"k={r['k']:3d} eps={r['B']['eps'][:48]} digits agree {r['digits_agree']:.1f} ({r['A']['seconds']}s, {r['B']['seconds']}s)", flush=True)
    json.dump({"control": control, "scan": scan, "roots": res}, open(outpath, "w"), indent=1)
    worst = min(r["digits_agree"] for r in res)
    print(f"minimum agreement {worst:.1f} digits over {len(res)} roots; total {time.time() - t0:.0f} s")
    return worst


def write_csv(paths, out):
    """One row per root of the result files PATHS (bgp or normal), in the order given; returns the smallest agreement."""
    import csv, json
    fields = ["system", "parameter", "n", "eps_n", "eps_n_other_run", "digits_agree", "bits_run_A", "bits_run_B", "note"]
    rows = []
    for path in paths:
        d = json.load(open(path))
        if "gamma" in d:
            for r in d["roots"]:
                rows.append(dict(system="bgp", parameter="gamma=" + d["gamma"], n=r["n"], eps_n=r["B"]["eps"],
                                 eps_n_other_run=r["A"]["eps"], digits_agree=round(r["digits_agree"], 1),
                                 bits_run_A=r["A"]["prec"], bits_run_B=r["B"]["prec"],
                                 note=f"theta_n - n pi = {r['theta_minus_n_pi']:.8f}, theta = alpha/eps"))
        else:
            for r in sorted(d["roots"], key=lambda r: r["k"]):
                rows.append(dict(system="normal_form", parameter="v''=2v+2vw, w''=-eps w-v^2", n=r["k"], eps_n=r["B"]["eps"],
                                 eps_n_other_run=r["A"]["eps"], digits_agree=round(r["digits_agree"], 1),
                                 bits_run_A=r["A"]["prec"], bits_run_B=r["B"]["prec"],
                                 note=f"centre at t={r['B']['t_centre']:.6f} v={r['B']['v_centre']:.6f} w={r['B']['w_centre']:.6f}"))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    worst = min(r["digits_agree"] for r in rows)
    print(f"{len(rows)} roots to {out}, smallest agreement {worst} digits")
    return worst


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["selftest", "bgp", "normal", "normalscan", "csv"])
    ap.add_argument("files", nargs="*", help="csv: the result files of bgp and normal")
    ap.add_argument("--gamma", default="-1/18")
    ap.add_argument("--nmax", type=int, default=12)
    ap.add_argument("--ns", default=None, help="comma list of n to refine")
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--control", default="", help="nl or K: mutate the second run (the agreement must fail)")
    ap.add_argument("--out", default="roots.json")
    ap.add_argument("--dl", type=float, default=0.02)
    ap.add_argument("--emax", type=float, default=0.6)
    ap.add_argument("--emin", type=float, default=0.0058)
    ap.add_argument("--th0", type=float, default=1.2, help="bgp scan starts at theta = alpha/eps = th0")
    ap.add_argument("--scan", default=None, help="json of normalscan (comma list to merge several)")
    a = ap.parse_args()
    if a.cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    if a.cmd == "bgp":
        ns = {int(x) for x in a.ns.split(",")} if a.ns else None
        w = bgp_driver(a.gamma, a.nmax, a.procs, a.control, a.out, ns, th0=a.th0)
        sys.exit(0 if (w >= 30) else 1)
    if a.cmd == "normalscan":
        normal_scan(a.nmax, a.procs, a.dl, a.emax, a.emin, a.out)
        sys.exit(0)
    if a.cmd == "normal":
        ks = {int(x) for x in a.ns.split(",")} if a.ns else None
        w = normal_driver(a.nmax, a.procs, a.control, a.out, ks, scan=a.scan)
        sys.exit(0 if (w >= 30) else 1)
    if a.cmd == "csv":
        sys.exit(0 if write_csv(a.files, a.out) >= 30 else 1)
