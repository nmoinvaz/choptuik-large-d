"""Referee's certificate for notes/NO_ECHO_EVERY_REAL_D.md, written before its author read no_echo_every_real_D.py.

    python3 no_echo_every_real_D_review.py --csv=no_echo_every_real_D_review.csv
    python3 no_echo_every_real_D_review.py --lemma --csv=no_echo_every_real_D_review_lemma.csv
    python3 no_echo_every_real_D_review.py --lemma --mutate=lemma                  (the note's 0.866; must exit 1)
    python3 no_echo_every_real_D_review.py --compare=no_echo_every_real_D.csv      (the note's balls against ours)
    python3 no_echo_every_real_D_review.py --mutate=sign | same | drop | coef      (each must exit 1)
    python3 no_echo_every_real_D_review.py --compare=no_echo_every_real_D.csv --mutate=shift    (must exit 1)

Equation, from (w+psi)^2 psi' = n((1+w)psi - w) with t = 1+w, zeta = 1/(1-t^2), e = (w+psi)/(t-1/t) - 1,
m = 1/sqrt(n), zeta = 1 + m q:

    de/dq = q e/(2 zeta (1+e)^2) + e (1+2mq)/(2 zeta q) + 1/(2q),     analytic in m down to m = 0,
    omega = (n/2)(zeta - 1 - ln zeta) = q^2 g(mq)/2,   g(z) = (z - ln(1+z))/z^2.

Method: an approximate solution, polynomial in the path parameter s and in mu (m = m0 + r mu), made in floating point;
its residual in the polynomial form of the equation is bounded from ball coefficients, and the true error follows from
|d|' <= Re(dF/de) |d| + |residual| (the logarithmic norm).  No Taylor steps, no Picard box, no root is certified for
the equation.  The only part shared with the program under review is python-flint's arb and acb.

Start, on the two sides of the slit, where q and e are real: with N(e) = q^2 e + (1+e)^2 (e (1+2mq) + zeta),
de/dq = N/(2 zeta q (1+e)^2), so signs of N at e = 0 and e = -BETA keep e in [-BETA, 0], from q = +infinity leftwards
(f_1) and from the center q = -1/m rightwards (f_c).

Path in omega, above the slit for f_1 and below it for f_c: 26 to 40 -> 22 (on the slit) -> 22 +- Y i -> -X +- Y i -> -X -> -1.
"""

import argparse
import cmath
import csv
import math
import sys
from fractions import Fraction

import numpy as np
from flint import acb, acb_poly, arb, ctx

ctx.prec = 100
NS, NMU = 14, 4
BETA = 0.02
NPIECE = 64


# -------------------------------------------------------------------------------------------- floating point part
def omega_path(y, side, far=40.0, turn=22.0, x_drop=1.5, step=0.5):
    """Vertices of the path in the omega plane, from the slit at Re omega = far to omega = -1."""
    sg = 1 if side == "1" else -1

    def leg(a, b, h):
        k = max(1, int(math.ceil(abs(b - a) / h - 1e-12)))
        return [a + (b - a) * j / k for j in range(k + 1)]

    pts = leg(far + 0j, turn + 0j, step)
    pts += leg(turn + 0j, turn + sg * y * 1j, step)[1:]
    pts += leg(turn + sg * y * 1j, -x_drop + sg * y * 1j, step)[1:]
    pts += leg(-x_drop + sg * y * 1j, -x_drop + 0j, step)[1:]
    pts += leg(-x_drop + 0j, -1.0 + 0j, 0.25)[1:]
    return pts


def expm1c(w):
    if abs(w) < 0.1:
        t, s = w, w
        for k in range(2, 20):
            t *= w / k
            s += t
        return s
    return cmath.exp(w) - 1


def solve_w(omega, m, w):
    """Newton for exp(w) - 1 - w = 2 m^2 omega, w = ln zeta."""
    for _ in range(60):
        ex = expm1c(w)
        if abs(w) < 0.1:
            t, lhs = w, 0j
            for k in range(2, 24):
                t *= w / k
                lhs += t
        else:
            lhs = ex - w
        d = (lhs - 2 * m * m * omega) / ex
        w -= d
        if abs(d) < 1e-16 * (abs(w) + 1e-3):
            break
    return w


def q_vertices(path, m):
    """q = (zeta - 1)/m at every vertex, continued backwards from omega = -1."""
    om = path[-1]
    q = 2j * math.sqrt(-om.real)
    for _ in range(60):
        z = m * q
        f = z - cmath.log(1 + z) - 2 * m * m * om
        q -= f / (m * z / (1 + z))
    w = cmath.log(1 + m * q)
    out = [None] * len(path)
    prev = om
    for i in range(len(path) - 1, -1, -1):
        target = path[i]
        k = max(1, int(abs(target - prev) / 0.05) + 1)
        for j in range(1, k + 1):
            w = solve_w(prev + (target - prev) * j / k, m, w)
        prev = target
        out[i] = expm1c(w) / m
    for i, p in enumerate(path):
        if p.imag == 0 and p.real > 0:
            out[i] = complex(out[i].real, 0.0)
    return out


def cheb_nodes_lobatto(n):
    return np.array([-math.cos(math.pi * j / n) for j in range(n + 1)])


SN = cheb_nodes_lobatto(NS)
VS = np.vander(SN, NS + 1, increasing=True)
VSI = np.linalg.inv(VS)
DS = (np.vander(SN, NS + 1, increasing=True)[:, :-1] * np.arange(1, NS + 1)) @ VSI[1:, :]
MU = np.array([math.cos(math.pi * (2 * j + 1) / (2 * (NMU + 1))) for j in range(NMU + 1)])
VMI = np.linalg.inv(np.vander(MU, NMU + 1, increasing=True))


def rhs_float(q, e, m, mut):
    zeta = 1 + m * q
    src = -1.0 if mut == "sign" else 1.0
    cf = 1.001 if mut == "coef" else 1.0
    f = q * e / (2 * zeta * (1 + e) ** 2) + cf * e * (1 + 2 * m * q) / (2 * zeta * q) + src / (2 * q)
    fe = q * (1 - e) / (2 * zeta * (1 + e) ** 3) + cf * (1 + 2 * m * q) / (2 * zeta * q)
    return f, fe


def collocate(va, vb, e0, m, mut):
    """Values at the s nodes of the collocation solution on the q segment va -> vb with value e0 at s = -1."""
    q = (va + vb) / 2 + (vb - va) / 2 * SN
    qs = (vb - va) / 2
    e = np.full(NS + 1, e0, dtype=complex)
    for _ in range(30):
        f, fe = rhs_float(q, e, m, mut)
        res = DS @ e - qs * f
        res[0] = e[0] - e0
        jac = DS - np.diag(qs * fe)
        jac[0, :] = 0
        jac[0, 0] = 1
        d = np.linalg.solve(jac, res)
        e = e - d
        if np.max(np.abs(d)) < 1e-14:
            break
    return e


# ------------------------------------------------------------------------------------------------- ball part
def A(z):
    return acb(float(z.real), float(z.imag))


def p2(coeffs):
    """coeffs[k][j] is the coefficient of mu^k s^j."""
    return [acb_poly(list(c)) for c in coeffs]


def add(*ps):
    n = max(len(p) for p in ps)
    out = [acb_poly([]) for _ in range(n)]
    for p in ps:
        for k, c in enumerate(p):
            out[k] = out[k] + c
    return out


def mul(a, b):
    out = [acb_poly([]) for _ in range(len(a) + len(b) - 1)]
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = out[i + j] + x * y
    return out


def scal(c, p):
    k = acb_poly([c])
    return [k * x for x in p]


def usum(p):
    """An upper bound of |p| on |s| <= 1, |mu| <= 1."""
    t = arb(0)
    for c in p:
        for x in c.coeffs():
            t += x.abs_upper()
    return t.upper()


def ev(p, s, mu):
    v = acb(0)
    for c in reversed(p):
        v = v * mu + (c(s) if len(c.coeffs()) else acb(0))
    return v


def ball(lo, hi):
    return arb((lo + hi) / 2, (hi - lo) / 2)


def muball(j, k):
    return ball(arb(-1) + arb(2 * j) / k, arb(-1) + arb(2 * j + 2) / k)


class Fail(Exception):
    pass


def omega_ball(q, z, m, zeta):
    """omega on balls: the series of g where |z| < 1/2, else (z - ln zeta)/(2 m^2)."""
    az = z.abs_upper()
    if az < 0.5:
        K = 40
        g = acb(0)
        for k in range(K - 1, -1, -1):
            g = g * (-z) + acb(1) / (k + 2)
        tail = (az ** K / ((K + 2) * (1 - az))).upper()
        g += acb(arb(0, tail), arb(0, tail))
        return q * q * g / 2
    # zeta - 1 - ln zeta by the mean value: taken twice, zeta would widen the ball
    c = acb(zeta.real.mid(), zeta.imag.mid())
    return (c - 1 - c.log() + (1 - 1 / zeta) * (zeta - c)) / (2 * m * m)


def gprime_ball(z):
    az = z.abs_upper()
    if az < 0.5:
        K = 40
        g = acb(0)
        for k in range(K - 1, 0, -1):
            g = g * z + (-1) ** k * acb(k) / (k + 2)
        tail = (az ** (K - 1) / (1 - az)).upper()
        g += acb(arb(0, tail), arb(0, tail))
        return g
    return (1 / (1 + z)) / z - 2 * (z - (1 + z).log()) / z ** 3


def check_omega(qp, zp, m0, r, oa, ob, tol, nsub=6):
    """omega(q(s, mu), m) stays within tol of the straight segment oa -> ob."""
    for i in range(nsub):
        s = ball(arb(-1) + arb(2 * i) / nsub, arb(-1) + arb(2 * i + 2) / nsub)
        want = A((oa + ob) / 2) + A((ob - oa) / 2) * acb(s)
        K = 4
        while True:
            ok = True
            for j in range(K):
                mu = muball(j, K)
                zeta = ev(zp, acb(s), acb(mu))
                q = ev(qp, acb(s), acb(mu))
                m = acb(m0 + r * mu)
                om = omega_ball(q, zeta - 1, m, zeta)
                if not (om - want).abs_upper() < tol:
                    ok = False
                    break
            if ok:
                break
            K *= 4
            if K > 256:
                raise Fail("omega image not within %g of the path near %s" % (tol, (oa + ob) / 2))


def barrier(q1p, m0, r, side, mut):
    """e lies in [-BETA, 0] at the real point q1(mu) of the slit."""
    mp = [acb_poly([acb(m0)]), acb_poly([acb(r)])]
    zp = add([acb_poly([acb(1)])], mul(mp, q1p))
    b = arb(BETA)
    src = -1 if mut == "sign" else 1
    cf = arb("1.001") if mut == "coef" else arb(1)
    for j in range(16):
        mu = acb(muball(j, 16))
        q = ev(q1p, acb(0), mu).real
        zeta = ev(zp, acb(0), mu).real
        m = m0 + r * mu.real
        n0 = src * zeta
        nb = -b * q * q + (1 - b) ** 2 * (-b * cf * (2 * zeta - 1) + src * zeta)
        good = bool(zeta > 0) and bool(n0 > 0) and bool(nb < 0)
        if side == "c":
            good = good and bool(q < 0)
        else:
            dh = -2 * b * q + (1 - b) ** 2 * (-2 * b * cf + src) * m
            good = good and bool(q > 0) and bool(dh < 0)
        if not good:
            raise Fail("barrier at the start fails (side %s, m0 = %s)" % (side, float(m0.mid())))


def segment(qa, qb, ep, m0, r, d0, mut, nsub=8, nmu=8):
    """Error bound at s = +1 for the approximation ep on the segment, from the bound d0 at s = -1."""
    half = acb(arb(1) / 2)
    mid = scal(half, add(qa, qb))
    dif = scal(half, add(qb, scal(acb(-1), qa)))
    qp = [acb_poly([mid[k].coeffs()[0] if mid[k].coeffs() else 0, dif[k].coeffs()[0] if dif[k].coeffs() else 0])
          for k in range(len(mid))]
    qsp = [acb_poly([c.coeffs()[1] if len(c.coeffs()) > 1 else 0]) for c in qp]
    mp = [acb_poly([acb(m0)]), acb_poly([acb(r)])]
    one = [acb_poly([acb(1)])]
    zp = add(one, mul(mp, qp))
    esp = [c.derivative() for c in ep]
    u = add(one, ep)
    u2 = mul(u, u)
    src = acb(-1 if mut == "sign" else 1)
    cf = acb(arb("1.001")) if mut == "coef" else acb(1)
    lin = mul(ep, scal(cf, add(scal(acb(2), zp), scal(acb(-1), one))))
    lhs = scal(acb(2), mul(mul(zp, qp), mul(u2, esp)))
    rhs = mul(qsp, add(mul(mul(qp, qp), ep), mul(u2, add(lin, scal(src, zp)))))
    R = usum(add(lhs, scal(acb(-1), rhs)))
    d = d0
    # the rate q_s dF/de is a ratio of two small quantities near the center: split mu for it
    muc = [acb(muball(j, nmu)) for j in range(nmu)]
    for i in range(nsub):
        s = acb(ball(arb(-1) + arb(2 * i) / nsub, arb(-1) + arb(2 * i + 2) / nsub))
        cells = [(ev(qp, s, mu), ev(qsp, s, mu), ev(zp, s, mu), ev(ep, s, mu)) for mu in muc]
        dens = [(2 * zeta * q * (1 + e) * (1 + e)).abs_lower() for q, qs, zeta, e in cells]
        if not all(x > 0 for x in dens):
            raise Fail("denominator not bounded away from 0")
        rho = R / min(dens, key=lambda x: float(x.mid()))
        tube = (2 * d + arb("1e-7")).upper()
        h = arb(2) / nsub
        for attempt in range(6):
            lam = arb(-10**9)
            for q, qs, zeta, e in cells:
                eb = e + acb(arb(0, tube), arb(0, tube))
                fe = q * (1 - eb) / (2 * zeta * (1 + eb) ** 3) + cf * (2 * zeta - 1) / (2 * zeta * q)
                x = (qs * fe).real.upper()
                if not x.is_finite():
                    raise Fail("rate not finite")
                lam = x if float(x.mid()) > float(lam.mid()) else lam
            gp = (max(lam, arb(0), key=lambda v: float(v.mid())) * h).exp()
            peak = (d * gp + rho * h * gp).upper()
            if bool(peak < tube):
                break
            tube = (tube * 4).upper()
        else:
            raise Fail("error tube not closed (lam %s, rho %s, d %s)" % (lam.str(3), rho.str(3), d.str(3)))
        d = (d * (lam * h).exp() + rho * h * gp).upper()
    return d, qp, zp


def run_path(m0f, rf, side, y, mut, check_region=True):
    """e(omega = -1) for m in [m0 - r, m0 + r] as (polynomial in mu, error radius, q end polynomial)."""
    m0, r = arb(m0f), arb(rf)
    # not too near the center in q: zeta = exp(-2 m^2 far) there
    path = omega_path(y, side, far=float(max(26, min(40, int(6.5 / m0f**2)))))
    mus = m0f + rf * MU
    qv = np.array([q_vertices(path, m) for m in mus])            # [node, vertex]
    qc = VMI @ qv                                                # [mu power, vertex]
    for i, p in enumerate(path):
        if p.imag == 0 and p.real > 0:
            qc[:, i] = qc[:, i].real
    qps = [p2([[A(qc[k, i])] for k in range(NMU + 1)]) for i in range(len(path))]
    barrier(qps[0], m0, r, side, mut)
    e0 = np.full(NMU + 1, -BETA / 2, dtype=complex)
    d = arb(arb(BETA) / 2).upper()
    prev_end = [acb(-arb(BETA) / 2)] + [acb(0)] * NMU
    for i in range(len(path) - 1):
        qv_nodes = np.vander(MU, NMU + 1, increasing=True) @ qc[:, i:i + 2]
        vals = np.array([collocate(qv_nodes[j, 0], qv_nodes[j, 1], e0[j], mus[j], mut) for j in range(NMU + 1)])
        coef = VMI @ vals @ VSI.T                                 # [mu power, s power]
        ep = p2([[A(c) for c in row] for row in coef])
        jump = arb(0)
        for k in range(NMU + 1):
            jump += (ep[k](acb(-1)) - prev_end[k]).abs_upper() if ep[k].coeffs() else prev_end[k].abs_upper()
        d, qp, zp = segment(qps[i], qps[i + 1], ep, m0, r, (d + jump).upper(), mut)
        if check_region:
            last = i >= len(path) - 3
            check_omega(qp, zp, m0, r, path[i], path[i + 1], 0.1 if last else 0.4, 16 if last else 6)
            v = path[i + 1]
            if not (v.imag == 0 and v.real > 0):
                for k in range(8):
                    if not bool(ev(qps[i + 1], acb(0), acb(muball(k, 8))).imag > 0):
                        raise Fail("a vertex leaves the upper half q plane")
        e0 = vals[:, -1]
        prev_end = [c(acb(1)) if c.coeffs() else acb(0) for c in ep]
    return prev_end, d, qps[-1]


def root_shift(q, m, eta, e):
    """Bound of |e(q*) - e(q)|, q* the root of omega = -1 next to q, where |omega(q) + 1| <= eta."""
    jac = (q / (2 * (1 + m * q))).abs_lower()                     # |d omega / dq|
    dist = (2 * eta / jac).upper()
    disc = acb(arb(0, dist), arb(0, dist))
    zd = 1 + m * (q + disc)
    bend = 1 / (2 * zd.abs_lower() ** 2)                          # |d^2 omega / dq^2|
    if not dist * bend < jac / 2:                                 # q - (omega+1)/omega'(q) contracts the disc
        raise Fail("no root of omega = -1 next to the end of the path")
    e = e + acb(arb(0, arb("0.01")), arb(0, arb("0.01")))
    qd = q + disc
    f = qd * e / (2 * zd * (1 + e) ** 2) + e * (2 * zd - 1) / (2 * zd * qd) + 1 / (2 * qd)
    move = (f.abs_upper() * dist).upper()
    if not move < arb("0.01"):
        raise Fail("endpoint not close enough to omega = -1")
    return move


def endpoint_slack(qe, m0f, rf, e_end, d):
    """The shift for the whole piece, |omega(q end) + 1| by the mean value in mu, and one per point mu = -1, 0, 1."""
    m0, r = arb(m0f), arb(rf)
    dq = [acb_poly([(k * qe[k].coeffs()[0]) if qe[k].coeffs() else 0]) for k in range(1, len(qe))]

    def at(mu):
        q = ev(qe, acb(0), acb(mu))
        m = acb(m0 + r * mu)
        return q, m, 1 + m * q

    def eval_e(mu):
        e = at_mu(e_end, acb(mu))
        return e + acb(arb(0, d), arb(0, d))

    points = {}
    for tag, mu in (("lo", arb(-1)), ("mid", arb(0)), ("hi", arb(1))):
        q, m, zeta = at(mu)
        eta = (omega_ball(q, zeta - 1, m, zeta) + 1).abs_upper().upper()
        points[tag] = root_shift(q, m, eta, eval_e(mu))
    q, m, zeta = at(arb(0))
    G0 = omega_ball(q, zeta - 1, m, zeta) + 1
    slope = arb(0)
    for j in range(8):
        mu = muball(j, 8)
        q, m, zeta = at(mu)
        dG = (q / (2 * zeta)) * ev(dq, acb(0), acb(mu)) + acb(r) * q ** 3 * gprime_ball(zeta - 1) / 2
        x = dG.abs_upper().upper()
        slope = x if float(x.mid()) > float(slope.mid()) else slope
    eta = (G0.abs_upper() + slope).upper()
    q, m, zeta = at(muball(0, 1))
    return root_shift(q, m, eta, eval_e(muball(0, 1))), points


def at_mu(e_end, mu):
    v = acb(0)
    for c in reversed(e_end):
        v = v * mu + c
    return v


def hull(e_end, rad):
    """Centre and radius of a disc holding the end value for every mu in [-1, 1]."""
    c = e_end[0]
    s = rad
    for x in e_end[1:]:
        s += x.abs_upper()
    centre = complex(float(c.real.mid()), float(c.imag.mid()))
    s += (c - A(centre)).abs_upper()
    return centre, float(s.upper()) * (1 + 1e-12) + 1e-15


def exact_n4(q):
    """psi = w at n = 4 (m = 1/2): e = (t-1)/(t+1), t = sqrt(z/(1+z))."""
    z = q / 2
    t = (z / (1 + z)).sqrt()
    return (t - 1) / (t + 1)


def piece(job):
    k, mut = job
    m0f, rf = (2 * k + 1) / (4.0 * NPIECE), 1.0 / (4.0 * NPIECE)
    out = {"k": k, "m_lo": k / (2.0 * NPIECE), "m_hi": (k + 1) / (2.0 * NPIECE)}
    for name, side, y in (("f1", "1", 1.5), ("fc", "c", 1.5)):
        if mut == "same" and name == "fc":
            side, y = "1", 2.0
        e_end, d, qe = run_path(m0f, rf, side, y, mut)
        move, points = endpoint_slack(qe, m0f, rf, e_end, d)
        c, rad = hull(e_end, d + move)
        out[name + "_re"], out[name + "_im"], out[name + "_rad"] = c.real, c.imag, rad
        out[name + "_err"] = float(d.upper())
        out[name + "_move"] = float(move)
        for tag, mu in (("lo", -1), ("mid", 0), ("hi", 1)):
            v = at_mu(e_end, acb(mu))
            out["%s_%s_re" % (name, tag)] = float(v.real.mid())
            out["%s_%s_im" % (name, tag)] = float(v.imag.mid())
            out["%s_%s_rad" % (name, tag)] = float((d + points[tag]).upper()) + 1e-12
        if name == "f1" and k == NPIECE - 1:
            q = ev(qe, acb(0), acb(1))
            diff = at_mu(e_end, acb(1)) - exact_n4(q)
            tol = d + arb("1e-20")
            out["n4_diff"] = float(diff.abs_upper())
            out["n4_tol"] = float(tol.upper())
            if not diff.abs_lower() <= tol:
                raise Fail("n = 4: the exact solution psi = w is outside the enclosure: %s > %s"
                           % (diff.abs_lower().str(3), tol.str(3)))
    a = complex(out["f1_re"], out["f1_im"])
    b = complex(out["fc_re"], out["fc_im"])
    out["gap"] = abs(a - b) - out["f1_rad"] - out["fc_rad"] - 1e-12
    return out


def safe_piece(job):
    try:
        return piece(job)
    except Fail as x:
        return {"k": job[0], "fail": str(x)}


def compare(mine, theirs, note):
    """Every ball of the note must meet ours and hold our values at the ends and the middle of its piece; the note's
    table and its bounds must follow from its CSV."""
    with open(mine, newline="") as fh:
        ours = {int(r["k"]): r for r in csv.DictReader(fh)}
    with open(theirs, newline="") as fh:
        them = {int(r["k"]): r for r in csv.DictReader(fh)}
    bad = []
    if set(ours) != set(them) or len(ours) != NPIECE:
        bad.append("pieces differ")
    worst, apart, gaps = 0.0, 0, []
    for k in sorted(set(ours) & set(them)):
        a, b = ours[k], them[k]
        if float(a["m_lo"]) != float(b["m_lo"]) or float(a["m_hi"]) != float(b["m_hi"]):
            bad.append("piece %d: other ends" % k)
        for mine_, his in (("f1", "e1"), ("fc", "ec")):
            c = complex(float(b[his + "_re"]), float(b[his + "_im"]))
            rad = float(b[his + "_r"])
            if not abs(complex(float(a[mine_ + "_re"]), float(a[mine_ + "_im"])) - c) <= rad + float(a[mine_ + "_rad"]):
                bad.append("piece %d %s: balls apart" % (k, mine_))
            for tag in ("lo", "mid", "hi"):
                v = complex(float(a["%s_%s_re" % (mine_, tag)]), float(a["%s_%s_im" % (mine_, tag)]))
                far = (abs(v - c) + float(a["%s_%s_rad" % (mine_, tag)])) / rad
                worst = max(worst, far)
                if not far <= 1:
                    apart += 1
        gaps.append(float(b["gap"]))
    if apart:
        bad.append("%d of our point values outside the note's balls" % apart)
    print("balls compared %d; our point values reach at most %.3f of the note's radius from its midpoints" % (
        2 * len(gaps), worst))
    print("our smallest gap %.4f, the note's CSV's smallest gap %.4f" % (
        min(float(r["gap"]) for r in ours.values()), min(gaps)))
    rows = list(them.values())
    for name, val, limit, up in (("gap at least", min(gaps), 0.508, False),
                                 ("|e| at the left end", max(float(r["left"]) for r in rows), 0.035, True),
                                 ("|e| on the steps", max(float(r["emax"]) for r in rows), 0.370, True),
                                 ("|1+e| on the steps", min(float(r["near"]) for r in rows), 0.845, False)):
        ok = val <= limit if up else val >= limit
        print("note: %s %.3f, CSV %.5f%s" % (name, limit, val, "" if ok else "  <- not so"))
        if not ok:
            bad.append("note's bound: " + name)
    table = 0
    for line in open(note, encoding="utf-8"):
        cell = [x.strip() for x in line.strip().strip("|").split("|")]
        if len(cell) != 4 or "±" not in cell[1]:
            continue
        lo = float(cell[0].split()[0])
        # the piece whose n range starts at lo (as the table rounds it)
        k = min(range(NPIECE), key=lambda j: abs((128.0 / (j + 1)) ** 2 - lo) / lo)
        b = them[k]
        table += 1
        for text, his in ((cell[1], "e1"), (cell[2], "ec")):
            mid, rad = text.replace("−", "-").split("±")
            q = complex(mid.replace(" ", "").replace("i", "j"))
            c = complex(float(b[his + "_re"]), float(b[his + "_im"]))
            if abs(q.real - c.real) > 5.0001e-4 or abs(q.imag - c.imag) > 5.0001e-4 or float(rad) < float(b[his + "_r"]):
                bad.append("table row %r, %s: CSV %s radius %s" % (cell[0], his, c, b[his + "_r"]))
        if float(cell[3]) > float(b["gap"]):
            bad.append("table row %r: gap %s above CSV %s" % (cell[0], cell[3], b["gap"]))
    print("table rows checked against the CSV: %d" % table)
    if table < 1:
        bad.append("no table found")
    for x in bad:
        print("FAIL:", x)
    print("FAIL" if bad else "PASS")
    sys.exit(1 if bad else 0)


def lemma(mut, out):
    """The constants of the note's lemma, in balls, each against the number the note states."""
    pi = arb.pi()
    r = arb("0.12")
    v = (pi - 1) / (2 * pi)
    middle = (1 - v + arb(-1).exp() + pi * v * (1 - v)) / 2       # the step 1 bound at its largest
    a20 = arb("0.9") / 20
    x = arb("0.98")
    g = (-x - (1 - x).log()) / (x * x)                            # g(-0.98)
    cd = 2 * a20 + 1 / (4 * x * x)
    low = (1 - 2 * r * r) / (1 + r) ** 2
    deriv = arb(10)
    for k in range(4000):                                         # harmonic, so the least is on the circle
        th = ball(arb(2 * k) / 4000, arb(2 * k + 2) / 4000) * pi
        e = acb(r * th.cos(), r * th.sin())
        d = ((1 - e) / (1 + e) ** 3).real.lower()
        deriv = d if float(d.mid()) < float(deriv.mid()) else deriv
    zeta = (-arb("0.5") - arb("3.28")).exp()
    for _ in range(3):
        zeta = (zeta - 1 - arb("3.28")).exp()
    size = 4 * (1 - zeta) ** 2
    sampled = 0.0                                                  # a sample, not a bound
    for k in range(1, 20000):
        t = k / 20000
        sampled = max(sampled, abs((1 + t * math.log((1 - t) / t) + 1j * math.pi * t) * (1 - t) / 2))
    rows = [("step 1, the middle bound at v = (pi-1)/(2 pi)", middle, "<=", "0.866" if mut == "lemma" else "0.867"),
            ("step 1, |F| on z < -1, sampled", arb(sampled), "<=", "0.9"),
            ("step 3, g(-0.98)", g, "<", "3.06"),
            ("step 2, 3 |a| (in rationals)", 3 * Fraction("0.9") / 20, "<=", "0.135"),
            ("step 3, 2 |a| + 1/(4 * 0.98^2)", cd, "<=", "0.351"),
            ("barrier, Re (1+e)^-2 at least", low, ">", "0.774"),
            ("barrier, 0.12 (0.774 - 0.351) - 0.045", r * (arb("0.774") - arb("0.351")) - arb("0.045"), ">", "0"),
            ("one solution, min Re (1-e)/(1+e)^3", deriv, ">=", "0.555"),
            ("past the bottom line, |zeta|", zeta, "<", "0.0141"),
            ("past the bottom line, |a|", zeta / size, "<", "0.004"),
            ("past the bottom line, |c|", (2 * zeta + 1) / size, "<", "0.265"),
            ("past the bottom line, 2 * 22 pi / 42", 44 * pi / 42, ">", "3.28"),
            # (w + psi)^2 psi' = n ((1 + w) psi - w): the line psi = 1.1 w is crossed upward on the way in there
            ("Theorem B step 2, psi' on psi = 1.1 w, w=2, n=4",
             4 * (3 * arb("2.2") - 2) / (2 + arb("2.2")) ** 2, "<", "1.1")]
    ok = True
    table = []
    for name, val, rel, lim in rows:
        if isinstance(val, Fraction):
            L, shown = Fraction(lim), float(val)
        else:
            L, shown = arb(lim), float(val.mid())
        good = bool({"<=": val <= L, "<": val < L, ">": val > L, ">=": val >= L}[rel])
        ok &= good
        print("%-46s %.7f %-2s %-6s %s" % (name, shown, rel, lim, "ok" if good else "NOT SO"))
        table.append((name, "%.7f" % shown, rel, lim, good))
    if out and not mut:
        with open(out, "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(["quantity", "value", "relation", "limit", "holds"])
            w.writerows(table)
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv")
    ap.add_argument("--lemma", action="store_true", help="the constants of the note's lemma")
    ap.add_argument("--compare", metavar="NOTE_CSV", help="the note's CSV against --ours, and the note's table")
    ap.add_argument("--ours", default="no_echo_every_real_D_review.csv")
    ap.add_argument("--note", default="../../notes/NO_ECHO_EVERY_REAL_D.md")
    ap.add_argument("--mutate", choices=["sign", "same", "drop", "coef", "shift", "lemma"])
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--pieces", help="comma separated piece numbers, a partial run that proves nothing")
    a = ap.parse_args()
    if a.lemma:
        lemma(a.mutate, a.csv)
    if a.compare:
        ours = a.ours
        if a.mutate == "shift":                                   # our f_1 moved by 0.01 must miss the note's balls
            import tempfile
            with open(ours, newline="") as fh:
                rows = list(csv.DictReader(fh))
            for r in rows:
                for tag in ("", "lo_", "mid_", "hi_"):
                    r["f1_%sre" % tag] = str(float(r["f1_%sre" % tag]) + 0.01)
            with tempfile.NamedTemporaryFile("w", delete=False, newline="", suffix=".csv") as fh:
                w = csv.DictWriter(fh, list(rows[0]), lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
                ours = fh.name
        compare(ours, a.compare, a.note)
    ks = list(range(NPIECE))
    if a.mutate == "drop":
        ks.remove(17)
    if a.pieces:
        ks = [int(x) for x in a.pieces.split(",")]
    if a.mutate:
        ks.reverse()                                              # n = 4, the exact solution, first
    jobs = [(k, a.mutate) for k in ks]
    if a.procs > 1:
        from multiprocessing import Pool
        with Pool(a.procs) as pool:
            rows = pool.map(safe_piece, jobs, chunksize=1)
    else:
        rows = []
        for j in jobs:
            rows.append(safe_piece(j))
            x = rows[-1]
            if "fail" in x:
                print("piece %d FAIL: %s" % (x["k"], x["fail"]), flush=True)
            else:
                print("piece %2d  f1 %+.4f%+.4fi r %.4f  fc %+.4f%+.4fi r %.4f  gap %.4f" % (
                    x["k"], x["f1_re"], x["f1_im"], x["f1_rad"], x["fc_re"], x["fc_im"], x["fc_rad"], x["gap"]),
                    flush=True)
            if a.mutate and ("fail" in x or x["gap"] <= 0):
                break
    bad = [x for x in rows if "fail" in x]
    good = [x for x in rows if "fail" not in x]
    for x in bad:
        print("piece %d FAIL: %s" % (x["k"], x["fail"]))
    cover = Fraction(0)
    for x in sorted(good, key=lambda v: v["k"]):
        lo, hi = Fraction(x["m_lo"]), Fraction(x["m_hi"])
        if lo <= cover:
            cover = max(cover, hi)
    ok = not bad and bool(good) and cover == Fraction(1, 2) and all(x["gap"] > 0 for x in good)
    if good:
        print("pieces %d, m covered from 0 to %s, smallest gap %.4f, largest radius %.4f, largest end error %.2g,"
              " largest endpoint shift %.2g" % (
                  len(good), float(cover), min(x["gap"] for x in good),
                  max(max(x["f1_rad"], x["fc_rad"]) for x in good),
                  max(max(x["f1_err"], x["fc_err"]) for x in good),
                  max(max(x["f1_move"], x["fc_move"]) for x in good)))
        for x in good:
            if "n4_diff" in x:
                print("n = 4: |f1 - exact| <= %.2g (enclosure %.2g)" % (x["n4_diff"], x["n4_tol"]))
    if a.csv and not a.mutate and not a.pieces and ok:
        with open(a.csv, "w", newline="") as fh:
            keys = sorted({key for x in good for key in x}, key=lambda s: (s != "k", s))
            w = csv.DictWriter(fh, keys, lineterminator="\n")
            w.writeheader()
            w.writerows(good)
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
