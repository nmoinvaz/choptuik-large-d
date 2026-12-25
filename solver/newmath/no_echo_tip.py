#!/usr/bin/env python3
"""no_echo_tip.py [--part=form,sector,ray,chain,far] [--k=LO:HI, pieces of the sector (32) or of the ray (128)] [--csv=FILE] [--mutate=form|ode|tip|wide|drop|pole]: S(n) is not 0 for every whole n >= 996 (Theorem C, part 2, of
notes/NO_ECHO_WHOLE_D.md). e = 1/sqrt(n) <= e1 = 0.0317, s = n^(1/4) sigma, sigma^2 = z = zeta - 1, y = n^(1/4) K, u = y - s:

    y' = y (y - s)(y^2 + e)/(1 + e s^2),    h = (s/y - 1)/A,  A = (1 + e s^2)/s^4,  B = e/s^2,  omega = (e s^2 - ln(1 + e s^2))/(2 e^2).
form    sympy: the short form at every Q, its scaled form at Q = 1, the equation and the rate of a difference in h, the integrand of Lambda.
chain   balls: the constants of the outer region, one line each; the sum of the phase errors against pi/4; the signs against no_echo_whole_D.csv.
far     floats: the phase of the outer path at n = 1000 and 3000 next to its bound.
sector  balls: the cone's solution (e >= 0) and the center's (e <= 0, turned by s -> i conj(s)) have no singular point for 0 <= arg s <= pi/4, |s| <= 4.5, and join the
        solutions of the outer region there.
ray     balls: on s = exp(i pi/4) rho, 0 <= rho <= 4.5, |Theta(e) - pi/4| for 128 pieces of [0, e1], Theta = the phase of h_c - h_1 without its explicit part.
Balls: Taylor steps of order 10 with Lagrange's remainder on an a priori enclosure, one complex ball for each solution, carried by the derivative along the flow.
Controls that must fail: --mutate=form (a sign in the short form), ode (the sign of y - s in the balls), tip (the center's solution leaves the tip at -i beta), wide (one ray piece for all
of [0, e1]), drop (one strip left out of the sector), pole (a singular point at s = 2.5 exp(i pi/8) in the right side)."""
import csv
import sys
import time

from flint import acb, acb_series, arb, ctx

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); mut = kw.get("mutate"); ctx.prec = 90
PI, I, N, E1 = arb.pi(), acb(0, 1), 10, arb("0.0317"); UNIT = arb("0.5", "0.5"); SPOT = (I * PI / 8).exp() * arb("2.5"); bad = 0; t0 = time.time()


def say(ok, s):
    global bad
    bad += not ok; print(("ok    " if ok else "FAIL  ") + s, flush=True)


def disc(r): return acb(arb(0, r), arb(0, r))
def hull(a, b): m, r = (a + b) / 2, abs(a - b).upper() / 2; return arb(m.mid(), (r + m.rad()).upper())


def rhs(s, u, e):
    y = s + u; v = (-1 if mut == "ode" else 1) * y * u * (y * y + e) / (1 + e * s * s) - 1; return v + arb("0.001") / (s - SPOT) if mut == "pole" else v


def rhs_u(s, u, e): y = s + u; return ((y + u) * (y * y + e) + 2 * y * y * u) / (1 + e * s * s)
def lam(s, a, b, e): p, v = a + b, a * a + b * b; return (3 * s * s * p + 3 * s * v + 3 * s * a * b + p * v + e * (s + p)) / (1 + e * s * s)
def lam_a(s, a, b, e): p, v = a + b, a * a + b * b; return (3 * s * s + 6 * s * a + 3 * s * b + v + 2 * a * p + e) / (1 + e * s * s)


def taylor(s0, H, c, e):
    """coefficients in t, 0..N+1, of the solution u(s0 + t H) with u(0) = c"""
    ctx.cap = N + 2; s = acb_series([s0, H], N + 2); u = acb_series([c], N + 2)
    for k in range(N + 1): u = acb_series([c], N + 2) + (H * rhs(s, u, e)).integral()
    return s, u


def apriori(s0, H, x, e):
    """a ball that holds u(s0 + t H), 0 <= t <= 1, for every start in x (Picard), or None"""
    S = s0 + H * UNIT; w = x + H * UNIT * rhs(S, x, e)
    for _ in range(12):
        w = acb(arb(w.real.mid(), w.real.rad() * 1.1 + arb("1e-20")), arb(w.imag.mid(), w.imag.rad() * 1.1 + arb("1e-20"))); v = x + H * UNIT * rhs(S, w, e)
        if w.contains(v): return v
        w = w.union(v)


def step(s0, H, sets, e, L=None):
    """one Taylor step for the solutions in sets = [(centre, radius)]; L is the integral of lam along a pair. None if the a priori enclosure fails"""
    S = s0 + H * UNIT; new, grow = [], []; W = [apriori(s0, H, c + disc(r), e) for c, r in sets]
    if None in W: return None
    for (c, r), w in zip(sets, W):
        T = taylor(s0, H, c, e)[1]; R = taylor(S, H, w, e)[1][N + 1]; val = sum((T[k] for k in range(N, -1, -1)), acb(0)) + R
        D = H * rhs_u(S, w, e); V = D.exp(); grow.append((D.real.upper().max(arb(0))).exp() * r)
        m = acb(val.real.mid(), val.imag.mid()); new.append((m, (abs(val - m).upper() + abs(V).upper() * r).upper()))
    if L is not None:
        s, a = taylor(s0, H, sets[0][0], e); b = taylor(s0, H, sets[1][0], e)[1]; T = lam(s, a, b, e)
        s, a = taylor(S, H, W[0], e); b = taylor(S, H, W[1], e)[1]; R = lam(s, a, b, e)[N]
        L = L + H * (sum((T[k] / (k + 1) for k in range(N)), acb(0)) + R / (N + 1) + lam_a(S, W[0], W[1], e) * disc(grow[0]) + lam_a(S, W[1], W[0], e) * disc(grow[1]))
    return new, L


def run(direction, r0, r1, sets, e, L=None):
    """along s = direction * rho from rho = r0 to r1"""
    r, r1 = arb(r0), arb(r1); sg = 1 if r1 > r else -1
    while (r1 - r) * sg > arb("1e-15"):
        h = arb(0.4 / (4 + float(r) ** 3)); h = h if h < abs(r1 - r) else abs(r1 - r); k = 0
        while (o := step(direction * r, direction * h * sg, sets, e, L)) is None:
            h = h / 2; k += 1
            if k > 8: return None
        sets, L = o; r = (r + sg * h).mid()
        if any(not w[1] < 1 for w in sets): return None
    return sets, L


def omega(s, e):
    """(z - ln(1 + z))/(2 e^2), z = e s^2, as s^4 times an integral, so that e = 0 is allowed"""
    z = e * s * s; q = acb(0)
    for k in range(60): q += (-z) ** k / (k + 2) if k else acb(arb(1) / 2)
    return s ** 4 / 2 * (q + disc(abs(z).upper() ** 60 / (1 - abs(z).upper())))


def outer(s, e):
    """is omega(s) in Omega_1 with R = 16 (y >= R, or x - y <= -sqrt2 R, or x >= R and y >= 0), and the ball |h + 1| <= 0.3 there, as u"""
    w = omega(s, e); x, y = w.real, w.imag; ok = bool(y >= 16) or bool(x - y <= -22.7) or (bool(x >= 16) and bool(y >= -1)); A = (1 + e * s * s) / s ** 4; h = -1 + disc(arb("0.3"))
    u = -s * A * h / (1 + A * h); m = acb(u.real.mid(), u.imag.mid()); return ok, (m, abs(u - m).upper())


def form():
    import sympy as sp
    s, l, m, n, e, A, B, h, x, X, a, b, q = sp.symbols("s lambda mu n e A B h x X a b q"); K = sp.Function("K")(s); z, ze = s ** 2, 1 + s ** 2
    F = s * (1 / K + s) / ze; f = F - 1; c = 1 + m * z; Kp = K * (K - s) / ze * (1 + l * K ** 2 / (1 + (-1 if mut == "form" else 1) * m * K * (2 * s - K)))
    eq = (c * (1 + 2 * ze * f) + ze ** 2 * f ** 2) * (2 * ze * z * sp.diff(f, s) / (2 * s) - 1 - f) - l * z ** 2 * f
    say(sp.simplify(eq.subs(sp.Derivative(K, s), Kp)) == 0, "short form at every Q: K' = K(K - s)/(1 + s^2) [1 + r^2 K^2/(1 + (1 - Q)K(2s - K))] solves (1), F = s(1/K + s)/(1 + s^2)")
    e4 = sp.symbols("e4", positive=True); y = sp.symbols("y"); g = lambda S, Y: Y * (Y - S) * (1 + Y ** 2 * e4 ** -4) / (1 + S ** 2)
    say(sp.simplify(g(e4 * s, e4 * y) - y * (y - s) * (y ** 2 + e4 ** 2 * e4 ** 2 / e4 ** 0) / (1 + e4 ** 2 * s ** 2) * 1).equals(0) or
        sp.simplify(g(e4 * s, e4 * y) - y * (y - s) * (y ** 2 + e4 ** 2) / (1 + e4 ** 2 * s ** 2)) == 0, "scaled at Q = 1, n = e4^(-4), e = e4^2: y' = y(y - s)(y^2 + e)/(1 + e s^2)")
    A_, B_ = (1 + e * s ** 2) / s ** 4, e / s ** 2; H = sp.Function("H")(s); y = s / (1 + A_ * H); om = s ** 3 / (1 + e * s ** 2); hp = om * (H / (1 + A_ * H) ** 2 + 1 + (5 * A_ - B_) * H)
    say(sp.simplify((sp.diff(y, s) - y * (y - s) * (y ** 2 + e) / (1 + e * s ** 2)).subs(sp.Derivative(H, s), hp)) == 0, "y = s/(1 + Ah): h_omega = h/(1 + Ah)^2 + 1 + (5A - B)h, omega' = s^3/(1 + e s^2)")
    say(sp.simplify(sp.diff((sp.log(1 + e * s ** 2) * 1 - e * s ** 2) / (-2 * e ** 2), s) - om) == 0 and sp.simplify(2 * A_ - sp.diff(sp.log(e * s ** 2), s) / om) == 0 and
        sp.simplify(2 * B_ - sp.diff(sp.log(1 + e * s ** 2), s) / om) == 0, "omega = (z - ln(1 + z))/(2e^2), A = (ln z)_omega/2, B = (ln zeta)_omega/2")
    G = lambda t: t / (1 + A * t) ** 2; say(sp.simplify((G(a) - G(b)) / (a - b) - (1 - A ** 2 * a * b) / ((1 + A * a) ** 2 * (1 + A * b) ** 2)) == 0, "rate of a difference: (1 - x x')/((1 - x)^2 (1 - x')^2) + 5A - B, x = -Ah")
    R = lambda t: (s + t) * t * ((s + t) ** 2 + e) / (1 + e * s ** 2); say(sp.simplify(rhs(s, a, e) + 1 - R(a)) == 0, "the right side the balls use is that of y'")
    say(sp.simplify((R(a) - R(b)) / (a - b) - s ** 3 / (1 + e * s ** 2) - lam(s, a, b, e)) == 0, "rate of y_c - y_1 minus omega' is the integrand of Lambda")
    say(sp.simplify(sp.diff(lam(s, a, b, e), a) - lam_a(s, a, b, e)) == 0 and sp.simplify(sp.diff(R(a), a) - rhs_u(s, a, e)) == 0, "the derivatives used for the balls")
    say(sp.simplify((s / (s + a) - s / (s + b)) / A_ + (a - b) * s ** 5 / ((1 + e * s ** 2) * (s + a) * (s + b))) == 0, "h_c - h_1 = -(y_c - y_1) s^5/(zeta y_c y_1)")


def bis(f, a, b, bound, m=256):
    """f <= bound on [a, b], by balls over m equal pieces (abs of an acb)"""
    a, b = arb(a), arb(b); return all(abs(f(hull(a + (b - a) * k / m, a + (b - a) * (k + 1) / m))) < bound for k in range(m))


def chain(ray):
    """the outer region. ray = largest |Theta - pi/4| on the ray; returns nothing, one line for each inequality"""
    R, n0 = arb(16), 1 / E1 ** 2; up = lambda x: x.upper(); L = lambda v: 1 + v * ((1 - v) / v).log() + I * PI * v                    # z = -1/v, v in (0, 1)
    v = arb("0.001"); end = 1 - v * v.log() + PI * v                                                          # |L(v)| <= end for v <= 0.001, and (1 - v)|L(v)| <= v0 (1 + 4 - ln v0) for v >= 0.999
    say(bis(lambda v: (1 - v) * L(v) / 2, "0.001", "0.999", arb("0.575"), 2048) and bool(end / 2 < arb("0.575")) and bool(v * (5 - v.log()) < 1), "C1  |omega A| <= 0.575 on the half plane: its largest value is on z < -1 (elsewhere on the real line it is < 1/2, as (1 + z)ln(1 + z) > z)")
    say(bis(lambda t: 1 / (lambda z: z - (1 + z).log())((I * PI * t).exp() / 2), 0, 1, 1 / arb("0.093"), 2048) and bool(arb("0.5") - arb("1.5").log() > arb("0.093")),
        "C2a |omega| >= 0.0465 n where |z| >= 1/2; there |B| <= 2/n")
    x = arb("0.5"); sa = (arb("0.5") + sum((x ** k / ((k + 1) * (k + 2)) for k in range(1, 40)), arb(0)) + x ** 39) / 2; sb = (-(1 - x).log() / x - 1) / 2
    say(bool(sa < arb("0.31")) and bool(sb < arb("0.2")), f"C2b where |z| <= 1/2, |omega A| <= (1/2 + sum 2^-k/((k + 1)(k + 2)))/2 = {float(up(sa)):.4f} <= 0.31 and |omega B| <= {float(up(sb)):.4f} <= 0.2")
    say(bool(arb("0.575") / arb("0.0465") < arb("0.31") * 40) and bool(n0 / 40 > R), f"C3  so |A| <= 0.31/d, |B| <= 0.2/d, d = min(|omega|, n/40), and n/40 >= {float(n0 / 40):.1f} > R = 16")
    sq = arb(2).sqrt(); x = arb("0.31") / R * arb("1.3"); b = arb("1.3") * (x * (2 - x) / (1 - x) ** 2 + 5 * arb("0.31") / R + arb("0.2") / R); lip = (1 + x) / (1 - x) ** 3 - 1 + 5 * arb("0.31") / R + arb("0.2") / R
    say(bool(sq * b < arb("0.3")) and bool(sq * lip < 1), f"C4  the ball |h + 1| <= 0.3 is mapped into itself for |omega| >= 16: sqrt2 |b| <= {float(up(sq * b)):.3f}, contraction {float(up(sq * lip)):.2f}")
    r = arb("0.278"); say(bool(r + r.log() < -1) and bis(lambda v: L(v) / 2, "0.001", 1 / (1 + r), arb("1.25"), 2048) and
                          bis(lambda t: (lambda e: (1 - (r.log() + I * PI * t) / (r * e - 1)) / 2)((I * PI * t).exp()), 0, 1, arb("1.25"), 1024), "C5  |omega B| <= 1.25 where Re omega <= 0 (there |1 + z| >= 0.278; on real z > -0.722 it is < 1/2)")
    s, e = (I * PI / 4).exp() * arb("4.5"), None; W = [omega(s, acb(hull(E1 * k / 64, E1 * (k + 1) / 64))) for k in range(64)]; x0 = min((-w.real).lower() for w in W); y0 = max(w.imag.upper() for w in W)
    m = min(abs(w).lower() for w in W); say(bool(x0 > 80) and all(bool(w.real - w.imag < -22.7) and bool(w.real + w.imag < -22.7) for w in W), f"C6  end of the ray: Re omega <= -{float(x0):.1f}, Im omega <= {float(y0):.1f}, |omega| >= {float(m):.1f}")
    a, bb, ex = arb("0.575"), arb("1.25"), arb("0.3")
    for t in (10, 20):
        mt = m * arb("0.929") if t == 10 else m; q = 1 - sq / t; hh = 1 + ex; x = a * hh / (q * mt); c = hh * (a * hh * (2 - x) / (1 - x) ** 2 + 5 * a + bb); tail = mt * arb("0.3") * (-mt / t).exp()
        ce = up(sq * c * (1 + sq / mt / q) + tail); say(bool(mt > t), f"C7  |h + 1| <= {float(ce):.2f}/|omega| on the outer path (for |omega| >= {float(mt):.1f}, from |h + 1| <= {float(ex):.3f} along the first |omega|/{t} of the path)"); ex = up(ce / mt)
    xi = a * (1 + ce / m) / m; F = ((1 + xi) / (1 - xi) ** 3 - 1 - 4 * xi) / xi ** 2; cE = up(4 * a * ce + F * (xi * m) ** 2); say(True, f"C8  the rate of h_c - h_1 is 1 + 9A - B + E, |E| <= {float(cE):.2f}/|omega|^2")
    out = up(cE * (1 / x0 + 2 / (PI * n0))); say(bool(y0 < 2 * x0), f"C9  int |E||d omega| <= {float(cE):.2f} (1/{float(x0):.1f} + 2/(pi n)) <= {float(out):.4f}")
    if ray is not None: say(bool(ray + out < PI / 4), f"C10 phase: {float(ray):.4f} (ray) + {float(out):.4f} (outer path) = {float(ray + out):.4f} < pi/4 = 0.7853")
    sg = lambda n: "+" if n % 4 in (0, 3) else "-"; T = {int(r["n"]): r["sign"] for r in csv.DictReader(open(__file__.replace("tip.py", "whole_D.csv")))}
    say(all(T.get(n) == sg(n) for n in range(996, 1001)), "overlap: the sign of S(n) = -sin(pi n/2 - pi/4) up to a positive factor at n = 996 to 1000, against the recursion's signs in no_echo_whole_D.csv: "
        + " ".join(f"{n}{sg(n)}" for n in range(996, 1001)))
    say(all(T.get(n) == sg(n) for n in range(5, 1001)), "the same signs at every n from 5 to 1000 (no proof needs this)")


def far(n):
    """floats, no proof: the outer path for one n, from the balls' midpoints at the end of the ray. The true phase error there, and |Im h_c| on the bottom line, which must be 0"""
    e = acb(1 / arb(n).sqrt()); a, b = tip(e), tip(-e); d = (I * PI / 4).exp(); (C, O), L = run(d, "0", "4.5", [(I * b[0], b[1]), a], e, acb(0)); c, o = C[0], O[0]; ray0 = float(theta(e, (I * b[0], b[1]), a, C, O, L).mid())
    sb, z = complex(d * arb("4.5")), complex(0, 20.25 / n ** 0.5); A = lambda z: (1 + z) / (n * z * z); B = lambda z: 1 / (n * z); hc, ho = [(sb / (sb + complex(v)) - 1) / A(z) for v in (c, o)]; w = complex(omega(d * arb("4.5"), e)); ph = 0

    def f(v):
        z, p, q, _ = v; a, b = A(z), B(z); g = lambda h: h / (1 + a * h) ** 2 + 1 + (5 * a - b) * h; X, Y = -a * p, -a * q; return 2 * (1 + z) / (n * z), g(p), g(q), (1 - X * Y) / ((1 - X) ** 2 * (1 - Y) ** 2) - 1 - 4 * a
    v = (z, hc, ho, 0); end = -(n * 3.141592653589793 / 2 + 90)
    for length, dr in ((w.real - end, -1), (w.imag + n * 3.141592653589793 / 2, -1j)):
        m = int(length / 0.1) + 1; H = length / m * dr
        for _ in range(m):
            k1 = f(v); k2 = f([x + H / 2 * y for x, y in zip(v, k1)]); k3 = f([x + H / 2 * y for x, y in zip(v, k2)]); k4 = f([x + H * y for x, y in zip(v, k3)]); v = [x + H / 6 * (p + 2 * q + 2 * r + s) for x, p, q, r, s in zip(v, k1, k2, k3, k4)]
    say(abs(v[1].imag) < 1e-9 and abs(v[3].imag) < 0.3057 and abs(v[0].imag) < 1e-9, f"floats, n = {n}: phase of the outer path {v[3].imag:+.4f} (bound 0.3057), |Im h_c| = {abs(v[1].imag):.1e} on the bottom line")
    want = -3.141592653589793 / 2 * 0.91026 / n ** 0.5; say(abs(ray0 + v[3].imag - want) < 5 / n, f"floats, n = {n}: Theta - pi/4 on the bottom line {ray0:+.4f} {v[3].imag:+.4f} = {ray0 + v[3].imag:+.5f}, against -(pi/2) b/sqrt(n) = {want:+.5f} with the b of no_echo_large_D.py")


def tip(e, dirn=acb(1), a="3.4"):
    ok, st = outer(dirn * arb(a), e); r = run(dirn, a, "0", [st], e) if ok else None; return None if r is None else r[0][0]


def corner(j, m): return (I * PI / 4 * j / m).exp()


def spot(x, y0, y1):
    """box of s = (4(x + iy))^(1/4), y0 <= y <= y1, x a ball without 0 or y0 > 0"""
    c = [(4 * acb(x, y)).pow(acb("0.25")) for y in (y0, y1)]; r, t = [abs(z) for z in c], [z.arg() for z in c]; return acb(hull(r[0], r[1])) * (I * hull(t[0], t[1])).exp()


def line(x0, x1, y0, y1, sets, e, fac=0.15):
    """from x0 down to x1 along s^4/4 = x + iy, chords between points of these curves, for all y in [y0, y1]"""
    x = float(x0)
    while sets is not None and x > x1:
        r3 = abs(4 * complex(x, float(y0))) ** 0.75; h = min(fac * r3 / (4 + r3), x - x1); X = arb(x); Y = arb(x - h); S = spot(hull(X, Y), arb(y0), arb(y1))
        o = step(spot(X, arb(y0), arb(y1)), (Y - X) / S ** 3, sets, e); sets = o[0] if o and o[0][0][1] < 1 else None; x -= h
    return sets


def cover(f, y0, y1, depth):
    """[y0, y1] as strips on which f holds, each failing strip cut in two at most depth times"""
    if f(y0, y1): return [(y0, y1)]
    c = (y0 + y1) / 2; return cover(f, y0, c, depth - 1) + cover(f, c, y1, depth - 1) if depth else []


def sector(k, m):
    """the cone's solution has no singular point in G = {s : s^4/4 = x + iy in [-36, 24] + i[0, 22]}. The edges x = 24, y = 22, x = -36 of G and the ray from there to |s| = 4.5
    lie in the outer region. e in the k-th of m pieces of [-e1, e1]; e < 0 is the center's solution, turned. Four families of paths, which cover G:
    arcs   from the real axis along rho times a 12-sided polygon to exp(i pi/4), rho <= 2.42: they hold |s^4/4| <= 8.55, so the corners -7.25 + 4i and 7.25 + 4i.
    right  0 <= y <= 4, x from 24 to 7.25.     lines  4 <= y <= 22, x from 24 to -36.    left   0 <= y <= 4: up from the ray at x = -7.25, then on to x = -36.
    right and lines start in the outer region with |h + 1| <= 0.3; both and left run against the growth of exp(omega). left cuts the piece of e in 4."""
    global N
    lohi = [-E1 + 2 * E1 * (4 * k + j) / (4 * m) for j in range(5)]; e = acb(hull(lohi[0], lohi[4])); miss = []; q = 40
    at = lambda x, y: spot(hull(arb(x[0]), arb(x[1])), arb(y[0]), arb(y[1])); rng = lambda a, b, j, q: (a + (b - a) * j / q, a + (b - a) * (j + 1) / q)
    edge = all(outer(at((x, x), rng(0, 22, j, q)), e)[0] for x in (24, -36) for j in range(q)) and all(outer(at(rng(-36, 24, j, 240), (22, 22)), e)[0] for j in range(240))
    if not (edge and all(outer(corner(1, 1) * hull(arb("3.46") + arb("1.04") * j / 64, arb("3.46") + arb("1.04") * (j + 1) / 64), e)[0] for j in range(64))): miss.append("edge")
    N = 6; goes = lambda x1: lambda y0, y1: line(24, x1, y0, y1, [outer(at((24, 24), (y0, y1)), e)[1]], e) is not None
    ys = [0, 0.25, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4]; right = sum((cover(goes(7.25), *v, 2) for v in zip(ys, ys[1:])), [])
    ys = [4 + 0.125 * j for j in range(8)] + [5 + 0.25 * j for j in range(8)] + [7 + 0.5 * j for j in range(31)]
    lines = sum((cover(goes(-36), *v, 3) for i, v in enumerate(zip(ys, ys[1:])) if not (mut == "drop" and i == 20)), []); N = 10
    axis = (run(acb(1), "3.4", "2.42", [outer(acb(arb("3.4")), e)[1]], e) or [None])[0]; r1 = arb("2.42"); arcs = 0; (miss.append("axis") if axis is None else None)
    while axis is not None and r1 > 0:
        r0 = (r1 - min(0.03, 0.3 / (4 + float(r1) ** 3))).mid(); r0 = r0 if r0 > 0 else arb(0); x = apriori(acb(r1), acb(r0 - r1), axis[0][0] + disc(axis[0][1]), e); rho = acb(hull(r0, r1)); o = None; arcs += 1
        if x is not None:
            c = acb(x.real.mid(), x.imag.mid()); o = [(c, abs(x - c).upper())]; n = 1 + int(float(r1) * 0.07 * (4 + float(r1) ** 3) / 0.12); N = 6
            for j in range(12):
                for t in range(n):
                    if o is not None: o = step(rho * (corner(j, 12) + (corner(j + 1, 12) - corner(j, 12)) * t / n), rho * (corner(j + 1, 12) - corner(j, 12)) / n, o, e); o = o[0] if o and o[0][0][1] < 1 else None
            N = 10
        if o is None: miss.append(f"arc {float(r1):.2f}")
        axis = (run(acb(1), r1, r0, axis, e) or [None])[0]; r1 = r0
        if axis is None: miss.append("axis"); break
    left, q = [], arb(29).root(4)
    for j in range(4):
        d = acb(hull(lohi[j], lohi[j + 1])); N = 10; o = run(acb(1), "3.4", "0", [outer(acb(arb("3.4")), d)[1]], d); o = o and run(corner(1, 1), "0", q, o[0], d); N = 6
        if not o: miss.append(f"ray {j}"); continue

        def up(y0, y1, sets=o[0], d=d):
            g = 20 + int(20 * y1)
            for t in range(g):
                lo, hi, dy = arb(y0) * t / g, arb(y1) * t / g, hull(arb(y0) / g, arb(y1) / g); w = step(spot(arb(-7.25), lo, hi) if t else corner(1, 1) * q, I * dy / spot(arb(-7.25), lo, hi + arb(y1) / g) ** 3, sets, d)
                if not w or not w[0][0][1] < 1: return False
                sets = w[0]
            return line(-7.25, -36, y0, y1, sets, d) is not None
        ys = [0.25 * i for i in range(17)]; left.append(sum((cover(up, *v, 3) for v in zip(ys, ys[1:])), []))
    if not (arb("2.42") * (PI / 96).cos()) ** 4 > 4 * (arb("7.25") ** 2 + 16).sqrt(): miss.append("corners")
    N = 10; full = lambda v, a, b: bool(v) and v[0][0] == a and v[-1][1] == b and all(p[1] == q[0] for p, q in zip(v, v[1:])); u = [full(right, 0, 4), full(lines, 4, 22), len(left) == 4 and all(full(v, 0, 4) for v in left)]
    say(not miss and all(u), f"sector, e in piece {k} of {m} of [-e1, e1]: {len(right)} right, {len(lines)} lines, {sum(map(len, left))} left, {arcs} arcs, edges in the outer region" +
        ("" if not miss and all(u) else f"; not covered: {', '.join([w for w, v in zip(('right', 'lines', 'left'), u) if not v] + miss[:9])}"))


def ray(k, m):
    """enclosure of Theta(e) - pi/4 for e in the k-th of m pieces of [0, e1]"""
    e = acb(hull(E1 * k / m, E1 * (k + 1) / m)); a, b = tip(e), tip(-e); d = (I * PI / 4).exp(); sb = -I if mut == "tip" else I
    r = None if a is None or b is None else run(d, "0", "4.5", [(sb * b[0], b[1]), a], e, acb(0))
    if r is None: return None
    (c, o), L = r; return theta(e, (sb * b[0], b[1]), a, c, o, L)


def theta(e, c0, o0, c, o, L):
    """Theta - pi/4 mod 2 pi, from the two solutions at the tip and at the end of the ray"""
    v = lambda x: x[0] + disc(x[1]); s = (I * PI / 4).exp() * arb("4.5"); th = (v(c0) - v(o0)).arg() + L.imag + (s * s / ((s + v(c)) * (s + v(o)))).arg() - (1 + e * s * s).arg() / 2 - 3 * PI / 4
    return th if bool(abs(th) < 3) else th - 2 * PI * (th / (2 * PI)).mid().floor()


if __name__ == "__main__":
    parts = kw.get("part", "form,sector,ray,chain,far").split(","); big = None
    if "form" in parts: form()
    if "sector" in parts:
        m = 32; lo, hi = (int(x) for x in kw.get("k", f"0:{m}").split(":"))
        for k in range(lo, hi): sector(k, m)
    if "ray" in parts:
        m = 1 if mut == "wide" else 128; lo, hi = (int(x) for x in kw.get("k", f"0:{m}").split(":")); rows = []; big = arb(0)
        for k in range(lo, min(hi, m)):
            th = ray(k, m); v = None if th is None else abs(th).upper(); rows.append([k, m, f"{float(E1) * k / m:.8f}", f"{float(E1) * (k + 1) / m:.8f}"] + (["", ""] if v is None else [f"{float(th.mid()):.5f}", f"{float(v):.5f}"]))
            big = arb(99) if v is None else big if big > v else v
        say(bool(big < arb("0.45")), f"ray: |Theta - pi/4| <= {float(big):.4f} for {len(rows)} of {m} pieces of 0 <= e <= {float(E1):.4f}")
        if "csv" in kw:
            with open(kw["csv"], "a" if lo else "w", newline="") as f:
                o = csv.writer(f, lineterminator="\n"); (None if lo else o.writerow(["piece", "of", "e_low", "e_high", "theta_mid", "theta_bound"])); o.writerows(rows)
    if "chain" in parts:
        if big is None:
            rows = list(csv.DictReader(open(__file__.replace(".py", ".csv")))); say(sorted(int(r["piece"]) for r in rows) == list(range(128)), "no_echo_tip.csv has all 128 pieces"); big = max(arb(r["theta_bound"]) for r in rows) + arb("1e-5")
        chain(big)
    if "far" in parts:
        for n in (1000, 3000): far(n)
    print("PASS" if not bad else "FAIL", f"{time.time() - t0:.0f} s"); sys.exit(bad > 0)
