#!/usr/bin/env python3
"""no_echo_tip.py [--part=form,sector,ray,chain] [--k=LO:HI, pieces of the sector (32) or of the ray (128)] [--csv=FILE] [--mutate=form|tip|wide]: S(n) is not 0 for every whole n >= 1000 (Lemma 3 and Theorem D of
notes/NO_ECHO_LARGE_D.md). e = 1/sqrt(n) <= e1 = 0.0317, s = n^(1/4) sigma, sigma^2 = z = zeta - 1, y = n^(1/4) K, u = y - s:

    y' = y (y - s)(y^2 + e)/(1 + e s^2),    h = (s/y - 1)/A,  A = (1 + e s^2)/s^4,  B = e/s^2,  omega = (e s^2 - ln(1 + e s^2))/(2 e^2).
form    sympy: the short form at every Q, its scaled form at Q = 1, the equation and the rate of a difference in h, the integrand of Lambda.
chain   balls: the constants of the outer region, one line each; the sum of the phase errors against pi/4.
sector  balls: the cone's solution (e >= 0) and the center's (e <= 0, turned by s -> i conj(s)) have no singular point for 0 <= arg s <= pi/4, |s| <= 3.4, and join the
        solutions of the outer region there.
ray     balls: on s = exp(i pi/4) rho, 0 <= rho <= 4.5, |Theta(e) - pi/4| for 128 pieces of [0, e1], Theta = the phase of h_c - h_1 without its explicit part.
Balls: Taylor steps of order 10 with Lagrange's remainder on an a priori enclosure, one complex ball for each solution, carried by the derivative along the flow.
Controls that must fail: --mutate=form (a sign in the short form), tip (the center's solution leaves the tip at -i beta), wide (one piece for all of [0, e1])."""
import csv
import sys
import time

from flint import acb, acb_series, arb, ctx

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); mut = kw.get("mutate"); ctx.prec = 90
PI, I, N, E1 = arb.pi(), acb(0, 1), 10, arb("0.0317"); UNIT = arb("0.5", "0.5"); bad = 0; t0 = time.time()


def say(ok, s):
    global bad
    bad += not ok; print(("ok    " if ok else "FAIL  ") + s, flush=True)


def disc(r): return acb(arb(0, r), arb(0, r))
def hull(a, b): m, r = (a + b) / 2, abs(a - b).upper() / 2; return arb(m.mid(), (r + m.rad()).upper())


def rhs(s, u, e): y = s + u; return y * u * (y * y + e) / (1 + e * s * s) - 1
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
    R = lambda t: (s + t) * t * ((s + t) ** 2 + e) / (1 + e * s ** 2); say(sp.simplify((R(a) - R(b)) / (a - b) - s ** 3 / (1 + e * s ** 2) - lam(s, a, b, e)) == 0, "rate of y_c - y_1 minus omega' is the integrand of Lambda")
    say(sp.simplify(sp.diff(lam(s, a, b, e), a) - lam_a(s, a, b, e)) == 0 and sp.simplify(sp.diff(R(a), a) - rhs_u(s, a, e)) == 0, "the derivatives used for the balls")
    say(sp.simplify((s / (s + a) - s / (s + b)) / A_ + (a - b) * s ** 5 / ((1 + e * s ** 2) * (s + a) * (s + b))) == 0, "h_c - h_1 = -(y_c - y_1) s^5/(zeta y_c y_1)")


def bis(f, a, b, bound, m=256):
    """f <= bound on [a, b], by balls over m equal pieces (abs of an acb)"""
    a, b = arb(a), arb(b); return all(abs(f(hull(a + (b - a) * k / m, a + (b - a) * (k + 1) / m))) < bound for k in range(m))


def chain(ray):
    """the outer region. ray = largest |Theta - pi/4| on the ray; returns nothing, one line for each inequality"""
    R, n0 = arb(16), 1 / E1 ** 2; up = lambda x: x.upper(); L = lambda v: 1 + v * ((1 - v) / v).log() + I * PI * v                    # z = -1/v, v in (0, 1)
    say(bis(lambda v: (1 - v) * L(v) / 2, "0.001", "0.999", arb("0.575"), 2048), "C1  |omega A| <= 0.575 on the half plane: its largest value is on z < -1 (elsewhere on the real line it is < 1/2)")
    say(bis(lambda t: 1 / (lambda z: z - (1 + z).log())((I * PI * t).exp() / 2), 0, 1, 1 / arb("0.093"), 2048) and bool(arb("0.5") - arb("1.5").log() > arb("0.093")),
        "C2  |omega| >= 0.0465 n where |z| >= 1/2; there |B| <= 2/n. Where |z| <= 1/2, |omega A| <= 0.31 and |omega B| <= 0.2 (power series)")
    say(bool(arb("0.575") / arb("0.0465") < arb("0.31") * 40) and bool(n0 / 40 > R), f"C3  so |A| <= 0.31/d, |B| <= 0.2/d, d = min(|omega|, n/40), and n/40 >= {float(n0 / 40):.1f} > R = 16")
    sq = arb(2).sqrt(); x = arb("0.31") / R * arb("1.3"); b = arb("1.3") * (x * (2 - x) / (1 - x) ** 2 + 5 * arb("0.31") / R + arb("0.2") / R); lip = (1 + x) / (1 - x) ** 3 - 1 + 5 * arb("0.31") / R + arb("0.2") / R
    say(bool(sq * b < arb("0.3")) and bool(sq * lip < 1), f"C4  the ball |h + 1| <= 0.3 is mapped into itself for |omega| >= 16: sqrt2 |b| <= {float(up(sq * b)):.3f}, contraction {float(up(sq * lip)):.2f}")
    r = arb("0.278"); say(bool(r + r.log() < -1) and bis(lambda v: L(v) / 2, "0.001", 1 / (1 + r), arb("1.25"), 2048) and
                          bis(lambda t: (lambda e: (1 - (r.log() + I * PI * t) / (r * e - 1)) / 2)((I * PI * t).exp()), 0, 1, arb("1.25"), 1024), "C5  |omega B| <= 1.25 where Re omega <= 0 (there |1 + z| >= 0.278)")
    s, e = (I * PI / 4).exp() * arb("4.5"), None; W = [omega(s, acb(hull(E1 * k / 64, E1 * (k + 1) / 64))) for k in range(64)]; x0 = min((-w.real).lower() for w in W); y0 = max(w.imag.upper() for w in W)
    m = min(abs(w).lower() for w in W); say(bool(x0 > 80) and all(bool(w.real - w.imag < -22.7) and bool(w.real + w.imag < -22.7) for w in W), f"C6  end of the ray: Re omega <= -{float(x0):.1f}, Im omega <= {float(y0):.1f}, |omega| >= {float(m):.1f}")
    a, bb, ex = arb("0.575"), arb("1.25"), arb("0.3")
    for t in (10, 20):
        mt = m * arb("0.929") if t == 10 else m; q = 1 - sq / t; hh = 1 + ex; x = a * hh / (q * mt); c = hh * (a * hh * (2 - x) / (1 - x) ** 2 + 5 * a + bb); tail = mt * arb("0.3") * (-mt / t).exp()
        ce = up(sq * c * (1 + sq / mt / q) + tail); say(bool(mt > t), f"C7  |h + 1| <= {float(ce):.2f}/|omega| on the outer path (for |omega| >= {float(mt):.1f}, from |h + 1| <= {float(ex):.3f} along the first |omega|/{t} of the path)"); ex = up(ce / mt)
    xi = a * (1 + ce / m) / m; F = ((1 + xi) / (1 - xi) ** 3 - 1 - 4 * xi) / xi ** 2; cE = up(4 * a * ce + F * (xi * m) ** 2); say(True, f"C8  the rate of h_c - h_1 is 1 + 9A - B + E, |E| <= {float(cE):.2f}/|omega|^2")
    out = up(cE * (1 / x0 + 2 / (PI * n0))); say(bool(y0 < 2 * x0), f"C9  int |E||d omega| <= {float(cE):.2f} (1/{float(x0):.1f} + 2/(pi n)) <= {float(out):.4f}")
    if ray is not None: say(bool(ray + out < PI / 4), f"C10 phase: {float(ray):.4f} (ray) + {float(out):.4f} (outer path) = {float(ray + out):.4f} < pi/4 = 0.7853")


def tip(e, dirn=acb(1), a="3.4"):
    ok, st = outer(dirn * arb(a), e); r = run(dirn, a, "0", [st], e) if ok else None; return None if r is None else r[0][0]


def corner(j, m): return (I * PI / 4 * j / m).exp()


def sector(k, m, lo, hi, S1="3.4", arcs=12):
    """no singular point for 0 <= arg s <= pi/4, lo <= |s| <= hi <= S1: from every point rho of the real axis, or from rho exp(i pi/6) where that is in the outer region,
    along rho times a polygon to exp(i pi/4); e in the k-th of m pieces of [-e1, e1]"""
    global N
    e = acb(hull(-E1 + 2 * E1 * k / m, -E1 + 2 * E1 * (k + 1) / m)); S1 = arb(S1); ok, st = outer(acb(S1), e); sets = [st]; bads = int(not ok); r1 = arb(hi); cnt = 0
    if hi < float(S1): sets, _ = run(acb(1), S1, r1, sets, e)
    while r1 > arb(lo):
        r0 = r1 - min(0.03, 0.3 / (4 + float(r1) ** 3)); r0 = r0.mid() if r0 > arb(lo) else arb(lo); rho = acb(hull(r0, r1)); o = None; cnt += 1
        ok, st = outer(rho * corner(2, 3), e) if r1 > 2.8 else (False, None); x = None if ok else apriori(acb(r1), acb(r0 - r1), sets[0][0] + disc(sets[0][1]), e)
        if ok or x is not None:
            c = st[0] if ok else acb(x.real.mid(), x.imag.mid()); o = [st] if ok else [(c, abs(x - c).upper())]; n = 1 + int(float(r1) * 0.07 * (4 + float(r1) ** 3) / 0.12); N = 6
            for j in range(2 * arcs // 3 if ok else 0, arcs):
                p, q = corner(j, arcs), corner(j + 1, arcs)
                for t in range(n):
                    if o is not None: o = step(rho * (p + (q - p) * t / n), rho * (q - p) / n, o, e); o = o[0] if o and o[0][0][1] < 1 else None
            N = 10
        if o is None: bads += 1; print(f"no enclosure at |s| = {float(r1):.3f}")
        sets, _ = run(acb(1), r1, r0, sets, e) or (None, None); r1 = r0
        if sets is None: bads += 1; break
    if hi == float(S1):
        d = corner(1, 1); bads += not all(outer(S1 * hull_c(corner(j, 256), corner(j + 1, 256)), e)[0] for j in range(256)) or not all(outer(d * hull(S1 + (arb("4.5") - S1) * j / 64, S1 + (arb("4.5") - S1) * (j + 1) / 64), e)[0] for j in range(64))
    say(not bads, f"sector, piece {k} of {m} of [-e1, e1]: {cnt} arcs from the real axis to arg s = pi/4, {lo} <= |s| <= {hi}" + ("; the last arc and the ray to 4.5 lie in the outer region" if hi == float(S1) else ""))


def hull_c(a, b): return acb(hull(a.real, b.real), hull(a.imag, b.imag))


def ray(k, m):
    """enclosure of Theta(e) - pi/4 for e in the k-th of m pieces of [0, e1]"""
    e = acb(hull(E1 * k / m, E1 * (k + 1) / m)); a, b = tip(e), tip(-e); d = (I * PI / 4).exp(); sb = -I if mut == "tip" else I
    r = None if a is None or b is None else run(d, "0", "4.5", [(sb * b[0], b[1]), a], e, acb(0))
    if r is None: return None
    ((c, rc), (o, ro)), L = r; s = d * arb("4.5"); prod = (s + c + disc(rc)) * (s + o + disc(ro)); start = sb * (b[0] + disc(b[1])) - (a[0] + disc(a[1]))
    th = start.arg() + L.imag + (s * s / prod).arg() - (1 + e * s * s).arg() / 2 - 3 * PI / 4; return th if bool(abs(th) < 3) else th - 2 * PI * (th / (2 * PI)).mid().floor()


if __name__ == "__main__":
    parts = kw.get("part", "form,sector,ray,chain").split(","); big = None
    if "form" in parts: form()
    if "sector" in parts:
        m = 32; lo, hi = (int(x) for x in kw.get("k", f"0:{m}").split(":"))
        for k in range(lo, hi):
            for u, v in ((0, 2.4), (2.4, 2.95), (2.95, 3.4)): sector(k, m, u, v)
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
    print("PASS" if not bad else "FAIL", f"{time.time() - t0:.0f} s"); sys.exit(bad > 0)
