#!/usr/bin/env python3
"""one_law.py: do the law of the echoing solutions and the law of the echo-free solutions come from one equation? (#1326, notes/ONE_LAW.md)

    one_law.py solve --out=FILE [--procs=4]       echo-free solutions by the angle of no_echo_phase_D.py at fixed Q = r^2/n and numbers j = 10 ... 640 (writes one_law_solves.csv)
    one_law.py collapse [--out=FILE]              scatter of rate^2/n^a against number/n^b over (a, b), both families, highest numbers; writes one_law_collapse.csv
    one_law.py echo [--out=FILE]                  echoing periods against the limit curve F(k/n), the miss against 1/omega; writes one_law_echo.csv
    one_law.py center [--out=FILE]                the echo-free center c^2 = 1 + Q x^2 against no_echo.center; the eikonal of both families (sympy); writes one_law_center.csv
    one_law.py conditions [--out=FILE]            phase condition with the linear center against the solved echo-free numbers; the two laws side by side; writes one_law_conditions.csv
    one_law.py far [--out=FILE]                   the best (a, b) of the echoing solutions up to number 50 beside that of the period law at the same points; writes one_law_far.csv
    one_law.py check [--mutate=NAME]              every check above with a pass line; exit 1 on a failure

Controls (each must make check exit 1): --mutate=blind (collapse search fixed at (1, 1) on planted (0.7, 1.3) data), shuffle (numbers shuffled among the points),
center (slope of the linear center 2.2 in place of 2), eikonal (a sign of the cone term turned), parity (half turns counted as whole turns),
far (the solved rate^2 times n^-0.1).

Notation: n = D - 2, Q = r^2/n, q = 1 - Q, x = number/n, nu = omega^2/n.  Echoing (EVEN_SPACING.md 7): disturbance exp(-Lambda), Lambda' = -c^2/(2 u (u - c^2/n)) in u = xi^2 with the
period-mean c^2; echo-free: exp(omega_ef), omega_ef = N ln(1 + q z) - (n/2) ln zeta (NO_ECHO_LARGE_D.md step 0).  Status words of AGENTS.md.
"""
import csv
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
args = [a for a in sys.argv[1:] if not a.startswith("--")]
mutate = kw.get("mutate")
SOLVES = os.path.join(HERE, "one_law_solves.csv")
LIMIT = os.path.join(ROOT, "solver", "inner_conv", "data", "limit_curve.csv")
ALL_D = os.path.join(ROOT, "hp", "data", "solutions_all_D.csv")


def out(name, default):
    return kw.get("out", os.path.join(HERE, default))


def write_csv(path, header, rows):
    with open(path, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


# ---------------------------------------------------------------- solve: echo-free solutions at fixed Q

QS = ((15, 16), (7, 8), (3, 4), (1, 2), (1, 4), (1, 8))
JS = (20, 40, 80, 160, 320, 640, 1280)


def phi_v(nd, q, r, shrink=0):
    """4/t^2 + t^2/2 - 3/2 - 2(Phi/pi + 1), reduced to (-1, 1), at fixed exact q and rate r; the truncation follows the strip (X < pi min(L, n/2))"""
    from flint import arb
    lam, qf = float(r) ** 2, int(q.p) / int(q.q)
    L, half = lam / (2 * qf), lam / (2 * (1 - qf))
    if min(L, half) >= 60:
        o = dict(K=50, X=70, W=170, order=56, prec=330)
    else:
        X = max(8, min(40, int(2.2 * min(L, half))) - shrink)
        o = dict(K=X, X=X, W=3 * X, order=48, prec=330)
    key = (q, o["K"])
    if key not in TAB:
        TAB[key] = nd.slow(o["K"], q)
    s = nd.Angle(r * r, q, TAB[key], **o)
    v = nd.left(s.lam / s.q)[1] - 2 * s.value()
    return float(v - 2 * round(float(v) / 2))


TAB = {}


def solve_one(job):
    """r of echo-free solution j at fixed q = 1 - Q by left(r^2/q) - v(r) = 2j (v from phi_v); the miss is left - v - 2j at the end"""
    saved, sys.argv = sys.argv, ["no_echo_phase_D.py"]
    sys.path.insert(0, HERE)
    import no_echo_phase_D as nd
    from flint import fmpq
    from mpmath import findroot, mp, mpf, sqrt
    sys.argv = saved
    (p, qq), j = job
    q = mpf(p) / qq
    mp.dps = 30

    def lhs(r):
        R = r / sqrt(q)
        t = (sqrt(R * R + 8) - R) / 2
        return 4 / t**2 + t**2 / 2 - mpf(3) / 2

    v = mpf("0.9102721693395") * (1 + q) / sqrt(2 * j * q)
    r = sqrt(2 * j * q)
    for _ in range(4):
        r = findroot(lambda x: lhs(x) - 2 * j - v, r)
        r = mpf(float(r))
        v = mpf(phi_v(nd, fmpq(p, qq), float(r)))
    miss = lhs(r) - v - 2 * j
    other = phi_v(nd, fmpq(p, qq), float(r), shrink=4)
    n = r * r / (1 - q)
    return [f"{p}/{qq}", j, mp.nstr(r, 20), mp.nstr(n, 20), mp.nstr(v, 12), mp.nstr(miss, 3), mp.nstr(abs(v - other), 3)]


def solve():
    from concurrent.futures import ProcessPoolExecutor
    jobs = [(q, j) for q in QS for j in JS]
    with ProcessPoolExecutor(int(kw.get("procs", 4))) as pool:
        rows = list(pool.map(solve_one, jobs))
    for r in rows:
        r.append(int(abs(float(r[5])) <= 1e-9 and float(r[6]) <= 1e-9))
    write_csv(out("solve", "one_law_solves.csv"), ["q", "number", "r", "n", "v", "miss", "truncation_change", "accepted"], rows)
    kept = sum(r[7] for r in rows)
    print(f"{len(rows)} solutions, {len(rows) - kept} not accepted (|left - v - 2j| or the change of v under a smaller X above 1e-9; the strip is too narrow at small n): "
          f"{'PASS' if kept >= 0.85 * len(rows) else 'FAIL'}")
    return 0 if kept >= 0.85 * len(rows) else 1


# ---------------------------------------------------------------- data

def load_echofree():
    """(n, number, r^2) of the solved echo-free solutions: no_echo_list_by_D.csv (j to 8), no_echo_rule.csv (j = m + 2 to 62), one_law_solves.csv"""
    rows = []
    with open(os.path.join(HERE, "no_echo_list_by_D.csv")) as h:
        rows += [(float(d["D"]) - 2, int(d["number"]), float(d["r"]) ** 2, "list") for d in csv.DictReader(h) if d["D"].strip()]
    with open(os.path.join(HERE, "no_echo_rule.csv")) as h:
        rows += [(float(d["n"]), int(d["m"]) + 2, float(d["r2"]), "rule") for d in csv.DictReader(h)]
    path = kw.get("solves", SOLVES)
    if os.path.exists(path):
        with open(path) as h:
            rows += [(float(d["n"]), int(d["number"]), float(d["r"]) ** 2, "phase") for d in csv.DictReader(h) if d["accepted"] == "1"]
    return rows


def load_echoing():
    """(n, k, omega^2, Delta) of the solved echoing solutions, one row per (solution, D) with best = 1, D finite"""
    rows = []
    with open(ALL_D) as h:
        for d in csv.DictReader(h):
            if d["grade"] == "solved" and d["best"].strip() == "1" and d["D"] != "inf":
                D, Delta = float(d["D"]), float(d["Delta"])
                rows.append((D - 2, int(d["solution"]), (2 * math.pi / Delta) ** 2, Delta))
    return rows


# ---------------------------------------------------------------- collapse

def chord_scatter(points, a, b):
    """root mean square of ln(rate^2/n^a) about the chord of its two neighbors in ln(number/n^b); points = (n, number, rate^2)"""
    pts = sorted((math.log(j) - b * math.log(n), math.log(r2) - a * math.log(n)) for n, j, r2 in points)
    res = []
    for i in range(1, len(pts) - 1):
        (x0, y0), (x1, y1), (x2, y2) = pts[i - 1], pts[i], pts[i + 1]
        if x2 - x0 > 1e-12:
            res.append(y1 - (y0 + (y2 - y0) * (x1 - x0) / (x2 - x0)))
    return math.sqrt(sum(r * r for r in res) / len(res))


GRID = [round(0.4 + 0.05 * i, 2) for i in range(25)]


def scan(points, step=None):
    """(rms, a, b) over the grid GRID x GRID, refined by Nelder-Mead; the table of the grid"""
    from scipy.optimize import minimize
    table = [(chord_scatter(points, a, b), a, b) for a in GRID for b in GRID]
    best = min(table)
    r = minimize(lambda p: chord_scatter(points, p[0], p[1]), [best[1], best[2]], method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-9))
    return (float(r.fun), float(r.x[0]), float(r.x[1])), table


def planted(points, a0, b0, noise, seed=1):
    """data on the curve rate^2 = n^a0 G(number/n^b0), G(s) = 2s/(1 + 2s), with a relative noise, at the (n, number) of the real points"""
    rnd = random.Random(seed)
    return [(n, j, n**a0 * (2 * s / (1 + 2 * s)) * (1 + noise * rnd.gauss(0, 1))) for n, j, _ in points for s in [j / n**b0]]


def valley(table, factor=1.5):
    best = min(table)[0]
    inside = [(a, b) for r, a, b in table if r <= factor * best]
    return min(a for a, _ in inside), max(a for a, _ in inside), min(b for _, b in inside), max(b for _, b in inside), len(inside)


def sets():
    ef, ec = load_echofree(), load_echoing()
    return {
        "echo-free j>=20": [(n, j, r2) for n, j, r2, _ in ef if j >= 20],
        "echo-free j>=6": [(n, j, r2) for n, j, r2, _ in ef if j >= 6],
        "echoing k>=8": [(n, k, w2) for n, k, w2, _ in ec if k >= 8],
        "echoing k>=5": [(n, k, w2) for n, k, w2, _ in ec if k >= 5],
    }


def collapse(quiet=False):
    rows, bad = [], 0
    S = sets()
    log = (lambda *a: None) if quiet else print
    log("planted truth first (same code path, same (n, number), noise 1e-4):")
    base = S["echo-free j>=20"]
    for a0, b0 in ((0.7, 1.3), (1.0, 1.0), (1.3, 0.8)):
        P = planted(base, a0, b0, 1e-4)
        if mutate == "shuffle":
            js = [p[1] for p in P]
            random.Random(5).shuffle(js)
            P = [(p[0], j, p[2]) for p, j in zip(P, js)]
        (r, a, b), table = scan(P)
        if mutate == "blind":
            a, b, r = 1.0, 1.0, chord_scatter(P, 1.0, 1.0)
        r11 = chord_scatter(P, 1.0, 1.0)
        ok = abs(a - a0) < 0.01 and abs(b - b0) < 0.01 and (r11 > 10 * r or (a0, b0) == (1.0, 1.0))
        bad += not ok
        log(f"  planted ({a0}, {b0}): found ({a:.4f}, {b:.4f}), rms {r:.2e}, rms at (1, 1) {r11:.2e}: {'ok' if ok else 'FAIL'}")
    log("data:")
    best = {}
    for name, pts in S.items():
        (r, a, b), table = scan(pts)
        v = valley(table)
        r11 = chord_scatter(pts, 1.0, 1.0)
        best[name] = (a, b, r, r11)
        log(f"  {name:16s} {len(pts):4d} points, n {min(p[0] for p in pts):.0f} to {max(p[0] for p in pts):.0f}: best (a, b) = ({a:.3f}, {b:.3f}) rms {r:.4f}; at (1, 1) {r11:.4f}; "
            f"within 1.5 x best: a {v[0]:.2f} to {v[1]:.2f}, b {v[2]:.2f} to {v[3]:.2f} ({v[4]} grid points)")
        rows += [[name, aa, bb, f"{rr:.6g}"] for rr, aa, bb in table]
    log("the best exponent a as the lowest number kept rises (b free):")
    ef, ec = load_echofree(), load_echoing()
    for fam, src, lows in (("echo-free", ef, (6, 10, 20, 40)), ("echoing", ec, (3, 4, 5, 6, 7, 8, 9))):
        line = []
        for lo in lows:
            pts = [(n, j, r2) for n, j, r2, _ in src if j >= lo]
            if len(pts) > 25:
                (r, a, b), _ = scan(pts)
                line.append(f"{lo}: a {a:.3f} b {b:.3f} ({len(pts)})")
        log(f"  {fam}: " + "; ".join(line))
    if not quiet:
        write_csv(out("collapse", "one_law_collapse.csv"), ["set", "a", "b", "rms"], rows)
    ef_ok = abs(best["echo-free j>=20"][0] - 1) < 0.05 and abs(best["echo-free j>=20"][1] - 1) < 0.05
    ec_no = best["echoing k>=8"][0] < 0.85 and best["echoing k>=8"][3] > 10 * best["echoing k>=8"][2]
    bad += not ef_ok
    bad += not ec_no
    log(f"echo-free best exponents within 0.05 of (1, 1): {'ok' if ef_ok else 'FAIL'}; echoing k>=8 has its best a below 0.85 and a scatter at (1, 1) 10 times its least: {'ok' if ec_no else 'FAIL'}")
    return 1 if bad else 0


# ---------------------------------------------------------------- echo: approach of the periods to the limit curve

XS = (0.03, 0.05, 0.1, 0.2, 0.3, 0.5)


def limit_F():
    """F(x) from solver/inner_conv/data/limit_curve.csv by a cubic spline of ln F in ln x"""
    from scipy.interpolate import CubicSpline
    with open(LIMIT) as h:
        R = sorted((float(d["k_over_n"]), float(d["F"])) for d in csv.DictReader(h))
    sp = CubicSpline([math.log(x) for x, _ in R], [math.log(f) for _, f in R])
    return (lambda x: math.exp(float(sp(math.log(x))))), R[0][0], R[-1][0]


def echo_rows():
    """per solution k and x: Delta sqrt(n) at n = k/x by PCHIP of ln(Delta sqrt(n)) in ln n over the stored D of that solution (inside its range only)"""
    from scipy.interpolate import PchipInterpolator
    F, lo, hi = limit_F()
    ec = load_echoing()
    rows = []
    for k in sorted({r[1] for r in ec}):
        byn = {}
        for r in ec:
            if r[1] == k:
                byn.setdefault(round(r[0], 9), []).append(r[3])
        pts = sorted((n, sum(v) / len(v)) for n, v in byn.items())
        if len(pts) < 8:
            continue
        ln = [math.log(n) for n, _ in pts]
        sp = PchipInterpolator(ln, [math.log(Dl * math.sqrt(n)) for n, Dl in pts])
        for x in XS:
            n = k / x
            if lo < x < hi and ln[0] < math.log(n) < ln[-1] and k >= 3:
                Dl = math.exp(float(sp(math.log(n)))) / math.sqrt(n)
                om = 2 * math.pi / Dl
                rows.append([x, k, f"{n:.4f}", f"{Dl * math.sqrt(n):.6f}", f"{F(x):.6f}", f"{Dl * math.sqrt(n) / F(x) - 1:.6f}", f"{1 / om:.6f}"])
    return rows


def extrapolate(pairs):
    """value at 1/omega = 0 of the line through two points (1/omega, miss)"""
    (u1, d1), (u2, d2) = pairs
    return d1 - (d2 - d1) * u1 / (u2 - u1)


def echo():
    rows = echo_rows()
    write_csv(out("echo", "one_law_echo.csv"), ["k_over_n", "k", "n", "Delta_sqrt_n", "F", "miss", "inv_omega"], rows)
    print("miss = Delta sqrt(n) / F(k/n) - 1 at n = k/x; 1/omega; the line through solutions (5, 11) and through (8, 11), cut at 1/omega = 0 (no fit):")
    print("   x    k=5 miss  1/om   k=8 miss  1/om   k=11 miss 1/om    cut(5,11)  cut(8,11)  power p")
    for x in XS:
        R = {int(r[1]): (float(r[5]), float(r[6])) for r in rows if r[0] == x}
        if 5 in R and 8 in R and 11 in R:
            c1 = extrapolate([(R[5][1], R[5][0]), (R[11][1], R[11][0])])
            c2 = extrapolate([(R[8][1], R[8][0]), (R[11][1], R[11][0])])
            print(f"  {x:4.2f}  {R[5][0]:+8.4f} {R[5][1]:6.3f}  {R[8][0]:+8.4f} {R[8][1]:6.3f}  {R[11][0]:+8.4f} {R[11][1]:6.3f}   {c1:+8.4f}   {c2:+8.4f}   {math.log(R[5][0] / R[11][0]) / math.log(R[5][1] / R[11][1]):.2f}")
        else:
            print(f"  {x:4.2f}  not all of 5, 8, 11 inside their stored range of D")
    shrink = all(abs(float(r[5])) > abs(float([t for t in rows if t[0] == r[0] and t[1] == r[1] + 1][0][5])) for r in rows if any(t[0] == r[0] and t[1] == r[1] + 1 for t in rows) and r[1] >= 5)
    print(f"the miss shrinks in size from each solution k >= 5 to the next at every x: {'ok' if shrink else 'FAIL'}")
    return 0 if shrink else 1


# ---------------------------------------------------------------- center: the echo-free center and the eikonal of both families

def eikonal_checks():
    """sympy: the echo-free exponent is the echoing eikonal with c^2 = 1 + r^2 u; the phase integral's residues.  Returns the list of (name, ok)"""
    import sympy as sp
    n, q, z, u, lam, S, m, e = sp.symbols("n q z u lam S m e", positive=True)
    res = []
    lam_q = n * (1 - q)
    zeta = 1 + z
    c = 1 + q * z
    N = n / (2 * q)
    # E1: d omega/d zeta = lam z/(2 zeta c) for omega = N ln c - (n/2) ln zeta
    om = N * sp.log(c) - n / 2 * sp.log(zeta)
    res.append(("E1 omega' = lam z/(2 zeta c)", sp.simplify(sp.diff(om, z) - lam_q * z / (2 * zeta * c)) == 0))
    # E2: with u = -zeta/lam the exponent per u is the echoing one, -Lambda' = C^2/(2u(u - C^2/n)), C^2 = 1 + lam u (the sign of the cone term is the one of the eikonal)
    cc = 1 + lam_q * u
    sgn = -1 if mutate == "eikonal" else 1
    echoing = cc / (2 * u * (u - sgn * cc / n))
    zz = -lam_q * u - 1
    dom_du = sp.diff(om, z) * (-lam_q)
    dom_du = dom_du.subs(z, zz)
    res.append(("E2 d omega/du = C^2/(2u(u - C^2/n)) with C^2 = 1 + lam u", sp.simplify(dom_du - echoing) == 0))
    # E3: the quadratic s^2 = -2 c^2 p (1 - 2 e u p), s = 2 u p, is linear in p
    p, C2 = sp.symbols("p C2")
    sol = sp.solve(sp.Eq((2 * u * p) ** 2, -2 * C2 * p * (1 - 2 * e * u * p)), p)
    res.append(("E3 s = 2up gives p = -C^2/(2u(u - e C^2))", any(sp.simplify(x + C2 / (2 * u * (u - e * C2))) == 0 for x in sol)))
    # E4: in S = w^2 u/2 (w = r) the integrand C^2/(4S(S - mC^2)) with m = nu/2 = r^2/(2n) and C^2 = 1 + 2S, residues
    Cs = 1 + 2 * S
    f = Cs / (4 * S * (S - m * Cs))
    r0 = sp.residue(f, S, 0)
    Sst = sp.solve(sp.Eq(S, m * Cs), S)[0]
    rs = sp.simplify(sp.limit(f * (S - Sst), S, Sst))
    res.append(("E4 residues -1/(4m) and 1/(4m(1 - 2m))", sp.simplify(r0 + 1 / (4 * m)) == 0 and sp.simplify(rs - 1 / (4 * m * (1 - 2 * m))) == 0))
    # E5: x = -(m/pi) Im I = (m/4) C2'(S*)/(1 - m C2'(S*)) = Q/(4(1 - Q)) for Q = 2m; half turns: j/n = 2 x
    Qs = sp.symbols("Q", positive=True)
    xk = sp.simplify((m / 4) * 2 / (1 - m * 2))
    xj = sp.simplify(2 * xk.subs(m, Qs / 2))
    res.append(("E5 j/n = 2x = Q/(2(1 - Q))", sp.simplify(xj - Qs / (2 * (1 - Qs))) == 0))
    return res


def phase_numbers(C2, dC2, nu, S0, smax=4e3, h=0.02):
    """x = -(m/pi) Im I along the polygon -S0, -S0 + ih, smax + ih, smax (above both poles) for a center C2(S) with the zero at -S0; the residue form for the same center"""
    from mpmath import mp, mpf, quad, findroot, pi
    mp.dps = 25
    m = mpf(nu) / 2
    f = lambda S: C2(S) / (4 * S * (S - m * C2(S)))
    Sst = findroot(lambda S: S - m * C2(S), 1.0)
    cuts = sorted({-S0, 0, 1, 10, 100, smax} | {Sst + d * h for d in (-30, -10, -3, -1, 0, 1, 3, 10, 30)} | {d * h for d in (-30, -10, -3, -1, 1, 3, 10, 30)})
    cuts = [c for c in cuts if -S0 <= c <= smax]
    I = quad(lambda y: 1j * f(-S0 + 1j * y), [0, h]) + quad(lambda t: f(t + 1j * h), cuts) + quad(lambda y: 1j * f(smax + 1j * (h - y)), [0, h])
    xpoly = -(m / pi) * I.imag
    xres = (m / 4) * dC2(Sst) / (1 - m * dC2(Sst))
    return float(xpoly), float(xres), float(I.real)


def center_rows():
    saved, sys.argv = sys.argv, ["no_echo.py"]
    sys.path.insert(0, HERE)
    import no_echo as ne
    from flint import arb, ctx
    sys.argv = saved
    ctx.prec = 200
    rows = []
    for Q in (0.1, 0.3, 0.5):
        xc2 = 1 / (1 - Q)
        for n in (100, 400, 1600, 6400):
            r = arb(Q * n).sqrt()
            K = 120
            c = ne.center(n, r, K)[0]
            for fr in (0.2, 0.5):
                x2 = arb(fr * xc2)
                cs = sum(c[j] * x2**j for j in range(K))
                tail = abs(float(c[-1] * x2 ** (K - 1)))
                dev = float(cs * cs - 1 - Q * x2)
                slope_mut = 2.2 if mutate == "center" else 1.0
                dev = float(cs * cs - 1 - slope_mut * Q * x2)
                rows.append([Q, n, fr, f"{dev:.6e}", f"{dev * n:.6f}", f"{tail:.1e}"])
    return rows


def center():
    bad = 0
    print("sympy (the eikonal of both families):")
    for name, ok in eikonal_checks():
        bad += not ok
        print(f"  {name}: {'ok' if ok else 'FAIL'}")
    print("phase integral along a polygon above both poles against the residue form (center C^2 = 1 + 2S, S0 = 1/2, m = Q/2):")
    for Q in (0.2, 0.5, 0.8):
        slope = 2.2 if mutate == "center" else 2.0
        xp, xr, ir = phase_numbers(lambda S: 1 + slope * S, lambda S: slope, Q, 1 / slope)
        want = Q / (4 * (1 - Q))
        ok = abs(xp - xr) < 1e-5 and abs(xp - want) < 1e-5
        bad += not ok
        print(f"  Q = {Q}: polygon {xp:.10f}, residues {xr:.10f}, Q/(4(1 - Q)) {want:.10f}: {'ok' if ok else 'FAIL'}")
    print("echo-free center of no_echo.py against c^2 = 1 + Q x^2 (x^2 = n u; the cone is at x^2 = 1/(1 - Q)); dev = c^2 - 1 - Q x^2:")
    rows = center_rows()
    write_csv(out("center", "one_law_center.csv"), ["Q", "n", "x2_over_cone", "dev", "dev_times_n", "last_term"], rows)
    for Q in (0.1, 0.3, 0.5):
        for fr in (0.2, 0.5):
            R = [r for r in rows if r[0] == Q and r[2] == fr]
            dn = [float(r[4]) for r in R]
            ratios = [float(R[i][3]) / float(R[i + 1][3]) for i in range(len(R) - 1)]
            conv = max(float(r[5]) for r in R)
            ok = all(3.6 < t < 4.4 for t in ratios) and conv < 1e-12
            bad += not ok
            print(f"  Q = {Q}, x^2 = {fr} of the cone: dev x n = " + ", ".join(f"{d:+.4f}" for d in dn) + f"; dev ratios per 4 x n {', '.join(f'{t:.3f}' for t in ratios)}: {'ok' if ok else 'FAIL'}")
    # the integral's real part: no finite size condition with the linear center
    from mpmath import mp, mpf, quad
    mp.dps = 20
    nu = mpf("0.4")
    f = lambda S: (1 + 2 * S) / (4 * S * (S - nu / 2 * (1 + 2 * S)))
    g = lambda a, b: quad(lambda t: (f(t + 0.05j)).real, [a, b])
    step = g(4e3, 8e3) - g(2e3, 4e3)
    want = mpf(1) / (2 * (1 - nu)) * mp.log(2) - mpf(1) / (2 * (1 - nu)) * mp.log(2)
    d1 = g(1e3, 2e3)
    ok = abs(d1 - mpf(1) / (2 * (1 - nu)) * mp.log(2)) < 1e-3
    bad += not ok
    print(f"Re I over [S, 2S] at S = 1000 is {float(d1):.5f} against ln 2/(2(1 - nu)) = {float(mpf(1) / (2 * (1 - nu)) * mp.log(2)):.5f}: the real part grows like ln S, no size condition: {'ok' if ok else 'FAIL'}")
    print("FAIL" if bad else "PASS")
    return 1 if bad else 0


# ---------------------------------------------------------------- conditions: the phase law of the linear center against the solved echo-free numbers

BETA1 = 0.9102721693


def constants():
    """sympy and exact fractions: where the constant of 4/t^2 + t^2/2 - 3/2 = 2j + ... comes from, step by step (NO_ECHO_FORMULA.md, steps 1, 2 and 5)"""
    import sympy as sp
    t = sp.symbols("t", positive=True)
    R = 2 / t - t
    L = R**2 / 2
    E = 2 / t**2
    res = []
    res.append(("C1 (E + L)/2 = L + rho/2 = 2/t^2 + t^2/4 - 1 (exponent at the cone, Lemma 1)", sp.simplify((E + L) / 2 - (2 / t**2 + t**2 / 4 - 1)) == 0))
    from fractions import Fraction as Fr
    start, end = (Fr(1, 2), Fr(0)), (Fr(1), Fr(1))
    amp = Fr(1, 2) * ((end[0] - end[1]) - (start[0] - start[1]))
    if mutate == "constant":
        amp = Fr(-1, 2)
    res.append(("C2 half turn of (1/2) ln(z/zeta) from arg z = pi/2, arg zeta = 0 to pi, pi is -1/4 pi", amp == Fr(-1, 4)))
    total = (-1 + amp) + Fr(1, 2)
    res.append(("C3 with arg delta(zeta_0) = pi/2 (reality): Phi/pi = 2/t^2 + t^2/4 - 3/4, twice it is 4/t^2 + t^2/2 - 3/2", total == Fr(-3, 4)))
    return res


def echofree_law_rows():
    """per solved point: the leading law Q = 2x/(1 + 2x) (x = number/n) against r^2/n, and the first terms that it drops: R^2 = r^2/q, R^2 - 2j + 5/2 = beta_1 t + ..."""
    halves = 1 if mutate == "parity" else 2
    rows = []
    for n, j, r2, src in load_echofree():
        x = j / n
        Qp = (halves * x) / (1 + halves * x) if halves == 2 else 4 * x / (1 + 4 * x)
        Q = r2 / n
        q = 1 - Q
        R2 = r2 / q
        R = math.sqrt(R2)
        rows.append([src, f"{n:.6g}", j, f"{Q:.9f}", f"{Qp:.9f}", f"{Q / Qp - 1:+.3e}", f"{(Q / Qp - 1) * j / q:+.4f}", f"{(R2 - 2 * j + 2.5) * math.sqrt(r2) / (1 + q):.4f}", f"{math.sqrt(r2):.3f}"])
    return rows


def conditions():
    bad = 0
    print("the constant of the formula, from the proof's steps:")
    for name, ok in constants():
        bad += not ok
        print(f"  {name}: {'ok' if ok else 'FAIL'}")
    rows = echofree_law_rows()
    print("the phase law Q = 2x/(1 + 2x) of the linear center against solved echo-free points (n = D - 2, x = j/n; miss = Q/Q_law - 1):")
    print("  numbers         points  Q range        mean miss x j/q  (R^2 - 2j + 5/2) r/(1 + q)   [-5/4 and beta_1 = 0.9103 expected]")
    for lo, hi in ((6, 19), (20, 79), (80, 319), (320, 1280)):
        R = [r for r in rows if lo <= r[2] <= hi]
        if not R:
            continue
        m1 = sum(float(r[6]) for r in R) / len(R)
        m2 = sum(float(r[7]) for r in R) / len(R)
        qs = [float(r[3]) for r in R]
        print(f"  j {lo:4d} to {hi:4d}  {len(R):4d}   {min(qs):.3f} to {max(qs):.3f}   {m1:+.4f}              {m2:.4f}")
    big = [r for r in rows if r[2] >= 80]
    ok1 = all(abs(float(r[7]) - BETA1) < 3.0 / float(r[8]) for r in big)
    ok2 = all(abs(float(r[5])) < 2.0 / r[2] for r in big)
    bad += not (ok1 and ok2)
    print(f"  j >= 80 ({len(big)} points): the miss of the law is below 2/j and (R^2 - 2j + 5/2) r/(1 + q) is beta_1 within 3/r: {'ok' if ok1 and ok2 else 'FAIL'}")
    side = []
    print("the two limit laws at the same number over n (x = k/n echoing, x = j/n echo-free):")
    print("   x       echoing nu = omega^2/n   echo-free Q = r^2/n   ratio")
    with open(LIMIT) as h:
        L = sorted((float(d["k_over_n"]), float(d["nu"])) for d in csv.DictReader(h))
    import bisect
    for x0 in (0.0005, 0.005, 0.02, 0.1, 0.24, 0.5, 1.0, 3.0, 10.0):
        i = min(range(len(L)), key=lambda i: abs(math.log(L[i][0] / x0)))
        x, nu = L[i]
        Q = 2 * x / (1 + 2 * x)
        side.append([f"{x:.6g}", f"{nu:.6g}", f"{Q:.6g}", f"{nu / Q:.4f}"])
        print(f"  {x:8.4g}   {nu:10.5f}            {Q:10.5f}        {nu / Q:.4f}")
    print(f"  smallest tabulated x {L[0][0]:.3g}: nu/x = {L[0][1] / L[0][0]:.4f} (8/C^2'(0) = 1.89506 of LIMIT_CURVE_SECOND.md); echo-free Q/x -> 2 = 8 (1/2)/2 (half a turn per number, C^2'(0) = 2)")
    ok3 = abs(L[0][1] / L[0][0] - 1.89506) < 0.01
    bad += not ok3
    write_csv(out("conditions", "one_law_conditions.csv"), ["source", "n", "number", "Q", "Q_law", "miss", "miss_x_j_over_q", "W", "r"], rows)
    print("PASS" if not bad else "FAIL")
    return 1 if bad else 0


MISS = os.path.join(ROOT, "solver", "inner_conv", "data", "limit_miss_table.csv")
FAR = ((3, 11), (5, 11), (8, 11), (8, 50), (15, 50), (20, 50))


def far():
    """the period law tends to (1, 1) by construction: at finite numbers its best (a, b) says how low a slow approach alone puts a"""
    with open(MISS) as h:
        T = [d for d in csv.DictReader(h) if d["Delta_law"] and d["suspect"] == "0" and 0.02 < float(d["x"]) < 0.5]
    rows, bad = [], 0
    print("   numbers  points   solves: best a, b, rms        period law: best a, b, rms")
    for lo, hi in FAR:
        S = [d for d in T if lo <= int(d["solution"]) <= hi]
        res = []
        for col in ("Delta_solved", "Delta_law"):
            f = -0.1 if mutate == "far" and col == "Delta_solved" else 0.0
            (r, a, b), _ = scan([(float(d["D"]) - 2, int(d["solution"]), (2 * math.pi / float(d[col])) ** 2 * (float(d["D"]) - 2) ** f) for d in S])
            res += [f"{a:.3f}", f"{b:.3f}", f"{r:.4f}"]
        ok = abs(float(res[0]) - float(res[3])) < 0.05
        bad += not ok
        rows.append([lo, hi, len(S)] + res)
        print(f"{'ok  ' if ok else 'FAIL'} {lo:2d}-{hi:2d}  {len(S):5d}    " + "  ".join(res[:3]) + "          " + "  ".join(res[3:]))
    write_csv(out("far", "one_law_far.csv"), ["number_from", "number_to", "points", "a_solved", "b_solved", "rms_solved", "a_law", "b_law", "rms_law"], rows)
    print("PASS" if not bad else "FAIL")
    return 1 if bad else 0


def check():
    """every command with its pass line; the planted checks come first inside collapse"""
    bad = 0
    for name, fn in (("center", center), ("collapse", collapse), ("conditions", conditions), ("echo", echo), ("far", far)):
        print(f"== {name}")
        r = fn()
        bad += r != 0
    print(f"check: {'FAIL' if bad else 'PASS'} ({bad} commands failed)")
    return 1 if bad else 0


if __name__ == "__main__":
    cmd = args[0] if args else "check"
    sys.exit({"solve": solve, "collapse": collapse, "echo": echo, "center": center, "conditions": conditions, "far": far, "check": check}[cmd]())
