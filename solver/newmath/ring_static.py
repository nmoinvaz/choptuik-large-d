#!/usr/bin/env python3
"""ring_static.py: light in the static and the reversal solutions, and the turns of light against the wait (#1335; notes/RING_STATIC.md).

The metric of an echoing solution is r^2 (h + dOmega_n^2) with h two-dimensional, so a light ray is a timelike geodesic of h whose proper length is the angle it
turns through.  In the rays' coordinates (ring_resonance.py: a = rho/mu, tau = mu theta, x) h = (a/x)^2 [-d tau^2 + (dx - x d tau)^2], its Gaussian curvature is
    K = [x^2 ((D + 1) D - d_x^2) ln a - 1] / a^2,    D = d_tau + x d_x,
and a ray's neighbor obeys J'' = K J along the angle.

From the repository root (BG, BG4: the samples of solutions 1 to 3 and of solution 4 that ring_resonance.py sample makes):
    ring_static.py derive [--mutate=static|curvature]                      sympy: K above, the static solution and its rays
    ring_static.py rings --bg=BG --bg4=BG4 --out=ring_static.csv [--mutate=curvature]
        both rays of the last pair of solutions 1 to 4 at D = 3.2, 3.4, 3.6 (where they are and where the states allow): turns, K along the ray, the
        rate sqrt(C) = a sqrt(1 - x^2)/x that a static patch would give, and the trace of J'' = K J against that of the return map (the check)
    ring_static.py turns --rings=solver/newmath/ring_static.csv --reversal=solver/newmath/reversal.csv --out=ring_static_turns.csv [--mutate=shift]
        turns against the wait on the cone, solution by solution, and against the stored turns of ring_map_branches.csv (the check)
Every command exits 0, or prints a FAIL line and exits 1.  Float64 only; no 80-bit longdouble.  Needs numpy, scipy, multidouble (requirements-dd.txt) and sympy.
"""
import csv
import math
import os
import sys

import numpy as np
from numpy.polynomial import chebyshev as C

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ring_resonance as R

KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[2:] if v.startswith("--"))
MUT = KW.get("mutate")
BAD = []
DS = (3.2, 3.3, 3.4, 3.6)                                # turns against the wait
RINGS = {1: (3.4, 3.2), 2: (3.6, 3.4), 3: (3.6, 3.4, 3.2), 4: (3.6, 3.4)}   # rays computed: above 3.45 solution 1 has none, solution 4 no state below
                                                             # 3.35, solution 2 none between 3.1975 and 3.2975
RAYS = ("fewer turns", "more turns")


def check(ok, name, text):
    print(f"{'PASS' if ok else 'FAIL'} {name}: {text}", flush=True)
    if not ok:
        BAD.append(name)


def write(path, head, rows):
    with open(path, "w", encoding="utf-8", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(head); w.writerows([[f"{v:.10g}" if isinstance(v, float) else v for v in r] for r in rows])
    print(f"{len(rows)} rows in {path}", flush=True)


# ------------------------------------------------------------------------------------------------ derivations
def cmd_derive():
    import sympy as sp
    assert MUT in (None, "static", "curvature"), MUT
    tau, x, y, t, rc, n, k, c = sp.symbols("tau x y t r_c n k C", positive=True)
    A = sp.Function("A")
    # h = e^(2 om) (-dt^2 + dr_c^2) with t = -e^(-tau), r_c = x e^(-tau) and om = ln A - ln r_c: K = e^(-2 om) (om_tt - om_rr)
    om = sp.log(A(t, rc)) - sp.log(rc)
    K = (rc / A(t, rc)) ** 2 * (om.diff(t, 2) - om.diff(rc, 2))
    a = sp.Function("a")(tau, x)
    D = lambda f: f.diff(tau) + x * f.diff(x)
    lna = sp.log(a)
    mine = (x ** 2 * (D(D(lna)) + (2 if MUT == "curvature" else 1) * D(lna) - lna.diff(x, 2)) - 1) / a ** 2
    probe = lambda T, X: T ** 2 * X + sp.exp(X - T / 3) + 2                      # a in (t, r_c), any function will do
    at = {t: -sp.Rational(3, 5), rc: sp.Rational(1, 4)}
    pt = {tau: -sp.log(-at[t]), x: at[rc] / (-at[t])}
    lhs = K.subs(A, sp.Lambda((t, rc), probe(t, rc))).doit().subs(at)
    rhs = mine.subs(a, probe(-sp.exp(-tau), x * sp.exp(-tau))).doit().subs(pt)
    check(abs(sp.N(lhs - rhs, 30)) < 1e-25, "the curvature of h in (tau, x)", f"K from (t, r_c) minus the formula = {float(sp.N(lhs - rhs, 30)):.1e}")

    stat = sp.sqrt(c) * x / (1 - x ** 2) ** (sp.Rational(1, 2) + (sp.Rational(1, 100) if MUT == "static" else 0))
    zero = lambda e: sp.simplify(e) == 0
    check(zero(mine.subs(a, stat).doit()), "static profile a^2 = C x^2/(1 - x^2): h is flat", "K = 0")
    Q = stat ** 2
    W = sp.sqrt(y ** 2 + Q)
    fx, fy = x + y / W, W / x - Q.diff(x) / (2 * W)
    rest = {y: -x * sp.sqrt(Q) / sp.sqrt(1 - x ** 2)}
    at_rest = lambda e: sp.N(e.subs(rest).subs({x: sp.Rational(3, 10), c: 7}), 30)
    check(max(abs(at_rest(fx)), abs(at_rest(fy))) < 1e-25, "static profile: every x is a closed ray", f"x' = {float(at_rest(fx)):.1e}, y' = {float(at_rest(fy)):.1e} at x = 0.3")
    J = sp.Matrix([fx, fy]).jacobian([x, y])
    check(max(abs(at_rest(e)) for e in (J * J)) < 1e-25 and max(abs(at_rest(e)) for e in J) > 1e-3, "static profile: the rays are neutral",
          "the linearized flow is nilpotent and not zero, so the trace of the return map is 2")
    rate = at_rest(Q / (x * W))
    check(abs(rate - sp.sqrt(7)) < 1e-25, "static profile: the rate of turning is sqrt(C) for every x", f"{float(rate):.12f}")

    # the static solution r^2 [(-dT^2 + dY^2)/(n - 1) + dOmega^2], ln r = Y/sqrt n, in the rays' coordinates: T + Y = (k + sqrt n) ln(-u), T - Y = (k - sqrt n) ln(-v)
    u, v = sp.symbols("u v", negative=True)
    T = ((k + sp.sqrt(n)) * sp.log(-u) + (k - sp.sqrt(n)) * sp.log(-v)) / 2
    Y = ((k + sp.sqrt(n)) * sp.log(-u) - (k - sp.sqrt(n)) * sp.log(-v)) / 2
    dudv = -2 * (T.diff(u) * T.diff(v) - Y.diff(u) * Y.diff(v)) / (n - 1)            # coefficient of du dv in (-dT^2 + dY^2)/(n - 1)
    areal2 = -1 / dudv                                                            # h = -du dv/areal^2 with u = t - r_c, v = t + r_c
    a2 = ((v - u) / 2) ** 2 / areal2
    got = sp.simplify(a2.subs({u: -(1 + x), v: -(1 - x)}, simultaneous=True))
    check(zero(got - (k ** 2 - n) / (n - 1) * x ** 2 / (1 - x ** 2)), "the static solution in these coordinates", "C = (k^2 - n)/(n - 1), k = dT/d tau free")


# ------------------------------------------------------------------------------------------------ the states
def track(mu, G, z, nsteps=800):
    """the ray from z over one half echo: x, y at the steps, and its turns"""
    fd = R.Field(mu, G, "mean", 1.0, nsteps=nsteps)
    h = 2 * np.pi / nsteps; x, y = np.array([z[0]]), np.array([z[1]]); X, Y, angle = [], [], 0.0

    def f(j, x, y):
        o = fd.rhs(j, x, y)
        return o[0], o[1], o[6]

    for i in range(nsteps):
        X.append(x[0]); Y.append(y[0]); j = 2 * i
        a = f(j, x, y); b = f(j + 1, x + h / 2 * a[0], y + h / 2 * a[1]); c = f(j + 1, x + h / 2 * b[0], y + h / 2 * b[1]); d = f(j + 2, x + h * c[0], y + h * c[1])
        x = x + h / 6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0]); y = y + h / 6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1])
        angle += float((h / 6 * (a[2] + 2 * b[2] + 2 * c[2] + d[2]))[0])
    return np.array(X), np.array(Y), angle / (2 * np.pi)


def along(mu, G, x, th):
    """K and a at the points (x, theta)"""
    coef = R.VINV @ G; m = np.arange(R.NH); w = np.where(m == 0, 1.0, 2.0); u = 1 - 2 * x ** 2
    A, Au, Auu = (C.chebval(u, C.chebder(coef, p, axis=0) if p else coef).T for p in (0, 1, 2))          # (points, harmonics)
    E = np.exp(1j * np.outer(th, m)) * w
    ev = lambda M, p: ((M * E) * (1j * m / mu) ** p).sum(1).real
    a, at, att = ev(A, 0), ev(A, 1), ev(A, 2)
    au, atu, auu = ev(Au, 0), ev(Au, 1), ev(Auu, 0)
    ax, atx, axx = -4 * x * au, -4 * x * atu, -4 * au + 16 * x ** 2 * auu
    ft, fx = at / a, ax / a; ftt, ftx, fxx = att / a - ft ** 2, atx / a - ft * fx, axx / a - fx ** 2
    return (x ** 2 * (ftt + ft + 2 * x * ftx + 2 * x * fx + (x ** 2 - 1) * fxx) - 1) / a ** 2, a


def jacobi(mu, G, X, Y):
    """the trace of J'' = K J over the ray, s the angle it turns through"""
    n = len(X); h = 2 * np.pi / n; th = h * np.arange(n)
    mid = lambda v: (-np.roll(v, 1) + 9 * v + 9 * np.roll(v, -1) - np.roll(v, -2)) / 16

    def coef(x, y, t):
        K, a = along(mu, G, x, t)
        return (-K if MUT == "curvature" else K), mu * a * a / (x * np.sqrt(y * y + a * a))

    K0, r0 = coef(X, Y, th); Km, rm = coef(mid(X), mid(Y), th + h / 2); M = np.eye(2)
    f = lambda K, r, M: np.array([M[1] * r, K * M[0] * r])
    for i in range(n):
        j = (i + 1) % n
        k1 = f(K0[i], r0[i], M); k2 = f(Km[i], rm[i], M + h / 2 * k1); k3 = f(Km[i], rm[i], M + h / 2 * k2); k4 = f(K0[j], r0[j], M + h * k3)
        M = M + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return float(M[0, 0] + M[1, 1])


def walk(sol, D0, z, D, step=0.02):
    """the closed ray followed from D0 to D, each start on the line through the last two rays found"""
    d, z, old = D0, np.array(z, float), None
    while True:
        new = d + float(np.clip(D - d, -step, step))
        guess = z if old is None or d == old[0] else z + (z - old[1]) * (new - d) / (d - old[0])
        q = R.closed_ray(R.Field(*sol.at(new), "mean", 1.0), guess)
        if q is None or abs(q["x"] - z[0]) > 0.04:
            step /= 2
            if step < 2e-4:
                return None
            continue
        old, d, z = (d, z), new, np.array([q["x"], q["y"]])
        step = min(0.02, 1.5 * step)
        if abs(d - D) < 1e-12:
            return q


def starts():
    """{(solution, ray): [(D, x, y), ...]} from the tables of ring_resonance.py"""
    out = {}
    with open(os.path.join(HERE, "ring_resonance_count.csv"), encoding="utf-8") as h:
        for r in csv.DictReader(h):
            if r["pair"] == "last" and r["ray"] in RAYS:
                out.setdefault((int(r["solution"]), r["ray"]), []).append((float(r["D"]), float(r["x"]), float(r["y"])))
    with open(os.path.join(HERE, "ring_resonance_blind.csv"), encoding="utf-8") as h:
        for r in csv.DictReader(h):
            if r["kind"] == "ring":
                ray = "more turns" if r["side"] == "unstable" else "fewer turns"
                out.setdefault((4, ray), []).append((float(r["D"]), float(r["x"]), float(r["y"])))
    return out


def cmd_rings():
    assert MUT in (None, "curvature"), MUT
    sols = {k: R.Solution(k, KW["bg4"] if k == 4 else KW["bg"]) for k in (1, 2, 3, 4)}
    have = starts(); rows = []
    for k in (1, 2, 3, 4):
        for ray in RAYS:
            last = None                                                 # (D, x, y) of the latest ray found
            for D in RINGS[k]:
                D0, x0, y0 = min(have[(k, ray)] + ([last] if last else []), key=lambda p: abs(p[0] - D))
                q = walk(sols[k], D0, (x0, y0), D)
                if q is None:
                    check(False, f"solution {k} D {D:g} {ray}", "the ray was not found")
                    continue
                last = (D, q["x"], q["y"])
                mu, G = sols[k].at(D)
                X, Y, turns = track(mu, G, (q["x"], q["y"]))
                th = 2 * np.pi * np.arange(len(X)) / len(X)
                K, a = along(mu, G, X, th)
                root = a * np.sqrt(1 - X ** 2) / X
                rate = a * a / (X * np.sqrt(Y * Y + a * a))
                tj = jacobi(mu, G, X, Y)
                miss = abs(tj - q["tr"]) / max(1, abs(q["tr"]))
                check(miss < 1e-3, f"solution {k} D {D:g} {ray}: J'' = K J gives the trace of the return map",
                      f"{tj:+.4f} against {q['tr']:+.4f}; turns {turns:.4f}, K {K.min():+.3f} to {K.max():+.3f}, sqrt C {root.min():.2f} to {root.max():.2f}")
                rows.append([k, D, ray, q["x"], q["y"], turns, q["tr"], tj, 2 * np.pi * mu, float(rate.min()), float(rate.max()), float(root.min()),
                             float(root.max()), float(X.min()), float(X.max()), float(K.min()), float(K.max())])
    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    write(KW["out"], ["solution", "D", "ray", "x", "y", "turns", "trace", "trace_jacobi", "half_echo", "rate_min", "rate_max", "root_C_min", "root_C_max",
                      "x_min", "x_max", "K_min", "K_max"], rows)


# ------------------------------------------------------------------------------------------------ turns against the wait
def cmd_turns():
    assert MUT in (None, "shift"), MUT
    with open(KW["rings"], encoding="utf-8") as h:
        rings = list(csv.DictReader(h))
    waits, cone = {}, {}
    with open(KW["reversal"], encoding="utf-8") as h:
        for r in csv.DictReader(h):
            k = int(r["solution"]) if r["solution"].isdigit() else 0
            if r["kind"] == "count" and 1 <= k <= 4:
                waits.setdefault(k, {})[float(r["D"])] = float(r["wait"])
            if r["kind"] in ("rt", "polar") and 1 <= k <= 4 and int(r["M"]) >= cone.get((k, float(r["D"])), (0, 0, 0))[0]:
                cone[(k, float(r["D"]))] = (int(r["M"]), float(r["w"]), float(r["Delta"]) / 2)

    def at(table, D):
        Ds = sorted(table)
        assert Ds[0] - 1e-9 <= D <= Ds[-1] + 1e-9, D
        return float(np.interp(D, Ds, [table[d] for d in Ds]))

    stored = {}
    with open(os.path.join(HERE, "ring_map_branches.csv"), encoding="utf-8") as h:
        for r in csv.DictReader(h):
            if r["pair"] == "last":
                stored.setdefault((int(r["solution"]), r["ray"]), {})[round(float(r["D"]), 4)] = float(r["turns"])
    seen = 0
    for r in rings:
        k, D = int(r["solution"]), float(r["D"])
        table = stored.get((k, r["ray"]), {})
        want = round(D, 4)
        if MUT == "shift" and want in table:                                     # compare with the next stored D
            want = min((d for d in table if d > want), default=want)
        if want in table:
            seen += 1
            check(abs(table[want] - float(r["turns"])) < 2e-3, f"solution {k} D {D:g} {r['ray']}: the stored turns",
                  f"{float(r['turns']):.4f} here, {table[want]:.4f} in ring_map_branches.csv")
    check(seen >= 6, "rays with a stored value to compare", f"{seen}")

    def turns_of(k, ray, D):
        """(turns, source): the stored value, between stored D linear in ln(turns) against ln(D - 3); solution 4 from the rings"""
        if k == 4:
            got = [float(r["turns"]) for r in rings if int(r["solution"]) == 4 and r["ray"] == ray and float(r["D"]) == D]
            return (got[0], "ring_static.csv") if got else (None, "")
        table = stored[(k, ray)]; Ds = sorted(table)
        if not Ds[0] - 1e-9 <= D <= Ds[-1] + 1e-9:
            return None, ""
        return math.exp(np.interp(math.log(D - 3), [math.log(d - 3) for d in Ds], [math.log(table[d]) for d in Ds])), "ring_map_branches.csv"

    with open(os.path.join(HERE, "ring_resonance_periods.csv"), encoding="utf-8") as h:
        count = {(int(r["solution"]), float(r["D"])): float(r["n_mean_hamiltonian"]) for r in csv.DictReader(h)}       # librations of the averaged ring
    rows = []
    for D in DS:
        for ray in RAYS:
            prev = None
            for k in (1, 2, 3, 4):
                turns, source = turns_of(k, ray, D)
                if turns is None:
                    continue
                L = 0.0 if k == 1 else at(waits[k], D)
                w = at({d: v for (j, d), (_, v, _) in cone.items() if j == k}, D)
                half = at({d: v for (j, d), (_, _, v) in cone.items() if j == k}, D)
                slope = "" if prev is None or prev[0] != k - 1 else (turns - prev[1]) / (L - prev[2])
                n = count.get((k, D), math.nan)
                slope_n = "" if slope == "" or math.isnan(n - prev[3]) else (n - prev[3]) / (L - prev[2])
                rows.append([D, ray, k, turns, source, w, half, L, turns / half, slope, "" if math.isnan(n) else n, slope_n])
                prev = (k, turns, L, n)
    fits = {}
    for D in DS:
        for ray in RAYS:
            got = [r for r in rows if r[0] == D and r[1] == ray]
            if len(got) >= 3:
                c = R.la.polyfit(np.array([r[7] for r in got]), np.array([r[3] for r in got]), 1)
                rate, const = float(c[0]), float(c[1])
                miss = max(abs(rate * r[7] + const - r[3]) for r in got)
                fits[(D, ray)] = (rate, const, miss)
                print(f"  D {D:g} {ray}: turns = {rate:.3f} x wait + {const:.3f}, largest miss {miss:.3f} turns over {len(got)} solutions", flush=True)
    rows = [r + list(fits.get((r[0], r[1]), ("", "", ""))) for r in rows]
    write(KW["out"], ["D", "ray", "solution", "turns", "turns_from", "half_echo", "half_echo_on_cone", "wait_on_cone", "turns_per_ln_r", "slope_from_solution_below",
                      "librations_averaged_ring", "libration_slope_from_solution_below",
                      "fit_rate", "fit_constant", "fit_largest_miss"], rows)
    for D in DS:
        for ray in RAYS:
            s = [r[9] for r in rows if r[0] == D and r[1] == ray and r[9] != ""]
            if len(s) > 1:
                print(f"  D {D:g} {ray}: slopes " + " ".join(f"{v:.3f}" for v in s) + f"; spread {100 * (max(s) - min(s)) / np.mean(s):.0f} %", flush=True)
        s = [r[11] for r in rows if r[0] == D and r[1] == RAYS[0] and r[11] != ""]
        if s:
            print(f"  D {D:g} librations per unit wait: " + " ".join(f"{v:.3f}" for v in s), flush=True)


if __name__ == "__main__":
    {"derive": cmd_derive, "rings": cmd_rings, "turns": cmd_turns}[sys.argv[1]]()
    print("FAILED: " + ", ".join(BAD) if BAD else "all checks passed", flush=True)
    sys.exit(1 if BAD else 0)
