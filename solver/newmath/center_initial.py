#!/usr/bin/env python3
"""The time between two reversals as an initial value problem: from the field on one light ray to the course of the center (notes/CENTER_INITIAL.md, #1326).

T is the proper time left at the center, tau = -ln T, F = sqrt2 |dphi/dtau| there, n = D - 2, h half a period. The share is the time since the last reversal
over h. l = (d omega/dT)^(-1/2) at a reversal, omega = sqrt2 |dphi/dT|: the core's own unit of length and time. The evolution is that of center_flow.py.

  rays  --from=DIR [--write]      the fields on outgoing light rays, from center_exact.py and its courses in DIR: the starts of `evolve`, the two rays
                                  around a reversal, the core's mass, and how much of the incoming wave comes straight from the start
  evolve [--mutate=dimension|wave]   F from one ray at 15 % of the rest until 60 %; the bars are 3 % and the straight line in artanh(1/F)
  grow                            how much a small change of the ingoing wave at 15 % moves F later
  pair  --from=DIR                the linear wave outside an edge, with F' = (w+ - W)/W1 at the edge. Exits 1: it misses its bar
  join  --from=DIR                the arriving course, with Kol's reversal and nothing else beyond it. Exits 1: the center does not turn
                                  Then the field of one solution inside and of another outside, in units of l
  plot  [--check]                 center_initial.svg and center_initial_rays.svg

The numbers go to center_initial.csv. Float64, one core; each command takes at most some minutes."""
import csv
import math
import os
import sys

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline, make_interp_spline
from scipy.optimize import brentq, least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
CSV, RAYS, SVG, SVG2 = (os.path.join(HERE, "center_initial" + v) for v in (".csv", "_rays.csv", ".svg", "_rays.svg"))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT, FROM = KW.get("mutate"), os.path.expanduser(KW.get("from", HERE))
FIELDS, TABLES = ["table", "D", "solution", "at", "name", "value"], ("evolve", "curve", "grow", "course", "ray", "mass", "thrown", "edge", "pair", "pair curve", "join", "swap")
START, END, BAR = 0.15, 0.60, 0.03
CASES = [(4.0, 3), (4.0, 4), (4.0, 5), (4.0, 6), (5.0, 5), (5.0, 6)]


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


def rows_of(table):
    return [r for r in csv.DictReader(open(CSV)) if r["table"] == table]


def save(new):
    """replace the tables named in new = {table: rows}"""
    if MUT:
        return
    old = [r for r in csv.DictReader(open(CSV)) if r["table"] not in new] if os.path.exists(CSV) else []
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(old + [dict(zip(FIELDS, (t,) + r)) for t, R in new.items() for r in R], key=lambda r: TABLES.index(r["table"])))


def near(*names):
    """modules of this folder, which read the command line when they are loaded"""
    keep, sys.argv = sys.argv, sys.argv[:1]
    sys.path[:0] = [HERE]
    out = [__import__(v) for v in names]
    sys.argv = keep
    return out


class Course:
    """the field at the center; times since the reversal t = tau - tau_reversal"""

    def __init__(o, D, k):
        path = os.path.join(HERE, "solution_harmonics.csv") if D == 4 else os.path.join(FROM, "center_exact_course.csv")
        if not os.path.exists(path):
            sys.exit(f"{path} is missing: give its folder with --from=")
        R = [r for r in csv.DictReader(v for v in open(path) if v[0] != "#") if r["solution"] == str(k) and (r["function"] == "center" if D == 4 else float(r["D"]) == D)]
        o.D, o.k, o.n, o.h = D, k, D - 2, float(R[0]["period"]) / 2
        o.m, a, b = np.array([(int(r["n"]), float(r["cos_part"]), float(r["sin_part"])) for r in R]).T
        o.c, o.wave = a - 1j * b, (a, b)
        g = np.linspace(0, o.h, 4001)
        o.up, o.tr = 1, 0.0
        v = o.F(g)
        j = np.where(np.diff(np.sign(v)) != 0)[0][0]
        o.tr = brentq(lambda t: o.F(t), g[j], g[j + 1], xtol=1e-14)
        o.up = np.sign(o.F(o.h / 2))
        o.L = math.sqrt(o.F(0.0, 1))                                  # time left at the reversal over l

    def field(o, t, order=0):
        w = np.pi / o.h
        v = o.up * math.sqrt(2) * ((np.exp(1j * w * np.outer(np.atleast_1d(t) + o.tr, o.m)) * (1j * w * o.m) ** order) @ o.c).real
        return v if np.ndim(t) else float(v[0])

    def F(o, t, order=0):
        return o.field(t, order + 1)

    def omega(o, x):
        """omega l at the time x l after the reversal"""
        return o.F(-np.log(1 - np.asarray(x) / o.L)) / (o.L - x)

    def beta(o, x):
        """rate at which the core's size 1/omega shrinks"""
        t = -np.log(1 - np.asarray(x) / o.L)
        return (1 + o.F(t, 1) / o.F(t)) / o.F(t)


class Solved(Course):
    """with the field around the center, integrated outward by center_exact.py"""

    def __init__(o, D, k):
        Course.__init__(o, D, k)
        sys.path[:0] = [HERE, FROM]
        try:
            ce, = near("center_exact")
        except ImportError:
            sys.exit("center_exact.py is missing: give its folder with --from=")
        N = min(v for q in range(4, 14) for v in (2**q, 3 * 2 ** (q - 1), 5 * 2 ** (q - 2)) if v >= 2.6 * o.m[-1])
        t = np.outer(2 * np.pi * np.arange(N) / N, o.m)
        o.f = ce.Field(o.n, 2 * o.h, np.cos(t) @ o.wave[0] + np.sin(t) @ o.wave[1], top=2.6 * o.h, far=100.0, out=0.02, tol=1e-12)   # the last layer is the light cone
        o.q, o.norm = np.arange(N // 2), np.where(np.arange(N // 2) > 0, 2, 1) / N

    def read(o, s, j, V):
        E = np.exp(2j * np.pi / o.f.P * s * o.q)
        return [float((E @ (np.fft.rfft(v[j])[:-1] * o.norm)).real) for v in V]

    def point(o, s, j):
        """field, its s-derivative, ln r, w+, w-, y and d(field)/dk, d(ln r)/ds, d(ln r)/dk at layer j"""
        f = o.f
        sg, ss, sk, l, ls, lk, y = o.read(s, j, (*f.sig, f.l[0] + f.s, f.l[1], f.l[2], f.y[0]))
        k = f.k[j]
        return o.up * sg, o.up * ss, l - s + o.tr, o.up * (sk + ss / 2) / (lk + ls / 2), o.up * (ss / 2 - sk) / (lk - ls / 2), y, o.up * sk, k

    def ray(o, t):
        """rows k, ln(r/T), field less that of the center, w+, w-, 2m/r^(n-1) on the outgoing ray that leaves the center at t. Light from k arrives at t + k"""
        mid, out = o.field(t), []
        for j, k in enumerate(o.f.k[:-1]):
            sg, _, lr, a, b, y, _, _ = o.point(o.tr + t + k / 2, j)
            out.append((k, lr + t, sg - mid, a, b, y / (o.n - 1 + y)))
        return np.array(out).T

    def cone(o, t):
        """ln(r/T) and 2m/r^(n-1) where the outgoing ray that leaves the center at t meets the light cone"""
        _, _, lr, _, _, y, _, k = o.point(o.tr + t + o.f.k[-1] / 2, len(o.f.k) - 1)
        return lr + t, y / (o.n - 1 + y)

    def surface(o, t):
        """rows k, ln(r/T), w+, w-, y, arrival on the surface of the field that the center has at t; only points whose light arrives before 0.98 of the rest"""
        want, s, prev, slope, out = o.field(t), o.tr + t, 0.0, 0.0, []
        for j, k in enumerate(o.f.k[:-1]):
            s, prev = s - slope * (k - prev), k
            for _ in range(12):
                sg, ss = o.read(s, j, o.f.sig[:2])
                step = (o.up * sg - want) / (o.up * ss)
                s -= step
                if abs(step) < 1e-13:
                    break
            _, ss, lr, a, b, y, sk, _ = o.point(s, j)
            slope = sk / ss
            out.append((k, lr + t, a, b, y, s - o.tr + k / 2))
            if out[-1][-1] > 0.98 * o.h:
                break
        return np.array(out).T


# one ray, evolved with the whole field equations

def start(n, z, sg, q):
    """H(r) and the outer end from field and q = w+ at ln r = z, in units of the time left"""
    v = (sg + 2 / n * q) / np.exp(z) / math.sqrt(2)
    sp, c = make_interp_spline(z, v, k=7), np.polyfit(np.exp(z[:6]), v[:6], 3)

    def H(r):
        r = np.asarray(r, float)
        return np.where(r > math.exp(z[0]), sp(np.log(np.maximum(r, math.exp(z[0])))), np.polyval(c, r)) * r
    return H, math.exp(z[-1])


def follow(n, H, R, t, N=20):
    """ends how, tau since the start, F"""
    ev = near("center_flow")[0].Evolution(n, H, R, N=N, rtol=1e-12)
    with np.errstate(all="ignore"):
        end = ev.run(1 - math.exp(-t))
    a = np.array(ev.rec)
    T = 1 - a[:, 0]
    return end, -np.log(T), -a[:, 1] * T


def stored(D, k):
    return np.array([[float(r[v]) for v in ("z", "field", "q")] for r in csv.DictReader(open(RAYS)) if (float(r["D"]), int(r["solution"])) == (D, k)]).T


def line(o, a, b):
    """the straight line in artanh(1/F) through the shares a and b"""
    u, v = (math.atanh(1 / o.F(x * o.h)) for x in (a, b))
    return lambda x: 1 / np.tanh(u + (v - u) * (np.asarray(x) - a) / (b - a))


def leaves(x, F, o):
    """share at which F is off by 3 %, and the largest miss until the end"""
    e = np.abs(F / o.F(x * o.h) - 1)
    bad = np.where(e > BAR)[0]
    return (float(x[bad[0]]) if len(bad) else None), float(e.max())


def alone(o, z, q, kind):
    """w+ of a steady core at ln(r/T) = z with the exact next reversal, without the free wave; kind: the core's rate is F, or that of its shrinking"""
    flip, = near("center_flip")
    F = o.F(START * o.h)
    rate = F if kind == "F" else F / (1 + o.F(START * o.h, 1) / F)
    tab = flip.core_table(o.n, rate, z[-1] + math.log(F) + 3)
    w = lambda p: -tab(z + math.log(F)) - 1 - flip.reversal_q(o.n, z - p)  # noqa: E731
    return w(min((least_squares(lambda p: (w(p[0]) - q)[z > -3], [s]) for s in (1.0, 2.5, 4.0, 5.5)), key=lambda r: r.cost).x[0])


def evolve():
    from scipy.integrate import cumulative_simpson
    ok, rows, curve = True, [], []
    for D, k in CASES:
        o = Course(D, k)
        z, sg, q = stored(D, k)
        n = o.n + (0.01 if MUT == "dimension" else 0)
        fine = np.linspace(z[0], z[-1], 4001)

        def begin(kind):
            w = alone(o, fine, make_interp_spline(z, q, k=5)(fine), kind)
            return start(n, fine, np.r_[0, cumulative_simpson(w, x=fine)] + w[0], w)
        runs = {"whole field": begin("F") if MUT == "wave" else start(n, z, sg, q), "no wave, core rate F": begin("F"), "no wave, core rate 1/beta": begin("shrink")}
        res = {}
        for name, (H, R) in runs.items():
            end, t, F = follow(n, H, R, (END - START) * o.h)
            res[name] = START + t / o.h, F
        x = np.linspace(START, END, 400)
        res["straight line"] = x, line(o, START, START + 0.05)(x)
        for name, (x, F) in res.items():
            at, worst = leaves(x, F, o)
            rows += [(D, k, name, "3 % off at", "" if at is None else f"{at:.3f}"), (D, k, name, "largest miss", f"{worst:.2e}")]
            if D == 4 and k in (4, 6) and name != "no wave, core rate F":
                curve += [(D, k, name, f"{u:.4f}", f"{np.interp(u, x, F):.5f}") for u in np.linspace(START, END, 46) if u <= x[-1] + 1e-9]
        worst = {name: leaves(*v, o)[1] for name, v in res.items()}
        off = {name: leaves(*v, o)[0] for name, v in res.items()}
        ok &= verdict(worst["whole field"] < min(BAR, worst["straight line"]), f"D {D:g} solution {k}: F from one ray within {worst['whole field']:.1e} until 60 %, straight line {worst['straight line']:.3f}")
        if not MUT:
            ok &= verdict(all(off[v] and off[v] < 0.45 for v in off if v[0] == "n"), "   without the free wave 3 % off at " + " and ".join(f"{off[v]:.3f}" for v in off if v[0] == "n"))
    save({"evolve": rows, "curve": curve})
    return ok


def grow():
    """bumps of w+ of width 0.25 in ln r on the ray at 15 %"""
    from scipy.special import erf
    w, rows, ok, worst = 0.25, [], True, {}
    for D, k in CASES:
        o = Course(D, k)
        H, R = start(o.n, *stored(D, k))
        xs, eps = np.linspace(0.17, END, 44), 1e-9 if k == 6 and D == 4 else 1e-8 if k > 4 else 1e-7

        def course(H):
            _, t, F = follow(o.n, H, R, 0.47 * o.h)
            i = np.r_[True, np.diff(t) > 1e-9]
            return CubicSpline(t[i], np.log(F[i]))((xs - START) * o.h) if t[-1] > 0.45 * o.h - 1e-6 else np.full(44, np.nan)
        base, at, A = course(H), np.arange(-3.5, 1.1, 0.25), []
        for c in at:
            def bump(r, c=c):
                x = np.log(np.maximum(r, 1e-300)) - c
                return H(r) + eps * (w * math.sqrt(math.pi / 2) * (1 + erf(x / w / math.sqrt(2))) + 2 / o.n * np.exp(-x**2 / 2 / w**2)) / math.sqrt(2)
            A.append((course(bump) - base) / eps)
        A = np.array(A).T
        use = np.isfinite(A).all(0)
        ok &= use.sum() > 12
        M = w * math.sqrt(math.pi) * np.exp(-((at[use, None] - at[None, use]) ** 2) / 4 / w**2)
        B = np.linalg.solve(np.linalg.cholesky(M + 1e-9 * np.eye(use.sum())), A[:, use].T).T
        size, sv = np.linalg.norm(B, axis=1), np.linalg.svd(B / math.sqrt(len(xs)))[1]
        worst[D, k] = size[-1]
        rate = {m: math.log(size[np.argmin(abs(xs - m - 0.05))] / size[np.argmin(abs(xs - m + 0.05))]) / 0.1 / o.h * (0.1 / (xs[np.argmin(abs(xs - m - 0.05))] - xs[np.argmin(abs(xs - m + 0.05))])) for m in (0.45, 0.55)}
        rows += [(D, k, f"{x:.3f}", "growth", f"{v:.3e}") for x, v in zip(xs, size)] + [(D, k, "", f"singular value {i + 1}", f"{v:.3e}") for i, v in enumerate(sv[:4])]
        text = []
        for m in rate:
            F, n = o.F(m * o.h), o.n
            edge, tail = n / 2 + math.sqrt((2 * n - n * n / 4) * (F * F - 1)), 2 * math.sqrt(D - 1) * F - 2
            rows += [(D, k, m, nm, f"{v:.3f}") for nm, v in (("rate", rate[m]), ("edge of the core's spectrum", edge), ("rate of the next reversal's tail", tail))]
            text.append(f"{rate[m]:.2f} at {m} (edge {edge:.2f}, tail {tail:.2f})")
        print(f"D {D:g} solution {k}: a change of w+ grows {size[-1]:.1e} times until 60 %; singular values {sv[0]:.1e}, {sv[1]:.1e}; rate " + ", ".join(text))
    ok = verdict(ok and worst[4.0, 3] < worst[4.0, 4] / 3 and worst[4.0, 4] < worst[4.0, 5] / 3, "each further solution at D 4 is at least three times more sensitive")
    save({"grow": rows})
    return ok


def rays():
    ce_rows, course, ray, mass, thrown = [], [], [], [], []
    S = {}
    for D, k in CASES:
        o = S[D, k] = Solved(D, k)
        r = o.ray(START * o.h)
        r = r[:, r[0] < 1.1 * (1 - START) * o.h]
        ce_rows += [(f"{D:g}", k, *(f"{v:.13e}" for v in row)) for row in zip(r[1], r[2], r[3])]
    four = {k: S[4.0, k] for k in (3, 4, 5, 6)}
    if "write" in KW:
        with open(RAYS, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["D", "solution", "z", "field", "q"])
            w.writerows(ce_rows)
    for k, o in four.items():
        for x in np.r_[-12:0:0.25, 0.1, 0.25:5.9:0.25]:
            if abs(x) > 1e-9:
                course += [(4, k, f"{x:g}", "omega l", f"{abs(o.omega(x)):.5f}"), (4, k, f"{x:g}", "beta", f"{o.beta(x):.5f}")]
        course += [(4, k, "", "time left at the reversal over l", f"{o.L:.5f}"), (4, k, "", "h", f"{o.h:.6f}")]
    x45 = -(math.exp(0.45) - 1) * four[4].L
    G = {}
    for name, when, unit in (("0.45 before, r/T", lambda o: -0.45, lambda o, t: 1.0), ("3.75 l before, r/l", lambda o: -math.log(1 - x45 / o.L), lambda o, t: o.L * math.exp(-t)),
                             ("at the reversal, r/T", lambda o: 0.0, lambda o, t: 1.0), ("at the reversal, r/l", lambda o: 0.0, lambda o, t: o.L), ("2 l after, r/l", lambda o: -math.log(1 - 2 / o.L), lambda o, t: o.L * math.exp(-t))):
        for k, o in four.items():
            t = when(o)
            r = o.ray(t)
            z = r[1] + math.log(unit(o, t))
            far = o.cone(t)[0] + math.log(unit(o, t))
            ray.append((4, k, name, "ln r of the cone", f"{far:.4f}"))
            sp = [make_interp_spline(z, v, k=5) for v in (r[5], r[2], r[3], -r[4])]
            g = np.arange(-3, z[-1], 0.1)
            G[name, k] = {round(float(a), 1): [float(s(a)) for s in sp] for a in g}
            for a in g:
                ray += [(4, k, name + f" = e^{a:.1f}", nm, f"{float(s(a)):.5f}") for nm, s in zip(("2m/r", "field less center", "rate outward", "rate inward"), sp)]
            if "/l" in name and "before" not in name:
                i = np.argmax(r[5] >= 0.5)
                edge = brentq(lambda v: float(sp[0](v)) - 0.5, z[i - 1], z[i])
                m = lambda v: math.exp(v) * float(sp[0](v)) / 2  # noqa: E731
                vals = (("radius where 2m/r = 1/2", math.exp(edge)), ("mass inside it", m(edge)), ("mass within r = l", m(0.0)), ("mass within 2 l", m(math.log(2))), ("mass inside the light cone", math.exp(far) * o.cone(t)[1] / 2))
                mass += [(4, k, name, nm, f"{v:.5g}") for nm, v in vals]
                print(f"solution {k}, {name[:-5]}: " + ", ".join(f"{nm} {v:.4g}" for nm, v in vals))
    ok = True
    for name in ("0.45 before, r/T", "3.75 l before, r/l", "at the reversal, r/T", "at the reversal, r/l"):
        q = []
        for a in [v for v in G[name, 3] if v >= -2]:
            V = np.array([G[name, k][a] for k in four if a in G[name, k]])
            q.append((a, *np.ptp(V, axis=0)))
        q = np.array(q)
        i = np.argmax(q[:, [1, 3]], axis=0)
        print(f"{name}: largest spread of solutions 3 to 6 in 2m/r {q[i[0], 1]:.4f} at ln r = {q[i[0], 0]:.1f}, in the outward rate {q[i[1], 3]:.4f} at {q[i[1], 0]:.1f}; beyond ln r = 2: {q[q[:, 0] >= 2, 1].max():.4f}, {q[q[:, 0] >= 2, 3].max():.4f}")
        ray += [(4, "3 to 6", name, nm, f"{v:.4f}") for nm, v in (("largest spread of 2m/r", q[i[0], 1]), ("there ln r", q[i[0], 0]), ("largest spread of the outward rate", q[i[1], 3]), ("there ln r ", q[i[1], 0]))]
        if name == "at the reversal, r/l":
            ok &= verdict(q[:, [1, 3]].max() < 0.02, "at the reversal and in units of l the four fields agree within 0.02 out to the light cone")
    for k in (4, 6):
        o = four[k]
        S0 = o.surface(START * o.h)
        for x in (0.17, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5):
            E = o.surface(x * o.h)
            at = lambda c: float(make_interp_spline(E[1], E[c], k=3)(0.6))  # noqa: E731, B023
            if not E[1][-1] > 0.6 or at(5) > S0[5][-1]:
                sys.exit(f"the surface at {x} ends too early")
            first = float(np.interp(at(5), S0[5], S0[2])) - 1
            thrown += [(4, k, x, "w+ less 1 at r = 1.8 T", f"{at(2) - 1:.5f}"), (4, k, x, "straight from the start", f"{first:.5f}")]
        print(f"solution {k}: straight from the start, over the incoming wave at r = 1.8 T: " + ", ".join(f"{float(b[4]) / float(a[4]):+.2f} at {a[2]}" for a, b in zip(thrown[-16::2], thrown[-15::2])))
    save({"course": course, "ray": ray, "mass": mass, "thrown": thrown})
    return ok


# the pair: an edge relation and the linear wave outside

def response(n, Fs, lams, Z, z0=-7.0):
    """w+, w-, E = ln(1 + y/(n-1)) at z = Z and their change when F changes by e^(lam tau), for all F and lam"""
    F, lam = (v.ravel() for v in np.meshgrid(Fs, lams, indexing="ij"))
    e, one = math.exp(z0), np.ones(F.size)

    def f(_, Y):
        a, b, E, da, db, dE = Y.reshape(6, -1)
        y, dy = (n - 1) * np.expm1(E), (n - 1) * np.exp(E) * dE
        P, Q, dP, dQ = (a + b) / 2, (a - b) / 2, (da + db) / 2, (da - db) / 2
        az, bz = ((y - 1) * P + (y + n - 1) * Q) / (b / F - 1), ((y + n - 1) * Q - (y - 1) * P) / (a / F + 1)
        d1, d2 = dy * (P + Q) + (y - 1) * dP + (y + n - 1) * dQ, dy * (Q - P) + (y + n - 1) * dQ - (y - 1) * dP
        return np.concatenate([az, bz, a * b - y, (d1 - db / F * az + b / F**2 * az - lam * b / F * da) / (b / F - 1),
                               (d2 - da / F * bz + a / F**2 * bz - lam * a / F * db) / (a / F + 1), da * b + a * db - dy])
    Y = solve_ivp(f, (z0, Z), np.concatenate([F * e, F * e, F * F * e * e / (n + 1), e * one, e * one, 2 * F * e * e / (n + 1)]), method="DOP853", rtol=1e-10, atol=1e-13)
    return Y.y[:, -1].reshape(6, len(Fs), len(lams))


def edge(n, Z):
    """spline in F of w+, w-, E at z = Z: value, and its first three coefficients in F, F', F''"""
    Fs, e = np.r_[np.arange(1.06, 2.0, 0.04), np.arange(2.0, 6.3, 0.2)], 0.02
    Y, rows = response(n, Fs, e * np.arange(-2, 3), Z), []
    for i in range(3):
        g = Y[i + 3].T
        rows += [Y[i][:, 2], g[2], (-g[4] + 8 * g[3] - 8 * g[1] + g[0]) / 12 / e, (-g[4] + 16 * g[3] - 30 * g[2] + 16 * g[1] - g[0]) / 24 / e**2]
    return CubicSpline(Fs, np.array(rows).T)


def outside(o, S, Z, linear, wave, N):
    """shares and F; the field on the surface S outside z = Z, the edge relation inside"""
    n, (x, _, D), C = o.n, near("center_flow")[0].cheb(N), edge(o.n, Z)
    end = S[1][-1]
    g = Z + (end - Z) * (x + 1) / 2
    F0 = o.F(START * o.h)
    if wave:
        a, b, y = (make_interp_spline(S[1], v, k=5)(g) for v in S[2:5])
        E = np.log1p(y / (n - 1))
    else:
        a, b, E = np.array([response(n, [F0], [0.0], v)[:3, 0, 0] for v in g]).T
    E = E - (math.log(n / (n - 1)) if linear else 0)

    def rhs(_, Y):
        a, b, E, (F, tau, Lo) = Y[:N], Y[N:2 * N].copy(), Y[2 * N:3 * N].copy(), Y[3 * N:]
        c = C(F)
        dF = (a[0] - c[0]) / c[2]
        b[0], E[0] = c[4] + c[6] * dF, c[8] + c[10] * dF - (math.log(n / (n - 1)) if linear else 0)
        out = -1.0 if linear else -1 / b[-1]
        J, move = 2 / (Lo - Z + tau), (-1 / F) * (1 - x) / 2 + out * (1 + x) / 2
        az, bz, Ez, P, Q, y = J * (D @ a), J * (D @ b), J * (D @ E), (a + b) / 2, (a - b) / 2, (n - 1) * np.expm1(E)
        if linear:
            da, db = az + n * E + n * Q, -bz + n * Q - n * E
        else:
            da, db = (az + (y - 1) * P + (y + n - 1) * Q) / b, (-bz + (y + n - 1) * Q - (y - 1) * P) / a
        da, db, dE = da + move * az, db + move * bz, 2 * Q + move * Ez
        db[0] = dE[0] = 0
        return np.r_[da, db, dE, dF / F, 1 / F, out]
    stops = [lambda s, Y: Y[3 * N + 1] - (END - START) * o.h, lambda s, Y: Y[3 * N] - 1.08, lambda s, Y: Y[3 * N] - 5.9]
    for s in stops:
        s.terminal = True
    Y = solve_ivp(rhs, (0, 40), np.r_[a, b, E, F0, 0.0, end], method="RK45", rtol=1e-7, atol=1e-9, events=stops).y
    return START + Y[3 * N + 1] / o.h, Y[3 * N]


def pair():
    rows, table, ok = [], [], True
    for Z in (0.0, 0.3, 0.6, 1.0, 1.4, 1.8):
        C = edge(2.0, Z)
        for F in (1.4, 1.6, 2.0, 2.5):
            table += [(4, "", f"ln(r/T) {Z:g}, F {F:g}", nm, f"{v:.5f}") for nm, v in zip(("W", "W_F", "W1", "W2"), C(F)[:4])]
    zero = {F: brentq(lambda z: float(edge(2.0, z)(F)[2]), 0.7, 1.4) for F in (1.6, 2.0, 2.5)}
    print("D 4: W1 = 0 at r/T = " + ", ".join(f"{math.exp(z):.2f} for F = {F}" for F, z in zero.items()))
    table += [(4, "", f"F {F:g}", "W1 = 0 at r/T", f"{math.exp(z):.3f}") for F, z in zero.items()]
    for D, k in CASES:
        o = Solved(D, k)
        S = o.surface(START * o.h)
        for Z in (0.3, 0.6):
            for name, linear, wave in (("linear wave", True, True), ("whole equations outside", False, True), ("linear, no free wave", True, False)):
                at = []
                for N in (28, 40):
                    x, F = outside(o, S, Z, linear, wave, N)
                    at.append(leaves(x, F, o)[0])
                if (D, k, Z, name) == (4.0, 4, 0.6, "linear wave"):
                    curve = [(4, 4, f"{u:.2f}", "F", f"{np.interp(u, x, F):.5f}") for u in np.arange(START, x[-1], 0.01)]
                ok &= at[1] is None
                rows += [(D, k, f"{name}, edge ln(r/T) = {Z:g}", "3 % off at", f"{at[1]:.3f}"), (D, k, f"{name}, edge ln(r/T) = {Z:g}", "the same, 28 points", f"{at[0]:.3f}")]
                print(f"D {D:g} solution {k} edge {Z}: {name}: 3 % off at {at[1]:.3f} ({at[0]:.3f} with 28 points)")
    save({"pair": rows, "edge": table, "pair curve": curve})
    return verdict(ok, "the pair gives F within 3 % until 60 %")


def join():
    """start early in the rest before; light that arrives before the reversal is solved, beyond it a steady core's tail and Kol's reversal"""
    flip, flow = near("center_flip", "center_flow")
    rows, ok = [], True
    for k, shares in ((3, (0.15, 0.3, 0.45, 0.6)), (4, (0.3, 0.45, 0.6, 0.7))):
        o = Solved(4.0, k)
        for share in shares:
            t = (share - 1) * o.h
            r = o.ray(t)
            z, q, F = r[1], -r[3], -o.F(t)
            edge_ = float(np.interp(-t, r[0], z))
            beyond, best = z > edge_, None
            for rate in (F, F / (1 + o.F(t, 1) / o.F(t))):
                tab = flip.core_table(o.n, rate, z[-1] + math.log(F) + 3)
                w = lambda p: -tab(z + math.log(F)) - 1 - flip.reversal_q(o.n, z - p)  # noqa: E731, B023
                f = min((least_squares(lambda p: (w(p[0]) - q)[beyond], [edge_ + s]) for s in (0.5, 1.5, 3.0)), key=lambda v: v.cost)  # noqa: B023
                best = (f.cost, w(f.x[0])) if best is None or f.cost < best[0] else best
            miss = float(np.sqrt(np.mean((best[1] - q)[beyond] ** 2)))
            on = (1 + np.tanh((z - edge_) / 0.1)) / 2
            ends = {}
            for name, v in (("solved", q), ("joined", q * (1 - on) + best[1] * on)):
                I = make_interp_spline(z, v, k=5).antiderivative()
                H, R = start(o.n, z, I(z) - I(z[0]) + v[0], v)
                end, tau, rate = follow(o.n, H, R, 0.5 - t)
                i = np.where(np.diff(np.sign(rate)) != 0)[0]
                ends[name] = f"reversal {tau[i[0]] + t:+.4f} late" if len(i) else f"{end}, no reversal, {-tau[-1] - t:.2f} before it"
            ok &= "no" not in ends["joined"].split()
            rows += [(4, k, share, "rms of the field left out", f"{miss:.5f}"), (4, k, share, "solved ray", ends["solved"]), (4, k, share, "joined ray", ends["joined"])]
            print(f"solution {k} from {share:g} of the rest before: left out {miss:.4f} (rms of the rate); solved ray: {ends['solved']}; joined: {ends['joined']}")
    swap, S = [], {k: Solved(4.0, k) for k in (3, 4, 6)}
    for before in (1.5, 3.75):
        for k in (3, 4):
            r, far = ({v: (S[v].ray(t), t) for v, t in ((v, -math.log(1 + before / S[v].L)) for v in (k, 6))}[v] for v in (k, 6))
            (r, t), (far, t6) = r, far
            z, z6 = r[1] - t + math.log(S[k].L), far[1] - t6 + math.log(S[6].L)
            g = np.linspace(max(z[0], z6[0]), min(z[-1], z6[-1]), 6001)
            a, b = -make_interp_spline(z, r[3], k=5)(g), -make_interp_spline(z6, far[3], k=5)(g)
            on = (1 + np.tanh((g - float(np.interp(-t, r[0], z))) / 0.1)) / 2
            v, g = a * (1 - on) + b * on, g - math.log(S[k].L + before)          # in units of the time left in solution k
            I = make_interp_spline(g, v, k=5).antiderivative()
            _, tau, F = follow(2, *start(2, g, I(g) - I(g[0]) + v[0], v), 0.42 - t)
            x = (S[k].L + before) * (1 - np.exp(-tau)) - before
            w = make_interp_spline(x, -F / (S[k].L + before) * np.exp(tau), k=3)
            x0 = brentq(w, -0.3, 0.3)
            l = 1 / math.sqrt(w.derivative()(x0))
            got = [float(w(x0 + u * l)) * l for u in (1.0, 1.5, 2.0)]
            swap += [(4, k, f"6 outside from {before:g} l before, x {u:g} l", nm, f"{val:.4f}") for u, val in zip((1.0, 1.5, 2.0), got) for nm, val in (("omega l", val), ("own", S[k].omega(u)), ("solution 6", S[6].omega(u)))]
            print(f"solution {k} inside, 6 outside, from {before:g} l before: omega l at 1, 1.5, 2 l " + ", ".join(f"{val:.3f}" for val in got) + "; own " + ", ".join(f"{S[k].omega(u):.3f}" for u in (1.0, 1.5, 2.0)) + "; solution 6 " + ", ".join(f"{S[6].omega(u):.3f}" for u in (1.0, 1.5, 2.0)))
    save({"join": rows, "swap": swap})
    return verdict(ok, "the arriving course and Kol's reversal alone turn the center")



def plot():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
    import data_graphs as G
    import solution_colors
    color = solution_colors.ramp([1, 2, 3, 4, 5, 6])

    def curve(svg, X, Y, pts, c, width=2.4, dash=""):
        svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="{width}"' + (f' stroke-dasharray="{dash}"' if dash else "") + ' points="' + " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in pts) + '"/>')

    def dots(svg, X, Y, pts, c, r=5):
        for a, b in pts:
            svg.add(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="{r}" fill="{c}" stroke="{G.SURFACE}"/>')

    def head(svg, x, y, title, *text):
        svg.text(x, y, title, size=15, fill=G.INK, weight="bold")
        for i, v in enumerate(text):
            svg.text(x, y + 20 + 16 * i, v, size=12)
    svg, w, h = G.Svg(1240), 500, 300
    # A: one course
    o = Course(4.0, 4)
    head(svg, 16, 24, "The field on one light ray gives the center's course",
         "Four dimensions, solution 4. Wide band: the solved rate F of the center. Blue dots: calculated from the", "field on one light ray at 0.15. Dashed: the same without the free wave on that ray. Purple: linear wave", "with a relation at the core's edge, which fails.")
    top = 108
    X, Y = G.axes(svg, 70, top, w, h, (0.1, 0.65), (1.2, 3.2), "time since the last reversal, share of the time to the next", "rate F of the center")
    xs = np.linspace(0.13, 0.63, 200)
    curve(svg, X, Y, [(x, o.F(x * o.h)) for x in xs], color[4], 10)
    C = {}
    for r in rows_of("curve"):
        if r["solution"] == "4":
            C.setdefault(r["at"], []).append((float(r["name"]), float(r["value"])))
    inside = lambda P: [p for p in P if 1.2 < p[1] < 3.2]  # noqa: E731
    curve(svg, X, Y, inside(C["no wave, core rate F"] if "no wave, core rate F" in C else C["no wave, core rate 1/beta"]), G.INK_SOFT, 2.4, "6 4")
    curve(svg, X, Y, inside([(float(r["at"]), float(r["value"])) for r in rows_of("pair curve")]), G.SERIES[6], 3)
    dots(svg, X, Y, C["whole field"][::4], G.SERIES[0], 5.5)
    # B: growth
    x1 = 714
    head(svg, x1 - 54, 24, "But a small change of that field grows, and more in each further solution", "Four dimensions. The change of F, in parts of F, over the change of the ingoing wave at 0.15", "that causes it. The change is the one that does the most.")
    Xa, Ya = G.Axis(0.37, 0.65, x1, x1 + w - 20), G.Axis(3.0, 1e6, top + h, top, log=True)
    for v in (0.4, 0.5, 0.6):
        svg.line(Xa(v), top, Xa(v), top + h, G.GRID)
        svg.text(Xa(v), top + h + 15, f"{v:g}", size=11, anchor="middle")
    for v, s in ((10, "10"), (100, "100"), (1e3, "1000"), (1e4, "10 000"), (1e5, "100 000"), (1e6, "10⁶")):
        svg.line(x1, Ya(v), x1 + w - 20, Ya(v), G.GRID)
        svg.text(x1 - 6, Ya(v) + 4, s, size=11, anchor="end")
    svg.text(x1 + w / 2 - 10, top + h + 34, "time since the last reversal, share of the time to the next", size=12, fill=G.INK, anchor="middle")
    for k in (3, 4, 5, 6):
        P = [(float(r["at"]), float(r["value"])) for r in rows_of("grow") if r["D"] == "4.0" and r["solution"] == str(k) and r["name"] == "growth"]
        P = [p for p in P if p[0] > 0.38]
        curve(svg, Xa, Ya, P, color[k], 3)
        svg.text(Xa(P[-1][0]) + 8, Ya(P[-1][1]) + 5, f"solution {k}", size=13, fill=color[k], weight="bold")
    # C: one course in own units
    top2 = top + h + 142
    head(svg, 16, top2 - 68, "In the core's own units every solution leaves the reversal on one course", "Four dimensions, solutions 3 to 6, from before a reversal until the next one. The unit l is set by the steepness of the reversal.",
         "Right: each leaves the common course as its own next reversal nears, solution 3 first. The marks show when that reversal comes.")
    X, Y = G.axes(svg, 70, top2, 1130, 250, (-6, 8.2), (0, 3), "time since the reversal at the center, in units of l", "rate of the field in time, times l", yfmt=lambda v: f"{v:g}")
    for k in (3, 4, 5, 6):
        o = Course(4.0, k)
        x = np.r_[np.linspace(-6, o.L - 1e-3, 1500)]
        v = np.abs(o.omega(x))
        i = np.argmax((v > 3) & (x > 3)) or len(x)
        curve(svg, X, Y, list(zip(x[:i], v[:i])), color[k], 3.2)
        svg.line(X(o.L * (1 - math.exp(-o.h))), top2 + 4, X(o.L * (1 - math.exp(-o.h))), top2 + 20, color[k], 3)
    for i, k in enumerate((3, 4, 5, 6)):
        svg.text(X(-5.6) + 90 * i, top2 + 22, f"solution {k}", size=13, fill=color[k], weight="bold")
    svg.text(X(6.95), top2 + 17, "next reversal", size=12)
    low = G.footnote(svg, ["center_initial.py plot; notes/CENTER_INITIAL.md", "nothing is fitted; the solved rate comes from solution_harmonics.csv"], None, [], top2 + 300)
    one = svg.finish(low)
    # the rays
    svg, w, h = G.Svg(1120), 460, 190
    names = (("3.75 l before, r/l", "Just before"), ("at the reversal, r/l", "At the reversal"))
    svg.text(16, 24, "Around a reversal the field is nearly the same in solutions 3 to 6, out to each one's light cone", size=16, fill=G.INK, weight="bold")
    svg.text(16, 44, "Four dimensions. Read along one light ray that leaves the center, distances in the core's own unit l. Left: 3.75 l before the center's reversal, 0.45 in −ln T for solution 4. Right: at it.", size=12)
    svg.text(16, 60, "Solution 3 is drawn widest and 6 thinnest, so that all can be seen. The ticks at the top mark each solution's light cone: this is where they differ.", size=12)
    for c, (name, _) in enumerate(names):
        for j, (what, label, lim) in enumerate((("2m/r", "strength of gravity, 2m/r", (0, 0.6)), ("field less center", "field less its value at the center", (-1, 8)), ("rate outward", "rate of the field along the ray", (-1, 1.4)))):
            x0, y0 = 76 + 540 * c, 92 + j * (h + 62)
            X, Y = G.axes(svg, x0, y0, w, h, (-3, 9), lim, "distance from the center, ln(r/l)", label, yfmt=lambda v: f"{v:g}")
            for k in (3, 4, 5, 6):
                P = [(float(r["at"].split("^")[1]), float(r["value"])) for r in rows_of("ray") if r["solution"] == str(k) and r["name"] == what and r["at"].startswith(name + " =")]
                curve(svg, X, Y, P, color[k], {3: 10, 4: 7, 5: 4.5, 6: 2}[k])
                cone = next(float(r["value"]) for r in rows_of("ray") if r["solution"] == str(k) and r["at"] == name and r["name"] == "ln r of the cone")
                svg.line(X(cone), y0, X(cone), y0 + 14, color[k], 3)
                if j == 0:
                    svg.text(X(cone), y0 - 5, str(k), size=12, fill=color[k], anchor="middle", weight="bold")
    low = G.footnote(svg, ["center_initial.py rays and plot; notes/CENTER_INITIAL.md"], None, [], 92 + 3 * (h + 62))
    two = svg.finish(low)
    if "check" in KW:
        return verdict(open(SVG, encoding="utf-8").read() == one and open(SVG2, encoding="utf-8").read() == two, "the pictures are those of the program")
    for path, text in ((SVG, one), (SVG2, two)):
        open(path, "w", encoding="utf-8").write(text)
    return True


if __name__ == "__main__":
    todo = {f.__name__: f for f in (rays, evolve, grow, pair, join, plot)}.get(sys.argv[1] if len(sys.argv) > 1 else "")
    sys.exit(not todo() if todo else __doc__)
