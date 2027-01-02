#!/usr/bin/env python3
"""reversal_family.py: is the rate on the past light cone a member of the exact family that holds Kol's reversal? (#1326; notes/REVERSAL_FAMILY.md)

The family (paper/reversal, Eq. (A1)): r^n = y^n y' e^(s theta), phi = -(theta + s ln y')/(sqrt 2 n), y'^2 = f(y) = y^2/(n+1) - 1/(n-1) - c/y^(n-1),
n = D - 2, s = sqrt(D - 1).  On the ingoing ray theta = chi, with p = y'/y and q = y''/y': g = sqrt 2 dphi/dln r = -(1 + s q)/(s + q + n p),
tau = -ln r = -ln y - ln f/(2n) - (s/n) int dy/sqrt f.  At c* = -2/((n-1)(n+1)) it is Kol's reversal; c = c* (1 + e) with e > 0 passes the static
solutions without resting.  One half period of a member runs from its least rate -G to the first later time where g = +G.

    reversal_family.py exact [--mutate=s]          the members against the field's own relations: Kol's limit and the symmetry at D = 4
    reversal_family.py planted [--mutate=s|back]   half periods made from known members come back through the fit
    reversal_family.py fit [--procs=6]             every state of solver/cauchy/data/cone_data.csv and cone_waves.csv at D = 4; writes reversal_family.csv
    reversal_family.py check [--mutate=swap]       the note's statements from the CSV
--mutate=s puts sqrt(D - 2) for sqrt(D - 1) in the family; --mutate=back runs the data's time the other way.  Exit 1 when a bar is missed."""
import csv
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import cumulative_simpson, quad
from scipy.optimize import brentq, minimize, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
TABLE = os.path.join(HERE, "reversal_family.csv")
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate", "")
NW = 481                          # points on the half period that is compared
NU = 12001                        # points of a member
E_LO, E_HI = -24.0, 8.0           # log10 e; below, f near y = 1 is lost in rounding


def strength(D):
    return math.sqrt(D - (2 if MUT == "s" else 1))


def member(e, D):
    """tau, g of the member c = c* (1 + e), tau increasing, y from near 0 to 1e4"""
    n, s = D - 2.0, strength(D)
    ac = 2.0 / ((n - 1) * (n + 1))                                       # -c*
    a = math.sqrt(ac * e) if ac * e < 0.25 else 0.5
    y_lo, y_hi = max(1e-7, 10.0 ** (-120.0 / max(n - 1, 1e-3))), 1e4
    u = np.linspace(math.asinh((y_lo - 1) / a), math.asinh((y_hi - 1) / a), NU)
    z = a * np.sinh(u)
    y, L = 1 + z, np.log1p(z)
    # f and f' written from y = 1, where their value and first term cancel
    f = (2 * z + z * z) / (n + 1) + ac * np.expm1((1 - n) * L) + ac * e * np.exp((1 - n) * L)
    df = 2 / (n + 1) * (z - np.expm1(-n * L)) - (n - 1) * ac * e * np.exp(-n * L)
    root = np.sqrt(f)
    chi = cumulative_simpson(a * np.cosh(u) / root, x=u, initial=0.0)
    p, q = root / y, df / (2 * root)
    g = -(1 + s * q) / (s + q + n * p)
    tau = -np.log(y) - np.log(f) / (2 * n) - s / n * chi
    return tau[::-1], g[::-1]


def shape(e, D):
    """(G, h, tau of the least rate, tau, g): h is nan where the member never reaches +G"""
    tau, g = member(e, D)
    i = int(np.argmin(g))
    G = -float(g[i])
    reach = np.nonzero(g[i:] >= G)[0]
    turn = np.nonzero(np.diff(g[i:]) < 0)[0]                             # where it stops rising
    top = i + int(turn[0]) if len(turn) else None
    if top is not None and abs(g[top] - G) < 1e-5 and (len(reach) == 0 or top <= i + int(reach[0])):
        h = float(tau[top]) - float(tau[i])                              # D = 4: it turns back at +G
    elif len(reach):
        j = i + int(reach[0])
        h = float(np.interp(G, g[j - 1:j + 1], tau[j - 1:j + 1])) - float(tau[i])
    else:
        h = float("nan")
    return G, h, float(tau[i]), tau, g


def window(m, h):
    """d(t), t on [0, h], from the least rate to the greatest, out of m = dphi/dln r at tau = k h/M, k < M, with m(tau + h) = -m(tau)"""
    M = len(m)
    F = np.fft.fft(m * np.exp(-1j * np.pi * np.arange(M) / M)) / M
    k = np.fft.fftfreq(M, 1.0 / M) + 0.5
    g = lambda t: math.sqrt(2) * (np.exp(2j * np.pi / h * np.outer(np.asarray(t, float), k)) @ F).real
    fine = h * np.arange(2048) / 1024
    vals = g(fine)
    i = int(np.argmin(vals))
    t0 = minimize_scalar(lambda t: g([t])[0], bounds=(fine[i] - h / 1024, fine[i] + h / 1024), method="bounded", options=dict(xatol=1e-11)).x
    t = np.linspace(0, h, NW)
    d = g(t0 + t)
    if MUT == "back":
        d = -d[::-1]
    return t, d


def miss_at(e, D, t, d, G):
    """the largest |g - member| over 2G, the time shift chosen to make it smallest, and that shift"""
    _, _, _, tau, g = shape(e, D)
    h = t[-1]
    z = int(np.argmin(g))
    z += int(np.nonzero(g[z:] > 0)[0][0])                                 # the member's zero: a long rest leaves its least rate nowhere in particular
    t0 = float(np.interp(0.0, g[z - 1:z + 1], tau[z - 1:z + 1])) - float(np.interp(0.0, d, t))
    wide = max(h, 2.0)

    def f(shift):
        return float(np.abs(d - np.interp(t + t0 + shift, tau, g)).max()) / (2 * G)
    shifts = np.linspace(-wide, wide, 401)
    vals = np.abs(d[None, :] - np.interp(t[None, :] + t0 + shifts[:, None], tau, g)).max(1) / (2 * G)
    i = int(np.argmin(vals))
    step = shifts[1] - shifts[0]
    r = minimize_scalar(f, bounds=(shifts[i] - step, shifts[i] + step), method="bounded", options=dict(xatol=1e-10))
    return (float(r.fun), float(r.x)) if r.fun < vals[i] else (float(vals[i]), float(shifts[i]))


def best_member(D, t, d, G):
    grid = np.arange(E_LO, E_HI + 0.1, 0.5)
    vals = [miss_at(10.0 ** x, D, t, d, G)[0] for x in grid]
    order = np.argsort(vals)[:3]
    found = []
    for i in order:
        r = minimize_scalar(lambda x: miss_at(10.0 ** x, D, t, d, G)[0], bounds=(max(grid[i] - 0.5, E_LO), min(grid[i] + 0.5, E_HI)),
                            method="bounded", options=dict(xatol=1e-4))
        found += [(float(r.fun), float(r.x)), (vals[i], float(grid[i]))]
    miss, x = min(found)
    return miss, 10.0 ** x


def two_numbers(D, h, G):
    """e from G and the member's h there; e from h and the member's G there"""
    out = dict(e_of_G="", h_at_G="", h_ratio="", G_at_h="")
    at = lambda x: shape(10.0 ** x, D)[:2]
    xs = np.arange(-23.0, 8.1, 1.0)
    vals = [at(x) for x in xs]
    for i in range(len(xs) - 1):
        (Ga, ha), (Gb, hb) = vals[i], vals[i + 1]
        if out["e_of_G"] == "" and (Ga - G) * (Gb - G) <= 0 and Ga != Gb:
            x = brentq(lambda x: at(x)[0] - G, xs[i], xs[i + 1], xtol=1e-10)
            hm = at(x)[1]
            out.update(e_of_G=f"{10.0 ** x:.5e}", h_at_G=f"{hm:.6f}" if math.isfinite(hm) else "", h_ratio=f"{hm / h:.5f}" if math.isfinite(hm) else "")
        if out["G_at_h"] == "" and math.isfinite(ha) and math.isfinite(hb) and (ha - h) * (hb - h) <= 0 and ha != hb:
            x = brentq(lambda x: at(x)[1] - h, xs[i], xs[i + 1], xtol=1e-10)
            out["G_at_h"] = f"{at(x)[0]:.6f}"
    return out


def push_miss(t, d, G):
    """F1378's rival: the first harmonic of the push g'/(1 - g^2) - g, read off, put back into g' = (1 - g^2)(g + push)"""
    if np.abs(d).max() >= 1 - 1e-9:
        return ""
    h = t[-1]
    z = np.arctanh(d)                                                    # g'/(1 - g^2) = d(artanh g)/dtau
    # push = z' - g is antiperiodic in h; its harmonic by parts, so that no derivative of the data is taken
    w = np.pi / h
    E = np.exp(-1j * w * t)
    trap = lambda v: (v.sum() - (v[0] + v[-1]) / 2) * (t[1] - t[0])
    c = 2 / h * (z[-1] * E[-1] - z[0] * E[0] + 1j * w * trap(z * E) - trap(d * E))
    push = lambda x: (c * np.exp(1j * w * x)).real
    n = 4
    x = np.linspace(0, h, n * (NW - 1) + 1)
    dx = x[1] - x[0]
    A, B, C = push(x[:-1]), push(x[:-1] + dx / 2), push(x[1:])

    def run(g0, keep=False):
        g, path = g0, [g0]
        for a, b, cc in zip(A, B, C):
            k1 = (1 - g * g) * (g + a)
            g2 = g + dx / 2 * k1
            k2 = (1 - g2 * g2) * (g2 + b)
            g3 = g + dx / 2 * k2
            k3 = (1 - g3 * g3) * (g3 + b)
            g4 = g + dx * k3
            k4 = (1 - g4 * g4) * (g4 + cc)
            g += dx / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            if keep:
                path.append(g)
        return (g, np.array(path)) if keep else g
    lo, hi = -1 + 1e-13, 1 - 1e-13
    for _ in range(52):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if run(mid) + mid < 0 else (lo, mid)
    return f"{float(np.abs(run((lo + hi) / 2, keep=True)[1][::n] - d).max()) / (2 * G):.5e}"


def tanh_miss(t, d, G):
    h = t[-1]
    f = lambda v: float(np.abs(d - v[0] * np.tanh(v[1] * (t - v[2]))).max()) / (2 * G)
    best = min((minimize(f, [G * a, b / h, h / 2], method="Nelder-Mead", options=dict(maxiter=1500, xatol=1e-9, fatol=1e-10))
                for a, b in ((1.05, 4.0), (1.3, 2.5), (1.01, 10.0))), key=lambda r: r.fun)
    return f"{best.fun:.5e}"


def states():
    """[(solution, D, source, M, half period, m, m on the next finest grid or None)]"""
    sys.path.insert(0, HERE)
    argv, sys.argv = sys.argv, sys.argv[:1]
    import cone_law
    sys.argv = argv
    out = []
    for (k, D), found in cone_law.cone_rows().items():
        M, Delta, m = found[0]
        other = next(((Do, mo) for Mo, Do, mo in found[1:] if Mo < M), None)
        out.append((k, float(D), "cone_data.csv", M, Delta / 2, m, other))
    waves = {}
    for r in csv.DictReader(open(os.path.join(HERE, "cone_waves.csv"), encoding="utf-8")):
        if r["D"] == "4":
            waves.setdefault(int(r["solution"]), []).append((float(r["s"]), float(r["rate"]), float(r["half_period"])))
    for k, v in waves.items():
        v.sort()
        out.append((k, 4.0, "cone_waves.csv", len(v), v[0][2], np.array([q[1] for q in v]), None))
    return sorted(out, key=lambda a: (a[0], a[1], a[2]))


def one(state):
    k, D, source, M, h, m, other = state
    t, d = window(m, h)
    G = float(np.abs(d).max())
    miss, e = best_member(D, t, d, G)
    row = dict(solution=k, D=f"{D:.10g}", source=source, M=M, half_period=f"{h:.9f}", G=f"{G:.7f}", e=f"{e:.5e}", miss=f"{miss:.5e}", miss_other_grid="")
    if other is not None:
        t2, d2 = window(other[1], other[0] / 2)
        row["miss_other_grid"] = f"{miss_at(e, D, t2, d2, float(np.abs(d2).max()))[0]:.5e}"
    row["miss_exact"] = f"{miss_at(1e-20, D, t, d, G)[0]:.5e}"
    row["floor_beyond"] = f"{(1 - shape(10.0 ** E_HI, D)[0] / G) / 2:.5e}"     # G(e) falls with e: no member with a larger e misses less
    row.update(two_numbers(D, h, G))
    row["miss_push"] = push_miss(t, d, G)
    row["miss_tanh"] = tanh_miss(t, d, G)
    print(f"solution {k} D {D:g}: G {G:.4f} h {h:.4f} miss {miss:.4f} e {e:.3g} h_ratio {row['h_ratio'] or '-'} push {row['miss_push'] or '-'}", flush=True)
    return row


def other_d(rows, todo):
    """the same solution's e at another D, the one closest to twice (or else half) this D, applied here"""
    for row, state in zip(rows, todo):
        k, D, _, _, h, m, _ = state
        pool = [r for r in rows if r["solution"] == k and abs(float(r["D"]) / D - 1) > 0.25]
        row["D_other"] = row["miss_other_D"] = ""
        if not pool:
            continue
        pick = min(pool, key=lambda r: abs(math.log(float(r["D"]) / (2 * D))))
        t, d = window(m, h)
        row["D_other"], row["miss_other_D"] = pick["D"], f"{miss_at(float(pick['e']), D, t, d, float(row['G']))[0]:.5e}"


def fit():
    todo = states()
    with ProcessPoolExecutor(int(KW.get("procs", 6))) as ex:
        rows = list(ex.map(one, todo))
    other_d(rows, todo)
    if not MUT:
        with open(TABLE, "w", newline="", encoding="utf-8") as o:
            w = csv.DictWriter(o, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print(f"{len(rows)} states")
    return 0


def bar(ok, text):
    print(("ok   " if ok else "FAIL ") + text)
    return not ok


def exact():
    """e -> 0 takes Kol's time through its reversal, and at D = 4 a member turns back at +G exactly"""
    bad = 0
    for D in (4.0, 10.0, 39.0):
        sl = math.sqrt(D - 1)                                             # the law's s, never mutated
        tau, gm = member(1e-20, D)
        z = int(np.argmin(gm))
        z += int(np.nonzero(gm[z:] > 0)[0][0])                            # the central reversal only, from -0.9 to 0.9
        a_ = int(np.nonzero(gm[:z] < -0.9)[0][-1])
        b_ = z + int(np.nonzero(gm[z:] > 0.9)[0][0])
        took = float(np.interp(0.9, gm[b_ - 1:b_ + 1], tau[b_ - 1:b_ + 1]) - np.interp(-0.9, gm[a_:a_ + 2], tau[a_:a_ + 2]))
        want = quad(lambda x: 1 / ((1 - x * x) * (sl + x)), -0.9, 0.9, epsabs=1e-13)[0]
        bad += bar(abs(took - want) < 1e-5, f"D {D:g}: from -0.9 to 0.9 the member takes {took:.7f}, Kol's law {want:.7f} (bar 1e-5)")
    for e in (0.01, 1.0, 30.0):
        tau, g = member(e, 4.0)
        i = int(np.argmin(g))
        top = float(g[i:].max()) if e < 30 else float(g[i:][np.argmax(np.diff(g[i:]) < 0)])
        bad += bar(abs(top + g[i]) < 1e-5, f"D 4: e = {e:g} has least rate {g[i]:+.6f} and next greatest {top:+.6f} (bar 1e-5)")
    tau, g = member(0.3, 4.0)
    i = int(np.argmin(g))
    j = i + int(np.argmax(g[i:]))
    bend = np.gradient(np.gradient(g, tau, edge_order=2), tau, edge_order=2)
    bad += bar(abs(bend[j]) > 2 * abs(bend[i]), f"D 4, e = 0.3: d2g/dtau2 is {bend[i]:+.3f} at the least rate and {bend[j]:+.3f} at the greatest, "
               "so the member does not join its mirror image smoothly (bar: a factor of 2)")
    for D in (10.0, 39.0):
        tau, g = member(0.3, D)
        after = g[int(np.argmin(g)):]
        end = (D - 3) / math.sqrt(D - 1)
        bad += bar(bool(np.all(np.diff(after) > -1e-9)) and abs(after[-1] - end) < 1e-3 * end,
                   f"D {D:g}, e = 0.3: after its least rate the member rises without turning, to {after[-1]:.4f} ((D - 3)/s = {end:.4f})")
    return 1 if bad else 0


def planted():
    """members sampled as the data are, with noise of 1e-9, through window() and the fit"""
    global MUT
    rng, bad, keep = np.random.default_rng(1), 0, MUT
    for D, e, M in ((4.0, 0.3, 256), (4.0, 1e-4, 512), (10.0, 0.3, 0)):
        MUT = ""                                                          # the planted data are made with the true member
        G, h, t0, tau, g = shape(e, D)
        if M:                                                             # D = 4: antiperiodic, through window()
            m = np.interp(t0 + h * (np.arange(M) / M), tau, g) / math.sqrt(2)
            m = np.roll(np.concatenate([m, -m]), 77)[:M] + 1e-9 * rng.standard_normal(M)
            MUT = keep
            t, d = window(m, h)
        else:                                                             # above D = 4 a member is no periodic curve: the half period itself
            t = np.linspace(0, h, NW)
            d = np.interp(t0 + t, tau, g) + 1e-9 * rng.standard_normal(NW)
            d = -d[::-1] if keep == "back" else d
            MUT = keep
        miss, got = best_member(D, t, d, float(np.abs(d).max()))
        bad += bar(miss < 1e-3 and abs(got / e - 1) < 0.01, f"D {D:g}: planted e {e:g} came back as {got:.6g} with miss {miss:.1e} (bars 1 % and 1e-3)")
    MUT = keep
    return 1 if bad else 0


def check():
    rows = list(csv.DictReader(open(TABLE, encoding="utf-8")))
    if MUT == "swap":                                                     # solutions 1 and 5 trade places: the bars must notice
        rows = [dict(r, solution={"1": "5", "5": "1"}.get(r["solution"], r["solution"])) for r in rows]
    v = lambda r, key: float(r[key])
    of = lambda k: sorted((r for r in rows if int(r["solution"]) == k), key=lambda r: v(r, "D"))
    near = lambda k, D: min(of(k), key=lambda r: abs(v(r, "D") - D))
    one_, bad = of(1), 0
    low = min(one_, key=lambda r: v(r, "miss"))
    bad += bar(v(low, "miss") > 0.04, f"solution 1: no member at any of {len(one_)} D comes closer than {100 * v(low, 'miss'):.2f} % (D {v(low, 'D'):g}; bar 4 %)")
    ten, twenty = near(1, 10), near(1, 20)
    bad += bar(v(ten, "miss") > 0.1 and v(twenty, "miss") > 0.1, f"solution 1 at D {v(ten, 'D'):g} and {v(twenty, 'D'):g}: miss "
               f"{100 * v(ten, 'miss'):.1f} and {100 * v(twenty, 'miss'):.1f} %: the guess fails (bar above 10 %)")
    four = [float(next(r for r in of(k) if r["D"] == "4")["miss"]) for k in range(2, 7)]
    bad += bar(all(a < 0.02 for a in four) and four == sorted(four, reverse=True),
               "solutions 2 to 6 at D 4: miss " + " ".join(f"{100 * a:.3f}" for a in four) + " %, falling (bar 2 %)")
    higher = [r for k in range(3, 12) for r in of(k) if v(r, "D") >= 3.5]
    worst = min(v(r, "miss") / v(r, "miss_exact") for r in higher)
    bad += bar(worst > 0.9, f"solutions 3 to 11 from D 3.5, {len(higher)} states: the best member misses {worst:.3f} of Kol's reversal at least (bar 0.9)")
    floor = min(v(r, "floor_beyond") for r in one_)
    kept = min(min(v(r, "miss"), v(r, "floor_beyond")) / v(r, "miss_exact") for r in higher)
    quoted = [near(k, D) for k in (1, 3, 4, 5, 6) for D in (4, 10, 20)]
    bad += bar(floor > v(low, "miss") and kept > 0.9 and all(v(r, "floor_beyond") > v(r, "miss") for r in quoted),
               f"beyond the search's largest e no member misses less than {100 * floor:.1f} % for solution 1, and none changes the table or the 0.9")
    off = min(abs(v(r, "h_ratio") - 1) for r in one_ if r["h_ratio"])
    bad += bar(off > 0.02, f"solution 1: the member of the solution's largest rate has a half period {100 * off:.1f} % off at least (bar 2 %)")
    bad += bar(all(r["miss_push"] and v(r, "miss_push") < v(r, "miss") for r in one_), "solution 1: the first harmonic of the push is closer than the best member at every D")
    lost = {k: float(np.interp(D, [v(r, "D") for r in of(k)], [v(r, "miss") for r in of(k)])) for k, D in ((2, 12), (3, 16), (4, 19), (5, 23), (6, 28))}
    bad += bar(all(0.05 < a < 0.075 for a in lost.values()), "where solutions 2 to 6 lose their rests (D 12, 16, 19, 23, 28) the miss is "
               + " ".join(f"{100 * a:.1f}" for a in lost.values()) + " % (bars 5 and 7.5 %)")
    return 1 if bad else 0


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    todo = dict(exact=exact, planted=planted, fit=fit, check=check).get(cmd)
    if todo is None:
        print(__doc__)
        return 2
    return todo()


if __name__ == "__main__":
    sys.exit(main())
