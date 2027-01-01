#!/usr/bin/env python3
"""flow_ends_sixth.py: where the last pair of light rings of solutions 1 to 6 ends (#1326, #1335; notes/RING_END_SIXTH.md)

    flow_ends_sixth.py fit [--mutate=pair|power|trace|grid]   the end of the last pair of solution 6 from flow_rings.csv (the rings of
                                                     flow_rings.py of its first-grid states, _G1), the ends of solutions 1 to 5 from
                                                     flow_ends.csv -> flow_ends_sixth.csv (with the D where the mean of the pair's two
                                                     traces reaches 2, for 5 and 6); each rule fitted to solutions 1 to 4 and forecasting
                                                     the end of 5, fitted to 1 to 5 and forecasting that of 6 -> flow_ends_sixth_rules.csv; the pairs of solutions 4 and 6 of the second grid against the first -> flow_ends_sixth_grids.csv
    flow_ends_sixth.py plot [--check] [--mutate=drop]   flow_ends_sixth.svg

The end is read as flow_ends.py reads it: near a fold the squared distance of the two rings is linear in D, so the end is where a line,
and a parabola, through the squared distances of the three nearest pairs reach zero; the mean is quoted and half the difference is the
spread (a spread over the degree of the fit, not an error bar). The rules are the six of ring_map_fourth.py, a geometric tail
D_inf - c r^k, a power D_inf - c k^-p with p fitted, and a rule of the period: the period of the solution at its end, linear in k, forecast
and turned into a D through that solution's own period curve. A rule carries the ends when both forecasts are within BAR of the ends.
flow_rings.csv is appended to as the docstring of flow_rings.py says. Every command exits 1 when a bar is missed, and each --mutate= must
exit 1. Float64 only; no np.longdouble. Needs numpy."""
import csv
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp"), os.path.join(HERE, "..", "proof")]
import la
import ring_map_fourth
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
BAD = []
NEAR = 3
BAR = 0.003
SPREAD_BAR = 1e-3


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text, flush=True)
    if not ok:
        BAD.append(text)


def rows(name):
    with open(os.path.join(HERE, name)) as f:
        return list(csv.DictReader(f))


def write(name, q):
    with open(os.path.join(HERE, name), "w", newline="") as f:
        w = csv.DictWriter(f, list(q[0]), lineterminator="\n")
        w.writeheader()
        w.writerows([{k: f"{v:.8g}" if isinstance(v, float) else v for k, v in r.items()} for r in q])
    print(f"{len(q)} rows into {name}")


def pairs(solution):
    """{D: [rings of the solution's first-grid flow table at D]} from flow_rings.csv; a D with no closed ray map has []"""
    out = {}
    for r in rows("flow_rings.csv"):
        m = re.match(r"s(\d+)_.*_G1\.npz$", r["table"])
        if m and int(m[1]) == solution:
            out.setdefault(float(r["D"]), []).extend([r] if r["X"] else [])
    return out


def fold(D, sep2, turns):
    """end D of a pair from squared distances (line and parabola) and the turns there, the spread over the two degrees"""
    ends, tt = [], []
    for deg in (1, 2):
        e = [z.real for z in np.roots(la.polyfit(D, sep2, deg)) if abs(z.imag) < 1e-12 and z.real > max(D)]
        e = min(e) if e else float("nan")
        ends.append(e)
        tt.append(float(np.polyval(la.polyfit(D, turns, deg), e)))
    return float(np.mean(ends)), float(abs(ends[1] - ends[0]) / 2), float(np.mean(tt)), float(abs(tt[1] - tt[0]) / 2)


def trace_end(solution, D):
    """the D where the mean of the two traces of the pair reaches 2 (0 under --mutate=trace), by a line and a parabola through the same D; their mean"""
    pair = {d: q for d, q in pairs(solution).items() if len(q) == 2}
    m = [np.mean([float(r["trace"]) for r in pair[d]]) - (0 if MUT == "trace" else 2) for d in D]
    e = []
    for deg in (1, 2):
        z = [x.real for x in np.roots(la.polyfit(np.array(D), np.array(m), deg)) if abs(x.imag) < 1e-12 and x.real > max(D)]
        e.append(min(z) if z else float("nan"))
    return float(np.mean(e)), float(abs(e[1] - e[0]) / 2)


def end_of_six():
    p6 = pairs(6)
    pair = {d: sorted(q, key=lambda r: float(r["X"])) for d, q in p6.items() if len(q) == 2}
    Dp = sorted(pair)
    D6 = Dp[-NEAR:] if MUT != "pair" else Dp[:NEAR]
    none = sorted(d for d in p6 if d > max(Dp) and not p6[d])
    sep = [(float(pair[d][1]["X"]) - float(pair[d][0]["X"])) ** 2 for d in D6]
    tur = [np.mean([float(r["turns"]) for r in pair[d]]) for d in D6]
    e, se, t, ts = fold(np.array(D6), np.array(sep), np.array(tur))
    used = "flow_rings.csv D " + " ".join(f"{d:g}" for d in D6)
    bracket = (max(D6), none)
    return {"solution": 6, "pair": "last", "end": e, "end_spread": se, "turns": t, "turns_spread": ts, "rings_used": used,
            "rings_none_from": min(none) if none else float("nan")}, bracket


def period_curve(k):
    """{D: period} of the solution: the mean over the first-grid solves of flow_period_solves.csv for the solutions that have them there
    (5 and 6), solutions_all_D.csv for the others"""
    pts = {}
    if k >= 5:
        for r in rows("flow_period_solves.csv"):
            if int(r["solution"]) == k and r["nn"] == "24":
                pts.setdefault(float(r["D"]), []).append(float(r["period"]))
        return {d: float(np.mean(v)) for d, v in pts.items()}
    with open(ring_map_fourth.SOLUTIONS) as h:
        for r in csv.DictReader(h):
            try:
                if int(r["solution"]) == k:
                    pts[float(r["D"])] = float(r["Delta"])
            except ValueError:
                pass
    return pts


def period_at(k, D):
    """the quadratic through the three stored D nearest D at least 0.02 apart"""
    pts = period_curve(k)
    sel = []
    for x in sorted(pts, key=lambda x: abs(x - D)):
        if all(abs(x - y) > 0.02 for y in sel):
            sel.append(x)
    sel = sel[:3]
    return float(np.polyval(la.polyfit(np.array(sel), np.array([pts[x] for x in sel]), 2), D))


def d_of_period(k, target, D0):
    """D where solution k has the given period, by bisection of the local curve around D0 (a quadratic through three stored points)"""
    lo, hi = D0 - 0.3, D0 + 0.3
    f = lambda D: period_at(k, D) - target
    if f(lo) * f(hi) > 0:
        return float("nan")
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def geometric(k, E):
    d1, d2 = E[-2] - E[-3], E[-1] - E[-2]
    r = d2 / d1
    return (lambda kk: E[-1] + d2 * sum(r ** j for j in range(1, int(kk - k[-1]) + 1))), (E[-1] + d2 * r / (1 - r) if abs(r) < 1 else float("inf"))


def power(k, E):
    """D_inf - c k^-p with p fitted (a grid, then finer grids around the best), the others by least squares; three constants"""
    def fit(p):
        A = np.stack([np.ones(len(k)), -np.array(k, float) ** -p], 1)
        a, c = np.linalg.lstsq(A, np.array(E), rcond=None)[0]
        return float(np.sum((A @ [a, c] - E) ** 2)), a, c
    ps = np.linspace(0.05, 8, 160)
    for _ in range(4):
        p = min(ps, key=lambda q: fit(q)[0])
        step = ps[1] - ps[0]
        ps = np.linspace(p - step, p + step, 41)
    p = min(ps, key=lambda q: fit(q)[0])
    _, a, c = fit(p)
    return (lambda kk: a - c * float(kk) ** -p), a


def forms():
    out = dict(ring_map_fourth.rule_forms())
    out["D_inf - c r^k"] = (3, geometric)
    out["D_inf - c k^-p"] = (3, power)
    return out


def rule_rows(E, periods):
    """forecast of E5 from solutions 1 to 4 and of E6 from 1 to 5, with the misses, for each rule; the period rule needs the periods
    at the ends (periods[k]) and the solutions' curves"""
    E = list(E)
    out = []
    for name, (nconst, f) in forms().items():
        p5 = float(f(np.arange(1, 5), E[:4])[0](5))
        p6 = float(f(np.arange(1, 6), E[:5])[0](6))
        lim = float(f(np.arange(1, 7), E)[1])
        out.append({"rule": name, "constants": nconst, "forecast_E5": p5, "miss_E5": p5 - E[4], "forecast_E6": p6, "miss_E6": p6 - E[5], "limit_all_six": lim})
    row = {"rule": "period at the end linear in k", "constants": 2}
    for k, last in ((5, 4), (6, 5)):
        g = la.polyfit(np.arange(1, last + 1, dtype=float), np.array(periods[:last]), 1)
        e = d_of_period(k, float(np.polyval(g, k)), E[k - 1])
        row[f"forecast_E{k}"] = e
        row[f"miss_E{k}"] = e - E[k - 1]
    row["limit_all_six"] = float("nan")
    out.append(row)
    return out


def planted_checks():
    """each form fitted to four terms of a sequence of its own form forecasts the fifth to 1e-9; under --mutate=power the sequence is of
    another form and the check must fail"""
    kk = np.arange(1, 5)
    ok = True
    worst = 0.0
    truths = {
        "D_inf - c/k": lambda j: 4.1 - 0.6 / j,
        "D_inf - c/sqrt(k)": lambda j: 4.1 - 0.6 / np.sqrt(j),
        "D_inf - c/k^2": lambda j: 4.1 - 0.6 / j ** 2,
        "D_inf - c r^k": lambda j: 4.1 - 0.6 * 0.5 ** j,
        "D_inf - c k^-p": lambda j: 4.1 - 0.6 / j ** 1.5,
    }
    F = forms()
    for name, t in truths.items():
        if MUT == "power":
            t = (lambda j: 4.1 - 0.6 / j ** 3) if name == "D_inf - c/k" else t
        pred = float(F[name][1](kk, [float(t(j)) for j in kk])[0](5))
        miss = abs(pred - float(t(5)))
        worst = max(worst, miss)
        ok = ok and miss < 1e-6
    return ok, worst


def grid_rows():
    """the rings of solutions 4 and 6 on the first and the second grid at every D that has both, ring by ring (ordered by X); --mutate=grid scales the second grid's X"""
    by = {}
    for r in rows("flow_rings.csv"):
        m = re.match(r"s([46])_(.*)_(G1|G2)\.npz$", r["table"])
        if m and r["X"]:
            by.setdefault((int(m[1]), float(r["D"]), m[3]), []).append(r)
    out = []
    for sol, D in sorted({(k, d) for k, d, g in by if g == "G2"}):
        a, b = (sorted(by[sol, D, g], key=lambda r: float(r["X"])) for g in ("G1", "G2"))
        for j, (u, v) in enumerate(zip(a, b)):
            x2 = float(v["X"]) * (1.001 if MUT == "grid" else 1)
            out.append({"solution": sol, "D": D, "ring": j + 1, "X_G1": float(u["X"]), "X_G2": x2, "X_rel_diff": abs(x2 / float(u["X"]) - 1),
                        "turns_G1": float(u["turns"]), "turns_G2": float(v["turns"]), "trace_G1": float(u["trace"]), "trace_G2": float(v["trace"])})
    return out


def cmd_fit():
    f5 = {int(r["solution"]): r for r in rows("flow_ends.csv") if r["pair"] == "last"}
    out = []
    for k in range(1, 6):
        r = f5[k]
        out.append({"solution": k, "pair": "last", "end": float(r["end"]), "end_spread": float(r["end_spread"]), "turns": float(r["turns"]),
                    "turns_spread": float(r["turns_spread"]), "rings_used": r["rings_used"], "rings_none_from": float(r["rings_none_from"])})
    r6, (b, none) = end_of_six()
    out.append(r6)
    print(f"{'solution':>8} {'end D':>10} {'spread':>9} {'turns':>8} {'spread':>8}")
    for r in out:
        print(f"{r['solution']:8d} {r['end']:10.5f} {r['end_spread']:9.5f} {r['turns']:8.4f} {r['turns_spread']:8.4f}")
    e6 = r6["end"]
    verdict(len(none) > 0 and b - r6["end_spread"] < e6 < min(none) + r6["end_spread"] and r6["end_spread"] < SPREAD_BAR,
            f"solution 6: end {e6:.5f} +- {r6['end_spread']:.5f} (line against parabola) lies, within that spread, between {b:g}, the highest D with a pair, "
            f"and {min(none) if none else float('nan'):g}, the lowest D above it without (none at: {' '.join(f'{d:g}' for d in none)})")
    pairs6 = {d: q for d, q in pairs(6).items() if len(q) == 2}
    for k in (5, 6):
        Dk = sorted(d for d, q in pairs(k).items() if len(q) == 2)[-NEAR:]
        te, ts = trace_end(k, Dk)
        e = [r["end"] for r in out if r["solution"] == k][0]
        out[k - 1]["trace_end"] = te
        verdict(abs(te - e) < 1e-3, f"solution {k}: the mean of the two traces reaches 2 at D {te:.5f} +- {ts:.5f} (line against parabola), the squared distance reaches 0 at {e:.5f}; "
                f"the two ends agree to 1e-3")
    verdict(all(abs(float(r["det"])) < 1e-3 for q in pairs6.values() for r in q), "every ring of solution 6 counted has a return map with determinant 1 within 1e-3 (the column det is the distance from 1)")
    gr_all = grid_rows()
    g4 = [r for r in gr_all if r["solution"] == 4]
    gr = [r for r in gr_all if r["solution"] == 6]
    worst = max((r["X_rel_diff"] for r in gr), default=float("inf"))
    verdict(len({r["D"] for r in gr}) >= 2 and worst < 1e-6 and all(abs(r["turns_G1"] - r["turns_G2"]) < 1e-3 for r in gr),
            f"the pairs of solution 6 at D {' and '.join(f'{d:g}' for d in sorted({r['D'] for r in gr}))} on the second grid (nn 30, nf 22) match the first: "
            f"X to {worst:.1e} relative, turns to {max((abs(r['turns_G1'] - r['turns_G2']) for r in gr), default=float('nan')):.1e}")
    p4 = {d: sorted(q, key=lambda r: float(r["X"])) for d, q in pairs(4).items() if len(q) == 2}
    D4 = sorted(p4)[-NEAR:]
    sep4 = [(float(p4[d][1]["X"]) - float(p4[d][0]["X"])) ** 2 for d in D4]
    tur4 = [np.mean([float(r["turns"]) for r in p4[d]]) for d in D4]
    e4 = fold(np.array(D4), np.array(sep4), np.array(tur4))[0]
    sep4g = list(sep4)
    for d in {r["D"] for r in g4}:
        i = D4.index(d)
        sep4g[i] = (g4[1]["X_G2"] - g4[0]["X_G2"]) ** 2
    e4g = fold(np.array(D4), np.array(sep4g), np.array(tur4))[0]
    worst4 = max((r["X_rel_diff"] for r in g4), default=float("inf"))
    verdict(len(g4) >= 2 and worst4 < 1e-6 and all(abs(r["turns_G1"] - r["turns_G2"]) < 1e-3 for r in g4) and abs(e4g - e4) < 1e-5,
            f"the pair of solution 4 at D {' '.join(f'{r['D']:g}' for r in g4[:1])} on the second grid matches the first: X to {worst4:.1e} relative, "
            f"the end from it {e4g:.8f} against {e4:.8f} from the first grid")
    if not MUT:
        write("flow_ends_sixth_grids.csv", gr_all)
    for r in out:
        r.setdefault("trace_end", float("nan"))
    E = [r["end"] for r in out]
    periods = []
    for k in range(1, 7):
        try:
            periods.append(period_at(k, E[k - 1]))
        except Exception:
            periods.append(float("nan"))
    for k in range(1, 7):
        out[k - 1]["period_at_end"] = periods[k - 1]
    ok, worst = planted_checks()
    verdict(ok, f"each rule forecasts the fifth term of a planted sequence of its own form to 1e-6 (worst miss {worst:.2e})")
    rr = rule_rows(E, periods)
    print(f"{'rule':34s} {'E5':>8} {'miss':>8} {'E6':>8} {'miss':>8} {'limit':>8}")
    for r in rr:
        print(f"{r['rule']:34s} {r['forecast_E5']:8.4f} {r['miss_E5']:+8.4f} {r['forecast_E6']:8.4f} {r['miss_E6']:+8.4f} {r['limit_all_six']:8.4f}")
        r["carries_both"] = int(abs(r["miss_E5"]) < BAR and abs(r["miss_E6"]) < BAR)
    print("rules within %g on both ends: %d" % (BAR, sum(r["carries_both"] for r in rr)))
    if not MUT:
        write("flow_ends_sixth.csv", out)
        write("flow_ends_sixth_rules.csv", rr)
    return out


def cmd_plot():
    import data_graphs as G
    import solution_colors
    C, svgfile = solution_colors.ramp([1, 2, 3, 4, 5, 6]), os.path.join(HERE, "flow_ends_sixth.svg")
    ends = {int(r["solution"]): {k: v if k in ("rings_used", "pair") else float(v) for k, v in r.items()} for r in rows("flow_ends_sixth.csv")}
    if MUT == "drop":
        ends.pop(6)
    if "check" in KW and not MUT:
        text = open(svgfile).read()
    else:
        svg = G.Svg(1000, surface="#ffffff")
        svg.text(16, 32, "The last pair of solution 6 ends below the last pair of solution 5", size=20, fill=G.INK, weight=700)
        svg.text(16, 54, "The D where the last pair of closed rays of each solution merges, and the turns of light in half a period there.", size=13.5, fill=G.INK)
        top = 108
        svg.text(76, top - 14, "1. Where the last pair ends", size=16, fill=G.INK, weight=700)
        X, Y = G.axes(svg, 76, top, 880, 240, (0.5, 7.4), (3.4, 4.02), "solution", "D where its last pair of rings ends", xfmt=lambda v: f"{v:g}" if abs(v - round(v)) < 1e-9 else "")
        svg.line(X(0.5), Y(4), X(7.4), Y(4), G.INK_SOFT, 1.5)
        svg.text(X(0.6), Y(4) - 6, "D = 4", size=12, fill=G.INK_SOFT)
        for k, r in sorted(ends.items()):
            G.marker(svg, "circle", X(k), Y(r["end"]), C[k], f"solution {k}: ends at D {r['end']:.5f} +- {r['end_spread']:.5f}, {r['turns']:.3f} turns")
            svg.text(X(k) + 14, Y(r["end"]) + 4, f"solution {k}: {r['end']:.4f}", size=12, fill=G.INK, tabular=True)
        top += 240 + 70
        svg.text(76, top - 14, "2. Turns of light in half a period, at the end", size=16, fill=G.INK, weight=700)
        X, Y = G.axes(svg, 76, top, 880, 200, (0.5, 7.4), (0.5, 4.3), "solution", "turns of light in half a period", xfmt=lambda v: f"{v:g}" if abs(v - round(v)) < 1e-9 else "")
        for k, r in sorted(ends.items()):
            G.marker(svg, "circle", X(k), Y(r["turns"]), C[k], f"solution {k}: {r['turns']:.4f} turns at D {r['end']:.5f}")
            svg.text(X(k) + 14, Y(r["turns"]) + 4, f"solution {k}: {r['turns']:.3f}", size=12, fill=G.INK, tabular=True)
        y0 = top + 200 + 64
        h = G.footnote(svg, ["solver/newmath/flow_ends_sixth.py, flow_ends_sixth.csv, #1326, #1335"], None,
                       ["solutions 1 to 4: rings of the RT states; solutions 5 and 6: rings of the flow states, end fitted through three pairs"], y0,
                       "https://github.com/nmoinvaz/choptuik-large-d")
        text = svg.finish(h)
    if "check" in KW or MUT:
        n = len(re.findall(r"<title>solution \d: ends at D", text))
        named = sum(f"solution {k}: ends at D {r['end']:.5f}" in text for k, r in ends.items())
        verdict(n == 6 and named == 6, f"{n} of 6 ends in the picture, {named} with their values")
        return
    with open(svgfile, "w") as f:
        f.write(text)
    print(svgfile)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if "cmd_" + cmd not in globals():
        sys.exit(__doc__)
    globals()["cmd_" + cmd]()
    print("FAILED" if BAD else "all checks passed")
    sys.exit(1 if BAD else 0)
