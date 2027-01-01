#!/usr/bin/env python3
"""flow_ends.py: where the last pair of light rings of solutions 1 to 5 ends (#1326, #1335; notes/RING_MAP.md section 9)

    flow_ends.py fit [--mutate=pair|power]   the ends of the last pair of solution 4, of the last and the second pair of solution 5 from flow_rings.csv, and the ends of
                                               solutions 1 to 3 from ring_map_merger.csv -> flow_ends.csv; the six
                                               rules of ring_map_fourth.py fitted to the first four ends, their fifth -> flow_ends_rules.csv
    flow_ends.py plot [--check] [--mutate=drop]   flow_ends.svg

Solutions 4 and 5 have their rings from those of flow_rings.py (flow_rings.csv, made as its docstring says, from the tables `flow_rings.py table` makes
of the solutions of flow_period). Only the first-grid tables (_G1) are read. Solution 5 has a second pair, at X below 0.01, and the fit
is made for both; the plot shows the last pair. Near a fold the squared distance of the two rings is
linear in D, so the end is where a line, and a parabola, through the squared distances of the three nearest pairs reach zero; the mean
of the two is quoted and half their difference is the spread (a spread over the degree of the fit, not an error bar). The turns of
light in half a period are those of the pair's mean, fitted to the same degree and read at the end.
Every command exits 1 when a bar is missed, and each --mutate= must exit 1. Float64 only; no np.longdouble. Needs numpy."""
import csv
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp"), os.path.join(HERE, "..", "proof")]
import la
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")
BAD = []
NEAR = 3
INNER = 0.01
BRACKET = {}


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
    """{D: [rings of solution's first-grid flow table at D]} from flow_rings.csv; D with no closed ray map to []"""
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


def cmd_fit():
    out = []
    for r in rows("ring_map_merger.csv"):
        if r["pair"] == "last" and r["solution"] in "123":
            d0, d1 = float(r["D_meet"]), float(r["D_meet_from_states_below"])
            out.append({"solution": int(r["solution"]), "pair": "last", "end": d0, "end_spread": abs(d1 - d0), "turns": float(r["turns"]), "turns_spread": 0.0,
                        "rings_used": "ring_map_merger.csv", "rings_none_from": 0.0})
    p4 = pairs(4)
    pair4 = {d: sorted(q, key=lambda r: float(r["X"])) for d, q in p4.items() if len(q) == 2}
    Dp4 = sorted(pair4)
    D4 = Dp4[-NEAR:] if MUT != "pair" else Dp4[:NEAR]
    none4 = sorted(d for d in p4 if d > max(Dp4) and not p4[d])
    sep4 = [(float(pair4[d][1]["X"]) - float(pair4[d][0]["X"])) ** 2 for d in D4]
    tur4 = [np.mean([float(r["turns"]) for r in pair4[d]]) for d in D4]
    e4, s4e, t4, t4s = fold(np.array(D4), np.array(sep4), np.array(tur4))
    out.append({"solution": 4, "pair": "last", "end": e4, "end_spread": s4e, "turns": t4, "turns_spread": t4s, "rings_used": "flow_rings.csv D " + " ".join(f"{d:g}" for d in D4),
                "rings_none_from": min(none4) if none4 else float("nan")})
    BRACKET[4] = (max(D4), none4)
    p5 = pairs(5)
    for inner, name in ((False, "last"), (True, "second")):
        pair = {d: sorted(q, key=lambda r: float(r["X"])) for d, q in ((d, [r for r in q if (float(r["X"]) < INNER) == inner]) for d, q in p5.items()) if len(q) == 2}
        Dp = sorted(pair)
        D5 = Dp[-NEAR:]
        if MUT == "pair":
            D5 = Dp[:NEAR]
        none = sorted(d for d in p5 if d > max(Dp) and all((float(r["X"]) < INNER) != inner for r in p5[d]))
        sep5 = [(float(pair[d][1]["X"]) - float(pair[d][0]["X"])) ** 2 for d in D5]
        tur5 = [np.mean([float(r["turns"]) for r in pair[d]]) for d in D5]
        e5, s5e, t5, t5s = fold(np.array(D5), np.array(sep5), np.array(tur5))
        out.append({"solution": 5, "pair": name, "end": e5, "end_spread": s5e, "turns": t5, "turns_spread": t5s,
                    "rings_used": "flow_rings.csv D " + " ".join(f"{d:g}" for d in D5), "rings_none_from": min(none) if none else float("nan")})
        BRACKET[name] = (max(D5), none)
    print(f"{'solution':>8} {'pair':>7} {'end D':>10} {'spread':>9} {'turns':>8} {'spread':>8}")
    for r in out:
        print(f"{r['solution']:8d} {r['pair']:>7} {r['end']:10.5f} {r['end_spread']:9.5f} {r['turns']:8.4f} {r['turns_spread']:8.4f}")
    by = {(r["solution"], r["pair"]): r for r in out}
    for k in (1, 2, 3, 4):
        q = [r for r in rows("core_rings_ends.csv") if r["solution"] == str(k) and r["pair"] == "0"][0]
        verdict(abs(float(q["D"]) - by[k, "last"]["end"]) < 1.5e-3,
                f"solution {k}: end {by[k, 'last']['end']:.5f} against core_rings_ends.csv {q['D']} (bar 1.5e-3: the fits of RING_MAP.md and RING_END.md differ for solution 2)")
    for name, bar in (("last", 1e-3), ("second", 3e-3)):
        r = by[5, name]
        b, none = BRACKET[name]
        verdict(len(none) > 0 and b - r["end_spread"] < r["end"] < min(none) + r["end_spread"] and r["end_spread"] < bar,
                f"solution 5, {name} pair: end {r['end']:.5f} +- {r['end_spread']:.5f} (line against parabola) lies, within that spread, between {b:g}, the highest D with the pair, "
                f"and {min(none) if none else float('nan'):g}, the lowest D above it without (none at: {' '.join(f'{d:g}' for d in none)})")
    r = by[4, "last"]
    b, none = BRACKET[4]
    verdict(len(none) > 0 and b - r["end_spread"] < r["end"] < min(none) + r["end_spread"] and r["end_spread"] < 1e-3,
            f"solution 4: end {r['end']:.5f} +- {r['end_spread']:.5f} (line against parabola) lies, within that spread, between {b:g}, the highest D with the pair, "
            f"and {min(none) if none else float('nan'):g}, the lowest D above it without")
    rt = float([q for q in rows("ring_map_fourth_ends.csv") if q["set"] == "new"][0]["real3"])
    verdict(abs(r["end"] - rt) < 1e-4, f"solution 4: flow end {r['end']:.5f} against {rt:.5f} of the RT states solved at D 3.92 and 3.94 (ring_map_fourth_ends.csv, set new; bar 1e-4)")
    t5, t4 = by[5, "last"]["turns"], by[4, "last"]["turns"]
    verdict(t5 > t4 and 3.0 < t5 < 3.5, f"solution 5 turns at the end {t5:.4f} above solution 4's {t4:.4f}")
    E = [by[k, "last"]["end"] for k in (1, 2, 3, 4)]
    E5 = by[5, "last"]["end"]
    if MUT == "power":
        E = [4.1 - 0.6 / j ** 2 for j in (1, 2, 3, 4)]
        E5 = 4.1 - 0.6 / 5
    import ring_map_fourth
    rule_rows = []
    for name, (nconst, f) in ring_map_fourth.rule_forms().items():
        pred = float(f(np.arange(1, 5), E)[0](5))
        rule_rows.append({"rule": name, "constants": nconst, "predicted_E5": pred, "miss_E5_from_1_4": pred - E5, "limit_all_five": float(f(np.arange(1, 6), E + [E5])[1])})
        print(f"{name:22s} {nconst} constants: the fifth end predicted from the first four {pred:.5f}, miss {pred - E5:+.5f}, limit of the fit to all five {rule_rows[-1]['limit_all_five']:.4f}")
    planted = [4.1 - 0.6 / j for j in (1, 2, 3, 4)]
    g = [r for r in ring_map_fourth.rule_forms().items() if r[0] == "D_inf - c/k"][0][1][1]
    verdict(abs(float(g(np.arange(1, 5), planted)[0](5)) - (4.1 - 0.6 / 5)) < 1e-9 and (MUT != "power" or abs(rule_rows[1]["miss_E5_from_1_4"]) < 1e-9),
            "rule D_inf - c/k predicts the fifth of a planted sequence 4.1 - 0.6/k to 1e-9" + (" (control on a planted 4.1 - 0.6/k^2)" if MUT == "power" else ""))
    if not MUT:
        write("flow_ends.csv", out)
        write("flow_ends_rules.csv", rule_rows)
    return out


def cmd_plot():
    import data_graphs as G
    import solution_colors
    C, svgfile = solution_colors.ramp([1, 2, 3, 4, 5]), os.path.join(HERE, "flow_ends.svg")
    ends = {int(r["solution"]): {k: v if k in ("rings_used", "pair") else float(v) for k, v in r.items()} for r in rows("flow_ends.csv") if r["pair"] == "last"}
    if MUT == "drop":
        ends.pop(5)
    if "check" in KW and not MUT:
        text = open(svgfile).read()
    else:
        svg = G.Svg(1000, surface="#ffffff")
        svg.text(16, 32, "The last pair of light rings of solution 5 ends below D = 4", size=20, fill=G.INK, weight=700)
        svg.text(16, 54, "The ends of solutions 1 to 3 from RT states and of solutions 4 and 5 from flow states, a different gauge.", size=13.5, fill=G.INK)
        top = 108
        svg.text(76, top - 14, "1. Where the last pair ends", size=16, fill=G.INK, weight=700)
        X, Y = G.axes(svg, 76, top, 880, 240, (0.5, 5.5), (3.4, 4.02), "solution", "D where its last pair of rings ends", xfmt=lambda v: f"{v:g}" if abs(v - round(v)) < 1e-9 else "", yfmt=lambda v: f"{v:.1f}")
        svg.line(X(0.5), Y(4), X(5.5), Y(4), G.INK_SOFT, 1.5)
        svg.text(X(0.6), Y(4) - 6, "D = 4", size=12, fill=G.INK_SOFT)
        for k, r in sorted(ends.items()):
            G.marker(svg, "circle", X(k), Y(r["end"]), C[k], f"solution {k}: ends at D {r['end']:.5f} +- {r['end_spread']:.5f}, {r['turns']:.3f} turns")
            svg.text(X(k) + 14, Y(r["end"]) + 4, f"{r['end']:.4f}", size=12, fill=G.INK, tabular=True)
        top += 240 + 70
        svg.text(76, top - 14, "2. Turns of light in half a period, at the end", size=16, fill=G.INK, weight=700)
        X, Y = G.axes(svg, 76, top, 880, 200, (0.5, 5.5), (0.5, 3.6), "solution", "turns of light in half a period", xfmt=lambda v: f"{v:g}" if abs(v - round(v)) < 1e-9 else "", yfmt=lambda v: f"{v:.1f}")
        for k, r in sorted(ends.items()):
            G.marker(svg, "circle", X(k), Y(r["turns"]), C[k], f"solution {k}: {r['turns']:.4f} turns at D {r['end']:.5f}")
            svg.text(X(k) + 14, Y(r["turns"]) + 4, f"{r['turns']:.3f}", size=12, fill=G.INK, tabular=True)
        y0 = top + 200 + 64
        h = G.footnote(svg, ["solver/newmath/flow_ends.py, flow_ends.csv, #1326, #1335"], None,
                       ["solutions 1 to 3: rings of the RT states; solutions 4 and 5: rings of the flow states, end fitted through three pairs"], y0, "https://github.com/nmoinvaz/choptuik-large-d")
        text = svg.finish(h)
    if "check" in KW or MUT:
        n = len(re.findall(r"<title>solution \d: ends at D", text))
        named = sum(f"solution {k}: ends at D {r['end']:.5f}" in text for k, r in ends.items())
        verdict(n == 5 and named == 5, f"{n} of 5 ends in the picture, {named} with their values")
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
