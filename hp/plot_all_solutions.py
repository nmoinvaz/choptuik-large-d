#!/usr/bin/env python3
"""Every echoing solution found so far in one graph, over all dimensions: the echo period, and its difference from the first solution's (#1326).

    python3 plot_all_solutions.py table MAIN HIGH LOW [RT]     data/solutions_all_D.csv
    python3 plot_all_solutions.py [--out=data/solutions_all_D.svg]

MAIN: a checkout of main (delta_all, second_solution, second_solution_low, third_solution and their limits); HIGH: ladder_high_D.csv; LOW: a report with the second solution's rows below D 13, `| D | M 48 | M 64 | ... | resolved |`.
data/ladder_solutions.csv gives D 45 to 140; RT: solver/rt/data/rt_values.csv (#1328).
One row per solution, D and method: the row with the most released harmonics at the largest M. method: Choptuik (the Hamiltonian constraint integrated in x), Choptuik tilted (the same
on lines tilted against x), Gundlach (the momentum constraint solved in tau), RT (Reiterer and Trubowitz's equations), fit (Gundlach's direct solves, a fit of their differences),
series (the convergent series at D = inf) or inner (the limit of the inner problem or of a fit in 1/D). best marks one row per solution and D, the one the graph draws: for the first
solution delta_all.csv's row where there is one, then RT's, then the rest in the order above. error is the source's own estimate, empty where it states none; Delta has 26 digits at most.
data/published_lowD_marks.csv: the published values ringed in the second panel (rows of main's published_delta.csv, and Bland's thesis, Table 4.4).
data/solutions_newest.csv gives the rows that no other table has yet, and they win over the rest.
data/solutions_by_method.csv sets RT, Choptuik (tilted or not) and Gundlach side by side where two have solved the same point, and beside them the published value where
there is one (data/published_delta.csv names the papers and their stated uncertainties); table exits 1 when two differ by more than 1e-12 and
than ten times either's error. A tilted row's error is its change from the next lower M or, on the stretched grid, the change to M 384 estimated for it, where the source gives one.
grade: solved; preliminary (too few grid points or released harmonics); unconfirmed (one grid only); estimate (a limit whose fit has not passed its checks); or digits lost (Choptuik's
form past D 245.64, where its error estimate rises from 4e-11 to order 1). Choptuik's rows from D 74 up are the old chain of delta_replaced.csv: 32 points, harmonics 5 to 13 of p1 held on a fit.
"""
import csv
import math
import os
import re
import sys
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, SURFACE, Svg, axes, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

REPO, TABLE = "https://github.com/nmoinvaz/choptuik-large-d", os.path.join(HERE, "data", "solutions_all_D.csv")
BAR = Decimal("1e-12")
NAMES = ["first", "second", "third", "fourth", "fifth", "sixth", "seventh"]; INF = 1e9
SHAPE = ["circle", "square", "diamond", "triangle", "cross", "triangle-down", "circle"]


def read(name): return list(csv.DictReader(open(name, newline="")))


ORDER = ["RT", "Gundlach", "Choptuik", "Choptuik tilted", "fit", "series", "inner"]


def digits(v, n=26):
    v = Decimal(v); return f"{v.quantize(Decimal(1).scaleb(v.adjusted() - n + 1)) if len(v.as_tuple().digits) > n else v:f}"


def table(main, high, low, rt=None):
    out = {}; num = lambda v: int(re.sub(r"\D", "", v or "") or 0)  # noqa: E731
    def put(sol, D, delta, rank, src, method="Gundlach", M="", grade="solved", err="", secs=""):
        k = (NAMES.index(sol), float(D), method)
        if k not in out or rank > out[k][0]: out[k] = (rank, digits(delta), err, method, M, secs, "unconfirmed" if sol == "seventh" else grade, src)
    d = os.path.join(main, "hp", "data")
    for r in read(f"{d}/delta_all.csv"): put("first", r["D"], r["Delta"], (1,), "delta_all.csv", {"direct": "Gundlach", "ladder_fit": "fit"}.get(r["kind"], "Choptuik"), r["M"], err=r["err"], secs=r["seconds"])
    for r in read(f"{d}/delta_replaced.csv"):
        if r["kind"] == "chain_fit": put("first", r["D"], r["Delta"], (0,), "delta_replaced.csv", "Choptuik", r["M"], "solved" if float(r["err"]) < 1e-10 else "digits lost", r["err"], r["seconds"])
    for f in ("delta_tilted_lowD.csv", "stretched_walk.csv"):
        for r in read(f"{d}/{f}"):
            if (r.get("resolved") == "1" and r.get("best") == "1" and float(r["D"]) >= 3.0089) or r.get("verdict") == "PASS":
                put("first", r["D"], r["Delta"] if "Delta" in r else str(Decimal(float(r["Delta_hi"])) + Decimal(float(r["Delta_lo"]))), (2, num(r["M"])), f, "Choptuik tilted", r["M"], err=(r.get("change_from_lower_M") or r.get("e320_estimate") or "").lstrip("+-"), secs=r["wall_s"])
    for r in read(f"{d}/second_solution_low.csv"): put("second", r["D"], r["Delta"], (3,), "second_solution_low.csv", M=r["M"])
    for n, f in (("second", "second_solution.csv"), ("third", "third_solution.csv")):
        for r in read(f"{d}/{f}"):
            if r["solution"] == n: put(n, r["D"], r["Delta"], (2, num(r["M"]), num(r["released"])), f, M=r["M"], err=r.get("error", ""))
    for r in read(os.path.join(HERE, "data", "ladder_solutions.csv")):
        if r["solution"] in NAMES[1:]: put(r["solution"], r["D"], r["Delta"], (1, num(r["M"]), num(r["released"])), "ladder_solutions.csv", M=r["M"], err=r["delta_error"])
    for r in read(high):
        if r["solution"] in NAMES[1:]: put(r["solution"], r["D"], r["Delta"], (2, int(r["tail"] != "none"), num(r["kf"])), "ladder_high_D.csv", M=r["M"], err=r["change"])
    for m in re.finditer(r"^\| ([\d.]+) \| [\d.]+ \| ([\d.]+)[^|]*\| [^|]* \| resolved", open(low).read(), re.M): put("second", m.group(1), m.group(2), (4,), "form S at M 64 (wip/i1326-scan)", M="64")
    lim = [r for r in read(f"{d}/third_solution_limit.csv") if r["kind"] == "limit_Delta" and r["used"] == "7"]
    for r in lim: put({"known": "first"}.get(r["solution"], r["solution"]), INF, r["value"], (9,), "third_solution_limit.csv", "inner", err=r["error"])
    for r in read(os.path.join(HERE, "data", "solutions_newest.csv")):
        put(r["solution"], INF if r["D"] == "inf" else r["D"], r["Delta"], (10,), r["source"], r["method"], r["M"], r["grade"])
    for r in read(rt) if rt else []: put({"1": "first", "2": "second"}[r["solution"]], r["D"], r["Delta"], (1, int(r["M"])), "solver/rt/data/rt_values.csv", "RT", r["M"], secs=r["seconds"])
    best = {}
    for i, D, m in out:
        rank = (out[i, D, m][6] != "solved", not (i == 0 and out[i, D, m][7] == "delta_all.csv"), ORDER.index(m))
        if (i, D) not in best or rank < best[i, D][0]: best[i, D] = (rank, m)
    with open(TABLE, "w", newline="") as f:
        q = csv.writer(f, lineterminator="\n"); q.writerow(["solution", "D", "Delta", "error", "method", "M", "seconds", "grade", "best", "source"])
        q.writerows([NAMES[i], "inf" if D == INF else f"{D:.12g}", *v[1:7], int(best[i, D][1] == m), v[7]] for (i, D, m), v in sorted(out.items(), key=lambda e: (e[0][0], e[0][1], ORDER.index(e[0][2]))))
    print(len(out), "rows,", len(best), "points")
    return by_method(out)


def by_method(out):
    """data/solutions_by_method.csv: the points that two of RT, Choptuik (on tilted lines or not) and Gundlach have solved, one column each, and the published values at our points; exit 1 when two of our methods differ by more than BAR and ten times their errors"""
    both, bad, used = {}, 0, ["RT", "Choptuik", "Gundlach"]
    for (i, D, m), v in sorted(out.items(), key=lambda e: e[0][2] == "Choptuik"):
        if (m := m.split()[0]) in used and D != INF: both.setdefault((i, D), {})[m] = v
    pub = {(0, float(r["D"])): r for r in csv.DictReader(v for v in open(os.path.join(HERE, "data", "published_delta.csv")) if v[0] != "#")}
    both = {k: v for k, v in sorted(both.items()) if len(v) > 1 or k in pub}; far = []
    with open(os.path.join(HERE, "data", "solutions_by_method.csv"), "w", newline="") as f:
        q = csv.writer(f, lineterminator="\n"); q.writerow(["solution", "D", *used, "difference", "published", "paper", "published_less_ours"])
        for (i, D), v in both.items():
            x = [Decimal(r[1]) for r in v.values()]; gap = max(x) - min(x); r = pub.get((i, D)); ours = Decimal(next(v[m] for m in used if m in v)[1])
            if r: far.append((abs(Decimal(r["Delta"]) - ours), D, r["ref"]))
            q.writerow([NAMES[i], f"{D:.12g}", *[v[m][1] if m in v else "" for m in used], f"{gap:.1e}" if len(v) > 1 else "", *([r["Delta"], r["ref"], f"{Decimal(r['Delta']) - ours:.1e}"] if r else [""] * 3)])
            if gap > max([BAR, *[10 * abs(Decimal(r[2])) for r in v.values() if r[2]]]) and all(r[6] == "solved" for r in v.values()): bad += 1; print(f"{NAMES[i]} D {D:.12g}: the methods differ by {gap:.1e} FAIL")
    print(f"{sum(len(v) > 1 for v in both.values())} points solved by two methods or more, {bad} apart by more than {BAR}; {len(far)} published values, the farthest from ours", *(f"{max(far)[0]:.1e} at D {max(far)[1]:g} ({max(far)[2]})" if far else "",)); return int(bad > 0)


def main(argv):
    if argv and argv[0] == "table": return table(*argv[1:])
    dest = next((v[6:] for v in argv if v.startswith("--out=")), os.path.join(HERE, "data", "solutions_all_D.svg")); pts = {n: [] for n in NAMES}; lim = {}; open_ = set()
    for r in (r for r in read(TABLE) if r["best"] == "1"):
        if r["D"] == "inf": lim[r["solution"]] = (float(r["Delta"]), r["grade"])
        else:
            pts[r["solution"]].append((float(r["D"]), float(r["Delta"])))
            if r["grade"] != "solved": open_.add((r["solution"], float(r["D"])))
    base = pts["first"]; top = math.ceil(max(v for n in NAMES for _, v in pts[n]) * 2.08) / 2
    def first(D):
        k = next((i for i, p in enumerate(base) if p[0] >= D), len(base) - 1); (a, u), (b, v) = base[max(k - 1, 0)], base[k]; return v if a == b else u + (v - u) * (1 / a - 1 / D) / (1 / a - 1 / b)
    svg = Svg(1000); x0, w, END, GAP = 78, 760, 200000, 30; xl = x0 + w + GAP
    def bend(a, b, k=16): return [(1 / (s := (1 - i / k) / (a[0] - 2) + i / k / (b[0] - 2)) + 2, a[1] + (b[1] - a[1]) * i / k) for i in range(1, k + 1)]          # the period is nearly linear in 1/(D - 2)
    def curves(xm, ym, sel, f, step):
        for i, n in enumerate(NAMES):
            keep = [p for p in pts[n] if sel(*p)]; c = SERIES[i]; line = keep[:1]
            for a, b in zip(keep, keep[1:]): line += bend(a, b, max(1, min(16, round(40 * math.log(b[0] / a[0])))))
            svg.add(f'<path d="M{" L".join(f"{xm(a):.1f},{ym(f(a, b)):.1f}" for a, b in line)}" fill="none" stroke="{c}" stroke-width="2"/>'); last = -99.0
            for a, b in keep:
                if xm(a) - last >= step: marker(svg, SHAPE[i], xm(a), ym(f(a, b)), c, f"{n}, D {a:g}: {b:.6f}" + (" (not final)" if (n, a) in open_ else "")); last = xm(a); (n, a) in open_ and svg.add(f'<circle cx="{xm(a):.1f}" cy="{ym(f(a, b)):.1f}" r="2.2" fill="{SURFACE}" pointer-events="none"/>')
    names = [(n, SERIES[i]) for i, n in enumerate(NAMES)]
    y = caption(svg, 16, 26, "Every echoing solution found so far", "The echo period by dimension. Marks are solved points (where they are dense, one mark stands for several), a mark with a hole is not final, and dashed lines run to the limit at infinite D."); legend(svg, 985, y + 4, names); y += 26; h = 390
    xm, ym = axes(svg, x0, y, w, h, (3, END, "log"), (1.0, top), "dimension of spacetime D", "echo period Δ", xfmt=lambda v: "" if v == END else f"{v:,.0f}", yfmt=lambda v: f"{v:.1f}"); svg.line(xl, y, xl, y + h, INK_SOFT); svg.text(xl, y + h + 15, "∞", size=13, fill=INK, anchor="middle"); at = -99.0
    for i, n in enumerate(NAMES):
        if n in lim: v, g = lim[n]; a, b = pts[n][-1]; svg.add(f'<path d="M{xm(a):.1f},{ym(b):.1f} L{xl:.1f},{ym(v):.1f}" fill="none" stroke="{SERIES[i]}" stroke-width="1.5" stroke-dasharray="4 4"/>'); marker(svg, SHAPE[i], xl, ym(v), SERIES[i], f"{n}, D = infinity: {v:.6f} ({g})"); at = max(ym(v), at + 14); svg.text(xl + 12, at + 4, f"{v:.4f}" + ("" if g == "solved" else "*"), size=11, fill=SERIES[i], weight="bold", tabular=True)
    curves(xm, ym, lambda D, v: True, lambda D, v: v, 9); y = caption(svg, 16, y + h + 84, "Toward D = 3", "White rings are published values: Bland 2007 at D 3.02, Martín-García and Gundlach 2003 at D 4, Ecker et al. 2026 at the rest."); y += 8; h = 330
    xm, ym = axes(svg, x0, y, w, h, (2.8, 12), (1.8, top), "dimension of spacetime D", "echo period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}"); curves(xm, ym, lambda D, v: D <= 12, lambda D, v: v, 9)
    for r in read(os.path.join(HERE, "data", "published_lowD_marks.csv")): X, Y = xm(float(r["D"])), ym(float(r["Delta"])); svg.add(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="7" fill="none" stroke="{INK}" stroke-width="1.5"><title>{r["ref"]}, D {r["D"]}: {r["Delta"]}</title></circle>')
    a, b = pts["first"][0]; callout(svg, xm(a), ym(b), f"first: {b:.3f} at D {a:.3f}", 40, 4); a, b = min(p for p in pts["second"] if ("second", p[0]) not in open_); callout(svg, xm(a), ym(b), f"second: last final point, {b:.4f} at D {a:g}", 60, -20); y = caption(svg, 16, y + h + 84, "Where they change order", "The same points, less the first solution's period. From the longest echo down, the order is 6, 5, 4, 3, 1, 2 at D 45 and 1, 2, 3, 4, 5, 6, 7 at D 74."); y += 8; h = 300
    xm, ym = axes(svg, x0, y, w, h, (44, 82), (-0.18, 0.1), "dimension of spacetime D", "Δ less Δ of the first", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:+.2f}"); curves(xm, ym, lambda D, v: 44 <= D <= 82, lambda D, v: v - first(D), 9); y += h
    h = footnote(svg, ["hp/data/solutions_all_D.csv"], host_specs(), ["* estimate: the fit has not passed its checks", "solutions 5 to 7 stop where they have not been solved further, not where they end", "solution 7 is solved on one grid only"], y + 50, REPO); open(dest, "w").write(svg.finish(h))
    print("| solution | lowest D | highest D | points | limit |\n|---|---|---|---|---|"); [print(f"| {n} | {pts[n][0][0]:g} | {pts[n][-1][0]:g} | {len(pts[n])} | {lim.get(n, ('not known', ''))[0]} |") for n in NAMES]
    for n in NAMES[1:]:
        s = [(D, v - first(D)) for D, v in pts[n]]; c = [f"{a[0] + (b[0] - a[0]) * a[1] / (a[1] - b[1]):.2f}" for a, b in zip(s, s[1:]) if a[1] * b[1] < 0]; print(n, "crosses the first at D", ", ".join(c) or "none in the solved range")


if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
