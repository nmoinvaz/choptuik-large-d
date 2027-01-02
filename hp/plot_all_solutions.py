#!/usr/bin/env python3
"""Every discretely self-similar solution found so far in one graph, over all dimensions: the echo period, and its difference from the first solution's (#1326).

    python3 plot_all_solutions.py table [--mutate=shift|drop|tail|flow|unnamed]    data/solutions_all_D.csv and data/solutions_by_method.csv
    python3 plot_all_solutions.py [--out=data/solutions_all_D.svg]

It reads delta_all, delta_tilted_lowD, stretched_walk, second_solution, second_solution_low, third_solution and third_solution_limit, ladder_solutions.csv (D 45 to 140),
ladder_high_D.csv, third_solution_low.csv, fourth_solution_low.csv and fifth_solution_low.csv (D 49 down) and points_*.csv (one table per walk of solutions 3 to 8), all in data/, solver/rt/data/rt_values.csv and rt_large_D.csv, the values of Reiterer and Trubowitz's equations (#1328), and in solver/inner_conv/data/ conv_weak2.csv and the walks
conv_walk_sol6_M17_J130.csv and conv_walk_sol7_M17_J130.csv, and the rows of kind low of solver/inner_conv/data/nodes_*.csv (solves below a solution's lowest node). A solution is its number, 1 to 12, in all three tables.
One row per solution, D and method: the row with the most released harmonics at the largest M. method: Choptuik (the Hamiltonian constraint integrated in x), Choptuik tilted (the same
on lines tilted against x), Gundlach (the momentum constraint solved in tau), RT (Reiterer and Trubowitz's equations), fit (for the first solution a fit of the differences of Gundlach's direct solves; for the others
the polynomial of delta_nodes.py, at a D where no solve of theirs counts as solved),
flow (the solution as a flow of one function that returns with the opposite sign after half a period, solver/newmath/flow_period.csv; an RT row's error is at least its distance from it),
series (the convergent series around the center; error is its last step in the number of harmonics) or inner (the limit of the inner problem or of a fit in 1/D). best marks one row per solution and D, the one the graph draws: for the first
solution delta_all.csv's row where there is one, for the others the solved row with the smallest stated error. error is the source's own estimate, empty where it states none; Delta has 26 digits at most.
data/published_lowD_marks.csv: the published values ringed in the second panel (rows of main's published_delta.csv, and Bland's thesis, Table 4.4).
data/all_D_nodes.csv has the solves of the series that give a solution's period at every D as one polynomial (delta_nodes.py). A grid or RT row of such a solution takes its distance
from the polynomial as its error where that is larger than its own estimate, and it is preliminary from 1e-6 on: harmonics tied to another solution's ratios leave no trace in its residual.
OFF lists the points where that happened, and one that is not in it makes table exit 1 (--mutate=tail moves a row by 5e-5).
data/solutions_newest.csv gives the rows that no other table has yet, and they win over the rest.
data/solutions_by_method.csv has every solution and D of that list and every published D, with one column each for RT, Choptuik (tilted or not) and Gundlach. other holds a value from
none of the three: fit, series, inner, or interpolated between our solved points (compare_published.py) where only a paper has the D. published is the most accurate published value
there (published_delta.csv, published_delta_enclosures.csv and published_lowD_table.csv state the sources and uncertainties). note names each value that is not solved in the sense below.
Solutions 13 and up are solved at infinite D only and stay in solver/inner_conv/data/ladder_law_solutions.csv.
A file that holds a solution with no name in NAMES makes table stop and name it (--mutate=unnamed drops the last name).
table exits 1 when two solved values differ by more than 1e-12 and than ten times either's error, or when a solved point is missing; --mutate=shift moves one of each pair by 1e-9 and
--mutate=drop leaves one point out, --mutate=flow moves a flow row by 1e-4, and each must exit 1 (they write nothing). A tilted row's error is its change from the next lower M or, on the stretched grid, the change to M 384
estimated for it, where the source gives one; without that estimate the row is preliminary. An RT row with a constraint above 1e-4 is preliminary. Where RT has the same D
and its own error is a hundred times smaller, a tilted row's error is at least its distance from RT's value. Below D 15 RT's error is its change from the next smaller grid (grid_change of
rt_values.csv, an estimate and not a bound), or its distance from delta_all.csv where one grid was solved. RT's error from D 15 up is the largest
of its constraint, its spread over the cuts, what the directions left out could move and, at D 140, its
distance from delta_all.csv (solver/rt/data/rt_large_D.csv).
grade: solved; preliminary (too few grid points or released harmonics; a series row whose last step in the number of harmonics is 1e-6 or more); not resolved (solution 7 on 32 points, up to 0.01 from the series; not drawn); estimate (a limit whose fit has not passed its checks or states no error); or digits lost (Choptuik's
form past D 245.64, where its error estimate rises from 4e-11 to order 1). Choptuik's rows from D 74 up are the old chain of delta_replaced.csv: 32 points, harmonics 5 to 13 of p1 held on a fit.
"""
import csv
import glob
import itertools
import math
import os
import re
import sys
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import delta_nodes  # noqa: E402
from data_graphs import INK, INK_SOFT, SURFACE, Svg, axes, callout, caption, footnote, legend, marker  # noqa: E402
from solution_colors import ramp  # noqa: E402

REPO, TABLE = "https://github.com/nmoinvaz/choptuik-large-d", os.path.join(HERE, "data", "solutions_all_D.csv")
BAR = Decimal("1e-12")
NAMES = ["first", "second", "third", "fourth", "fifth", "sixth", "seventh", "eighth", "ninth", "tenth", "eleventh", "twelfth"]; INF = 1e9
SHAPE = ["circle", "square", "diamond", "triangle", "cross", "triangle-down", "circle", "square", "diamond", "triangle", "cross", "triangle-down"]; COLOR = list(ramp(range(len(NAMES))).values())


def read(name): return list(csv.DictReader(open(name, newline="")))


def name(number, source):
    if not 1 <= int(number) <= len(NAMES): sys.exit(f"{source}: solution {number} has no name in NAMES, which ends at {len(NAMES)} FAIL")
    return NAMES[int(number) - 1]


OFF = {(3, 16.5157), *((4, D) for D in (54, 58, 63, 68, 82, 92, 105, 120)),
       *((6, D) for D in (62.37745049756, 62.74345049756, 62.97345049756, 65.275554089608, 65.502120661168, 65.740925730384, 65.980238318829, 66.222667848945, 66.464180580849,
                          66.706121994217, 66.941971148564, 67.171971148564, 67.481971148564, 67.821971148564, 68.161971148564, 68.501971148564, 68.841971148564, 69.181971148564,
                          69.521971148564, 69.861971148564, 70.201971148564, 70.541971148564, 70.781971148564, 71.031971148564, 71.301971148564, 71.571971148564, 71.841971148564))}
ORDER = ["RT", "flow", "Gundlach", "Choptuik", "Choptuik tilted", "fit", "pieces", "series", "inner"]


def digits(v, n=26):
    v = Decimal(v); return f"{v.quantize(Decimal(1).scaleb(v.adjusted() - n + 1)) if len(v.as_tuple().digits) > n else v:f}"


def stated_error(v): return float(v) if re.fullmatch(r"[\d.]+(e-?\d+)?", v or "") else 1.0


def coarse(r): return "preliminary" if r["solution"] in ("fifth", "sixth") and int(r["M"]) < 48 else "solved"


def table(*flags):
    rt = os.path.join(HERE, "..", "solver", "rt", "data", "rt_values.csv"); mutate = next((v[9:] for v in flags if v.startswith("--mutate=")), None); out = {}; num = lambda v: int(re.sub(r"\D", "", v or "") or 0)  # noqa: E731
    def put(sol, D, delta, rank, src, method="Gundlach", M="", grade="solved", err="", secs=""):
        k = (NAMES.index(sol), float(D), method)
        if k not in out or rank > out[k][0]: out[k] = (rank, digits(delta), err, method, M, secs, "not resolved" if sol == "seventh" and method == "Gundlach" else grade, src)
    d = os.path.join(HERE, "data")
    if mutate == "unnamed": NAMES.pop()
    for r in read(f"{d}/delta_all.csv"): put("first", r["D"], r["Delta"], (1,), "delta_all.csv", {"direct": "Gundlach", "ladder_fit": "fit"}.get(r["kind"], "Choptuik"), r["M"], err=r["err"], secs=r["seconds"])
    for r in read(f"{d}/delta_replaced.csv"):
        if r["kind"] == "chain_fit": put("first", r["D"], r["Delta"], (0,), "delta_replaced.csv", "Choptuik", r["M"], "solved" if float(r["err"]) < 1e-10 else "digits lost", r["err"], r["seconds"])
    for f in ("delta_tilted_lowD.csv", "stretched_walk.csv"):
        for r in read(f"{d}/{f}"):
            if (r.get("resolved") == "1" and r.get("best") == "1" and float(r["D"]) >= 3.0089) or r.get("verdict") == "PASS":
                put("first", r["D"], r["Delta"] if "Delta" in r else str(Decimal(float(r["Delta_hi"])) + Decimal(float(r["Delta_lo"]))), (2, num(r["M"])), f, "Choptuik tilted", r["M"], "solved" if r.get("e320_estimate", "x") else "preliminary", err=(r.get("change_from_lower_M") or r.get("e320_estimate") or "").lstrip("+-"), secs=r["wall_s"])
    for r in read(f"{d}/second_solution_low.csv"): put("second", r["D"], r["Delta"], (3,), "second_solution_low.csv", M=r["M"], grade="preliminary" if r["err_kind"].startswith("unconverged") else "solved", err=r["err"])
    for n, f in (("second", "second_solution.csv"), ("third", "third_solution.csv")):
        for r in read(f"{d}/{f}"):
            if r["solution"] == n: put(n, r["D"], r["Delta"], (2, num(r["M"]), num(r["released"])), f, M=r["M"], err=r.get("error", ""))
    for r in read(f"{d}/ladder_solutions.csv"):
        if r["solution"] in NAMES[1:]: put(r["solution"], r["D"], r["Delta"], (1, num(r["M"]), num(r["released"])), "ladder_solutions.csv", M=r["M"], grade=coarse(r), err=r["delta_error"])
    for r in read(f"{d}/ladder_high_D.csv"):
        if r["solution"] in NAMES[1:]: put(r["solution"], r["D"], r["Delta"], (2, int(r["tail"] != "none"), num(r["kf"])), "ladder_high_D.csv", M=r["M"], grade=coarse(r), err=r["change"])
    lim = [r for r in read(f"{d}/third_solution_limit.csv") if r["kind"] == "limit_Delta" and r["used"] == "7"]
    for r in lim: put({"known": "first"}.get(r["solution"], r["solution"]), INF, r["value"], (9,), "third_solution_limit.csv", "inner", grade="solved" if r["error"] else "estimate", err=r["error"])
    for r in read(f"{d}/solutions_newest.csv"):
        put(name(r["solution"], "solutions_newest.csv"), INF if r["D"] == "inf" else r["D"], r["Delta"], (10,), r["source"], r["method"], r["M"], r["grade"], r["error"])
    for r in read(rt):
        put(name(r["solution"], "rt_values.csv"), r["D"], r["Delta"], (1, int(r["M"])), "solver/rt/data/rt_values.csv", "RT", r["M"], "preliminary" if float(r["constraint"]) > 1e-4 or int(r["solution"]) > 2 else "solved", r["grid_change"] or r["difference"], r["seconds"])      # solutions 3 and up count from points_rt_*.csv, by rt_low.py's rules
    low = sorted((D, m) for i, D, m in out if i == 0 and m == "Choptuik tilted" and (0, D, "RT") in out)
    for D, m in low:
        v, w = out[0, D, m], out[0, D, "RT"]; off = abs(Decimal(v[1]) - Decimal(w[1]))
        if w[6] == "solved" and off > 100 * Decimal(w[2] or 1): out[0, D, m] = (*v[:2], f"{max(off, Decimal(v[2] or 0)):.2e}", *v[3:])
    far = {r["log"]: r for r in read(os.path.join(os.path.dirname(rt), "rt_large_D.csv"))}
    for n, r in far.items():
        if re.fullmatch(r"n_[\d.]+(_low)?_qd|n_140_c1_strong", n) and n != "n_140_qd" and r["stage_ends"] == "done":
            put("first", r["D"], r["Delta"], (2, -int(r["undetermined"])), "solver/rt/data/rt_large_D.csv", "RT", r["M"], err=max((r[c].lstrip("-") for c in ("constraint", "first_order_estimate", "cut_spread", *(["measured_difference"] if n.startswith("n_140") else [])) if r[c]), key=float), secs=r["seconds"])
    for f in ["third_solution_low.csv", "fourth_solution_low.csv", "fifth_solution_low.csv", *sorted(os.path.basename(v) for v in glob.glob(f"{d}/points_*.csv") if "points_log_" not in v)]:
        rows = [r for r in read(f"{d}/{f}") if r.get("grade") != "follows its seed"]
        for r in rows:
            if r["form"] == "series":
                put(name(r["solution"], f), r["D"], r["Delta"], (2, int(r["M"])), f, "series", r["M"], "solved" if float(r["error"]) < 1e-6 else "preliminary", r["error"], r["seconds"]); continue
            rt_row = r["form"] == "RT"; err = r["error"]; wide = f.startswith("points_") and int(r["solution"]) < 5 and float(r["D"]) >= 45
            fine = int(r["M"]) >= (64 if rt_row else 32 if wide else 48)
            put(name(r["solution"], f), r["D"], r["Delta"], (3, int(r["M"]), num(r.get("kf") or r["form"])), f, "RT" if rt_row else "Gundlach", r["M"], "solved" if fine and err and float(err) < 1e-6 and r.get("grade") != "tied tail" else "preliminary", err, r["seconds"])
    for f in sorted(glob.glob(f"{d}/points_log_*.csv")):
        for r in read(f):
            n = int(r["solution"]); done = r["error"] and float(r["error"]) < 1e-6 and (n < 8 or r["returns"])
            put(name(n, os.path.basename(f)), r["D"], r["Delta"], (2, int(r["M"])), os.path.basename(f), "pieces", r["M"], "solved" if done else "preliminary", r["error"], r["seconds"])
    for r in read(os.path.join(HERE, "..", "solver", "newmath", "flow_period.csv")):
        put(name(r["solution"], "flow_period.csv"), r["D"], r["period"], (1,), "solver/newmath/flow_period.csv", "flow", "", "solved" if float(r["error"]) < 1e-6 else "preliminary", r["error"])
    if mutate == "flow": k = next(k for k in sorted(out) if k[2] == "flow" and (*k[:2], "pieces") in out); out[k] = (out[k][0], str(Decimal(out[k][1]) + Decimal("1e-4")), *out[k][2:])  # noqa: E702
    for (i, D, m), v in [(k, v) for k, v in out.items() if k[2] == "flow" and v[6] == "solved" and (*k[:2], "RT") in out]:
        w = out[i, D, "RT"]; off = abs(Decimal(v[1]) - Decimal(w[1]))
        if off > Decimal(w[2] or 0): out[i, D, "RT"] = (*w[:2], f"{off:.1e}", *w[3:6], "preliminary" if off >= Decimal("1e-6") and w[6] == "solved" else w[6], w[7])
    conv = os.path.join(HERE, "..", "solver", "inner_conv", "data")
    for n in (6, 7):
        for r in read(f"{conv}/conv_walk_sol{n}_M17_J130.csv"): put(NAMES[n - 1], INF if r["D"] == "inf" else r["D"], r["Delta"], (1, int(r["M"])), f"solver/inner_conv/data/conv_walk_sol{n}_M17_J130.csv", "series", r["M"], "preliminary", secs=r["seconds"])
    for r in read(f"{conv}/conv_weak2.csv"): put(name(r["solution"], "conv_weak2.csv"), r["D"], r["Delta"], (1, int(r["M"])), "solver/inner_conv/data/conv_weak2.csv", "series", r["M"], "preliminary", r["err"])
    for r in (r for r in read(f"{conv}/ladder_law_solutions.csv") if int(r["solution"]) <= len(NAMES)):
        err = f"1e-{r['decimals_that_stand']}"; put(NAMES[int(r["solution"]) - 1], INF, r["Delta"], (3, int(r["M"])), "solver/inner_conv/data/ladder_law_solutions.csv", "series", r["M"], "solved" if r["verdict"] == "good" else "preliminary", err)
    for f in sorted(glob.glob(f"{conv}/nodes_*.csv")):
        for r in (r for r in read(f) if r.get("kind") == "low"):
            steps = [float(r[c]) for c in ("M_step", "J_step") if r[c]]
            put(name(r["solution"], os.path.basename(f)), r["D"], r["Delta"], (2, int(r["M"])), f"solver/inner_conv/data/{os.path.basename(f)}", "series", r["M"], "solved" if len(steps) == 2 and max(steps) < 1e-6 else "preliminary", f"{max(steps):.1e}" if len(steps) == 2 else "", r["seconds"])
    curves = delta_nodes.rows()
    for n, kinds in curves.items():
        for r in [v for rows in kinds.values() for v in rows]:
            put(name(n, "all_D_nodes.csv"), INF if r["D"] == "inf" else r["D"], r["Delta"], (2, int(r["M"])), "all_D_nodes.csv", "series", r["M"], "solved" if float(r["error"]) < 1e-6 else "preliminary", r["error"], r["seconds"])
    if mutate == "tail": k = (3, 74.0, "Gundlach"); out[k] = (out[k][0], str(Decimal(out[k][1]) + Decimal("5e-5")), *out[k][2:])  # noqa: E702
    missed = set()
    for (i, D, m), v in list(out.items()):
        if m in ("RT", "Gundlach") and str(i + 1) in curves and D != INF:
            try: miss = abs(float(v[1]) - delta_nodes.period(curves[str(i + 1)]["node"], D))
            except ValueError: continue
            stated = float(v[2]) if re.fullmatch(r"[\d.]+e-\d+", v[2] or "") else 0
            if miss > max(stated, 1e-10): out[i, D, m] = (*v[:2], f"{miss:.1e}", *v[3:6], "preliminary" if v[6] == "solved" and miss >= 1e-6 else v[6], v[7]); missed |= {(i + 1, D)} if v[6] == "solved" and miss >= 1e-6 else set()
    new = sorted(missed - OFF); print(len(missed), "points have a row 1e-6 or more from their solution's polynomial, graded preliminary", *(f"\nsolution {i} D {D:.12g}: not known before FAIL" for i, D in new))
    for i, D in {(i, D) for i, D, _ in out if str(i + 1) in curves and D != INF} - {(i, D) for (i, D, m), v in out.items() if v[6] == "solved"}:
        node = sorted(curves[str(i + 1)]["node"], key=lambda r: delta_nodes.x_of(r["D"])); held = max(abs(float(r["Delta"]) - delta_nodes.period(node, r["D"])) for r in curves[str(i + 1)]["held"])
        try: value = delta_nodes.period(node, D)
        except ValueError: continue
        k = next(k for k, r in enumerate(node) if delta_nodes.x_of(r["D"]) >= delta_nodes.x_of(D)); out[i, D, "fit"] = ((0,), f"{value:.12f}", f"{held + max(float(r['error']) for r in node[max(k - 1, 0):k + 1]):.1e}", "fit", "33", "", "solved", "delta_nodes.py")
    best = {}
    for i, D, m in out:
        rank = (out[i, D, m][6] != "solved", out[i, D, m][6] == "not resolved", not (i == 0 and out[i, D, m][7] == "delta_all.csv"), stated_error(out[i, D, m][2]) if i > 0 else 0, ORDER.index(m))
        if (i, D) not in best or rank < best[i, D][0]: best[i, D] = (rank, m)
    with open(TABLE if not mutate else os.devnull, "w", newline="") as f:
        q = csv.writer(f, lineterminator="\n"); q.writerow(["solution", "D", "Delta", "error", "method", "M", "seconds", "grade", "best", "source"])
        q.writerows([i + 1, "inf" if D == INF else f"{D:.12g}", *v[1:7], int(best[i, D][1] == m), v[7]] for (i, D, m), v in sorted(out.items(), key=lambda e: (e[0][0], e[0][1], ORDER.index(e[0][2]))))
    print(len(out), "rows,", len(best), "points")
    return by_method(out, mutate) or int(bool(new))


def published():
    """{D: (Delta, uncertainty, paper)}: the most accurate published value at each D, and {D: our value there by interpolation} where compare_published.py gives one"""
    pub, near = {}, {}; d = os.path.join(HERE, "data"); short = {"EEGJ arXiv:2602.10185": "EEGJ2026", "Bland thesis 2007": "Bland2007"}  # noqa: E702
    for r in read(f"{d}/delta_published_compare.csv"):
        pub.setdefault(float(r["D"]), []).append((Decimal(r["published_unc"]), r["published_Delta"], r["published_ref"]))
        if r["ours_how"].startswith("interp"): near[float(r["D"])] = (r["ours_Delta"], r["ours_err"])
    for r in read(f"{d}/published_lowD_table.csv"):
        if r["quantity"] == "Delta" and r["D"] != "3" and r["source"] in short: pub.setdefault(float(r["D"]), []).append((Decimal(r["err"]), r["value"], short[r["source"]]))
    return {D: (v[1], v[0], v[2]) for D, v in ((D, min(v)) for D, v in pub.items())}, near


def by_method(out, mutate=None):
    """data/solutions_by_method.csv: every solution and D, one column per method; exit 1 when two of our methods disagree or a solved point is missing"""
    points, bad, used, rest = {}, 0, ["RT", "Choptuik", "Gundlach"], ["flow", "fit", "pieces", "series", "inner"]
    for (i, D, m), v in sorted(out.items(), key=lambda e: e[0][2] == "Choptuik"): points.setdefault((i, D), {})[m.split()[0]] = v
    pub, near = published(); far = []
    for D in pub: points.setdefault((0, D), {})
    if mutate == "drop": points.pop(next(k for k in points if k[0] == 1))
    with open(os.path.join(HERE, "data", "solutions_by_method.csv") if not mutate else os.devnull, "w", newline="") as f:
        q = csv.writer(f, lineterminator="\n"); q.writerow(["solution", "D", *used, "other", "other_method", "difference", "published", "paper", "published_less_ours", "note"])
        for (i, D), v in sorted(points.items()):
            both = [v[m] for m in used if m in v]; x = [Decimal(r[1]) for r in both]
            if mutate == "shift" and len(x) > 1: x[0] *= 1 + Decimal("1e-9")
            gap = max(x) - min(x) if x else 0; o = next((m for m in rest if m in v), None); solved = [r for r in both if r[6] == "solved"]
            other = (v[o][1], o) if o else (near[D][0], "interpolated") if not v and D in near else ("", "")
            r = pub.get(D) if i == 0 else None; ours = (next((v[m] for m in ("RT", "Gundlach", "Choptuik") if m in v and v[m][6] == "solved"), [0, other[0]])[1]) if r else ""
            if r and ours: far.append((abs(Decimal(r[0]) - Decimal(ours)), D, r[2]))
            q.writerow([i + 1, "inf" if D == INF else f"{D:.12g}", *[v[m][1] if m in v else "" for m in used], *other, f"{gap:.1e}" if len(x) > 1 else "",
                        *([r[0], r[2], f"{Decimal(r[0]) - Decimal(ours):.1e}" if ours else ""] if r else [""] * 3), "; ".join(f"{m}: {v[m][6]}" for m in [*used, *rest] if m in v and v[m][6] != "solved")])
            if len(solved) > 1 and gap > max([BAR, *[10 * abs(Decimal(r[2])) for r in both if r[2]]]) and len(solved) == len(both): bad += 1; print(f"solution {i + 1} D {D:.12g}: the methods differ by {gap:.1e} FAIL")
            two = [v[m] for m in ("flow", "pieces", "series") if m in v and v[m][6] == "solved"]
            for a, b in itertools.combinations(two, 2):
                apart = abs(Decimal(a[1]) - Decimal(b[1]))
                if apart > max(BAR, *[10 * Decimal(r[2] or 0) for r in (a, b)]): bad += 1; print(f"solution {i + 1} D {D:.12g}: {a[3]} and {b[3]} differ by {apart:.1e} FAIL")
    lost = {(i, D) for i, D, _ in out} - set(points)
    print(len(points), "points,", sum(sum(m in v for m in used) > 1 for v in points.values()), f"solved by two methods or more, {bad} apart by more than {BAR};", len(lost), "solved points missing;",
          f"{len(pub)} published values, the farthest from ours", *(f"{a:.1e} at D {b:g} ({c})" for a, b, c in sorted(far, reverse=True)[:3]))
    return 1 if bad or lost else 0


def main(argv):
    if argv and argv[0] == "table": return table(*argv[1:])
    dest = next((v[6:] for v in argv if v.startswith("--out=")), os.path.join(HERE, "data", "solutions_all_D.svg")); pts = {n: [] for n in NAMES}; lim = {}; open_ = set()
    for r in ({**r, "solution": NAMES[int(r["solution"]) - 1]} for r in read(TABLE) if r["best"] == "1" and r["grade"] != "not resolved"):
        if r["D"] == "inf": lim[r["solution"]] = (float(r["Delta"]), r["grade"])
        else:
            pts[r["solution"]].append((float(r["D"]), float(r["Delta"])))
            if r["grade"] != "solved": open_.add((r["solution"], float(r["D"])))
    base = pts["first"]; top = math.ceil(max(v for n in NAMES for _, v in pts[n]) * 2.08) / 2
    def first(D, base=base):
        k = next((i for i, p in enumerate(base) if p[0] >= D), len(base) - 1); (a, u), (b, v) = base[max(k - 1, 0)], base[k]; return v if a == b else u + (v - u) * (1 / a - 1 / D) / (1 / a - 1 / b)
    def order(D): return ", ".join(str(i + 1) for v, i in sorted(((first(D, pts[n]), i) for i, n in enumerate(NAMES) if pts[n] and pts[n][0][0] <= D <= pts[n][-1][0]), reverse=True))
    svg = Svg(1000); x0, w, END, GAP = 78, 760, 200000, 30; xl = x0 + w + GAP
    def bend(a, b, k=16): return [(1 / (s := (1 - i / k) / (a[0] - 2) + i / k / (b[0] - 2)) + 2, a[1] + (b[1] - a[1]) * i / k) for i in range(1, k + 1)]          # the period is nearly linear in 1/(D - 2)
    def curves(xm, ym, sel, f, step):
        for i, n in enumerate(NAMES):
            keep = [p for p in pts[n] if sel(*p)]; c = COLOR[i]; runs = [keep[:1]]; put_ = []
            for a, b in zip(keep, keep[1:]):
                if b[0] > 10 * a[0]: runs.append([b])
                else: runs[-1] += bend(a, b, max(1, min(16, round(40 * math.log(b[0] / a[0])))))
            for line in runs: len(line) > 1 and svg.add(f'<path d="M{" L".join(f"{xm(a):.1f},{ym(f(a, b)):.1f}" for a, b in line)}" fill="none" stroke="{c}" stroke-width="2"/>')
            for a, b in sorted(keep, key=lambda p: (n, p[0]) in open_):
                if all(abs(xm(a) - q) >= step for q in put_): marker(svg, SHAPE[i], xm(a), ym(f(a, b)), c, f"{n}, D {a:g}: {b:.6f}" + (" (not final)" if (n, a) in open_ else "")); put_.append(xm(a)); (n, a) in open_ and svg.add(f'<circle cx="{xm(a):.1f}" cy="{ym(f(a, b)):.1f}" r="2.2" fill="{SURFACE}" pointer-events="none"/>')
    names = [(str(i + 1), COLOR[i]) for i in range(len(NAMES))]
    y = caption(svg, 16, 26, "Every discretely self-similar solution found so far", "The echoing period by dimension. Marks are solved points (where they are dense, one mark stands for several), a mark with a hole is not final, and dashed lines run to the limit at infinite D."); legend(svg, 985, y + 4, names); y += 26; h = 390
    xm, ym = axes(svg, x0, y, w, h, (3, END, "log"), (1.0, top), "dimension of spacetime D", "echoing period Δ", xfmt=lambda v: "" if v == END else f"{v:,.0f}", yfmt=lambda v: f"{v:.1f}"); svg.line(xl, y, xl, y + h, INK_SOFT); svg.text(xl, y + h + 15, "∞", size=13, fill=INK, anchor="middle"); at = y + h - 14 * len(lim) - 4; svg.text(xl + 12, at - 2, "limit", size=11, fill=INK_SOFT)
    for i, n in enumerate(NAMES):
        if n in lim: v, g = lim[n]; a, b = pts[n][-1] if pts[n] else (0, 0); a and svg.add(f'<path d="M{xm(a):.1f},{ym(b):.1f} L{xl:.1f},{ym(v):.1f}" fill="none" stroke="{COLOR[i]}" stroke-width="1.5" stroke-dasharray="4 4"/>'); marker(svg, SHAPE[i], xl, ym(v), COLOR[i], f"{n}, D = infinity: {v:.6f} ({g})"); at += 14; svg.text(xl + 12, at + 4, f"{i + 1}: {v:.4f}" + ("" if g == "solved" else "*"), size=11, fill=COLOR[i], weight="bold", tabular=True)
    curves(xm, ym, lambda D, v: True, lambda D, v: v, 9); y = caption(svg, 16, y + h + 84, "Toward D = 3", "White rings are published values: Bland 2007 at D 3.02, Martín-García and Gundlach 2003 at D 4, Ecker et al. 2026 at the rest."); y += 8; h = 330
    xm, ym = axes(svg, x0, y, w, h, (2.9, 45, "log"), (1.8, top), "dimension of spacetime D", "echoing period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}"); curves(xm, ym, lambda D, v: D <= 45, lambda D, v: v, 9)
    for r in read(os.path.join(HERE, "data", "published_lowD_marks.csv")): X, Y = xm(float(r["D"])), ym(float(r["Delta"])); svg.add(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="7" fill="none" stroke="{INK}" stroke-width="1.5"><title>{r["ref"]}, D {r["D"]}: {r["Delta"]}</title></circle>')
    a, b = pts["first"][0]; callout(svg, xm(a), ym(b), f"solution 1: {b:.3f} at D {a:.6g}", 40, min(30, ym(1.8) - ym(b) - 14)); a, b = min(p for p in pts["second"] if ("second", p[0]) not in open_); callout(svg, xm(a), ym(b), f"solution 2: {b:.3f} at D {a:.6g}", 40, ym(4.4) - ym(b)); y = caption(svg, 16, y + h + 84, "Where they change order", "The same points, less the first solution's period. " + f"From the longest period down, the order is {order(45)} at D 45 and {order(74)} at D 74."); y += 8; h = 300
    gap = [v - first(D) for n in NAMES for D, v in pts[n] if 44 <= D <= 82]
    xm, ym = axes(svg, x0, y, w, h, (44, 82), (math.floor(20 * min(gap)) / 20, math.ceil(20 * max(gap)) / 20), "dimension of spacetime D", "Δ less Δ of the first", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:+.2f}"); curves(xm, ym, lambda D, v: 44 <= D <= 82, lambda D, v: v - first(D), 9); y += h
    num = [(int(r["solution"]), r["D"]) for r in csv.DictReader(open(os.path.join(HERE, "data", "solutions_all_D.csv")))]; top = max(k for k, d in num if d != "inf"); last = max(k for k, _ in num)
    h = footnote(svg, ["hp/data/solutions_all_D.csv"], None, ["no line is drawn where two points are more than a factor of 10 apart in D", f"3 to {top} stop where solving stopped, not where they end"] + [f"{top + 1} to {last} are solved at infinite D only" if last > top + 1 else f"{last} is solved at infinite D only"] * (last > top), y + 50, REPO); open(dest, "w").write(svg.finish(h))
    print("| solution | lowest D | highest D | points | limit |\n|---|---|---|---|---|"); [print(f"| {n} | {pts[n][0][0]:g} | {pts[n][-1][0]:g} | {len(pts[n])} | {lim.get(n, ('not known', ''))[0]} |") for n in NAMES if pts[n]]
    for n in NAMES[1:]:
        s = [(D, v - first(D)) for D, v in pts[n]]; c = [f"{a[0] + (b[0] - a[0]) * a[1] / (a[1] - b[1]):.2f}" for a, b in zip(s, s[1:]) if a[1] * b[1] < 0]; print(n, "crosses the first at D", ", ".join(c) or "none in the solved range")


if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
