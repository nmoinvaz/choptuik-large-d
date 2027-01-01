#!/usr/bin/env python3
"""grid_rates.py: do the complex rates that move with the grid sit at one kink exponent per grid? (#1326; notes/KINK_RATE.md)

    grid_rates.py table [--write=FILE.csv] [--extra=FILE.csv ...] [--solutions=4,5,6] [--tol=0.01] [--mutate=drop|sign|a|grid]
    grid_rates.py check [same options]                exit 1 unless the grids agree, and 1 on each mutation

A kink |1 - X|^s of the field has the rate n/2 - a s (notes/KINK_RATE.md), with a the rate at which light rays leave the light
cone. A grid that holds analytic functions holds the kink only up to some least smooth exponent, so a complex rate that
moves with the grid should have (n/2 - Re rate)/a = s_eff equal for every solution on that grid. The data are the complex
pairs (phase between 0.05 and 3.1) of growth_flow.csv (states s<k>_4_G<j>, a = the rate of the list that is nearest kappa/h
of flow_period_cone.csv) and of growth_low_d.csv and --extra files of the same columns (grid = the grid string, a =
cone_rate). The table lists each pair's s_eff; a pair is matched when another solution on the same grid has a pair within
--tol. check passes when the listed grids of two solutions or more have matches and the mismatched control pairs do not.
--mutate=drop leaves out the n/2, sign takes n/2 + Re, a scales one solution's a by 1.02, grid swaps the grid labels of solution 6."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NEW = os.path.dirname(HERE)
KW = {}
for a in sys.argv[1:]:
    if a.startswith("--"):
        k, _, v = a[2:].partition("=")
        KW.setdefault(k, []).append(v)
MUT = (KW.get("mutate") or [None])[0]
TOL = float((KW.get("tol") or ["0.01"])[0])
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def read(name):
    return list(csv.DictReader(open(name if os.path.isabs(name) or os.path.exists(name) else os.path.join(NEW, name))))


def s_eff(half_n, re, a):
    if MUT == "drop":
        half_n = 0.0
    if MUT == "sign":
        re = -re
    return (half_n - re) / a


def pairs():
    """rows (source, solution, grid, D, a, Re, Im, s_eff) of the complex pairs"""
    want = set((KW.get("solutions") or ["4,5,6"])[0].split(","))
    cone = {r["solution"]: r for r in read("flow_period_cone.csv") if r["D"] == "4"}
    per = {r["solution"]: r for r in read("flow_period.csv") if r["D"] == "4"}
    out = []
    by_state = {}
    for r in read("growth_flow.csv"):
        if r["D"] == "4" and r["solution"] in want and "_G" in r["state"]:
            by_state.setdefault((r["solution"], r["state"]), []).append(r)
    for (sol, state), rows in sorted(by_state.items()):
        kh = float(cone[sol]["kappa"]) / (float(per[sol]["period"]) / 2)
        a = min((float(r["rate"]) for r in rows if float(r["phase"]) == 0), key=lambda v: abs(v - kh))
        assert abs(a - kh) < 1e-3 * kh, (state, a, kh)
        for r in rows:
            ph = float(r["phase"])
            if 0.05 < ph < 3.1:
                out.append(("growth_flow", sol, state.rsplit("_", 1)[1], 4.0, a, float(r["rate"]), ph))
    files = ["growth_low_d.csv"] + KW.get("extra", [])
    for fn in files:
        for r in read(fn):
            ph = float(r["phase"])
            if r["solution"] in want and float(r["D"]) == 4.0 and 0.05 < ph < 3.1:
                out.append((os.path.basename(fn), r["solution"], r["grid"], 4.0, float(r["cone_rate"]), float(r["rate"]), ph))
    seen, rows = set(), []
    for src, sol, grid, D, a, re, ph in out:
        if MUT == "a" and sol == "5":
            a *= 1.02
        if MUT == "grid" and sol == "6":
            grid = {"G2": "G3", "G3": "G2", "d": "e", "e": "d"}.get(grid, grid)
        key = (src, sol, grid, round(re, 9), round(ph, 6))
        if key in seen:
            continue
        seen.add(key)
        rows.append(dict(src=src, sol=sol, grid=grid, a=a, re=re, im=ph, s=s_eff((D - 2) / 2, re, a)))
    return rows


def key_grid(r):
    """growth_flow's G2 and growth_low_d's grid strings are different grids: the group is (program, grid)"""
    return (r["src"] if r["src"] == "growth_flow" else "growth_low_d", r["grid"])


def groups(rows):
    g = {}
    for r in rows:
        g.setdefault(key_grid(r), []).append(r)
    return g


def analyse(rows):
    """returns (matched, total over grids of two solutions or more, mismatched control matches)"""
    g = groups(rows)
    matched = total = 0
    lines = []
    for k, rs in sorted(g.items()):
        sols = sorted({r["sol"] for r in rs})
        if len(sols) < 2:
            continue
        for r in rs:
            others = [o for o in rs if o["sol"] != r["sol"]]
            best = min(others, key=lambda o: abs(o["s"] - r["s"]))
            ok = abs(best["s"] - r["s"]) < TOL
            total += 1
            matched += ok
            lines.append((k, r, best, ok))
    return matched, total, lines


def control(rows):
    """pairs of a solution against the other solutions' pairs of another grid of the same program"""
    g = groups(rows)
    hits = n = 0
    for (p, grid), rs in g.items():
        for (p2, grid2), rs2 in g.items():
            if p2 != p or grid2 == grid:
                continue
            for r in rs:
                for o in rs2:
                    if o["sol"] != r["sol"]:
                        n += 1
                        hits += abs(o["s"] - r["s"]) < TOL
    return hits, n


def show(rows):
    print("program,grid,solution,a,Re,Im,s_eff")
    for r in sorted(rows, key=lambda r: (key_grid(r), r["sol"], r["s"])):
        print(f"{key_grid(r)[0]},{key_grid(r)[1]},{r['sol']},{r['a']:.6f},{r['re']:+.6f},{r['im']:.4f},{r['s']:.4f}")


def main():
    rows = pairs()
    if ARGS == ["table"]:
        show(rows)
        if KW.get("write"):
            with open(KW["write"][0], "w", newline="") as fh:
                w = csv.writer(fh, lineterminator="\n")
                w.writerow(["program", "grid", "solution", "a", "re", "im", "s_eff"])
                for r in sorted(rows, key=lambda r: (key_grid(r), r["sol"], r["s"])):
                    w.writerow([key_grid(r)[0], key_grid(r)[1], r["sol"], f"{r['a']:.6f}", f"{r['re']:+.9f}", f"{r['im']:.6f}", f"{r['s']:.4f}"])
        matched, total, lines = analyse(rows)
        print(f"\n{matched} of {total} pairs of grids with two solutions or more have a partner within {TOL} in s_eff")
        for k, r, b, ok in lines:
            print(f"  {k[1]} s{r['sol']} {r['s']:.4f} -> s{b['sol']} {b['s']:.4f} ({b['s'] - r['s']:+.4f}) {'match' if ok else ''}")
        hits, n = control(rows)
        print(f"control: {hits} of {n} pairs across different grids of one program fall within {TOL}")
        return 0
    if ARGS == ["check"]:
        matched, total, _ = analyse(rows)
        hits, n = control(rows)
        ok = total > 0 and matched >= 2 and matched / total >= 0.5 and hits / max(n, 1) <= 0.15
        print(f"{matched} of {total} pairs matched, control {hits} of {n}")
        print("grid_rates:", "passed" if ok else "FAILED")
        return 0 if ok else 1
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
