#!/usr/bin/env python3
"""Periods of solutions 6 and 7 from the flow program (notes/SIXTH_SEVENTH_FLOW.md, #1326).

Run from the repository's root as `python3 solver/newmath/flow67_periods.py CMD DIR`, where DIR is the folder I1326-flow67-dh610 of the
raw-data repository (`git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2`). DIR/runs.csv lists one
solve per row (solution, D, grid, start, log) and DIR/<log> is its log.

  table DIR [--write] [--mutate=period|grid|moved]
        flow67_periods.csv: one row per solution and D, from the logs. A period is accepted when it comes from two grids and from starts
        whose half period was moved to both sides by at least 1e-3 of the period, as in flow_period.py. Its error is the spread of the
        solves, and never below 1e-11 (the time step's error, set by cfl 5). With --mutate, one input is broken and the command must
        then differ from the file: period adds 1e-8 to one solve, grid drops the second grid, moved drops the starts of one side.
  check DIR [--mutate=period|grid|moved]
        exits 1 unless the table made from the logs is flow67_periods.csv, and unless every accepted period is within its error, and the
        stored error of hp/data/solutions_all_D.csv, of the stored period
  plot [--check] [--mutate=period]
        flow67_periods.svg: the stored and the new periods of solutions 5 to 7, from flow67_periods.csv and the stored table; --check exits 1
        when the file is not what the data draws, and with --mutate=period, which moves one new period by 0.01, it must
"""
import csv
import math
import os
import re
import sys
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
STORED = os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv")
OUT = os.path.join(HERE, "flow67_periods.csv")
MOVED = 1e-3  # a start counts as moved when its period is at least this far from the end
FLOOR = 1e-11  # the smallest error quoted: the time step's, at cfl 5
AT_FLOOR = 1e-12  # a solve that stopped at the arithmetic's floor with a residual below this counts as solved
FIELDS = ("solution", "D", "period", "error", "solves", "grids", "step_control", "moved_starts", "accepted", "stored", "stored_method", "stored_error",
          "new_minus_stored", "residual")


def num(text):
    try:
        return float(text)
    except ValueError:
        return math.inf


def read_log(path):
    t = open(path).read()
    first = t.split("\n")[0]
    its = re.findall(r"(?:-> |same matrix: residual )(\S+) .*?period (\S+) next", t)
    end = re.search(r"^SOLVED D \S+ period (\S+)", t, re.M)
    if not its:
        return None
    res, per = its[-1]
    if not end and float(res) > AT_FLOOR:
        return None
    g = dict(re.findall(r"(\w+): ([\d.]+)", first))
    return dict(start_period=float(re.search(r"start period (\S+)", first)[1]), period=end[1] if end else per, residual=res,
                nn=g["nn"], nf=g["nf"], pieces=re.search(r"pieces (\d+)", first)[1],
                step_control=re.search(r"rtol \S+(?: cfl \S+)?", first)[0])


def rows_of(folder):
    rows = []
    for r in csv.DictReader(open(os.path.join(folder, "runs.csv"))):
        s = read_log(os.path.join(folder, r["log"]))
        if s:
            rows.append(dict(r, **s))
    return rows


def mutate(rows, kind):
    if kind == "period":
        rows[0]["period"] = str(Decimal(rows[0]["period"]) + Decimal("1e-8"))
    elif kind == "grid":
        rows = [r for r in rows if r["grid"] != "B"]
    elif kind == "moved":
        rows = [r for r in rows if r["start"] not in ("minus", "plus")]
    elif kind:
        sys.exit(f"--mutate={kind}: unknown")
    return rows


def table(folder):
    rows = mutate(rows_of(folder), KW.get("mutate"))
    stored = {}
    for r in csv.DictReader(open(STORED)):
        k = int(r["solution"]), float(r["D"])
        if r["method"] != "flow" and num(r["error"]) < num(stored[k]["error"] if k in stored else "inf"):
            stored[k] = r
    out = []
    for key in sorted({(int(r["solution"]), float(r["D"])) for r in rows}):
        q = [r for r in rows if (int(r["solution"]), float(r["D"])) == key]
        top = max(q, key=lambda r: (int(r["nn"]), int(r["nf"])))
        p = [Decimal(r["period"]) for r in q]
        moved = [float(r["start_period"]) - float(top["period"]) for r in q]
        both = all(any(x * m >= MOVED for m in moved) for x in (1, -1))
        grids = len({(r["nn"], r["nf"]) for r in q})
        error = max(max(p) - min(p), Decimal(FLOOR))
        s = stored.get(key)
        out.append(dict(zip(FIELDS, (
            key[0], f"{key[1]:g}", f"{Decimal(top['period']):f}"[:18], f"{error:.1e}", len(q), grids,
            "; ".join(sorted({r["step_control"] for r in q})),
            " ".join(sorted(f"{m:+.0e}" for m in moved if abs(m) >= MOVED)) or "no", "yes" if grids >= 2 and both else "no",
            *((s["Delta"], s["method"], s["error"], f"{Decimal(top['period']) - Decimal(s['Delta']):.2e}") if s else ("",) * 4),
            top["residual"]))))
    return out


def write(rows, path):
    with open(path, "w", newline="") as o:
        w = csv.DictWriter(o, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def check(folder):
    new = table(folder)
    old = list(csv.DictReader(open(OUT)))
    ok = [{k: str(v) for k, v in r.items()} for r in new] == old
    print("flow67_periods.csv", "is the table of the logs" if ok else "differs from the table of the logs")
    for r in new:
        if r["accepted"] == "yes" and r["stored"]:
            tol = max(float(r["error"]), float(r["stored_error"]))
            if abs(float(r["new_minus_stored"])) > tol:
                print(f"solution {r['solution']} D {r['D']}: {r['new_minus_stored']} from the stored period, error {tol:.1e}")
                ok = False
    return ok


def plot():
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    import data_graphs as G
    import solution_colors
    ink, soft = G.INK, G.INK_SOFT
    C = solution_colors.ramp([1, 2, 3, 4, 5, 6, 7])
    old = [(int(r["solution"]), float(r["D"]), float(r["Delta"])) for r in csv.DictReader(open(STORED)) if r["best"] == "1" and 5 <= int(r["solution"]) <= 7 and math.isfinite(float(r["D"]))]
    new = [(int(r["solution"]), float(r["D"]), float(r["period"]), r["accepted"] == "yes", float(r["new_minus_stored"] or 0))
           for r in csv.DictReader(open(OUT))]
    if KW.get("mutate") == "period":
        new[0] = (new[0][0], new[0][1], new[0][2] + .01, *new[0][3:])
    svg = G.Svg(1100)
    y0 = G.caption(svg, 16, 26, "Solutions 5 to 7: the flow program's periods lie on the stored curves",
                   "Left: the stored periods (small dots) and the new ones (large). Right: new minus stored, filled when accepted.")
    t, H = y0 + 52, 430
    lo, hi = min(p[1] for p in old) - .3, max(p[1] for p in old) + .3
    top = max(p[2] for p in old) * 1.05
    X, Y = G.axes(svg, 76, t, 430, H, (lo, hi), (0, top), "spacetime dimension D", "period", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for k, D, d in old:
        svg.add(f'<circle cx="{X(D):.1f}" cy="{Y(d):.1f}" r="3" fill="{C[k]}"><title>solution {k}, D {D:g}, stored: {d:.10f}</title></circle>')
    for k, D, d, acc, _ in new:
        svg.add(f'<circle cx="{X(D):.1f}" cy="{Y(d):.1f}" r="7" fill="{C[k] if acc else "none"}" stroke="{C[k]}" stroke-width="2">'
                f'<title>solution {k}, D {D:g}, new: {d:.13f}</title></circle>')
    sel = [n for n in new if n[4] != 0]
    mag = max([abs(n[4]) for n in sel] + [1e-12])
    X2, Y2 = G.axes(svg, 640, t, 430, H, (lo, hi), (-mag * 1.3, mag * 1.3), "spacetime dimension D", "new minus stored", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.0e}")
    svg.line(X2(lo), Y2(0), X2(hi), Y2(0), ink, 1.5)
    for k, D, d, acc, diff in sel:
        svg.add(f'<circle cx="{X2(D):.1f}" cy="{Y2(diff):.1f}" r="7" fill="{C[k] if acc else "none"}" stroke="{C[k]}" stroke-width="2">'
                f'<title>solution {k}, D {D:g}: {diff:+.2e}</title></circle>')
    for i, k in enumerate(sorted({n[0] for n in new} | {5})):
        svg.add(f'<circle cx="{X(hi - 1.4):.1f}" cy="{Y(top * .95) + 22 * i:.1f}" r="6" fill="{C[k]}"/>')
        svg.text(X(hi - 1.4) + 12, Y(top * .95) + 22 * i + 5, f"solution {k}", size=13, fill=ink)
    h = G.footnote(svg, ["flow67_periods.csv, hp/data/solutions_all_D.csv, #1326"], None, ["numerical evidence"], t + H + 60,
                   "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "flow67_periods.svg")
    if "check" in KW:
        return open(out).read() == text
    open(out, "w").write(text)
    return True


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else ""
    if cmd == "table" and len(ARGS) == 2:
        rows = table(ARGS[1])
        if "write" in KW:
            write(rows, OUT)
        for r in rows:
            print(" ".join(f"{k}={r[k]}" for k in FIELDS))
        sys.exit(0)
    if cmd == "check" and len(ARGS) == 2:
        sys.exit(0 if check(ARGS[1]) else 1)
    if cmd == "plot":
        sys.exit(0 if plot() else 1)
    sys.exit(__doc__)
