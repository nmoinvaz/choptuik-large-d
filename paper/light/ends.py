"""Where each kind of disturbance of Choptuik's solution starts to grow, from the tables of solver/newmath; used by make_values.py and plot_figures.py."""
import csv
from pathlib import Path

NEW = Path(__file__).resolve().parents[2] / "solver/newmath"


def rows(f): return list(csv.DictReader(x for x in open(NEW / f, newline="", encoding="utf-8") if x[0] != "#"))


def round_type():
    """field and metric together: the zero of the highest degree stored"""
    out = {}
    for r in rows("scalar_waves_cross.csv"):
        z = r["D_zero_cubic"] or r["D_zero_quadratic"] or r["D_zero_linear"]
        if r["grid"] == "base" and r["set"] == "m1" and z: out[int(r["l"])] = float(z)
    return out


def rotation():
    """the zero of the cubic through the four solved rates around the change of sign"""
    rate, out = {}, {}
    for r in rows("vector_waves_rates.csv"):
        if r["rank"] == "1" and not r["mutate"]: rate.setdefault(int(r["l"]), {})[float(r["D"])] = float(r["re"])
    for l in (2, 3, 4, 6, 8, 12, 16):
        q = sorted(rate[l].items()); i = next(i for i in range(len(q) - 1) if q[i][1] > 0 > q[i + 1][1]); p = q[i - 1:i + 3]; lo, hi = q[i][0], q[i + 1][0]

        def f(x):
            s = 0
            for a, (u, v) in enumerate(p):
                for b, (w, _) in enumerate(p): v *= (x - w) / (u - w) if a != b else 1
                s += v
            return s
        for _ in range(60): m = (lo + hi) / 2; lo, hi = (m, hi) if f(m) > 0 else (lo, m)
        out[l] = lo
    return out


def test_field(): return {int(r["l"]): float(r["D_end_solved"]) for r in rows("ring_map_growth.csv") if r["D_end_solved"]} | {int(r["l"]): float(r["D_end_linear"]) for r in rows("vector_waves_ends.csv") if r["type"] == "test" and r["l"] in ("3", "6", "12")}


def ring_end(): return next(float(r["D_meet"]) for r in rows("ring_map_merger.csv") if r["solution"] == "1")
