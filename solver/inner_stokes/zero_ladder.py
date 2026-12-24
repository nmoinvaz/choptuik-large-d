#!/usr/bin/env python3
"""The ladder of echoing solutions at D = infinity (#1326): the zeros of the selection rule at M = 7, one per k, with
x_k = A_k^2, w_k = omega/omega_inf and Delta_k = 1.6438937454 / w_k, and fits of x, w and Delta against k, each zero left
out in turn and forecast by the others.

    python3 zero_ladder.py [--M=7|5] [--z3_m5=A,w] [--write] [--mutate=point] [--plant] [--bar=1e-2]
        --M=5       the M = 5 zeros instead: the four known ones (Z1's from HARMONY.md's table, six digits) and the fifth
                    from --z3_m5 (the located one, `third_zero.py locate`); --M=7 (default) reads the M = 7 tables
        --write     writes data/zero_ladder.csv (M, k, zero, source, A, x, w, delta, dx, dw, ddelta; the d columns are the
                    differences from the zero below): the M = 7 rows, then the M = 5 rows when --z3_m5 is given
        the models, fixed before the data of the fifth zero: P2 and P3 (polynomials of degree 2 and 3 in k) and LN
        (a + b k + c ln(k + 1)), each fitted by la.lstsq (double-double, rounded once to float64) to the other zeros
        the score of a model for x, w or Delta: its largest leave-one-out error in units of the mean spacing of that
        quantity; "law" when the score is at most --bar (default 1e-2). Each quantity has its own score, since Delta is
        constant / w and can't follow the same model as w
        --mutate=point  moves the zero k = 2 by 1e-3 in x and in w before the fits and exits 1 if the scores of the models
                        change (any model that passed the bar must also fail it); 1e-3 is far below the bar of 1e-2
                        spacings, so when no model is a law the bar itself cannot catch it, and the change does
        --plant         puts x and w on a cubic in k near the table's zeros: P3 must then be a law for both (exit 0), and
                        with --mutate=point no longer for w (exit 1)
    Exit 0 if some model is a law for some quantity, 3 if none is (the result is then the table of scores).
    data/zero_ladder.csv is written by
        python3 zero_ladder.py --M=5 --z3_m5=5.455002685,1.362650708 --write      (exit 3: no model is a law)
Needs multidouble (requirements-dd.txt) for la.py."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "proof")))
import numpy as np  # noqa: E402

DATA = os.path.join(HERE, "data")
OUT = os.path.join(DATA, "zero_ladder.csv")
DELTA_NUM = 1.6438937454
MODELS = {
    "P2": (3, lambda k: [np.ones_like(k), k, k * k]),
    "P3": (4, lambda k: [np.ones_like(k), k, k * k, k ** 3]),
    "LN": (3, lambda k: [np.ones_like(k), k, np.log(k + 1.0)]),
}


M5_HARMONY = [("Z1", "HARMONY.md table, M = 5 (six digits)", 4.361740, 1.195529),
              ("Z2", "stored M = 5 zero of #1326, third_zero_zeros.csv's start", 4.944904781, 1.281204291)]


def table5(z3):
    """(zero name, source, A, w) at M = 5, k = 0.."""
    rows = []
    for r in csv.DictReader(open(os.path.join(DATA, "second_zero_by_M.csv"))):
        if r["zero"] == "known" and r["M"] == "5" and "(stored)" in r["method"]:
            rows.append(("known", "second_zero_by_M.csv, M 5", float(r["A"]), float(r["w_over_winf"])))
        if r["zero"] == "second" and r["M"] == "5" and r["method"].startswith("multiprecision Newton"):
            rows.append(("second", "second_zero_by_M.csv, M 5, radius 0.12", float(r["A"]), float(r["w_over_winf"])))
    rows += M5_HARMONY
    if z3:
        rows.append(("Z3", "third_zero.py locate, M 5, radius 0.12", z3[0], z3[1]))
    return rows


def table():
    """(zero name, source, A, w) at M = 7, k = 0.."""
    rows = []
    for r in csv.DictReader(open(os.path.join(DATA, "zeros_by_M.csv"))):
        if r["M"] == "7":
            rows.append(("known", "zeros_by_M.csv, M 7", float(r["A"]), float(r["w_over_winf"])))
    for r in csv.DictReader(open(os.path.join(DATA, "second_zero_by_M.csv"))):
        if r["zero"] == "second" and r["M"] == "7" and r["radius"] == "0.10":
            rows.append(("second", "second_zero_by_M.csv, M 7, radius 0.10", float(r["A"]), float(r["w_over_winf"])))
    for r in csv.DictReader(open(os.path.join(DATA, "third_zero_zeros.csv"))):
        if r["xi1"] == "0.12" and r["verdict"] == "CONFIRMED":
            rows.append((r["zero"], "third_zero_zeros.csv, radius 0.12", float(r["A"]), float(r["w_over_winf"])))
    return rows


def fit(k, y, mname):
    import la
    p, cols = MODELS[mname]
    a = np.array(cols(k), dtype=np.float64).T
    return np.asarray(la.lstsq(a, y, cov=False).x, dtype=np.float64).ravel()


def predict(mname, c, k):
    return float(sum(ci * float(col[0]) for ci, col in zip(c, MODELS[mname][1](np.array([float(k)])))))


def scores(k, qs):
    """per model and quantity: the leave-one-out errors in spacings (None where too few points remain)"""
    out = {}
    n = len(k)
    for m, (npar, _) in MODELS.items():
        if n - 1 < npar:
            continue
        for qn, y in qs.items():
            sp = (y[-1] - y[0]) / (n - 1)
            e = []
            for j in range(n):
                keep = [i for i in range(n) if i != j]
                c = fit(k[keep], y[keep], m)
                e.append((predict(m, c, k[j]) - y[j]) / sp)
            out[(m, qn)] = e
    return out


def run(rows, bar):
    k = np.arange(len(rows), dtype=np.float64)
    x = np.array([r[2] ** 2 for r in rows])
    w = np.array([r[3] for r in rows])
    qs = {"x": x, "w": w, "delta": DELTA_NUM / w}
    sc = scores(k, qs)
    return qs, sc, {key: max(abs(v) for v in e) for key, e in sc.items()}


def main():
    argv = sys.argv[1:]
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in argv if a.startswith("--"))
    bar = float(o.get("bar", 1e-2))
    z3 = tuple(float(v) for v in o["z3_m5"].split(",")) if "z3_m5" in o else None
    Mn = int(o.get("M", 7))
    rows = table5(z3) if Mn == 5 else table()
    if len(rows) < 4:
        sys.exit(f"only {len(rows)} zeros in the tables, need at least 4")
    if "plant" in o:
        cubic = [(7.4 + 6.1 * i - 0.2 * i ** 2 + 0.01 * i ** 3, 1.0 + 0.1 * i - 0.004 * i ** 2) for i in range(len(rows))]
        rows = [(r[0], "planted", math.sqrt(x), w) for r, (x, w) in zip(rows, cubic)]
    base = run(rows, bar)[2]
    if o.get("mutate") == "point":
        rows = [(a, b, A, ww) for (a, b, A, ww) in rows]
        n, s, A, ww = rows[2]
        x, ww = A * A + 1e-3, ww + 1e-3
        rows[2] = (n, s, math.sqrt(x), ww)
    elif "mutate" in o:
        sys.exit(f"unknown mutation {o['mutate']}")
    qs, sc, worst = run(rows, bar)
    print(f"{len(rows)} zeros at M = {Mn}: " + ", ".join(f"{r[0]} (A {r[2]:.6f}, w {r[3]:.6f})" for r in rows))
    for (m, qn), e in sc.items():
        print(f"  {m:2s} {qn:5s} leave-one-out error in spacings: " + " ".join(f"{v:+.2e}" for v in e))
    for m, v in worst.items():
        print(f"model {m[0]:2s} for {m[1]:5s}: score {v:.3e} (without the mutation {base[m]:.3e}), bar {bar:.0e}: "
              f"{'law' if v <= bar else 'not a law'}")
    if "write" in o and "mutate" not in o and "plant" not in o:
        write(z3)
    if o.get("mutate") == "point":
        change = {m: worst[m] - base[m] for m in worst}
        print("control: change of each model's score by moving zero k = 2 by 1e-3 in x and in w: "
              + ", ".join(f"{m} {q} {c:+.2e}" for (m, q), c in change.items()))
        passed = [m for m in worst if base[m] <= bar]
        broke = [m for m in passed if worst[m] > bar]
        if not passed:
            print("no model is a law at this bar, so the bar cannot fail; the mutation is detected by the change of the scores")
        return 1 if broke or any(abs(c) > 1e-6 for c in change.values()) else 0
    return 0 if any(v <= bar for v in worst.values()) else 3


def write(z3):
    with open(OUT, "w", newline="") as f:
        cw = csv.writer(f, lineterminator="\n")
        cw.writerow(["M", "k", "zero", "source", "A", "x", "w_over_winf", "delta", "dx", "dw", "ddelta"])
        for Mn, rows in ((7, table()), (5, table5(z3) if z3 else [])):
            x = [r[2] ** 2 for r in rows]
            w = [r[3] for r in rows]
            for i, r in enumerate(rows):
                d = (lambda a, b: "" if i == 0 else f"{a - b:.10f}")
                cw.writerow([Mn, i, r[0], r[1], f"{r[2]:.10f}", f"{x[i]:.10f}", f"{r[3]:.10f}", f"{DELTA_NUM / r[3]:.10f}",
                             d(x[i], x[i - 1]), d(w[i], w[i - 1]), d(DELTA_NUM / w[i], DELTA_NUM / w[i - 1])])
    print(f"wrote {OUT}")


if __name__ == "__main__":
    sys.exit(main())
