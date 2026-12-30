"""Echo period and mass exponent of round critical collapse at D = 4 from runs of solver/matter/axi_collapse (#1335).

    python3 axi_critical.py points BIN BISECT.csv POINTS.csv [--count K] [--procs P] -- run options of axi_collapse
    python3 axi_critical.py ends BIN BISECT.csv EXTREMA.csv -- run options of axi_collapse
    python3 axi_critical.py fit BISECT.csv POINTS.csv EXTREMA.csv FIT.csv [--check] [--mutate=extrema|pstar]

`points` runs amplitudes spaced evenly in ln(p* - p) below the threshold that BISECT.csv brackets (axi_bisect.py).
`ends` repeats the two runs that bracket it, keeping every step, and lists the maxima and minima of the central
field.  `fit` reads the echo period from the spacing of those extrema, Delta = 2 ln(d_k / d_k+1), and the exponent
from -ln max|d psi/dr at the center| = A + gamma ln(p* - p) + a sine of period Delta / (2 gamma), which is half the
logarithm of the largest central curvature.  Extrema are used and not zeros because the massless field may carry a
constant, which the data fix and which moves successive zeros alternately one way and the other; `center_offset`
is that constant.  `fit` exits 1 with a FAIL line unless Delta is within 1 % of 3.445452402 over two echoes and
gamma within 0.01 of 0.374.  --mutate=extrema drops every other extremum and --mutate=pstar moves p* by 1e-5 of
itself; both must fail.

Tables kept in the repository: solver/matter/data/axi_round_bisect.csv, solver/matter/data/axi_round_points.csv,
solver/matter/data/axi_round_extrema.csv and solver/matter/data/axi_round_fit.csv, and at 90 nodes per e-folding
solver/matter/data/axi_round_per90_bisect.csv, solver/matter/data/axi_round_per90_points.csv,
solver/matter/data/axi_round_per90_extrema.csv and solver/matter/data/axi_round_per90_fit.csv.
"""
import csv
import math
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from axi_bisect import HEAD, run

DELTA, GAMMA = 3.445452402, 0.374


def rows_of(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def threshold(rows):
    """The largest amplitude that dispersed and the smallest above it that collapsed."""
    lo = max(float(r["p"]) for r in rows if r["verdict"] == "dispersed")
    hi = min(float(r["p"]) for r in rows if r["verdict"].startswith("black_hole") and float(r["p"]) > lo)
    return lo, hi


def points(argv, opts):
    binary, bisect, out = argv[:3]
    count = int(argv[argv.index("--count") + 1]) if "--count" in argv else 40
    procs = int(argv[argv.index("--procs") + 1]) if "--procs" in argv else 7
    lo, hi = threshold(rows_of(bisect))
    pstar = 0.5 * (lo + hi)
    near = max(30 * (hi - lo), 3e-10 * pstar)
    far = 3e-3 * pstar
    ps = [pstar - near * (far / near) ** (i / (count - 1)) for i in range(count)]
    with ThreadPoolExecutor(procs) as pool, open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, HEAD, lineterminator="\n")
        w.writeheader()
        for row in pool.map(lambda p: run(binary, p, opts), ps):
            w.writerow(row)
    print(f"{count} runs, p* - p from {near:.2e} to {far:.2e}")
    return 0


def extrema(path):
    """Maxima and minima of the central field in a history file: where its slope changes sign, |psi| > 0.05."""
    d = np.loadtxt(path, delimiter=",", skiprows=1, usecols=(0, 4))
    u, psi = d[:, 0], d[:, 1]
    mid = 0.5 * (u[1:] + u[:-1])
    slope = np.diff(psi) / np.diff(u)
    found = []
    for i in range(1, len(slope)):
        if (slope[i] > 0) != (slope[i - 1] > 0) and abs(psi[i]) > 0.05:
            at = mid[i - 1] - slope[i - 1] * (mid[i] - mid[i - 1]) / (slope[i] - slope[i - 1])
            found.append((float(at), float(psi[i])))
    return found


def ends(argv, opts):
    binary, bisect, out = argv[:3]
    with tempfile.TemporaryDirectory() as tmp, open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["side", "p", "k", "u", "psi0"])
        for side, p in zip(("below", "above"), threshold(rows_of(bisect))):
            history = os.path.join(tmp, side + ".csv")
            subprocess.run([binary, "run", "--p", repr(p), "--every", "1", "--history", history, *opts],
                           capture_output=True, check=True)
            found = extrema(history)
            w.writerows([side, repr(p), k + 1, f"{u:.12f}", f"{v:.9f}"] for k, (u, v) in enumerate(found))
            print(f"{side}: {len(found)} extrema")
    return 0


def fit(argv, mutate):
    bisect, pts, extreme, out = argv[:4]
    b = rows_of(bisect)
    lo, hi = threshold(b)
    pstar = 0.5 * (lo + hi)
    if mutate == "pstar":
        pstar *= 1 + 1e-5
    failed, table = [], []

    def note(quantity, value, unc=""):
        table.append([quantity, f"{value:.10g}", unc if unc == "" else f"{unc:.3g}"])

    def check(label, ok, detail):
        print(f"{'ok  ' if ok else 'FAIL'} {label}: {detail}", flush=True)
        if not ok:
            failed.append(label)

    note("pstar", pstar, 0.5 * (hi - lo))

    # extrema shared by the closest run on each side: beyond them the two part and the solution is not critical
    side = {name: [(float(r["u"]), float(r["psi0"])) for r in rows_of(extreme) if r["side"] == name]
            for name in ("below", "above")}
    shared = []
    for k, (x, y) in enumerate(zip(side["below"], side["above"])):
        gap = x[0] - (side["below"][k - 1][0] if k else 0.0)
        if abs(x[0] - y[0]) > 0.01 * gap:
            break
        shared.append((0.5 * (x[0] + y[0]), 0.5 * (x[1] + y[1])))
    if mutate == "extrema":
        shared = shared[::2]
    u = [e[0] for e in shared]
    d = np.diff(u)
    deltas = 2 * np.log(d[:-1] / d[1:])
    for k, (at, value) in enumerate(shared):
        note(f"extremum_{k + 1}", at)
        note(f"psi_at_extremum_{k + 1}", value)
    for k, v in enumerate(deltas):
        note(f"delta_from_extrema_{k + 1}", v)
    q = d[-1] / d[-2] if len(d) > 1 else float("nan")
    note("ustar", u[-1] + d[-1] * q / (1 - q) if len(d) > 1 else float("nan"))
    if len(shared) > 5:
        means = [0.5 * (a[1] + b[1]) for a, b in zip(shared[-4:], shared[-3:])]
        note("center_offset", float(np.mean(means)), 0.5 * (max(means) - min(means)))
    good = [bool(abs(v / DELTA - 1) < 0.01) for v in deltas]
    # two echoes: four half periods in a row, that is three consecutive values of Delta
    run_of = max((len(s) for s in "".join("y" if g else " " for g in good).split()), default=0)
    check("echo period over two echoes", run_of >= 3,
          f"{len(shared)} extrema, Delta from successive spacings " + " ".join(f"{v:.4f}" for v in deltas))

    data = [(math.log(pstar - float(r["p"])), -math.log(float(r["tmax"]))) for r in rows_of(pts)
            if r["verdict"] == "dispersed" and float(r["p"]) < pstar]
    x, y = np.array(data).T

    def solve(period, mask):
        w = 2 * math.pi / period
        a = np.stack([np.ones(mask.sum()), x[mask], np.sin(w * x[mask]), np.cos(w * x[mask])], 1)
        c = np.linalg.lstsq(a, y[mask], rcond=None)[0]
        return c, float(np.sqrt(np.mean((a @ c - y[mask]) ** 2)))

    def best(mask):
        grid = np.linspace(3.0, 7.0, 4001)
        period = min(grid, key=lambda p: solve(p, mask)[1])
        c, rms = solve(period, mask)
        return c, rms, period

    everything = np.ones(len(x), bool)
    c, rms, period = best(everything)
    # the spread over fits that leave out the nearest or the farthest quarter of the range
    cut = np.quantile(x, [0.25, 0.75])
    others = [best(x > cut[0])[0][1], best(x < cut[1])[0][1]]
    spread = max(abs(v - c[1]) for v in others)
    note("gamma", c[1], spread)
    note("period_in_ln_p", period)
    note("delta_from_period", 2 * c[1] * period)
    note("fit_rms", rms)
    note("points_fitted", len(x))
    note("ln_pstar_minus_p_min", x.min())
    note("ln_pstar_minus_p_max", x.max())
    check("mass exponent", abs(c[1] - GAMMA) < 0.01,
          f"gamma = {c[1]:.4f} (fit ranges differ by {spread:.4f}), period {period:.3f}, rms {rms:.3f}")

    if "--check" in argv:
        with open(out, encoding="utf-8", newline="") as fh:
            stored = {r[0]: float(r[1]) for r in list(csv.reader(fh))[1:]}
        same = all(k in stored and abs(float(v) - stored[k]) <= 1e-6 * max(1, abs(stored[k])) for k, v, _ in table)
        check("stored table", same and len(stored) == len(table), "matches to 1e-6")
    elif not mutate:
        os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
        with open(out, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(["quantity", "value", "plus_minus"])
            w.writerows(table)
    print("FAIL: " + "; ".join(failed) if failed else "all checks passed")
    return 1 if failed else 0


def main():
    mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
    assert mutate in ("", "extrema", "pstar"), mutate
    argv = [a for a in sys.argv[2:] if not a.startswith("--mutate=")]
    if sys.argv[1] in ("points", "ends"):
        cut = argv.index("--")
        return {"points": points, "ends": ends}[sys.argv[1]](argv[:cut], argv[cut + 1:])
    if sys.argv[1] == "fit":
        return fit(argv, mutate)
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
