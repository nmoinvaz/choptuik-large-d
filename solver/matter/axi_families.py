"""Near-critical runs of out-of-round data with solver/matter/axi_collapse: threshold, accumulation time, echo and
the distortion in similarity variables (#1335).

    python3 axi_families.py BIN BISECT.csv WORK TABLE.csv ENVELOPE.csv [--eta 2 4 6] [--window 1.5 0.5] [--procs 2] [--min 4] [--own]

BISECT.csv is what axi_bisect.py wrote for one family; its two closest runs are repeated, keeping every step and,
for the one below the threshold, snapshots 0.02 apart in tau = -ln(u* - u). u* comes from the maxima and minima of
the central field, of which the two runs must share at least --min (at least 3). WORK gets the histories, the
snapshots and profile.csv; TABLE.csv gets one row per family with p*, u*, the values of Delta, the largest size of
each distorted field at tau = --eta (in half an echo around it) and kappa, omega of the recurrence fit of
axi_shape.py over tau from --window[0] to the end of the run less --window[1]. ENVELOPE.csv gets the smallest and
largest of each distorted field over 40 values of x = r / (u* - u) up to 1, every 0.04 in tau.

With --own the extrema are those of the run below alone.  That is for a family whose run above ends, at its black
hole, before the two have shared enough of them.
"""
import csv
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from axi_bisect import run
from axi_critical import extrema, rows_of, threshold
from axi_shape import DELTA, profile, recurrence

DTAU = 0.02
XS = [0.025 * i for i in range(1, 41)]
HEAD = ["family", "options", "pstar", "width", "ustar", "deltas", "tau_end", "field", "size_at", "kappa", "omega",
        "residual"]


def shared_extrema(below, above):
    out = []
    for k, (a, b) in enumerate(zip(below, above)):
        gap = a[0] - (below[k - 1][0] if k else 0.0)
        if abs(a[0] - b[0]) > 0.01 * gap:
            break
        out.append(0.5 * (a[0] + b[0]))
    return out


def main():
    argv = sys.argv[1:]
    if len(argv) < 5:
        sys.exit(__doc__)
    binary, bisect, work, table, envelope = argv[:5]

    def values(name, default):
        if name not in argv:
            return default
        i, out = argv.index(name) + 1, []
        while i < len(argv) and not argv[i].startswith("--"):
            out += [float(v) for v in argv[i].split(",")]
            i += 1
        return out

    etas = values("--eta", [2.0, 4.0, 6.0])
    window = values("--window", [1.5, 0.5])
    procs = int(values("--procs", [2])[0])
    os.makedirs(work, exist_ok=True)

    rows = rows_of(bisect)
    lo, hi = threshold(rows)
    opts = rows[-1]["options"].split()
    def end_run(side, p):
        history = os.path.join(work, side + ".csv")
        run(binary, p, [*opts, "--every", "1", "--history", history])
        return extrema(history)

    with ThreadPoolExecutor(procs) as pool:
        found = dict(zip(("below", "above"), pool.map(end_run, ("below", "above"), (lo, hi))))
    # --own: the run below alone, for a family whose run above ends before the critical solution does
    u = [e[0] for e in found["below"]] if "--own" in argv else shared_extrema(found["below"], found["above"])
    if len(u) < int(values("--min", [4])[0]):
        print(f"FAIL only {len(u)} extrema shared by the two sides of the threshold")
        return 1
    d = np.diff(u)
    deltas = 2 * np.log(d[:-1] / d[1:])
    # the period of the last spacings where it is steady, else the round one
    last = deltas[-2:]
    delta = float(np.mean(last)) if len(last) == 2 and np.ptp(last) < 0.02 * DELTA else DELTA
    q = math.exp(-delta / 2)
    ustar = float(u[-1] + d[-1] * q / (1 - q))
    # how far the run below follows the critical solution
    end = -math.log(ustar - u[-1])

    snap = os.path.join(work, "snap.bin")
    run(binary, lo, [*opts, "--snap", snap, "--ustar", repr(ustar), "--dtau", repr(DTAU)])
    prof = os.path.join(work, "profile.csv")
    profile([snap, repr(ustar), prof, "--x", ",".join(f"{x:g}" for x in XS)])
    with open(prof, encoding="utf-8", newline="") as fh:
        data = list(csv.DictReader(fh))
    fields = [k for k in data[0] if k not in ("tau", "x")]

    out = []
    for field in fields:
        series = []
        for x in sorted({r["x"] for r in data}):
            pick = [r for r in data if r["x"] == x]
            series.append((np.array([float(r["tau"]) for r in pick]), np.array([float(r[field]) for r in pick])))
        sizes = []
        for eta in etas:
            inside = [np.abs(v[np.abs(t - eta) <= DELTA / 4]) for t, v in series if eta <= end]
            sizes.append(f"{eta:g}:{max(s.max() for s in inside):.4e}" if inside and all(len(s) for s in inside)
                         else f"{eta:g}:")
        kappa = omega = residual = ""
        a, b = window[0], end - window[1]
        if field != "psi0" and b - a > 1.5 * delta:
            k, w, r, _ = recurrence(series, a, b, delta / 2, -1.0 if field.startswith("psi") else 1.0)
            kappa, omega, residual = f"{k:+.4f}", f"{w:.4f}", f"{r:.2e}"
        out.append([os.path.splitext(os.path.basename(bisect))[0].removeprefix("axi_bisect_"), " ".join(opts), f"{0.5 * (lo + hi):.15g}",
                    f"{(hi - lo) / lo:.2e}", f"{ustar:.9f}", " ".join(f"{v:.4f}" for v in deltas), f"{end:.3f}", field,
                    " ".join(sizes), kappa, omega, residual])
        print(f"{field}: sizes {' '.join(sizes)}  kappa {kappa} omega {omega} residual {residual}")
    name = os.path.splitext(os.path.basename(bisect))[0].removeprefix("axi_bisect_")
    taus = sorted({float(r["tau"]) for r in data})
    picked = []
    for t in taus:
        if not picked or t - picked[-1] >= 0.0399:
            picked.append(t)
    spread = []
    for t in picked:
        if t > end:
            break
        inside = [r for r in data if float(r["tau"]) == t]
        for field in fields[1:]:
            v = [float(r[field]) for r in inside]
            spread.append([name, f"{t:.4f}", field, f"{min(v):.6e}", f"{max(v):.6e}"])
    fresh = not os.path.exists(envelope)
    with open(envelope, "a", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        if fresh:
            w.writerow(["family", "tau", "field", "min", "max"])
        w.writerows(spread)
    new = not os.path.exists(table)
    with open(table, "a", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        if new:
            w.writerow(HEAD)
        w.writerows(out)
    print(f"p* {0.5 * (lo + hi):.12g} u* {ustar:.6f} Delta {' '.join(f'{v:.4f}' for v in deltas)} tau to {end:.2f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
