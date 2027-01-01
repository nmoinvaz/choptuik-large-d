"""Decay rate and frequency of the l = 2 distortion of a slightly out-of-round near-critical run at D = 4 (#1335).

    python3 axi_rates.py thin PROFILE.csv solver/matter/data/axi_eps0.01_profile.csv
    python3 solver/matter/axi_rates.py fit solver/matter/data/axi_eps0.01_profile.csv solver/matter/data/axi_eps0.01_rates.csv --check
        (the last flag left off writes the table; also --D 4|3.9|3.8 and --mutate=sign|delta)
    python3 axi_rates.py below WORK PROFILE.csv RATES.csv [--D ...] [--check] [--mutate=sign|delta]

`below` takes u* from the maxima and minima of the run below the threshold alone (WORK/below.csv), so that nothing of
the run on the other side enters, cuts that run's snapshots (WORK/snap.bin) again with it, keeps PROFILE.csv and fits
into RATES.csv.  WORK is the folder axi_families.py left.  RATES.csv is written also when a mark is missed, as one is
at D = 4; the exit code says so.  Its three pairs are

    solver/matter/data/axi_eps0.01_below_profile.csv       solver/matter/data/axi_eps0.01_below_rates.csv
    solver/matter/data/axi_eps0.01_D3.9_below_profile.csv  solver/matter/data/axi_eps0.01_D3.9_below_rates.csv
    solver/matter/data/axi_eps0.01_D3.8_below_profile.csv  solver/matter/data/axi_eps0.01_D3.8_below_rates.csv

The run is that of

    python3 axi_bisect.py BIN solver/matter/data/axi_bisect_eps0.01_per60.csv 0.23975 0.24 --rounds 15 --points 6
                          --procs 6 -- --nl 2 --m 4 --eps 0.01 --per 60 --local 1
    python3 axi_families.py BIN solver/matter/data/axi_bisect_eps0.01_per60.csv WORK TABLE.csv
                            solver/matter/data/axi_eps0.01_envelope.csv

(the bisection was stopped after 13 rounds, at a bracket of 1.1e-14), which leaves PROFILE.csv in WORK.

`thin` keeps x = 0.1, 0.2, ..., 1 of the profile that axi_families.py wrote for the eps = 0.01 family.  `fit` runs
the recurrence fit of axi_shape.py on psi2 and f2 over several windows in tau and lists kappa, omega and the relative
residual of each.  Faster modes are still present early on: the residual falls as the window starts later.  Over the
windows with a residual of at most 0.03, at least four for each field, kappa must be within 0.005 of -0.0174 and
omega within 0.01 of 0.537, the linear values (notes/SCALAR_WAVES.md on wip/i1335-scalarw).  --mutate=sign gives
each field the other parity and --mutate=delta takes a period 10 % long; both must fail.  The table is written only
by a run that passes.

--D 3.9 or 3.8 takes the echo period (hp/data/solutions_all_D.csv) and the linear kappa and omega of that D
(scalar_waves_rates.csv on wip/i1335-scalarw), with kappa within 0.01 and omega within 0.02.  Those two marks were
set before the runs.  The runs, stopped at brackets of 3e-14 (D 3.9) and 6e-14 (D 3.8), are

    python3 axi_bisect.py BIN solver/matter/data/axi_bisect_eps0.01_D3.9_per60.csv 0.24 0.26 --rounds 30 --points 2
                          --procs 2 -- --n 1.9 --nl 2 --m 4 --eps 0.01 --per 60 --local 1
    python3 axi_bisect.py BIN solver/matter/data/axi_bisect_eps0.01_D3.8_per60.csv 0.26 0.3 --rounds 30 --points 2
                          --procs 2 -- --n 1.8 --nl 2 --m 4 --eps 0.01 --per 60 --local 1

then axi_families.py and `thin` as above, into solver/matter/data/axi_eps0.01_D3.9_profile.csv and
solver/matter/data/axi_eps0.01_D3.8_profile.csv, and `fit` into solver/matter/data/axi_eps0.01_D3.9_rates.csv and
solver/matter/data/axi_eps0.01_D3.8_rates.csv.
"""
import csv
import math
import os
import sys

import numpy as np

from axi_critical import extrema
from axi_shape import DELTA, profile, recurrence

# D: echo period, linear kappa and omega, and how close a fit must come to each
LINEAR = {"4": (DELTA, -0.0174, 0.537, 0.005, 0.01), "3.9": (3.45848799765963, 0.0503, 0.8076, 0.01, 0.02),
          "3.8": (3.46589606153139, 0.1289, 1.1187, 0.01, 0.02)}
WINDOWS = [(0.5, 9.75), (1.5, 7.0), (1.5, 9.75), (3.0, 9.75), (3.5, 9.75), (4.0, 9.75), (4.5, 9.75), (5.0, 9.75),
           (4.0, 9.25)]


def rows_of(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def thin(source, out):
    keep = {f"{0.1 * i:g}" for i in range(1, 11)}
    with open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["tau", "x", "psi2", "f2"])
        for r in rows_of(source):
            if f"{float(r['x']):g}" in keep:
                w.writerow([r["tau"], r["x"], r["psi2"], r["f2"]])
    return 0


def fit(source, out, check, mutate, dim, keep=False):
    period, kappa, omega, near_kappa, near_omega = LINEAR[dim]
    rows = rows_of(source)
    xs = sorted({r["x"] for r in rows}, key=float)
    table, failed = [], 0
    for field, sign in (("psi2", -1.0), ("f2", 1.0)):
        series = []
        for x in xs:
            pick = [r for r in rows if r["x"] == x]
            series.append((np.array([float(r["tau"]) for r in pick]), np.array([float(r[field]) for r in pick])))
        good = []
        for lo, hi in WINDOWS:
            k, w, residual, _ = recurrence(series, lo, hi, period * (1.1 if mutate == "delta" else 1.0) / 2,
                                           -sign if mutate == "sign" else sign)
            table.append([field, f"{lo:g}", f"{hi:g}", f"{k:+.4f}", f"{w:.4f}", f"{residual:.4f}"])
            if residual <= 0.03:
                good.append((k, w))
        ok = len(good) >= 4 and all(abs(k - kappa) < near_kappa and abs(w - omega) < near_omega for k, w in good)
        failed += not ok
        span = (f"kappa {min(k for k, _ in good):+.4f} to {max(k for k, _ in good):+.4f}, omega "
                f"{min(w for _, w in good):.4f} to {max(w for _, w in good):.4f}") if good else "no window fits"
        print(f"{'ok  ' if ok else 'FAIL'} {field}: {len(good)} windows with residual <= 0.03, {span}")
    if check:
        with open(out, encoding="utf-8", newline="") as fh:
            stored = list(csv.reader(fh))[1:]
        same = len(stored) == len(table) and all(
            a[:3] == b[:3] and all(abs(float(u) - float(v)) <= 2e-4 for u, v in zip(a[3:], b[3:]))
            for a, b in zip(stored, table))
        failed += not same
        print(f"{'ok  ' if same else 'FAIL'} stored table")
    elif not mutate and (keep or not failed):
        with open(out, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(["field", "tau_lo", "tau_hi", "kappa", "omega", "residual"])
            w.writerows(table)
    return 1 if failed else 0


def below(work, kept, out, check, mutate, dim):
    u = [e[0] for e in extrema(os.path.join(work, "below.csv"))]
    # the last extrema of a dispersing run belong to its dispersal: drop them until two periods agree to 2 %
    while True:
        d = np.diff(u)
        deltas = 2 * np.log(d[:-1] / d[1:])
        if abs(deltas[-1] - deltas[-2]) < 0.02 * DELTA:
            break
        u.pop()
    last = deltas[-2:]
    delta = float(np.mean(last)) if np.ptp(last) < 0.02 * DELTA else DELTA
    q = math.exp(-delta / 2)
    ustar = float(u[-1] + d[-1] * q / (1 - q))
    print(f"run below alone: {len(u)} extrema, u* {ustar:.9f}, follows to tau {-math.log(ustar - u[-1]):.3f}, "
          f"last periods {' '.join(f'{v:.4f}' for v in deltas[-3:])}")
    full = os.path.join(work, "profile_below.csv")
    thinned = os.path.join(work, "profile_below_thin.csv") if check or mutate else kept
    profile([os.path.join(work, "snap.bin"), repr(ustar), full, "--x", ",".join(f"{0.1 * i:g}" for i in range(1, 11))])
    thin(full, thinned)
    return fit(thinned, out, check, mutate, dim, keep=True)


def main():
    mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
    assert mutate in ("", "sign", "delta"), mutate
    argv, dim = sys.argv[1:], "4"
    if "--D" in argv:
        i = argv.index("--D")
        dim = argv.pop(i + 1)
        argv.pop(i)
    argv = [a for a in argv if not a.startswith("--")]
    if len(argv) == 4 and argv[0] == "below":
        return below(argv[1], argv[2], argv[3], "--check" in sys.argv, mutate, dim)
    if len(argv) == 3 and argv[0] == "thin":
        return thin(argv[1], argv[2])
    if len(argv) == 3 and argv[0] == "fit":
        return fit(argv[1], argv[2], "--check" in sys.argv, mutate, dim)
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
