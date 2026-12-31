"""Near-critical collapse of almost round data at D = 3.6, 3.5 and 3.4 with solver/matter/axi_collapse (#1335).

    python3 axi_lowD.py bisect BIN TABLE.csv WORK LO HI [--runs N] [--procs P] [--width W] [--mutate=swap] -- options
    python3 axi_lowD.py aim BIN LOW.csv TABLE.csv WORK DEPTH [--procs P] [--first G1,G2] -- options
    python3 axi_lowD.py echo TABLE.csv D=EXTREMA.csv ... [--check] [--mutate=drop]
    python3 axi_lowD.py growth BIN TABLE.csv WORK PROFILE.csv GROWTH.csv --D 3.6|3.5|3.4 [--check] [--mutate=rate]
    python3 axi_lowD.py compare PROFILE.csv SMALL_PROFILE.csv OUT.csv --factor 10 [--check] [--mutate=factor]
    python3 axi_lowD.py known PROFILE.csv [--mutate=rate]
    python3 axi_lowD.py picture SNAP USTAR OUT.svg OUT.csv --D D --taus T,T,T,T,T [--check] [--mutate=degree]
    python3 axi_lowD.py selftest [--mutate=nan|order|sign]

`bisect` is axi_bisect.py with two differences, and it starts a new run as soon as one ends, in the widest gap of the
bracket, so that the short runs above the threshold do not wait for the long ones below it.  A run that ends on a NaN, at the edge or at its step limit is no
side of the bracket, whatever its compactness reached.  Each row also holds f2, the largest |f2| anywhere in that run
up to its stop: the stop at 2 m / r >= 0.85 is trusted for the side of a run only while f2 is at most 0.02.  A table
that exists is continued: its rows give the bracket, and LO and HI are not run again.  WORK keeps one history per run.

`aim` finds the runs close to the threshold at another angular resolution without bisecting from the start.  LOW.csv
is a bisection at few degrees on the same radial grid.  Its dispersed runs give -ln tmax = c + gamma ln(gap) + a sine
of period Delta / (2 gamma) in ln(gap), gap = p* - p, tmax the largest central d psi / dr.  Each dispersed run of the new
resolution reads its own gap from that law, and the next two go 3 and 20 times closer, until the gap read is below DEPTH
(relative to p).

`echo` reads the echo period of round data from the maxima and minima that the two closest runs share
(axi_critical.py ends) and compares its last two values with solution 1 of hp/data/solutions_all_D.csv, to 0.01.

`growth` repeats the closest run below the threshold of TABLE.csv, takes u* from its own maxima and minima, and reads
f2 at x = r / (u* - u) = 0.1, ..., 1 from snapshots into PROFILE.csv.  For each unit of tau it lists E, the largest
|f2|, and E e^(-kappa tau) with kappa of the leading l = 2 mode.  The rates are read with a recurrence of fourth order,
v(tau + h) = sum of c_j v(tau - j h), j = 0 to 3, h = Delta / 2, which two modes with any parts of period h obey: the
leading root of the c_j gives kappa and omega.  Its windows start at tau = 1, 2 and 3 and end at the last extremum,
where that leaves room for the five terms.
kappa must be within 0.02 of the linear value wherever the residual is at most 0.03.

`compare` sets two such profiles side by side: a run, and one with `factor` times less distortion, linear throughout.
For each unit of tau, `ratio` is the size of f2 of the first over `factor` times that of the second, and `off` the size
of the difference over the size of f2.

`known` reads the rate of a stored profile with the same recurrence.

`picture` draws psi and psi less its round part in the meridional plane out to x = r / (u* - u) = 1.5 from the snapshots
nearest the five tau, and below them psi along the axis and along the equator.  OUT.csv lists those two curves and where |psi| is largest on
the disc.  psi = sum over even l of psi_l C_l^a(y) / C_l^a(1) with a = (D - 3) / 2 and y = -cos theta.

The tables, in solver/matter/data:
"""
import csv
import math
import os
import sys
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait

import numpy as np

from axi_bisect import HEAD, run
from axi_critical import extrema, rows_of
from axi_shape import at, profile, recurrence, snapshots

# D: echo period (solution 1 of hp/data/solutions_all_D.csv), linear kappa and omega of l = 2 (scalar_waves_rates.csv)
LINEAR = {"3.6": (3.45272097, 0.325692, 1.708600), "3.5": (3.42279093, 0.442718, 1.177796),
          "3.4": (3.36625179, 0.555574, 0.494863)}
XS = [0.1 * i for i in range(1, 11)]

TRUST = 0.02


def side(row, swap=False):
    """True below the threshold, False above it, None for a run that stopped."""
    v = row["verdict"]
    if v not in ("dispersed", "black_hole"):
        return None
    return (v == "dispersed") != swap


def bracket(rows):
    """The largest amplitude that dispersed and the smallest above it that collapsed."""
    below = [float(r["p"]) for r in rows if side(r) is True]
    lo = max(below) if below else None
    above = [float(r["p"]) for r in rows if side(r) is False and (lo is None or float(r["p"]) > lo)]
    return lo, min(above) if above else None


def next_point(lo, hi, taken):
    """The middle of the widest gap that the amplitudes already taken leave in (lo, hi); None when there is none."""
    edges = [lo, *sorted(p for p in taken if lo < p < hi), hi]
    a, b = max(zip(edges, edges[1:]), key=lambda g: g[1] - g[0])
    mid = 0.5 * (a + b)
    return mid if a < mid < b else None


def largest_f2(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return max((abs(float(r["f2"])) for r in csv.DictReader(fh)), default=0.0)


def one(binary, work, p, opts):
    history = os.path.join(work, f"p{p!r}.csv")
    row = run(binary, p, [*opts, "--every", "5", "--history", history])
    row["options"] = " ".join(opts)
    row["f2"] = f"{largest_f2(history):.6e}"
    return row


def bisect(args, opts):
    swap = "--mutate=swap" in args
    args = [a for a in args if a != "--mutate=swap"]
    binary, table, work, lo, hi = args[0], args[1], args[2], float(args[3]), float(args[4])

    def flag(name, default):
        return int(args[args.index(name) + 1]) if name in args else default

    runs, procs = flag("--runs", 120), flag("--procs", 2)
    width = float(args[args.index("--width") + 1]) if "--width" in args else 3e-15
    os.makedirs(work, exist_ok=True)
    rows = []
    if os.path.exists(table):
        with open(table, encoding="utf-8", newline="") as fh:
            rows = list(csv.DictReader(fh))
    with open(table, "a", encoding="utf-8", newline="") as fh, ThreadPoolExecutor(procs) as pool:
        w = csv.DictWriter(fh, HEAD + ["f2"], lineterminator="\n")
        if not rows:
            w.writeheader()

        if not rows:
            for row in pool.map(lambda p: one(binary, work, p, opts), [lo, hi]):
                rows.append(row)
                w.writerow(row)
                fh.flush()
            if side(rows[0], swap) is not True or side(rows[1], swap) is not False:
                print(f"FAIL ends: p = {lo} gave {rows[0]['verdict']}, p = {hi} gave {rows[1]['verdict']}")
                return 1
        running, finished = {}, 0
        while True:
            a, b = bracket(rows)
            done = [float(r["p"]) for r in rows]
            stuck = sum(1 for r in rows if side(r) is None and a < float(r["p"]) < b)
            while len(running) < procs and finished + len(running) < runs and stuck < 8 and (b - a) / a > width:
                p = next_point(a, b, done + list(running.values()))
                if p is None:
                    break
                running[pool.submit(one, binary, work, p, opts)] = p
            if not running:
                break
            for job in wait(running, return_when=FIRST_COMPLETED).done:
                del running[job]
                row = job.result()
                rows.append(row)
                w.writerow(row)
                fh.flush()
                finished += 1
                c, d = bracket(rows)
                f2 = {float(r["p"]): float(r["f2"]) for r in rows}
                print(f"run {finished}: {row['verdict']} at {row['p']}, p* in [{c!r}, {d!r}], width {(d - c) / c:.2e}, "
                      f"f2 at the ends {f2[c]:.2e} {f2[d]:.2e}" + ("" if f2[d] <= TRUST else ", above not trusted"),
                      flush=True)
        if stuck >= 8:
            print("eight runs inside the bracket do not decide")
    return 0


def law(rows, period):
    """-ln tmax of the dispersed runs against ln(p* - p) with the echo's sine; returns the function and its rms."""
    lo, hi = bracket(rows)
    pstar = 0.5 * (lo + hi)
    data = [(math.log((pstar - float(r["p"])) / pstar), -math.log(float(r["tmax"]))) for r in rows
            if r["verdict"] == "dispersed" and 1e-13 < (pstar - float(r["p"])) / pstar < 3e-3]
    x, y = np.array(data).T

    def solve(gamma):
        w = 2 * math.pi * 2 * gamma / period
        a = np.stack([np.ones_like(x), x, np.sin(w * x), np.cos(w * x)], 1)
        c = np.linalg.lstsq(a, y, rcond=None)[0]
        return float(np.sqrt(np.mean((a @ c - y) ** 2))), c, w

    rms, c, w = min((solve(g) for g in np.linspace(0.2, 0.55, 351)), key=lambda t: t[0])

    def model(g):
        return c[0] + c[1] * g + c[2] * math.sin(w * g) + c[3] * math.cos(w * g)

    return model, rms, float(c[1]), pstar


def read_gap(model, gamma, tmax):
    """ln of the relative gap at which the law gives this tmax: the straight line first, then the sine by halving."""
    y = -math.log(tmax)
    mid = (y - model(0.0)) / gamma
    grid = np.linspace(mid - 4.0, mid + 4.0, 1601)
    values = np.array([model(g) - y for g in grid])
    cross = [0.5 * (a + b) for a, b, u, v in zip(grid, grid[1:], values, values[1:]) if (u < 0) != (v < 0)]
    return min(cross, key=lambda g: abs(g - mid)) if cross else mid


def aim(args, opts):
    binary, low, table, work, depth = args[0], args[1], args[2], args[3], float(args[4])
    procs = int(args[args.index("--procs") + 1]) if "--procs" in args else 2
    dim = next(d for d in LINEAR if abs(float(opts[opts.index("--n") + 1]) + 2 - float(d)) < 1e-9)
    model, rms, gamma, pstar = law(rows_of(low), LINEAR[dim][0])
    print(f"law from {os.path.basename(low)}: gamma {gamma:.4f}, rms {rms:.3f}, p* {pstar!r}", flush=True)
    os.makedirs(work, exist_ok=True)
    rows = rows_of(table) if os.path.exists(table) else []
    with open(table, "a", encoding="utf-8", newline="") as fh, ThreadPoolExecutor(procs) as pool:
        w = csv.DictWriter(fh, HEAD + ["f2"], lineterminator="\n")
        if not rows:
            w.writeheader()

        def batch(ps):
            done = {float(r["p"]) for r in rows}
            for row in pool.map(lambda p: one(binary, work, p, opts), [p for p in ps if p not in done]):
                rows.append(row)
                w.writerow(row)
                fh.flush()

        if not rows:
            first = args[args.index("--first") + 1] if "--first" in args else "3e-5,3e-6"
            batch([pstar * (1 - float(g)) for g in first.split(",")])
        for _ in range(14):
            lo, hi = bracket(rows)
            if lo is None:
                batch([min(float(r["p"]) for r in rows) * (1 - 1e-4)])
                continue
            best = next(r for r in rows if float(r["p"]) == lo)
            gap = math.exp(read_gap(model, gamma, float(best["tmax"])))
            guess = lo * (1 + gap)
            print(f"closest dispersing {lo!r}: gap read {gap:.2e}, p* {guess!r}, f2 {float(best['f2']):.2e}, "
                  f"black hole above at {hi!r}", flush=True)
            if gap < depth:
                return 0
            ps = [lo + (guess - lo) * f for f in (2 / 3, 0.95)]
            if hi is not None:
                ps = [p if p < hi else lo + (hi - lo) * f for p, f in zip(ps, (1 / 3, 2 / 3))]
            batch(ps)
    print("FAIL: the depth was not reached in 14 rounds")
    return 1


def shared_period(path, drop=False):
    """u of the extrema the two sides share, and Delta = 2 ln(d_k / d_k+1) from their spacings d."""
    side = {name: [float(r["u"]) for r in rows_of(path) if r["side"] == name] for name in ("below", "above")}
    u = []
    for k, (x, y) in enumerate(zip(side["below"], side["above"])):
        if abs(x - y) > 0.01 * (x - (side["below"][k - 1] if k else 0.0)):
            break
        u.append(0.5 * (x + y))
    if drop:
        u = u[::2]
    d = np.diff(u)
    return u, 2 * np.log(d[:-1] / d[1:])


def echo(args, check, mutate):
    out, table, failed = args[0], [], 0
    for item in args[1:]:
        dim, path = item.split("=", 1)
        u, deltas = shared_period(path, mutate == "drop")
        want = LINEAR[dim][0]
        ok = len(deltas) >= 4 and all(abs(v - want) < 0.01 for v in deltas[-2:])
        failed += not ok
        print(f"{'ok  ' if ok else 'FAIL'} D {dim}: {len(u)} shared extrema, Delta "
              + " ".join(f"{v:.4f}" for v in deltas) + f", solution {want:.4f}")
        table += [[dim, str(k + 1), f"{v:.5f}", f"{want:.5f}"] for k, v in enumerate(deltas)]
    return finish(out, ["D", "k", "delta", "solution"], table, check, mutate, failed)


def finish(out, head, table, check, mutate, failed):
    if check:
        with open(out, encoding="utf-8", newline="") as fh:
            stored = list(csv.reader(fh))[1:]

        def near(a, b):
            try:
                return abs(float(a) - float(b)) <= 1e-3 * abs(float(b)) + 1e-12
            except ValueError:
                return a == b

        same = len(stored) == len(table) and all(all(map(near, a, b)) for a, b in zip(table, stored))
        failed += not same
        print(f"{'ok  ' if same else 'FAIL'} stored table")
    elif not mutate:
        with open(out, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(head)
            w.writerows(table)
    return 1 if failed else 0


def two_modes(series, lo, hi, period, order=4):
    """The relative residual of the recurrence over lo <= tau <= hi and its roots as (kappa, omega), leading first;
    None where the window holds too few times."""
    h = period / 2
    rows, rhs = [], []
    for tau, v in series:
        for t in np.arange(lo + (order - 1) * h, hi - h, 0.05):
            w = [float(np.interp(t - j * h, tau, v)) for j in range(order)]
            size = max(abs(x) for x in w) or 1.0
            rows.append([x / size for x in w])
            rhs.append(float(np.interp(t + h, tau, v)) / size)
    if len(rows) < 4 * order:
        return None
    rows, rhs = np.array(rows), np.array(rhs)
    c = np.linalg.lstsq(rows, rhs, rcond=None)[0]
    residual = float(np.linalg.norm(rows @ c - rhs) / np.linalg.norm(rhs))
    roots = np.roots([1.0, *(-c)])
    return residual, sorted({(math.log(abs(z)) / h, abs(np.angle(z)) / h) for z in roots}, reverse=True)


def series_of(data, field="f2"):
    out = []
    for x in sorted({r["x"] for r in data}, key=float):
        pick = [r for r in data if r["x"] == x]
        out.append((np.array([float(r["tau"]) for r in pick]), np.array([float(r[field]) for r in pick])))
    return out


def leading(found, omega):
    """The fastest growing root that oscillates near the linear omega."""
    return max((m for m in found if abs(m[1] - omega) < 0.3), default=(float("nan"), float("nan")))


def known(args, mutate):
    """The recurrence on the stored profile of D = 3.8, whose rate axi_rates.py gives."""
    period, kappa, omega = 3.46589606 * (1.1 if mutate == "rate" else 1.0), 0.1289, 1.1187
    failed = 0
    for lo in (1.0, 2.0):
        residual, found = two_modes(series_of(rows_of(args[0])), lo, 9.75, period)
        k, w = leading(found, omega)
        ok = abs(k - kappa) < 0.02 and residual < 0.03
        failed += not ok
        print(f"{'ok  ' if ok else 'FAIL'} tau {lo:g} to 9.75: kappa {k:+.4f} (linear {kappa}) omega {w:.4f} "
              f"(linear {omega}), residual {residual:.3f}")
    return 1 if failed else 0


def compare(args, check, mutate):
    big, small, out = args[0], args[1], args[2]
    factor = float(args[args.index("--factor") + 1]) * (3 if mutate == "factor" else 1)
    first, second = series_of(rows_of(big)), series_of(rows_of(small))
    end = min(first[0][0].max(), second[0][0].max())
    rows = []
    for k in range(1, int(end + 0.5) + 1):
        got, said = [], []
        for (tau, v), (other, w) in zip(first, second):
            take = (tau >= k - 0.5) & (tau < k + 0.5) & (tau <= other.max())
            got.append(v[take])
            said.append(factor * np.interp(tau[take], other, w))
        got, said = np.concatenate(got), np.concatenate(said)
        if not len(got):
            continue
        ratio = float(np.linalg.norm(got) / np.linalg.norm(said))
        off = float(np.linalg.norm(got - said) / np.linalg.norm(got))
        rows.append([f"{k}", f"{np.abs(got).max():.4e}", f"{ratio:.4f}", f"{off:.4f}"])
        print(f"  tau {k:>2}: largest |f2| {np.abs(got).max():.3e}  over {factor:g} times the small run {ratio:.3f}  "
              f"off by {off:.3f}")
    early = [float(r[3]) for r in rows if 2 <= int(r[0]) <= 6]
    ok = bool(early) and max(early) < 0.1
    print(f"{'ok  ' if ok else 'FAIL'} the two agree to 0.1 from tau 2 to 6: largest off "
          f"{max(early) if early else float('nan'):.3f}")
    return finish(out, ["tau", "largest_f2", "ratio", "off"], rows, check, mutate, not ok)


def trimmed_ustar(u, period):
    """u* from a dispersing run's extrema, dropping the last ones until two periods agree to 2 %."""
    u = list(u)
    while len(u) > 3:
        d = np.diff(u)
        deltas = 2 * np.log(d[:-1] / d[1:])
        if abs(deltas[-1] - deltas[-2]) < 0.02 * period and abs(deltas[-1] - period) < 0.05 * period:
            break
        u.pop()
    d = np.diff(u)
    q = math.exp(-period / 2)
    return float(u[-1] + d[-1] * q / (1 - q)), u


def growth(args, check, mutate):
    binary, table, work, prof, out = args[:5]
    dim = args[args.index("--D") + 1]
    period, kappa, omega = LINEAR[dim]
    if mutate == "rate":
        period *= 1.1
    best = max((r for r in rows_of(table) if r["verdict"] == "dispersed"), key=lambda r: float(r["p"]))
    opts, p = best["options"].split(), float(best["p"])
    os.makedirs(work, exist_ok=True)
    history, snap = os.path.join(work, "below.csv"), os.path.join(work, "snap.bin")
    full = os.path.join(work, "profile.csv")
    if not os.path.exists(history):
        run(binary, p, [*opts, "--every", "1", "--history", history])
    ustar, used = trimmed_ustar([e[0] for e in extrema(history)], LINEAR[dim][0])
    end = -math.log(ustar - used[-1])
    if not os.path.exists(snap):
        run(binary, p, [*opts, "--snap", snap, "--ustar", repr(ustar), "--dtau", "0.02"])
    profile([snap, repr(ustar), full, "--x", ",".join(f"{x:g}" for x in XS)])
    data = rows_of(full)
    if not check and not mutate:
        keep = set(sorted({r["tau"] for r in data}, key=float)[::2])
        with open(prof, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(["tau", "x", "psi2", "f2"])
            w.writerows([r["tau"], r["x"], r["psi2"], r["f2"]] for r in data if r["tau"] in keep)
    series = series_of(rows_of(prof))
    print(f"p = {p!r}, u* {ustar:.9f}, {len(used)} extrema, the last at tau {end:.2f}")
    out_rows = []
    for k in range(1, int(end + 1.5)):
        sizes = [np.abs(v[(t >= k - 0.5) & (t < min(k + 0.5, end + 1.0))]) for t, v in series]
        top = max((float(a.max()) for a in sizes if len(a)), default=None)
        if top is None:
            continue
        level = top * math.exp(-kappa * k)
        out_rows.append([dim, repr(p), f"{k}", f"{top:.4e}", f"{level:.4e}", ""])
        print(f"  tau {k:>2}: largest |f2| {top:.3e}  times e^(-kappa tau) {level:.3e}")
    judged = []
    for lo in (1.0, 2.0, 3.0):
        seen = two_modes(series, lo, end, period)
        if seen is None:
            continue
        residual, found = seen
        k_, w_ = leading(found, omega)
        out_rows.append([dim, repr(p), f"fit {lo:g} {end:.2f}", f"{k_:+.4f}", f"{w_:.4f}", f"{residual:.4f}"])
        print(f"  fit tau {lo:g} to {end:.2f}: kappa {k_:+.4f} (linear {kappa:.4f}) omega {w_:.4f} "
              f"(linear {omega:.4f}) residual {residual:.3f}")
        if residual <= 0.03:
            judged.append(k_)
    ok = bool(judged) and all(abs(v - kappa) < 0.02 for v in judged)
    print(f"{'ok  ' if ok else 'FAIL'} kappa within 0.02 of the linear value: {len(judged)} fits with residual <= 0.03")
    return finish(out, ["D", "p", "tau", "largest_f2_or_kappa", "scaled_or_omega", "residual"], out_rows, check,
                  mutate, not ok)


def gegenbauer(k, a, y):
    p0, p1 = np.ones_like(y), 2 * a * y
    if k == 0:
        return p0
    for j in range(2, k + 1):
        p0, p1 = p1, (2 * (j + a - 1) * y * p1 - (j + 2 * a - 2) * p0) / j
    return p1


def field(coef, a, y, shift=0):
    """psi at the angles y from the coefficients of degrees 0, 2, 4, ...; shift is for the control alone."""
    one = np.ones(1)
    return sum(c * gegenbauer(2 * k + shift, a, y) / gegenbauer(2 * k + shift, a, one)[0] for k, c in enumerate(coef))


def color(v):
    """blue - white - red for v in [-1, 1]"""
    v = max(-1.0, min(1.0, float(v)))
    end = (178, 24, 43) if v > 0 else (33, 102, 172)
    return "#" + "".join(f"{round(255 + (c - 255) * abs(v)):02x}" for c in end)


XMAX, NR, NT = 1.5, 30, 24


def picture(args, check, mutate):
    snap, ustar, svg, out = args[0], float(args[1]), args[2], args[3]
    a = (float(args[args.index("--D") + 1]) - 3) / 2
    taus = [float(v) for v in args[args.index("--taus") + 1].split(",")]
    wanted, found = list(taus), {}
    for u, r, psi, _ in snapshots(snap):
        if u >= ustar:
            break
        tau = -math.log(ustar - u)
        for t in wanted:
            if t not in found or abs(tau - t) < abs(found[t][0] - t):
                found[t] = (tau, u, r.copy(), psi.copy())
    edges = np.linspace(0.0, XMAX, NR + 1)
    theta = np.linspace(0.0, math.pi, NT + 1)
    mid_x, mid_t = 0.5 * (edges[1:] + edges[:-1]), 0.5 * (theta[1:] + theta[:-1])
    y = -np.cos(mid_t)
    shift = 1 if mutate == "degree" else 0
    width, size = 250, 110.0

    def disc(cx, cy, values, top):
        for k in range(NR):
            for m in range(NT):
                for side in (1, -1):
                    corner = [(side * edges[k + e] * math.sin(theta[m + f]), edges[k + e] * math.cos(theta[m + f]))
                              for e, f in ((0, 0), (1, 0), (1, 1), (0, 1))]
                    path = " ".join(f"{cx + size * px / XMAX:.1f},{cy - size * pz / XMAX:.1f}" for px, pz in corner)
                    c = color(values[k, m] / top)
                    parts.append(f'<polygon points="{path}" fill="{c}" stroke="{c}" stroke-width="0.3"/>')

    total, height = width * len(taus), 720
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{total}" height="{height}" '
             f'viewBox="0 0 {total} {height}" font-family="sans-serif" font-size="12">',
             f'<rect width="{total}" height="{height}" fill="white"/>']
    rows = []
    for panel, t in enumerate(taus):
        tau, u, r, psi = found[t]
        coef = np.array([at(r, psi, x * (ustar - u)) if x * (ustar - u) <= r[-1] else np.zeros(psi.shape[1])
                         for x in mid_x])
        values = np.array([field(c, a, y, shift) for c in coef])
        rest = values - coef[:, :1]
        top = float(np.abs(values).max()) or 1.0
        top_rest = float(np.abs(rest).max()) or 1.0
        i, j = np.unravel_index(int(np.abs(values).argmax()), values.shape)
        cx = width * panel + width / 2
        parts.append(f'<text x="{cx}" y="18" text-anchor="middle">tau = {tau:.2f}, largest |psi| {top:.3f}</text>')
        disc(cx, 140.0, values, top)
        parts.append(f'<text x="{cx}" y="290" text-anchor="middle">not round: up to {top_rest:.2e}</text>')
        disc(cx, 412.0, rest, top_rest)
        axis = [float(field(c, a, np.ones(1), shift)[0]) for c in coef]
        equator = [float(field(c, a, np.zeros(1), shift)[0]) for c in coef]
        x0, y0, w, h = cx - size, 610.0, 2 * size, 68.0
        parts.append(f'<line x1="{x0}" y1="{y0}" x2="{x0 + w}" y2="{y0}" stroke="#999"/>')
        for curve, stroke in ((axis, "#b2182b"), (equator, "#2166ac")):
            path = " ".join(f"{x0 + w * x / XMAX:.1f},{y0 - h * v / top:.1f}" for x, v in zip(mid_x, curve))
            parts.append(f'<polyline points="{path}" fill="none" stroke="{stroke}" stroke-width="1.5"/>')
        for x, u_, v_ in zip(mid_x, axis, equator):
            rows.append([f"{tau:.4f}", f"{x:.4f}", f"{u_:.6e}", f"{v_:.6e}", f"{mid_x[i]:.4f}", f"{y[j]:.4f}"])
    parts.append('<text x="8" y="702">Discs: psi, and below it psi less its round part, in the plane through the axis '
                 f'(axis upward), out to r = {XMAX} (u* - u); red positive, blue negative, each on its own scale.</text>')
    parts.append('<text x="8" y="716">Curves: psi against r / (u* - u) along the axis (red) and along the equator '
                 '(blue).</text></svg>')
    if not check and not mutate:
        with open(svg, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(parts) + "\n")
    return finish(out, ["tau", "x", "psi_axis", "psi_equator", "x_largest", "y_largest"], rows, check, mutate, 0)


def planted(mutate):
    """Two modes with periodic parts under noise: their leading rate and frequency must come back."""
    period, kappa, omega = LINEAR["3.5"]
    tau = np.arange(0.5, 11.0, 0.02)
    half = period / 2
    rng = np.random.default_rng(1)
    series = []
    for x in (0.3, 0.6, 1.0):
        lead = x * (1 + 0.8 * np.cos(4 * math.pi * tau / half + x)) * np.exp(kappa * tau) * np.cos(omega * tau + 0.4)
        other = x * (1 + 0.5 * np.cos(2 * math.pi * tau / half)) * np.exp(-0.0086 * tau) * np.sin(0.358 * tau + x)
        series.append((tau, 1e-3 * (lead + other) * (1 + 0.01 * rng.standard_normal(len(tau)))))
    residual, found = two_modes(series, 1.0, 10.5, period * (1.1 if mutate == "sign" else 1.0))
    k, w = leading(found, omega)
    ok = abs(k - kappa) < 0.005 and abs(w - omega) < 0.005 and residual < 0.02
    print(f"{'ok  ' if ok else 'FAIL'} planted two modes: kappa {k:+.4f} omega {w:.4f}, residual {residual:.1e}")
    return int(not ok)


def selftest(mutate):
    rows = [{"p": "1.0", "verdict": "dispersed"}, {"p": "2.0", "verdict": "black_hole"},
            {"p": "1.7", "verdict": "black_hole_nan"}, {"p": "1.8", "verdict": "undecided_edge"},
            {"p": "1.5", "verdict": "dispersed"}, {"p": "1.1", "verdict": "black_hole"}]
    if mutate == "nan":
        rows[2]["verdict"] = "black_hole"
    failed = 0
    want = (1.5, 2.0)
    got = bracket(rows)
    ok = got == want
    failed += not ok
    print(f"{'ok  ' if ok else 'FAIL'} bracket from planted rows: {got}, want {want}")
    taken = [1.75, 1.875, 1.2, 2.5]
    got = next_point(1.5, 2.0, taken)
    if mutate == "order":
        got += 1
    ok = got == 1.625
    failed += not ok
    print(f"{'ok  ' if ok else 'FAIL'} next amplitude in the widest gap: {got}, want 1.625")
    failed += planted(mutate)
    return 1 if failed else 0


def main():
    argv, opts = sys.argv[1:], []
    if "--" in argv:
        cut = argv.index("--")
        argv, opts = argv[:cut], argv[cut + 1:]
    if argv and argv[0] == "bisect":
        return bisect(argv[1:], opts)
    if argv and argv[0] == "aim":
        return aim(argv[1:], opts)
    mutate = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), "")
    assert mutate in ("", "nan", "order", "sign", "drop", "rate", "degree", "factor"), mutate
    check = "--check" in argv
    argv = [a for a in argv if a != "--check" and not a.startswith("--mutate=")]
    if argv and argv[0] == "selftest":
        return selftest(mutate)
    if argv and argv[0] == "known":
        return known(argv[1:], mutate)
    if argv and argv[0] == "compare":
        return compare(argv[1:], check, mutate)
    if argv and argv[0] == "echo":
        return echo(argv[1:], check, mutate)
    if argv and argv[0] == "growth":
        return growth(argv[1:], check, mutate)
    if argv and argv[0] == "picture":
        return picture(argv[1:], check, mutate)
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
