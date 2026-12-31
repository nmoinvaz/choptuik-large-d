"""Near-critical collapse of almost round data at D = 3.6, 3.5 and 3.4 with solver/matter/axi_collapse (#1335).

    python3 axi_lowD.py bisect BIN TABLE.csv WORK LO HI [--runs N] [--procs P] [--width W] [--mutate=swap] -- options
    python3 axi_lowD.py echo TABLE.csv D=EXTREMA.csv ... [--check] [--mutate=drop]
    python3 axi_lowD.py growth BIN TABLE.csv WORK GROWTH.csv --D 3.6|3.5|3.4 [--check] [--mutate=rate]
    python3 axi_lowD.py picture SNAP USTAR OUT.svg OUT.csv --D D --taus T,T,T,T,T [--check] [--mutate=angle]
    python3 axi_lowD.py selftest [--mutate=nan|order|sign]

`bisect` is axi_bisect.py with two differences, and it starts a new run as soon as one ends, in the widest gap of the
bracket, so that the short runs above the threshold do not wait for the long ones below it.  A run that ends on a NaN, at the edge or at its step limit is no
side of the bracket, whatever its compactness reached.  Each row also holds f2, the largest |f2| anywhere in that run
up to its stop: the stop at 2 m / r >= 0.85 is trusted for the side of a run only while f2 is at most 0.02.  A table
that exists is continued: its rows give the bracket, and LO and HI are not run again.  WORK keeps one history per run.

`echo` reads the echo period of round data from the maxima and minima that the two closest runs share
(axi_critical.py ends) and compares its last two values with solution 1 of hp/data/solutions_all_D.csv, to 0.01.

`growth` repeats the closest run below the threshold of TABLE.csv, takes u* from its own maxima and minima, and reads
f2 at x = r / (u* - u) = 0.1, ..., 1 from snapshots.  For each unit of tau it lists the largest |f2|, and compares
f2 half an echo later with the linear mode's prediction from the two values before:
f2(tau + h) = 2 e^(kappa h) cos(omega h) f2(tau) - e^(2 kappa h) f2(tau - h), h = Delta / 2, with kappa and omega of
scalar_waves_rates.csv.  `ratio` is the size of what happened over the size of what was predicted, `off` the size of
their difference over the size of what happened.

`picture` draws psi in the meridional plane out to x = r / (u* - u) = 1.5 from the snapshots nearest the five tau, and
below each disc psi along the axis and along the equator.  OUT.csv lists those two curves and where |psi| is largest on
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
                return abs(float(a) - float(b)) <= 1e-3 * max(1.0, abs(float(b)))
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


def departure(series, lo, hi, period, kappa, omega):
    """series: (tau, v) per x.  Over tau + h in [lo, hi), the size of v(tau + h) over that of the linear prediction
    and the size of their difference over that of v."""
    h = period / 2
    a, b = 2 * math.exp(kappa * h) * math.cos(omega * h), -math.exp(2 * kappa * h)
    got, said = [], []
    for tau, v in series:
        for t in np.arange(lo, hi, 0.05):
            if t - 2 * h < tau[0] or t > tau[-1]:
                continue
            old, mid, new = (float(np.interp(s, tau, v)) for s in (t - 2 * h, t - h, t))
            got.append(new)
            said.append(a * mid + b * old)
    if not got:
        return None
    got, said = np.array(got), np.array(said)
    return float(np.linalg.norm(got) / np.linalg.norm(said)), float(np.linalg.norm(got - said) / np.linalg.norm(got))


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
    binary, table, work, out = args[:4]
    dim = args[args.index("--D") + 1]
    period, kappa, omega = LINEAR[dim]
    if mutate == "rate":
        kappa -= 0.2
    best = max((r for r in rows_of(table) if r["verdict"] == "dispersed"), key=lambda r: float(r["p"]))
    opts, p = best["options"].split(), float(best["p"])
    os.makedirs(work, exist_ok=True)
    history, snap = os.path.join(work, "below.csv"), os.path.join(work, "snap.bin")
    prof = os.path.join(work, "profile.csv")
    if not os.path.exists(history):
        run(binary, p, [*opts, "--every", "1", "--history", history])
    ustar, used = trimmed_ustar([e[0] for e in extrema(history)], period)
    end = -math.log(ustar - used[-1])
    if not os.path.exists(snap):
        run(binary, p, [*opts, "--snap", snap, "--ustar", repr(ustar), "--dtau", "0.02"])
    profile([snap, repr(ustar), prof, "--x", ",".join(f"{x:g}" for x in XS)])
    data = rows_of(prof)
    series = []
    for x in sorted({r["x"] for r in data}, key=float):
        pick = [r for r in data if r["x"] == x]
        series.append((np.array([float(r["tau"]) for r in pick]), np.array([float(r["f2"]) for r in pick])))
    rows = []
    for k in range(1, int(end + 1.5)):
        lo, hi = k - 0.5, min(k + 0.5, end + 1.0)
        sizes = [np.abs(v[(t >= lo) & (t < hi)]).max() for t, v in series if ((t >= lo) & (t < hi)).any()]
        if not sizes or hi <= lo:
            continue
        seen = departure(series, lo, hi, period, kappa, omega)
        rows.append([dim, repr(p), str(k), f"{max(sizes):.4e}"] + (["", ""] if seen is None
                    else [f"{seen[0]:.4f}", f"{seen[1]:.4f}"]))
    print(f"p = {p!r}, u* {ustar:.9f}, {len(used)} extrema, follows to tau {end:.2f}")
    for r in rows:
        print(f"  tau {r[2]:>2}: largest |f2| {r[3]}  ratio {r[4]}  off {r[5]}")
    linear = [float(r[5]) for r in rows if r[5] and 4 <= int(r[2]) <= end - 1 and float(r[3]) < 0.05]
    ok = bool(linear) and max(linear) < 0.1
    print(f"{'ok  ' if ok else 'FAIL'} linear while |f2| < 0.05, tau 4 to {end - 1:.1f}: largest off "
          f"{max(linear) if linear else float('nan'):.3f} (bar 0.1)")
    for lo, hi in ((3.0, end - 1), (4.0, end - 1), (5.0, end - 1)):
        if hi - lo > period:
            k_, w_, residual, _ = recurrence(series, lo, hi, period / 2, 1.0)
            rows.append([dim, repr(p), f"fit {lo:g} {hi:.1f}", f"{residual:.4f}", f"{k_:+.4f}", f"{w_:.4f}"])
            print(f"  fit tau {lo:g} to {hi:.1f}: kappa {k_:+.4f} (linear {LINEAR[dim][1]:.4f}) omega {w_:.4f} "
                  f"(linear {omega:.4f}) residual {residual:.3f}")
    return finish(out, ["D", "p", "tau", "largest_f2", "ratio", "off"], rows, check, mutate, not ok)


def gegenbauer(k, a, y):
    p0, p1 = np.ones_like(y), 2 * a * y
    if k == 0:
        return p0
    for j in range(2, k + 1):
        p0, p1 = p1, (2 * (j + a - 1) * y * p1 - (j + 2 * a - 2) * p0) / j
    return p1


def field(coef, a, y):
    """psi at the angles y from the coefficients of degrees 0, 2, 4, ..."""
    one = np.ones(1)
    return sum(c * gegenbauer(2 * k, a, y) / gegenbauer(2 * k, a, one)[0] for k, c in enumerate(coef))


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
    if mutate == "angle":
        y = -np.sin(mid_t)
    width, size = 250, 110.0
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width * len(taus)}" height="430" '
             f'viewBox="0 0 {width * len(taus)} 430" font-family="sans-serif" font-size="12">',
             f'<rect width="{width * len(taus)}" height="430" fill="white"/>']
    rows = []
    for panel, t in enumerate(taus):
        tau, u, r, psi = found[t]
        coef = np.array([at(r, psi, x * (ustar - u)) if x * (ustar - u) <= r[-1] else np.zeros(psi.shape[1])
                         for x in mid_x])
        values = np.array([field(c, a, y) for c in coef])
        top = float(np.abs(values).max()) or 1.0
        i, j = np.unravel_index(int(np.abs(values).argmax()), values.shape)
        cx, cy = width * panel + width / 2, 140.0
        parts.append(f'<text x="{cx}" y="18" text-anchor="middle">tau = {tau:.2f}, largest |psi| {top:.3f}</text>')
        for k in range(NR):
            for m in range(NT):
                for side in (1, -1):
                    corner = [(side * edges[k + e] * math.sin(theta[m + f]), edges[k + e] * math.cos(theta[m + f]))
                              for e, f in ((0, 0), (1, 0), (1, 1), (0, 1))]
                    path = " ".join(f"{cx + size * px / XMAX:.1f},{cy - size * pz / XMAX:.1f}" for px, pz in corner)
                    c = color(values[k, m] / top)
                    parts.append(f'<polygon points="{path}" fill="{c}" stroke="{c}" stroke-width="0.3"/>')
        axis = [float(field(c, a, np.ones(1))[0]) for c in coef]
        equator = [float(field(c, a, np.zeros(1))[0]) for c in coef]
        x0, y0, w, h = cx - size, 345.0, 2 * size, 70.0
        parts.append(f'<line x1="{x0}" y1="{y0}" x2="{x0 + w}" y2="{y0}" stroke="#999"/>')
        for curve, stroke in ((axis, "#b2182b"), (equator, "#2166ac")):
            path = " ".join(f"{x0 + w * x / XMAX:.1f},{y0 - h * v / top:.1f}" for x, v in zip(mid_x, curve))
            parts.append(f'<polyline points="{path}" fill="none" stroke="{stroke}" stroke-width="1.5"/>')
        for x, u_, v_ in zip(mid_x, axis, equator):
            rows.append([f"{tau:.4f}", f"{x:.4f}", f"{u_:.6e}", f"{v_:.6e}", f"{mid_x[i]:.4f}", f"{y[j]:.4f}"])
    parts.append('<text x="8" y="270">top: psi in the plane through the axis (axis upward), out to r = '
                 f'{XMAX} (u* - u); red positive, blue negative, each disc on its own scale</text>')
    parts.append('<text x="8" y="425">bottom: psi against r / (u* - u) along the axis (red) and along the equator '
                 '(blue)</text></svg>')
    if not check and not mutate:
        with open(svg, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(parts) + "\n")
    return finish(out, ["tau", "x", "psi_axis", "psi_equator", "x_largest", "y_largest"], rows, check, mutate, 0)


def planted(mutate):
    """A linear mode, and the same mode whose growth stops at tau = 6."""
    period, kappa, omega = LINEAR["3.5"]
    tau = np.arange(0.0, 10.0, 0.02)
    part = 1 + 0.3 * np.cos(4 * math.pi * tau / period)
    failed = 0
    for name, size, want in (("linear mode", np.exp(kappa * tau), 1.0),
                             ("growth stops at tau 6", np.exp(kappa * np.minimum(tau, 6.0)), None)):
        sign = -1.0 if mutate == "sign" else 1.0
        v = 1e-3 * size * np.cos(sign * omega * tau + 0.4) * part
        if mutate == "sign":
            v = v * np.cos(2 * math.pi * tau / period)
        ratio, off = departure([(tau, v)], 8.0, 9.5, period, kappa, omega)
        ok = abs(ratio - 1) < 0.02 and off < 0.02 if want else ratio < 0.7
        failed += not ok
        print(f"{'ok  ' if ok else 'FAIL'} planted {name}: ratio {ratio:.3f}, off {off:.3f}")
    return failed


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
    mutate = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), "")
    assert mutate in ("", "nan", "order", "sign", "drop", "rate", "angle"), mutate
    check = "--check" in argv
    argv = [a for a in argv if a != "--check" and not a.startswith("--mutate=")]
    if argv and argv[0] == "selftest":
        return selftest(mutate)
    if argv and argv[0] == "echo":
        return echo(argv[1:], check, mutate)
    if argv and argv[0] == "growth":
        return growth(argv[1:], check, mutate)
    if argv and argv[0] == "picture":
        return picture(argv[1:], check, mutate)
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
