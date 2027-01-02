#!/usr/bin/env python3
"""ln|K|, the size of the source near the center at D = infinity, against the shape at one omega (#1326).

At fixed omega the held solves at shapes l = ln(2 omega / artanh k) above a solution's have the source leading the tail.
Each power of Y reads g/tail at its own S.  The tail's own factor tau, a line in alpha^2 through the three solves below the
solution's l (ladder_law_tail.py's `parts`), is taken off, and then

    ln|K| = ln|unmixed g/tail - tau| - size condition - A(S)

with A(S) the derived mode factor of the solve's own center (sqrtlaw.py, notes/SQRTLAW.md).

    low_k.py wide NPZ ... [--write] [--points=181]
        the readings of held solves at one omega, as kept by `ladder_law_tail.py settle --keep`: those below the solution's
        l give tau, the others are read.  --write: data/ladder_low_k_wide.csv, one row per solve and power, and
        data/ladder_low_k_shapes.csv, one row per solve: the line at the middle of the S/S0 that every solve reaches
    low_k.py check [--mutate=tau|mode|size]
        a planted K through the same reading; exit 1 when it is not recovered

The NPZ files are I1326-law2-mm5/held/held_w7.96_l*_J*_M*.npz of the raw-data repository (l 5.291 to 6.8).
A reading swings about a steady line by about 0.1, what dividing the swing of the field's exponent out leaves over.  A solve's
value is the mean of six estimates of that line at one S/S0: plain means over three windows and a line plus one wave fitted
over the same three.  Its pm is half the difference of the largest and the smallest of the six: not a bound on the error.
"""

import csv
import math
import os
import sys
import tempfile

ARGS = sys.argv[1:]
sys.argv = sys.argv[:1]
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "proof"))

import numpy as np  # noqa: E402

import la  # noqa: E402
import ladder_law as law  # noqa: E402
import ladder_law_tail as tail  # noqa: E402
import sqrtlaw  # noqa: E402

OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in ARGS if a.startswith("--"))
WIDE = f"{HERE}/data/ladder_low_k_wide.csv"
SHAPES = f"{HERE}/data/ladder_low_k_shapes.csv"
HEAD = "omega l k J M power S_over_S0 size_condition tau_over_source ln_K_less_size mode_A ln_K turns_K mode_turns".split()
ZHEAD = ("omega l J M S_over_S0_from to powers ln_K pm mean_lo mean_hi fit_lo fit_hi ripple_amp ripple_period turns_K turns_pm "
         "mode_A tau_over_source").split()
POWERS = range(609, 99, -1)
TOP = 0.72
turn = lambda x: (x + 0.5) % 1 - 0.5


def shape(Y, w):
    return law.brentq(lambda k: law.power(k) - (np.abs(Y[0]) ** 2).sum() / 2 / w**2, 1e-5, 0.99999)


def mode(Y, a, w):
    """S/S0, A(S) and the mode factor's turns for the center of the held solve"""
    J, K = len(Y) - 2, Y.shape[1]
    x = np.zeros((J + 1, 4 * K))
    x[:, : 2 * K : 2], x[:, 1 : 2 * K : 2] = Y[: J + 1].real, Y[: J + 1].imag
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as f:
        f.write(f"{2 * K - 1} {J} {a:.17g} {w:.17g}\n")
        np.savetxt(f, x, fmt="%.17g")
        f.flush()
        s, parts, phase = sqrtlaw.mode_factor(f.name, int(OPT.get("points", 181)))
    return s, sum(parts), phase / 2 / np.pi


def powers(Y, a, w):
    """the powers j of the solve, S/S0 of each and ln of its unmixed g/tail"""
    J = len(Y) - 2
    k = shape(Y, w)
    S0 = tail.action(k)[1]
    js = np.array([j for j in POWERS if j < J and Y[j + 1, 0] != 0])
    lt, S = tail.late(k, w, a, js, at=True, top=3 * S0)
    keep = S <= TOP * S0
    js, lt, S = js[keep], lt[keep], S[keep]
    u = np.array([np.log(tail.unmixed(Y[j + 1], k, w, s)) for j, s in zip(js, S)]) - lt
    return k, js, S / S0, u.real + 1j * np.unwrap(u.imag)


def interp(x, s, v):
    o = np.argsort(s)
    return np.interp(x, s[o], v[o])


def read(solves, l_solution):
    """the rows of HEAD from (Y, a, w) of each solve"""
    mut = OPT.get("mutate")
    L = []
    for Y, a, w in solves:
        k, js, x, u = powers(Y, a, w)
        L.append((tail.ell(k, w), k, Y, a, w, js, x, u))
    L.sort(key=lambda s: (s[0], s[2].shape[1]))
    low = [s for s in L if s[0] < l_solution][-3:]
    rows = []
    for l, k, Y, a, w, js, x, u in (s for s in L if s[0] >= l_solution):
        ms, A, mt = mode(Y, a, w)
        size, ph = tail.conditions(k, w)[1], tail.turns_over_tail(k, w)
        alpha2 = lambda k: (1 - k) / (1 + k)
        for j, s, z in zip(js, x, u):
            v = [interp(s, t[6], t[7]) for t in low]
            basis = np.array([[1.0, alpha2(t[1])] for t in low])
            c = [np.array(la.lstsq(basis, part)[0]) for part in (np.real(v), np.unwrap(np.imag(v)))]
            tau = np.exp((c[0][0] + c[0][1] * alpha2(k)) + 1j * (c[1][0] + c[1][1] * alpha2(k)))
            source = np.exp(z) - (0 if mut == "tau" else tau)
            d = np.log(source) - (0 if mut == "size" else size)
            m = 0 if mut == "mode" else float(np.interp(s, ms, A))
            f = lambda v: f"{v:.5f}"
            rows.append(dict(zip(HEAD, [
                f"{w:.6f}", f(l), f(k), len(Y) - 2, 2 * Y.shape[1] - 1, j, f(s), f(size), f"{abs(tau / source):.2e}",
                f(d.real), f(m), f(d.real - m), f(turn(d.imag / 2 / np.pi - ph)), f(float(np.interp(s, ms, mt))),
            ])))
    return rows


def centre_line(s, v, lo, hi):
    """the value at the middle of lo..hi of a line plus one wave fitted to the reading there, and the wave's size and period"""
    x = np.linspace(lo, hi, 131)
    y, best = interp(x, s, v), None
    for om in np.linspace(20, 50, 301):
        B = np.array([np.ones_like(x), x - (lo + hi) / 2, np.cos(om * x), np.sin(om * x)]).T
        c = la.lstsq(B, y, cov=False).x
        r = float(((B @ c - y) ** 2).sum())
        if best is None or r < best[0]:
            best = (r, c, om)
    _, c, om = best
    return c[0] + c[1] * ((LOW + HIGH) / 2 - (lo + hi) / 2), math.hypot(c[2], c[3]), 2 * math.pi / om


def flatten(s, v):
    """the reading's value at (LOW + HIGH)/2 two ways, each over three windows: plain means and line plus wave"""
    d = HIGH - LOW
    wins = [(LOW, HIGH), (LOW, HIGH - d / 6), (LOW + d / 6, HIGH)]
    means = [float(interp(np.linspace(lo, hi, 181), s, v).mean()) for lo, hi in wins]
    fits = [centre_line(s, v, lo, hi) for lo, hi in wins]
    return means, fits


def per_solve(rows):
    """one row of ZHEAD per solve, over the S/S0 that every solve reaches"""
    global LOW, HIGH
    groups = {}
    for r in rows:
        groups.setdefault((r["omega"], r["l"], r["J"], r["M"]), []).append(r)
    LOW = max(min(float(r["S_over_S0"]) for r in g) for g in groups.values())
    HIGH = min(max(float(r["S_over_S0"]) for r in g) for g in groups.values())
    HIGH = min(HIGH, LOW + float(OPT.get("width", 0.27)))
    out = []
    for (w, l, J, M), g in groups.items():
        v = lambda name: np.array([float(r[name]) for r in g])
        s = v("S_over_S0")
        means, fits = flatten(s, v("ln_K"))
        t = np.unwrap(v("turns_K")[np.argsort(s)] * 2 * np.pi) / 2 / np.pi
        turns, tfits = flatten(np.sort(s), t)
        every = means + [x[0] for x in fits]
        tevery = turns + [x[0] for x in tfits]
        inside = [float(r["tau_over_source"]) for r in g if LOW <= float(r["S_over_S0"]) <= HIGH]
        f = lambda x: f"{x:.4f}"
        out.append(dict(zip(ZHEAD, [
            w, l, J, M, f(LOW), f(HIGH), len(inside), f(np.mean(every)), f((max(every) - min(every)) / 2), f(min(means)),
            f(max(means)), f(min(x[0] for x in fits)), f(max(x[0] for x in fits)), f(np.mean([x[1] for x in fits])),
            f(np.mean([x[2] for x in fits])), f(turn(np.mean(tevery))), f((max(tevery) - min(tevery)) / 2),
            f(float(interp((LOW + HIGH) / 2, s, v("mode_A")))), f"{max(inside):.1e}",
        ])))
    return out


def write(path, head, rows):
    with open(path, "w", newline="") as fh:
        o = csv.DictWriter(fh, head, lineterminator="\n")
        o.writeheader()
        o.writerows(rows)


def solution_l(w):
    rows = csv.DictReader(open(f"{HERE}/data/ladder_law_solutions.csv"))
    r = min(rows, key=lambda r: abs(float(r["omega"]) - w))
    if abs(float(r["omega"]) - w) > 0.01:
        sys.exit(f"no solution at omega {w}")
    return tail.ell(float(r["k"]), float(r["omega"]))


def load(paths):
    return [(z["Y"], float(z["a"]), float(z["w"])) for z in map(np.load, paths)]


def wide(paths):
    solves = load(paths)
    rows = read(solves, solution_l(solves[0][2]))
    out = per_solve(rows)
    print(*ZHEAD)
    for r in out:
        print(*r.values())
    v = [float(r["ln_K"]) for r in out]
    ls = [float(r["l"]) for r in out]
    slope = float(la.polyfit(ls, v, 1)[0])
    print(f"ln|K| over l {min(ls):.2f} to {max(ls):.2f}: range {max(v) - min(v):.4f}, slope per 0.1 in l {slope / 10:+.4f}")
    if "write" in OPT:
        write(WIDE, HEAD, rows)
        write(SHAPES, ZHEAD, out)


def check():
    """plant K, tau, a mode factor and a wave in the first harmonics of three tail solves and two source solves, then read
    them.  The mode factor here is a stand-in, 0.65 sqrt(S/S0): sqrtlaw.py has its own check"""
    w, J, lnK, tK, mut = 7.962646, 400, 4.2, -0.24, OPT.pop("mutate", "")
    tau = lambda k: np.exp(-3.4 + 0.5 * (1 - k) / (1 + k) - 2j * np.pi * 0.11)
    factor = lambda x: 0.65 * np.sqrt(x)
    S0 = lambda l: tail.action(float(np.tanh(2 * w * math.exp(-l))))[1]
    solves = []
    for l in (5.3, 5.5, 5.7, 5.9, 6.3):
        k = float(np.tanh(2 * w * math.exp(-l)))
        top = lambda x: tail.late(k, w, math.exp(x), J - 1, at=True, top=3 * S0(l))[1] / S0(l) - 0.43
        al = math.exp(law.brentq(top, -8, -4.5, xtol=1e-4))  # S/S0 = 0.43 at the top power
        Y = np.zeros((J + 2, 5), complex)
        Y[0, 0] = w * math.sqrt(2 * law.power(k))
        js = np.array([j for j in POWERS if j < J])
        lt, S = tail.late(k, w, al, js, at=True, top=3 * S0(l))
        keep = S <= TOP * S0(l)
        js, lt, S = js[keep], lt[keep], S[keep]
        g = np.full(len(js), tau(k))
        if l > 5.8:
            x = S / S0(l)
            wave = 0.1 * np.cos(2 * np.pi * x / 0.19 + 1)  # the swing left over, as large as the real one
            size, ph = tail.conditions(k, w)[1], tail.turns_over_tail(k, w)
            g = g + np.exp(lnK + size + factor(x) + wave + 2j * np.pi * (tK + ph))
        for j, t, s, z in zip(js, lt, S, g):
            u = [tail.unmixed(np.array([v]), k, w, s) for v in (1, 1j)]
            m = np.array([[u[0].real, u[1].real], [u[0].imag, u[1].imag]])
            t_ = np.exp(t) * z
            v = la.lstsq(m, np.array([t_.real, t_.imag]), cov=False).x
            Y[j + 1, 0] = float(v[0]) + 1j * float(v[1])
        solves.append((Y, al, w))
    x = np.linspace(0, 1, 2001)
    globals()["mode"] = lambda Y, a, w: (x, factor(x), 0 * x)
    OPT["mutate"] = mut
    out = per_solve(read(solves, 5.8))
    if "verbose" in OPT:
        for r in out:
            print(*r.values())
    e = max(abs(float(r["ln_K"]) - lnK) for r in out), max(abs(turn(float(r["turns_K"]) - tK)) for r in out)
    print(f"planted K: {len(out)} solves, largest error in ln|K| {e[0]:.2e}, in turns {e[1]:.2e}, mutate={mut or 'none'}")
    sys.exit(0 if e[0] < 1e-2 and e[1] < 2e-3 else 1)


def main():
    a = [x for x in ARGS if not x.startswith("--")]
    if a[:1] == ["wide"] and len(a) > 4:
        return wide(a[1:])
    if a == ["check"] and OPT.get("mutate", "tau") in ("tau", "mode", "size"):
        return check()
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
