#!/usr/bin/env python3
"""ln|K|, the size of the source near the center at D = infinity, against the shape and the frequency (#1326).

At fixed omega the held solves at shapes l = ln(2 omega / artanh k) above a solution's have the source leading the tail.
Each power of Y reads g/tail at its own S, and

    ln|K| = ln|unmixed g/tail - tau| - size condition - A(S)

with A(S) the derived mode factor of the solve's own center (sqrtlaw.py, notes/SQRTLAW.md).  tau, the tail's own factor, is
a line in alpha^2 through the three solves below the solution's l (ladder_law_tail.py's `parts`).  Far above it, and at a
frequency without a solution, the source is hundreds of times the tail or more and tau is left out.

    low_k.py solve STATE W:L[:J2] ... --keep=DIR [--m=17] [--J=150] [--threads=1] [--exe=ladder/target/release/ladder]
        held solves at omega W and shape L, each from the one before it, starting at STATE; omega moves in steps of at
        most 0.3.  J powers, then J2 at the same L.  Each solve is kept in DIR, and the last state in DIR/path.txt
    low_k.py wide NPZ ... [--write]
        the readings of held solves at one omega: those below the solution's l give tau, the others are read.
        --write: data/ladder_low_k_wide.csv, one row per solve and power, and data/ladder_low_k_shapes.csv, one per solve.
        --write=near: data/ladder_low_k_near.csv, one row per solve
    low_k.py low NPZ ... [--write]
        the same without tau.  --write: data/ladder_low_k_low.csv and data/ladder_low_k_omega.csv
    low_k.py forms [--write]
        ln|K| at one l for each omega against forms with two numbers.  --write: data/ladder_low_k_forms.csv
    low_k.py level [--write]
        ln|K| = L - C exp(-2 l) at each omega of the stored tables, C against omega, and what C gives at omega 9.996 and
        11.438.  --write: data/ladder_low_k_level.csv and data/ladder_low_k_level_ahead.csv
    low_k.py check [--mutate=tau|mode|size]
        a planted K through the same reading; exit 1 when it is not recovered

STATE is e25/n3.txt (omega 4.5356), n5.txt (5.1157) or n8.txt (5.8409) of I1326-law-mm5/law_states.tar.xz of the raw-data
repository, or a DIR/path.txt.  The NPZ of `wide` are I1326-law2-mm5/held/held_w7.96_l*_J*_M*.npz.

A reading swings about a steady value by about 0.1, what dividing the swing of the field's exponent out leaves over, with
the period pi/omega in ln S.  A solve's value is the mean of six fits of a wave of that period about a constant or a line:
see per_solve.  Its pm is half their range: not a bound on the error.
"""

import csv
import inspect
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
ZHEAD = "omega l J M S_over_S0_from to periods powers S_over_S0 ln_K pm slope turns_K turns_pm mode_A tau_over_source".split()
POWERS = range(1999, 99, -1)
TOP = 0.72
TAU0 = 0.1  # the size tau is given in tau_over_source where it is not read
SPAN = 0.6  # the fewest periods of the wave that a solve must reach
LOWPOWERS, LOWSHAPES = f"{HERE}/data/ladder_low_k_low.csv", f"{HERE}/data/ladder_low_k_omega.csv"
NEAR, FORMS = f"{HERE}/data/ladder_low_k_near.csv", f"{HERE}/data/ladder_low_k_forms.csv"
SHAPE = 6.0  # forms: at each omega the solve nearest to this l
LEVEL, AHEAD = f"{HERE}/data/ladder_low_k_level.csv", f"{HERE}/data/ladder_low_k_level_ahead.csv"
SETS = {  # level: the (l, J) taken at each omega, one J for one omega where there is one
    3.0: ((5.3, 150), (5.6, 150), (5.9, 150)),
    3.5: ((5.3, 150), (5.6, 150), (5.9, 150)),
    4.0: ((5.3, 150), (5.6, 150), (5.9, 150)),
    4.5356: ((4.7, 150), (5.0, 150), (5.3, 150), (5.6, 150), (5.9, 150), (6.2, 200)),
    5.1157: ((5.5, 250), (5.75, 250), (6.0, 250)),
    5.8409: ((5.75, 250), (6.0, 250), (6.25, 250)),
    7.9626: ((5.9, 400), (6.0, 400), (6.8, 610)),
}
SIZED = (4.5356, 5.1157, 5.8409)  # the omega that C against omega is fitted on
NEW = {9.9960: (6.5, 6.8, 7.1), 11.4376: (6.7, 7.0, 7.3)}
FLOOR = math.exp(2)  # the fixed point's noise is near e^-6, so the error of a smaller coefficient passes 0.25%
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
    js = np.array([j for j in POWERS if j < J and abs(Y[j + 1, 0]) > FLOOR])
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
    low = [] if l_solution is None else [s for s in L if s[0] < l_solution][-3:]
    rows = []
    for l, k, Y, a, w, js, x, u in (s for s in L if l_solution is None or s[0] >= l_solution):
        ms, A, mt = mode(Y, a, w)
        size, ph = tail.conditions(k, w)[1], tail.turns_over_tail(k, w)
        alpha2 = lambda k: (1 - k) / (1 + k)
        for j, s, z in zip(js, x, u):
            if low:
                v = [interp(s, t[6], t[7]) for t in low]
                basis = np.array([[1.0, alpha2(t[1])] for t in low])
                c = [np.array(la.lstsq(basis, part)[0]) for part in (np.real(v), np.unwrap(np.imag(v)))]
                tau = np.exp((c[0][0] + c[0][1] * alpha2(k)) + 1j * (c[1][0] + c[1][1] * alpha2(k)))
                source, lead = np.exp(z) - (0 if mut == "tau" else tau), abs(tau)
            else:
                source, lead = np.exp(z), TAU0  # no shape below a solution to read tau from
            d = np.log(source) - (0 if mut == "size" else size)
            m = 0 if mut == "mode" else float(np.interp(s, ms, A))
            f = lambda v: f"{v:.5f}"
            rows.append(dict(zip(HEAD, [
                f"{w:.6f}", f(l), f(k), len(Y) - 2, 2 * Y.shape[1] - 1, j, f(s), f(size), f"{lead / abs(source):.2e}",
                f(d.real), f(m), f(d.real - m), f(turn(d.imag / 2 / np.pi - ph)), f(float(np.interp(s, ms, mt))),
            ])))
    return rows


def wave_fit(L, y, om, line, at):
    """the value at ln S = at of a constant, or a line, plus a wave of frequency om in ln S, and the line's slope"""
    B = np.array([np.ones_like(L)] + ([L - at] if line else []) + [np.cos(om * L), np.sin(om * L)]).T
    c = la.lstsq(B, y, cov=False).x
    return float(c[0]), float(c[1]) if line else 0.0


def per_solve(rows):
    """one row of ZHEAD per solve.  The part of the swing that `unmixed` leaves has the period pi/omega in ln S, so it is
    fitted at that period: on points even in ln S, over all of the range and with an eighth off either end, with and
    without a trend.  The value is the mean of the six at the middle of the range, and the +- half of their range"""
    groups = {}
    for r in rows:
        groups.setdefault((r["omega"], r["l"], r["J"], r["M"]), []).append(r)
    out = []
    for (w, l, J, M), g in groups.items():
        v = lambda name: np.array([float(r[name]) for r in g])
        s, om = v("S_over_S0"), 2 * float(w)
        o = np.argsort(s)
        L, y, t = np.log(s[o]), v("ln_K")[o], np.unwrap(v("turns_K")[o] * 2 * np.pi) / 2 / np.pi
        lo, hi = L[0], L[-1]
        periods = (hi - lo) * om / 2 / math.pi
        if periods < SPAN:
            continue
        at, cut = (lo + hi) / 2, (hi - lo) / 8
        fits = {"ln_K": [], "turns_K": []}
        for a, b in ((lo, hi), (lo + cut, hi), (lo, hi - cut)):
            x = np.linspace(a, b, 181)
            for line in (False, True):
                for name, u in (("ln_K", y), ("turns_K", t)):
                    fits[name].append(wave_fit(x, np.interp(x, L, u), om, line, at))
        e = {n: np.array([f[0] for f in fs]) for n, fs in fits.items()}
        f = lambda x: f"{x:.4f}"
        out.append(dict(zip(ZHEAD, [
            w, l, J, M, f(s.min()), f(s.max()), f"{periods:.2f}", len(g), f(math.exp(at)), f(e["ln_K"].mean()),
            f(np.ptp(e["ln_K"]) / 2), f(fits["ln_K"][1][1]), f(turn(e["turns_K"].mean())), f(np.ptp(e["turns_K"]) / 2),
            f(float(np.interp(math.exp(at), s[o], v("mode_A")[o]))), f"{v('tau_over_source').max():.1e}",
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
    if len(set(ls)) > 1:
        slope = float(la.polyfit(ls, v, 1)[0])
        print(f"ln|K| over l {min(ls):.2f} to {max(ls):.2f}: range {max(v) - min(v):.4f}, slope per 0.1 in l {slope / 10:+.4f}")
    if OPT.get("write") == "near":
        write(NEAR, ZHEAD, out)
    elif "write" in OPT:
        write(WIDE, HEAD, rows)
        write(SHAPES, ZHEAD, out)


def low(paths):
    """shapes far above a solution, or at a frequency without one: tau is left out and the window is that of one J"""
    groups = {}
    for Y, a, w in load(paths):
        groups.setdefault((round(w, 6), len(Y) - 2), []).append((Y, a, w))
    rows, out = [], []
    for key in sorted(groups):
        r = read(groups[key], None)
        rows += r
        out += per_solve(r) if r else []
    print(*ZHEAD)
    for r in out:
        print(*r.values())
    if "write" in OPT:
        write(LOWPOWERS, HEAD, rows)
        write(LOWSHAPES, ZHEAD, out)


def forms():
    """ln|K| at each omega, from the solve nearest l = SHAPE (then the most harmonics, then the most powers), against
    forms with two fitted numbers; and the two formulas under test, which were fitted to readings with the square-root
    factor in place of A(S), so they are moved by their miss at omega 7.9626"""
    rows = list(csv.DictReader(open(LOWSHAPES))) + list(csv.DictReader(open(SHAPES)))
    pick = {}
    for r in rows:
        w = round(float(r["omega"]), 4)
        key = (abs(float(r["l"]) - SHAPE), -int(r["M"]), -int(r["J"]))
        if key[0] < 0.25 and (w not in pick or key < pick[w][0]):
            pick[w] = (key, r)
    w = np.array([float(pick[x][1]["omega"]) for x in sorted(pick)])
    y = np.array([float(pick[x][1]["ln_K"]) for x in sorted(pick)])
    print("omega " + " ".join(f"{v:.4f}" for v in w))
    print("l     " + " ".join(f"{float(pick[x][1]['l']):.2f}  " for x in sorted(pick)))
    print("ln K  " + " ".join(f"{v:.3f} " for v in y))
    out = []
    ln, one = np.log(w), np.ones_like(w)
    tried = {
        "c + p ln w": (0, [one, ln]),
        "c + q w": (0, [one, w]),
        "c + q sqrt(w)": (0, [one, np.sqrt(w)]),
        "c - q/w": (0, [one, -1 / w]),
        "c - q/w^2": (0, [one, -1 / w**2]),
        **{f"{p} ln w + c - q/w^{n}": (p * ln, [one, -1 / w**n]) for p in (1, 1.5, 2, 2.5, 3) for n in (1, 2, 3)},
    }
    for name, (known, basis) in tried.items():
        B = np.array(basis).T
        c = la.lstsq(B, y - known, cov=False).x
        d = y - known - B @ c
        out.append((float(np.sqrt((d**2).mean())), float(np.abs(d).max()), name, float(c[0]), float(c[1])))
    for name, f in (("(a) 1.5 ln w + 2.103 - 9.98/w", 1.5 * ln + 2.103 - 9.98 / w),
                    ("(b) 2 ln w + 0.186 - 23.30/w^2", 2 * ln + 0.186 - 23.30 / w**2)):
        d = y - f
        d = d - d[-1]
        print(f"{name}, moved to the reading at omega {w[-1]:.4f}, is below it by " + " ".join(f"{v:.2f}" for v in d))
    out.sort()
    head = "form c q rms largest".split()
    print(f"{len(out)} forms with two numbers; the five best:")
    for rms, big, name, c, q in out[:5]:
        print(f"  {name:22s} c {c:.3f} q {q:.3f} rms {rms:.3f} largest {big:.3f}")
    if "write" in OPT:
        write(FORMS, head, [dict(zip(head, [n, f"{c:.4f}", f"{q:.4f}", f"{r:.4f}", f"{b:.4f}"])) for r, b, n, c, q in out])


def solve(state, items):
    import ladder_climb as lc

    M, J, keep = int(OPT.get("m", "17")), int(OPT.get("J", "150")), OPT["keep"]
    src = inspect.getsource(tail.settle)
    # |Y00| is walked in 6% steps in place of 2%, and in fixed point, since the fields of these shapes are too large for
    # octo-double; the solve at the end is the same
    ran = "capture_output=True, text=True, env=env)\n"
    echo = ran + '        print(*[x for x in t.stdout.splitlines() if x.startswith(("it ", "solved to"))], sep="\\n", flush=True)\n'
    for a, b in (("scale(j), 1.02\n", "scale(j), 1.06\n"), ('else "od"}', 'else "fixed"}'), (ran, echo)):
        assert src.count(a) == 1
        src = src.replace(a, b)
    exec(src, tail.__dict__)

    def reading(Y, a, w, read=tail.reading):
        J = len(Y) - 2
        if any(abs(Y[j + 1, 0]) > np.exp(20) for j in range(J, max(J - 200, 0), -5)):
            return read(Y, a, w)
        print("no power above e^20, not read", flush=True)

    tail.reading = reading
    lc.EXE = os.path.abspath(OPT.get("exe", f"{HERE}/ladder/target/release/ladder"))
    os.makedirs(keep, exist_ok=True)
    tail.OPT.update({"m": str(M), "path": f"{J},{M}", "threads": OPT.get("threads", "1"), "tol": "1e-14", "keep": keep})
    tail.SETTLE = f"{keep}/settle.csv"  # read when the module is imported, so OPT's `table` would come too late
    a, w, Y, Z = lc.read(state)[2:]
    for item in items:
        wt, l, *more = item.split(":")
        wt, l = float(wt), float(l)
        for wn in np.linspace(w, wt, max(1, math.ceil(abs(wt - w) / 0.3 - 1e-3)) + 1)[1:]:
            a, w, Y, Z = tail.settle((a, float(wn), Y, Z), [l], [J])
            print(f"omega {wn:.4f} l {l} J {J} done", flush=True)
        lc.write(f"{keep}/path.txt", M, J, a, w, Y, Z)
        for j2 in map(int, more):
            tail.settle((a, w, Y, Z), [l], [j2])
            print(f"omega {wt:.4f} l {l} J {j2} done", flush=True)


def level(write):
    table = [r for f in (LOWSHAPES, NEAR, SHAPES) for r in csv.DictReader(open(f))]
    at = lambda w, l, J: max(
        (r for r in table if round(float(r["omega"]), 4) == w and float(r["l"]) == l and int(r["J"]) == J),
        key=lambda r: int(r["M"]),
    )
    fits = {}
    for w, places in SETS.items():
        l = np.array([x for x, _ in places])
        y = np.array([float(at(w, x, J)["ln_K"]) for x, J in places])

        def fit(p):
            A = np.array([np.ones_like(l), -np.exp(-p * (l - 6))]).T
            c = la.lstsq(A, y)[0]
            return c, A @ c - y

        (L, D), miss = fit(2)
        best = min((float(np.sum(fit(p)[1] ** 2)), p) for p in np.arange(0.05, 8.001, 0.05))[1]
        fits[w] = [float(L), float(D) * math.exp(12), float(np.sqrt(np.mean(miss**2))), float(np.abs(miss).max()), best]
    x, y = np.log(SIZED), np.log([fits[w][1] for w in SIZED])
    c, q = (float(v) for v in la.polyfit(x, y, 1)[::-1])
    print("omega     L      C        rms    largest  best exponent")
    for w, (L, C, rms, big, p) in fits.items():
        print(f"{w:7.4f} {L:6.3f} {C:8.0f} {rms:8.4f} {big:8.4f} {p:6.2f}")
    print(f"C = exp({c:.3f}) omega^{q:.3f} over omega {SIZED}")
    ahead = []
    for w, ls in NEW.items():
        for name, C in (("C of 4.5356", fits[4.5356][1]), ("C by the power of omega", math.exp(c + q * math.log(w)))):
            below = [C * math.exp(-2 * l) for l in ls]
            ahead += [[w, name, l, f"{C:.0f}", f"{b:.4f}", f"{b - below[-1]:.4f}"] for l, b in zip(ls, below)]
            print(f"omega {w}: {name:24s} below the level at l {ls}: " + " ".join(f"{b:.4f}" for b in below))
    if write:
        with open(LEVEL, "w", newline="") as f:
            out = csv.writer(f)
            out.writerow("omega L C rms largest best_exponent".split())
            out.writerows([w, f"{L:.4f}", f"{C:.0f}", f"{r:.4f}", f"{b:.4f}", f"{p:.2f}"] for w, (L, C, r, b, p) in fits.items())
        with open(AHEAD, "w", newline="") as f:
            out = csv.writer(f)
            out.writerow("omega size l C below_level below_last".split())
            out.writerows(ahead)


def check():
    """plant K, tau, a mode factor and a wave in the first harmonics of three tail solves and two source solves, then read
    them.  The mode factor here is a stand-in, 0.65 sqrt(S/S0): sqrtlaw.py has its own check"""
    globals()["FLOOR"] = 0  # planted coefficients have no solver noise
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
            wave = 0.1 * np.cos(2 * w * np.log(x) + 1)  # the swing left over, as large as the real one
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
    if a[:1] == ["solve"] and len(a) > 2 and "keep" in OPT:
        return solve(a[1], a[2:])
    if a == ["forms"]:
        return forms()
    if a == ["level"]:
        return level("write" in OPT)
    if a[:1] == ["low"] and len(a) > 1:
        return low(a[1:])
    if a[:1] == ["wide"] and len(a) > 4:
        return wide(a[1:])
    if a == ["check"] and OPT.get("mutate", "tau") in ("tau", "mode", "size"):
        return check()
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
