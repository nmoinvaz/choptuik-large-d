"""The odd and even curves of the half-turn rule: what the linear wave in a rest gives (notes/PHASE_CURVES.md, #1326).

Mode j of a solution lags j half turns plus c behind the solution's own wave (notes/GROWTH_LOW_D.md section 4). This
asks where c comes from. From the repository's root, with python-flint, at most three processes of one thread:

  python3 solver/newmath/phase_curves.py forecast                  the estimate by hand, at five rates; reads no table
  python3 solver/newmath/phase_curves.py run TABLE STATES          writes phase_curves.csv from a table D,solution,mode,rate,lag (20 minutes)
  python3 solver/newmath/phase_curves.py compare [--mutate=NAME]           what the note states, from the CSV; exits 1 when it fails
  python3 solver/newmath/phase_curves.py plot [--check]            phase_curves.svg from the CSV

STATES is the folder of the flow solutions (s4_4_G2.txt and so on, as read by growth_low_d.py). Both inputs are the ones the
table was made from and are not in this repository.

Controls, each of which must make `compare` exit 1 (`plot --check --mutate=stale` must fail too): noR (the potential that
reflects nothing in place of the reversal's), swap (the table with odd and even exchanged), lead0 (no reflected part in the
estimate), unfrozen (the full rates in place of the frozen ones), form (the walls' rows in place of the log
slope's), near (the scan at rho0 in place of 1.3 rho0), low (the table 0.1 lower), split (solution 3 at D 6 lowered to solution 5), pt (the same l twice), wave (a wave
invented at D 5).

Rows of phase_curves.csv, by `kind` (c is taken at the distance that follows from the size, as in the table):
  table   rate and c of a solved mode; c_model is c again from the rate and the state in growth_low_d_path.csv
  lead    the estimate by hand at the solved rate: c_model from the core's shift, half = half the odd-even difference that
          one reflection of size |R| can give
  wall    the wave with the reversals' potential and a hard wall that carries the core's phase (one wall per mode)
  bare    the same with a potential that reflects nothing, -6 / cosh^2
  slope   the same potential as `wall`, the core's phase as a log slope at rho0; waves = real waves found
  scan    hard wall at f rho0, solution 4 at D 4: rate holds f, mode the count N of half turns, c_model the rest Phi/pi - N
  pt      the same at rho0 with the potential -l (l + 1) / cosh^2 in place of the reversal's: rate holds l
  at      the estimate by hand at five rates: c_model the mean, half as in `lead`
  full    growing rates of the linearized flow of a stored state, grid c (growth_low_d.py): c_model the phase over half a period
  frozen  the same with the metric's perturbation held at zero, in the flow's own coordinates
"""
import csv
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import growth_low_d as g  # noqa: E402

OUT = os.path.join(HERE, "phase_curves.csv")
SVG = os.path.join(HERE, "phase_curves.svg")
FIELDS = ["kind", "D", "solution", "mode", "rate", "c", "rate_model", "c_model", "half", "waves"]
STATES = [(4, 2), (4, 3), (4, 4), (4, 5), (5, 4), (5, 5), (6, 3), (6, 5), (6, 6)]
# a state that growth_low_d_path.csv lacks: `growth_low_d.py path s6_6.txt 6` on the flow solution of solution 6 at D 6
EXTRA = {(6, 6): dict(period="12.37506379", size="4.6791413", rho0="14.362893")}
AT = [0.5, 1.0, 1.5, 2.0, 2.5]  # rates of the forecast


class State:
    def __init__(o, D, k):
        from flint import arb  # noqa: F401  fails early without python-flint
        r = EXTRA.get((D, k)) or {(int(r["solution"]), float(r["D"])): r for r in g.read(g.PATHS)}[(k, float(D))]
        o.D, o.k, o.h, o.rho0 = float(D), k, float(r["period"]) / 2, float(r["rho0"])
        o.wall = g.Wall(o.D, float(r["period"]), o.rho0)
        o.seen = g.Wave(o.D, float(r["period"]), float(r["size"]))  # the table's distance
        o.m = o.wall.z / o.rho0
        o.shift, o.last, o.A = g.shift(o.D - 2, o.wall.F)

    def nu(o, rate):
        return o.wall.mu - rate * o.h / o.wall.w0

    def rate(o, nu):
        return (o.wall.mu - nu) * o.wall.w0 / o.h

    def B(o, rate):
        return float(o.shift(min(max(rate, 0), o.last))) * math.pi + o.A

    def reflected(o, rate):
        """|R| where the reversal's line meets the wall, as in growth_low_d.passage"""
        import cmath
        x, d = o.nu(rate) / o.rho0, (o.D - 2) * o.h / 2 / o.rho0
        return abs(1 / cmath.sinh(math.pi * (cmath.sqrt(o.m * o.m - x * x) * d - 1j * x * math.sqrt(1 + d * d))))

    def lead(o, rate):
        """c and half the odd-even difference by hand: Wall's lag = j + [arg B - arg A]/pi -+ |R|/pi"""
        e = 1e-3
        ratio = (o.seen.turns(rate + e) - o.seen.turns(rate - e)) / (o.wall.turns(rate + e) - o.wall.turns(rate - e))
        return o.seen.turns(rate) - o.wall.turns(rate) + float(o.shift(rate)), o.reflected(rate) / math.pi * ratio


def reflectionless(c):
    from flint import arb
    return arb(0) if abs(float(c)) > 40 else -6 / c.cosh() ** 2


def waves(s, rho, slope=None, bare=False):
    """the values nu of the waves of the modes' sign that repeat, between the light cone and a wall at rho"""
    keep = g.potential
    if bare:
        g.potential = reflectionless
    try:
        big = s.k > 4
        W = g.waves(s.D, s.h, rho, slope, 64 if big else 56, 240 if big else 160)
    finally:
        g.potential = keep
    return [v for v, sign in W if sign == -1 and -20 < v < 4.5 * max(1, s.h / 7.5)]


def moved_wall(s, nu, B):
    """the zero inside rho0 of the core's wave, which has the phase B at rho0"""
    from scipy.optimize import brentq
    to = (0.5 + B / math.pi) % 1 - 1

    def f(x):
        return (g.phase(nu, s.m * x) - g.phase(nu, s.m * s.rho0)) / math.pi - to

    xs = [s.rho0 * (0.3 + 0.01 * i) for i in range(71)]
    return next((brentq(f, a, b) for a, b in zip(xs, xs[1:]) if f(a) * f(b) < 0), s.rho0)


def log_slope(s, nu, B):
    from scipy.special import jv, yv
    e = 1e-4

    def size(z):
        return math.log(math.hypot(jv(nu, z), yv(nu, z)))

    z = s.wall.z
    return s.m * (size(z + e) - size(z - e) + math.tan(B) * (g.phase(nu, z + e) - g.phase(nu, z - e))) / 2 / e


def solve(s, rates, j, kind):
    """(rate, count of real waves) of mode j in the model, starting at the solved rate; rate None when no wave is its own"""
    rate, count, cache = rates[j], 0, {}
    for it in range(8):
        nu, B = s.nu(rate), s.B(rate)
        if kind == "slope":
            W = waves(s, s.rho0, log_slope(s, nu, B))
        else:
            x = moved_wall(s, nu, B)
            key = round(x, 4)
            if key not in cache:
                cache[key] = waves(s, x, bare=kind == "bare")
            W = cache[key]
        count = len(W)
        if not W:
            return None, 0
        new = s.rate(min(W, key=lambda v: abs(v - nu)))
        if abs(new - rate) < 2e-3:
            own = min(range(len(rates)), key=lambda i: abs(rates[i] - new))
            return (new, count) if own == j else (None, count)
        rate = new if it < 3 else (rate + new) / 2
    return None, count


def state_rows(job):
    D, k, mine = job
    s, out = State(D, k), []
    rates = [q for q, _ in mine]
    kinds = ["wall"] + (["bare"] if D == 4 else []) + (["slope"] if (D, k) == (4, 4) else [])
    for j, (rate, c) in enumerate(mine):
        head = dict(D=D, solution=k, mode=j + 1, rate=f"{rate:.6f}", c=f"{c:.5f}")
        out.append(dict(head, kind="table", c_model=f"{s.seen.turns(rate) - j - 1:.5f}"))
        mean, half = s.lead(min(rate, s.last))
        out.append(dict(head, kind="lead", c_model=f"{mean:.5f}", half=f"{half:.5f}"))
        for kind in kinds:
            new, count = solve(s, rates, j, kind)
            more = {} if new is None else dict(rate_model=f"{new:.6f}", c_model=f"{s.seen.turns(new) - j - 1:.5f}")
            out.append(dict(head, kind=kind, waves=count, **more))
        print(f"D {D} solution {k} mode {j + 1} done", flush=True)
    return out


def scan_rows(f):
    s, out = State(4, 4), []
    rho = f * s.rho0
    for nu in waves(s, rho):
        if -14 < nu < 4.5:
            p = float(g.phase(nu, s.m * rho)) / math.pi
            out.append(dict(kind="scan", D=4, solution=4, mode=round(p), rate=f"{f:.2f}", c_model=f"{p - round(p):.5f}"))
    return out


def pt_rows(l):
    from flint import arb
    s, out, keep = State(4, 4), [], g.potential
    g.potential = lambda c: arb(0) if abs(float(c)) > 40 else -arb(l) * arb(l + 1) / c.cosh() ** 2
    try:
        W = g.waves(s.D, s.h, s.rho0, None, 56, 160)
    finally:
        g.potential = keep
    for nu, _ in W:
        if -14 < nu < 4.5:
            p = float(g.phase(nu, s.m * s.rho0)) / math.pi
            out.append(dict(kind="pt", D=4, solution=4, mode=round(p), rate=f"{l:.2f}", c_model=f"{p - round(p):.5f}"))
    return sorted(out, key=lambda r: r["mode"])


def at_rows():
    out = []
    for D, k in [(4, 4), (5, 4), (6, 3), (6, 5), (6, 6)]:
        s = State(D, k)
        for rate in AT:
            mean, half = s.lead(rate)
            out.append(dict(kind="at", D=D, solution=k, rate=f"{rate:.1f}", c_model=f"{mean:.5f}", half=f"{half:.5f}"))
    return out


FROZEN = [(4, 3, "s3_4"), (4, 4, "s4_4_G2"), (4, 5, "s5_4_G2"), (5, 4, "s4_5_G2")]


def frozen_rhs(f, Z, full=g.Flow.rhs):
    """Flow.rhs with the tangent columns' metric terms (dG, dg, da) set to zero"""
    if Z.ndim == 1:
        return full(f, Z)
    p, d = g.times(f.p, Z), g.times(f.DX, Z)
    p0 = p[:, 0]
    G = np.exp(f.lnG @ (p0 * p0))
    mean = f.avg @ G
    a = (mean - f.X * mean[-1]) / 2
    back = a[f.shared] < 0
    d[f.shared[back]] = g.times(f.DXi, Z)[back]
    b = (f.n - 1) * G - f.n / 2 * mean
    return np.c_[2 * (p0 * b / f.n + a * d[:, 0]) / mean[-1], 2 * (p[:, 1:] * b[:, None] / f.n + a[:, None] * d[:, 1:]) / mean[-1]]


def frozen_rows(job):
    D, k, path = job
    grid, keep, out = g.GRIDS["c"], g.Flow.rhs, []
    o = g.solution(path)
    f, H = g.pieces(o.n, o.h, o, grid)
    Zs, miss, end = g.factors(f, H, o.h, grid)
    H, h = g.closing(f, H, o.h, Zs, end)(H, o.h, miss)
    for kind, rhs in (("full", keep), ("frozen", frozen_rhs)):
        g.Flow.rhs = rhs
        try:
            E = g.spectrum(f, g.factors(f, H, h, grid)[0], h, grid[3], 30)
        finally:
            g.Flow.rhs = keep
        out += [dict(kind=kind, D=D, solution=k, mode=i, rate=f"{r:.6f}", c_model=f"{q:.6f}") for i, (r, q) in enumerate(E, 1) if r > 0.001]
    print(f"D {D} solution {k} frozen metric done", flush=True)
    return out


def run(table, states):
    T = {}
    for r in csv.DictReader(open(table)):
        T.setdefault((int(float(r["D"])), int(r["solution"])), []).append((int(r["mode"]), float(r["rate"]), float(r["lag"])))
    jobs = [(D, k, [(q, c) for _, q, c in sorted(T[D, k])]) for D, k in STATES]
    with ProcessPoolExecutor(3) as pool:
        rows = [row for part in pool.map(state_rows, jobs, chunksize=1) for row in part]
        rows += [row for part in pool.map(scan_rows, [0.9, 1.0, 1.1, 1.2, 1.3, 1.4]) for row in part]
        rows += [row for part in pool.map(pt_rows, [0.75, 1.0, 1.25]) for row in part]
        jobs = [(D, k, os.path.join(states, name + ".txt")) for D, k, name in FROZEN]
        rows += [row for part in pool.map(frozen_rows, jobs) for row in part]
    rows += at_rows()
    with open(OUT, "w") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows in {os.path.relpath(OUT, ROOT)}")
    return 0


def forecast():
    for D in (4, 5):
        s = State(D, 4)
        print(f"solution 4 at D {D}: rate, c_mean, c_odd - c_even (size; the sign is not fixed)")
        for rate in AT:
            mean, half = s.lead(rate)
            print(f"  {rate:.1f}  {mean:.3f}  {2 * half:.3f}")
    return 0


def table_of(kind, rows):
    return {(int(r["D"]), int(r["solution"]), int(r["mode"])): r for r in rows if r["kind"] == kind}


def steps(c):
    """c by mode number to the odd-less-even difference of each pair of neighbours, by the lower number"""
    return {j: (c[j] - c[j + 1]) * (1 if j % 2 else -1) for j in c if j + 1 in c}


def zigzag(c):
    return max(abs(c[j] - (c[j - 1] + c[j + 1]) / 2) for j in c if j - 1 in c and j + 1 in c)


def curve(rows, kind, D, k, column="c_model"):
    """c by mode, without the fastest mode"""
    return {j: float(r[column]) for (d, s, j), r in table_of(kind, rows).items() if (d, s) == (D, k) and j < 2 * k - 1 and r[column]}


def at_rate(rows, D, k, odd, rate):
    """the table's curve of one parity at a rate, and a mark where the rate lies outside its modes"""
    p = sorted((float(r["rate"]), float(r["c"])) for (d, s, j), r in table_of("table", rows).items() if (d, s) == (D, k) and j % 2 == odd and j < 2 * k - 1)
    x, y = [a for a, _ in p], [b for _, b in p]
    return float(np.interp(rate, x, y)), "" if x[0] <= rate <= x[-1] else "*"


def five_rates(rows, check):
    at = {(int(r["D"]), int(r["solution"]), float(r["rate"])): r for r in rows if r["kind"] == "at"}
    print("\nD | rate | c mean: by hand, table | odd-even: by hand (size), table   (* past the last mode of one curve)")
    miss = {}
    for D in (4, 5):
        for rate in AT:
            (a, u), (b, v) = at_rate(rows, D, 5, 1, rate), at_rate(rows, D, 5, 0, rate)
            mean, half = float(at[D, 4, rate]["c_model"]), float(at[D, 4, rate]["half"])
            miss.setdefault(D, []).append(mean - (a + b) / 2)
            print(f"{D} | {rate:.1f} | {mean:.3f}, {(a + b) / 2:.3f}{u or v} | {2 * half:.3f}, {a - b:+.3f}{u or v}")
    check(max(map(abs, miss[4])) < 0.04, f"five rates, D 4: the mean is within {max(map(abs, miss[4])):.3f}")
    check(min(miss[5]) > 0.05, f"five rates, D 5: the mean misses, high by {min(miss[5]):.3f} to {max(miss[5]):.3f}")

    print("\nD 6 | rate | odd modes, table: solutions 3, 5, 6 | mean by hand: solutions 3, 5, 6")
    for rate in (1.0, 1.5, 2.0):
        t = [at_rate(rows, 6, k, 1, rate)[0] for k in (3, 5, 6)]
        m = [float(at[6, k, rate]["c_model"]) for k in (3, 5, 6)]
        print(f"6 | {rate:.1f} | " + " ".join(f"{x:.3f}" for x in t) + " | " + " ".join(f"{x:.3f}" for x in m))
        check(t[0] - t[1] > 0.1 and 4 * (max(m) - min(m)) < t[0] - t[1], f"D 6 at rate {rate:.1f}: solution 3 lies {t[0] - t[1]:.3f} above 5; by hand the three lie within {max(m) - min(m):.3f}")

    print("\nfastest mode | c in the table | mean + |R|/pi by hand")
    T, L, over = table_of("table", rows), table_of("lead", rows), []
    for D, k in STATES:
        j = 2 * k - 1
        c, top = float(T[D, k, j]["c"]), float(L[D, k, j]["c_model"]) + float(L[D, k, j]["half"])
        over.append(c - top)
        print(f"{D} {k} | {c:.3f} | {top:.3f}")
    low = [x for (D, _), x in zip(STATES, over) if D < 6]
    check(min(low) > 0, f"D 4 and 5: the fastest mode lies above the estimate's band, by {min(low):.3f} to {max(low):.3f}")

    z = {}
    for l in (0.75, 1.25):
        c = {int(r["mode"]): float(r["c_model"]) for r in rows if r["kind"] == "pt" and float(r["rate"]) == l}
        z[l] = [(c[j] - (c[j - 1] + c[j + 1]) / 2) * (1 if j % 2 else -1) for j in sorted(c) if j - 1 in c and j + 1 in c]
        print(f"-l(l+1)/cosh^2, l = {l}: odd-even zigzag " + " ".join(f"{x:+.3f}" for x in z[l]))
    check(max(map(abs, z[1.25])) > 5 * max(map(abs, z[0.75])), "a reflection of equal size and opposite sign (l = 0.75 against 1.25) gives no mirrored alternation")


def mutated(rows, mutate):
    if mutate in ("low", "split"):
        for r in rows:
            if r["kind"] == "table" and (mutate == "low" or (r["D"], r["solution"]) == ("6", "3")):
                r["c"] = str(float(r["c"]) - (0.1 if mutate == "low" else 0.13))
    if mutate == "pt":
        other = {r["mode"]: r["c_model"] for r in rows if r["kind"] == "pt" and r["rate"] == "1.25"}
        for r in rows:
            if r["kind"] == "pt" and r["rate"] == "0.75":
                r["c_model"] = other.get(r["mode"], r["c_model"])
    if mutate == "unfrozen":
        rows = [r for r in rows if r["kind"] != "frozen"] + [dict(r, kind="frozen") for r in rows if r["kind"] == "full"]
    if mutate == "form":
        rows = [r for r in rows if r["kind"] != "slope"] + [dict(r, kind="slope") for r in rows if r["kind"] == "wall"]
    if mutate == "near":
        rows = [r for r in rows if not (r["kind"] == "scan" and r["rate"] == "1.30")] + [dict(r, rate="1.30") for r in rows if r["kind"] == "scan" and r["rate"] == "1.00"]
    if mutate == "wave":
        next(r for r in rows if r["kind"] == "wall" and r["D"] == "5")["c_model"] = "0.7"
    return rows


def core_forms(rows, check):
    """where the core is and how its phase is put in"""
    T = table_of("table", rows)
    slope = curve(rows, "slope", 4, 4)
    a, w = steps(curve(rows, "table", 4, 4, column="c")), steps(slope)
    print("\nD 4 solution 4, the core's phase as a log slope at rho0: c " + " ".join(f"{slope[j]:.3f}" for j in sorted(slope))
          + " | table " + " ".join(f"{float(T[4, 4, j]['c']):.3f}" for j in sorted(slope))
          + f" | real waves {min(int(r['waves']) for r in table_of('slope', rows).values())} to {max(int(r['waves']) for r in table_of('slope', rows).values())}")
    same = sum(a[j] * w[j] > 0 for j in w)
    check(same <= 1, f"as a log slope the difference has the table's sign at {same} of {len(w)} pairs")
    print("hard wall at f rho0: f, then the differences of neighbors' rests, by the count of half turns")
    gap = {}
    for f in ("0.90", "1.00", "1.10", "1.20", "1.30", "1.40"):
        c = {int(r["mode"]): float(r["c_model"]) for r in rows if r["kind"] == "scan" and r["rate"] == f}
        gap[f] = {j: abs(c[j] - c[j + 1]) for j in sorted(c) if j + 1 in c and j + 1 < max(c)}
        print(f"{f} | " + " ".join(f"{j}-{j + 1}: {x:.3f}" for j, x in gap[f].items()))
    far = max(x for f in ("1.30", "1.40") for j, x in gap[f].items() if j >= 3)
    check(far < 0.02 and min(gap["1.00"].values()) > 0.1, f"the alternation is at least {min(gap['1.00'].values()):.3f} with the wall at rho0 and at most {far:.3f} from 1.3 rho0 on (modes from 3)")


def metric(rows, check):
    """the modes with and without the metric's answer"""
    T = table_of("table", rows)
    print("\nD solution | growing rates of the modes' sign, full | frozen metric | frozen metric, pairs (rate, phase)")
    for D, k, _ in FROZEN:
        E = {kind: [(float(r["rate"]), float(r["c_model"])) for r in rows if r["kind"] == kind and (int(r["D"]), int(r["solution"])) == (D, k)]
             for kind in ("full", "frozen")}
        real = {kind: sorted(r for r, q in e if abs(q) < 1e-3) for kind, e in E.items()}
        mine = [float(T[D, k, j]["rate"]) for j in range(1, 2 * k)]
        pairs = " ".join(f"({r:.3f}, {q:.3f})" for r, q in E["frozen"] if 1e-3 < q < 3.1)
        print(f"{D} {k} | " + " ".join(f"{r:.3f}" for r in real["full"]) + " | " + (" ".join(f"{r:.3f}" for r in real["frozen"]) or "none") + f" | {pairs}")
        miss = max(min(abs(r - q) for q in real["full"]) for r in mine)
        check(miss < 2e-3, f"D {D} solution {k}: the full rates are the table's {2 * k - 1}, within {miss:.1e}")
        check(not any(r > 0.01 for r in real["frozen"]), f"D {D} solution {k}: with the metric frozen no mode of the modes' sign grows")


def compare(*_):
    mutate = KW.get("mutate", "")
    rows = mutated(list(csv.DictReader(open(OUT))), mutate)
    bad = []

    def check(ok, text):
        print(("PASS " if ok else "FAIL ") + text)
        if not ok:
            bad.append(text)

    T = table_of("table", rows)
    check(max(abs(float(r["c"]) - float(r["c_model"])) for r in T.values()) < 0.003, "the table's c follows from its rates and the stored states")
    tab = {s: curve(rows, "table", *s, column="c") for s in STATES}
    if mutate == "swap":
        tab = {s: {j: c[j + 1 if j % 2 else j - 1] for j in c if (j + 1 if j % 2 else j - 1) in c} for s, c in tab.items()}
    wall = {s: curve(rows, "bare" if mutate == "noR" and s[0] == 4 else "wall", *s) for s in STATES}

    print("\nD solution | table odd-even | by hand: mean miss, largest 2|R|/pi | wall: odd-even, mean miss | bare: zigzag")
    ratios, size, misses = [], [], []
    for s in STATES:
        mean = curve(rows, "lead", *s)
        half = curve(rows, "lead", *s, column="half")
        if mutate == "lead0":
            half = {j: 0.0 for j in half}
        a = steps(tab[s])
        miss = [abs(mean[j] - tab[s][j]) for j in tab[s] if j in mean]
        misses += miss if s[0] < 6 else []
        size += [2 * half[j] / abs(a[j]) for j in a if s[0] < 6 and j in half]
        w = steps(wall[s])
        ratios += [w[j] / a[j] for j in w if j in a and s[0] == 4]
        wm = [abs(wall[s][j] - tab[s][j]) for j in wall[s] if j in tab[s]]
        b = curve(rows, "bare", *s)
        print(f"{s[0]} {s[1]} | " + " ".join(f"{a[j]:+.3f}" for j in sorted(a)) + f" | {sum(miss) / len(miss):.3f}, {2 * max(half.values()):.3f} | "
              + (" ".join(f"{w[j]:+.3f}" for j in sorted(w)) + f", {sum(wm) / len(wm):.3f}" if w else "no wave")
              + (f" | {zigzag(b):.3f}" if len(b) > 2 else ""))
    print()
    check(sum(misses) / len(misses) < 0.08, f"by hand, D 4 and 5: the core's shift gives the mean curve within {sum(misses) / len(misses):.3f} on average")
    size.sort()
    check(size[len(size) // 2] > 1.3 and min(size) > 0.8, f"by hand, D 4 and 5: 2|R|/pi is {min(size):.1f} to {max(size):.1f} times the table's difference, median {size[len(size) // 2]:.1f}")
    four = [s for s in STATES if s[0] == 4]
    signs = [x for s in four for j, x in steps(wall[s]).items() if x * steps(tab[s]).get(j, 0) > 0]
    pairs = sum(len(steps(wall[s])) for s in four)
    check(pairs > 10 and len(signs) == pairs, f"wall, D 4: odd against even has the table's sign at {len(signs)} of {pairs} pairs of modes")
    check(bool(ratios) and max(ratios) > 3 * max(min(ratios), 0.1), f"wall, D 4: the difference is {min(ratios):.1f} to {max(ratios):.1f} times the table's, so its size is not explained")
    flat = [zigzag(curve(rows, "bare", *s)) for s in four if s[1] > 2]
    check(max(flat) < 0.05 and min(zigzag(wall[s]) for s in four if s[1] > 2) > 0.05,
          f"D 4: without reflection no odd-even zigzag (at most {max(flat):.3f}); with it at least {min(zigzag(wall[s]) for s in four if s[1] > 2):.3f}")
    none = [r for r in rows if r["kind"] == "wall" and int(r["D"]) > 4 and r["c_model"]]
    check(not none, "wall, D 5 and 6: no mode has a wave")
    five_rates(rows, check)
    core_forms(rows, check)
    metric(rows, check)
    return 1 if bad else 0


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as G
    from solution_colors import ramp
    color = ramp([1, 2, 3, 4, 5])
    rows = list(csv.DictReader(open(OUT)))
    if KW.get("mutate") == "stale":
        next(r for r in rows if r["kind"] == "table" and r["D"] == "4" and r["solution"] == "4")["c"] = "0.9"
    svg = G.Svg(1180)
    y0 = G.caption(svg, 16, 26, "The odd and even modes lag by two different amounts, and the linear wave in a rest does not yet give them",
                   "c is what a mode lags beyond its number of half turns. Filled dots: solved, odd modes. Open dots: solved, even modes. Color: the solution.")
    x = 22
    for k in (3, 4, 5):
        svg.add(f'<circle cx="{x + 6}" cy="{y0 + 18}" r="7" fill="{color[k]}"/>')
        svg.text(x + 19, y0 + 23, f"solution {k}", size=14, fill=G.INK)
        x += 110
    x = 22
    for text, dash in (("lines: wave with a wall at the core (odd solid, even dashed)", None), ("grey band: estimate by hand, mean and odd-even width", "band")):
        if dash:
            svg.add(f'<rect x="{x + 4}" y="{y0 + 37}" width="30" height="14" fill="{G.INK_SOFT}" fill-opacity=".18"/>')
        else:
            svg.line(x + 4, y0 + 44, x + 34, y0 + 44, G.INK_SOFT, 2)
        svg.text(x + 42, y0 + 49, text, size=14, fill=G.INK)
        x += 440

    def dot(px, py, k, odd, title):
        svg.add(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="4.4" fill="{color[k] if odd else G.SURFACE}" stroke="{color[k]}" stroke-width="2"><title>{title}</title></circle>')

    top, H = y0 + 100, 330
    panels = [(4, 4, 66, top), (4, 3, 440, top), (4, 5, 814, top), (5, 4, 66, top + H + 90), (5, 5, 440, top + H + 90), (6, 5, 814, top + H + 90)]
    T, L, W = table_of("table", rows), table_of("lead", rows), table_of("wall", rows)
    for D, k, px, py in panels:
        svg.text(px, py - 14, f"D = {D}, solution {k}" + ("" if D == 4 else " (the model has no wave)"), size=15, fill=G.INK, weight=700)
        X, Y = G.axes(svg, px, py, 320, H, (0, 3.5), (0.4, 1.1), "growth rate", "c, half turns", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        mine = sorted(j for d, s, j in T if (d, s) == (D, k))[:-1]
        up = [(float(L[D, k, j]["rate"]), float(L[D, k, j]["c_model"]) + float(L[D, k, j]["half"])) for j in mine]
        down = [(float(L[D, k, j]["rate"]), float(L[D, k, j]["c_model"]) - float(L[D, k, j]["half"])) for j in mine]
        svg.add(f'<polygon fill="{G.INK_SOFT}" fill-opacity=".18" points="' + " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in up + down[::-1]) + '"/>')
        for odd in (1, 0):
            line = [(float(W[D, k, j]["rate"]), float(W[D, k, j]["c_model"])) for j in mine if j % 2 == odd and (D, k, j) in W and W[D, k, j]["c_model"]]
            if len(line) > 1:
                dash = "" if odd else ' stroke-dasharray="6 4"'
                svg.add(f'<polyline fill="none" stroke="{color[k]}" stroke-width="2"{dash} points="' + " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in line) + '"/>')
        for j in mine:
            r = T[D, k, j]
            dot(X(float(r["rate"])), Y(float(r["c"])), k, j % 2, f"mode {j}: rate {float(r['rate']):.3f}, c {float(r['c']):.3f}")
    end = G.footnote(svg, ["solver/newmath/phase_curves.csv, #1326"], None,
                     ["numerical evidence; the fastest mode of each solution is left out; solutions 2 at D 4 and 3 and 6 at D 6 are in the CSV only"],
                     top + 2 * H + 90 + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(end)
    if "check" in KW:
        same = open(SVG).read() == text
        print("phase_curves.svg matches the CSV" if same else "phase_curves.svg is out of date")
        return 0 if same else 1
    open(SVG, "w").write(text)
    return 0


KW = {}

if __name__ == "__main__":
    for a in sys.argv[1:]:
        if a.startswith("--"):
            key, _, value = a[2:].partition("=")
            KW[key] = value
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    sys.argv = sys.argv[:1]
    sys.exit(globals()[args[0]](*args[1:]))
