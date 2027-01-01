"""aim_tune_d4.py: aim_tune.py at D = 4, from the solutions stored by the flow program (#1331; notes/AIM_TUNE_D4.md).

    aim_tune_d4.py refs --in=SOL --out=DIR --J=80 [--sols=1,2]   (reference states)
    aim_tune_d4.py border --refs=NPZ ... --margin=1                            (as aim_tune.py border)
    aim_tune_d4.py table --dir=DIR --refs=NPZ[,NPZ] [--out=data]               (data/aim_tune_d4_*.csv)
    aim_tune_d4.py check [--data=data] [--mutate=swap|aim|horizon|rate|known|replaced]  (the forecast's bars)
    aim_tune_d4.py split --refs=NPZ --J=240 --mode=3 --eps=1e-4 --margin=1.75 --cut=1.1 --p=LO,HI [--mutate=same]

SOL is the folder sol/ of the raw data I1326-flow-low-mm5.  A stored solution is H = d(r phi)/dr on an outgoing cone inside the
past light cone, in X = r / R, on slices of half a period (solver/newmath/flow_period).  So phi(X) is the mean of H over [0, X],
with the normalization of one_strength.py.  H is a Taylor series in ln X at the cone, which converges well past it: the start
data are continued by the series itself.

Everything else is aim_tune.py with the constants of D = 4.  Importing this module sets them."""
import csv
import math
import os
import shutil
import sys

import numpy as np

import aim_tune as A
import one_strength as OS

D = 4
DELTA = {1: 3.4454524022278213, 2: 7.696308522514158}               # hp/data/solutions_all_D.csv, D 4
RT_RATES = {1: (2.674078,), 2: (2.877418, 1.761371, 1.112950)}      # notes/CASCADE_DD.md
FILES = {1: "s1_4_G3.txt", 2: "s2_4_G3.txt", 3: "s3_4_G3.txt"}
NUMBERS = dict(N=D - 2, DELTA=DELTA, RT_RATES=RT_RATES,
               PULSE=2.0,           # solution 1 itself reaches 0.5: a dispersal is a dispersal, whatever it passed
               NEAR_Q=0.01,         # the gap ratios of solutions 1 and 2 are 0.1786 and 0.0213
               CUT=0.55,          # at D = 4 --cut=C makes the domain at every cut C / 0.55 times as wide
               FIRST=0.01,          # solution 1's half period is under 0.1 long in this frame
               MARGIN=1.0,          # the references reach 1.59 cone radii
               LATE=-1,             # only a horizon counts: a dispersing run may still be at 2m/r 0.01 when the edge arrives
               KAPPA=4.5,           # with a held end time: solution 2's past light cone is 3.74 (T - u)
               BLOWN=1,             # held end: a field that blows up before T has collapsed, unresolved in a wide domain
               LAST=1e-11,          # a held-end run ends at T - u = LAST T: 1e-6 would stop it at the sixth zero
               SOON=0.002)          # solution 2's gap ratio is 0.021: aim_tune.py's 0.08 would drop every zero after its first
STEP = 2.0                                                          # the time step over the least node spacing times 4 (D = 12: 0.25)


FRAME = 20.0            # the domain after a zero times the square root of |d(d phi/dr)/du| at the center there
LIVE = 24.0             # the domain between zeros times scale()'s Q, at most


def rate(f, F, ls):
    """phi_r and d phi_r/du at the center, in units of the present domain's length"""
    v = f.D0 @ f.high(f.rhs(F)[0])
    return f.cen(F), v


def frame(f, C, Fz, lsz, gap):
    """s = FRAME / sqrt |d(d phi/dr)/du| at the center of the state at a zero.  The last gap is no measure at D = 4: it shrinks 5.6
    times per half period in solution 1 and 47 times in solution 2.  Puts the past light cone near x = 0.31 in solution 1 and 0.89 in
    solution 2."""
    v = rate(f, Fz, lsz)[1]
    return FRAME * np.exp(lsz) / np.sqrt(v if v.real > 0 else -v)


def live(f, F, ls):
    """between zeros s is at most LIVE / Q with Q = sqrt(|d phi_r/du| + 4 phi_r^2) at the center: a scale of the run's own, which
    keeps the cone at x = 0.2 to 0.3 in solution 1, where cutting at zeros alone lets it fall 5.6 times"""
    c, v = rate(f, F, ls)
    return LIVE / np.sqrt((v if v.real > 0 else -v) + 4 * c * c)


def start(R, f, sol, mode, eps, margin):
    """aim_tune.py's start on margin times the reference's domain.  margin 1 is the reference's own, where the past light cone is at
    x = 0.32 in solution 1 and 0.89 in solution 2.  Past it the state is the reference's wide one (the same state before frame() cut
    it, good to 1 / keep domains), and the mode goes on from its value and slope at the edge, leveling off: it is only a perturbation.
    Past the wide state (margin above 1 / keep) the state itself goes on the same way.  Those data are no longer the solution's own.
    A run that leaves solution 2 at once needs the room: its own end point is not solution 2's."""
    S, g = R[f"S{sol}"], A._flow(int(R["J"]))
    v = R[f"v{sol}"][mode - 1] if eps else None
    if margin == 1:
        F = OS.bary(g.x, g.bw, f.x) @ (S + (eps * np.abs(S).max() * v if eps else 0.0))
    else:
        inside = margin * float(R[f"keep{sol}"])
        W, y = R[f"wide{sol}"], inside * f.x
        F = OS.bary(g.x, g.bw, np.minimum(y, 1.0)) @ W
        F = np.where(y <= 1, F, W[-1] + (g.D[-1] @ W) * -np.expm1(-4 * (y - 1)) / 4)
        if eps:
            y = margin * f.x
            far = v[-1] + (g.D[-1] @ v) * -np.expm1(-4 * (y - 1)) / 4
            F = F + eps * np.abs(S).max() * np.where(y <= 1, OS.bary(g.x, g.bw, np.minimum(y, 1.0)) @ v, far)
    return F - F[0]


def aligned(refs, k, z):
    """aim_tune.py's aligned under frame(): the run's state is cut to its own canonical domain, which is the reference's, so neither
    the gap nor C enters.  z is (S, s, gap)."""
    S = z[0]
    g, Sk, xr = A._flow(len(S) - 1), refs[f"S{k}"], float(refs[f"x{k}"])
    gr = A._flow(len(Sk) - 1)
    m = frame(g, 0.0, S, 0.0, 0.0)
    if not m <= 1.05:
        return np.nan, None
    d = OS.bary(g.x, g.bw, m * gr.x) @ S - Sk
    vec = refs[f"vec{k}"]
    return np.abs(d[gr.x <= xr]).max() / np.abs(Sk).max(), np.linalg.solve(vec, A.basis(gr, len(vec))[1] @ d)


def setup():
    """set D = 4 in aim_tune.py and in one_strength.py (also in a fresh worker process)"""
    for k, v in NUMBERS.items():
        setattr(A, k, v)
    A.frame, A.live, A.start, A.aligned = frame, live, start, aligned
    OS.N = D - 2
    OS.Grid.__init__.__defaults__ = (D - 2,)
    OS.mpf_grid.__defaults__ = (D - 2,)
    A.Flow.__init__.__defaults__ = (80, STEP)
    A.DDFlow.__init__.__defaults__ = (80, STEP, None)
    for f in (A.evolve, A.border, A.refs):
        f.__defaults__ = tuple(NUMBERS["CUT"] if v == 0.45 else v for v in (f.__defaults__ or ()))


setup()


class Stored:
    """H on one slice of a stored solution: Chebyshev domains in X (innermost) and in ln X, and the series at the cone"""

    def __init__(self, path, piece=0):
        words = iter(open(path, encoding="utf-8").read().split()[2:])

        def take(kind=float):
            return kind(next(words))

        def two():
            return take() + take()
        n, self.half, self.pieces = two(), two(), take(int)
        assert abs(n - 2) < 1e-12, "a file of D = 4"
        n0, nn, nf, jn = (take(int) for _ in range(4))
        wn, wf, self.x1, self.xs, k = take(), take(), take(), take(), take(int)
        for _ in range(piece + 1):
            j, mm = take(int), take(int)
            u = np.array([two() for _ in range(mm)])
        edges = -self.x1 - np.cumsum([0] + [wn if i < jn else wf for i in range(j)])
        self.series = u[-k - 1:]
        f = np.r_[u[:-k - 1], np.polynomial.polynomial.polyval(-self.x1 / self.xs, self.series)]
        self.core = (math.exp(edges[j]), f[:n0])
        self.domains, at = [], n0 - 1
        for i in range(j - 1, -1, -1):
            m = nn if i < jn else nf
            self.domains.append((edges[i + 1], edges[i], f[at:at + m]))
            at += m - 1

    @staticmethod
    def _cheb(z, f):
        m = len(f)
        x = -np.cos(np.pi * np.arange(m) / (m - 1))
        w = (-1.0) ** np.arange(m)
        w[[0, -1]] *= 0.5
        return OS.bary(x, w, z) @ f

    def H(self, X):
        out = np.empty(len(X))
        b, f = self.core
        m = X <= b
        if m.any():
            out[m] = self._cheb(X[m] / b * 2 - 1, f)
        ln = np.log(np.maximum(X, 1e-300))
        for a, b, f in self.domains:
            m = (ln > a) & (ln <= b)
            if m.any():
                out[m] = self._cheb((ln[m] - a) / (b - a) * 2 - 1, f)
        m = ln > -self.x1
        if m.any():
            out[m] = np.polynomial.polynomial.polyval(ln[m] / self.xs, self.series)
        return out

    def phi(self, X):
        """the mean of H over [0, X], panel by panel between the domain edges"""
        t, w = np.polynomial.legendre.leggauss(40)
        cuts = [0.0, self.core[0]] + [math.exp(b) for _, b, _ in self.domains] + [1.0]
        out = np.empty(len(X))
        for i, y in enumerate(X):
            if y == 0:
                out[i] = self.H(np.zeros(1))[0]
                continue
            e = [c for c in cuts if c < y] + [y]
            total = 0.0
            for a, b in zip(e[:-1], e[1:]):
                total += (b - a) / 2 * (w @ self.H((a + b) / 2 + (b - a) / 2 * t))
            out[i] = total / y
        return out


FAR = 2.0            # the series at the cone is good to 1e-12 up to here
WIDE = {1: 4.5, 2: 1.8, 3: 1.8}     # the domain of a reference guess in cone radii: past what frame() asks for


def data(folder, sol, f, margin, piece=0):
    """phi of one slice of solution sol on x in [0, 1] with the past light cone at x = 1 / margin, less its value at the center.  Past
    X = FAR the series is replaced by a rational approximant of the values below (good to 3e-6 at X = 5)."""
    from scipy.interpolate import AAA
    s = Stored(os.path.join(folder, FILES[sol]), piece)
    X = margin * f.x
    F = np.empty_like(X)
    F[X <= FAR] = s.phi(X[X <= FAR])
    if (X > FAR).any():
        t = np.linspace(0, FAR, 400)
        F[X > FAR] = AAA(t, s.phi(t), rtol=1e-11)(X[X > FAR]).real
    return F - F[0]


def before_zero(folder, sol, lead=5):
    """the slice `lead` slices ahead of a zero of the central d phi/dx (phi_x(0) = H'(0) / 2)"""
    path = os.path.join(folder, FILES[sol])
    pieces = Stored(path).pieces

    def sign(j):
        return np.sign(np.diff(Stored(path, j).H(np.array([0.0, 1e-4])))[0])
    signs = [sign(j) for j in range(pieces)]
    j = next(j for j in range(1, pieces) if signs[j] != signs[j - 1])
    return (j - lead) % pieces


def guess(folder, sol, f, C):
    """a state at a zero in the frame of frame(), off by what the grid's error grows to in a fraction of a half period.  Also the same
    state on all of the domain left at that zero, and the part of it that frame() keeps."""
    F = data(folder, sol, f, WIDE[sol], before_zero(folder, sol))
    zeros = A.evolve(f, F, C, stop_at=1, cutting=False)["zeros"]
    for i, z in enumerate(zeros):
        lam = frame(f, C, z["S"], 0.0, 0.0)
        print(f"  zero {i + 1}: frame over domain {lam:.3f}", flush=True)
        if lam <= 1:
            S = f.cut(z["S"], lam)
            return S - S[0], z["S"] - z["S"][0], lam
    raise SystemExit(f"solution {sol}: no zero of {len(zeros)} has a domain as long as the frame")


def jacobian(J, C, S, ex, h=1e-30):
    """d M / d S on the grid values past the center, by the complex step"""
    unit = np.eye(J + 1)[:, 1:]
    out = list(ex.map(A.half_map, [(J, C, S + 1j * h * unit[:, k]) for k in range(J)]))
    return np.array([M.imag[1:] / h for M, _ in out]).T


def solve(J, C, S, ex, steps=30):
    """damped Newton's method for a fixed point of the half-period map, on every grid value: a step is halved until the map runs
    and its residual falls"""
    def apply(v):
        try:
            M, lam = A.half_map((J, C, v))
        except RuntimeError:
            return None
        return M, lam, np.abs(M - v).max()
    got = apply(S)
    if got is None:
        raise SystemExit("the guess does not reach a zero")
    for it in range(steps):
        M, lam, size = got
        print(f"  Newton step {it}: |M(S) - S| {size:.2e}, Delta {-2 * np.log(lam):.10f}", flush=True)
        if size < 1e-11:
            break
        jac = jacobian(J, C, S, ex)
        d = np.linalg.solve(np.eye(J) - jac, (M - S)[1:])
        for a in 0.5 ** np.arange(10):
            T = S.copy()
            T[1:] += a * d
            new = apply(T)
            if new is not None and new[2] < (1 - a / 4) * size:
                break
        else:
            w = np.linalg.eigvals(jac)
            print("  no step lowers the residual; factors nearest 1: " + " ".join(f"{e:.4g}" for e in w[np.argsort(np.abs(w - 1))][:4]))
            break
        if a < 1:
            print(f"    step cut to {a:.3f}", flush=True)
        S, got = T, new
    return got[2], S, got[1]


def refs(kw):
    """the discrete solutions 1 and 2 at a zero and their linearized half-period maps"""
    from concurrent.futures import ProcessPoolExecutor
    J, C = int(kw.get("J", 80)), A.CUT
    f = A._flow(J)
    os.makedirs(kw["out"], exist_ok=True)
    out = dict(J=J)
    with ProcessPoolExecutor(int(kw.get("procs", 6)), initializer=setup) as ex:
        for k in [int(v) for v in kw.get("sols", "1,2").split(",")]:
            print(f"solution {k}:", flush=True)
            S, out[f"wide{k}"], out[f"keep{k}"] = guess(kw["in"], k, f, C)
            size, S, lam = solve(J, C, S, ex)
            gap = A.evolve(f, S, C, stop_at=1, always=True)["zeros"][0]["gap"]
            Ck = lam / gap
            x = A.cone_x(f, S, C)
            Dk = -2 * np.log(lam)
            print(f"solution {k}: light cone at x {x:.5f}, domain over gap {Ck:.6f}, |M(S) - S| {size:.1e}, Delta {Dk:.10f} "
                  f"(stored {DELTA[k]:.10f}, off {Dk - DELTA[k]:+.1e}), largest phi {np.abs(S).max():.5f}", flush=True)
            r = A.evolve(f, S, C, stop_at=1, always=True, sample=1)
            T = gap / (1 - np.exp(-Dk / 2))
            out[f"amp{k}"] = max((T - row[0]) * abs(row[2]) for row in r["record"])
            out[f"mu_max{k}"] = max(row[3] for row in r["record"])
            print(f"  largest (T - u) |d phi/du| at the center {out[f'amp{k}']:.5f}, largest 2m/r {out[f'mu_max{k}']:.5f}", flush=True)
            w, v = np.linalg.eig(jacobian(J, C, S, ex))
            order = np.argsort(-np.abs(w))
            w, v = w[order], v[:, order]
            print("  map on the grid: largest factors " + " ".join(f"{e.real:.5g}" + (f"{e.imag:+.3g}i" if e.imag else "") for e in w[:5])
                  + " | rates " + " ".join(f"{2 * np.log(abs(e)) / Dk:.5f}" for e in w[:5]), flush=True)
            print("  stored rates " + " ".join(f"{r:.4f}" for r in RT_RATES[k]), flush=True)
            full = np.vstack([np.zeros(J), v])
            out[f"mu{k}"] = out[f"mu{k}_more"] = w
            out[f"v{k}"] = np.array([(full[:, i] / full[np.abs(full[:, i]).argmax(), i]).real for i in range(3)])
            out[f"vec{k}"] = A.basis(f, J)[1] @ full
            out[f"S{k}"], out[f"C{k}"], out[f"x{k}"], out[f"D{k}"] = S, Ck, x, Dk
    np.savez(os.path.join(kw["out"], f"refs_J{J}.npz"), **out)
    return 0


CSV = ("aim_tune_d4_runs.csv", "aim_tune_d4_zeros.csv", "aim_tune_d4_bracket.csv", "aim_tune_d4_field.csv", "aim_tune_d4_refs.csv")


def table(kw):
    """aim_tune.py's table of the border runs under --dir, written as the five files of CSV into --out (default data/)"""
    import tempfile
    out = kw.get("out", os.path.join(A.HERE, "data"))
    os.makedirs(out, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        A.table(dict(kw, out=tmp))
        for name in CSV:
            shutil.move(os.path.join(tmp, name.replace("_d4", "")), os.path.join(out, name))
    path = os.path.join(out, CSV[0])        # the runs, with the finer run that stands for a replaced one
    with open(path, encoding="utf-8", newline="") as f:
        rows = [*csv.DictReader(f)]
    names = {r["run"] for r in rows}
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, [*rows[0], "superseded_by"], lineterminator="\n")
        w.writeheader()
        w.writerows(dict(r, superseded_by=REPLACED.get(r["run"], "") if REPLACED.get(r["run"]) in names else "") for r in rows)
    return 0


REPLACED = {"p_m2_J240": "p_m2_J320"}    # a run with extra zeros, and the same start on a finer grid, which has none


def check(kw):
    """the forecast's bars on the CSV files.  Exit 1 on a missed bar.  --mutate=swap reads solution 2's distance as solution 1's;
    --mutate=aim judges the runs with the end point held wrong in the place of the tuned ones; --mutate=horizon judges the runs with the
    horizon test turned; --mutate=rate takes solution 1's growing rate 5 % high; --mutate=known adds 1e-4 to the strength of a start
    on solution 1; --mutate=replaced takes away the runs that stand for replaced ones.  A run with superseded_by set is printed and
    not judged, and the finer run it names must be among the judged ones."""
    data, mutate = kw.get("data", os.path.join(A.HERE, "data")), kw.get("mutate", "")
    runs, zeros = ([*csv.DictReader(open(os.path.join(data, name), encoding="utf-8"))] for name in CSV[:2])
    kind = {"aim": "aim", "horizon": "turned"}.get(mutate, "tuned")
    replaced = {r["run"]: r["superseded_by"] for r in runs if r["superseded_by"]}
    if mutate == "replaced":
        runs = [r for r in runs if r["run"] not in replaced.values()]
    wrong = ("_Tearly", "_Tlate")          # _Tright holds the end where the tuned run puts it: a check of the holding, judged by no bar
    chosen = [r for r in runs if r["run"].startswith(("s1_", "n_", "p_")) and not r["run"].startswith("n_e0")
              and (r["run"].endswith(wrong) if kind == "aim" else "_T" not in r["run"]) and ("turned" in r["run"]) == (kind == "turned")
              and r["run"] not in replaced]
    q1 = math.exp(-DELTA[1] / 2)
    grow = math.exp(RT_RATES[1][0] * (1.05 if mutate == "rate" else 1) * DELTA[1] / 2)
    bad = []

    def bar(ok, text):
        print(("pass  " if ok else "FAIL  ") + text)
        if not ok:
            bad.append(text)
    bar(len(chosen) >= 2, f"{len(chosen)} runs of kind {kind}")
    grid = {r["run"]: int(r["J"]) for r in chosen}
    for name, by in replaced.items() if kind == "tuned" else ():
        coarse = next(int(r["J"]) for r in runs if r["run"] == name)
        bar(grid.get(by, 0) > coarse, f"{name}: J {coarse}, replaced by {by} and not judged; bar: {by} is judged and finer")
    for r in chosen:
        name = r["run"]
        if not r["zeros_shared"]:
            bar(False, f"{name}: no border ({r['why_lo']})")
            continue
        n = int(r["zeros_shared"])
        bar(n >= 8, f"{name}: J {r['J']}, p {r['p_lo']}, {r['why_lo']} below, {r['why_hi']} above, ends share {n} zeros; bar: 8")
        key = "dist_solution2" if mutate == "swap" else "dist_solution1"
        for end in ("lo", "hi"):
            z = [v for v in zeros if v["run"] == name and v["end"] == end][:n]
            on = [float(v[key]) < A.NEAR and v["gap_ratio"] != "" and abs(float(v["gap_ratio"]) - q1) < A.NEAR_Q for v in z]
            length, at = A.longest(on)
            stay = sum(float(v["dist_solution2"]) < A.NEAR for v in z)
            text = f"{name} {end}: near solution 2 at {stay} zeros, then on solution 1 for {length} half periods"
            if length:
                m = z[at:at + length]
                text += (f" (zeros {at + 1} to {at + length}): gap ratio {np.median([float(v['gap_ratio']) for v in m]):.4f}, largest 2m/r "
                         f"{np.median([float(v['peak']) for v in m]):.4f}, least distance {min(float(v[key]) for v in m):.1e}")
            bar(length >= 3, text + "; bar: 3 half periods")
        d = [float(v["lo_hi_difference"]) for v in zeros if v["run"] == name and v["end"] == "lo"][:n]
        step = [b / a for a, b in zip(d, d[1:]) if 1e-12 < a and b < 1e-3]
        if step:
            g = math.exp(np.median(np.log(step)))
            bar(abs(g / grow - 1) < 0.02, f"{name}: the ends separate by {g:.2f} per half period (median of {len(step)} steps), solution 1's "
                f"growing mode {grow:.2f}: {g / grow - 1:+.2%}, bar 2 %")
        else:
            bar(False, f"{name}: no step of the difference between 1e-12 and 1e-3")
        if r["run"].startswith("s1_") and float(r["eps"]) == 0:
            p = float(r["p_lo"]) + (1e-4 if mutate == "known" else 0)
            bar(abs(p) < 3e-5, f"{name}: the strength of a start on solution 1 is {p:.2e} (bar 3e-5)")
    for r in runs:                          # the start with no mode added: its gap ratio still swings by 0.02, so it is shown, not judged
        if r["run"].startswith("n_e0") and kind == "tuned":
            z = [v for v in zeros if v["run"] == r["run"] and v["end"] == "lo"][:int(r["zeros_shared"])]
            print(f"      {r['run']}: gap ratios " + " ".join(f"{float(v['gap_ratio']):.4f}" for v in z if v["gap_ratio"]))
            print(f"      {r['run']}: distance to solution 1 " + " ".join(f"{float(v['dist_solution1']):.1e}" for v in z))
    print(f"{len(bad)} bars missed")
    return 1 if bad else 0


def split(kw):
    """two float64 runs from solution 2 at the strengths --p=LO,HI: how far their states differ at each zero and how they end.  Exit 0
    when they part into a dispersal and a horizon (a border lies between them), else 1.  --mutate=same runs LO twice."""
    R = dict(np.load(kw["refs"]))
    f = A._flow(int(kw.get("J", 240)))
    F0 = start(R, f, 2, int(kw["mode"]), float(kw["eps"]), float(kw.get("margin", 1)))
    lo, hi = (float(v) for v in kw["p"].split(","))
    hi = lo if kw.get("mutate") == "same" else hi
    a, b = (A.evolve(f, f.load(F0, p), A.CUT, sample=1) for p in (lo, hi))
    for i, (x, y) in enumerate(zip(a["zeros"], b["zeros"])):
        d = np.max(np.abs(np.real(x["S"]) - np.real(y["S"]))) / np.max(np.abs(np.real(x["S"])))
        print(f"zero {i + 1}: gap {float(np.real(x['gap'])):.3e}, the states differ by {float(d):.1e}")
    ends = [(v["why"], float(v["record"][-1][3]), v["end"]) for v in (a, b)]
    for side, (why, mu, u) in zip(("lower", "upper"), ends):
        print(f"{side}: {why} at u {u:.9f}, last 2m/r {mu:.4f}")
    border = ends[0][0] == "disperse" and ends[1][0] == "collapse"
    print("a border: one side disperses, the other forms a horizon" if border else "no border: the two sides do not end apart")
    return 0 if border else 1


def main(argv):
    kw, words = OS.args(argv)
    words = [v for v in words if not v.startswith("--")]
    kw.update({v[2:]: "1" for v in argv if v.startswith("--") and "=" not in v})
    if words[:1] == ["refs"]:
        unknown = set(kw) - {"in", "out", "J", "procs", "sols"}
        if unknown:
            raise SystemExit(f"unknown option: {sorted(unknown)}")
        return refs(kw)
    if words[:1] in (["border"], ["split"]):
        global FRAME, LIVE
        wider = float(kw.get("cut", NUMBERS["CUT"])) / NUMBERS["CUT"]
        FRAME, LIVE = wider * FRAME, wider * LIVE
        return A.main(argv) if words[0] == "border" else split(kw)
    if words[:1] == ["table"]:
        return table(kw)
    if words[:1] == ["check"]:
        return check(kw)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
