#!/usr/bin/env python3
"""border_second.py: tuned borders at D = 4 by the evolution of solver/newmath/family_referee.py (#1331).

    border_second.py ref SOL.txt [--N=16]                    the stored solution's own zero profile and gap ratio, from its piece 0
    border_second.py modes SOL.txt OUT.npz [--N=18 --m=11 --turns=5]   the growing modes of a stored solution, as profiles at piece 0
    border_second.py border OUTDIR SOL.txt [options]          one strength-tuned border, and the difference of its two sides
    border_second.py sched OUTDIR SOL.txt [options] --q=Q     the schedule and start files of one run, for border_second_dd/
    border_second.py fitdd PREFIX SOL [MODES] --sched=F      test 1 on the states of that bisection: the cone fits and whether the domain is used up
    border_second.py checkdd PREFIX [--rates= --s1rate=]      the report of a border_second_dd bisection (test 2 on its differences)

The unknown is h = d(r phi)/dr on outgoing cones, X = r/R with R the radius of the domain's last ray, as in
family_referee.py (Christodoulou 1986).  Nothing of aim_tune*.py is used.  Between two zeros of the central d h/dX the time steps are
fixed, so the map from the strength to the state at the next zero is smooth; at each zero the domain is cut to a ray just outside the
self-similar cone, from a schedule made once (the cut is exact: rays move inward and do not cross, so the data outside a ray never
reach inside it).  2m/r = 1 - gbar/g.  --mutate=adaptive takes the time steps of family_referee's own evolve, which change with
the state, and must make the test of a smooth difference fail."""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "newmath"))
import family_referee as FR  # noqa: E402

np.seterr(all="ignore")
BAR = "bar"


class Segment:
    """one Chebyshev grid of family_referee on a state H, with the fixed time step of its schedule entry"""

    def __init__(s, core, N, dt=None):
        s.core, s.N = core, N
        s.g = FR.Grid(min(0.5 * core, 0.1), 2.0, N, 0.5, N + 4)
        s.dt = dt
        s.w = np.concatenate([[(b - a) / 2 / (n - 1)**2] * n for a, b, n in zip(s.g.ed, s.g.ed[1:], s.g.n)])

    def ratio(s, H):
        g = s.g
        gm = g.B @ np.exp(2 * g.C @ (g.X * (g.DB @ H)**2))
        return float((abs(g.X - gm / gm[-1]) / s.w).max())

    def gm1(s, H):
        g = s.g
        return float((g.B @ np.exp(2 * g.C @ (g.X * (g.DB @ H)**2)))[-1])

    def rk4(s, H, h):
        g = s.g
        U = H[:, None]
        k1 = g.rhs(U)
        k2 = g.rhs(U + h / 2 * k1)
        k3 = g.rhs(U + h / 2 * k2)
        U = U + h / 6 * (k1 + 2 * k2 + 2 * k3 + g.rhs(U + h * k3))
        U[g.inn] = U[g.out]
        return U[:, 0]

    def advance(s, H, tau):
        """floor(tau / dt) steps of dt and one shorter one, so the result is smooth in tau and in H"""
        n = int(tau // s.dt)
        for _ in range(n):
            H = s.rk4(H, s.dt)
        r = tau - n * s.dt
        return s.rk4(H, r) if r > 0 else H

    def slope(s, H):
        return float(s.g.D[0] @ H)


def cfl_dt(seg, H, tau, cfl):
    """family_referee's own step for a piece of length tau (ceil of the count), the control of --mutate=adaptive"""
    return tau / math.ceil(tau * seg.ratio(H) / cfl)


def to_zero(seg, H, R0, chunk=0.02, adaptive=None):
    """evolve from the state H (edge radius R0) to the next zero of the central slope.  Returns H there, the elapsed -ln R, the elapsed
    u, the largest ratio |v| / w met (for the schedule's step), the largest 2m/r of the states passed and a flag: "zero", "hole" (2m/r
    past HOLE, or no finite state, counted as 1) or "none" (no zero in 12 units of -ln R, the field has gone out)"""
    t, u, sign, top, ratio = 0.0, 0.0, 0.0, 0.0, 0.0

    while t < 12:
        if adaptive:
            seg.dt = cfl_dt(seg, H, chunk, adaptive)
        mid = seg.advance(H, chunk / 2)
        new = seg.advance(mid, chunk / 2)
        ratio = max(ratio, seg.ratio(H))
        sl = seg.slope(new)
        gH, gmid, gnew = (seg.gm1(x) for x in (H, mid, new))
        tn = largest_2mr(seg, new) if np.isfinite(new).all() else math.inf
        if not tn <= HOLE:
            return H, t, u, ratio, (tn if math.isfinite(tn) else 1.0), "hole"
        top = max(top, tn)
        if sign and sl * sign < 0:
            a, fa, b, fb = 0.0, seg.slope(H), chunk, sl
            for _ in range(40):
                c = b - fb * (b - a) / (fb - fa)
                fc = seg.slope(seg.advance(H, c))
                a, fa, b, fb = b, fb, c, fc
                if abs(b - a) < 1e-15 or fb == fa or fb == 0:
                    break
            Hz, tz = seg.advance(H, b), t + b
            mz = seg.advance(H, b / 2)
            u += 2 * R0 * b * (math.exp(-t) / gH + 4 * math.exp(-t - b / 2) / seg.gm1(mz) + math.exp(-t - b) / seg.gm1(Hz)) / 6
            return Hz, tz, u, ratio, top, "zero"
        u += 2 * R0 * chunk * (math.exp(-t) / gH + 4 * math.exp(-t - chunk / 2) / gmid + math.exp(-t - chunk) / gnew) / 6
        if not sign and t > 0.2:
            sign = math.copysign(1.0, sl)
        H, t = new, t + chunk
    return H, t, u, ratio, top, "none"


def two_m_over_r(seg, H):
    g = seg.g
    gg = np.exp(2 * g.C @ (g.X * (g.DB @ H)**2))
    return 1 - (g.B @ gg) / gg


def largest_2mr(seg, H):
    return float(two_m_over_r(seg, H)[1:].max())


def regrid(seg, H, Xc, core, N, dt=None):
    """the state seen from the ray at X = Xc of the grid of seg, on a new grid"""
    new = Segment(core, N, dt)
    return new, seg.g.at(H[:, None], Xc * new.g.X)[:, 0]


def core_of(fn):
    """size of the smallest structure of a profile fn(X) at the center, as family_referee.Saved.grids"""
    X = np.r_[0, np.geomspace(1e-7, 1, 3000)]
    return 1 / np.abs(np.gradient(fn(X), X)).max()


HOLE, DISP = 0.95, 0.05
S1_HALF = 1.7227262011139108


class Reference:
    """the profile of a stored solution at its first central zero, seen from the cone, for fitting the cone of another state"""

    def __init__(s, path, N):
        s.o = FR.Saved(path)
        core = core_of(lambda X: s.o(0, X))
        seg = Segment(core, N)
        H = s.o(0, seg.g.X)
        seg.dt = 0.7 / seg.ratio(H)
        s.H, s.t, s.u, _, _, _ = to_zero(seg, H, 1.0)
        s.seg, s.xs = seg, np.linspace(0.02, 1, 300)
        s.turn = np.sign(float((seg.g.D @ seg.g.D)[0] @ s.H))
        s.half = s.o.h

    def fit(s, seg, H):
        """X_c in (0, 1.5] for which H(X_c x) is +- the reference profile, and the rms miss"""
        from scipy.optimize import minimize_scalar
        sg = np.sign(float((seg.g.D @ seg.g.D)[0] @ H)) / s.turn
        A = s.seg.g.at(s.H[:, None], s.xs)[:, 0] * sg

        def miss(Xc):
            return float(np.sum((seg.g.at(H[:, None], Xc * s.xs)[:, 0] - A)**2))
        grid = np.geomspace(0.08, 1.0, 60)
        i = int(np.argmin([miss(x) for x in grid]))
        m = minimize_scalar(miss, bounds=(grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]), method="bounded", options={"xatol": 1e-13})
        return m.x, math.sqrt(m.fun / len(s.xs))


def start_fn(o, Xm, modes=(), eps=()):
    """the profile of the start on X in [0, 1] of a domain whose last ray is Xm times the solution's cone"""
    def f(X):
        v = o(0, X * Xm)
        for m, e in zip(modes, eps):
            v = v + e * m(X * Xm)
        return v
    return f


def run(start, q, schedule, N, cone_ref=None, margin=1.02, fit_max=None, stop_after=None, adaptive=None, kick=None):
    """one run of the start (profile function at X in [0, 1]) times q.  With cone_ref (a Reference) the run fits the cone at each zero
    and appends the cut to schedule ((Xe, core, dt) per segment, the first being the start's); without it, the entries of schedule are
    used, the last one again when it runs out.  kick = (q0, k, a) scales the state at zero k by 1 + a in every run with q >= q0: a
    planted jump of the map, for the control of test 2.  A cut is made only when the cone's fit misses by less than fit_max (option --fit_max,
    1e-2); the data inside any ray are exact, but a cone that drifts inward needs the cuts to stay resolved.  Returns a dict."""
    fit_max = arg("fit_max", 1e-2, float) if fit_max is None else fit_max
    fresh = cone_ref is not None
    cones = list(cone_ref) if isinstance(cone_ref, (list, tuple)) else [cone_ref]
    core = core_of(start) if fresh else schedule[0][1]
    seg = Segment(core, N)
    H = q * start(seg.g.X)
    if fresh:
        schedule.clear()
        seg.dt = 0.7 / seg.ratio(H)
        schedule.append((1.0, core, seg.dt))
    else:
        seg.dt = schedule[0][2]
    out = dict(zero=[], t=[], u=[], top=[], H=[], Xc=[], resid=[], fits=[], status="", last=0.0)
    R0 = 1.0
    for k in range(stop_after or 40):
        if fresh:
            seg.dt = 0.7 / seg.ratio(H)
        Hz, t, u, ratio, top, flag = to_zero(seg, H, R0, adaptive=adaptive)
        if fresh:
            schedule[-1] = (schedule[-1][0], schedule[-1][1], 0.5 / max(ratio, seg.ratio(H)))
        if flag == "hole":
            out["status"], out["last"] = "hole", min(top, 1.0)
            return out
        if flag == "none":
            out["status"], out["last"] = ("disp" if top < 0.5 else "late"), top
            return out
        if kick and q >= kick[0] and k == kick[1]:
            Hz = Hz * (1 + kick[2])
        out["t"].append(t)
        out["u"].append(u)
        out["top"].append(top)
        out["H"].append(Hz.copy())
        R0 *= math.exp(-t)
        out["last"] = largest_2mr(seg, Hz)
        if k >= 1 and top < DISP:
            out["status"] = "disp"
            return out
        if fresh:
            fits = [c.fit(seg, Hz) for c in cones]
            out["fits"].append(fits)
            Xc, res = min(fits, key=lambda f: f[1])
            out["Xc"].append(Xc)
            out["resid"].append(res)
            Xe = min(1.0, Xc * margin) if res < fit_max else 1.0
            core = core_of(lambda X: seg.g.at(Hz[:, None], Xe * X)[:, 0])
            schedule.append((Xe, core, 0.0))
        else:
            Xe, core, _ = schedule[min(k + 1, len(schedule) - 1)]
            if k + 1 >= len(schedule):
                Xe = 1.0
        seg, H = regrid(seg, Hz, Xe, core, N)
        seg.dt = schedule[min(k + 1, len(schedule) - 1)][2] if not fresh else 0.7 / seg.ratio(H)
        R0 *= Xe
    out["status"] = "long"
    return out


def outcome(r):
    return r["status"] if r["status"] in ("hole", "disp") else "long"


def bisect(start, lo, hi, N, ref, rough=12, margin=1.02, adaptive=None, kick=None, log=print, width=0.0):
    """Bisect the strength q between lo (disperses) and hi (forms a horizon).  The first `rough` steps take each run's own time steps
    and cuts (the cone refit); then the schedule of the run nearest the border is fixed for all later runs, so the map from q to the
    state at each zero is smooth.  With adaptive (the mutate control) every run takes its own steps.  Returns the history and the
    final bracket's two runs."""
    hist, sched = [], []

    def go(q, fixed):
        if fixed:
            r = run(start, q, sched, N, cone_ref=None, margin=margin, kick=kick)
        else:
            r = run(start, q, [], N, cone_ref=ref, margin=margin, adaptive=adaptive, kick=kick)
        o = outcome(r)
        hist.append(dict(q=q, out=o, last=r["last"], top=list(r["top"]), t=list(r["t"]), u=list(r["u"]), fixed=fixed, n=len(r["t"])))
        log(f"q={q!r} {o} zeros={len(r['t'])} last2mr={r['last']:.4f} top={np.round(r['top'], 3).tolist()}")
        return r, o

    ra, oa = go(lo, False)
    rb, ob = go(hi, False)
    if {oa, ob} != {"disp", "hole"}:
        raise RuntimeError(f"the bracket does not hold a border: {oa} {ob}")
    if oa == "hole":
        lo, hi, ra, rb = hi, lo, rb, ra
    for i in range(rough):
        q = 0.5 * (lo + hi)
        r, o = go(q, False)
        if o == "disp":
            lo, ra = q, r
        elif o == "hole":
            hi, rb = q, r
        else:
            raise RuntimeError(f"run stays long at q={q!r}")
    if adaptive:
        fixed = False
    else:
        fixed = True
        run(start, 0.5 * (lo + hi), sched, N, cone_ref=ref, margin=margin, kick=kick)
        log(f"schedule from q={0.5 * (lo + hi)!r}: {len(sched)} segments, Xe={[round(s[0], 5) for s in sched]}")
        ra, oa = go(lo, True)
        rb, ob = go(hi, True)
        span = hi - lo
        for _ in range(14):
            if (oa, ob) == ("disp", "hole"):
                break
            span *= 4
            if oa == "hole" and ob == "hole":
                lo = lo - span
                ra, oa = go(lo, True)
            elif oa == "disp" and ob == "disp":
                hi = hi + span
                rb, ob = go(hi, True)
            else:
                raise RuntimeError(f"the fixed schedule flipped the bracket: {oa} {ob}")
        if (oa, ob) != ("disp", "hole"):
            raise RuntimeError(f"the fixed schedule moved the border out of the bracket: {oa} {ob}")
    while True:
        q = 0.5 * (lo + hi)
        if not lo < q < hi or hi - lo < width:
            break
        r, o = go(q, fixed)
        if o == "disp":
            lo, ra = q, r
        elif o == "hole":
            hi, rb = q, r
        else:
            raise RuntimeError(f"run stays long at q={q!r}")
    return hist, (lo, ra), (hi, rb)


def difference_growth(ra, rb):
    """max |H_b - H_a| at each zero both runs reached, and the ratios of successive ones"""
    n = min(len(ra["H"]), len(rb["H"]))
    d = [float(np.abs(rb["H"][k] - ra["H"][k]).max()) for k in range(n)]
    return d, [d[k + 1] / d[k] for k in range(n - 1) if d[k] > 0]


def growing_modes(path, N=18, m=11, Nc=22, turns=5, keep=0.05):
    """the eigenvalues of the linearized half period and the growing modes' eigenvectors as Chebyshev coefficients (in 2X - 1) of
    delta h at piece 0, from the subspace iteration of family_referee.modes (the same matrices); rates are ln|lambda| / half period"""
    import mpmath as mp
    mp.mp.dps = 80
    o = FR.Saved(path)
    G = o.grids(N, 2.0, 0.5, Nc)
    cheb = np.polynomial.chebyshev
    V = np.linalg.qr(cheb.chebvander(2 * G[0].X - 1, m - 1))[0]
    for _ in range(turns):
        V0, R = V.copy(), mp.eye(m)
        for j, g in enumerate(G):
            V, r = np.linalg.qr(g.at(g.evolve(np.c_[o(j, g.X), V], o.h / o.S)[:, 1:], G[(j + 1) % o.S].X))
            R = mp.matrix(r.tolist()) * R
        E, W = mp.eig(mp.matrix((V0.T @ V).tolist()) * R)
    lam = [complex(E[i]) for i in range(m)]
    rate = [math.log(abs(x)) / o.h for x in lam]
    out = []
    for i in sorted(range(m), key=lambda i: -rate[i]):
        if rate[i] < keep:
            continue
        w = np.array([complex(W[k, i]) for k in range(m)])
        w = w / w[np.argmax(abs(w))]
        v = V0 @ w.real
        c = cheb.chebfit(2 * G[0].X - 1, v, m - 1)
        c /= np.abs(cheb.chebval(2 * np.linspace(0, 1, 401) - 1, c)).max()
        out.append((rate[i], lam[i], c, float(abs(w.imag).max())))
    return out


def mode_fn(c, width=0.15, order=1):
    """the mode's polynomial on [0, 1]; beyond the cone its Taylor polynomial of the given order at X = 1 times a Gaussian of the given
    width, so the data are smooth there and the polynomial's growth is not taken as the mode"""
    cheb = np.polynomial.chebyshev
    taylor = [cheb.chebval(1.0, cheb.chebder(c, k, scl=2.0)) / math.factorial(k) for k in range(order + 1)]

    def f(X):
        X = np.asarray(X, dtype=float)
        inside = cheb.chebval(2 * np.minimum(X, 1.0) - 1, c)
        d = np.maximum(X - 1.0, 0.0)
        outside = sum(a * d**k for k, a in enumerate(taylor)) * np.exp(-(d / width)**2)
        return np.where(X <= 1.0, inside, outside)
    return f


def growth_check(d, expect, tol=0.05, lo=1e-10, hi=1e-3, need=3):
    """test 2: the difference d[k] of the two sides at zero k grows smoothly.  Returns (ok, ratios inside the window), where ok means
    at least `need` successive ratios with d between lo and hi, every one within tol of one of the solution's own factors `expect`"""
    inside = [(d[k + 1] / d[k]) for k in range(len(d) - 1) if lo <= d[k] and d[k + 1] <= hi and d[k] > 0]
    fits = [any(abs(r / e - 1) < tol for e in expect) for r in inside]
    run_, best = 0, 0
    for f in fits:
        run_ = run_ + 1 if f else 0
        best = max(best, run_)
    return (best >= need and all(fits)), inside


def selftest():
    """the checker on planted differences: a smooth one must pass, a floor that then jumps must fail, a smooth one with a kink fails"""
    e = [100.15]
    smooth = [1e-14 * 100.15**k for k in range(8)]
    floor = [3e-14, 2e-14, 4e-14, 3e-14, 2e-14, 1e-2, 1.0]
    kink = [1e-14, 1e-12, 1e-10, 3e-8, 1e-6, 1e-4]
    ok = [growth_check(smooth, e)[0], not growth_check(floor, e)[0], not growth_check(kink, e)[0]]
    print("selftest: smooth passes, floor-then-jump fails, kink fails:", ok)
    return all(ok)


def scan_bracket(start, N, ref, lo=0.7, hi=1.3, n=25, margin=1.02, log=print):
    """the first adjacent pair of q on a line from lo to hi whose runs end differently (disp at the smaller q, hole at the larger)"""
    prev = None
    for q in np.linspace(lo, hi, n):
        r = run(start, float(q), [], N, cone_ref=ref, margin=margin)
        o = outcome(r)
        log(f"scan q={q:.5f} {o} zeros={len(r['t'])}")
        if prev and prev[1] == "disp" and o == "hole":
            return prev[0], float(q)
        prev = (float(q), o)
    raise RuntimeError("no disp to hole change on the line")


def arg(name, default=None, cast=str):
    for a in sys.argv[1:]:
        if a.startswith("--" + name + "="):
            return cast(a.split("=", 1)[1])
    return default


def setup(sol, modes_npz=None):
    """the options shared by border and sched: grid size, cone references, start profile and the solution's rates"""
    N, eps, mode = arg("N", 16, int), arg("eps", 0.0, float), arg("mode", 0, int)
    ref = Reference(sol, N)
    ref2 = Reference(arg("other"), N) if arg("other") else None
    cones = [ref] + ([ref2] if ref2 else [])
    ms, rates = (), []
    if eps:
        z = np.load(modes_npz)
        ms, rates = (mode_fn(z["coef"][mode - 1]),), list(z["rates"])
    elif arg("rates"):
        rates = [float(x) for x in arg("rates").split(",")]
    start = start_fn(ref.o, arg("margin0", 1.0, float), ms, (eps,))
    return N, ref, cones, start, rates


def sched_cmd(outdir, sol, modes_npz=None):
    """write the schedule of one fresh run at q (--q) and the start profile at its first grid, for border_second_dd"""
    N, ref, cones, start, _ = setup(sol, modes_npz)
    tag, q = arg("tag", "run"), arg("q", 1.0, float)
    sched = []
    r = run(start, q, sched, N, cone_ref=cones, margin=arg("cut", 1.02, float))
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, tag + "_sched.txt"), "w") as f:
        for xe, core, dt in sched:
            f.write(f"{float(xe)!r} {float(core)!r} {float(dt)!r}\n")
    seg = Segment(sched[0][1], N)
    with open(os.path.join(outdir, tag + "_start.txt"), "w") as f:
        for v in start(seg.g.X):
            f.write(f"{float(v)!r}\n")
    print(f"schedule of q={q!r}: {len(sched)} segments, Xe={[round(float(x[0]), 5) for x in sched]}, zeros {len(r['t'])} {r['status']}")
    return 0


def read_dd_states(path):
    """the states at each zero from `border_second_dd run --dump`: a list of arrays of the hi + lo parts (float64 of the sum)"""
    out = {}
    for line in open(path):
        k, hi, lo = line.split()
        out.setdefault(int(k), []).append(float(hi) + float(lo))
    return [np.array(out[k]) for k in sorted(out)]


def fitdd_cmd(prefix, sol, modes_npz=None):
    """test 1 on the states the Rust bisection dumped at each zero of its two last runs (PREFIX_states_lo.txt, _hi.txt, with --sched):
    the cone fit of each to the two references, and whether the domain is used up, meaning X_c of the better fit is not below
    --xmax (0.95) at a zero whose fit misses by less than --fit_max (0.03).  --mutate=scale multiplies the states by 1.3 and must fail; --name0 names the first reference"""
    N, ref, cones, start, _ = setup(sol, modes_npz)
    sched = [tuple(float(x) for x in l.split()) for l in open(arg("sched")) if l.strip()]
    xmax, fit_max, mutate = arg("xmax", 0.95, float), arg("fit_max", 0.03, float), arg("mutate", None)
    names = [arg("name0", "S2"), "S1"]
    ok, good = True, 0
    for side in ("lo", "hi"):
        st = {}
        for l in open(f"{prefix}_states_{side}.txt"):
            k, a, b = l.split()
            st.setdefault(int(k), []).append(float(a) + float(b))
        for k in sorted(st):
            seg = Segment(sched[min(k - 1, len(sched) - 1)][1], N)
            H = np.array(st[k]) * (1.3 if mutate == "scale" else 1.0)
            fits = [c.fit(seg, H) for c in cones]
            j = int(np.argmin([f[1] for f in fits]))
            fine = fits[j][1] < fit_max
            good += fine
            ok = ok and not (fine and fits[j][0] >= xmax)
            print(f"{side} zero {k}: " + "  ".join(f"{names[i]} Xc {f[0]:.4f} rms {f[1]:.2e}" for i, f in enumerate(fits))
                  + f"  best {names[j]}{' (fits)' if fine else ''}")
    ok = ok and good > 0
    if mutate:
        print(f"mutate={mutate}: the check must fail, and it {'fails' if not ok else 'passes'}")
    print("domain not used up at every fitted zero (test 1):", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def checkdd_cmd(prefix):
    """the report of a border_second_dd bisection: p*, the difference of the two sides per zero and its ratios against the solutions'
    own factors, the u-gap ratios, the last 2m/r of the ten runs nearest the border on each side, and test 2 on the differences"""
    import csv
    from fractions import Fraction
    mutate = arg("mutate", None)
    rows = list(csv.DictReader(open(prefix + "_hist.csv")))
    diff = list(csv.DictReader(open(prefix + "_diff.csv")))
    sides = {r["side"]: r for r in csv.DictReader(open(prefix + "_sides.csv"))}
    d = [float(r["max_abs_H_hi_minus_H_lo"]) for r in diff]
    ratios = [d[k + 1] / d[k] for k in range(len(d) - 1) if d[k] > 0]
    s2 = [math.exp(float(x) * arg("s2half", 3.8481542612570756, float)) for x in arg("rates", "", str).split(",") if x]
    expect = s2 + [math.exp(float(x) * S1_HALF) for x in arg("s1rate", "", str).split(",") if x]
    ok, inside = growth_check(d, expect, lo=arg("win_lo", 1e-10, float)) if expect else (None, [])
    q = {nm: Fraction(float(r["q_hi"])) + Fraction(float(r["q_lo"])) for nm, r in sides.items()}
    print(f"border between q_lo and q_hi, width {float(q['hi'] - q['lo']):.3e}, p* = {float((q['lo'] + q['hi']) / 2 - 1):.12e} "
          f"(the double-double bisection's last bracket)")
    print("difference of the two sides per zero:", " ".join(f"{x:.2e}" for x in d))
    print("successive ratios:", " ".join(f"{x:.3f}" for x in ratios), " expected factors:", " ".join(f"{x:.3f}" for x in expect))
    for nm in ("lo", "hi"):
        u = np.array([float(x) for x in sides[nm]["u_gaps"].split()])
        print(nm, sides[nm]["outcome"], "zeros", sides[nm]["zeros"], "gap ratios", " ".join(f"{x:.5f}" for x in u[1:] / u[:-1]))
    print("nearest ten runs on each side, last 2m/r:")
    for side in ("disp", "hole"):
        print(" ", side, " ".join(f"{float(e['last_2m_over_r']):.4f}" for e in [e for e in rows if e["outcome"] == side][-10:]))
    print(f"runs {len(rows)}; zeros of the nearest ten: disp", [int(e["zeros"]) for e in [e for e in rows if e["outcome"] == "disp"][-10:]],
          "hole", [int(e["zeros"]) for e in [e for e in rows if e["outcome"] == "hole"][-10:]])
    if mutate:
        print(f"mutate={mutate}: the check must fail, and it {'fails' if ok is False else 'passes'}")
    if ok is not None:
        print("smooth growth of the difference (test 2):", "PASS" if ok else "FAIL")
    if arg("case"):
        write_case(arg("case"), float((q["lo"] + q["hi"]) / 2 - 1), float(q["hi"] - q["lo"]), d, ratios, sides, ok)
    return 0 if ok in (True, None) else 1


CSV_OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "border_second.csv")
CSV_HEAD = ["case", "p_star", "bracket_width", "zero", "max_abs_H_hi_minus_H_lo", "ratio_to_previous", "zeros_disp_side", "zeros_hole_side", "test2"]


def write_case(case, pstar, width, d, ratios, sides, ok):
    """the rows of one case of border_second.csv: the difference of the two sides per zero; another run of the same case replaces its rows"""
    import csv
    old = [r for r in csv.reader(open(CSV_OUT))][1:] if os.path.exists(CSV_OUT) else []
    old = [r for r in old if r[0] != case]
    new = [[case, f"{pstar:.12e}", f"{width:.3e}", k + 1, f"{x:.6e}", f"{d[k] / d[k - 1]:.5f}" if k and d[k - 1] > 0 else "", sides["lo"]["zeros"], sides["hi"]["zeros"],
            {True: "PASS", False: "FAIL", None: ""}[ok]] for k, x in enumerate(d)]
    with open(CSV_OUT, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(CSV_HEAD)
        w.writerows(old + new)


def border_cmd(outdir, sol, modes_npz=None):
    import csv
    mutate = arg("mutate", None)
    tag = arg("tag", "run")
    N, ref, cones, start, rates = setup(sol, modes_npz)
    cut = arg("cut", 1.02, float)
    log = lambda m: print(m, flush=True)
    lo, hi = arg("lo", None, float), arg("hi", None, float)
    if lo is None:
        lo, hi = scan_bracket(start, N, cones, margin=cut, log=log)
    hist, (ql, ra), (qh, rb) = bisect(start, lo, hi, N, cones, margin=cut, rough=arg("rough", 12, int), adaptive=0.7 if mutate == "adaptive" else None,
                                           kick=(arg("kick_q", 0.0, float), 1, 1e-3) if mutate == "kick" else None, log=log,
                                           width=arg("width", 0.0, float))
    d, ratios = difference_growth(ra, rb)
    expect = [math.exp(r * ref.half) for r in rates if r > 0.5] + [math.exp(float(x) * S1_HALF) for x in arg("s1rate", "", str).split(",") if x]
    ok, inside = growth_check(d, expect, lo=arg("win_lo", 1e-10, float)) if expect else (None, [])
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, tag + "_hist.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["q", "outcome", "zeros", "last_2m_over_r", "fixed_schedule", "top_2m_over_r_per_zero", "u_gap_per_zero"])
        for e in hist:
            w.writerow([repr(e["q"]), e["out"], e["n"], f"{e['last']:.6g}", int(e["fixed"]), " ".join(f"{x:.5f}" for x in e["top"]),
                        " ".join(f"{x:.9e}" for x in e["u"])])
    with open(os.path.join(outdir, tag + "_diff.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["zero", "max_abs_H_hi_minus_H_lo", "ratio_to_previous"])
        for k, x in enumerate(d):
            w.writerow([k + 1, f"{x:.6e}", f"{d[k] / d[k - 1]:.5f}" if k else ""])
    print(f"border between {ql!r} and {qh!r}, p* = {0.5 * (ql + qh) - 1:.9e}")
    print("difference of the two sides per zero:", " ".join(f"{x:.2e}" for x in d))
    print("successive ratios:", " ".join(f"{x:.3f}" for x in ratios), " expected factors:", " ".join(f"{x:.3f}" for x in expect))
    for nm, r in (("lo", ra), ("hi", rb)):
        u = np.array(r["u"])
        print(nm, r["status"], "zeros", len(r["t"]), "gap ratios", " ".join(f"{x:.5f}" for x in u[1:] / u[:-1]), "Xc", " ".join(f"{x:.5f}" for x in r["Xc"]))
    print("nearest ten runs on each side, last 2m/r:")
    for side in ("disp", "hole"):
        print(" ", side, " ".join(f"{e['last']:.4f}" for e in [e for e in hist if e["out"] == side][-10:]))
    if mutate:
        print(f"mutate={mutate}: the check must fail, and it {'fails' if ok is False else 'passes'}")
    if ok is not None:
        print("smooth growth of the difference (test 2):", "PASS" if ok else "FAIL")
    if arg("case"):
        write_case(arg("case"), 0.5 * (ql + qh) - 1, qh - ql, d, ratios, {"lo": {"zeros": len(ra["t"])}, "hi": {"zeros": len(rb["t"])}}, ok)
    return 0 if ok in (True, None) else 1


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    if cmd == "modes":
        res = growing_modes(sys.argv[2])
        for r, lam, c, im in res:
            print(f"rate {r:.6f} lambda {lam.real:+.6e} imag of vector {im:.1e}")
        np.savez(sys.argv[3], rates=[r for r, *_ in res], lam=[x.real for _, x, *_ in res], coef=[c for *_, c, _ in res])
        sys.exit(0)
    if cmd == "fitdd":
        sys.exit(fitdd_cmd(sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 and not sys.argv[4].startswith("--") else None))
    if cmd == "checkdd":
        sys.exit(checkdd_cmd(sys.argv[2]))
    if cmd == "sched":
        sys.exit(sched_cmd(sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 and not sys.argv[4].startswith("--") else None))
    if cmd == "border":
        sys.exit(border_cmd(sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 and not sys.argv[4].startswith("--") else None))
    sys.exit(__doc__)
