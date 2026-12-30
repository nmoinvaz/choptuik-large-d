#!/usr/bin/env python3
"""Rates of the l-lobed perturbation of solution 1 by the light-cone solve of cone_match.py, and the D where each
shape starts to grow (#1335, notes/OUT_OF_ROUND_EDGES.md).

cone_match.py steps with a fixed step, which is unstable for the high harmonics once c - x is small: below D 4 it
falls to 0.019 at D 3.5 (c = alpha / a, in x = r / (-t)).  Here the step follows c - x, the background is rebuilt with a smaller
step, its light-cone series is used only for 1 - x <= 0.15 (it converges only near x = 1 here), and the circle from
which the perturbation's series is read has radius 0.18.  cone_match's center side divides by the K_x coefficient of C,
which changes sign below D 3.75; a second form keeps K_x as an unknown and does not divide.  The tables use
cone_match's form, the _k tables the second one.

    python3 round_edges.py solve STATE.npz --l=L --guess=RE,IM [--J=12,16,20] [--cfl=1] [--form=k] [--mutate=coupling|cone]
    python3 round_edges.py first --from=scalar_waves_rates.csv --cross=scalar_waves_cross.csv
                  # round_edges_first.csv and round_edges_first_zeros.csv: the first program's rates and zeros, from the
                  # tables of scalar_waves.py on branch wip/i1335-scalarw
    python3 round_edges.py first --blind --from='DIR/l*_D*.csv'     # round_edges_blind_first.csv, from the runs
                  # scalar_waves.py rates SAMPLES L --checks=0 --refine=0 (--dxi=0.01 at L = 10) at L = 5, D 3.55, and
                  # L = 10, D 3.5
    python3 round_edges.py first --holes --from='DIR/l*_D*.csv'     # round_edges_holes_first.csv, from the runs
                  # scalar_waves.py rates BG L --csv=DIR/lL_DD.csv (--refine=0 for D >= 5.5), L = 3, 4, on the samples
                  # light_rays.py sample STATE --Nq=160 --refine=20 of the lifted states, D = 4.25 to 6
    python3 round_edges.py run SET --states=DIR,DIR [--procs=6] [--only=L,L] [--resume] [--form=k]
                  # SET: two, edge, blind, vary, holes, forms, second, holesj (after holes), other
    python3 round_edges.py edges              # round_edges.csv, round_edges_summary.csv (the D where Re lambda is 0)
                  # and round_edges_cross.csv (both programs where they share a D)
    python3 round_edges.py bg STATE.npz...    # round_edges_bg.csv: the smallest c - x and the zeros of the divisor
    python3 round_edges.py check [--mutate=coupling|cone|start|form] [--procs=3]     # controls; exit 1 with a FAIL line

The tables: round_edges_two.csv (run two), round_edges_edge.csv (run edge), round_edges_blind.csv (run blind),
round_edges_vary.csv (run vary), round_edges_holes.csv (run holes), round_edges_forms.csv (run forms: l = 1, 2 at
D 3.7 in three center forms, l = 4 at D 3.55 with the graded and the fixed step, l = 10 at D 3.52 for the residual,
l = 1 at finer settings, l = 4 at D 6 from starts near -2.179); with --form=k round_edges_two_k.csv, round_edges_edge_k.csv, round_edges_blind_k.csv and
round_edges_holes_k.csv; round_edges_second.csv (run second) follows the second growing mode of l = 8 and 10 up
from D 3.5; round_edges_holesj.csv (run holesj) takes l = 4 above D 4, where 16 and 20 harmonics differ, on to 24
and 28; round_edges_other.csv (run other) takes another l = 4 root, found at D = 6 near -2.2 + 0.6i, down in D, then the slowest root found at each D from three starts.
--states lists the folders of the states of
solution 1; hp/data/lowD_states is searched too.  Float64 only; no 80-bit longdouble.  Needs numpy, scipy, sympy, and
for `edges` the multidouble package of requirements-dd.txt."""
import csv
import glob
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
import la  # noqa: E402
from cone_match import Problem, residual, fold, options, LOW  # noqa: E402
from cone_match_bg import Background  # noqa: E402

SETTINGS = dict(h=4e-3, xm=0.55, us=0.15, rho=0.18, ncirc=108, ku=36, x0=2e-4)


class Bg(Background):
    UC = 0.1500001

    def __init__(s, path, h=None):
        M = int(json.loads(str(np.load(path)["meta"]))["M"])
        super().__init__(path, h=h or (2.5e-4 if M <= 96 else 1.25e-4))
        s.XC = max(Background.XC, s.nodes[0])                     # some states start at 0.02: the center series to there
        s._gap = None

    def gap(s, x):
        """min over tau of c - x"""
        if s._gap is None:
            xs = [float(v) for v in np.concatenate([np.linspace(0.0005, 0.01, 8), np.linspace(0.0125, 0.3, 116),
                                                    np.linspace(0.31, 0.9, 60)])]
            vals = s.fields(xs)
            s._gap = (np.array(xs), np.array([(vals[t][0][3].real - t).min() for t in xs]))
            assert np.isfinite(s._gap[1]).all() and s._gap[1].min() > 0, ("c - x", s._gap[1].min())
        return float(np.interp(x, *s._gap))


class Toeplitz(dict):
    """{x: {equation: {(field, derivative): harmonics -dmax..dmax and a zero}}}, read as matrices: the matrices of every
    point at once would take gigabytes"""

    def __init__(s, problem):
        super().__init__()
        s.p, s.index = problem, {}

    def __getitem__(s, x):
        p, out = s.p, {}
        Nt, dmax = p.bg.Nt, p.dmax
        for name, terms in super().__getitem__(x).items():
            rows = p.mO if name == "W" else p.mE
            out[name] = {}
            for (f, d), h in terms.items():
                key = (name == "W", f == "chi")
                if key not in s.index:
                    diff = rows[:, None] - p.harm[f][None, :]
                    s.index[key] = np.where(np.abs(diff) < Nt // 2, diff + dmax, 2 * dmax + 1)
                out[name][(f, d)] = h[s.index[key]]
        return out


class Stepped(Problem):
    """cone_match's problem with steps of at most cfl (c - x) / (omega m), m the highest harmonic: the turn in phase per
    step is then cfl"""
    KEEP = ("E1", "E2", "C", "W")

    def __init__(p, bg, l, J, cfl=1.0, mutate=None, **change):
        super().__init__(bg, l, J=J, mutate=mutate, **{**SETTINGS, **change})
        p.cfl = cfl
        p.keep = True
        p.dmax = 2 * (2 * J + 1)                                                 # the largest row - column harmonic
        p._pre = Toeplitz(p)

    def precompute(p, xs):
        new = [x for x in xs if x not in p._pre]
        if not new:
            return
        take = np.arange(-p.dmax, p.dmax + 1) % p.bg.Nt
        for x, (v, vx) in p.bg.fields(new).items():
            S = p.combine(p.samples(("E1", "E2", "G", "T", "W"), x, v, vx))
            p._pre[x] = {name: {fd: np.append((np.fft.fft(c) / p.bg.Nt)[take], 0) for fd, c in S[name].items()} for name in p.KEEP}

    def rk4(p, g, Y, matrix, fixed, path, log=False, first=0):
        """cone_match's rk4, keeping each step's end matrix for the next step, and each step's values only when the mode
        is to be rebuilt (p.keep): at J 36 they are a gigabyte"""
        A1 = None
        for i, (a, b) in enumerate(zip(g[:-1], g[1:])):
            a, b = float(a), float(b)
            mid = float(np.exp((np.log(a) + np.log(b)) / 2)) if log else (a + b) / 2
            h = np.log(b / a) if log else b - a
            A0, Am, A1 = matrix(a) if A1 is None else A1, matrix(mid), matrix(b)
            k1 = A0 @ Y
            k2 = Am @ (Y + h / 2 * k1)
            k3 = Am @ (Y + h / 2 * k2)
            k4 = A1 @ (Y + h * k3)
            Y = Y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            T = None
            if (i + 1) % p.every == 0 or i == len(g) - 2:
                Y, T = p.renormalise(Y, fixed, ("n", first + i))
            path.append((b, Y if p.keep or i == len(g) - 2 else None, T))
        return Y

    def solve(p, guess, fixed=None, tol=1e-7, maxit=40, say=None, dl=2e-4, far=0.05):
        """cone_match's successive linear problems with dM taken from the last two points, so one matching per step: the
        step is the smallest delta with (M + delta dM) w = 0"""
        from scipy.linalg import eig
        fixed = {} if fixed is None else fixed
        z0, z1 = complex(guess), complex(guess) + dl * (1 + 1j)
        M0, M = p.matching(z0, fixed), p.matching(z1, fixed)
        for it in range(maxit):
            with np.errstate(all="ignore"):
                ev = eig(M, -(M - M0) / (z1 - z0), right=False)
            ev = ev[np.isfinite(ev)]
            step = ev[np.argmin(np.abs(ev))]
            if abs(step) > far:
                step *= far / abs(step)
            if say:
                say(f"  it {it}: lambda {(z1 + step).real:+.10f} {(z1 + step).imag:+.10f}i  step {abs(step):.2e}")
            if abs(step) < tol:
                sv = np.linalg.svd(M, compute_uv=False)                 # M is at the point before this last small step
                fixed["second"] = sv[-2] / sv[0]
                return z1 + step, fixed["second"] > 1e-11, fixed         # else every lambda passes: not a root
            z0, z1, M0 = z1, z1 + step, M
            M = p.matching(z1, fixed)
        return z1, False, fixed

    def step(p, x):
        return p.cfl * p.bg.gap(x) / (p.om * (2 * p.J + 1))

    def grid_centre(p):
        a, x = [p.x0], p.x0
        while x < 0.05:
            x *= np.exp(min(25 * p.h, p.step(x) / x))
            a.append(x)
        a[-1] = 0.05
        b, x = [], 0.05
        while x < p.xm:
            x += min(p.h, p.step(x))
            b.append(x)
        b[-1] = p.xm
        p.na = len(a)
        return np.array(a + b)

    def grid_cone(p):
        g, x = [1 - p.us], 1 - p.us
        while x > p.xm:
            x -= min(p.h, p.step(x))
            g.append(x)
        g[-1] = p.xm
        return np.array(g)


class Regular(Stepped):
    """The centre leg without the division by the K_x coefficient of C, which changes sign at x = 0.012 to 0.07 below
    D 3.75.  K_x = k is an unknown and G_tt gives k_x (its K_xx coefficient has one sign).  The regular solutions at the
    centre are as many as before, nE + nO, and satisfy C there (those that break it are singular); the Bianchi identity
    carries C outward.  y = (H1, H2, K, chi, z, k).  The cone leg is cone_match's."""
    KEEP = ("E1", "E2", "C", "G", "W")


    def blocks(p):
        sizes = [p.nE, p.nE, p.nE, p.nO, p.nO, p.nE]
        off = np.concatenate([[0], np.cumsum(sizes)])
        return {f: slice(off[i], off[i + 1]) for i, f in enumerate(("H1", "H2", "K", "chi", "z", "k"))}, sizes

    def column(p, sl, lam, f, a, b, M):
        """the term M d_tau^a d_x^b f as (columns, block), for the unknowns the state holds"""
        if a:
            M = M * ((1j * p.om * p.harm[f] + lam) ** a)[None, :]
        if b == 0:
            return sl[f], M
        assert b == 1 and f in ("K", "chi"), (f, a, b)
        return sl["k" if f == "K" else "z"], M

    def matrix_k(p, x, lam):
        T = p._pre[x]
        sl, sizes = p.blocks()
        nE, nO, dim = p.nE, p.nO, sum(sizes)
        hm = np.zeros((2 * nE, 2 * nE), complex)
        hr = np.zeros((2 * nE, dim), complex)
        for i, name in enumerate(("E1", "E2")):
            row = slice(i * nE, (i + 1) * nE)
            for (f, (a, b)), M in T[name].items():
                if b and f in ("H1", "H2"):
                    assert b == 1 and a == 0, (name, f, a, b)
                    hm[row, slice(0, nE) if f == "H1" else slice(nE, 2 * nE)] += M
                else:
                    col, B = p.column(sl, lam, f, a, b, M)
                    hr[row, col] += B
        h = -np.linalg.solve(hm, hr)
        second = {"W": ("chi", nO, sl["z"]), "G": ("K", nE, sl["k"])}
        out = {}
        for name, (own, n, _) in second.items():
            lead, rest = np.zeros((n, n), complex), np.zeros((n, dim), complex)
            for (f, (a, b)), M in T[name].items():
                if b == 2:
                    assert f == own and a == 0, (name, f, a, b)
                    lead += M
                elif b == 1 and f in ("H1", "H2"):
                    if a:
                        M = M * ((1j * p.om * p.harm[f] + lam) ** a)[None, :]
                    rest += M @ (h[:nE] if f == "H1" else h[nE:])
                else:
                    col, B = p.column(sl, lam, f, a, b, M)
                    rest[:, col] += B
            out[name] = -np.linalg.solve(lead, rest)
        A = np.zeros((dim, dim), complex)
        A[sl["H1"]], A[sl["H2"]] = h[:nE], h[nE:]
        A[sl["K"], sl["k"]] = np.eye(nE)
        A[sl["chi"], sl["z"]] = np.eye(nO)
        A[sl["z"]] = out["W"]
        A[sl["k"]] = out["G"]
        return A

    def constraint(p, x, lam):
        """the rows N with N y = 0 that say C holds"""
        sl, sizes = p.blocks()
        N = np.zeros((p.nE, sum(sizes)), complex)
        for (f, (a, b)), M in p._pre[x]["C"].items():
            col, B = p.column(sl, lam, f, a, b, M)
            N[:, col] += B
        return N

    def expo(p):
        return np.repeat([p.l + 1.0, p.l, p.l, p.l, p.l - 1.0, p.l - 1.0], p.blocks()[1])

    def centre_matrix(p, x, lam):
        e = p.expo()
        scale = x ** (e - p.l)
        return x * p.matrix_k(x, lam) * scale[None, :] / scale[:, None] - np.diag(e)

    def centre_leg(p, lam, fixed):
        e, i = p.expo(), p.na - 1
        Y, T = p.renormalise(p.centre_start(lam, fixed), fixed, "start")
        path = [(float(p.gc[0]), Y, T)]
        Y = p.rk4(p.gc[:p.na], Y, lambda x: p.centre_matrix(x, lam), fixed, path, log=True)
        path = [(x, None if V is None else float(x) ** e[:, None] * V, T) for x, V, T in path]
        Y, T = p.renormalise(path[-1][1], fixed, "join")
        x = path[-1][0]
        path.append((x, Y, T))
        Y = p.rk4(p.gc[i:], Y, lambda x: p.matrix_k(x, lam), fixed, path, first=i)
        return Y, path

    def matching(p, lam, fixed, record=False):
        p.keep = record
        Yc, pc = p.centre_leg(lam, fixed.setdefault("c", {}))
        Ys, ps = p.cone_leg(lam, fixed.setdefault("s", {}))
        n = Ys.shape[0]                                              # k is the last block: dropped
        M = np.concatenate([Yc[:n], Ys], axis=1)
        return (M, [(x, Y[:n], T) for x, Y, T in pc], ps) if record else M

    def c_violation(p, lam, fixed, xs=(0.1, 0.3, 0.55)):
        """|C y| against the sizes of its terms on the mode, at the centre side's x nearest to xs"""
        M, _, _ = p.matching(lam, fixed, record=True)
        vh = np.linalg.svd(M)[2]
        _, pc = p.centre_leg(lam, fixed["c"])
        sol = p.unwind(pc, vh[-1].conj()[:pc[-1][1].shape[1]])
        worst = 0.0
        for want in xs:
            x = min(sol, key=lambda k: abs(k - want))
            p.precompute([x])
            y, sl = sol[x], p.blocks()[0]
            terms = []
            for (f, (a, b)), m in p._pre[x]["C"].items():
                col, B = p.column(sl, lam, f, a, b, m)
                terms.append(B @ y[col])
            inner = np.abs(p.mE) <= p.J                           # the lower half: the truncation edge is above
            worst = max(worst, float(np.linalg.norm(sum(terms)[inner]) / max(sum(np.linalg.norm(t) for t in terms), 1e-300)))
        return worst


def solve_chain(bg, l, guess, Js, mutate=None, say=None, form=Regular, light=False, **change):
    """solve at each J in turn, each from the result before; a row per J.  light leaves out the residuals"""
    lam, rows = complex(guess), []
    for J in Js:
        p = form(bg, l, J=J, mutate=mutate, **change)
        p.build()
        lam, ok, fixed = p.solve(lam)
        s1 = res = cv = float("nan")
        s2 = fixed.get("second", float("nan"))
        if not light:
            cen, con, _ = p.mode(lam, fixed)
            sv = np.linalg.svd(p.matching(lam, fixed), compute_uv=False)
            s1, s2 = sv[-1] / sv[0], sv[-2] / sv[0]
            res = max(residual(p, lam, cen, con).values())
            cv = p.c_violation(lam, fixed) if form is Regular else 0.0
        rows.append(dict(cviol=cv, J=J, re=lam.real, im=lam.imag, folded=fold(lam.imag, bg.om), s1=s1, s2=s2, res=res,
                         steps=len(p.gc) + len(p.gs), ok=int(ok)))
        if say:
            r = rows[-1]
            say(f"J {J}: lambda {r['re']:+.8f} {r['im']:+.8f}i  converged {r['ok']}  sigma {r['s1']:.1e} {r['s2']:.1e}  "
                f"equations not imposed {r['res']:.1e}  C {r['cviol']:.1e}  steps {r['steps']}")
    return rows


# ---------------------------------------------------------------- states and starting values
PREFIXES = ("d36a_", "d36b_", "lowDhm_", "lowDvh_", "highm15_", "d39c_", "d39b_", "d4hm_", "lowDv_", "lowD_", "lift1231_")
TABLES = {"two": "round_edges_two.csv", "edge": "round_edges_edge.csv", "blind": "round_edges_blind.csv",
          "holes": "round_edges_holes.csv", "vary": "round_edges_vary.csv", "second": "round_edges_second.csv",
          "forms": "round_edges_forms.csv", "holesj": "round_edges_holesj.csv", "other": "round_edges_other.csv"}
TABLES_K = {"two": "round_edges_two_k.csv", "edge": "round_edges_edge_k.csv", "blind": "round_edges_blind_k.csv",
            "holes": "round_edges_holes_k.csv"}                                  # the second center form
FORMS = {"k": Regular, "c": Stepped, "fixed": Problem}      # fixed: cone_match as it is, with its own step and solve
FIRST, FIRST_EDGES = "round_edges_first.csv", "round_edges_first_zeros.csv"
EDGES, SUMMARY, HOLES_FIRST = "round_edges.csv", "round_edges_summary.csv", "round_edges_holes_first.csv"
BLIND_FIRST, CROSS = "round_edges_blind_first.csv", "round_edges_cross.csv"
OFFSETS = (0.03 + 0j, -0.03 + 0j, 0.03j)
HEAD = "set,D,l,M,form,cfl,settings,state,start,start_re,start_im,J,re,im,folded,sigma,next,res,cviol,steps,ok"


def find_state(D, M, dirs):
    for d in dirs:
        for pre in PREFIXES:
            path = os.path.join(d, f"{pre}D{D:.4f}_M{M}.npz")
            if os.path.exists(path):
                return path
    raise SystemExit(f"no state of D {D:.4f} M {M} in {dirs}")


def read_csv(name):
    with open(os.path.join(HERE, name), newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(path, head, rows):
    with open(path, "w", newline="\n", encoding="utf-8") as f:
        f.write(head + "\n" + "".join(r + "\n" for r in rows))


def first_edges(source):
    """the first program's D of each shape, from its own table of sign changes (first harmonic count, base grid)"""
    out = {}
    with open(source, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["set"] == "m1" and r["grid"] == "base" and r["zero_between"]:
                degree = next(k for k in ("D_zero_cubic", "D_zero_quadratic", "D_zero_linear") if r[k])
                out[int(r["l"])] = (r[degree], degree[7:])
    write_csv(os.path.join(HERE, FIRST_EDGES), "l,D,rule", [f"{l},{D},{rule}" for l, (D, rule) in sorted(out.items())])
    print(f"{len(out)} zeros in {FIRST_EDGES}")


def first_rates(sources, name):
    """the leading rate by (D, l) from the first program's tables that keeps both constraints: to its own bar of 1e-3, or
    for the holes to 5e-2, with its pass or fail kept (its l = 3 mode at D = 6 fails that bar, the violators are at
    0.1 to 0.9)"""
    best = {}
    for source in sources:
        with open(source, newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                holes = name != FIRST
                kept = max(float(r["M_t"]), float(r["M_r"])) < 5e-2 if holes else r["physical"] == "1"
                if not kept or float(r["residual"]) >= 1e-4 or r["mutate"]:
                    continue
                key = (float(r["D"]), int(r["l"]))
                if key not in best or float(r["re"]) > float(best[key]["re"]):
                    best[key] = r
    rows = [f"{D:g},{l},{r['re']},{r['im_folded']},{r['state']},{r['M_t']},{r['M_r']},{r['physical']}"
            for (D, l), r in sorted(best.items(), key=lambda v: (v[0][1], v[0][0]))]
    write_csv(os.path.join(HERE, name), "D,l,re,im,state,M_t,M_r,passes", rows)
    print(f"{len(rows)} rates in {name}")
    return 0


def omega(D):
    """2 pi / Delta to 1e-3 for D 3.5 to 3.6, enough for a starting value"""
    return 2 * np.pi / (3.4404 + 0.244 * (D - 3.55))


def unfolded(l):
    """[(D, rate)] of the first program with the fold of Im lambda undone: it is near 1 + 0.15 l at D 3.5 and rises with
    D by about 3 l per unit"""
    out = []
    for r in sorted((r for r in read_csv(FIRST) if int(r["l"]) == l), key=lambda r: float(r["D"])):
        D, im = float(r["D"]), float(r["im"])
        if len(out) > 2:                        # the parabola through the three before
            want = predicted(out, D).imag
        elif out:
            want = out[-1][1].imag + 3.2 * l * (D - out[-1][0])
        else:
            want = 1.0 + 0.15 * l + 3.2 * l * (D - 3.5)
        im = min((sign * im + 2 * k * omega(D) for sign in (1, -1) for k in range(-1, 8)), key=lambda v: abs(v - want))
        out.append((D, complex(float(r["re"]), im)))
    return out


def along(l, D):
    pts = unfolded(l)
    Ds = [p[0] for p in pts]
    i = min(max(int(np.searchsorted(Ds, D)), 1), len(Ds) - 1)
    (D0, z0), (D1, z1) = pts[i - 1], pts[i]
    return z0 + (z1 - z0) * (D - D0) / (D1 - D0)


def predicted(seen, D):
    """the rate at D from [(D, rate)] in order: the parabola through the last three, the line through the last two
    where D is far beyond them"""
    pts = seen[-3:] if D - seen[-1][0] <= 1.5 * (seen[-1][0] - seen[-2][0]) else seen[-2:]
    return sum(z * np.prod([(D - b) / (a - b) for b, _ in pts if b != a]) for a, z in pts)


def nearest(z, want, om):
    """the image of a rate whose Im is nearest to want: Im counts up to sign and multiples of 2 om"""
    return complex(z.real, min((sign * z.imag + 2 * k * om for sign in (1, -1) for k in range(-2, 16)),
                               key=lambda v: abs(v - want)))


def interpolated(l, D):
    """the first program's rate, between its points"""
    z = along(l, D)
    return complex(z.real, fold(z.imag, omega(D)))


def guess(l, D):
    """the starting value of a run, from the first program's rates: linear in D, and in l for l = 5 and 10, which the
    first program did not do"""
    z = (along(4, D) + along(6, D)) / 2 if l == 5 else 2 * along(8, D) - along(6, D) if l == 10 else along(l, D)
    return complex(z.real, fold(z.imag, omega(D)))


# ---------------------------------------------------------------- runs
EDGE_DS = {3: (3.66, 3.67, 3.68, 3.69), 4: (3.59, 3.60, 3.61, 3.62), 6: (3.54, 3.55, 3.56, 3.57), 8: (3.52, 3.53, 3.54, 3.55)}
SECOND = {8: 0.112986 + 0.471691j, 10: 0.099618 + 0.856893j}     # the first program's second mode at D 3.5
HOLE_DS = (4.0, 4.25, 4.5, 4.75, 5.0, 5.25, 5.5, 5.75, 6.0)
BLIND_DS = {5: (3.56, 3.57, 3.58, 3.59), 10: (3.51, 3.52, 3.53, 3.54)}
JS = {2: 20, 3: 20, 4: 20, 5: 24, 6: 24, 8: 28, 10: 32}           # harmonics: each run also solves at J + 4
VARY = {"base": {}, "cfl": {"cfl": 0.5}, "h": {"h": 2e-3}, "xm": {"xm": 0.45}, "xm+": {"xm": 0.65}, "us": {"us": 0.12},
        "rho": {"rho": 0.16}, "ku": {"ku": 44}, "ncirc": {"ncirc": 160}, "x0": {"x0": 1e-4}, "M": {"M": 128}}


def jobs_of(name):
    """(D, l, M): a solve from the guess, then three from 0.03 away, then J + 4 from the first of them"""
    jobs = []
    if name == "two":
        jobs = [dict(D=D, l=2, M=M, chain=[16, 20, 24]) for D in (3.96, 3.97, 3.98, 3.99, 4.0) for M in (48, 64)]
        jobs += [dict(D=4.0, l=2, M=96, chain=[16, 20, 24])]
    if name in ("edge", "blind"):
        for l, Ds in (EDGE_DS if name == "edge" else BLIND_DS).items():
            jobs += [dict(D=D, l=l, M=96, chain=[JS[l]], last=JS[l] + 4) for D in Ds]
            jobs += [dict(D=D, l=l, M=80, chain=[JS[l]], last=JS[l] + 4) for D in Ds[1:3]]
    if name == "blind":                             # and the D where the first program was run on l = 5 and 10 after
        jobs += [dict(D=D, l=l, M=96, chain=[JS[l]], last=JS[l] + 4) for l, D in ((5, 3.55), (10, 3.50))]
        for j in jobs:
            j["light"] = j["l"] == 10              # at J 36 the path for the residuals is gigabytes
        jobs.sort(key=lambda j: j["l"])
    if name == "holes":                             # l = 3 from the first program's rate at each D; l = 4, where it has
        three = {float(r["D"]): complex(float(r["re"]), float(r["im"]))     # no clean rate from D = 4.25 up, walked
                 for r in read_csv(FIRST) + read_csv(HOLES_FIRST) if int(r["l"]) == 3}          # from D = 3.7
        jobs += [dict(D=D, l=3, M=96, chain=[16], last=20, guess=three[D]) for D in HOLE_DS]
        jobs.append(dict(D=3.7, l=4, M=96, M_of={3.72: 128, 3.78: 128}, chain=[16], last=20, guess=None,
                         walk=[3.7, 3.72, 3.78, 3.85, 3.9] + list(HOLE_DS),
                         seed=[(D, z) for D, z in unfolded(4) if D in (3.55, 3.6, 3.65)]))
    if name == "forms":
        for l, J in ((1, 20), (2, 20)):                                         # D 3.7, where c - x falls to 0.029
            for form in FORMS:
                jobs.append(dict(D=3.70, l=l, M=80, start=f"{form}{l}", form=form, chain=[J],
                                 value=1 + 0j if l == 1 else guess(2, 3.70)))
        for J in (20, 24):                                                      # lower D: the graded and the fixed step
            for form in ("c", "fixed"):
                jobs.append(dict(D=3.55, l=4, M=96, start=f"{form}4j{J}", form=form, chain=[J], value=guess(4, 3.55)))
        for key, more in (("fixed4j20h2", dict(form="fixed", change=dict(h=2e-3))),    # where each step size goes
                          ("fixed4j20h1", dict(form="fixed", change=dict(h=1e-3))), ("c4j20cfl4", dict(form="c", cfl=0.25))):
            jobs.append(dict(D=3.55, l=4, M=96, start=key, chain=[20], value=guess(4, 3.55), **more))
        jobs.append(dict(D=3.52, l=10, M=96, start="c10j32", form="c", chain=[32],      # the blind set skips the residual
                         value=guess(10, 3.52)))
        jobs += [dict(D=3.70, l=1, M=80, start=key, chain=[J], value=1.0, cfl=cfl)                # lambda = 1 is exact
                 for key, J, cfl in (("c1j24", 24, 1.0), ("c1j20cfl4", 20, 0.25))]
        jobs += [dict(D=6.0, l=4, M=96, start=f"six{im:g}", chain=[16, 20], value=complex(-2.179, im))  # any root
                 for im in (0.3, 0.9, 1.5)]                                              # near a rate quoted there?
    if name == "second":                            # each l has a second growing mode at D 3.5: where does it stop?
        for l, J, Ds in ((8, 28, (3.50, 3.51, 3.52, 3.53)), (10, 32, (3.50, 3.51, 3.52))):
            z = SECOND[l]                           # Im rises by about 3.2 l per unit of D, Re falls
            jobs.append(dict(D=3.50, l=l, M=96, chain=[J], guess=None, follow=Ds, start="follow",
                             seed=[(3.49, z + complex(0.06, -0.032 * l)), (3.50, z)]))
    if name == "holesj":                            # on from the 20 harmonics of holes, from 16 where 20 failed
        seen = {}
        for r in read_csv(TABLES["holes"]):
            if r["l"] == "4" and float(r["D"]) > 4 and r["start"] in ("0", "last") and r["ok"] == "1":
                seen[float(r["D"])] = (int(r["M"]), complex(float(r["re"]), float(r["folded"])))
        jobs += [dict(D=D, l=4, M=M, start="last", chain=[24, 28], value=z) for D, (M, z) in seen.items()]
    if name == "other":                             # the walked l = 4 root is not the slowest to decay above D 4
        z = -2.196577 + 0.586753j                    # forms: l = 4, D = 6, from -2.179 + 0.3i
        jobs += [dict(D=5.75, l=4, M=96, chain=[16, 20], start="follow", guess=None, residual=True,
                      follow=(5.75, 5.5, 5.25, 5.0, 4.75, 4.5), seed=[(6.25, z), (6.0, z)]),
                 dict(D=6.0, l=4, M=96, chain=[24, 28], start="last", value=z)]
        jobs += [dict(D=4.75, l=4, M=96, chain=[16, 20], start=f"near{v.real:g}", value=v)      # what the first
                 for v in (-1.22 + 1.45j, -1.68 + 1.11j)]                   # program saw on the way, unconverged
        jobs += [dict(D=D, l=4, M=96, chain=[16, 20], start=f"seed{v.imag:g}", value=v)          # along the first
                 for D, v in ((5.0, -1.837 + 1.640j), (5.25, -1.896 + 1.609j), (5.25, -1.95 + 1.55j),     # program's
                              (5.5, -1.97 + 1.05j), (5.5, -2.0 + 1.3j), (5.75, -2.08 + 0.3j),            # nearly
                              (5.75, -2.1 + 0.7j))]                                                      # kept values
        slow = {4.25: -1.229 + 0.524j, 4.5: -1.489 + 0.372j, 4.75: -1.685 + 1.108j, 5.0: -1.837 + 1.733j,
                5.25: -1.958 + 1.693j, 5.5: -2.053 + 1.280j, 5.75: -2.132 + 0.915j, 6.0: -2.196 + 0.587j}
        jobs += [dict(D=D, l=4, M=96, chain=[20], start=f"off{i}", value=v + off)       # the slowest root found,
                 for D, v in slow.items() for i, off in enumerate(OFFSETS)]             # from three starts
    if name == "vary":
        for key, change in VARY.items():
            change = dict(change)
            jobs.append(dict(D=3.60, l=4, M=change.pop("M", 96), start=key, cfl=change.pop("cfl", 1.0), change=change,
                             value=guess(4, 3.60), chain=[20]))
    return [dict({"set": name, "form": "c", "cfl": 1.0, "change": {}}, **j) for j in jobs]


def peak_mb():
    """the process's peak working set, Windows only"""
    if os.name != "nt":
        return 0
    import ctypes
    from ctypes import wintypes

    class Counters(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("faults", wintypes.DWORD)] + [(n, ctypes.c_size_t) for n in
                    ("peak", "ws", "a", "b", "c", "d", "pf", "peak_pf")]
    c = Counters()
    c.cb = ctypes.sizeof(c)
    k = ctypes.WinDLL("kernel32")
    k.GetCurrentProcess.restype = wintypes.HANDLE
    k.K32GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.c_void_p, wintypes.DWORD]
    k.K32GetProcessMemoryInfo(k.GetCurrentProcess(), ctypes.byref(c), c.cb)
    return int(c.peak / 2 ** 20)


def rate_row(job, path, start, value, r):
    settings = " ".join(f"{k}={v:g}" for k, v in job["change"].items())
    num = lambda v, f: "" if v != v else format(v, f)
    return (f"{job['set']},{job['D']:g},{job['l']},{job['M']},{job['form']},{job['cfl']:g},{settings},{os.path.basename(path)},"
            f"{start},{value.real:.6f},{value.imag:.6f},{r['J']},{r['re']:.8f},{r['im']:.8f},{r['folded']:.8f},"
            f"{num(r['s1'], '.1e')},{num(r['s2'], '.1e')},{num(r['res'], '.1e')},{num(r['cviol'], '.1e')},{r['steps']},{r['ok']}")


def chain(job, bg, value, Js, light=False):
    form = FORMS[job["form"]]
    extra = dict(SETTINGS, **job["change"]) if form is Problem else dict(job["change"], cfl=job["cfl"])
    return solve_chain(bg, job["l"], value, Js, form=form, light=light or job.get("light", False), **extra)


def point(job, path, g, rows, bg=None):
    """one (D, l, M): a solve from g, three from 0.03 away from its rate, on to the other J from the first of them.
    Adds the rows and returns the rate at the last J"""
    bg = bg or Bg(path)
    found = chain(job, bg, g, job["chain"][:1], light=True)
    rows += [rate_row(job, path, "guess", g, r) for r in found]
    lam = complex(found[-1]["re"], found[-1]["im"])
    for i, off in enumerate(OFFSETS):
        out = chain(job, bg, lam + off, job["chain"][:1], light=i > 0)
        rows += [rate_row(job, path, i, lam + off, r) for r in out]
        if i == 0:
            ref = complex(out[-1]["re"], out[-1]["im"])
    for J, start in [(J, 0) for J in job["chain"][1:]] + ([(job["last"], "last")] if job.get("last") else []):
        out = chain(job, bg, ref, [J])
        rows += [rate_row(job, path, start, ref, r) for r in out]
        ref = complex(out[-1]["re"], out[-1]["im"])
    return ref


def run_job(job):
    t0 = time.time()
    rows = []
    try:
        if "value" in job:                                                      # one start as given
            path = job["path"]
            rows = [rate_row(job, path, job["start"], job["value"], r) for r in chain(job, Bg(path), job["value"], job["chain"])]
        elif "walk" in job:                             # each D starts on the line through the two before, Im unfolded
            seen = list(job["seed"])
            for D, path in job["walk"]:
                want = predicted(seen, D)
                bg = Bg(path)
                om = bg.om                                              # the state's own: omega(D) holds near 3.55 only
                z = point(dict(job, D=D, M=job["M_of"].get(D, job["M"])), path, complex(want.real, fold(want.imag, om)), rows, bg)
                seen.append((D, nearest(z, want.imag, om)))
                print(f"  l {job['l']} D {D:g}: {z.real:+.6f} {z.imag:+.6f}i, unfolded {seen[-1][1].imag:.3f}", flush=True)
        elif "follow" in job:                           # one solve per D, on along the root: the second mode
            seen = list(job["seed"])
            for D, path in job["follow"]:
                want = predicted(seen, D)
                bg = Bg(path)
                g = complex(want.real, fold(want.imag, bg.om))
                out = chain(job, bg, g, job["chain"], light=not job.get("residual"))
                rows += [rate_row(dict(job, D=D), path, "follow", g, r) for r in out]
                seen = [s for s in seen if s[0] != D] + [(D, nearest(complex(out[-1]["re"], out[-1]["im"]), want.imag, bg.om))]
                print(f"  l {job['l']} D {D:g}: {out[-1]['re']:+.6f} {out[-1]['folded']:.6f}i", flush=True)
        else:
            point(job, job["path"], job["guess"], rows)
    except Exception as err:                                                    # one job's failure is not the run's
        return job, rows, f"failed: {err!r}", time.time() - t0, peak_mb()
    return job, rows, "done", time.time() - t0, peak_mb()


def run(name, dirs, procs, only=None, resume=False, form="c"):
    """every job of the set, written after each one; --only=l,l keeps those l, --resume keeps the jobs already there,
    --form=k solves them with the second center form into the _k table"""
    from multiprocessing import get_context
    jobs = [j for j in jobs_of(name) if not only or j["l"] in only]
    if form != "c":
        jobs = [dict(j, form=form) for j in jobs]
    for j in jobs:
        j["path"] = find_state(j["D"], j["M"], dirs)
        if "walk" in j:
            j["walk"] = [(D, find_state(D, j["M_of"].get(D, j["M"]), dirs)) for D in j["walk"]]
        if "follow" in j:
            j["follow"] = [(D, find_state(D, j["M"], dirs)) for D in j["follow"]]
        if "value" not in j and "guess" not in j:
            j["guess"] = guess(j["l"], j["D"])
    out = os.path.join(HERE, (TABLES if form == "c" else TABLES_K)[name])
    done, bad = {}, 0
    if (only or resume) and os.path.exists(out):
        with open(out, encoding="utf-8") as f:
            for line in f.read().splitlines()[1:]:
                c = line.split(",")
                start = c[8] if name in ("vary", "forms", "other") else ""
                if resume or int(c[2]) not in only:
                    done.setdefault((int(c[2]), float(c[1]), int(c[3]), start), []).append(line)
    if resume:
        jobs = [j for j in jobs if (j["l"], j["D"], j["M"], str(j.get("start", ""))) not in done]
    write = lambda: write_csv(out, HEAD, [r for k in sorted(done) for r in done[k]])
    with get_context("spawn").Pool(procs, maxtasksperchild=1) as pool:
        for i, (job, rows, state, wall, mb) in enumerate(pool.imap_unordered(run_job, jobs)):
            done[(job["l"], job["D"], job["M"], str(job.get("start", "")))] = rows
            bad += state != "done"
            print(f"{i + 1}/{len(jobs)} l {job['l']} D {job['D']:g} M {job['M']} {job.get('start', '')}: {state}, {wall:.0f} s, peak {mb} MB", flush=True)
            write()
    print(f"{len(jobs) - bad} of {len(jobs)} jobs ran")
    return 1 if bad else 0


# ---------------------------------------------------------------- the D where Re lambda is zero
def starts(table):
    """{(l, D, M): {J: [rate]}} of the converged solves begun 0.03 away, and of the ones continued to a larger J"""
    out = {}
    for r in read_csv(table):
        if r["start"] in ("0", "1", "2", "last") and r["ok"] == "1" and r["J"]:
            key = (int(r["l"]), float(r["D"]), int(r["M"]))
            out.setdefault(key, {}).setdefault(int(r["J"]), []).append(complex(float(r["re"]), float(r["folded"])))
    return out


def values(table):
    """{(l, D, M): {J: rate}}: the rate most of the starts give"""
    return {key: {J: max(zs, key=lambda z: sum(abs(z - w) < 1e-5 for w in zs)) for J, zs in byJ.items()}
            for key, byJ in starts(table).items()}


def zero(Ds, res, deg):
    """the root inside the sign change of the least-squares polynomial of degree deg"""
    i = next(i for i in range(len(Ds) - 1) if res[i] > 0 >= res[i + 1])
    x = np.array(Ds) - Ds[i]
    co = la.polyfit(x, np.array(res), deg)
    roots = [z.real for z in np.roots(co) if abs(z.imag) < 1e-12 and -1e-9 <= z.real <= x[i + 1] + 1e-9]
    assert len(roots) == 1, (Ds, res, deg, roots)
    return Ds[i] + roots[0]


def rules(pts):
    """[(rule, D)] from [(D, Re lambda)] sorted: the line through the two next to the sign change, the parabola and the
    cubic through the four around it"""
    i = next((i for i in range(len(pts) - 1) if pts[i][1] > 0 >= pts[i + 1][1]), None)
    if i is None:
        return []
    near = pts[i:i + 2]
    four = pts[max(0, min(i - 1, len(pts) - 4)):][:4]
    out = [("line", zero(*zip(*near), 1))]
    if len(four) == 4:
        out += [("parabola", zero(*zip(*four), 2)), ("cubic", zero(*zip(*four), 3))]
    return out


def gather(tables):
    """every rule at every l, M and J from the tables of two, edge and blind: the rows, {(l, M, J, rule): D}, per l the
    points where the three starts gave different rates, and the largest residual of the equations not imposed"""
    rows, got, split, res = [], {}, {}, {}
    for name in ("two", "edge", "blind"):
        table = tables[name]
        if not os.path.exists(os.path.join(HERE, table)):
            continue
        for (l, D, M), byJ in sorted(starts(table).items()):
            for J, zs in sorted(byJ.items()):
                if max(abs(z - zs[0]) for z in zs) > 1e-5:
                    split[l] = split.get(l, 0) + 1
                    print(f"{table}: starts disagree at l {l} D {D:g} M {M} J {J}: "
                          + "; ".join(f"{z.real:+.6f} {z.imag:+.6f}i" for z in zs))
        for r in read_csv(table):
            if r["res"]:
                res[int(r["l"])] = max(res.get(int(r["l"]), 0.0), float(r["res"]))
        v = values(table)
        for l, M, J in sorted({(k[0], k[2], J) for k, byJ in v.items() for J in byJ}):
            pts = sorted((k[1], byJ[J].real) for k, byJ in v.items() if k[0] == l and k[2] == M and J in byJ)
            if name == "two":
                pts = [p for p in pts if p[0] < 4.0]                             # 3.96 to 3.99, as planned
            for rule, D in rules(pts):
                got[(l, M, J, rule)] = D
                rows.append((l, M, J, rule, D, " ".join(f"{p[0]:g}" for p in pts)))
    return rows, got, split, res


def side_by_side():
    """round_edges_cross.csv: both programs' rates at every (l, D) both solved, the second's at its largest M and J"""
    second = {}
    for name in ("two", "edge", "blind", "holes", "holesj"):
        if os.path.exists(os.path.join(HERE, TABLES[name])):
            for (l, D, M), byJ in values(TABLES[name]).items():
                J = max(byJ)
                if (l, D) not in second or (M, J) > second[(l, D)][:2]:
                    second[(l, D)] = (M, J, byJ[J])
    rows = {}
    for table in (FIRST, HOLES_FIRST, BLIND_FIRST):
        if os.path.exists(os.path.join(HERE, table)):
            for r in read_csv(table):
                key = (int(r["l"]), float(r["D"]))
                if key in second and key not in rows:
                    M, J, z = second[key]
                    f = complex(float(r["re"]), float(r["im"]))
                    worst = max(float(r["M_t"]), float(r["M_r"]))
                    rows[key] = (f"{key[0]},{key[1]:g},{z.real:.6f},{z.imag:.6f},{M},{J},{f.real:.6f},{f.imag:.6f},"
                                 f"{worst:.1e},{abs(z - f):.1e}")
    write_csv(os.path.join(HERE, CROSS), "l,D,re,im,M,J,first_re,first_im,first_constraint,difference",
              [rows[k] for k in sorted(rows)])


def edges():
    """round_edges.csv: every rule at every M, J and center form.  round_edges_summary.csv: per l the D at the largest
    M and J (the cubic), how far it moves with the rule, with M (the line through the same two points), with J and with
    the other center form, and the largest residual of the equations not imposed"""
    rows, got, split, res = gather(TABLES)
    other_rows, other, _, other_res = gather(TABLES_K)
    write_csv(os.path.join(HERE, EDGES), "l,form,M,J,rule,D,points",
              [f"{l},{form},{M},{J},{rule},{D:.6f},{pts}" for form, found in (("c", rows), ("k", other_rows))
               for l, M, J, rule, D, pts in found])
    first = {int(r["l"]): r["D"] for r in read_csv(FIRST_EDGES)}
    summary = []
    for l in sorted({k[0] for k in got}):
        full = [(M, J) for (ll, M, J, rule) in got if ll == l and rule == "cubic"]
        if not full:
            continue
        M, J = max(full)
        D = got[(l, M, J, "cubic")]
        by_rule = max(abs(got[(l, M, J, r)] - D) for r in ("line", "parabola"))
        low_M = [k[1] for k in got if k[0] == l and k[2] == J and k[3] == "line" and k[1] < M]
        by_M = abs(got[(l, max(low_M), J, "line")] - got[(l, M, J, "line")]) if low_M else float("nan")
        low_J = [k[2] for k in got if k[0] == l and k[1] == M and k[3] == "cubic" and k[2] < J]
        by_J = abs(got[(l, M, max(low_J), "cubic")] - D) if low_J else float("nan")
        by_form = abs(other[(l, M, J, "cubic")] - D) if (l, M, J, "cubic") in other else float("nan")
        summary.append(f"{l},{D:.5f},{by_rule:.1e},{by_M:.1e},{by_J:.1e},{by_form:.1e},{res.get(l, float('nan')):.1e},"
                       f"{other_res.get(l, float('nan')):.1e},{M},{J},{first.get(l, '')},{split.get(l, 0)}")
    head = "l,D,by_rule,by_M,by_J,by_form,res,res_other_form,M,J,first_program,split"
    write_csv(os.path.join(HERE, SUMMARY), head, summary)
    side_by_side()
    print("\n".join([head] + summary))
    return 0 if summary else 1


# ---------------------------------------------------------------- the backgrounds


def backgrounds(paths):
    """round_edges_bg.csv: per state the smallest c - x, and the x at which the K_x coefficient of C takes both signs
    over a period (there cone_match's center side divides by a number that passes through zero)"""
    out = []
    for path in paths:
        bg = Bg(path)
        p = Stepped(bg, 2, J=8)
        xs = [float(x) for x in np.concatenate([np.arange(0.002, 0.1, 0.002), np.arange(0.1, 0.901, 0.02)])]
        both = []
        for x in xs:
            S = p.combine(p.samples(("E1", "E2", "G", "T", "W"), x, *bg.fields([x])[x]))
            c = S["C"][("K", (0, 1))].real
            if c.min() < 0 < c.max():
                both.append(x)
        gap = min(bg.gap(x) for x in xs)
        out.append((bg.D, f"{bg.D:g},{os.path.basename(path)},{gap:.4f},"
                          f"{format(min(both), '.3f') if both else ''},{format(max(both), '.3f') if both else ''}"))
    rows = [r for _, r in sorted(out)]
    write_csv(os.path.join(HERE, "round_edges_bg.csv"), "D,state,min_c_minus_x,kx_zero_from,kx_zero_to", rows)
    print("\n".join(["D,state,min_c_minus_x,kx_zero_from,kx_zero_to"] + rows))
    return 0


# ---------------------------------------------------------------- controls
CHECK_STATE = os.path.join(HERE, "..", "..", "hp", "data", "lowD_states", "highm15_D3.7000_M80.npz")
NO_RATE = 1.6 + 0.3j                                                             # far from every rate known at D 3.7, l 2


def check_job(job):
    value, form, mutate = job
    bg = Bg(CHECK_STATE)
    try:
        rows = solve_chain(bg, 2, value, [16, 20], form=Regular if form == "k" else Stepped, mutate=mutate)
    except (AssertionError, np.linalg.LinAlgError) as err:
        return complex("nan"), 0, f"{err!r}"[:80], float("nan")
    r = rows[-1]
    return complex(r["re"], r["im"]), r["ok"] and r["s1"] < 1e-3 * r["s2"], "", r["res"]


def counted(pool, start, form="c", mutate=None):
    """a rate counts at a start when three solves begun 0.03 away converge to one sharp root within 0.1 of it.
    Returns that, the first rate, the three as text and the largest residual of the equations not imposed"""
    out = pool.map(check_job, [(start + off, form, mutate) for off in OFFSETS])
    zs = [z for z, _, _, _ in out]
    spread = max(abs(z - zs[0]) for z in zs)
    ok = all(good for _, good, _, _ in out) and spread < 1e-5 and abs(zs[0] - start) < 0.1
    text = "; ".join(f"{z.real:+.6f} {z.imag:+.6f}i" + ("" if good else " (not converged)") for z, good, _, _ in out)
    return ok, zs[0], text, max(r for _, _, _, r in out)


def check(mutate, procs=3):
    """--mutate=coupling|cone break the equations or the cone's start, start begins where no rate is known, and form takes
    the second center form, whose equations not imposed are above the bar"""
    from multiprocessing import get_context
    first = next(complex(float(r["re"]), float(r["im"])) for r in read_csv(FIRST) if (float(r["D"]), int(r["l"])) == (3.7, 2))
    fails = []

    def ck(label, ok, info):
        print(f"  [{'ok' if ok else 'FAIL'}] {label}: {info}", flush=True)
        if not ok:
            fails.append(label)

    with get_context("spawn").Pool(procs) as pool:
        start = NO_RATE if mutate == "start" else first
        ok, z, text, res = counted(pool, start, form="k" if mutate == "form" else "c",
                                   mutate=mutate if mutate in ("coupling", "cone") else None)
        ck("D 3.7 l 2: a rate counts at the start, from three starts", ok, f"start {start.real:+.6f} {start.imag:+.6f}i -> {text}")
        ck("and it is the first program's rate to 5e-4", ok and abs(z - first) < 5e-4, f"difference {abs(z - first):.1e}")
        ck("and the equations not imposed hold to cone_match's bar, 1e-2", res < 1e-2, f"largest residual {res:.1e}")
        if not mutate:
            ok2, z2, _, res2 = counted(pool, first, form="k")
            ck("the second center form gives the same rate to 2e-5", ok2 and abs(z2 - z) < 2e-5,
               f"difference {abs(z2 - z):.1e}; its largest residual {res2:.1e}")
            ok3, _, text, _ = counted(pool, NO_RATE)
            ck("a start where no rate is known does not count", not ok3, f"start {NO_RATE.real:+.2f} {NO_RATE.imag:+.2f}i -> {text}")
    if fails:
        print("FAIL:", "; ".join(fails))
        return 1
    print("all controls pass")
    return 0


if __name__ == "__main__":
    args, kw = options(sys.argv[1:])
    T0 = time.time()

    def say(*v):
        print(f"[{time.time() - T0:6.0f} s]", *v, flush=True)

    if args and args[0] == "solve":
        bg = Bg(args[1])
        Js = [int(v) for v in kw.get("J", "12,16,20").split(",")]
        change = {k: float(kw[k]) for k in ("h", "xm", "us", "rho", "x0") if k in kw}
        change.update({k: int(kw[k]) for k in ("ku", "ncirc") if k in kw})
        say(f"D {bg.D} M {bg.M}, l {kw['l']}")
        rows = solve_chain(bg, int(kw["l"]), complex(*[float(v) for v in kw["guess"].split(",")]), Js,
                           cfl=float(kw.get("cfl", 1)), mutate=kw.get("mutate"), say=say,
                           form=Regular if kw.get("form") == "k" else Stepped, **change)
        sys.exit(0 if rows[-1]["ok"] else 1)
    if args and args[0] == "first":
        if "cross" in kw:
            first_edges(kw["cross"])
        sys.exit(first_rates(glob.glob(kw["from"]), HOLES_FIRST if "holes" in kw else BLIND_FIRST if "blind" in kw else FIRST))
    if args and args[0] == "run":
        dirs = [d for d in kw.get("states", "").split(",") if d] + [LOW]
        only = [int(v) for v in kw["only"].split(",")] if "only" in kw else None
        sys.exit(run(args[1], dirs, int(kw.get("procs", 6)), only, "resume" in kw, kw.get("form", "c")))
    if args and args[0] == "edges":
        sys.exit(edges())
    if args and args[0] == "bg":
        sys.exit(backgrounds(args[1:]))
    if args and args[0] == "check":
        sys.exit(check(kw.get("mutate"), int(kw.get("procs", 3))))
    sys.exit(__doc__)
