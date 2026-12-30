#!/usr/bin/env python3
"""Rates of the l-lobed perturbation of solution 1 by the light-cone solve of cone_match.py, and the D where each
shape starts to grow (#1335, notes/OUT_OF_ROUND_EDGES.md).

cone_match.py steps with a fixed step, which is unstable for the high harmonics once c - x is small: below D 4 it
falls to 0.015 (c = alpha / a, in x = r / (-t)).  Here the step follows c - x, the background is rebuilt with a smaller
step, its light-cone series is used only for 1 - x <= 0.15 (its radius falls to 0.25 at D 3.4), and the circle from
which the perturbation's series is read has radius 0.18.

    python3 round_edges.py solve STATE.npz --l=L --guess=RE,IM [--J=12,16,20] [--cfl=1] [--form=c] [--mutate=coupling|cone]

Float64 only; no 80-bit longdouble.  Needs numpy, scipy, sympy."""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cone_match import Problem, residual, fold, options  # noqa: E402
from cone_match_bg import Background  # noqa: E402

SETTINGS = dict(h=4e-3, xm=0.55, us=0.15, rho=0.18, ncirc=108, ku=36, x0=2e-4)


class Bg(Background):
    UC = 0.1500001

    def __init__(s, path, h=None):
        M = int(json.loads(str(np.load(path)["meta"]))["M"])
        super().__init__(path, h=h or (2.5e-4 if M <= 96 else 1.25e-4))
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
    """{x: {equation: {(field, derivative): harmonics}}}, read as matrices: the matrices of every point at once would
    take gigabytes"""

    def __init__(s, problem):
        super().__init__()
        s.p, s.index = problem, {}

    def __getitem__(s, x):
        p, out = s.p, {}
        Nt = p.bg.Nt
        for name, terms in super().__getitem__(x).items():
            rows = p.mO if name == "W" else p.mE
            out[name] = {}
            for (f, d), h in terms.items():
                key = (name == "W", f == "chi")
                if key not in s.index:
                    diff = rows[:, None] - p.harm[f][None, :]
                    s.index[key] = np.where(np.abs(diff) < Nt // 2, diff % Nt, Nt)
                out[name][(f, d)] = h[s.index[key]]
        return out


class Stepped(Problem):
    """cone_match's problem with steps of at most cfl (c - x) / (omega m), m the highest harmonic: the turn in phase per
    step is then cfl"""
    KEEP = ("E1", "E2", "C", "W")

    def __init__(p, bg, l, J, cfl=1.0, mutate=None, **change):
        super().__init__(bg, l, J=J, mutate=mutate, **{**SETTINGS, **change})
        p.cfl = cfl
        p._pre = Toeplitz(p)

    def precompute(p, xs):
        new = [x for x in xs if x not in p._pre]
        if not new:
            return
        for x, (v, vx) in p.bg.fields(new).items():
            S = p.combine(p.samples(("E1", "E2", "G", "T", "W"), x, v, vx))
            p._pre[x] = {name: {fd: np.append(np.fft.fft(c) / p.bg.Nt, 0) for fd, c in S[name].items()} for name in p.KEEP}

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
        path = [(x, float(x) ** e[:, None] * V, T) for x, V, T in path]
        Y, T = p.renormalise(path[-1][1], fixed, "join")
        x = path[-1][0]
        path.append((x, Y, T))
        Y = p.rk4(p.gc[i:], Y, lambda x: p.matrix_k(x, lam), fixed, path, first=i)
        return Y, path

    def matching(p, lam, fixed, record=False):
        Yc, pc = p.centre_leg(lam, fixed.setdefault("c", {}))
        Ys, ps = p.cone_leg(lam, fixed.setdefault("s", {}))
        n = Ys.shape[0]                                              # k is the last block: dropped
        p.full = {float(x): (Y, T) for x, Y, T in pc}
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
            inner = np.abs(p.mE) <= max(2 * p.J - 4, 0)
            worst = max(worst, float(np.linalg.norm(sum(terms)[inner]) / max(sum(np.linalg.norm(t) for t in terms), 1e-300)))
        return worst


def solve_chain(bg, l, guess, Js, cfl=1.0, mutate=None, say=None, form=Regular, **change):
    """solve at each J in turn, each from the result before; a row per J"""
    lam, rows = complex(guess), []
    for J in Js:
        p = form(bg, l, J, cfl=cfl, mutate=mutate, **change)
        p.build()
        lam, ok, fixed = p.solve(lam)
        cen, con, sigma = p.mode(lam, fixed)
        sv = np.linalg.svd(p.matching(lam, fixed), compute_uv=False)
        res = residual(p, lam, cen, con)
        cv = p.c_violation(lam, fixed) if form is Regular else 0.0
        rows.append(dict(cviol=cv, J=J, re=lam.real, im=lam.imag, folded=fold(lam.imag, bg.om), s1=sv[-1] / sv[0],
                         s2=sv[-2] / sv[0], res=max(res.values()), steps=len(p.gc) + len(p.gs), ok=int(ok)))
        if say:
            r = rows[-1]
            say(f"J {J}: lambda {r['re']:+.8f} {r['im']:+.8f}i  converged {r['ok']}  sigma {r['s1']:.1e} {r['s2']:.1e}  "
                f"equations not imposed {r['res']:.1e}  C {r['cviol']:.1e}  steps {r['steps']}")
    return rows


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
                           form=Stepped if kw.get("form") == "c" else Regular, **change)
        sys.exit(0 if rows[-1]["ok"] else 1)
    sys.exit(__doc__)
