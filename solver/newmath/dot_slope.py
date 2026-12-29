#!/usr/bin/env python3
"""dot_slope.py: the first slope a1 of every growing rate of an echoing solution, L = L0 + a1 e + a2 e^2 + ..., e = 1/(D - 2), from D = infinity alone (notes/DOT_SLOPE.md, #1326).

The background x = (Y, Z, omega) solves F(x, e) = 0 of solver/inner_conv/conv_v.py with the phase fixed by Re Y_(0,1) = 0 and c(0) = 1, and the modes solve (A(e, x) + L) v = 0,
A of solver/inner_conv/mode_finite.py.  At e = 0:
    F_x x1 = - F_e                                       (x1 = dx/de, omega1 = its last entry)
    a1 = - <psi, A' v> / <psi, v>,      A' = d/de A(e, x0 + e x1),      psi^H (A + L0) = 0.
F_e and A' are five-point differences in e of the two operators at the fixed D = infinity solution: no solve at finite D enters.  Both operators are cut at the same J and M.

    Every command takes --s=, the scale of the powers in the pencil (1.0).

    dot_slope.py x1 STATE... [--J= --M=]                     omega1 and the largest coefficients of x1
    dot_slope.py slopes STATE... [--J= --M=] [--mutate=]     a1 of every growing rate (0 <= Im <= omega), with and without x1
    dot_slope.py table STATEDIR --csv=FILE [--solutions=1,2,3,4,5,6,7]      a1 on two blocks; solver/newmath/dot_slope.csv is written by
                                                             `dot_slope.py table STATEDIR --csv=solver/newmath/dot_slope.csv`
    dot_slope.py second STATEDIR --csv=FILE [--solutions=]   a1 and a2 from eigenvalues on backgrounds solved at e = +-h, +-2h; solver/newmath/dot_slope_second.csv is written by
                                                             `dot_slope.py second STATEDIR --csv=solver/newmath/dot_slope_second.csv`
    dot_slope.py cone STATEDIR --csv=FILE [--solutions=]     x = mean of 2 (dphi/d ln r)^2 on the light cone to second order, x = x1 e + x2 e^2; solver/newmath/dot_slope_cone.csv is written by
                                                             `dot_slope.py cone STATEDIR --csv=solver/newmath/dot_slope_cone.csv`
    dot_slope.py compare --sol6=DIR --csv=FILE [--order=2] [--mutate=nox1]   the tables against the fits of solves at finite D (chain_finite_powers.csv; for solution 6 the solves of DIR);
                                                             exit 1 when a slope misses its bar.  solver/newmath/dot_slope_compare.csv is written by
                                                             `dot_slope.py compare --sol6=DIR --csv=solver/newmath/dot_slope_compare.csv`, dot_slope_compare2.csv (a2) by the same with --order=2
    dot_slope.py direct STATEDIR_FINITE --csv=FILE [--solutions=] [--mutate=nox1]   a1 against (L(D) - L0)/e of the stored states of largest D, extrapolated to e = 0;
                                                             exit 1 when a slope misses.  solver/newmath/dot_slope_direct.csv is written by
                                                             `dot_slope.py direct STATEDIR_FINITE --csv=solver/newmath/dot_slope_direct.csv`
    dot_slope.py meet STATEDIR_FINITE --csv=FILE             where the series of sq = (Im L)^2 of the first pair, cut after 1, 2, 3 terms, meets 0; solver/newmath/dot_slope_meet.csv is
                                                             written by `dot_slope.py meet STATEDIR_FINITE --csv=solver/newmath/dot_slope_meet.csv`
    dot_slope.py check STATE [--states=DIR] [--mutate=nox1|x1|sign|explicit|x2]   the checks of notes/DOT_SLOPE.md 3; exit 1 when one fails

STATE is nK.txt at D = infinity, STATEDIR holds n1.txt .. n7.txt (folder I1326-slopeproof-sprite, states/, of the second raw-data repository); --states=DIR holds the finite-D states sK_D..txt
of the same solutions.  float64 and complex128 only."""
import csv
import glob
import json
import os
import re
import sys
import time

import numpy as np
import scipy.linalg as sl

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
_argv = sys.argv
sys.argv = sys.argv[:1]
sys.path.insert(0, os.path.join(ROOT, "solver", "inner_conv"))
import conv_v as V  # noqa: E402
import mode_finite as F  # noqa: E402

sys.argv = _argv
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPT.get("mutate", "")
SCALE = float(OPT.get("s", 1.0))                              # powers scaled by SCALE^j: a similarity, so only the rounding of the eigensolve moves with it
WEIGHT = 0.6                                                  # weight^j of the norm in which x1 is compared with stored states
BLOCKS = {"A": (60, 17), "B": (80, 21)}
BLOCKS_HIGH = {k: {"A": (80, 21), "B": (100, 25)} for k in (4, 5, 6, 7)}      # (60, 17) against (80, 21) moves a1 of solutions 4 and 5 by up to 0.07
H1 = 1e-4                                                     # step in e of F_e and of A'
H2 = 5e-4                                                     # step in e of the solved backgrounds of `second`


def say(t):
    print(t, flush=True)


def diff1(f, h):
    """five-point first derivative at 0"""
    return (8 * (f(h) - f(-h)) - (f(2 * h) - f(-2 * h))) / (12 * h)


def unknowns(st, J, M, a):
    """the unknowns of conv_v.ConvV from a stored state (harmonic mu turned by i^mu into the gauge Re Y_(0,1) = 0), cut to J, M, in the variable u/(u + a)"""
    z = st.cplx[:, :, :(M + 1) // 2] * (1j ** np.arange(1, M + 1, 2))[None, None, :]       # [j, part, i]
    z = [V.revar(z[:, p], st.a, a, J) if a != st.a else z[:J + 1, p] for p in (0, 1)]
    z = np.stack(z)                                                                        # [part, j, i]
    return np.concatenate([np.stack([z.real, z.imag], -1).ravel(), [st.w]])


class Back:
    """the echoing solution of a D = infinity state, solved again at the truncation (J, M)"""

    def __init__(b, path, J, M, a=None):
        b.name = os.path.basename(path)[:-4]
        st = F.State(path, D="inf")
        b.J, b.M = min(J, st.J), min(M, st.M)
        b.a, b.sha, b.sol = st.a if a is None else a, st.sha, int(re.search(r"\d+", b.name).group())
        b.x0 = b.solve(0.0, unknowns(st, b.J, b.M, b.a))
        b.omega = float(b.x0[-1])

    def cv(b, e):
        return V.ConvV(b.M, b.J, b.a, e)

    def solve(b, e, x):
        x, r, _ = V.newton(b.cv(e), x)
        if not r < 1e-9 * np.abs(x).max():
            raise SystemExit(f"{b.name} J {b.J} M {b.M} e {e}: the background did not converge, |F| {r:.1e}")
        return x

    def x1(b):
        """dx/de at e = 0"""
        dF = diff1(lambda e: b.cv(e).res(b.x0), H1)
        _, Jm = b.cv(0.0).res(b.x0, True)
        out = np.linalg.solve(Jm, -dF)
        return out * 1.01 if MUT == "x1" else out

    def state(b, e, x):
        """a mode_finite.State holding the unknowns x at e"""
        s = F.State.__new__(F.State)
        s.M, s.J, s.a, s.K, s.L = b.M, b.J, b.a, (b.M + 1) // 2, b.M + 1
        s.w, s.e, s.e1, s.D = float(x[-1]), e, e / (1 - e), np.inf if e == 0 else 2 + 1 / e
        s.name, s.sol, s.sha = b.name, b.sol, b.sha
        s.x = np.transpose(x[:-1].reshape(2, b.J + 1, s.K, 2), (1, 0, 2, 3))
        s.cplx = s.x[..., 0] + 1j * s.x[..., 1]
        return s

    def A(b, e, x):
        return F.Pencil(b.state(e, x), b.J, b.M, SCALE).A


def growing(A, omega):
    """the rates L with Re L > 0, L != 1 and 0 <= Im L <= omega, the front first, then by Im"""
    ev = -sl.eigvals(A, check_finite=False)
    z = ev[(ev.real > 1e-3) & (ev.imag > -1e-6) & (ev.imag <= omega * (1 + 1e-9)) & (np.abs(ev - 1) > 0.01)]
    return z[np.argsort(z.imag)]


def eigen(A, lam):
    """(L, v, psi) next to lam, (A + L) v = 0 and psi^H (A + L) = 0, by inverse iteration at two shifts"""
    rng = np.random.default_rng(1)
    v = rng.standard_normal(len(A)) + 0j
    psi = rng.standard_normal(len(A)) + 0j
    for _ in range(2):
        Q = A.copy()
        Q[np.diag_indices_from(Q)] += lam
        lu = sl.lu_factor(Q, check_finite=False, overwrite_a=True)
        for _ in range(3):
            v = sl.lu_solve(lu, v, check_finite=False)
            v /= np.linalg.norm(v)
            psi = sl.lu_solve(lu, psi, trans=2, check_finite=False)
            psi /= np.linalg.norm(psi)
        lam = -np.vdot(psi, A @ v) / np.vdot(psi, v)
    return lam, v, psi


def modes(b, guesses=None, known=False):
    """the rates of the block at e = 0 with their vectors; guesses (from a smaller block) replace the full eigenvalue solve; known adds L = 0 and L = 1"""
    A = b.A(0.0, b.x0)
    g = list(growing(A, b.omega) if guesses is None else guesses)
    if known:
        g += [2e-7, 1 + 2e-7]
    out = []
    for lam in g:
        L, v, psi = eigen(A, lam)
        res = np.linalg.norm(A @ v + L * v)
        out.append(dict(L=L, v=v, psi=psi, res=float(res), overlap=float(abs(np.vdot(psi, v)))))
    return out


def slopes(b, mm, x1):
    """a1 of each mode, and a1 with x1 left out"""
    X = np.array([m["v"] for m in mm]).T
    P = np.array([m["psi"] for m in mm]).T
    den = np.einsum("ij,ij->j", P.conj(), X)

    def a1(dx, explicit=True):
        acc = diff1(lambda e: b.A(e if explicit else 0.0, b.x0 + e * dx) @ X, H1)
        out = -np.einsum("ij,ij->j", P.conj(), acc) / den
        return -out if MUT == "sign" else out

    bare = a1(0 * x1)
    if MUT == "nox1":
        return bare, bare
    return a1(x1, MUT != "explicit"), bare


def differences(b, mm, x1, guess, h=H2):
    """a1 and a2 of each mode from the eigenvalues of the pencil on backgrounds solved at e = +-h, +-2h: no perturbation formula enters (guess, the a1 to start the iteration from, moves only the shift)"""
    lam = {0: np.array([m["L"] for m in mm])}
    w = {0: b.omega}
    for k in (1, -1, 2, -2):
        e = k * h
        x = b.solve(e, b.x0 + e * x1)
        A = b.A(e, x)
        lam[k] = np.array([eigen(A, m["L"] + guess[i] * e)[0] for i, m in enumerate(mm)])
        w[k] = x[-1]
    d1 = lambda f: (8 * (f[1] - f[-1]) - (f[2] - f[-2])) / (12 * h)
    d2 = lambda f: (16 * (f[1] + f[-1]) - (f[2] + f[-2]) - 30 * f[0]) / (12 * h * h)
    return d1(lam), d2(lam) / 2, d1(w), d2(w) / 2


def cone(b, x1):
    """(x1, x2) of x = x1 e + x2 e^2 on the light cone u = e x_h(theta)^2, w x_h' = x_h - c, from the values at u = 0.  There dc/du = Y0^2/4 and x_h = 1 + e s with w s' = s - Y0^2/4,
    and the mean is over ln r, which gives the weight 1 - e w s'"""
    K, G = (b.M + 1) // 2, 4 * b.M + 8
    th = np.pi * np.arange(G) / G
    m = np.arange(1, b.M + 1, 2)
    ex = np.exp(1j * np.outer(th, m))
    coef = lambda x: (lambda z: z[..., 0] + 1j * z[..., 1])(x[:-1].reshape(2, b.J + 1, K, 2))[:, 0]        # [part, i], the values at u = 0
    c0, c1, w = coef(b.x0), coef(x1), b.omega
    Y, Z, Y1 = (2 * (ex @ c).real for c in (c0[0], c0[1], c1[0]))
    dZ = 2 * (ex @ (1j * m * c0[1])).real
    Yu = (2 * Z + w * dZ - Y ** 3 / 2) / 2                                                                  # dY/du at u = 0
    f = np.fft.rfft(Y ** 2 / 4)
    k = 2 * np.arange(len(f))
    s = np.fft.irfft(f / (1 - 1j * k * w), G)
    if MUT == "x2":
        Y1 = 0 * Y1
    return float(np.mean(Y ** 2) / 2), float(np.mean(s * Y ** 2 / 2 + Y ** 4 / 8 + Y * (Yu + Y1 - Z)))


CONE_HEAD = ["solution", "block", "J", "M", "x1", "x2", "state_sha256_16"]


def cone_csv_rows(path, sol):
    rows = []
    for tag, (J, M) in blocks(sol).items():
        b = Back(path, J, M)
        v = cone(b, b.x1())
        rows.append([sol, tag, b.J, b.M, f"{v[0]:.8f}", f"{v[1]:.6f}", b.sha])
        say(",".join(str(v) for v in rows[-1]))
    return rows


def cone_against_states(b, sdir, x1c):
    """x(D) of the stored states of largest D, by solver/cauchy/cone_states.py (its own recursion for c and its own light cone), and (x(D) - x1 e)/e^2 extrapolated in e"""
    sys.path.insert(0, os.path.join(ROOT, "solver", "cauchy"))
    argv, sys.argv = sys.argv, sys.argv[:1]
    import cone_states as C
    sys.argv = argv
    C.gmpy2.get_context().precision = C.BITS
    fin = finite_states(sdir, b.sol)
    Ds = sorted(fin, reverse=True)[:4]
    q = []
    for D in Ds:
        m = C.field(fin[D], 64)[2]
        x = float(sum(2 * v * v for v in m) / len(m))
        e = 1 / (D - 2)
        q.append((x - x1c * e) / e ** 2)
    es = [1 / (D - 2) for D in Ds]
    lim = {n: float(np.linalg.solve(np.vander(es[:n], n, increasing=True), np.array(q[:n]))[0]) for n in (3, len(Ds))}
    return dict(D=Ds, q=q, lim=lim)


def read(name):
    with open(os.path.join(HERE, name)) as h:
        return list(csv.DictReader(h))


def fits(es, y):
    """the coefficients of y = c1 e + ... + cP e^P for P = 3 and 4, by solver/proof/la.py"""
    sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
    import la
    return {P: la.lstsq(np.stack(la.fpow_columns(es, range(1, P + 1)), 1), y, cov=False).x for P in (3, 4)}


def sol6_fits(d, inf):
    """{(m, part): (a1, spread of a1, a2, spread of a2, points, sha)} from the solves of solution 6 at D >= 196 (spread: 3 against 4 terms, no bound); inf = [(L0, omega0)] by m"""
    got = []
    for f in sorted(glob.glob(os.path.join(d, "s6_D*_J110M33_*.json"))):
        with open(f) as h:
            j = json.load(h)
        if j["D"] < 196:
            continue
        w = j["omega"]
        z = sorted((complex(*v) for v in j["list"] if v[0] > 1e-3 and -1e-6 < v[1] <= w * (1 + 1e-9) and abs(complex(*v) - 1) > 0.01), key=lambda v: v.imag)
        top = [v for v in z if abs(v.imag - w) < 1e-6]
        if len(top) == 2:                  # the last pair has met on Im L = omega: the mean of its two rates runs on smoothly, its Im does not
            z = [v for v in z if v not in top] + [complex(sum(v.real for v in top) / 2, np.nan)]
        if len(z) != len(inf):
            raise SystemExit(f"{f}: {len(z)} growing rates, {len(inf)} at D = infinity")
        got.append((float(j["D"]), w, z))
    es = np.array([1 / (D - 2) for D, _, _ in got])
    out = {}
    for m, (L0, w0) in enumerate(inf):
        for part in ("Re", "Im", "omega"):
            if (m == 0 and part == "Im") or (m > 0 and part == "omega"):
                continue
            y = np.array([w - w0 if part == "omega" else (z[m].real - L0.real if part == "Re" else z[m].imag - L0.imag) for _, w, z in got])
            ok = ~np.isnan(y)
            c = fits(es[ok], y[ok])
            out[m, part] = (c[4][0], abs(c[4][0] - c[3][0]), c[4][1], abs(c[4][1] - c[3][1]), int(ok.sum()))
    return out


def compare():
    """a1 (or a2) of the tables against the fits.  Bar of a1: 0.1% of it, or the fit's spread where that is larger"""
    order = int(OPT.get("order", 1))
    table = read("dot_slope.csv" if order == 1 else "dot_slope_second.csv")
    T = {(int(r["solution"]), r["block"], int(r["m"])): r for r in table}
    powers = {(int(r["solution"]), int(r["m"]), r["component"]): r for r in read("chain_finite_powers.csv")}
    six = {}
    if "sol6" in OPT:
        inf = [(complex(float(r["L0_re"]), float(r["L0_im"])), float(T[6, "B", int(r["m"])].get("omega0", 0) or 0)) for r in table if r["solution"] == "6" and r["block"] == "B"]
        if order == 2:
            first = {(int(r["solution"]), r["block"], int(r["m"])): r for r in read("dot_slope.csv")}
            inf = [(L0, float(first[6, "B", m]["omega0"])) for m, (L0, _) in enumerate(inf)]
        six = sol6_fits(OPT["sol6"], inf)
    bare = "_without_x1" if MUT == "nox1" else ""
    rows, bad = [], 0
    for (sol, block, m), r in sorted(T.items()):
        if block != "B":
            continue
        for part in ("Re", "Im", "omega"):
            if (m == 0 and part == "Im") or (m > 0 and part == "omega"):
                continue
            if part == "omega":
                key = "omega1" if order == 1 else "omega2"
                mine, other = float(r[key]), float(T[sol, "A", m][key])
            else:
                key = f"a{order}_{part.lower()}{bare}"
                mine, other = float(r[key]), float(T[sol, "A", m][key])
            if (sol, m, part) in powers:
                q = powers[sol, m, part]
                fit, spread, n, src = float(q[f"a{order}_4terms"]), float(q["a1_spread"]) if order == 1 else None, int(q["points"]), "chain_finite_powers.csv"
            elif sol == 6 and (m, part) in six:
                v = six[m, part]
                fit, spread, n, src = v[0 if order == 1 else 2], v[1 if order == 1 else 3], v[4], "solves of solution 6"
            else:
                continue
            diff = mine - fit
            bar = max(1e-3 * abs(mine), spread) if spread is not None else None
            ok = "" if bar is None else int(abs(diff) <= bar)
            bad += ok == 0
            rows.append([sol, m, part, f"{mine:.6f}", f"{abs(mine - other):.1e}", f"{fit:.6f}", "" if spread is None else f"{spread:.2e}", f"{diff:+.2e}", f"{abs(diff / mine):.1e}", ok, n, src])
    head = ["solution", "m", "part", f"a{order}", "between_blocks", "fit", "fit_spread", "a_minus_fit", "relative", "within_bar", "points", "fit_from"]
    with open(OPT["csv"], "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)
    for r in rows:
        say(",".join(str(v) for v in r))
    if order == 1:
        say(f"{len(rows)} slopes, {bad} outside max(0.1%, the fit's spread), {sum(float(r[8]) <= 1e-3 for r in rows)} within 0.1%")
    return bad


def direct():
    """a1 against (L(D) - L0)/e of the stored states of largest D, each on the table's block B, extrapolated to e = 0 through 3 and 4 of them: no fit over small D and no truncation
    difference.  Bar: 0.1% of a1, or the change from 3 to 4 points where that is larger"""
    bare = "_without_x1" if MUT == "nox1" else ""
    table = [r for r in read("dot_slope.csv") if r["block"] == "B"]
    rows, bad = [], 0
    for sol in (int(v) for v in OPT.get("solutions", "2,3,4,5,6").split(",")):
        mine = sorted((r for r in table if int(r["solution"]) == sol), key=lambda r: int(r["m"]))
        fin = finite_states(ARGS[1], sol)
        Ds = sorted(fin, reverse=True)[:4]
        es = [1 / (D - 2) for D in Ds]
        q = []
        for D, e in zip(Ds, es):
            st = F.State(fin[D], D=D)
            J, M = int(mine[0]["J"]), int(mine[0]["M"])
            if J > st.J or M > st.M:
                raise SystemExit(f"{fin[D]}: smaller than the block ({J}, {M}) of the table")
            A = F.Pencil(st, J, M, SCALE).A
            row = []
            for r in mine:
                L0 = complex(float(r["L0_re"]), float(r["L0_im"]))
                L = eigen(A, L0 + complex(float(r["a1_re"]), float(r["a1_im"])) * e)[0]
                row.append((L - L0) / e)
            q.append(row + [(st.w - float(mine[0]["omega0"])) / e])
            say(f"# solution {sol} D {D}: (L - L0)/e " + " ".join(f"{complex(v):.4f}" for v in row))
        lim = {n: np.linalg.solve(np.vander(es[:n], n, increasing=True), np.array(q[:n]))[0] for n in (3, 4)}
        for m, r in enumerate(mine):
            for part in ("Re", "Im", "omega"):
                if (m == 0 and part == "Im") or (m > 0 and part == "omega"):
                    continue
                if part == "omega":
                    a, v3, v4 = float(r["omega1"]), lim[3][-1].real, lim[4][-1].real
                else:
                    a = float(r[f"a1_{part.lower()}{bare}"])
                    v3, v4 = (lim[3][m].real, lim[4][m].real) if part == "Re" else (lim[3][m].imag, lim[4][m].imag)
                ok = int(abs(a - v4) <= max(1e-3 * abs(a), abs(v4 - v3)))
                bad += not ok
                rows.append([sol, m, part, f"{a:.6f}", f"{v4:.6f}", f"{abs(v4 - v3):.1e}", f"{a - v4:+.2e}", f"{abs((a - v4) / a):.1e}", ok, " ".join(f"{D:g}" for D in Ds)])
                say(",".join(str(v) for v in rows[-1]))
    head = ["solution", "m", "part", "a1", "from_states", "three_against_four", "a1_minus_states", "relative", "within_bar", "D"]
    with open(OPT["csv"], "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)
    say(f"{len(rows)} slopes, {bad} outside max(0.1%, three against four points), {sum(float(r[7]) <= 1e-3 for r in rows)} within 0.1%")
    return bad


def cone_of_states(sdir, sol, Dmin, Dmax):
    sys.path.insert(0, os.path.join(ROOT, "solver", "cauchy"))
    argv, sys.argv = sys.argv, sys.argv[:1]
    import cone_states as C
    sys.argv = argv
    C.gmpy2.get_context().precision = C.BITS
    out = []
    for D, f in sorted(finite_states(sdir, sol).items()):
        if Dmin <= D <= Dmax:
            m = C.field(f, 64)[2]
            out.append((D, float(sum(2 * v * v for v in m) / len(m))))
    return out


def solved_meeting(sdir, sol, Ds, J=80, M=21):
    """the meeting D of the first pair from the stored states at Ds, where the chain's tables have none: sq = (Im L)^2 of a pair, -(half the gap)^2 of two real rates above the front;
    a quadratic in n through the three rows of smallest |sq|"""
    sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
    import la
    fin, rows = finite_states(sdir, sol), []
    for D in Ds:
        st = F.State(fin[D], D=D)
        z = growing(F.Pencil(st, min(J, st.J), min(M, st.M), SCALE).A, st.w)
        real = sorted(v.real for v in z if abs(v.imag) < 1e-6)
        if len(real) == 3:
            sq = -((real[2] - real[1]) / 2) ** 2
        else:
            sq = min((v for v in z if v.imag > 1e-6), key=lambda v: v.imag).imag ** 2
        rows.append((D - 2, float(sq)))
        say(f"# solution {sol} D {D}: {len(z)} growing rates, {len(real)} real, sq {sq:+.6f}")
    near = sorted(rows, key=lambda r: abs(r[1]))[:3]
    c = la.polyfit([r[0] for r in near], [r[1] for r in near], 2)
    return 2 + min((v.real for v in np.roots(c) if abs(v.imag) < 1e-9), key=lambda v: abs(v - near[0][0]))


def meet():
    """sq = b^2, b = Im L of the first pair: in e, sq = b0^2 + 2 b0 b1 e + (b1^2 + 2 b0 b2) e^2; in x = x1 e + x2 e^2 the same series rewritten.  D of a root in x from x(D) of the solution"""
    from scipy.interpolate import PchipInterpolator
    pick = lambda name, sol, m: next(r for r in read(name) if (int(r["solution"]), r["block"], int(r["m"])) == (sol, "B", m))
    meetings = read("chain_finite_meetings.csv")
    cone_rows = read("cone_law_J.csv")
    rows = []
    for sol in (2, 3, 4, 5):
        a, c = pick("dot_slope.csv", sol, 1), pick("dot_slope_second.csv", sol, 1)
        X = next(r for r in read("dot_slope_cone.csv") if (int(r["solution"]), r["block"]) == (sol, "B"))
        b0, b1, b2, x1, x2 = float(a["L0_im"]), float(a["a1_im"]), float(c["a2_im"]), float(X["x1"]), float(X["x2"])
        pts = {float(r["D"]): float(r["x"]) for r in cone_rows if int(r["solution"]) == sol and r["D"] != "inf"}
        if sol == 2:
            pts.update(cone_of_states(ARGS[1], 2, 16.2, 50))
        pts = sorted(((x, 1 / (D - 2)) for D, x in pts.items() if D >= 16))
        e_of_x = PchipInterpolator([0] + [p[0] for p in pts], [0] + [p[1] for p in pts])
        sq = [b0 ** 2, 2 * b0 * b1, b1 ** 2 + 2 * b0 * b2]
        sx = [sq[0], sq[1] / x1, sq[2] / x1 ** 2 - sq[1] * x2 / x1 ** 3]
        solved = sorted(float(r["meeting_D"]) for r in meetings if int(r["solution"]) == sol)
        if solved:
            D0, src = float(np.median(solved)), "chain_finite_meetings.csv"
        else:
            D0, src = solved_meeting(ARGS[1], sol, (35.5, 38.0, 40.5, 43.0)), "stored states"
        line = -b1 / b0
        for var, series in (("e", sq), ("x", sx)):
            for terms in (1, 2, 3):
                z = [v.real for v in np.roots(series[:terms][::-1]) if abs(v.imag) < 1e-12 and v.real > 0] if terms > 1 else []
                root = min(z) if z else None
                D = None
                if root is not None:
                    if var == "e":
                        D = 2 + 1 / root
                    elif root <= pts[-1][0]:
                        D = 2 + 1 / float(e_of_x(root))
                rows.append([sol, var, terms, " ".join(f"{v:.6g}" for v in series[:terms]), "" if root is None else f"{root:.6g}", "" if D is None else f"{D:.4f}",
                             f"{D0:.4f}", src, "" if D is None else f"{(D - 2) / (D0 - 2):.4f}", f"{line:.5f}", f"{(D0 - 2) / line:.5f}", f"{b0 * b2 / b1 ** 2:.5f}"])
    head = ["solution", "variable", "terms", "coefficients", "root", "D_of_root", "D_meet_solved", "meet_from", "n_root_over_n_solved", "n_line", "n_solved_over_n_line", "b0_b2_over_b1_squared"]
    with open(OPT["csv"], "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)
    for r in [head] + rows:
        say(",".join(str(v) for v in r))


def blocks(sol):
    return BLOCKS_HIGH.get(sol, BLOCKS)


def one_block(path, J, M, guesses=None, known=False):
    b = Back(path, J, M)
    x1 = b.x1()
    return b, x1, modes(b, guesses, known)


def run_x1():
    for path in ARGS[1:]:
        b = Back(path, int(OPT.get("J", 60)), int(OPT.get("M", 17)))
        x1 = b.x1()
        z = x1[:-1].reshape(2, b.J + 1, (b.M + 1) // 2, 2)
        say(f"{b.name} (J {b.J} M {b.M}): omega {b.omega:.10f}, omega1 {x1[-1]:+.8f}, largest |dY_j/de| {np.abs(z[0]).max():.4g}, |dZ_j/de| {np.abs(z[1]).max():.4g}")


def run_slopes():
    for path in ARGS[1:]:
        t = time.time()
        b, x1, mm = one_block(path, int(OPT.get("J", 60)), int(OPT.get("M", 17)))
        a1, bare = slopes(b, mm, x1)
        say(f"{b.name} (J {b.J} M {b.M}): omega {b.omega:.10f}, omega1 {x1[-1]:+.6f}  [{time.time() - t:.0f} s]")
        for m, (md, a, c) in enumerate(zip(mm, a1, bare)):
            say(f"  m {m}: L {md['L'].real:+.9f} {md['L'].imag:+.9f}i   a1 {a.real:+.6f} {a.imag:+.6f}i   without x1 {c.real:+.6f} {c.imag:+.6f}i   [residual {md['res']:.0e}, |psi v| {md['overlap']:.1e}]")


def all_there(mm, sol):
    """solution k has k growing rates with 0 <= Im L <= omega: the front and k - 1 pairs"""
    if len(mm) != sol or abs(mm[0]["L"] - 2) > 1e-3:
        got = ", ".join(f"{complex(m['L']):.6f}" for m in mm)
        raise SystemExit(f"solution {sol}: rates {got}; expected {sol} with the front first (s = {SCALE})")


def table_rows(path, sol):
    rows, guesses = [], None
    for tag, (J, M) in blocks(sol).items():
        b, x1, mm = one_block(path, J, M, guesses)
        all_there(mm, sol)
        guesses = [m["L"] for m in mm]
        a1, bare = slopes(b, mm, x1)
        for m, (md, a, c) in enumerate(zip(mm, a1, bare)):
            rows.append([sol, tag, b.J, b.M, f"{b.a!r}", SCALE, m, f"{md['L'].real:.9f}", f"{md['L'].imag:.9f}", f"{a.real:.6f}", f"{a.imag:.6f}", f"{c.real:.6f}", f"{c.imag:.6f}",
                         f"{b.omega:.10f}", f"{x1[-1]:.6f}", f"{md['res']:.1e}", b.sha])
            say(",".join(str(v) for v in rows[-1]))
    return rows


TABLE_HEAD = ["solution", "block", "J", "M", "a", "s", "m", "L0_re", "L0_im", "a1_re", "a1_im", "a1_re_without_x1", "a1_im_without_x1", "omega0", "omega1", "eig_residual", "state_sha256_16"]
SECOND_HEAD = ["solution", "block", "J", "M", "h", "m", "L0_re", "L0_im", "a1_re", "a1_im", "a2_re", "a2_im", "omega1", "omega2"]


def second_rows(path, sol):
    rows, guesses = [], None
    for tag, (J, M) in blocks(sol).items():
        b, x1, mm = one_block(path, J, M, guesses)
        all_there(mm, sol)
        guesses = [m["L"] for m in mm]
        a1, a2, w1, w2 = differences(b, mm, x1, slopes(b, mm, x1)[0])
        for m, md in enumerate(mm):
            rows.append([sol, tag, b.J, b.M, H2, m, f"{md['L'].real:.9f}", f"{md['L'].imag:.9f}", f"{a1[m].real:.6f}", f"{a1[m].imag:.6f}", f"{a2[m].real:.4f}", f"{a2[m].imag:.4f}",
                         f"{w1:.6f}", f"{w2:.4f}"])
            say(",".join(str(v) for v in rows[-1]))
    return rows


def write_csv(head, maker):
    d, out = ARGS[1], OPT["csv"]
    rows = []
    for k in (int(v) for v in OPT.get("solutions", "1,2,3,4,5,6,7").split(",")):
        t = time.time()
        rows += maker(os.path.join(d, f"n{k}.txt"), k)
        with open(out, "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            w.writerow(head)
            w.writerows(rows)
        say(f"# solution {k}: {time.time() - t:.0f} s, {len(rows)} rows in {out}")


def finite_states(d, sol):
    """{D: path} of the stored states of a solution, the file of most harmonics and then fewest powers at each D"""
    g = {}
    for f in glob.glob(os.path.join(d, f"s{sol}_D*_M*_J*_a*.txt")):
        m = re.match(rf"s{sol}_D([\d.]+)_M(\d+)_J(\d+)_a", os.path.basename(f))
        if m:
            g.setdefault(float(m.group(1)), []).append((-int(m.group(2)), int(m.group(3)), f))
    return {D: sorted(v)[0][2] for D, v in g.items()}


def x1_against_states(path, sdir, J, M):
    """x1 against the stored states: (x(D) - x(inf))/e with both x cut from converged files (the truncation of the cut cancels), extrapolated in e from the largest D.
    Relative misses in the largest coefficient weighted by WEIGHT^j, in the variable of the D = infinity state."""
    st0 = F.State(path, D="inf")
    sol = int(re.search(r"\d+", os.path.basename(path)).group())
    fin = finite_states(sdir, sol)
    Ds = sorted(fin, reverse=True)[:4]
    sts = [F.State(fin[D], D=D) for D in Ds]
    b = Back(path, J, M)
    x1 = b.x1()
    weight = np.concatenate([np.tile(np.repeat(WEIGHT ** np.arange(b.J + 1.0), (b.M + 1)), 2), [0]])       # [part][j][harmonic][re, im]
    size = lambda d: float(np.abs(d * weight).max() / np.abs(x1 * weight).max())
    es = [1 / (D - 2) for D in Ds]
    q = [(unknowns(s, b.J, b.M, b.a) - unknowns(st0, b.J, b.M, b.a)) / e for s, e in zip(sts, es)]
    lim = {n: np.linalg.solve(np.vander(es[:n], n, increasing=True), np.array(q[:n]))[0] for n in (2, len(Ds))}
    om = lambda v: float(abs(v[-1] / x1[-1] - 1))
    return dict(D=Ds, miss=[size(v - x1) for v in q], lim={n: size(v - x1) for n, v in lim.items()}, omega={n: om(v) for n, v in lim.items()}, J=b.J, M=b.M)


def front_value(sol):
    """a1 of the front rate of proof/FRONT_SLOPE.md, block B of solver/newmath/front_slope.csv"""
    with open(os.path.join(HERE, "front_slope.csv")) as h:
        return next((float(r["a1"]) for r in csv.DictReader(h) if int(r["solution"]) == sol and r["block"] == "B"), None)


def check():
    path = ARGS[1]
    J, M = int(OPT.get("J", 60)), int(OPT.get("M", 17))
    bad = 0

    def ck(name, ok, msg):
        nonlocal bad
        bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] {name}: {msg}")

    t = time.time()
    b, x1, mm = one_block(path, J, M, known=True)
    a1, bare = slopes(b, mm, x1)
    grow, known = list(range(len(mm) - 2)), [len(mm) - 2, len(mm) - 1]
    say(f"{b.name}: block J {b.J} M {b.M}, omega1 {x1[-1]:+.6f}, {len(grow)} growing rates")
    worst = max(abs(a1[i]) for i in known)
    ck("the known rates 0 and 1 do not move", worst < 1e-3, f"largest |a1| {worst:.1e} < 1e-3 (L = {mm[known[0]]['L'].real:.1e}, {mm[known[1]]['L'].real:.9f})")
    f = front_value(b.sol)
    if f is not None:
        miss = abs(a1[0] - f) / abs(f)
        ck("the front rate against front_slope.csv", miss < 5e-4, f"a1 {a1[0].real:+.6f}, there {f:+.6f}, relative miss {miss:.1e} < 5e-4")
    d1, _, w1, _ = differences(b, [mm[i] for i in grow], x1, a1)
    miss = max(abs(a1[i] - d1[i]) / abs(d1[i]) for i in grow)
    ck("every growing rate against the eigenvalues on solved backgrounds", miss < 1e-6, f"largest relative miss {miss:.1e} < 1e-6 (omega1 {abs(x1[-1] / w1 - 1):.1e})")
    if len(grow) > 1:
        gap = min(abs(a1[i] - bare[i]) / abs(a1[i]) for i in grow[1:]) if MUT != "nox1" else 0.0
        ck("x1 left out misses the pairs", gap > 0.02, f"smallest relative change of a pair's a1 {gap:.2f} > 0.02; the front changes by {abs(a1[0] - bare[0]):.1e}")
    if "states" in OPT:
        r = x1_against_states(path, OPT["states"], J, M)
        n = len(r["D"])
        ck("x1 against the stored states of largest D", r["lim"][n] < 2e-4 and r["lim"][n] < r["miss"][0] / 10 and r["omega"][n] < 1e-4,
           f"D {', '.join(f'{v:g}' for v in r['D'])}: relative miss of (x(D) - x(inf))/e {', '.join(f'{v:.2e}' for v in r['miss'])}; extrapolated in e from 2 and {n} of them "
           f"{r['lim'][2]:.1e}, {r['lim'][n]:.1e} (bar 2e-4); omega1 {r['omega'][2]:.1e}, {r['omega'][n]:.1e}")
    if "states" in OPT:
        v = cone(b, x1)
        r = cone_against_states(b, OPT["states"], v[0])
        n = len(r["D"])
        miss = abs(r["lim"][n] / v[1] - 1)
        ck("x2 of the light cone against the stored states", miss < 1e-3, f"x1 {v[0]:.6f}, x2 {v[1]:+.4f}; (x(D) - x1 e)/e^2 {', '.join(f'{q:+.2f}' for q in r['q'])}, extrapolated from 3 and {n} "
           f"{r['lim'][3]:+.4f}, {r['lim'][n]:+.4f}: relative miss {miss:.1e} < 1e-3")
    say(("PASS" if not bad else f"{bad} FAILED") + f"  [{time.time() - t:.0f} s]")
    return bad


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else ""
    if cmd == "check":
        sys.exit(1 if check() else 0)
    elif cmd == "x1":
        run_x1()
    elif cmd == "slopes":
        run_slopes()
    elif cmd == "table":
        write_csv(TABLE_HEAD, table_rows)
    elif cmd == "cone":
        write_csv(CONE_HEAD, cone_csv_rows)
    elif cmd == "compare":
        sys.exit(1 if compare() else 0)
    elif cmd == "direct":
        sys.exit(1 if direct() else 0)
    elif cmd == "meet":
        meet()
    elif cmd == "second":
        write_csv(SECOND_HEAD, second_rows)
    else:
        sys.exit(__doc__)
