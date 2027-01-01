#!/usr/bin/env python3
"""miss_fold.py: is the choice of the higher harmonics in miss_map.py the only one?  (notes/MISS_BRANCH_THEORY.md)

At D = infinity omega and the harmonics a_1 = A, a_3, ..., a_M of Y at the center fix the whole series.  miss_map.py holds omega and A and
solves F_3 = ... = F_M = 0 for a_3, ..., a_M, where F_nu is harmonic nu of the coefficient of v^(J+1); F_1 is the misfit g.  A branch is
a connected piece of the solutions (omega, A, a_3, ...) of these held equations.  center_map/ gives F and its exact derivatives:
    cd center_map && cargo build --release --locked

    miss_fold.py map OUT.csv [--part=0/10]           points of data/miss_map.csv reached again from A = 0 (--part=i/n: every n-th row): g
                                                     against the stored one, the determinant's sign, the smallest singular value under the
                                                     best scaling
    miss_fold.py grid W0 W1 DW AMAX DA OUT.csv       the same from A = 0 up, past the edges of the map
    miss_fold.py orders OUT.csv                      a_3, a_5, a_7 at three points of the map with other M and J
    miss_fold.py tongue N M_N J AMAX OUT.csv [--m=3] [--step=30] [--phases=0,180]
                                                     the second branch: solution N read over m of its periods, and A turned on up to
                                                     AMAX times the solution's own amplitude A_N, at held phases of a_m
    miss_fold.py second OUT.csv                      two choices at one point, omega 1.2631289 and A 0.4816, by both programs
    miss_fold.py fit FILE...                         omega on that branch as omega_N/m (1 - c A^2 + d A^m cos(phase - phase0) + ...)
    miss_fold.py turns FILE... [--plant=1.0]         turns of g/A round the circle of phases at each A; 1 turn more is a zero below that A.
                                                     --plant multiplies g by a factor with one zero at that A, which must show
    miss_fold.py powers                              a_nu of the first branch at small A goes like A^nu
    miss_fold.py arc W A0 [--points=60]              the first branch at frequency W from A0 on, in arc length, and the A at which it turns
    miss_fold.py synthetic                           a fold that was built in is found and gone round; a closed branch is not seen
    miss_fold.py check [--mutate=sign|conj|rows]     F against ladder/'s g, the derivatives against differences, the state in conv_v.py
Stored: data/miss_fold_map.csv (map --part=0/25), data/miss_fold_grid.csv (grid 1.0 6.0 0.1 7 0.1), data/miss_fold_orders.csv,
data/miss_fold_second.csv and data/miss_fold_tongues.csv, the rows of: 1 5 44 0.75 --step=45, 1 9 44 0.16 --step=90, 1 5 60 0.65 --step=45,
1 5 80 0.16 --step=90, 1 3 44 0.3 --m=5 --step=90, 2 5 44 0.28 --step=90 and 3 5 44 0.28 --step=90.
Options: --lib=FILE the built library, --ladder=FILE the built solver ladder/ (map, grid, orders, check), --M=13 --J=44."""
import csv
import ctypes
import os
import subprocess
import sys
import tempfile
import time
from math import comb

import numpy as np
import scipy.linalg as sl

HERE = os.path.dirname(os.path.abspath(__file__))
OPT = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
sys.argv = sys.argv[:1]
import ladder_climb as lc  # noqa: E402
import miss_map  # noqa: E402
from conv_v import ConvV  # noqa: E402

M0, J0 = int(OPT.get("M", 13)), int(OPT.get("J", 44))
DBL = ctypes.POINTER(ctypes.c_double)
LIB = None


def lib():
    global LIB
    if LIB is None:
        name = "libcenter_map." + {"darwin": "dylib", "win32": "dll"}.get(sys.platform, "so")
        LIB = ctypes.CDLL(OPT.get("lib", f"{HERE}/center_map/target/release/{name}"))
        LIB.center_map.argtypes = [ctypes.c_size_t] * 3 + [ctypes.c_double, ctypes.c_size_t] + [DBL] * 4
    return LIB


def scale(w, J):
    """the map's a by the rule of miss_map.py, for any J"""
    return float(lc.law.brentq(lambda a: lc.nominal(a, w, J) - 12, 1e-3, 1.0))


def evaluate(x, M, J, a, limbs=5, jac=True, series=False):
    """F (2K numbers) and dF/d(omega, Re a_1, Im a_1, Re a_3, ...); x is a sum of rows, so that it may hold more digits than one"""
    x = np.ascontiguousarray(np.atleast_2d(x), float)
    n = M + 1
    f, D, S = np.zeros(n), np.zeros((n, n + 1)), np.zeros((2, J + 1, n))
    p = lambda v: v.ctypes.data_as(DBL)
    if lib().center_map(limbs, M, J, a, len(x), p(x), p(f), p(D) if jac else None, p(S) if series else None):
        sys.exit(f"no arithmetic of {limbs} limbs")
    return (f, D, S) if series else (f, D)


def linear(w, M, J, a):
    """L_nu = F_nu/a_nu of the equations linearized about zero"""
    out = []
    for nu in range(1, M + 1, 2):
        y, s = 1 + 0j, 0
        for k in range(J + 1):
            y *= a * (2 * k + 2 + 1j * nu * w) * (2 * k + 1 + 1j * nu * w) / (2 * (k + 1))
            s += comb(J, k) * y
        out.append(s)
    return np.array(out)


def limbs_for(w, M, J, a):
    """64-bit words that leave 12 digits of F after the growth of the highest harmonic"""
    need = (np.log10(np.abs(linear(w, M, J, a)).max()) + 30) / 19.2
    return next(n for n in (3, 4, 5, 6, 8, 10, 12, 16) if n >= need)


def pairs(q):
    return np.stack([q.real, q.imag], 1).reshape((2 * len(q),) + q.shape[1:])


def newton(X, directions, rows, M, J, a, limbs, tol=1e-10, it=9, most=1.0, fine=1e-5, g=0j):
    """F[rows] = 0, or F_1 = g, for x = (omega, A, Re a_3, ...), moved only along the columns of directions(x); X is the list of its parts"""
    X = [np.array(p, float) for p in np.atleast_2d(X)]
    for i in range(it + 1):
        x = np.sum(X, 0)
        f, D = evaluate([np.insert(p, 2, 0) for p in X], M, J, a, limbs)
        D, c = np.delete(D, 2, 1), linear(x[0], M, J, a)
        rest = f - np.append([g.real, g.imag], np.zeros(M - 1))
        if i and step < tol and np.abs(rest[rows]).max() < fine * (1 + abs(f[0] + 1j * f[1])):  # noqa: F821
            return dict(x=x, parts=np.array(X), f=f, D=D, c=c, g=f[0] + 1j * f[1], it=i)
        V = directions(x)
        n = np.linalg.norm(V[:2], axis=0) + np.linalg.norm(pairs((V[2::2] + 1j * V[3::2]) * c[1:, None]), axis=0)
        Q = (D @ (V / n))[rows]
        r = np.abs(Q).max(1)
        d = V @ (np.linalg.solve(Q / r[:, None], -rest[rows] / r) / n)
        step = np.abs(d).max()
        if not step < most:
            return None
        X.append(d)
    return None


def slope(s, directions, rows):
    """dx/dA along the directions"""
    V, c = directions(s["x"]), s["c"]
    n = np.linalg.norm(V[:2], axis=0) + np.linalg.norm(pairs((V[2::2] + 1j * V[3::2]) * c[1:, None]), axis=0)
    Q = (s["D"] @ (V / n))[rows]
    r = np.abs(Q).max(1)
    d = V @ (-np.linalg.solve(Q / r[:, None], s["D"][rows, 1] / r) / n)
    d[1] = 1
    return d


def walk(X, top, directions, M, J, a, limbs=5, dA=0.03, most=0.25):
    """from the parts X up in A to `top`, each start from values and slopes of the last two points"""
    rows = np.arange(2, M + 1)
    X = np.atleast_2d(X)
    f, D = evaluate([np.insert(p, 2, 0) for p in X], M, J, a, limbs)
    x = X.sum(0)
    P = [dict(x=x, parts=X, f=f, D=np.delete(D, 2, 1), c=linear(x[0], M, J, a), g=f[0] + 1j * f[1])]
    P[0]["t"] = slope(P[0], directions, rows)
    while P[-1]["x"][1] < top - 1e-12:
        p, d = P[-1], min(dA, top - P[-1]["x"][1])
        add = d * p["t"]
        if len(P) > 1:
            q = P[-2]
            H, dx = p["x"][1] - q["x"][1], p["x"] - q["x"]
            c2, c3 = (3 * dx / H - 2 * q["t"] - p["t"]) / H, (q["t"] + p["t"] - 2 * dx / H) / H**2
            add = d * q["t"] + ((H + d) ** 2 - H * H) * c2 + ((H + d) ** 3 - H**3) * c3
        s = newton(np.vstack([p["parts"], add]), directions, rows, M, J, a, limbs)
        if s is None:
            dA /= 2
            if dA < 1e-5:
                break
            continue
        s["t"] = slope(s, directions, rows)
        P.append(s)
        if s["it"] <= 5:
            dA = min(most, 1.6 * dA)
    return P


def higher(x):
    """omega and A held"""
    return np.eye(len(x))[:, 2:]


def state(s, M, J, a, limbs=5):
    S = evaluate([np.insert(p, 2, 0) for p in s["parts"]], M, J, a, limbs, False, True)[2]
    return [S[i, :, 0::2] + 1j * S[i, :, 1::2] for i in (0, 1)]


def first(w, A, M, J, a, limbs=5):
    """the branch that starts at zero: the state at (w, A) for a small A"""
    return walk(np.concatenate([[w, 0], np.zeros(M - 1)]), A, higher, M, J, a, limbs)[-1]


def held(w, A, Y, Z, M, J, a, folder, steps=30):
    """ladder/'s solve at fixed omega and A from the state Y, Z"""
    exe = OPT.get("ladder", f"{HERE}/ladder/target/release/ladder")
    lc.write(f"{folder}/p.in", M, J, a, w, Y * (A / abs(Y[0, 0])), Z)
    for num in ("dd", "fixed"):
        e = dict(os.environ, LADDER_NUM=num)
        t = subprocess.run([exe, f"{folder}/p.in", f"{folder}/p.out", "0", "1", "1", str(steps), "1e-10"], capture_output=True, text=True, env=e)
        if not t.returncode:
            g = [v.split()[1:] for v in t.stdout.splitlines() if v.startswith("g ")][-1]
            return (*lc.read(f"{folder}/p.out")[4:], complex(float(g[0]), float(g[1])))
    return None


def singular(w, Y, Z, M, J, a):
    """of the Jacobian of conv_v.py at fixed omega and A, all powers and harmonics unknown, without the row of g: the sign of its
    determinant, 1/rho(|S||S^-1|), which is the smallest singular value under the best scaling of rows and columns (Bauer) and the
    smallest relative change of the entries that can make S singular, and how fast a_3 ... a_M move with omega and with A"""
    s = ConvV(M, J, a, 0.0)
    Jm = s.res(s.pack(Y, Z, w), True)[1]
    last = 2 * (2 * J + 1) * s.K
    rows, cols = [i for i in range(s.n) if i not in (last, last + 1)], list(range(2, s.n))
    S = Jm[np.ix_(rows, cols)]
    for _ in range(4):
        r = np.sqrt(np.abs(S).max(1))
        S = S / r[:, None]
        S = S / np.sqrt(np.abs(S).max(0))
    lu = sl.lu_factor(S)
    det = int(np.sign(np.diag(lu[0])).prod() * (-1) ** np.sum(lu[1] != np.arange(len(rows))))
    B, v = np.abs(S) @ np.abs(sl.lu_solve(lu, np.eye(len(rows)))), np.ones(len(rows))
    for _ in range(40):
        u = B @ v
        b = np.linalg.norm(v) / np.linalg.norm(u)
        v = u / np.linalg.norm(u)
    t = -np.linalg.solve(Jm[np.ix_(rows, cols)], Jm[np.ix_(rows, [s.n, 0])])[: M - 1]
    return det, b, np.linalg.norm(t, axis=0)


HEAD = "omega A g_re g_im det smallest dcenter_domega dcenter_dA a3_re a3_im a5_re a5_im".split()


def line(w, A, Y, Z, g, M, J, a):
    det, b, t = singular(w, Y, Z, M, J, a)
    return [f"{w:.8f}", f"{A:.8f}", f"{g.real:.7e}", f"{g.imag:.7e}", det, f"{b:.4g}", f"{t[0]:.4g}", f"{t[1]:.4g}"] + [f"{v:.8f}" for v in (Y[0, 1].real, Y[0, 1].imag, Y[0, 2].real, Y[0, 2].imag)]


def climb(w, stops, M, J, folder, most=0.25):
    """the first branch at the given A, from A = 0"""
    a = scale(w, J)
    A = min(0.2, stops[0])
    s = first(w, A, M, J, a)
    (Y, Z), g = state(s, M, J, a), s["g"]
    for stop in stops:
        while A < stop - 1e-12:
            n = int(np.ceil((stop - A) / most - 1e-9))
            B = A + (stop - A) / n
            R = held(w, B, Y, Z, M, J, a, folder)
            if R is None:
                yield stop, None
                return
            (Y, Z, g), A = R, B
        yield stop, (Y, Z, g, a)


def run_map(out):
    part, of = map(int, OPT.get("part", "0/1").split("/"))
    R = [tuple(map(float, r.values())) for r in csv.DictReader(open(f"{HERE}/data/miss_map.csv"))][part::of]
    worst, t0 = 0, time.time()
    with tempfile.TemporaryDirectory() as d, open(out, "w", newline="") as f:
        o = csv.writer(f, lineterminator="\n")
        o.writerow(["number", "ln_size"] + HEAD + ["relative_miss"])
        for x, r, w, A, p, q in R:
            for _, S in climb(w, [A], M0, J0, d, 0.5):
                if S is None:
                    o.writerow([x, r, w, A] + [""] * 11)
                    continue
                miss = abs(S[2] / complex(p, q) - 1)
                worst = max(worst, miss)
                o.writerow([f"{x:.6f}", f"{r:.6f}"] + line(w, A, *S[:3], M0, J0, S[3]) + [f"{miss:.1e}"])
                f.flush()
    print(f"{len(R)} points of the map reached from A = 0, g off by at most {worst:.1e} of itself, {time.time() - t0:.0f} s")


def run_grid(w0, w1, dw, top, dA, out):
    with tempfile.TemporaryDirectory() as d, open(out, "w", newline="") as f:
        o = csv.writer(f, lineterminator="\n")
        o.writerow(HEAD)
        for w in np.arange(w0, w1 + 1e-9, dw):
            for A, S in climb(w, np.arange(dA, top + 1e-9, dA), M0, J0, d):
                o.writerow([f"{w:.8f}", f"{A:.8f}"] + [""] * 10 if S is None else line(w, A, *S[:3], M0, J0, S[3]))
            f.flush()
            print(f"omega {w:.3f} to A {A:.2f}{'' if S else ' (no solve)'}", flush=True)


def run_orders(out):
    with tempfile.TemporaryDirectory() as d, open(out, "w", newline="") as f:
        o = csv.writer(f, lineterminator="\n")
        o.writerow("omega A M J a3_re a3_im a5_re a5_im a7_re a7_im".split())
        for w, A in ((3.3, 2.5), (4.2, 3.0), (5.1, 5.2)):
            base = None
            for M, J in ((13, 44), (17, 44), (21, 44), (13, 60), (13, 80), (13, 120)):
                Y = list(climb(w, [A], M, J, d, 0.5))[-1][1][0]
                v = pairs(Y[0, 1:4])
                base = v if base is None else base
                o.writerow([w, A, M, J] + [f"{q:.9f}" for q in v])
                f.flush()
                print(f"omega {w} A {A} M {M} J {J}: a_3 {v[0]:.7f} {v[1]:+.7f} i, largest change of a_3 to a_7 from M 13, J 44: {np.abs(v - base).max():.1e}", flush=True)


def solution(n, M, J, a):
    """solution n with M harmonics, from the first branch at its rounded omega and A; no law enters"""
    r = next(r for r in csv.DictReader(open(f"{HERE}/data/ladder_law_solutions.csv")) if r["solution"] == str(n))
    w, A = float(r["omega"]), float(r["A"])
    s = walk(np.concatenate([[w, 0], np.zeros(M - 1)]), A, higher, M, J, a)[-1]
    g, left, cut = s["g"], 1.0, 0.25
    while left > 0:
        to = max(0, left - cut)
        q = newton(s["parts"], lambda x: np.eye(len(x)), np.arange(M + 1), M, J, a, 5, g=to * g)
        if q is None:
            cut /= 2
            if cut < 1e-4:
                sys.exit(f"solution {n} not reached with {M} harmonics")
            continue
        s, left = q, to
    return s, A


def longer(X, m, M):
    """a solution read over m of its periods: omega/m, and a_nu moved to harmonic m nu of M"""
    out = []
    for p in X:
        b = np.zeros((M + 1) // 2, complex)
        for i, v in enumerate(np.concatenate([[p[1]], p[2::2] + 1j * p[3::2]])):
            b[(m * (2 * i + 1) - 1) // 2] = v
        out.append(np.concatenate([[p[0] / m, 0], pairs(b[1:])]))
    return np.array(out)


def turned(X, phase, m):
    """shifted in time so that a_m turns by the phase"""
    out = []
    for p in X:
        v = p[2::2] + 1j * p[3::2]
        out.append(np.concatenate([p[:2], pairs(v * np.exp(1j * (3 + 2 * np.arange(len(v))) * phase / m))]))
    return np.array(out)


def polar(m):
    """held: A and the phase of a_m"""

    def directions(x):
        p = m - 1
        V = np.delete(np.eye(len(x)), [1, p + 1], 1)
        V[p : p + 2, p - 1] = x[p : p + 2] / np.hypot(*x[p : p + 2])
        return V

    return directions


def run_tongue(n, Mn, J, top, out):
    m, step = int(OPT.get("m", 3)), int(OPT.get("step", 30))
    M, t0 = m * Mn + m - 1, time.time()
    r = next(r for r in csv.DictReader(open(f"{HERE}/data/ladder_law_solutions.csv")) if r["solution"] == str(n))
    a = scale(float(r["omega"]), J)
    s, A = solution(n, Mn, J, a)
    X = longer(s["parts"], m, M)
    f = evaluate([np.insert(p, 2, 0) for p in X], M, J, a, 5, False)[0]
    c = linear(X.sum(0)[0], M, J, a)
    print(f"solution {n}, {Mn} harmonics, J {J}: omega {s['x'][0]:.8f} (table {r['omega'][:10]}); over {m} periods, M {M}: largest |F|/|L_{m}| {np.abs(f).max() / abs(c[(m - 1) // 2]):.1e}", flush=True)
    phases = map(int, OPT["phases"].split(",")) if "phases" in OPT else range(0, 360, step)
    with open(out, "w", newline="") as h:
        o = csv.writer(h, lineterminator="\n")
        o.writerow("solution m M J a phase omega_apex A omega am a3 a5 a7 g_over_LA_re g_over_LA_im".split())
        for ph in phases:
            P = walk(turned(X, np.radians(ph), m), top * A, polar(m), M, J, a, limbs_for(X.sum(0)[0], M, J, a))
            for s in P[1:]:
                x, v = s["x"], np.hypot(s["x"][2::2], s["x"][3::2])
                z = s["g"] / s["c"][0] / x[1]
                o.writerow([n, m, M, J, f"{a:.6f}", ph, f"{X.sum(0)[0]:.10f}", f"{x[1]:.6f}", f"{x[0]:.10f}", f"{v[(m - 3) // 2]:.6f}", *(f"{q:.6f}" for q in v[:3]), f"{z.real:.4e}", f"{z.imag:.4e}"])
            h.flush()
            print(f"phase {ph}: A to {x[1]:.3f}, omega {x[0]:.6f}, |a_{m}| {v[(m - 3) // 2]:.4f}, |g/(L A)| {abs(z):.2e}, {len(P) - 1} points, {time.time() - t0:.0f} s", flush=True)


def run_second(out):
    w, A, M, J = 1.2631289265, 0.4816, 17, 44
    a = scale(3.82213590495805, J)
    with tempfile.TemporaryDirectory() as d, open(out, "w", newline="") as f:
        o = csv.writer(f, lineterminator="\n")
        o.writerow("choice program M J omega A a3_re a3_im a5 a7 a_last g_re g_im".split())

        def row(choice, program, M, J, Y, g):
            o.writerow([choice, program, M, J, w, A, *(f"{v:.9f}" for v in (Y[0, 1].real, Y[0, 1].imag, abs(Y[0, 2]), abs(Y[0, 3]))), f"{abs(Y[0, -1]):.1e}", f"{g.real:.8e}", f"{g.imag:.8e}"])
            f.flush()
            print(f"{choice} choice, {program}, M {M}, J {J}: a_3 = {Y[0, 1]:.6f}, |a_5| {abs(Y[0, 2]):.5f}, g = {g:.6e}", flush=True)

        s = first(w, A, M, J, a)
        row("first", "miss_fold", M, J, state(s, M, J, a)[0], s["g"])
        X = longer(solution(1, (M - 2) // 3, J, a)[0]["parts"], 3, M)
        s = walk(turned(X, 0, 3), A, polar(3), M, J, a, 4)[-1]
        s = newton(np.vstack([s["parts"], np.eye(M + 1)[0] * (w - s["x"][0])]), higher, np.arange(2, M + 1), M, J, a, 4, most=3.0, it=30)
        Y, Z = state(s, M, J, a)
        row("second", "miss_fold", M, J, Y, s["g"])
        for M2, J2 in ((17, 44), (29, 60), (35, 60), (41, 60)):
            b = scale(3.82213590495805, J2)
            Y, Z = (lc.fit(lc.revar(F, a, b, J2) if J2 != J else F, M2, J2) for F in (Y, Z))
            R = held(w, A, Y, Z, M2, J2, b, d)
            if R is None:
                print(f"no solution with M {M2}, J {J2}")
                return 1
            (Y, Z, g), a, J = R, b, J2
            row("second", "ladder", M2, J2, Y, g)
    return 0


def fit(files):
    for name in files:
        R = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(name))]
        n, m, M, J = (int(R[0][k]) for k in ("solution", "m", "M", "J"))
        A, ph, y = np.array([(r["A"], np.radians(r["phase"]), r["omega"] / r["omega_apex"] - 1) for r in R]).T
        g = np.hypot([r["g_over_LA_re"] for r in R], [r["g_over_LA_im"] for r in R])
        A1 = float(next(r for r in csv.DictReader(open(f"{HERE}/data/ladder_law_solutions.csv")) if r["solution"] == str(n))["A"])
        k = (A < 0.16 * A1) & (A > 0.01)
        T = np.stack([A**2, A**m * np.cos(ph), A**m * np.sin(ph), A**4, A ** (m + 2) * np.cos(ph), A ** (m + 2) * np.sin(ph)], 1)
        U = (T / A[:, None] ** 2)[k]
        size = np.abs(U).max(0)
        q = np.linalg.lstsq(U / size, (y / A**2)[k], rcond=None)[0] / size
        rest = ((T @ q - y) / A**2)[k]
        print(f"solution {n}, m {m}, M {M}, J {J}: c {-q[0]:.5f}, d {np.hypot(q[1], q[2]):.5f}, c A_n^2 {-q[0] * A1**2:.4f}, d A_n^m {np.hypot(q[1], q[2]) * A1**m:.4f}, phase0 {np.degrees(np.arctan2(q[2], q[1])):.0f} deg, largest rest {np.abs(rest).max():.1e} of A^2, condition number of the fit {np.linalg.cond(U / size):.0f};  |g/(L A)| {g[A < 0.1].max():.2e} at small A, {g.min():.2e} at least up to A {A.max() / A1:.2f} A_n")


def turns(files):
    plant = float(OPT.get("plant", 0))
    for name in files:
        P = {}
        for r in csv.DictReader(open(name)):
            P.setdefault(float(r["phase"]), []).append([float(r[k]) for k in ("A", "g_over_LA_re", "g_over_LA_im", "omega")])
        P = {k: np.array(v).T for k, v in sorted(P.items())}
        print(f"{os.path.basename(name)}, {len(P)} phases")
        for A in np.arange(0.1, min(v[0][-1] for v in P.values()) + 1e-9, 0.1):
            z = np.array([np.interp(A, v[0], v[1]) + 1j * np.interp(A, v[0], v[2]) for v in P.values()])
            if plant:
                z = z * (A * np.exp(1j * np.radians(list(P))) - plant * np.exp(1j))
            t = np.angle(np.roll(z, -1) / z)
            w = [np.interp(A, v[0], v[3]) for v in P.values()]
            print(f"  A {A:.1f}: turns {t.sum() / 2 / np.pi:+.2f}, largest step {np.abs(t).max():.2f}, |g/(L A)| {np.abs(z).min():.1e} to {np.abs(z).max():.1e}, omega {min(w):.4f} to {max(w):.4f}")


def powers():
    """a_nu(e^(i t) a_1) = e^(i nu t) a_nu(a_1) makes the first term of a_nu a multiple of A^nu"""
    bad = 0
    for w in (2.8, 4.2, 5.5):
        a = scale(w, J0)
        P = [newton(first(w, A, M0, J0, a)["parts"], higher, np.arange(2, M0 + 1), M0, J0, a, 5, fine=1e-16)["x"] for A in (0.05, 0.1)]
        e = [np.log2(np.hypot(*P[1][i : i + 2]) / np.hypot(*P[0][i : i + 2])) for i in range(2, M0 + 1, 2)]
        bad += any(abs(v - 3 - 2 * i) > 0.05 for i, v in enumerate(e))
        print(f"omega {w}: a_3 to a_{M0} go like A to the power " + ", ".join(f"{v:.3f}" for v in e))
    L = [abs(linear(w, M0, J0, scale(w, J0))) for w in np.arange(1.0, 7.01, 0.05)]
    print(f"L_nu is not 0: |L_nu| at least {np.min(L):.1e} for omega 1 to 7, nu 1 to {M0}")
    return bad


class Arc:
    """the held equations of conv_v.py at a fixed omega, followed in arc length of the center (A, a_3, ...)"""

    def __init__(s, w, M, J, a):
        s.M, s.J, s.a, s.cv = M, J, a, ConvV(M, J, a, 0.0)
        s.last = 2 * (2 * J + 1) * s.cv.K
        s.rows = np.array([i for i in range(s.cv.n) if i not in (s.last, s.last + 1)])
        s.cols = np.array([0] + list(range(2, s.cv.n)))

    def equations(s, x):
        return s.cv.res(x, True)

    def jac(s, x):
        f, D = s.equations(x)
        return f[s.rows], D[np.ix_(s.rows, s.cols)]

    def tangent(s, D, t0):
        r = np.zeros(len(s.cols))
        r[-1] = 1
        t = np.linalg.solve(np.vstack([D, t0]), r)
        return t / np.linalg.norm(t[: s.M])

    def settle(s, x):
        """at a fixed A"""
        for _ in range(40):
            f, D = s.jac(x)
            d = np.linalg.solve(D[:, 1:], -f)
            m = np.abs(d[: s.M]).max()
            x[s.cols[1:]] += d * min(1, 0.3 / m)
            if m < 1e-10:
                return x
        return None

    def follow(s, x, stop, n=600, ds=0.02, most=0.1):
        near = np.arange(len(s.cols)) < s.M
        t = s.tangent(s.jac(x)[1], np.arange(len(s.cols)) == 0)
        out = [(x, t[0])]
        while len(out) < n and not stop(x) and ds > 1e-6:
            y = x.copy()
            y[s.cols] += ds * t
            y0 = y.copy()
            for i in range(8):
                f, D = s.jac(y)
                d = np.linalg.solve(np.vstack([D, t * near]), np.append(-f, -(t * near) @ (y - y0)[s.cols]))
                y[s.cols] += d
                e = np.abs(d[: s.M]).max()
                if not e < 1 or e < 1e-9:
                    break
            if e < 1e-9:
                u = s.tangent(s.jac(y)[1], t * near)
                if (u * near) @ t > 0.9:
                    x, t = y, u
                    out.append((x, t[0]))
                    ds = min(most, 1.5 * ds) if i < 3 else ds
                    continue
            ds /= 2
        return out


def run_arc(w, A0):
    with tempfile.TemporaryDirectory() as d:
        Y, Z, g, a = list(climb(w, [A0], M0, J0, d))[-1][1]
    s = Arc(w, M0, J0, a)
    out = s.follow(s.cv.pack(Y, Z, w), lambda x: x[0] > 9 or x[0] < 0.1, n=int(OPT.get("points", 60)))
    A, t = np.array([(x[0], t) for x, t in out]).T
    k = [i for i in range(len(t) - 1) if t[i] * t[i + 1] < 0]
    print(f"omega {w}, M {M0}, J {J0}: {len(A)} points from A {A[0]:.3f} to {A[-1]:.3f}, lowest A {A.min():.3f}; turns at A = {[round(float(max(A[i], A[i + 1]) if t[i] > 0 else min(A[i], A[i + 1])), 4) for i in k]}")


class Synthetic(Arc):
    """the real part t of F_3/L_3 no longer has to be 0 but solves
    fold:   t - b t^2 = A/(4 b A_f), two roots that meet at A = A_f;
    apart:  t ((t - 0.3)^2 + (omega - 4.5)^2 + (A - 1)^2 - 0.04) = 0, two more roots inside a disc, on a closed branch;
    shift:  t = q, to reach a root of `apart`"""

    kind, b, Af, q = "fold", 0.5, 2.5, 0.0

    def equations(s, x):
        f, D = s.cv.res(x, True)
        A, w, i = x[0], x[-1], s.last + 2
        k = s.a * (2 * (s.J + 1) + 3j * w) / (2 * (s.J + 1) * linear(w, s.M, s.J, s.a)[1])  # the last row of harmonic 3 as F_3/L_3
        z, dz = k * (f[i] + 1j * f[i + 1]), k * (D[i] + 1j * D[i + 1])  # omega is fixed here, its column is not used
        t, dt = z.real, dz.real
        if s.kind == "fold":
            E, dE = t - s.b * t * t - A / (4 * s.b * s.Af), (1 - 2 * s.b * t) * dt
            dE[0] -= 1 / (4 * s.b * s.Af)
        elif s.kind == "apart":
            q = (t - 0.3) ** 2 + (w - 4.5) ** 2 + (A - 1) ** 2 - 0.04
            E, dE = t * q, (q + 2 * t * (t - 0.3)) * dt
            dE[0] += 2 * t * (A - 1)
        else:
            E, dE = t - s.q, dt
        f[i], f[i + 1], D[i], D[i + 1], s.t = E, z.imag, dE, dz.imag, t
        return f, D


def synthetic():
    w, M, J, bad = 4.5, 9, 30, 0
    a = scale(w, J)
    Y, Z = state(first(w, 0.1, M, J, a), M, J, a)
    for kind in ("fold", "apart"):
        s = Synthetic(w, M, J, a)
        s.kind = kind
        out = s.follow(s.settle(s.cv.pack(Y, Z, w)), lambda x: not 0.05 < x[0] < 5)
        A, t = np.array([x[0] for x, _ in out]), []
        for x, _ in out:
            s.jac(x)
            t.append(s.t)
        top, folds = A.max(), sum(p[1] * q[1] < 0 for p, q in zip(out, out[1:]))
        at = [float(round((t[j] + t[j + 1]) / 2, 2)) for j in range(len(A) - 1) if (A[j] - 2) * (A[j + 1] - 2) < 0]
        print(f"synthetic {kind}: followed from A 0.1, largest A {top:.5f}, {folds} turns in A, t = {at} at A = 2")
        if kind == "fold":
            bad += not (abs(top - s.Af) < 1e-3 and max(at) > 1)
            continue
        bad += folds > 0
        x = out[int(np.argmin(abs(A - 1)))][0].copy()
        x[0], s.kind = 1.0, "shift"
        for q in np.linspace(0.01, 0.1, 10):
            s.q = q
            x = s.settle(x)
        s.kind = "apart"
        x = s.settle(x)
        s.jac(x)
        bad += abs(s.t - 0.1) > 1e-6
        print(f"  yet at A = 1 these equations have the solution t = {s.t:.6f} too: the walk from A = 0 does not see a closed branch")
    return bad


def check():
    bad, mut = 0, OPT.get("mutate")
    w, A, M, J = 4.2, 3.0, 13, 44
    a = scale(w, J)
    s = walk(np.concatenate([[w, 0], np.zeros(M - 1)]), A, higher, M, J, a)[-1]
    X = [np.insert(p, 2, 0) for p in s["parts"]]
    f, D = evaluate(X, M, J, a, 5)
    if mut == "sign":
        D[:, 0] *= -1
    f8 = evaluate(X, M, J, a, 8)[0]
    scale_f = np.abs(f).max()
    for i in (0, 1, 3, 8, 14):
        h = 1e-7 * abs(linear(w, M, J, a)[0] / linear(w, M, J, a)[max(0, (i - 1) // 2)])
        e = [evaluate(X + [k * h * (np.arange(M + 2) == i)], M, J, a, 5, False)[0] for k in (1, -1)]
        d = (e[0] - e[1]) / 2 / h
        r = np.abs(d - D[:, i]).max() / np.abs(D[:, i]).max()
        bad += r > 1e-4
        print(f"derivative {i} against differences: {r:.1e}")
    with tempfile.TemporaryDirectory() as folder:
        Y, Z = state(s, M, J, a)
        R = held(w, A, Y, Z, M, J, a, folder)
    g = s["g"].conjugate() if mut == "conj" else s["g"]
    bad += abs(R[2] / g - 1) > 1e-9
    print(f"g {g:.10g}, ladder/ gives {abs(R[2] / g - 1):.1e} of it less or more; 5 and 8 limbs differ by {np.abs(f - f8).max() / scale_f:.1e}")
    cv = ConvV(M, J, a, 0.0)
    if mut == "rows":
        Y = Y.copy()
        Y[0, 1] *= 1 + 1e-6
    r = cv.res(cv.pack(Y, Z, w))
    last = 2 * (2 * J + 1) * cv.K
    r = np.abs(np.delete(r, [last, last + 1, cv.n])).max() / np.abs(Y).max()
    bad += r > 1e-10
    print(f"conv_v.py's residual of the state, without the row of g: {r:.1e} of the largest coefficient")
    return bad


if __name__ == "__main__":
    do, rest = (ARGS[0], ARGS[1:]) if ARGS else ("", [])
    if do == "map":
        run_map(rest[0])
    elif do == "grid":
        run_grid(*map(float, rest[:5]), rest[5])
    elif do == "tongue":
        run_tongue(int(rest[0]), int(rest[1]), int(rest[2]), float(rest[3]), rest[4])
    elif do == "orders":
        run_orders(rest[0])
    elif do == "second":
        sys.exit(run_second(rest[0]))
    elif do == "fit":
        fit(rest)
    elif do == "arc":
        run_arc(float(rest[0]), float(rest[1]))
    elif do == "turns":
        turns(rest)
    elif do in ("powers", "synthetic", "check"):
        n = globals()[do]()
        print("FAIL" if n else "ok")
        sys.exit(bool(n))
    else:
        sys.exit(__doc__)
