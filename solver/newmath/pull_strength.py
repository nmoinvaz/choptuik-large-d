#!/usr/bin/env python3
"""pull_strength.py: the slope at D = infinity of the square S of the swing of the first pair of growth rates against z = k/(D - 2) (notes/PULL_STRENGTH.md, #1326).

S = (Im L)^2, dS/dz = 2 Im L0 Im a1 / k with a1 = dL/de, e = 1/(D - 2) = z/k.  a1 is that of dot_slope.py, a1 = - <psi, A' v> / <psi, v>, split by the term of the equations
that carries e (each with the background's own change that the term causes):
    dw    e (1 + 2 delta) Z in W                uez   e u E Z in W              pz    e u Z^2 in Q
    e2    2 e1 (1 + delta) E in the E equation  e3    e1 u E (Q/2 - E) in the E equation
and each term into its explicit part (A at the fixed D = infinity solution) and its background part (x1 = dx/de).  The operator of the modes is applied to v by the recursion
in the powers of v (no matrix), so the terms can be switched one at a time; the matrix is dot_slope.py's, for v and psi.  float64 only.

    pull_strength.py slope STATE... [--J= --M=] [--csv=FILE]        a1 of the first pair and its terms, one row per state and term; pull_strength_terms.csv is written by
                                                                    `pull_strength.py slope STATEDIR/n2.txt ... --J=80 --M=21 --csv=pull_strength_terms.csv`
    pull_strength.py check STATE [--J= --M=] [--mutate=drop|recur|psi]   the recursion against dot_slope.py's matrix, the terms' sum against F_e and against a1; exit 1 when one fails
    pull_strength.py switch SOL D STATE --reaction=DIR [--switch=none|lop_off|lop_dw --start=solved|test|RATE --J= --M= --csv= --mutate=sign]
                                                                    the first pair at finite D with mode_reaction.py's terms switched off; DIR is a checkout of wip/i1326-reaction,
                                                                    STATE a finite-D state (I1326-ninth-mm5/newton/nodes of choptuik-large-d-raw)
    pull_strength.py waves STATE... [--csv=FILE] [--mutate=wave]    waves per echo outward from the center; pull_strength_waves.csv is written by
                                                                    `pull_strength.py waves STATEDIR/n2.txt ... --csv=pull_strength_waves.csv`
    pull_strength.py table                                          pull_strength.csv, one row per state from the largest block in pull_strength_terms.csv
    pull_strength.py limit [--mutate=plant]                          pull_strength_limit.csv, the constant at z = 0 by fits and from the limit curve; exit 1 when the planted check fails
    pull_strength.py scaling [--mutate=power]                       the large-omega form of the equations, checked symbolically
    pull_strength.py collect CSV...                                 pull_strength_switch.csv from the CSVs of `switch` runs (--csv)
    pull_strength.py curve [--mutate=other]                         pull_strength_curve.csv, pull_strength_curve_fits.csv, pull_strength_curve_meet.csv: S/S(infinity)
                                                                    against (omega/omega_inf)^2 at the solved runs; exit 1 when it is not one curve
STATE of slope, waves and check is nK.txt at D = infinity (I1326-slopeproof-sprite/states of the raw-data repository choptuik-large-d-raw2; I1326-law-mm5/law_states.tar.xz of choptuik-large-d-raw)."""
import csv
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv = sys.argv
sys.argv = sys.argv[:1]
import dot_slope as D  # noqa: E402

sys.argv = _argv
STEP = 0.0625
SQ_BAR = 0.003                                                # sq with every term on against the solved one
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPT.get("mutate", "")
D.MUT = ""                                                    # dot_slope.py reads the same command line
TERMS = ("dw", "uez", "pz", "e2", "e3")
H = 1e-4                                                      # step in e, and along x1
say = D.say


class Field:
    """the linear operator of the modes and the residual of the background at one (x, e), with a weight on each term that carries e"""

    def __init__(f, b, x, e, on):
        J, M, a = b.J, b.M, b.a
        L = f.L = M + 1
        f.J, f.M, f.a, f.w, f.b = J, M, a, float(x[-1]), b
        e1 = e / (1 - e)
        f.ew, f.eu, f.ez = (e * on.get(t, 0) for t in ("dw", "uez", "pz"))
        f.e2, f.e3 = (e1 * on.get(t, 0) for t in ("e2", "e3"))
        N = 2 * L + 1
        K = (M + 1) // 2
        c = x[:-1].reshape(2, J + 1, K, 2)
        c = c[..., 0] + 1j * c[..., 1]
        Y, Z = (np.zeros((J + 2, N), complex) for _ in range(2))
        for i in range(K):
            m = 2 * i + 1
            for A, part in ((Y, 0), (Z, 1)):
                A[:J + 1, L + m] = c[part, :, i]
                A[:J + 1, L - m] = np.conj(c[part, :, i])
        f.Y, f.Z = Y[:J + 1], Z[:J + 1]
        d = np.arange(-L, L + 1)[:, None] - np.arange(-L, L + 1)[None, :]
        f.ok, f.idx = np.abs(d) <= L, np.clip(d + L, 0, 2 * L)
        f.odd = np.abs(np.arange(-L, L + 1)) % 2 == 1
        f.odd &= np.abs(np.arange(-L, L + 1)) <= M
        f.background()

    def toep(f, F):
        """T[d, mu_out, mu_in] = F_d(mu_out - mu_in)"""
        return np.where(f.ok, F[:, f.idx], 0)

    @staticmethod
    def conv(T, g, k, l0=0):
        """sum over l0 <= d <= k of F_d g_(k - d); g may have trailing columns"""
        return np.tensordot(T[l0:k + 1], g[:k - l0 + 1][::-1], axes=([0, 2], [0, 1]))

    def background(f):
        J, a, L = f.J, f.a, f.L
        N = 2 * L + 1
        Y, Z = f.Y, f.Z
        TY, TZ = f.toep(Y), f.toep(Z)
        uZZ = np.zeros((J + 1, N), complex)
        acc = np.zeros(N, complex)
        for k in range(J + 1):
            uZZ[k] = a * acc
            acc = acc + f.conv(TZ, Z, k)
        E, X, c, uE, Q2 = (np.zeros((J + 1, N), complex) for _ in range(5))
        c[0, L] = 1
        cum = np.zeros(N, complex)
        TuE, Tc = np.zeros((J + 1, N, N), complex), np.zeros((J + 1, N, N), complex)
        Tc[0] = f.toep(c[:1])[0]
        for k in range(J + 1):
            q = (f.conv(TY, Y, k) + f.ez * uZZ[k]) / 2
            uE[k] = a * cum
            TuE[k] = f.toep(uE[k:k + 1])[0]
            h = q.copy()
            if k:
                h = h + f.e3 * f.conv(TuE, X, k, 1) + 2 * f.e2 * (k - 1) * E[k - 1]
            E[k] = h / (1 + 2 * f.e2 * (1 + k))
            X[k] = q - E[k]
            Q2[k] = q
            cum = cum + E[k]
            if k < J:
                g = a * f.conv(Tc, E, k) / 2 + 2 * k * c[k]
                if k > 1:
                    g = g - (k - 1) * c[k - 1]
                c[k + 1] = g / (k + 1)
                Tc[k + 1] = f.toep(c[k + 1:k + 2])[0]
        TE = f.toep(E)
        W, B = np.zeros((J + 1, N), complex), np.zeros((J + 1, N), complex)
        for k in range(J + 1):
            z = Z[k] * (1 + f.ew * (1 + 2 * k))
            if k:
                z = z - 2 * k * f.ew * Z[k - 1] + 2 * f.ew * Z[k - 1]
                z = z + f.eu * f.conv(TuE, Z, k, 1)
            W[k] = z
            v = f.conv(TE, Y, k) - 4 * k / a * Y[k]
            if k < J:
                v = v + 2 * (k + 1) / a * Y[k + 1]
            if k > 1:
                v = v + 2 * (k - 1) / a * Y[k - 1]
            B[k] = v
        f.E, f.c, f.uE, f.W, f.B, f.G = E, c, uE, W, B, Q2 - 2 * E
        f.TY, f.TZ, f.TE, f.Tc, f.TuE, f.TG = TY, TZ, TE, Tc, TuE, f.toep(f.G)
        f.TW, f.TB = f.toep(W), f.toep(B)

    def residual(f):
        """conv_v.ConvV.res: the two evolution equations divided by their diagonal, and the phase row (0 here)"""
        J, L = f.J, f.L
        mu = np.arange(-L, L + 1)
        pos = np.where(f.odd & (mu > 0))[0]
        R = np.zeros((2, J + 1, len(pos)), complex)
        for k in range(J + 1):
            for part, (A, F) in enumerate(((f.Y, f.W), (f.Z, f.B))):
                la = part + 1 + 2 * k + 1j * mu[pos] * f.w
                v = la * A[k, pos] - f.conv(f.Tc, F, k)[pos]
                if k:
                    v = v - 2 * (k - 1) * A[k - 1, pos]
                R[part, k] = v / la
        out = np.empty(f.b.cv(0.0).n + 1)
        h = R.ravel()
        out[:-1:2], out[1:-1:2], out[-1] = h.real, h.imag, 0.0
        return out

    def act(f, y, z):
        """A (y, z) for y, z of shape (J + 1, M + 1): powers, odd harmonics -M..M"""
        J, a, L = f.J, f.a, f.L
        N = 2 * L + 1
        mu = np.arange(-L, L + 1)
        o = np.where(f.odd)[0]
        ev = (mu % 2 == 0)
        yy, zz = np.zeros((J + 1, N), complex), np.zeros((J + 1, N), complex)
        yy[:, o], zz[:, o] = y, z
        ks = np.arange(J + 1)
        uz = np.zeros((J + 1, N), complex)
        uz[1:] = a * np.cumsum(zz, 0)[:-1]
        q = np.zeros((J + 1, N), complex)                     # variation of Q/2
        for k in range(J + 1):
            q[k] = (f.conv(f.TY, yy, k) + f.ez * f.conv(f.TZ, uz, k)) * ev
        eps, gam = np.zeros((J + 1, N), complex), np.zeros((J + 1, N), complex)
        Geps = np.zeros((J + 1, N), complex)
        cum = np.zeros(N, complex)
        for k in range(J + 1):
            h = q[k] + f.e3 * f.conv(f.TuE, q, k) * ev
            if k:
                h = h + 2 * f.e2 * (k - 1) * eps[k - 1] + f.e3 * a * cum
            eps[k] = h / (1 + 2 * f.e2 * (1 + k))
            Geps[k] = f.conv(f.TG, eps, k) * ev                # (G eps)_k enters from k + 1 on: u (G eps)
            cum = cum + Geps[k]
        Tc = f.Tc
        for k in range(J):
            g = a * (f.conv(f.TE, gam, k) + f.conv(Tc, eps, k)) * ev / 2 + 2 * k * gam[k]
            if k > 1:
                g = g - (k - 1) * gam[k - 1]
            gam[k + 1] = g / (k + 1)
        ueps = np.zeros((J + 1, N), complex)
        ueps[1:] = a * np.cumsum(eps, 0)[:-1]
        uEz = np.zeros((J + 1, N), complex)
        for k in range(J + 1):
            uEz[k] = f.conv(f.TuE, zz, k)
        dW = zz * (1 + f.ew * (1 + 2 * ks))[:, None]
        dW[1:] += f.ew * (-2 * ks[1:] + 2)[:, None] * zz[:-1]
        dW += f.eu * uEz
        for k in range(J + 1):
            dW[k] += f.eu * f.conv(f.TZ, ueps, k)
        dB = np.zeros((J + 1, N), complex)
        for k in range(J + 1):
            v = -4 * k / a * yy[k]
            if k < J:
                v = v + 2 * (k + 1) / a * yy[k + 1]
            if k > 1:
                v = v + 2 * (k - 1) / a * yy[k - 1]
            dB[k] = v + f.conv(f.TE, yy, k) + f.conv(f.TY, eps, k)
        outs = []
        for p, (vec, dF, TF) in enumerate(((yy, dW, f.TW), (zz, dB, f.TB))):
            d = (p + 1 + 2 * ks)[:, None] + 1j * mu * f.w
            out = d * vec
            out[1:] -= 2 * (ks[1:] - 1)[:, None] * vec[:-1]
            for k in range(J + 1):
                out[k] -= f.conv(f.Tc, dF, k) + f.conv(TF, gam, k)
            outs.append(out[:, o])
        return outs

    def apply(f, v):
        n = (f.J + 1) * (f.M + 1)
        y, z = f.act(v[:n].reshape(f.J + 1, -1), v[n:].reshape(f.J + 1, -1))
        return np.concatenate([y.ravel(), z.ravel()])


def diff1(fun, h=H):
    return (8 * (fun(h) - fun(-h)) - (fun(2 * h) - fun(-2 * h))) / (12 * h)


def names():
    return [t for t in TERMS if not (MUT == "drop" and t == "e2")]


class Slope:
    """the first pair of one D = infinity state: v, psi, and per term F_e, x1 and a1"""

    def __init__(s, path, J, M, guess=None):
        t = time.time()
        s.b = b = D.Back(path, J, M)
        A = b.A(0.0, b.x0)
        if guess is None:
            guess = first_guess(b.sol)
        L, v, psi = D.eigen(A, guess)
        if np.linalg.norm(A @ v + L * v) > 1e-8 * abs(L):
            L, v, psi = D.eigen(A, L)
        if MUT == "psi":
            psi = v.copy()
        s.L, s.v, s.psi = L, v, psi
        s.res = float(np.linalg.norm(A @ v + L * v))
        s.den = np.vdot(psi, v)
        s.A = A
        s.t_eigen = time.time() - t
        _, Jm = b.cv(0.0).res(b.x0, True)
        cols, Fe = [], {}
        for name in names():
            Fe[name] = diff1(lambda e: Field(b, b.x0, e, {name: 1}).residual())
            cols.append(Fe[name])
        sol = np.linalg.solve(Jm, -np.array(cols).T)
        s.Fe = Fe
        s.x1 = {name: sol[:, i] for i, name in enumerate(names())}
        s.terms = {}
        for name in names():
            explicit = diff1(lambda e: Field(b, b.x0, e, {name: 1}).apply(v))
            back = diff1(lambda h: Field(b, b.x0 + h * s.x1[name], 0.0, {}).apply(v))
            s.terms[name] = (-np.vdot(psi, explicit) / s.den, -np.vdot(psi, back) / s.den, s.x1[name][-1])
        s.a1 = sum(u + w for u, w, _ in s.terms.values())


def table_rows_known():
    """the rows of the first pair in dot_slope.csv (block B) and dot_slope_blind_slopes.csv (block (100, 25))"""
    out = {}
    for name, keep in (("dot_slope.csv", lambda r: r["block"] == "B"), ("dot_slope_blind_slopes.csv", lambda r: r["J"] == "100")):
        for r in D.read(name):
            if r["m"] == "1" and keep(r):
                out[int(r["solution"])] = (name, r)
    return out


def first_guess(k):
    """the stored rate of the first pair, or 2 + 0.6/k + (1 + 0.6/k) i for solutions 9 and up"""
    known = table_rows_known()
    if k in known:
        return complex(float(known[k][1]["L0_re"]), float(known[k][1]["L0_im"]))
    return complex(2 + 0.6 / k, 1 + 0.6 / k)


def slope_rows(path, J, M):
    s = Slope(path, J, M)
    b = s.b
    rows = []
    for name, (u, w, w1) in s.terms.items():
        rows.append([b.sol, b.J, b.M, f"{b.a!r}", f"{b.omega:.10f}", f"{s.L.real:.9f}", f"{s.L.imag:.9f}", name, f"{u.real:.6f}", f"{u.imag:.6f}", f"{w.real:.6f}", f"{w.imag:.6f}",
                     f"{w1:.6f}", f"{s.res:.1e}", b.sha])
    a = s.a1
    u = sum(v[0] for v in s.terms.values())
    w = sum(v[1] for v in s.terms.values())
    rows.append([b.sol, b.J, b.M, f"{b.a!r}", f"{b.omega:.10f}", f"{s.L.real:.9f}", f"{s.L.imag:.9f}", "all", f"{u.real:.6f}", f"{u.imag:.6f}", f"{w.real:.6f}", f"{w.imag:.6f}",
                 f"{sum(v[2] for v in s.terms.values()):.6f}", f"{s.res:.1e}", b.sha])
    say(f"solution {b.sol} (J {b.J} M {b.M}): L {s.L.real:.8f} {s.L.imag:+.8f}i  a1 {a.real:+.5f} {a.imag:+.5f}i  dS/dz {2 * s.L.imag * a.imag / b.sol:+.4f}  [eigen {s.t_eigen:.0f} s, residual {s.res:.0e}]")
    for name, (u, w, _) in s.terms.items():
        say(f"    {name:4s} explicit {u.imag:+10.4f}  background {w.imag:+10.4f}  sum {u.imag + w.imag:+10.4f} (Im a1)")
    return rows


HEAD = ["solution", "J", "M", "a", "omega0", "L0_re", "L0_im", "term", "explicit_re", "explicit_im", "background_re", "background_im", "omega1_of_term", "eig_residual", "state_sha256_16"]


def run_slope():
    old = []
    out = OPT.get("csv")
    if out and os.path.exists(out):
        with open(out, newline="") as h:
            old = list(csv.reader(h))[1:]
    for path in ARGS[1:]:
        t = time.time()
        J, M = int(OPT.get("J", 80)), int(OPT.get("M", 21))
        rows = slope_rows(path, J, M)
        key = {(str(r[0]), str(r[1]), str(r[2]), str(r[7])) for r in rows}
        old = [r for r in old if (r[0], r[1], r[2], r[7]) not in key] + [[str(v) for v in r] for r in rows]
        if out:
            with open(out, "w", newline="") as h:
                w = csv.writer(h, lineterminator="\n")
                w.writerow(HEAD)
                w.writerows(sorted(old, key=lambda r: (int(r[0]), int(r[2]), int(r[1]))))
        say(f"  [{time.time() - t:.0f} s]")


ONLY = {"none": "", "lop_off": "lop", "lop_dw": "pz,f1,ze"}           # the names of mode_reaction.py's terms that are switched off


def reaction():
    """mode_reaction.py of branch wip/i1326-reaction, from the checkout or extract given by --reaction=DIR"""
    sys.path.insert(0, os.path.join(os.path.abspath(OPT["reaction"]), "solver", "newmath"))
    argv, sys.argv = sys.argv, sys.argv[:1]
    import mode_reaction
    sys.argv = argv
    return mode_reaction


def chord_root(rx, z, scale, tol=1e-7, it=14, h=1e-5):
    """mode_reaction.py's inverse iteration with N' formed once, at the start, and at least three steps"""
    import scipy.linalg as sl
    N = rx.parts(z, scale)["N"]
    d = (rx.parts(z + h, scale)["N"] - rx.parts(z - h, scale)["N"]) / (2 * h)
    x = np.random.default_rng(0).standard_normal(N.shape[0]) + 0j
    x /= np.linalg.norm(x)
    for k in range(1, it + 1):
        y = sl.lu_solve(sl.lu_factor(N, check_finite=False), d @ x, check_finite=False)
        step = -np.vdot(x, x) / np.vdot(x, y)
        z, x = z + step, y / np.linalg.norm(y)
        if (k >= 3 and abs(step) < tol) or k == it:          # the first steps, from a random x, can be tiny far from a root
            break
        N = rx.parts(z, scale)["N"]
    return z, k, abs(step)


SHEAD = ["solution", "D", "J", "M", "s", "switch", "mutate", "start", "scale", "rate_Re", "rate_Im", "sq", "solved_sq", "iterations", "last_step", "off_prediction"]


def solved_sq(R, sol, Dstr):
    r = [r for r in D.read("chain_finite_pairs.csv") if int(r["solution"]) == sol and abs(float(r["D"]) - float(Dstr)) < 1e-9]
    r = min(r, key=lambda r: float(r["known_modes_off_by"]))
    return float(r["sq"]), complex(float(r["L1_Re"]) - 2, abs(float(r["L1_Im"])))


def switch():
    """the first pair of one finite-D state with the switches of mode_reaction.py: followed in the scale of the reaction from the test field (--start=test), or found at
    scale 1 from the solved value (--start=solved)"""
    R = reaction()
    sol, Dstr, path = int(ARGS[1]), ARGS[2], ARGS[3]
    J, M = int(OPT.get("J", 60)), int(OPT.get("M", 17))
    name, start = OPT.get("switch", "none"), OPT.get("start", "solved")
    R.OFF, R.MUT = set(ONLY[name].split(",")), MUT or None
    rx = R.RX(path, J, M, D=Dstr)
    want, z_solved = solved_sq(R, sol, Dstr)
    out = OPT.get("csv", os.devnull)
    new = out == os.devnull or not os.path.exists(out)
    steps = [1.0] if start != "test" else [i * STEP for i in range(int(round(1 / STEP)) + 1)]
    seen, bad = [], 0
    with open(out, "a", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        if new:
            w.writerow(SHEAD)
        for sc in steps:
            t = time.time()
            if start == "solved":
                guess = z_solved
            elif start != "test":
                guess = complex(start) - 2                         # --start=2.17+0.16j, a rate from a smaller block
            elif not seen:
                guess = R.stack_start(sol, float(Dstr))[0]
            else:
                guess = seen[-1] if len(seen) < 2 else 2 * seen[-1] - seen[-2]
            z, its, last = chord_root(rx, guess, sc)
            seen.append(z)
            sq = z.imag ** 2                                       # a real root has no sq here: its partner is not searched for
            w.writerow([sol, Dstr, J, M, rx.s, name, MUT, start, sc, f"{z.real + 2:.9f}", f"{z.imag:.9f}", f"{sq:.6f}", f"{want:.6f}", its, f"{last:.1e}", f"{abs(z - guess):.2e}"])
            fh.flush()
            say(f"solution {sol} D {Dstr} J {J} M {M} {name} scale {sc:.4f}: rate {z.real + 2:.7f} {z.imag:+.7f}i sq {sq:.6f} (solved {want:.6f}); {its} iterations, last {last:.0e}, "
                f"{abs(z - guess):.1e} off the prediction [{time.time() - t:.0f} s]")
    if name == "none":
        bad = abs(sq - want) > SQ_BAR
        say(f"  [{'FAIL' if bad else 'ok'}] with every term on, sq at scale 1 is the solved one within {SQ_BAR}: off by {abs(sq - want):.1e}")
    return int(bad)


SWHEAD = SHEAD


def collect():
    """pull_strength_switch.csv from the CSVs of `switch` runs.  Left out: roots accepted before the third step or not converged, mutated runs, and solution 4 at J 60, which
    is too short for it"""
    rows = {}
    for path in ARGS[1:]:
        with open(path, newline="") as h:
            for r in csv.DictReader(h):
                if r["mutate"] or int(r["iterations"]) < 3 or float(r["last_step"]) > 1e-5 or (int(r["solution"]) == 4 and int(r["J"]) < 80):
                    continue
                rows[int(r["solution"]), float(r["D"]), r["switch"], int(r["J"]), int(r["M"]), r["start"], float(r["scale"])] = [r[k] for k in SWHEAD]
    write_here("pull_strength_switch.csv", SWHEAD, [rows[k] for k in sorted(rows)])
    say(f"  {len(rows)} rows")


THEAD = ["solution", "J", "M", "omega", "count_J", "inv_omega2", "L0_re", "L0_im", "a1_im", "dS_dz", "dw", "uez_pz", "e2", "e3", "alpha", "dln_omega2_de", "R", "block_change"]


def read_here(name):
    with open(os.path.join(HERE, name), newline="") as h:
        return list(csv.DictReader(h))


def write_here(name, head, rows):
    with open(os.path.join(HERE, name), "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


SHORT = {(14, 120, 29)}                                       # 17 powers short of the state's 137: dS/dz -20.62 there, -18.90 at (137, 25)


def chain_pairs(dln):
    """R of every pair of dot_slope.csv, numbered by Re L.  A rate is known up to 2 i omega and conjugation: where Im L falls along the chain, the stored root is the mirror
    image 2 omega - Im L of the pair, and R is taken for the pair itself (d(2 omega)/de = omega dln omega^2/de)."""
    out = []
    stored = [r for r in read_here("dot_slope.csv") if r["block"] == "B" and int(r["m"]) >= 1]
    for k in sorted({int(r["solution"]) for r in stored}):
        top = 0.0
        for n, r in enumerate(sorted((r for r in stored if int(r["solution"]) == k), key=lambda r: float(r["L0_re"])), 1):
            im, a1, omega = float(r["L0_im"]), float(r["a1_im"]), float(r["omega0"])
            folded = im < top
            if folded:
                im, a1 = 2 * omega - im, omega * dln[k] - a1
            top = im
            out.append([k, n, r["L0_re"], r["L0_im"], r["a1_im"], int(folded), f"{a1 / (im * dln[k]):.5f}"])
    return out


def table():
    """pull_strength_dots.csv too, R of the higher pairs; one row per state from the largest block of pull_strength_terms.csv: dS/dz, the terms, alpha = -Im a1 / J with J of cone_law_J.csv, R = Im a1 / (Im L0 2 omega1/omega);
    block_change is the relative change of Im a1 from the next smaller block"""
    count = {int(r["solution"]): float(r["J"]) for r in read_here("cone_law_J.csv") if r["D"] == "inf"}
    blocks = {}
    for r in read_here("pull_strength_terms.csv"):
        if (int(r["solution"]), int(r["J"]), int(r["M"])) in SHORT:
            continue
        blocks.setdefault(int(r["solution"]), {}).setdefault((int(r["M"]), int(r["J"])), {})[r["term"]] = r
    rows = []
    for k, per in sorted(blocks.items()):
        keys = sorted(per)
        im = {key: float(per[key]["all"]["explicit_im"]) + float(per[key]["all"]["background_im"]) for key in keys}
        best = per[keys[-1]]
        a = im[keys[-1]]
        t = {name: float(best[name]["explicit_im"]) + float(best[name]["background_im"]) for name in TERMS}
        al = best["all"]
        w, L0 = float(al["omega0"]), float(al["L0_im"])
        dln = 2 * float(al["omega1_of_term"]) / w
        change = f"{abs(im[keys[-2]] / a - 1):.1e}" if len(keys) > 1 else ""
        rows.append([k, keys[-1][1], keys[-1][0], f"{w:.8f}", f"{count[k]:.6f}", f"{1 / w ** 2:.8f}", al["L0_re"], al["L0_im"], f"{a:.5f}", f"{2 * L0 * a / k:.5f}", f"{t['dw']:.5f}",
                     f"{t['uez'] + t['pz']:.5f}", f"{t['e2']:.5f}", f"{t['e3']:.5f}", f"{-a / count[k]:.5f}", f"{dln:.5f}", f"{a / (L0 * dln):.5f}", change])
    write_here("pull_strength.csv", THEAD, rows)
    dln = {r[0]: float(r[15]) for r in rows}                   # R of every pair m of solutions 2 to 7, from dot_slope.csv's rates and slopes
    write_here("pull_strength_dots.csv", ["solution", "pair", "L0_re", "L0_im", "a1_im", "folded", "R"], chain_pairs(dln))
    for r in rows:
        say(f"  k {r[0]:2d} (J {r[1]}, M {r[2]}): dS/dz {r[9]:>10}  1/omega^2 {r[5]}  alpha {r[14]}  R {r[16]}  change {r[17]}")


BASES = ((0, 1, 2), (0, 0.5, 1), (0, 1, 1.5), (0, 1, 2, 3), (0, 1.5, 2))       # powers of 1/J in the fits
M_CONVERGED = 29                                                                # M = 25 is off by up to 8e-4 at k = 10


def fit_limit(J, y, ks):
    """the constant term of each fit of y in powers of 1/J, over the states k >= lo for lo = 4, 5, 6, where two points are left over"""
    sys.path.insert(0, os.path.join(HERE, "..", "proof"))
    import la
    out = []
    for powers in BASES:
        for lo in (4, 5, 6):
            sel = [i for i, k in enumerate(ks) if k >= lo]
            if len(sel) < len(powers) + 2:
                continue
            A = np.array([[J[i] ** -p for p in powers] for i in sel])
            b = np.array([y[i] for i in sel])
            x = la.lstsq(A, b, cov=False).x
            out.append((powers, lo, float(x[0]), float(np.abs(A @ x - b).max())))
    return out


def matching_c1():
    """d ln(omega^2/k) / d(k/n) at k/n = 0 on the limit curve of solver/inner_conv/limit_curve.py, by Richardson from nu = omega^2/n = 2e-4 and 1e-4"""
    import math
    sys.path.insert(0, os.path.join(HERE, "..", "inner_conv"))
    argv, sys.argv = sys.argv, sys.argv[:1]
    import limit_curve as LC
    sys.argv = argv

    def c1(nu):
        p = [(x, math.log(nu * f / x)) for f in (0.99, 1.01) for x in (LC.roots(nu * f)[-1][0],)]
        return (p[1][1] - p[0][1]) / (p[1][0] - p[0][0])

    return 2 * c1(1e-4) - c1(2e-4)


def limit():
    """the constant of dS/dz at z = 0 as k grows: from fits of dS/dz itself, from fits of alpha (C = -4 alpha, with Im L0 -> 1 and J/k -> 2) and from R and the limit curve (C = 2 c1 R).
    The planted check runs the same fits on alpha = 3.3 + 1.2/J + 0.8/J^2 with noise 1e-4 at the states' J and must return 3.3 within 0.02.  The basis 1, J^-1/2, 1/J,
    J^-3/2 is left out: that noise alone moves its constant by 0.027."""
    rows = [r for r in read_here("pull_strength.csv") if int(r["M"]) >= M_CONVERGED]
    ks = [int(r["solution"]) for r in rows]
    J = [float(r["count_J"]) for r in rows]
    al = [float(r["alpha"]) for r in rows]
    rng = np.random.default_rng(1)
    plant = [3.3 + 1.2 / j + 0.8 / j ** 2 + 1e-4 * rng.standard_normal() + (1.0 / j ** 0.25 if MUT == "plant" else 0.0) for j in J]
    got = fit_limit(J, plant, ks)
    miss = max(abs(f[2] - 3.3) for f in got)
    ok = miss < 0.02
    say(f"  [{'ok' if ok else 'FAIL'}] planted alpha = 3.3: {len(got)} fits, farthest {miss:.4f} from 3.3 (< 0.02)")
    with np.errstate(all="ignore"):                           # limit_curve.py divides by zero at the ends of its grid
        c1 = matching_c1()
    out = []
    for powers, lo, x, res in fit_limit(J, [float(r["dS_dz"]) for r in rows], ks):
        out.append(["dSdz_fit", " ".join(map(str, powers)), lo, f"{x:.3f}", f"{res:.1e}", f"{x:.3f}"])
    for powers, lo, x, res in fit_limit(J, al, ks):
        out.append(["alpha_fit", " ".join(map(str, powers)), lo, f"{x:.4f}", f"{res:.1e}", f"{-4 * x:.3f}"])
    for powers, lo, x, res in fit_limit(J, [-float(r["dln_omega2_de"]) / float(r["count_J"]) for r in rows], ks):       # to be set beside -c1/2
        out.append(["background_fit", " ".join(map(str, powers)), lo, f"{x:.4f}", f"{res:.1e}", ""])
    R = [float(r["R"]) for r in rows if int(r["solution"]) >= 6]
    for name, v in (("R_min", min(R)), ("R_mean", float(np.mean(R))), ("R_max", max(R))):
        out.append(["limit_curve", name, 6, f"{v:.5f}", "", f"{2 * c1 * v:.3f}"])
    out.append(["limit_curve", "c1", "", f"{c1:.5f}", "", ""])
    write_here("pull_strength_limit.csv", ["estimator", "basis", "from_k", "value", "largest_residual", "C"], out)
    say(f"  c1 = {c1:.5f}; states used: {ks}")
    for est in ("dSdz_fit", "alpha_fit"):
        C = [float(r[5]) for r in out if r[0] == est]
        say(f"  C from {len(C)} fits of {est[:-4]}: {min(C):.3f} to {max(C):.3f}, median {np.median(C):.3f}")
    b = [float(r[3]) for r in out if r[0] == "background_fit"]
    say(f"  background -dln omega^2/de / J: fits give {min(b):.3f} to {max(b):.3f}, the limit curve -c1/2 = {-c1 / 2:.3f}")
    say(f"  C = 2 c1 R over k >= 6: {2 * c1 * max(R):.3f} to {2 * c1 * min(R):.3f}, mean {2 * c1 * np.mean(R):.3f}")
    return 0 if ok else 1


def la():
    """solver/proof/la.py, for the fits"""
    sys.path.insert(0, os.path.join(HERE, "..", "proof"))
    import la as L
    return L


def periods(sol):
    """(D, Delta) of solution sol from hp/data/solutions_all_D.csv, one row per D, the best one"""
    out = {}
    with open(os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv"), newline="") as h:
        for r in csv.DictReader(h):
            if int(r["solution"]) == sol and (r["best"] == "1" or float(r["D"]) not in out):
                out[float(r["D"])] = float(r["Delta"])
    return out


def period_at(table, D):
    """Delta at D: the stored row, or a cubic in 1/(D - 2) through the four nearest; the second value says which"""
    near = sorted(table, key=lambda x: abs(x - D))
    if abs(near[0] - D) < 2e-4:
        return table[near[0]], "solved"
    return float(np.polyval(la().polyfit([1 / (x - 2) for x in near[:4]], [table[x] for x in near[:4]], 3), 1 / (D - 2))), "interpolated"


def finite_runs():
    """one (k, D, S, source) per solution and D: pair_pull_rates.csv (solutions 5 to 9) and chain_finite_pairs.csv (2 to 4), the block whose known modes are off by least"""
    argv, sys.argv = sys.argv, sys.argv[:1]
    import pair_pull as Q
    sys.argv = argv
    best = {}
    for r in Q.runs():
        key = (r["k"], r["D"])
        if key not in best or r["off"] < best[key][0]:
            best[key] = (r["off"], r["S"], "pair_pull_rates.csv")
    for r in read_here("chain_finite_pairs.csv"):
        key, off = (int(r["solution"]), float(r["D"])), float(r["known_modes_off_by"])
        if key not in best or off < best[key][0]:
            best[key] = (off, float(r["sq"]), "chain_finite_pairs.csv")
    return [(k, D, v[1], v[2]) for (k, D), v in sorted(best.items())]


CHEAD = ["solution", "D", "source", "Delta", "Delta_from", "Delta_inf", "q", "z", "S", "S_inf", "S_over_S_inf", "one_minus_over_one_minus_q", "two_R"]
Q_BAR = 0.007                                                 # rms of S/S_inf about a cubic in q - 1, solutions 5 to 9


def curve_rows():
    inf = {int(r["solution"]): float(r["Delta"]) for r in read_here("cone_law_J.csv") if r["D"] == "inf"}
    d0 = {int(r["solution"]): r for r in read_here("pull_strength.csv")}
    rows = []
    for k, D, S, source in finite_runs():
        Delta, how = period_at(periods(k), D)
        q = (inf[k + 1 if MUT == "other" else k] / Delta) ** 2       # --mutate=other: the period at D = infinity of solution k + 1
        S0 = float(d0[k]["L0_im"]) ** 2
        rows.append(dict(solution=k, D=D, source=source, Delta=Delta, Delta_from=how, Delta_inf=inf[k], q=q, z=k / (D - 2), S=S, S_inf=S0, S_over_S_inf=S / S0,
                         one_minus_over_one_minus_q=(1 - S / S0) / (1 - q), two_R=2 * float(d0[k]["R"])))
    return rows


def cubic(x, y):
    A = np.array([[v ** p for p in range(4)] for v in x])
    c = la().lstsq(A, np.array(y), cov=False).x
    res = A @ c - np.array(y)
    return c, float(np.sqrt(np.mean(res ** 2))), float(np.abs(res).max())


def curve():
    """pull_strength_curve.csv, S/S_inf against q = (omega/omega_inf)^2 at the solved runs, and pull_strength_curve_fits.csv, how near to one curve they lie in q and in
    other variables; meetings, the q where S = 0 between the two solved runs around it.  Exit 1 when the cubic in q - 1 over solutions 5 to 9 is off by more than Q_BAR rms."""
    rows = curve_rows()
    var = {"q - 1": lambda r: r["q"] - 1, "z = k/(D - 2)": lambda r: r["z"], "1/(D - 2)": lambda r: 1 / (r["D"] - 2),
           "omega^2/(D - 2)": lambda r: (2 * np.pi / r["Delta"]) ** 2 / (r["D"] - 2), "Delta/Delta_inf - 1": lambda r: r["Delta"] / r["Delta_inf"] - 1}
    fits = []
    for name, lo in (("q - 1", 5), ("z = k/(D - 2)", 5), ("Delta/Delta_inf - 1", 5), ("omega^2/(D - 2)", 5), ("1/(D - 2)", 5), ("q - 1", 2), ("z = k/(D - 2)", 2)):
        sel = [r for r in rows if r["solution"] >= lo]
        c, rms, worst = cubic([var[name](r) for r in sel], [r["S_over_S_inf"] for r in sel])
        fits.append([name, lo, 9, len(sel), f"{rms:.5f}", f"{worst:.5f}", " ".join(f"{v:.5f}" for v in c)])
    meet = []
    for k in sorted({r["solution"] for r in rows}):
        L = sorted((r for r in rows if r["solution"] == k), key=lambda r: r["D"])
        for i in range(len(L) - 1):
            a, b = L[i], L[i + 1]
            if a["S"] < 0 <= b["S"]:
                pts = L[max(i - 1, 0):i + 3]
                c2 = la().polyfit([r["q"] for r in pts], [r["S_over_S_inf"] for r in pts], min(2, len(pts) - 1))
                roots = [float(x.real) for x in np.roots(c2) if abs(x.imag) < 1e-12 and a["q"] <= x.real <= b["q"]]
                lin = a["q"] + (b["q"] - a["q"]) * (-a["S"]) / (b["S"] - a["S"])
                q0 = roots[0] if roots else lin
                meet.append([k, f"{a['D']:g}", f"{b['D']:g}", f"{q0:.4f}", f"{lin:.4f}", f"{q0 ** -0.5:.4f}"])
    if not MUT:
        write_here("pull_strength_curve.csv", CHEAD, [[f"{r[h]:.8g}" if isinstance(r[h], float) else r[h] for h in CHEAD] for r in rows])
        write_here("pull_strength_curve_fits.csv", ["variable", "k_from", "k_to", "runs", "rms", "largest", "coefficients"], fits)
        write_here("pull_strength_curve_meet.csv", ["solution", "D_real", "D_swinging", "q_at_zero", "q_at_zero_line", "Delta_over_Delta_inf"], meet)
    for f in fits:
        say(f"  cubic in {f[0]:22s} k {f[1]} to {f[2]}: {f[3]} runs, rms {f[4]}, largest {f[5]}")
    for m in meet:
        say(f"  solution {m[0]}: S = 0 between D {m[1]} and {m[2]} at q = {m[3]} (line {m[4]}), Delta/Delta_inf = {m[5]}")
    ok = float(fits[0][4]) <= Q_BAR
    say(f"  [{'ok' if ok else 'FAIL'}] one curve in q over solutions 5 to 9: rms {fits[0][4]} <= {Q_BAR}")
    return 0 if ok else 1


VS = (0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8)


def waves():
    """how many waves a D = infinity state has outward from the center: at v = u/(u + a), u = r^2/(n t^2), the sign changes of Y over one echo, and the size and phase of the
    first harmonic.  Exit 1 unless every state has one wave per echo at every v, |Y1| falls with v and its phase moves by less than pi/2."""
    rows, bad = [], 0
    for path in ARGS[1:]:
        with open(path, encoding="utf-8") as fh:
            t = fh.read().split()
        M, J, a, w = int(t[0]), int(t[1]), float(t[2]), float(t[3])
        sol = int(re.search(r"\d+", os.path.basename(path)).group())
        x = np.array(t[4:], float).reshape(J + 1, 2, (M + 1) // 2, 2)
        c = x[:, 0, :, 0] + 1j * x[:, 0, :, 1]
        th = 2 * np.pi * np.arange(512) / 512
        phases, sizes, waves_ = [], [], []
        for v in VS:
            Y = (c * (v ** np.arange(J + 1))[:, None]).sum(0)
            if MUT == "wave":
                Y = Y * np.exp(2j * np.pi * 3 * v)                # a planted wave in v
            y = 2 * (np.exp(1j * np.outer(th, np.arange(1, M + 1, 2))) @ Y).real
            n = int(np.sum(np.diff(np.sign(np.r_[y, y[0]])) != 0))
            tail = float(np.abs(c[-8:] * (v ** np.arange(J - 7, J + 1))[:, None]).max())
            phases.append(np.angle(Y[0]))
            sizes.append(abs(Y[0]))
            waves_.append(n // 2)
            rows.append([sol, f"{w:.8f}", v, f"{a * v / (1 - v):.6f}", n // 2, f"{np.abs(y).max() / w:.4f}", f"{abs(Y[0]) / w:.4f}", f"{abs(Y[1]) / w:.4f}", f"{np.angle(Y[0]):+.4f}", f"{tail / abs(Y[0]):.0e}"])
        turn = float(np.ptp(np.unwrap(phases)))
        ok = set(waves_) == {1} and bool(np.all(np.diff(sizes) < 0)) and turn < np.pi / 2
        bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] solution {sol}: waves per echo {sorted(set(waves_))} on v 0..{VS[-1]} (u to {a * VS[-1] / (1 - VS[-1]):.3f}); |Y1|/omega {sizes[0] / w:.3f} -> {sizes[-1] / w:.3f}; phase of Y1 moves {turn:.3f} rad")
    if OPT.get("csv"):
        with open(OPT["csv"], "w", newline="") as fh:
            wr = csv.writer(fh, lineterminator="\n")
            wr.writerow(["solution", "omega", "v", "u", "waves_per_echo", "max_Y_over_omega", "Y1_over_omega", "Y3_over_omega", "Y1_phase", "tail_over_Y1"])
            wr.writerows(sorted(rows, key=lambda r: (r[0], r[2])))
    say("PASS" if not bad else f"{bad} FAILED")
    return bad


def scaling():
    """sympy: the equations of the modes under Y = w y, Z = w^2 z, E = w^2 f, u = 2 S / w^2, e = 1/(D - 2) = nu / w^2 and d/dtau = w d/dtheta + lam.  nu and lam then enter
    only through the factors printed, at relative order 1/w^2 (nu) and 1/w (lam, always as 1 + lam)."""
    import sympy as sp
    w, S, th, nu, lam = sp.symbols("w S theta nu lam", positive=True)
    u = sp.symbols("u", positive=True)
    y, z, f, c = (sp.Function(n)(S, th) for n in ("y", "z", "f", "c"))
    eps = 1 / w
    e = nu * eps ** 2
    e1 = e / (1 - e)
    at = lambda g: g.subs(S, u * w ** 2 / 2)                          # the field as a function of u
    back = lambda g: g.subs(u, 2 * S / w ** 2).doit()
    Y, Z, E, C = w * at(y), w ** 2 * at(z), w ** 2 * at(f), at(c)
    T = lambda g: u * sp.diff(g, u)
    dt = lambda g: w * sp.diff(g, th) + lam * g
    Q = Y ** 2 + e * u * Z ** 2
    W = Z + e * (Z + 2 * T(Z) + u * E * Z)
    B = 2 * sp.diff(Y, u) + E * Y
    eqs = {"Y": back((Y + 2 * T(Y) + dt(Y) - C * W) / w ** 2), "Z": back((2 * Z + 2 * T(Z) + dt(Z) - C * B) / w ** 3),
           "E": back((E + 2 * e1 * (E + T(E)) - Q / 2 - e1 * u * E * (Q / 2 - E)) / w ** 2), "c": back((2 * sp.diff(C, u) - C * E) / w ** 2)}
    TS = lambda g: S * sp.diff(g, S)
    nue = nu * eps ** 2 if MUT != "power" else nu * eps               # e in the scaled variables
    e1s = nue / (1 - nue)
    q = y ** 2 + 2 * nu * S * z ** 2 * eps ** 2
    want = {"Y": sp.diff(y, th) + eps * ((1 + lam) * y + 2 * TS(y)) - c * (z + nue * (z + 2 * TS(z) + 2 * S * f * z)),
            "Z": sp.diff(z, th) + eps * ((2 + lam) * z + 2 * TS(z)) - c * (sp.diff(y, S) + f * y),
            "E": f + 2 * e1s * (f + TS(f)) - q / 2 - e1s * 2 * S * f * (q / 2 - f),
            "c": sp.diff(c, S) - c * f}
    bad = 0
    for name in eqs:
        d = sp.simplify(sp.expand(eqs[name] - want[name]))
        ok = d == 0
        bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] equation {name}: {want[name]}")
    say("PASS" if not bad else f"{bad} FAILED")
    return bad


def check():
    J, M = int(OPT.get("J", 40)), int(OPT.get("M", 13))
    bad = 0

    def ck(name, ok, msg):
        nonlocal bad
        bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] {name}: {msg}")

    path = ARGS[1]
    b = D.Back(path, J, M)
    rng = np.random.default_rng(5)
    v = rng.standard_normal(2 * (b.J + 1) * (b.M + 1)) * 0.6 ** np.tile(np.repeat(np.arange(b.J + 1), b.M + 1), 2) + 0j
    for e in (0.0, 0.01):
        on = {t: 1 for t in TERMS}
        f = Field(b, b.x0, e, on)
        if MUT == "recur":
            f.Tc = f.Tc * (1 + 1e-6)
        mine, theirs = f.apply(v), b.A(e, b.x0) @ v
        d = np.abs(mine - theirs).max() / np.abs(theirs).max()
        ck(f"recursion against the matrix, e = {e}", d < 1e-9, f"largest relative difference {d:.1e} < 1e-9")
    s = Slope(path, J, M)
    whole = D.diff1(lambda e: b.cv(e).res(b.x0), H)
    d = np.abs(sum(s.Fe.values()) - whole).max() / np.abs(whole).max()
    ck("the terms' F_e add up to conv_v's", d < 1e-7, f"largest relative difference {d:.1e} < 1e-7")
    x1 = b.x1()
    md = [dict(v=s.v, psi=s.psi, L=s.L)]
    want = D.slopes(b, md, x1)[0][0]
    ck("the terms' a1 add up to dot_slope.py's", abs(s.a1 - want) < 1e-6 * abs(want), f"{s.a1:.6f} against {want:.6f}: relative {abs(s.a1 / want - 1):.1e} < 1e-6")
    d1, _, _, _ = D.differences(b, md, x1, [want])
    ck("a1 against the eigenvalues on solved backgrounds", abs(s.a1 - d1[0]) < 1e-5 * abs(d1[0]), f"{s.a1:.6f} against {d1[0]:.6f}: relative {abs(s.a1 / d1[0] - 1):.1e} < 1e-5")
    say("PASS" if not bad else f"{bad} FAILED")
    return bad


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else ""
    if cmd == "slope":
        run_slope()
    elif cmd == "switch":
        sys.exit(switch())
    elif cmd == "collect":
        collect()
    elif cmd == "table":
        table()
    elif cmd == "limit":
        sys.exit(limit())
    elif cmd == "scaling":
        sys.exit(1 if scaling() else 0)
    elif cmd == "curve":
        sys.exit(curve())
    elif cmd == "waves":
        sys.exit(1 if waves() else 0)
    elif cmd == "check":
        sys.exit(1 if check() else 0)
    else:
        sys.exit(__doc__)
