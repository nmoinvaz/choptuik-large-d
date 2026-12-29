#!/usr/bin/env python3
"""dot_slope.py: the first slope a1 of every growing rate of an echoing solution, L = L0 + a1 e + a2 e^2 + ..., e = 1/(D - 2), from D = infinity alone (notes/DOT_SLOPE.md, #1326).

The background x = (Y, Z, omega) solves F(x, e) = 0 of solver/inner_conv/conv_v.py with the phase fixed by Re Y_(0,1) = 0 and c(0) = 1, and the modes solve (A(e, x) + L) v = 0,
A of solver/inner_conv/mode_finite.py.  At e = 0:
    F_x x1 = - F_e                                       (x1 = dx/de, omega1 = its last entry)
    a1 = - <psi, A' v> / <psi, v>,      A' = d/de A(e, x0 + e x1),      psi^H (A + L0) = 0.
F_e and A' are five-point differences in e of the two operators at the fixed D = infinity solution: no solve at finite D enters.  Both operators are cut at the same J and M.

    dot_slope.py x1 STATE... [--J= --M=]                     omega1 and the largest coefficients of x1
    dot_slope.py slopes STATE... [--J= --M=] [--mutate=]     a1 of every growing rate (0 <= Im <= omega), with and without x1
    dot_slope.py table STATEDIR --csv=FILE [--solutions=1,2,3,4,5,6,7]      a1 on two blocks; solver/newmath/dot_slope.csv is written by
                                                             `dot_slope.py table STATEDIR --csv=solver/newmath/dot_slope.csv`
    dot_slope.py second STATEDIR --csv=FILE [--solutions=]   a1 and a2 from eigenvalues on backgrounds solved at e = +-h, +-2h; solver/newmath/dot_slope_second.csv is written by
                                                             `dot_slope.py second STATEDIR --csv=solver/newmath/dot_slope_second.csv`
    dot_slope.py cone STATEDIR --csv=FILE [--solutions=]     x = mean of 2 (dphi/d ln r)^2 on the light cone to second order, x = x1 e + x2 e^2; solver/newmath/dot_slope_cone.csv is written by
                                                             `dot_slope.py cone STATEDIR --csv=solver/newmath/dot_slope_cone.csv`
    dot_slope.py check STATE [--states=DIR] [--mutate=nox1|x1|sign|explicit|x2]   the checks of notes/DOT_SLOPE.md 3; exit 1 when one fails

STATE is nK.txt at D = infinity, STATEDIR holds n1.txt .. n7.txt (the raw-data repository's folder I1326-slopeproof-sprite, states/); --states=DIR holds the finite-D states sK_D..txt
of the same solutions.  float64 and complex128 only."""
import csv
import glob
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
SCALE = 0.6
BLOCKS = {"A": (60, 17), "B": (80, 21)}
BLOCKS_HIGH = {6: {"A": (80, 21), "B": (100, 25)}, 7: {"A": (80, 21), "B": (100, 25)}}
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


def table_rows(path, sol):
    rows, guesses = [], None
    for tag, (J, M) in blocks(sol).items():
        b, x1, mm = one_block(path, J, M, guesses)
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
    Relative misses in the largest coefficient weighted by SCALE^j, in the variable of the D = infinity state."""
    st0 = F.State(path, D="inf")
    sol = int(re.search(r"\d+", os.path.basename(path)).group())
    fin = finite_states(sdir, sol)
    Ds = sorted(fin, reverse=True)[:4]
    sts = [F.State(fin[D], D=D) for D in Ds]
    b = Back(path, J, M)
    x1 = b.x1()
    weight = np.concatenate([np.tile(np.repeat(SCALE ** np.arange(b.J + 1.0), (b.M + 1)), 2), [0]])       # [part][j][harmonic][re, im]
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
    elif cmd == "second":
        write_csv(SECOND_HEAD, second_rows)
    else:
        sys.exit(__doc__)
