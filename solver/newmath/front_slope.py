#!/usr/bin/env python3
"""front_slope.py: the first slope a1 of the front growth rate, L = 2 + a1/n + ..., n = D - 2, from the solution at D = infinity alone (proof/FRONT_SLOPE.md, #1326).

Variables of solver/inner_conv/mode_finite.py (Y, Z, E, c of u with d_u at fixed theta, e = 1/n, operator A with the modes A x = -L x on x = (y, z)).
At e = 0 the shift u -> u + h exp(2 tau) is a symmetry. At e > 0 the shifted fields leave a residual e h exp(2 tau) (r1, 0, rE, 0) with
    r1 = c (2 Z_u + E Z)  in the Y equation,      rE = Z^2/2 - 2 E_u  in the E equation (exact in e: FRONT_SLOPE.md 1.2).
Eliminating the variations of E and c as mode_finite.py does turns it into R = (r1 - g W, c rE Y - g B) with 2 g_u = g E - c rE, g(0) = 0.
The gauge c(0) = 1 is restored by a relabeling of time, x -> x - eta x_time, x_time = (c W, c B), which every left null vector of A + 2 annihilates.
With psi the left null vector of A + 2 and b = (Y_u, Z_u):    a1 = - <psi, R> / <psi, b>.

    front_slope.py check STATE [--J=44 --M=13 --s=0.6] [--mutate=r1|rE|g|gauge]     the two identities symbolically, a1 of STATE (solution 1) against the fit of
                                                                                      hp/data/gamma_form_s_fit.csv, psi against the relabeled time vectors; exit 1 when one fails
    front_slope.py a1 STATE... [--J= --M= --s=] [--mutate=r1|rE|g]                    a1 of each state, with the residuals of psi and of the known modes
    front_slope.py table STATEDIR --csv=FILE [--solutions=1,2,3,4,5,6,7]              a1 of n1.txt .. n7.txt on two blocks each (table below), FILE is written

STATE is a file of mode_finite.py's format at D = infinity (M J a omega, then [j][Y, Z][harmonic][re, im]); n1.txt .. n7.txt of the raw-data repository's I1326-slopeproof folder.
Needs no 80-bit numbers: float64 and complex128 only."""
import csv
import hashlib
import os
import sys
import time

import numpy as np
import scipy.linalg as sl

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
_argv = sys.argv
sys.argv = sys.argv[:1]
sys.path.insert(0, os.path.join(ROOT, "solver", "inner_conv"))
import mode_finite as F  # noqa: E402

sys.argv = _argv
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPT.get("mutate", "")

# slopes of the fits to finite-D solves. Solution 1: hp/data/gamma_form_s_fit.csv. Solutions 2 to 5: as quoted in the task of #1326 (no file of the repository holds them).
FIT = {1: None, 2: -0.473, 3: -3.663, 4: -6.672, 5: -9.62}
BLOCKS = {"A": (44, 13, 0.6), "B": (60, 17, 0.6)}
BLOCKS_HIGH = {6: {"A": (60, 17, 0.6), "B": (80, 21, 0.6)}, 7: {"A": (60, 17, 0.6), "B": (80, 21, 0.6)}}


def fit1():
    with open(os.path.join(ROOT, "hp", "data", "gamma_form_s_fit.csv")) as h:
        return float(next(csv.DictReader(h))["a1"])


def a1_of(path, J, M, s, mutate=""):
    """a1 of the state in `path` on the block (J, M) at the scale s; the residuals of psi, of the known modes and of psi on the relabeled time vectors"""
    st = F.State(path, D="inf")
    J = min(J, st.J); M = min(M, st.M)
    bg = st.series(J)
    L, a = st.L, st.a
    N = 2 * L + 1
    mul = lambda p, q: np.convolve(p, q)[L:3 * L + 1]

    def prod(P, Q):
        R = np.zeros((J + 1, N), complex)
        for i in range(J + 1):
            for j in range(J + 1 - i):
                R[i + j] += mul(P[i], Q[j])
        return R

    def du(P):                                                  # d/du = (1 - v)^2 d/dv / a, in the powers of v
        k = np.arange(J + 1)[:, None]
        R = -2 * k * P
        R[:-1] += k[1:] * P[1:]
        R[1:] += (k[1:] - 1) * P[:-1]
        return R / a

    Y, Z, E, c, W, B = (bg[x] for x in ("Y", "Z", "E", "c", "W", "B"))
    Yu, Zu, Eu = du(Y), du(Z), du(E)
    rE = prod(Z, Z) / 2 - 2 * Eu
    r1 = prod(c, 2 * Zu + prod(E, Z))
    if mutate == "rE":
        rE = 0 * rE
    if mutate == "r1":
        r1 = 0 * r1
    cr = prod(c, rE)
    g = np.zeros((J + 2, N), complex)                           # 2 g_u = g E - c rE, g(0) = 0, in the powers of v as the series of c
    for q in range(J + 1):
        h = -cr[q].copy()
        for i in range(q + 1):
            h += mul(g[i], E[q - i])
        g[q + 1] = (a / 2 * h + 2 * q * g[q] - (q - 1) * (g[q - 1] if q > 0 else 0)) / (q + 1)
    g = g[:J + 1]
    if mutate == "g":
        g = 0 * g
    R1 = r1 - prod(g, W)
    R2 = prod(cr, Y) - prod(g, B)
    p = F.Pencil(st, J, M, s)
    sc = (s ** np.arange(J + 1))[:, None]
    sel = lambda P: (P[:, L + p.mo] * sc).ravel()
    b = np.concatenate([sel(Yu), sel(Zu)])
    r = np.concatenate([sel(R1), sel(R2)])
    known = F.residual_known(p)
    Q = p.A + 2 * np.eye(p.n)
    lu = sl.lu_factor(Q, check_finite=False)
    psi = np.random.default_rng(1).standard_normal(p.n) + 0j
    for _ in range(4):
        psi = sl.lu_solve(lu, psi, trans=2, check_finite=False)
        psi /= np.linalg.norm(psi)
    a1 = -np.vdot(psi, r) / np.vdot(psi, b)
    # the relabeling vectors e^(2 i m theta) x_time, x_time = (c W, c B): eigenvectors of A at -(1 + 2 i m omega), so psi annihilates them
    Wd, Bd = prod(c, W), prod(c, B)

    def shift(P, m):
        S = np.zeros_like(P)
        if m > 0:
            S[:, 2 * m:] = P[:, :-2 * m]
        elif m < 0:
            S[:, :2 * m] = P[:, -2 * m:]
        else:
            S = P.copy()
        return S

    orth = max(abs(np.vdot(psi, np.concatenate([sel(shift(Wd, m)), sel(shift(Bd, m))]))) / np.linalg.norm(np.concatenate([sel(shift(Wd, m)), sel(shift(Bd, m))])) for m in (-1, 0, 1, 2))
    return dict(a1=a1, psi_res=float(np.linalg.norm(psi.conj() @ Q)), known_theta=float(known[0.0]), known_time=float(known[1.0]), psi_xtime=float(orth / (abs(np.vdot(psi, b)) / np.linalg.norm(b))),
                n=p.n, J=J, M=M, s=s, sha=st.sha, omega=st.w, state_M=st.M, state_J=st.J, solution=st.sol)


def symbolic(mutate=""):
    """the two identities of FRONT_SLOPE.md 1: (1.2) the shifted fields leave the residual e exp(2 tau) (c(2 Z_u + E Z), 0, rE, 0); (1.3) the relabeled fields solve the linearized
    equations with c changed by -eta L c + c (eta - eta_tau). Returns the number of failures."""
    import sympy as sp
    tau, u, e, h, ep = sp.symbols("tau u e h ep")
    e1 = e / (1 - e)
    Y, Z, E, c = [sp.Function(n)(tau, u) for n in "YZEc"]

    def Fs(Y, Z, E, c, uu):
        Q = Y ** 2 + e * uu * Z ** 2
        D = lambda f: sp.diff(f, uu)
        return [Y + 2 * uu * D(Y) + sp.diff(Y, tau) - c * (Z + e * (Z + 2 * uu * D(Z) + uu * E * Z)),
                2 * Z + 2 * uu * D(Z) + sp.diff(Z, tau) - c * (2 * D(Y) + E * Y),
                E + 2 * e1 * (E + uu * D(E)) - (Q / 2 + e1 * uu * E * (Q / 2 - E)),
                2 * D(c) - c * E]

    bad = 0
    Fb = Fs(Y, Z, E, c, u)
    sh = [sp.Function(f.func.__name__)(tau, u + h * sp.exp(2 * tau)) for f in (Y, Z, E, c)]
    Fsh = Fs(*sh, u)
    Q = Y ** 2 + e * u * Z ** 2
    r1 = c * (2 * sp.diff(Z, u) + E * Z) * (0 if mutate == "r1" else 1)
    rEx = (-2 * e1 * sp.diff(E, u) + e / 2 * Z ** 2 + e1 * E * (Q / 2 - E) + e1 * e * u * E * Z ** 2 / 2) * (0 if mutate == "rE" else 1)
    target = [sp.exp(2 * tau) * (sp.diff(Fb[0], u) + e * r1), sp.exp(2 * tau) * sp.diff(Fb[1], u), sp.exp(2 * tau) * (sp.diff(Fb[2], u) + rEx), sp.exp(2 * tau) * sp.diff(Fb[3], u)]
    for i in range(4):
        d = sp.diff(Fsh[i], h).subs(h, 0).doit()
        ok = sp.simplify(sp.expand(d - target[i])) == 0
        bad += not ok
        print(f"  [{'ok' if ok else 'FAIL'}] shift identity, equation {i + 1}")
    eta = sp.Function("eta")(tau)
    Lf = lambda f, p: p * f + 2 * u * sp.diff(f, u) + sp.diff(f, tau)
    dX = [-eta * Lf(Y, 1), -eta * Lf(Z, 2), -eta * Lf(E, 2),
          -eta * (2 * u * sp.diff(c, u) + sp.diff(c, tau)) + (0 if mutate == "gauge" else 1) * c * (eta - sp.diff(eta, tau))]
    Fe = Fs(*[x + ep * d for x, d in zip((Y, Z, E, c), dX)], u)
    lin = [sp.diff(f, ep).subs(ep, 0).doit() for f in Fe]
    rules = [sp.solve(Fb[0], sp.diff(Y, tau))[0], sp.solve(Fb[1], sp.diff(Z, tau))[0], sp.solve(Fb[2], sp.diff(E, u))[0], sp.solve(Fb[3], sp.diff(c, u))[0]]

    def red(ex):
        for _ in range(30):
            ch = False
            for Dv in list(ex.atoms(sp.Derivative)):
                f, vc = Dv.expr, dict(Dv.variable_count)
                nt, nu = vc.get(tau, 0), vc.get(u, 0)
                if f == Y and nt >= 1: base, rest = rules[0], [(tau, nt - 1), (u, nu)]
                elif f == Z and nt >= 1: base, rest = rules[1], [(tau, nt - 1), (u, nu)]
                elif f == E and nu >= 1: base, rest = rules[2], [(tau, nt), (u, nu - 1)]
                elif f == c and nu >= 1: base, rest = rules[3], [(tau, nt), (u, nu - 1)]
                else: continue
                new = base
                for v, k in rest:
                    if k: new = sp.diff(new, v, k)
                ex = ex.xreplace({Dv: new})
                ch = True
            if not ch: break
        return ex

    for i, l in enumerate(lin):
        ok = sp.simplify(sp.expand(red(l))) == 0
        bad += not ok
        print(f"  [{'ok' if ok else 'FAIL'}] relabeling identity, equation {i + 1}")
    return bad


def check():
    path = ARGS[1]
    J, M, s = int(OPT.get("J", 44)), int(OPT.get("M", 13)), float(OPT.get("s", 0.6))
    bad = 0
    print("symbolic (sympy):")
    bad += symbolic(MUT)
    t = time.time()
    r = a1_of(path, J, M, s, MUT)
    f1 = fit1()
    print(f"numeric, {os.path.basename(path)} block J {J} M {M} s {s}: a1 = {r['a1'].real:+.9f} {r['a1'].imag:+.1e}i, fit {f1:+.9f}, miss {r['a1'].real - f1:+.1e}  [{time.time() - t:.0f} s]")
    for name, ok, msg in (("a1 against the fit", abs(r["a1"] - f1) < 1e-6, f"|a1 - fit| = {abs(r['a1'] - f1):.1e} < 1e-6"),
                          ("psi is a left null vector of A + 2", r["psi_res"] < 1e-6, f"|psi (A + 2)| = {r['psi_res']:.1e} < 1e-6"),
                          ("known modes lam 0, 1 as vectors", max(r["known_theta"], r["known_time"]) < 5e-3, f"largest residual {max(r['known_theta'], r['known_time']):.1e} < 5e-3"),
                          ("psi kills the relabeled time vectors", r["psi_xtime"] < 1e-5, f"|psi x_time| / |psi b| = {r['psi_xtime']:.1e} < 1e-5")):
        bad += not ok
        print(f"  [{'ok' if ok else 'FAIL'}] {name}: {msg}")
    print("PASS" if not bad else f"{bad} FAILED")
    return bad


def run_a1():
    for path in ARGS[1:]:
        J, M, s = int(OPT.get("J", 44)), int(OPT.get("M", 13)), float(OPT.get("s", 0.6))
        t = time.time()
        r = a1_of(path, J, M, s, MUT)
        print(f"{os.path.basename(path)} (state M {r['state_M']} J {r['state_J']}, block J {r['J']} M {r['M']} s {s}): a1 = {r['a1'].real:+.9f} {r['a1'].imag:+.1e}i  [psi {r['psi_res']:.0e}, known {r['known_theta']:.0e} {r['known_time']:.0e}, {time.time() - t:.0f} s]", flush=True)


def table():
    d, out = ARGS[1], OPT["csv"]
    sols = [int(v) for v in OPT.get("solutions", "1,2,3,4,5,6,7").split(",")]
    f1 = fit1()
    rows = []
    for k in sols:
        for tag, (J, M, s) in BLOCKS_HIGH.get(k, BLOCKS).items():
            r = a1_of(os.path.join(d, f"n{k}.txt"), J, M, s, MUT)
            fit = f1 if k == 1 else FIT.get(k)
            rows.append([k, tag, r["J"], r["M"], s, f"{r['a1'].real:.9f}", f"{r['a1'].imag:.1e}", "" if fit is None else f"{fit}", "" if fit is None else f"{r['a1'].real - fit:+.2e}",
                         f"{r['psi_res']:.1e}", f"{r['known_theta']:.1e}", f"{r['known_time']:.1e}", f"{r['psi_xtime']:.1e}", r["sha"]])
            print(",".join(str(v) for v in rows[-1]), flush=True)
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w", newline="") as h:
        w = csv.writer(h)
        w.writerow(["solution", "block", "J", "M", "s", "a1", "a1_imag", "fit", "a1_minus_fit", "psi_residual", "known_theta_residual", "known_time_residual", "psi_on_relabeled_time_over_psi_b", "state_sha256_16"])
        w.writerows(rows)
    print(f"wrote {out} ({len(rows)} rows)")


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else ""
    if cmd == "check":
        sys.exit(1 if check() else 0)
    elif cmd == "a1":
        run_a1()
    elif cmd == "table":
        table()
    else:
        sys.exit(__doc__)
