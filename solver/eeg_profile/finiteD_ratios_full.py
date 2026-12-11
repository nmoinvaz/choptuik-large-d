#!/usr/bin/env python3
"""Harmonic ratios of the echo profile from the full finite-D solutions, D 250 to 50000, and their D = infinity limits
(notes/EEG_PROFILE.md section 3.4 has the D <= 60 counterpart, finiteD_ratios.py, which needs the compiled kernel).

Input: hp/data/harmonics_vs_D.csv (hp/harmonics_vs_D.py): the cos/sin coefficients (a_k, b_k) of the centre field p1 of each
released state, scaled by sqrt(n), n = D - 2. With the half-period samples of finiteD_ratios.py's harmonics(), F_k = a_k - i b_k.
Gauge: a shift of theta to F_1 = -i|F_1| (this repository's sin-theta gauge, so that the paper's w = q e^{i delta} is
r_1 = F_3/F_1; notes/EEG_PROFILE.md 2.1). r_nu = F_{nu+2}/F_nu for the nonzero (odd) nu = 1, 3, 5, 7, and the paper's fit
(S61)-(S62) on the first four harmonics. Harmonics k <= 13 are read; k = 15 and 17 are not (the table lacks them at some D, r_7 needs
only k <= 9, and their share of the fit's N0 is below 1e-16).

Each of |r_nu|, arg r_nu, q and delta is extrapolated to D = infinity by a polynomial of degree 1-4 in u = 1/n (la.lstsq, the
double-double least squares of solver/proof/la.py; u scaled by its largest value), on the states with D >= 250 and, as
secondary windows, D >= 500, 1000, 2000. The spread printed is the max - min over the named fit choices: a spread over fit
choices, not an error bar. The D of each row is parsed exactly (Fraction(Decimal(D))), as the stored-D rule of AGENTS.md says.

    python3 finiteD_ratios_full.py [--table PATH] [--csv OUT.csv] [--crosscheck]
    python3 finiteD_ratios_full.py --plant         planted truth: a table of the same D and k with known |r_nu|(u), arg r_nu(u) cubic in
                                                   u, an amplitude series and a gauge shift, through the same loader and fits
    python3 finiteD_ratios_full.py --mutate=reverse   F -> conj F (theta -> -theta): arg r_1 turns negative, orientation check FAILS
    python3 finiteD_ratios_full.py --mutate=nogauge   skip the shift to F_1 = -i|F_1|: arg r_1 is near -pi, orientation check FAILS
    python3 finiteD_ratios_full.py --plant --mutate=reverse|nogauge|bump_k3    each must FAIL (bump_k3: a_3 of the written table
                                                   raised by 1e-4, so the recovery of |r_1| fails)
--crosscheck redoes each D's paper fit with scipy's least_squares and the extrapolations of |r_nu| and arg r_nu (degrees 1-4,
D >= 250) by mpmath's qr_solve on the unrounded ratios at 50 digits, and prints the largest differences (they share the input and
the gauge, nothing of the fitting code; it must agree to 1e-9; --mutate=xcheck_bump, which moves one mpmath input by 1e-6, must
make it fail).

Checks, with the tolerances fixed before the first fit (exit status 1 if one fails):
  orientation  arg r_1 at D = infinity is positive for degrees 1-4 (D >= 250)
  C1, C2       the spread of arg r_1 over degrees 1-4 (D >= 250) is <= 0.01, that of |r_1| <= 1e-4 ("fixed to")
  C3, C4       the degree-4 limits of |r_1|, arg r_1 and of the paper fit's (q, delta) lie within 1e-4 and 0.01 of the paper's
               (0.0551, 0.0985), and, kept apart, of the tuned D = infinity profile at A = 2.72 (data/tuned_profile_A2.72.txt)
  --plant      the degree-3 and 4 limits of |r_nu|, arg r_nu return the planted ones to 1e-9, the paper fit's to 1e-5
Printed, not checked: the other windows (D >= 500, 1000, 2000, and the states with released_to >= 23), the limit of A = |F_1|, the
tuned profile at that A, and each held state predicted from the others. A spread is a spread over fit choices, not an error bar.
"""
import argparse
import csv
import math
import os
import re
import sys
from decimal import Decimal
from fractions import Fraction

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
import la  # noqa: E402

TABLE = os.path.join(HERE, "..", "..", "hp", "data", "harmonics_vs_D.csv")
TUNED = os.path.join(HERE, "data", "tuned_profile_A2.72.txt")
DPS = 50
KMAX = 13                       # harmonics read
NUS = (1, 3, 5, 7)
DEGS = (1, 2, 3, 4)
DLOS = (250, 500, 1000, 2000)   # the first is the primary window
PAPER = (0.0551, 0.0985)        # arXiv:2611.07007v1: q, delta (printed digits)
TOL_ARG, TOL_MOD = 0.01, 1e-4   # "fixed to": the issue's thresholds, also the agreement tolerances
TOL_PLANT_R, TOL_PLANT_QD = 1e-9, 1e-5
TOL_XCHECK = 1e-9
TUNED_B = os.path.join(HERE, "data", "tuned_profile_A2.71918.txt")

ap = argparse.ArgumentParser()
ap.add_argument("--table", default=TABLE)
ap.add_argument("--csv", default=None)
ap.add_argument("--plant", action="store_true")
ap.add_argument("--crosscheck", action="store_true")
ap.add_argument("--mutate", default=None, choices=[None, "reverse", "nogauge", "bump_k3", "xcheck_bump"])
ap.add_argument("--outdir", default=None, help="where --plant writes its table (default: the temporary directory)")
args = ap.parse_args()
if args.mutate == "bump_k3" and not args.plant:
    ap.error("--mutate=bump_k3 needs --plant")


def load_table(path):
    """{D string: dict(n=Fraction, D=Fraction, rel=released_to, H={k: (a, b)})} for the odd k <= KMAX, in order of D"""
    tab = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            k = int(r["k"])
            if k > KMAX:
                continue
            D = Fraction(Decimal(r["D"]))
            e = tab.setdefault(r["D"], dict(D=D, n=D - 2, rel=int(r["released_to"]), H={}))
            e["H"][k] = (mp.mpf(r["a_k_sqrt_n"]), mp.mpf(r["b_k_sqrt_n"]))
    want = set(range(1, KMAX + 1, 2))
    for Ds, e in tab.items():
        if set(e["H"]) != want:
            raise SystemExit(f"D {Ds}: harmonics {sorted(e['H'])}, expected {sorted(want)}")
    return dict(sorted(tab.items(), key=lambda kv: kv[1]["D"]))


def harmonics_of(e, mutate):
    """gauge-fixed F_k (mp complex) of one state"""
    F = {k: mp.mpc(a, -b) for k, (a, b) in e["H"].items()}
    if mutate == "reverse":
        F = {k: mp.conj(v) for k, v in F.items()}
    if mutate != "nogauge":
        s = -mp.pi / 2 - mp.arg(F[1])
        F = {k: v * mp.expj(k * s) for k, v in F.items()}
    return F


def paper_fit(F):
    """(q, delta) of (S61)-(S62) on the first four odd harmonics of F (complex floats): b_n = 2 i^nu F_nu against
    A (-q)^n e^{i n delta}, A = sqrt(2 N0 (1 - q^2)), N0 = (1/2) sum |b|^2 over the harmonics given. Gauss-Newton, each step
    through la.lstsq, from (|r_1|, arg r_1); same objective as finiteD_ratios.py's paper_fit"""
    nus = sorted(F)
    b = np.array([2 * (1j ** nu) * F[nu] for nu in nus])
    N0 = 0.5 * float(np.sum(b.real * b.real + b.imag * b.imag))
    w = F[3] / F[1]
    p = np.array([abs(w), math.atan2(w.imag, w.real)])
    ns = (0, 1, 2, 3)
    for _ in range(100):
        q, d = p
        A = math.sqrt(2 * N0 * (1 - q * q))
        dA = -2 * N0 * q / A
        pw = np.array([(-q) ** n for n in ns])
        dpw = np.array([0.0] + [-n * (-q) ** (n - 1) for n in ns[1:]])
        e = np.exp(1j * np.array(ns) * d)
        res = b[:4] - A * pw * e
        dq = dA * pw * e + A * dpw * e
        dd = 1j * np.array(ns) * A * pw * e
        J = -np.column_stack([np.r_[dq.real, dq.imag], np.r_[dd.real, dd.imag]])
        step = la.lstsq(J, np.r_[-res.real, -res.imag], cov=False).x
        p = p + step
        if np.max(np.abs(step)) < 1e-14:
            return float(p[0]), float(p[1])
    raise RuntimeError("paper fit did not converge")


def paper_fit_scipy(F):
    """the same objective by scipy's least_squares, as finiteD_ratios.py does it (the crosscheck)"""
    import scipy.optimize
    nus = sorted(F)
    b = np.array([2 * (1j ** nu) * F[nu] for nu in nus])
    N0 = 0.5 * float(np.sum(np.abs(b) ** 2))
    n = np.arange(4)

    def res(p):
        Astar = math.sqrt(2 * N0 * (1 - p[0] ** 2))
        d = b[:4] - Astar * (-p[0]) ** n * np.exp(1j * n * p[1])
        return np.r_[d.real, d.imag]
    w = F[3] / F[1]
    r = scipy.optimize.least_squares(res, [abs(w), math.atan2(w.imag, w.real)], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    return r.x


def per_state(tab, mutate, crosscheck=False):
    rows, worst = [], 0.0
    for Ds, e in tab.items():
        F = harmonics_of(e, mutate)
        r = {nu: F[nu + 2] / F[nu] for nu in NUS}
        row = dict(D=Ds, Dv=float(e["D"]), rel=e["rel"], u=float(1 / e["n"]), F1=float(abs(F[1])),
                   mod={nu: float(abs(r[nu])) for nu in NUS}, arg={nu: float(mp.arg(r[nu])) for nu in NUS},
                   u_mp=1 / (mp.mpf(e["n"].numerator) / e["n"].denominator), mod_mp={nu: abs(r[nu]) for nu in NUS},
                   arg_mp={nu: mp.arg(r[nu]) for nu in NUS})
        if mutate == "nogauge":
            row["q"] = row["d"] = float("nan")
        else:
            Fc = {k: complex(v) for k, v in F.items()}
            row["q"], row["d"] = paper_fit(Fc)
            if crosscheck:
                worst = max(worst, float(np.max(np.abs(paper_fit_scipy(Fc) - [row["q"], row["d"]]))))
        rows.append(row)
    return rows, worst


def extrap(u, y, deg):
    """value at u = 0 of the degree-deg polynomial through (u, y) (la.lstsq on the Vandermonde matrix of u / max u), and the
    largest |y - fit|"""
    u, y = np.asarray(u, dtype=np.float64), np.asarray(y, dtype=np.float64)
    r = la.lstsq(np.vander(u / u.max(), deg + 1), y, cov=False)
    return float(r.x[-1]), float(np.max(np.abs(r.resid)))


WINDOWS = [(f"D>={lo}", lambda row, lo=lo: row["Dv"] >= lo) for lo in DLOS]
WINDOWS.append(("D>=250, released_to>=23", lambda row: row["rel"] >= 23))      # post hoc robustness row


def quantities():
    qs = []
    for nu in NUS:
        qs.append((f"|r_{nu}|", lambda row, nu=nu: row["mod"][nu]))
        qs.append((f"arg r_{nu}", lambda row, nu=nu: row["arg"][nu]))
    qs.append(("paper-fit q", lambda row: row["q"]))
    qs.append(("paper-fit delta", lambda row: row["d"]))
    qs.append(("A = |F_1|", lambda row: row["F1"]))
    return qs


def fits(rows, with_paper=True):
    """{(quantity, window, degree): (limit, max residual)}"""
    out = {}
    for name, f in quantities():
        if not with_paper and name.startswith("paper"):
            continue
        for wname, sel in WINDOWS:
            sub = [r for r in rows if sel(r)]
            for deg in DEGS:
                out[(name, wname, deg)] = extrap([r["u"] for r in sub], [f(r) for r in sub], deg)
    return out


def spread(res, name, wname, degs):
    v = [res[(name, wname, d)][0] for d in degs]
    return max(v) - min(v)


def tuned_row(path=TUNED):
    """A, {nu: (|r_nu|, arg r_nu)} and the paper's procedure's (q, delta) of the tuned D = infinity profile in a data file of
    tuned_profile.py (A = 2.72: data/tuned_profile_A2.72.txt)"""
    txt = open(path).read()
    A = float(re.search(r"^== .*A = ([\d.]+)\s*$", txt, re.M).group(1))
    rr = {}
    for m in re.finditer(r"^\s*(\d+)\s+\S+\s+\S+\s+\d+\s+\S+\s+[+-]\d\.\d+[+-]\d\.\d+i\s+(\d\.\d+)\s+([+-]\d\.\d+)\s+\d\.\d+\s*$",
                         txt, re.M):
        rr[int(m.group(1))] = (float(m.group(2)), float(m.group(3)))
    m = re.search(r"paper's fit \(S61\)-\(S62\).*?q = ([\d.]+)\s+delta = ([\d.]+)", txt)
    return A, rr, (float(m.group(1)), float(m.group(2)))


def print_states(rows):
    print("per state (gauge F_1 = -i|F_1|): |F_1| sqrt(n) scaled as in the table; r_nu = F_{nu+2}/F_nu as modulus@phase")
    for r in rows:
        print(f"D {r['D']:>8} rel {r['rel']:2d} |F1| {r['F1']:.6f}  " + "  ".join(
            f"r{nu} {r['mod'][nu]:.6f}@{r['arg'][nu]:+.5f}" for nu in NUS) + f"  paper fit q {r['q']:.6f} delta {r['d']:+.6f}")


def print_fits(res):
    print("\nextrapolations to D = infinity: polynomial of degree 1-4 in 1/n, la.lstsq. Spreads are over fit choices, not error bars.")
    print("  quantity          window                       deg 1       deg 2       deg 3       deg 4   max|resid| deg4   "
          "spread d1-4   d2-4        d3-4")
    for name, _ in quantities():
        if (name, WINDOWS[0][0], 1) not in res:
            continue
        for wname, _ in WINDOWS:
            v = [res[(name, wname, d)] for d in DEGS]
            sp = [spread(res, name, wname, ds) for ds in (DEGS, DEGS[1:], DEGS[2:])]
            print(f"  {name:<16s}  {wname:<26s}  " + " ".join(f"{x[0]:+.8f}" for x in v) + f"   {v[-1][1]:.2e}      "
                  + "  ".join(f"{s:.2e}" for s in sp))
        allv = [res[(name, w, d)][0] for w, _ in WINDOWS[:len(DLOS)] for d in DEGS]
        allv3 = [res[(name, w, d)][0] for w, _ in WINDOWS[:len(DLOS)] for d in DEGS[2:]]
        print(f"  {name:<16s}  spread over the windows D>=250..2000 x degrees 1-4: {max(allv) - min(allv):.2e};"
              f" degrees 3-4: {max(allv3) - min(allv3):.2e}")


def verdict(res, tun):
    """the pre-registered checks, each a (label, passed, text)"""
    P = WINDOWS[0][0]
    out = []
    args_ = [res[("arg r_1", P, d)][0] for d in DEGS]
    out.append(("orientation", all(v > 0 for v in args_),
                f"arg r_1 at D = infinity, degrees 1-4 (D >= 250): " + ", ".join(f"{v:+.5f}" for v in args_) + "; all positive"))
    sa, sm = spread(res, "arg r_1", P, DEGS), spread(res, "|r_1|", P, DEGS)
    out.append(("C1 arg r_1 fixed to 0.01", sa <= TOL_ARG, f"spread over degrees 1-4, D >= 250: {sa:.3e} <= {TOL_ARG}"))
    out.append(("C2 |r_1| fixed to 1e-4", sm <= TOL_MOD, f"spread over degrees 1-4, D >= 250: {sm:.3e} <= {TOL_MOD}"))
    m4, a4 = res[("|r_1|", P, 4)][0], res[("arg r_1", P, 4)][0]
    q4, d4 = res[("paper-fit q", P, 4)][0], res[("paper-fit delta", P, 4)][0]
    for label, (qm, da), (qf, df) in (("C3 paper's row", PAPER, PAPER), ("C4 tuned profile's row", tun[0], tun[1])):
        ok = abs(m4 - qm) <= TOL_MOD and abs(a4 - da) <= TOL_ARG and abs(q4 - qf) <= TOL_MOD and abs(d4 - df) <= TOL_ARG
        out.append((label, ok, f"degree 4, D >= 250: |r_1| {m4:.6f} vs {qm} (diff {m4 - qm:+.2e}, tol {TOL_MOD}); arg r_1 {a4:+.5f} vs {da} "
                    f"(diff {a4 - da:+.2e}, tol {TOL_ARG}); paper-fit q {q4:.6f} vs {qf} (diff {q4 - qf:+.2e}), delta {d4:+.5f} vs {df} "
                    f"(diff {d4 - df:+.2e})"))
    return out


def xcheck_mp(rows, res, mutate):
    """the extrapolations of |r_nu| and arg r_nu (degrees 1-4, D >= 250) redone by mpmath's qr_solve on the unrounded ratios at 50
    digits; returns the largest difference from la.lstsq's value and the quantity it is at"""
    P = WINDOWS[0][0]
    sel = [r for r in rows if r["Dv"] >= 250]
    s = max(r["u_mp"] for r in sel)
    worst = (0.0, "")
    for nu in NUS:
        for kind, name in (("mod", f"|r_{nu}|"), ("arg", f"arg r_{nu}")):
            ys = [r[kind + "_mp"][nu] for r in sel]
            if mutate == "xcheck_bump" and nu == 1 and kind == "mod":
                ys[-1] = ys[-1] * (1 + mp.mpf("1e-6"))
            for deg in DEGS:
                A = mp.matrix(len(sel), deg + 1)
                for i, r in enumerate(sel):
                    for j in range(deg + 1):
                        A[i, j] = (r["u_mp"] / s) ** j
                x, _ = mp.qr_solve(A, mp.matrix(ys))
                d = abs(float(x[0]) - res[(name, P, deg)][0])
                if d > worst[0]:
                    worst = (d, f"{name} degree {deg}")
    return worst


def holdout(rows):
    """post hoc: each state whose harmonics above released_to < 23 are held, predicted from a degree 3 and a degree 4 fit through the
    other states (D >= 250); prints prediction minus solved value for |r_nu| and arg r_nu"""
    held = [r for r in rows if r["rel"] < 23]
    print("\npost hoc, not a criterion: states with released_to < 23 predicted from the other states (la.lstsq, D >= 250); "
          "prediction - solved value")
    for h in held:
        rest = [r for r in rows if r is not h]
        u = np.array([r["u"] for r in rest])
        sc = u.max()
        out = []
        for nu in NUS:
            for kind, name in (("mod", f"|r_{nu}|"), ("arg", f"arg r_{nu}")):
                y = np.array([r[kind][nu] for r in rest])
                cell = []
                for deg in (3, 4):
                    c = la.lstsq(np.vander(u / sc, deg + 1), y, cov=False).x
                    cell.append(float(np.polyval(c, h["u"] / sc)) - h[kind][nu])
                out.append(f"{name} {cell[0]:+.1e}/{cell[1]:+.1e}")
        print(f"  D {h['D']} (released_to {h['rel']}), degree 3 / degree 4: " + "; ".join(out))


def tuned_at(A):
    """the tuned D = infinity profile's |r_nu|, arg r_nu and paper-fit (q, delta) at amplitude A: linear in A through the two data
    files (A = 2.71918 and 2.72), which differ by 8e-4 in A, so A of the table (2.7192053) is a 2.5e-5 step out of the pair"""
    (A1, r1, q1), (A2, r2, q2) = tuned_row(TUNED_B), tuned_row(TUNED)
    t = (A - A1) / (A2 - A1)
    lin = lambda x, y: x + t * (y - x)
    return ({nu: (lin(r1[nu][0], r2[nu][0]), lin(r1[nu][1], r2[nu][1])) for nu in NUS},
            (lin(q1[0], q2[0]), lin(q1[1], q2[1])))


# ------------------------------------------------------------------------------------------------------------------------
# planted truth

PLANT = {      # nu: (|r_nu|(u) coefficients m0..m3, arg r_nu(u) coefficients p0..p3), u = 1/n
    1: ((0.0551, 1.6, -150.0, 9000.0), (0.0985, -6.0, 700.0, -8.0e4)),
    3: ((0.0572, 1.0, -100.0, 6000.0), (0.0788, -2.0, 300.0, -2.0e4)),
    5: ((0.0574, 0.9, -90.0, 5000.0), (0.0748, -1.5, 250.0, -1.0e4)),
    7: ((0.0574, 0.8, -80.0, 4000.0), (0.0737, -1.2, 200.0, -1.0e4)),
}
THETA0 = mp.mpf("0.37")         # the gauge shift written into the planted table


def planted_F(u, theta0):
    """the planted harmonics F_k, k = 1..KMAX odd (mp complex), at u: F_1 = -i A(u), F_{nu+2} = F_nu m_nu(u) e^{i p_nu(u)}, then the
    theta shift theta0 (F_k e^{-i k theta0}); the shift is undone by the loader's gauge"""
    A = mp.mpf("2.7192") * (1 + 20 * u + 1500 * u * u)
    F = {1: mp.mpc(0, -A)}
    for nu in range(1, KMAX - 1, 2):
        mc, pc = PLANT[min(nu, 7)]
        m = sum(mp.mpf(c) * u ** j for j, c in enumerate(mc))
        p = sum(mp.mpf(c) * u ** j for j, c in enumerate(pc))
        F[nu + 2] = F[nu] * m * mp.expj(p)
    return {k: v * mp.expj(-k * theta0) for k, v in F.items()}


def write_planted(src, dst, mutate):
    """a table with the real one's D, released_to and M, whose harmonics are the planted ones"""
    with open(src) as fi, open(dst, "w", newline="") as fo:
        rd = csv.DictReader(fi)
        w = csv.writer(fo)
        w.writerow(["D", "k", "a_k_sqrt_n", "b_k_sqrt_n", "abs_sqrt_n", "released_to", "M", "state"])
        for r in rd:
            k = int(r["k"])
            if k > KMAX:
                continue
            D = Fraction(Decimal(r["D"]))
            u = 1 / (mp.mpf(D.numerator) / D.denominator - 2)
            F = planted_F(u, THETA0)[k]
            a, b = F.real, -F.imag
            if mutate == "bump_k3" and k == 3:
                a *= 1 + mp.mpf("1e-4")
            w.writerow([r["D"], k, mp.nstr(a, 30), mp.nstr(b, 30), mp.nstr(abs(F), 12), r["released_to"], r["M"], "planted"])


def plant_check(res, mutate):
    """recovery of the planted limits at degrees 3 and 4 (|r_nu|, arg r_nu) and 4 (paper fit), window D >= 250"""
    P = WINDOWS[0][0]
    F0 = planted_F(mp.mpf(0), mp.mpf(0))
    qd = paper_fit({k: complex(v) for k, v in F0.items()})
    print(f"\nplanted limits: " + "  ".join(f"|r_{nu}| {PLANT[nu][0][0]} arg {PLANT[nu][1][0]}" for nu in NUS)
          + f"; paper fit of the planted D = infinity harmonics q {qd[0]:.8f} delta {qd[1]:.8f}")
    ok = True
    print("recovery, error of the extrapolated limit (window D >= 250):")
    for nu in NUS:
        for kind, name, t in (("mod", f"|r_{nu}|", PLANT[nu][0][0]), ("arg", f"arg r_{nu}", PLANT[nu][1][0])):
            errs = [res[(name, P, d)][0] - t for d in DEGS]
            good = all(abs(e) <= TOL_PLANT_R for e in errs[2:])
            ok &= good
            print(f"  {name:<10s} deg 1-4: " + " ".join(f"{e:+.2e}" for e in errs) + f"   degrees 3, 4 within {TOL_PLANT_R}: "
                  f"{'PASS' if good else 'FAIL'}")
    for name, t in (("paper-fit q", qd[0]), ("paper-fit delta", qd[1])):
        if (name, P, 4) not in res:
            print(f"  {name:<16s} not computed under this mutation")
            continue
        errs = [res[(name, P, d)][0] - t for d in DEGS]
        good = abs(errs[3]) <= TOL_PLANT_QD
        ok &= good
        print(f"  {name:<16s} deg 1-4: " + " ".join(f"{e:+.2e}" for e in errs) + f"   degree 4 within {TOL_PLANT_QD}: {'PASS' if good else 'FAIL'}")
    return ok


def main():
    mp.mp.dps = DPS
    src = args.table
    if args.plant:
        import tempfile
        d = args.outdir or tempfile.mkdtemp(prefix="planted_")
        os.makedirs(d, exist_ok=True)
        dst = os.path.join(d, "planted_table.csv")
        write_planted(src, dst, args.mutate)
        print(f"planted table: {dst} (gauge shift {THETA0}; the loader and fits below are the ones of the real run)")
        src = dst
    tab = load_table(src)
    shown = os.path.relpath(os.path.realpath(src), os.path.join(HERE, "..", ".."))
    print(f"table {src if shown.startswith('..') else shown}: {len(tab)} states, D {min(e['D'] for e in tab.values())} to {max(e['D'] for e in tab.values())}, "
          f"harmonics k <= {KMAX}; mutation: {args.mutate or 'none'}")
    rows, worst = per_state(tab, args.mutate, args.crosscheck)
    print_states(rows)
    if args.csv:
        with open(args.csv, "w") as fo:
            fo.write("D,n,released_to,F1_abs," + ",".join(f"mod_r{nu},arg_r{nu}" for nu in NUS) + ",paper_q,paper_delta\n")
            for r in rows:
                fo.write(f"{r['D']},{int(Fraction(Decimal(r['D'])) - 2)},{r['rel']},{r['F1']:.12e}," + ",".join(
                    f"{r['mod'][nu]:.15e},{r['arg'][nu]:.15e}" for nu in NUS) + f",{r['q']:.15e},{r['d']:.15e}\n")
    if args.crosscheck:
        print(f"\ncrosscheck: largest |paper fit by Gauss-Newton on la.lstsq - scipy least_squares| over the states: {worst:.2e}")
    res = fits(rows, with_paper=args.mutate != "nogauge")
    print_fits(res)

    if not args.plant:
        holdout(rows)
    ok = True
    if args.crosscheck:
        d, where = xcheck_mp(rows, res, args.mutate)
        good = d <= TOL_XCHECK
        ok &= good
        print(f"\ncheck (crosscheck, la.lstsq against mpmath qr_solve on the unrounded ratios, 50 digits): largest difference of an "
              f"extrapolated limit over |r_nu|, arg r_nu, degrees 1-4, D >= 250: {d:.2e} at {where}; <= {TOL_XCHECK}: "
              f"{'PASS' if good else 'FAIL'}")
    if args.plant:
        ok = plant_check(res, args.mutate)
        print(f"\ncheck (planted recovery): {'PASS' if ok else 'FAIL'}")
        sa, sm = spread(res, "arg r_1", WINDOWS[0][0], DEGS), spread(res, "|r_1|", WINDOWS[0][0], DEGS)
        print(f"control, not in the exit status: C1 and C2 on the planted table (degree 1 is biased by design there): spread of arg r_1 "
              f"{sa:.2e} -> C1 {'PASS' if sa <= TOL_ARG else 'FAIL'}; spread of |r_1| {sm:.2e} -> C2 {'PASS' if sm <= TOL_MOD else 'FAIL'}")
    P = WINDOWS[0][0]
    args_ = [res[("arg r_1", P, d)][0] for d in DEGS]
    ori = all(v > 0 for v in args_)
    print(f"check (orientation): arg r_1 at D = infinity, degrees 1-4 (D >= 250): " + ", ".join(f"{v:+.5f}" for v in args_)
          + f"; all positive: {'PASS' if ori else 'FAIL'}")
    ok &= ori
    if not args.plant and args.mutate != "nogauge":
        _, tuned_r, tuned_qd = tuned_row()
        tun = (tuned_r[1], tuned_qd)
        print(f"\nrows kept apart: paper (q, delta) = {PAPER}; tuned profile |r_1| {tuned_r[1][0]} arg {tuned_r[1][1]} "
              f"(paper's procedure on it: q {tuned_qd[0]} delta {tuned_qd[1]})")
        for label, good, text in verdict(res, tun)[1:]:
            print(f"check ({label}): {text}: {'PASS' if good else 'FAIL'}")
            ok &= good
        print("\nhigher ratios against the tuned D = infinity profile at A = 2.72 (degree 4, D >= 250; not criteria):")
        for nu in NUS[1:]:
            tm, ta = tuned_r[nu]
            m4, a4 = res[(f"|r_{nu}|", P, 4)][0], res[(f"arg r_{nu}", P, 4)][0]
            print(f"  nu {nu}: |r| {m4:.6f} vs {tm} (diff {m4 - tm:+.2e}); arg {a4:+.5f} vs {ta} (diff {a4 - ta:+.2e}); "
                  f"spread d1-4: {spread(res, f'|r_{nu}|', P, DEGS):.2e}, {spread(res, f'arg r_{nu}', P, DEGS):.2e}")
        A4 = res[("A = |F_1|", P, 4)][0]
        tr, tqd = tuned_at(A4)
        print(f"\npost hoc, not a criterion: the tuned profile at the table's own A = |F_1|(infinity) = {A4:.8f} (degree 4, D >= 250; degrees "
              f"1-4 span {spread(res, 'A = |F_1|', P, DEGS):.1e}), linear in A between the files at A = 2.71918 and 2.72:")
        for nu in NUS:
            m4, a4 = res[(f"|r_{nu}|", P, 4)][0], res[(f"arg r_{nu}", P, 4)][0]
            print(f"  nu {nu}: |r| {m4:.7f} vs {tr[nu][0]:.7f} (diff {m4 - tr[nu][0]:+.1e}); arg {a4:+.6f} vs {tr[nu][1]:+.6f} (diff "
                  f"{a4 - tr[nu][1]:+.1e})")
        print(f"  paper's procedure: q {res[('paper-fit q', P, 4)][0]:.7f} vs {tqd[0]:.7f} (diff {res[('paper-fit q', P, 4)][0] - tqd[0]:+.1e}); "
              f"delta {res[('paper-fit delta', P, 4)][0]:.7f} vs {tqd[1]:.7f} (diff {res[('paper-fit delta', P, 4)][0] - tqd[1]:+.1e})  "
              "(the tuned files print |r| to 6 digits and arg r to 5, so a diff below 1e-6 / 1e-5 is not resolved)")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
