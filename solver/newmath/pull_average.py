#!/usr/bin/env python3
"""pull_average.py: how much of the background carries R, the factor between the first pair's swing and the echo's frequency (notes/PULL_AVERAGE.md, #1326).

R = (d ln Im L / de) / (d ln omega^2 / de) = Im a1 / (Im L0 * 2 omega1 / omega) of the first pair of solution k at D = infinity (notes/PULL_STRENGTH.md), e = 1/(D - 2).
The operator is dot_slope.py's (mode_finite.py's pencil on the state's own series), with every background series (Y, Z, E, c, uE, W, B, G) multiplied by 1 for the harmonics |h| <= H and
by 0 above.  The cut is applied in A(e, x0 + e x1) at each e, with the solved x1 = dx/de, so the cut operator's e-derivative is a1 = -psi^H d/de A_H(e, x0 + e x1) v / psi^H v.  The root
of the cut pencil is continued from the solved one by lowering the weight t of the cut harmonics from 1 to 0 (secant predictor, step halved when the root is more than TOL (0.04) from the prediction or the residual is above 1e-8).
Inputs that come from the solved state: omega, omega1 (the background's), the start root of the continuation, and x1.  float64 only.

    pull_average.py harmonics STATE [--J= --M= --H=all,12,8,4,2,0 --guess=RE,IM --csv=FILE --mutate=x1|cutx1]
        one row per H: Re and Im of L0 and a1, omega, omega1, d ln omega^2/de, R; written to --csv (rows are appended).  The first pair is the root near --guess, else the second
        eigenvalue of pull_strength.py's first_guess.  --mutate=x1 scales x1 by 1.01, which the check of `check` must see.
    pull_average.py terms STATE [--J= --M= --H=all,8,4,2,0 --csv=FILE --mutate=maskres]
        the same a1 split by the term of the equations that carries e (pull_strength.py's dw, uez, pz, e2, e3), each into its explicit part and the part by the background's
        change; the operator of the mode is applied by pull_strength.Field with the cut on the series of the mode's operator only, the response x1 of each term is the uncut one.
        The terms' sum must equal `harmonics` at the same H (1e-6 of Im a1 at the cut, else exit 1); --mutate=maskres cuts the background's own residual too, which must break the sum.
    pull_average.py check STATE [--J= --M=]                the H = all row against pull_strength_terms.csv at the same block (bar 2e-5 relative in Im a1), and H = 2 L (every harmonic kept) against H = all
                                                           (bar 1e-9, same start shift); exit 1 when one fails (--mutate=x1 must fail the first)
    pull_average.py roots STATE --H=0 --shifts="RE,IM;RE,IM" [--n=8 --reach=0.5 --J= --M= --csv=FILE]
        the cut pencil at t = 0 (no continuation): the n roots nearest each shift by shift-and-invert Arnoldi, and for those within reach of the shift their L, residual, Im a1 and R;
        each row names its shift.  Tests whether the continued root of `harmonics` is the root of the cut pencil that belongs to the first pair.
    pull_average.py collect CSV...                         pull_average_harmonics.csv from the CSVs of `harmonics` (--csv)
    pull_average.py collect_terms CSV...                   pull_average_terms.csv from the CSVs of `terms` (--csv)
    pull_average.py collect_roots CSV...                   pull_average_roots.csv from the CSVs of `roots` (--csv)
    pull_average.py collect_pairs CSV...                   pull_average_pairs.csv from the CSVs of `harmonics` run with --guess at a stored pair (file name n6_pairP_...)
    pull_average.py bar                                    R(H) against R(all) of the same block and the solved R (pull_strength.csv), per k, as a markdown table; exit 1
                                                           when R(all) misses the solved R by more than 0.02 at any k (a block that is not converged)
    pull_average.py bar --mutate=all                       moves R(all) of the first k by 0.05, which must make `bar` exit 1
    pull_average.py terms_table                            pull_average_terms.csv as a markdown table: Im L0 and Im a1 by term at each H
    pull_average.py closed [--mutate=dot2]                 writes pull_average_closed.csv (not with --mutate): Im L of the first tone with growth >= 1.9 above the front tone of the closed curve alone
                                                           (mode_tones_lead_K.csv) against the solved Im L0 (pull_strength.csv) and the tone averaged from the solved state
                                                           (mode_tones_table.csv); --mutate=dot2 takes the second tone, which must change every Im L by about 1

STATE is nK.txt at D = infinity (I1326-slopeproof-sprite/states of choptuik-large-d-raw2; k = 8 to 10 also as the M 41 states of I1326-law-mm5/law_states.tar.xz of choptuik-large-d-raw)."""
import csv
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_argv = sys.argv
sys.argv = sys.argv[:1]
import dot_slope as D  # noqa: E402

sys.argv = _argv
F = D.F
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPT.get("mutate", "")
D.MUT = ""
say = D.say
SUM_MISS = []
DT_MIN = 1 / 2048
TOL = float(OPT.get("tol", 0.04))
CUT = {"H": None, "t": 0.0}
_series = F.State.series


def cut_series(s, J=None):
    """State.series with the harmonics |h| > CUT['H'] weighted by CUT['t'] (0 = cut away); H = None keeps everything"""
    bg = _series(s, J)
    H = CUT["H"]
    if H is None:
        return bg
    w = np.where(np.abs(np.arange(-s.L, s.L + 1)) <= H, 1.0, CUT["t"])
    return {k: v * w[None, :] for k, v in bg.items()}


F.State.series = cut_series


def set_cut(H, t=0.0):
    CUT["H"], CUT["t"] = H, t


def residual(A, L, v):
    return float(np.linalg.norm(A @ v + L * v))


def first_pair(b, guess):
    """the root of the uncut pencil next to guess, with its vectors"""
    set_cut(None)
    A = b.A(0.0, b.x0)
    L, v, psi = D.eigen(A, guess)
    return L, v, psi, residual(A, L, v)


def track(A, lam, v=None):
    """(L, v, psi) next to lam by inverse iteration at the one shift lam"""
    rng = np.random.default_rng(1)
    v = rng.standard_normal(len(A)) + 0j if v is None else v
    psi = rng.standard_normal(len(A)) + 0j
    Q = A.copy()
    Q[np.diag_indices_from(Q)] += lam
    lu = D.sl.lu_factor(Q, check_finite=False, overwrite_a=True)
    for _ in range(4):
        v = D.sl.lu_solve(lu, v, check_finite=False)
        v /= np.linalg.norm(v)
        psi = D.sl.lu_solve(lu, psi, trans=2, check_finite=False)
        psi /= np.linalg.norm(psi)
    return -np.vdot(psi, A @ v) / np.vdot(psi, v), v, psi


def cut_root(b, H, lam, dt0=0.02):
    """root of the pencil cut at |h| <= H, continued from the uncut root lam by the weight t of the cut harmonics, 1 to 0, with a secant predictor; a step is taken when the root is within
    TOL of the prediction and its residual is below 1e-8, else halved, and a step that agrees to TOL / 4 doubles the next one; (L, v, psi, residual, steps, builds)"""
    t, dt, steps, builds, prev = 1.0, dt0, 0, 0, None
    while t > 0:
        tn = max(0.0, t - dt)
        pred = lam if prev is None else lam + (lam - prev[0]) / (t - prev[1]) * (tn - t)
        set_cut(H, tn)
        A = b.A(0.0, b.x0)
        builds += 1
        L, v, psi = track(A, pred)
        L, v, psi = track(A, L, v)
        res = residual(A, L, v)
        miss = abs(L - pred)
        if miss < TOL and res < 1e-8:
            prev, lam, t, steps = (lam, t), L, tn, steps + 1
            say(f"  H {H} t {tn:.4f} L {L.real:.6f} {L.imag:+.6f}i residual {res:.1e}")
            if miss < TOL / 4:
                dt *= 2
            continue
        dt /= 2
        if dt < DT_MIN:
            raise SystemExit(f"H {H}: the root next to {lam:.6f} could not be followed below t = {t:.4f} (the step to {tn:.4f} gave {L:.6f} for the prediction {pred:.6f}, residual {res:.1e})")
    return L, v, psi, res, steps, builds


def a1_of(b, v, psi, x1):
    """the cut operator's e-derivative along x0 + e x1, at the cut already set"""
    acc = D.diff1(lambda e: b.A(e, b.x0 + e * x1) @ v, D.H1)
    return -np.vdot(psi, acc) / np.vdot(psi, v)


def parse_H(text):
    return [None if h == "all" else int(h) for h in text.split(",")]


def start_guess(b):
    from pull_strength import first_guess
    return first_guess(b.sol)


HEAD = ["solution", "J", "M", "H", "steps", "L0_re", "L0_im", "a1_re", "a1_im", "omega0", "omega1", "dln_omega2_de", "dln_ImL_de", "R", "eig_residual", "mutate", "state_sha256_16"]


def harmonics():
    path = ARGS[1]
    J, M = int(OPT.get("J", 80)), int(OPT.get("M", 21))
    t0 = time.time()
    b = D.Back(path, J, M)
    set_cut(None)
    x1 = b.x1()
    if MUT == "x1":
        x1 = x1 * 1.01
    guess = complex(*[float(v) for v in OPT["guess"].split(",")]) if "guess" in OPT else start_guess(b)
    L, v, psi, res = first_pair(b, guess)
    say(f"{b.name} J {b.J} M {b.M}: omega {b.omega:.10f} omega1 {x1[-1]:+.6f}, first pair {L:.8f} (guess {guess:.4f}, residual {res:.1e})  [{time.time() - t0:.0f} s]")
    lam_full, rows = L, []
    for H in parse_H(OPT.get("H", "all,12,8,4,2,0")):
        if H is None:
            Lh, vh, ph, resh, steps = L, v, psi, res, 0
            set_cut(None)
        else:
            Lh, vh, ph, resh, steps, _ = cut_root(b, H, lam_full)
            set_cut(H, 0.0)
        a = a1_of(b, vh, ph, x1)
        dln = 2 * x1[-1] / b.omega
        R = a.imag / (Lh.imag * dln)
        rows.append([b.sol, b.J, b.M, "all" if H is None else H, steps, f"{Lh.real:.9f}", f"{Lh.imag:.9f}", f"{a.real:.6f}", f"{a.imag:.6f}", f"{b.omega:.10f}", f"{x1[-1]:.6f}", f"{dln:.5f}",
                     f"{a.imag / Lh.imag:.5f}", f"{R:.5f}", f"{resh:.1e}", MUT, b.sha])
        say(",".join(str(c) for c in rows[-1]) + f"  [{time.time() - t0:.0f} s]")
        if "csv" in OPT:
            new = not os.path.exists(OPT["csv"])
            with open(OPT["csv"], "a", newline="") as h:
                w = csv.writer(h, lineterminator="\n")
                if new:
                    w.writerow(HEAD)
                w.writerow(rows[-1])
    set_cut(None)
    return rows


def near_roots(A, sigma, n):
    """the n roots L of (A + L) v = 0 nearest sigma, by shift-and-invert Arnoldi (one LU of A + sigma)"""
    import scipy.sparse.linalg as sla
    N = len(A)
    Q = A.copy()
    Q[np.diag_indices_from(Q)] += sigma
    lu = D.sl.lu_factor(Q, check_finite=False, overwrite_a=True)
    inv = sla.LinearOperator((N, N), matvec=lambda x: -D.sl.lu_solve(lu, x, check_finite=False), dtype=complex)
    op = sla.LinearOperator((N, N), matvec=lambda x: -(A @ x), dtype=complex)
    w = sla.eigs(op, k=n, sigma=sigma, OPinv=inv, which="LM", return_eigenvectors=False, v0=np.random.default_rng(1).standard_normal(N) + 0j, ncv=max(2 * n + 1, 20))
    return sorted(w, key=lambda z: abs(z - sigma))


def roots():
    path = ARGS[1]
    J, M = int(OPT.get("J", 60)), int(OPT.get("M", 17))
    H = None if OPT.get("H", "0") == "all" else int(OPT.get("H", "0"))
    n = int(OPT.get("n", 8))
    reach = float(OPT.get("reach", 0.5))
    t0 = time.time()
    b = D.Back(path, J, M)
    set_cut(None)
    x1 = b.x1()
    set_cut(H, 0.0)
    A = b.A(0.0, b.x0)
    dln = 2 * x1[-1] / b.omega
    for sh in OPT["shifts"].split(";"):
        g = complex(*[float(v) for v in sh.split(",")])
        found = near_roots(A, g, n)
        say(f"shift {g:.4f}: {n} nearest roots " + " ".join(f"{z.real:.4f}{z.imag:+.4f}i" for z in found) + f"  [{time.time() - t0:.0f} s]")
        for z in found:
            if abs(z - g) > reach:
                continue
            L, v, psi = D.eigen(A, z)
            res = residual(A, L, v)
            a = a1_of(b, v, psi, x1) if res < 1e-8 else complex("nan")
            row = [b.sol, b.J, b.M, "all" if H is None else H, f"{g.real:.6f}", f"{g.imag:.6f}", f"{L.real:.9f}", f"{L.imag:.9f}", f"{a.imag:.6f}", f"{a.imag / (L.imag * dln):.5f}", f"{res:.1e}", b.sha]
            say(",".join(str(c) for c in row) + f"  [{time.time() - t0:.0f} s]")
            if "csv" in OPT:
                new = not os.path.exists(OPT["csv"])
                with open(OPT["csv"], "a", newline="") as h:
                    w = csv.writer(h, lineterminator="\n")
                    if new:
                        w.writerow(RHEAD)
                    w.writerow(row)
    set_cut(None)


RHEAD = ["solution", "J", "M", "H", "shift_re", "shift_im", "L0_re", "L0_im", "a1_im", "R", "eig_residual", "state_sha256_16"]


def masked(f, H):
    """a copy of the series of Field f, cut at |h| <= H, and the toeplitz forms rebuilt"""
    w = np.where(np.abs(np.arange(-f.L, f.L + 1)) <= H, 1.0, 0.0)[None, :]
    g = object.__new__(type(f))
    g.__dict__.update(f.__dict__)
    for name in ("Y", "Z", "E", "c", "uE", "W", "B", "G"):
        setattr(g, name, getattr(f, name) * w)
    g.TY, g.TZ, g.TE, g.Tc, g.TuE, g.TG, g.TW, g.TB = (g.toep(getattr(g, n)) for n in ("Y", "Z", "E", "c", "uE", "G", "W", "B"))
    return g


def terms():
    import pull_strength as P
    path = ARGS[1]
    J, M = int(OPT.get("J", 60)), int(OPT.get("M", 17))
    t0 = time.time()
    b = D.Back(path, J, M)
    set_cut(None)
    guess = complex(*[float(v) for v in OPT["guess"].split(",")]) if "guess" in OPT else start_guess(b)
    L, v, psi, res = first_pair(b, guess)
    Fe = {n: D.diff1(lambda e: P.Field(b, b.x0, e, {n: 1}).residual(), D.H1) for n in P.TERMS}
    _, Jm = b.cv(0.0).res(b.x0, True)
    sol = np.linalg.solve(Jm, -np.array([Fe[n] for n in P.TERMS]).T)
    x1 = {n: sol[:, i] for i, n in enumerate(P.TERMS)}
    x1all = sum(x1.values())
    say(f"{b.name} J {b.J} M {b.M}: first pair {L:.8f}, x1 of the terms {time.time() - t0:.0f} s, omega1 {x1all[-1]:+.6f}")
    rows = []
    for H in parse_H(OPT.get("H", "all,8,4,2,0")):
        if H is None:
            Lh, vh, ph = L, v, psi
        else:
            Lh, vh, ph, resh, steps, _ = cut_root(b, H, L)
        cut = (lambda f: f) if H is None else (lambda f: masked(f, H))
        den = np.vdot(ph, vh)
        tot = 0
        for n in P.TERMS:
            def ex(e):
                f = P.Field(b, b.x0, e, {n: 1})
                return (f if MUT == "maskres" else cut(f)).apply(vh)
            explicit = D.diff1(ex, D.H1)
            back = D.diff1(lambda h: cut(P.Field(b, b.x0 + h * x1[n], 0.0, {})).apply(vh), D.H1)
            u, w = -np.vdot(ph, explicit) / den, -np.vdot(ph, back) / den
            tot += u + w
            rows.append([b.sol, b.J, b.M, "all" if H is None else H, n, f"{Lh.real:.9f}", f"{Lh.imag:.9f}", f"{u.imag:.5f}", f"{w.imag:.5f}", f"{(u + w).imag:.5f}", f"{x1[n][-1]:.6f}", MUT, b.sha])
            say(",".join(str(c) for c in rows[-1]) + f"  [{time.time() - t0:.0f} s]")
        set_cut(None if H is None else H, 0.0)
        ref = a1_of(b, vh, ph, x1all)
        set_cut(None)
        rows.append([b.sol, b.J, b.M, "all" if H is None else H, "sum", f"{Lh.real:.9f}", f"{Lh.imag:.9f}", "", "", f"{tot.imag:.5f}", f"{x1all[-1]:.6f}", MUT, b.sha])
        miss = abs(tot.imag / ref.imag - 1)
        say(f"  H {H}: sum of terms Im a1 {tot.imag:.5f}, harmonics' Im a1 {ref.imag:.5f}, relative miss {miss:.1e} (bar 1e-6)  [{time.time() - t0:.0f} s]")
        SUM_MISS.append(miss)
        if "csv" in OPT:
            new = not os.path.exists(OPT["csv"])
            with open(OPT["csv"], "a", newline="") as h:
                w = csv.writer(h, lineterminator="\n")
                if new:
                    w.writerow(THEAD)
                w.writerows(rows[-len(P.TERMS) - 1:])
    return rows


THEAD = ["solution", "J", "M", "H", "term", "L0_re", "L0_im", "explicit_im", "background_im", "a1_im", "omega1_of_term", "mutate", "state_sha256_16"]


def stored(sol, J, M):
    """Im a1 and R of the first pair at this block in pull_strength_terms.csv (term all), None when it has no such block"""
    import pull_strength as P
    for r in P.read_here("pull_strength_terms.csv"):
        if (int(r["solution"]), int(r["J"]), int(r["M"]), r["term"]) == (sol, J, M, "all"):
            return float(r["explicit_im"]) + float(r["background_im"]), float(r["L0_im"]), float(r["omega1_of_term"]), float(r["omega0"])
    return None


def check():
    path = ARGS[1]
    J, M = int(OPT.get("J", 80)), int(OPT.get("M", 21))
    bad = 0

    def ck(name, ok, msg):
        nonlocal bad
        bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] {name}: {msg}")

    b = D.Back(path, J, M)
    set_cut(None)
    x1 = b.x1() * (1.01 if MUT == "x1" else 1.0)
    g0 = start_guess(b)
    L, v, psi, res = first_pair(b, g0)
    a = a1_of(b, v, psi, x1)
    ref = stored(b.sol, b.J, b.M)
    if ref is None:
        ck("H = all against pull_strength_terms.csv", False, f"no row for solution {b.sol}, block ({b.J}, {b.M})")
    else:
        miss = abs(a.imag / ref[0] - 1)
        ck("H = all against pull_strength_terms.csv", miss < 2e-5, f"Im a1 {a.imag:.5f} against {ref[0]:.5f}, relative miss {miss:.1e} (bar 2e-5); Im L0 {L.imag:.8f} against {ref[1]:.8f}")
    set_cut(2 * b.M + 4, 1.0)
    A = b.A(0.0, b.x0)
    L2, v2, p2 = D.eigen(A, g0)
    a2 = a1_of(b, v2, p2, x1)
    miss = max(abs(L2 - L), abs(a2 - a))
    ck("every harmonic kept equals H = all", miss < 1e-9, f"|dL|, |da1| largest {miss:.1e} (bar 1e-9, same start shift)")
    set_cut(None)
    say("PASS" if not bad else f"{bad} FAILED")
    return bad


def collect():
    rows = []
    for f in ARGS[1:]:
        with open(f) as h:
            rows += list(csv.DictReader(h))
    rows.sort(key=lambda r: (int(r["solution"]), int(r["J"]), int(r["M"]), 10 ** 6 if r["H"] == "all" else int(r["H"])))
    with open(os.path.join(HERE, "pull_average_harmonics.csv"), "w", newline="") as h:
        w = csv.DictWriter(h, HEAD, lineterminator="\n")
        w.writeheader()
        w.writerows({k: r[k] for k in HEAD} for r in rows)
    say(f"{len(rows)} rows")


def collect_terms():
    rows = []
    for f in ARGS[1:]:
        with open(f) as h:
            rows += list(csv.DictReader(h))
    rows.sort(key=lambda r: (int(r["solution"]), int(r["J"]), int(r["M"]), 10 ** 6 if r["H"] == "all" else int(r["H"])))
    with open(os.path.join(HERE, "pull_average_terms.csv"), "w", newline="") as h:
        w = csv.DictWriter(h, THEAD, lineterminator="\n")
        w.writeheader()
        w.writerows({k: r[k] for k in THEAD} for r in rows)
    say(f"{len(rows)} rows")


def collect_roots():
    rows = []
    for f in ARGS[1:]:
        with open(f) as h:
            rows += list(csv.DictReader(h))
    rows.sort(key=lambda r: (int(r["solution"]), 10 ** 6 if r["H"] == "all" else int(r["H"]), int(r["J"]), float(r["shift_re"])))
    with open(os.path.join(HERE, "pull_average_roots.csv"), "w", newline="") as h:
        w = csv.DictWriter(h, RHEAD, lineterminator="\n")
        w.writeheader()
        w.writerows({k: r[k] for k in RHEAD} for r in rows)
    say(f"{len(rows)} rows")


def read_here(name):
    with open(os.path.join(HERE, name)) as h:
        return list(csv.DictReader(h))


def collect_pairs():
    import re
    rows = []
    for f in ARGS[1:]:
        pair = int(re.search(r"pair(\d+)", os.path.basename(f)).group(1))
        with open(f) as h:
            rows += [dict(r, pair=pair) for r in csv.DictReader(h)]
    rows.sort(key=lambda r: (int(r["solution"]), r["pair"], 10 ** 6 if r["H"] == "all" else int(r["H"])))
    cols = ["solution", "pair"] + [c for c in HEAD if c != "solution"]
    with open(os.path.join(HERE, "pull_average_pairs.csv"), "w", newline="") as h:
        w = csv.DictWriter(h, cols, lineterminator="\n")
        w.writeheader()
        w.writerows({k: r[k] for k in cols} for r in rows)
    say(f"{len(rows)} rows")


def bar():
    """R(H) against R(all) of the same block and against the solved R of pull_strength.csv, per k"""
    solved = {int(r["solution"]): float(r["R"]) for r in read_here("pull_strength.csv")}
    rows = [r for r in read_here("pull_average_harmonics.csv") if r["mutate"] == ""]
    ks = sorted({int(r["solution"]) for r in rows})
    out = ["| k | R solved | R(all) | R(24, 20 or 16) − R(all) | R(12) − R(all) | R(8) − R(all) | R(0) − R solved |", "|---|---|---|---|---|---|---|"]
    bad, fails = 0, []
    for k in ks:
        R = {r["H"]: float(r["R"]) for r in rows if int(r["solution"]) == k}
        if "--mutate=all" in sys.argv and k == ks[0]:
            R["all"] += 0.05
        top = next((h for h in ("20", "16") if h in R), None)
        d = lambda h: f"{R[h] - R['all']:+.4f}" if h in R else ""
        off = abs(R["all"] - solved[k]); bad += off > 0.02
        fails.append(f"{'FAIL' if off > 0.02 else 'ok  '} k {k}: R(all) is {off:.4f} from the solved R (bar 0.02)")
        out.append(f"| {k} | {solved[k]:.4f} | {R['all']:.4f} | {d(top) if top else ''} | {d('12')} | {d('8')} | {R['0'] - solved[k]:+.4f} |" if "0" in R else
                   f"| {k} | {solved[k]:.4f} | {R['all']:.4f} | {d(top) if top else ''} | {d('12')} | {d('8')} | |")
    print("\n".join(out + [""] + fails))
    return bad


def terms_table():
    rows = [r for r in read_here("pull_average_terms.csv") if r["mutate"] == ""]
    print("| H | Im L0 | dw | uez | pz | e2 | sum |\n|---|---|---|---|---|---|---|")
    for H in dict.fromkeys(r["H"] for r in rows):
        t = {r["term"]: r for r in rows if r["H"] == H}
        print(f"| {H} | {float(t['dw']['L0_im']):.4f} | " + " | ".join(f"{float(t[n]['a1_im']):.2f}" for n in ("dw", "uez", "pz", "e2", "sum")) + " |")


def closed():
    def rd(name):
        with open(os.path.join(HERE, name)) as h:
            return list(csv.DictReader(h))
    solved = {int(r["solution"]): float(r["L0_im"]) for r in rd("pull_strength.csv")}
    avg = {int(r["solution"]): r for r in rd("mode_tones_table.csv") if r["dot"] == "1"}
    rows = []
    for k in (6, 10, 20, 50):
        tones = rd(f"mode_tones_lead_{k}.csv")
        dots = [t for t in tones[1:] if float(t["lam_im"]) > 0 and float(t["growth"]) >= 1.9]
        t = dots[1 if MUT == "dot2" else 0]
        w = float(t["omega"])
        row = dict(solution=k, J=t["J"], omega=f"{w:.9f}", closed_growth=t["growth"], closed_ImL=t["im_L"],
                   solved_ImL=f"{solved[k]:.9f}" if k in solved else "", state_averaged_ImL="", state_averaged_growth="", mutate=MUT)
        if k in avg:
            row["state_averaged_ImL"] = f"{float(avg[k]['freq_averaged']) - w:.6f}"
            row["state_averaged_growth"] = avg[k]["growth_averaged"]
        rows.append(row)
        say(f"k {k}: closed curve growth {float(t['growth']):.4f} Im L {float(t['im_L']):.4f}; solved Im L0 {row['solved_ImL'] or '-'}; averaged from the solved state {row['state_averaged_ImL'] or '-'}")
    if MUT == "":
        with open(os.path.join(HERE, "pull_average_closed.csv"), "w", newline="") as h:
            w = csv.DictWriter(h, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else ""
    if cmd == "harmonics":
        harmonics()
    elif cmd == "terms":
        terms()
        sys.exit(1 if max(SUM_MISS) > 1e-6 else 0)
    elif cmd == "check":
        sys.exit(1 if check() else 0)
    elif cmd == "collect":
        collect()
    elif cmd == "roots":
        roots()
    elif cmd == "collect_terms":
        collect_terms()
    elif cmd == "collect_roots":
        collect_roots()
    elif cmd == "collect_pairs":
        collect_pairs()
    elif cmd == "bar":
        sys.exit(1 if bar() else 0)
    elif cmd == "terms_table":
        terms_table()
    elif cmd == "closed":
        closed()
    else:
        sys.exit(__doc__)
