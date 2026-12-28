#!/usr/bin/env python3
"""limit_left.py: what limit_next.py leaves over at finite D, with the terms that can be derived (#1326, notes/LIMIT_CURVE_LEFT.md).

n = D - 2, omega = 2 pi/Delta, nu = omega^2/n.  limit_next.py takes the tail's cone coefficient from the heat-form equation f_s + (2 s/n) f_ss = f_ll, 2F1(-i w/2, 1/2 - i w/2; n/2; z).
The exact linear tail of the equations of series_state_check.py (E = 0, c = 1) is the wave equation in n + 1 space dimensions: Z has 2F1(1 + i w/2, 3/2 + i w/2; (n+3)/2; n u)
and Y = u Z (1 + i w/(1 - n)) on the growing branch at the center, u Z at the cone.  The zigzag's amplitude is a coefficient of Y, so the cone coefficient has to be the
one of Y.  Against the heat form it adds to Im L (radians, the sine factor left out because limit_next puts its n pi/2 in the pole's residue)

    tail_shift = Im[ln Gamma((n+3)/2) - ln Gamma(n/2 + i w) - ln Gamma(n/2) + ln Gamma(n/2 + 1/2 + i w) + ln(1 + i w/(n-1))] less its limit n -> infinity  =  2 w/n + O(w/n^2),

formal: the amplitude of the growing branch has no phase of its own in the middle of the path (checked for a constant C: its amplitude is real to 1/w^2).  Nothing is derived for the
real part: the powers of n of the Gamma factors need the amplitude of the growing branch along the whole center, which limit_next.py has not got either.

    limit_left.py check [--mutate=cn|order|ke|conv|sign|ak]   audits of the derivation on exact hypergeometric functions; exit 1 when one fails
    limit_left.py table [--csv=data/limit_left.csv] [--var=Y|Z|phi]   limit_next.py's table with tail_shift added to the phase condition
    limit_left.py leftover [--csv=data/limit_left_terms.csv]   a_k and b at D = infinity as terms
    limit_left.py gaps STATE ...                           the leftovers of stored states (limit_meas.py's numbers) and what each term does to them
    limit_left.py shape [--g=g0,s1,B,s2] STATE ...             the same gaps with the center's C^2 - 1 lowered by the fraction g(S)/n (a diagnostic, not a term)
    limit_left.py center STATE D S ... [--v]               <c>(S) of a stored state against the closed form, g(S), and its drift in theta (needs python-flint; --v keeps the series in v: S up to 3, minutes)

Needs scipy and mpmath (check); no long double.  Run from this folder; STATE files are the text states of the series solver, named s<k>_D<D>_...
"""
import math
import sys

import os

import numpy as np
from scipy.optimize import brentq
from scipy.special import loggamma

import limit_next as N

MUT = next((a.split("=")[1] for a in sys.argv if a.startswith("--mutate=")), "")
HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
BIG = 1e7
VAR = next((a.split("=")[1] for a in sys.argv if a.startswith("--var=")), "Y")
BASE = N.balance


def tail_shift(w, n, var=None):
    """derived change of Im L (radians) when the tail's cone coefficient is that of the variable var of the exact tail (Y, the one of the zigzag's amplitude; Z; phi, the wave equation's field),
    less its value at n = infinity"""
    var = VAR if var is None else var

    def f(n):
        m = n / 2; g = loggamma(m + .5 + 1j * w) - loggamma(m + 0j)
        g += {"Y": loggamma(m + 1.5 + 0j) - loggamma(m + 1j * w), "Z": loggamma(m + 1.5 + 0j) - loggamma(m + 1j * w), "phi": loggamma(m + .5 + 0j) - loggamma(m + 1 + 1j * w)}[var]
        c = np.log(1 + 1j * w / (n - 1)).imag if var == "Y" and MUT != "conv" else 0
        return (g.imag + c) * (-1 if MUT == "sign" else 1)
    return 0.0 if n >= BIG else f(n) - f(BIG)


def balance(w, n, th, **kw):
    return BASE(w, n, th, **kw) + 1j * tail_shift(w, n)


def table(out):
    N.balance = balance
    try: N.table(out)
    finally: N.balance = BASE


def state(path):
    import os
    import re
    t = open(path).read(60000).split(); M = int(t[0]); w = float(t[3]); s = sum(float(v) ** 2 for v in t[4:4 + 2 * ((M + 1) // 2)])
    k, D = re.search(r"s(\d+)_D([\d.]+)_", os.path.basename(path)).groups()
    return int(k), float(D), w, s


def slope(t, h=1e-5): h *= t; return float((N.G(t + h) - N.G(t - h)).real / (2 * h))


def gaps(paths):
    print("solution D n omega nu | gap of limit_next: size, phase (turns) | phase shift of the tail term in turns: Y, Z, phi | size shift of K_E: ln(2/(2-nu)) | slope law (1+2/(n-1))^-1 alone: size, phase")
    for p in sorted(paths, key=lambda p: (state(p)[0], state(p)[1])):
        k, D, w, s = state(p); n = D - 2; th = brentq(lambda t: slope(t) - 2 * s / w ** 2, 1e-7, 3); th2 = brentq(lambda t: slope(t) - 2 * s / w ** 2 * (n - 1) / (n + 1), 1e-7, 3)
        a, b = N.SIZE[k], N.phase_left(w); l = BASE(w, n, th); l2 = BASE(w, n, th2); nu = w * w / n; sh = [tail_shift(w, n, v) / 2 / math.pi for v in ("Y", "Z", "phi")]
        print(f"{k:3d} {D:8g} {n:7.1f} {w:6.3f} {nu:5.3f} | {l.real - a:+.3f} {l.imag / 2 / math.pi - k - b:+.4f} | {sh[0]:+.4f} {sh[1]:+.4f} {sh[2]:+.4f} | {math.log(2 / (2 - nu)):+.3f} | {l2.real - a:+.3f} {l2.imag / 2 / math.pi - k - b:+.4f}")


def leftover(out):
    """a_k and b at D = infinity as terms: the tail's first-order factor alpha^2 rho(omega) (rho from the equations' own third-order recursion, data/ladder_law_resonance.csv), and what is
    measured at the solutions of data/ladder_law_parts_at_solutions.csv"""
    import csv
    from scipy.interpolate import CubicSpline
    R = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(HERE + "data/ladder_law_resonance.csv"))]
    sp = CubicSpline([r["omega"] for r in R], [r["re_rho"] + 1j * r["im_rho"] for r in R]); parts = {int(r["solution"]): r for r in csv.DictReader(open(HERE + "data/ladder_law_parts_at_solutions.csv"))}
    f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n")
    c.writerow(["solution", "omega", "alpha2", "a_k", "minus_alpha2_re_rho", "ln_abs_K_measured", "minus_ln_abs_tau_measured", "b_plus_5_4", "alpha2_im_rho_turns", "turns_of_tau_measured", "size_rest", "phase_rest"])
    for k in (1, 2, 3, 5, 8, 12, 15, 16, 20, 28, 30, 50, 75, 100):
        w, th = N.STATES[k]; a2 = math.exp(-2 * th); a = N.SIZE[k]; b = N.LEFT[k].imag / 2 / math.pi - k; first = a2 * complex(sp(w)); row = [k, f"{w:.4f}", f"{a2:.4f}", f"{a:.4f}", f"{-first.real:.4f}"]
        if k in parts: p = parts[k]; row += [p["ln_K"], f"{-float(p['ln_factor']):.4f}", f"{b + 1.25:.4f}", f"{first.imag / 2 / math.pi:.4f}", p["turns_of_factor"], f"{float(p['ln_factor']) - first.real:.4f}", f"{float(p['turns_of_factor']) - first.imag / 2 / math.pi:.4f}"]
        else: row += ["", "", f"{b + 1.25:.4f}", f"{first.imag / 2 / math.pi:.4f}", "", "", ""]
        c.writerow(row)


def shape(paths, par):
    """gaps when C^2 - 1 of the closed form is lowered by the fraction g(S)/n, g = g0/(1 + S/s1) + B S/(1 + S/s2), par = (g0, s1, B, s2).  `center` measures g on a stored state.  Only
    S <= 0.12 is a 1/n effect there (g scales with 1/n to 15%); beyond it g holds the D = infinity deviation of the center from the closed form (order 1/omega^2), which a_k and b
    already contain, so a g that reaches there double counts: a diagnostic of the hypothesis that the leftover is the center's 1/n shape, not a term"""
    G0 = N.G; g0_, s1, B, s2 = par; print("solution D n | gap of limit_next: size, phase (turns) | with the lowered center")
    for p in sorted(paths, key=lambda p: (state(p)[0], state(p)[1])):
        k, D, w, s = state(p); n = D - 2; th = brentq(lambda t: slope(t) - 2 * s / w ** 2, 1e-7, 3); a, b = N.SIZE[k], N.phase_left(w); l = BASE(w, n, th); g0 = float(G0(np.array([th], dtype=complex))[0].real)

        def Gm(t):
            gg = G0(t); S = (t - th) / g0; gs = g0_ / (1 + S / s1) + B * S / (1 + S / s2); return gg - gs / n * (gg - g0)
        N.G = Gm
        try: m = BASE(w, n, th)
        finally: N.G = G0
        print(f"{k:3d} {D:8g} {n:7.1f} | {l.real - a:+.3f} {l.imag / 2 / math.pi - k - b:+.4f} | {m.real - a:+.3f} {m.imag / 2 / math.pi - k - b:+.4f}")


def center(path, D, Ss, v=False):
    from flint import arb, ctx
    import series_state_check as sc
    ctx.prec = 300; st = sc.State.load(path)
    if st.a is not None and not v: st = st.in_u(min(st.J, 60))
    f = sc.fields(st, st.J + 10, Lc=2 * st.M + 8, e=1 / (arb(D) - 2)); w = float(st.omega.mid()); k, _, _, s = state(path)
    th = brentq(lambda t: slope(t) - 2 * s / w ** 2, 1e-7, 3); g = lambda t: float(N.G(np.array([t], dtype=complex))[0].real); g0 = g(th)
    print(f"solution {k} D {D:g} omega {w:.4f} theta_0 {th:.5f} (slope law of D = infinity); columns: S, <c>^2 of the state, closed form, relative change of C^2 - 1, g = -n times it, odd part of c over its theta-slope at 0.7")
    for S in Ss:
        u = 2 * S / w ** 2; ts = np.linspace(0, 2 * math.pi, 64, endpoint=False)
        c = np.array([float(sc.value(f["c"], arb(u), arb(t), st.a if v else None).mid()) for t in ts]); closed = g(th + g0 * S) / g0
        cp, cm, c1 = (float(sc.value(f["c"], arb(u), arb(t), st.a if v else None).mid()) for t in (.7, -.7, .6)); c2 = float(sc.value(f["c"], arb(u), arb(.8), st.a if v else None).mid())
        rel = (c.mean() ** 2 - 1) / (closed - 1) - 1
        print(f"S {S:.3f}  {c.mean() ** 2:.6f}  {closed:.6f}  {rel:+.4f}  g = {-(D - 2) * rel:.3f}  drift {(cp - cm) / 2 / ((c2 - c1) / .2 + 1e-300):+.4f}")


def check():
    import mpmath as mp
    mp.mp.dps = 50; bad = 0

    def say(ok, text):
        nonlocal bad; bad += not ok; print(("ok   " if ok else "FAIL ") + text, flush=True)

    def sol2(a, b, c, z): return z ** (1 - c) * mp.hyp2f1(a - c + 1, b - c + 1, 2 - c, z, maxprec=10 ** 5, maxterms=10 ** 6)

    def abc(w, n): return 1 + 1j * mp.mpf(w) / 2, 1.5 + 1j * mp.mpf(w) / 2, (n + 3) / 2
    w, n = mp.mpf(3), mp.mpf("40.3"); e = 1 / n; Z = [mp.mpf(1)]
    for j in range(1, 60):
        Y = (2 * j + 1j * w) * Z[j - 1] / (2 * j); Z.append((2 * j + 1 + 1j * w) * Y / (1 + e * (2 * j + 1)))
    a, b, c = abc(w, n); c = n / 2 if MUT == "cn" else c; x = mp.mpf("0.3") / n; ser = sum(Z[j] * x ** j for j in range(60)); ex = mp.hyp2f1(a, b, c, n * x)
    say(abs(ser / ex - 1) < 1e-20, f"the recursion of (I), (II) with E = 0, c = 1 is 2F1(1 + i w/2, 3/2 + i w/2; (n + 3)/2; n u): {float(abs(ser / ex - 1)):.1e} (bar 1e-20)")
    nu, res = mp.mpf("0.1"), []
    for w in (10, 20):
        n = w * w / nu; a, b, c = abc(w, n); S = mp.mpf("0.01"); z = 2 * S / nu
        d = mp.diff(lambda t: mp.log(sol2(a, b, c, t)), z) * 2 / nu; w0 = -1 / (2 * S * (2 * S - nu)); w1 = 2j / (2 * S - nu) * (0 if MUT == "order" else 1)
        res.append(d + w * w * w0 + w * w1)
    say(abs(res[1].real - res[0].real) < 0.1 and abs(res[1].imag) < 0.7 * abs(res[0].imag) and abs(res[0].imag) < 0.15,
        f"d ln(growing branch)/dS + w^2 w0' + w w1' is {complex(res[0]):.3f} at w = 10 and {complex(res[1]):.3f} at w = 20: real part the same, imaginary part halves (bars 0.1, 0.7, 0.15)")
    ke = []
    for nu in (mp.mpf("0.05"), mp.mpf("0.1")):
        n = 100 / nu; a, b, c = abc(10, n)
        k2 = mp.exp(mp.loggamma(2 - c) + mp.loggamma(a + b - c) - mp.loggamma(a - c + 1) - mp.loggamma(b - c + 1)); ke.append(abs(k2 * (2 if MUT == "ke" else 2 - nu) - 1))
    say(max(ke) < 1e-2, f"the cone coefficient of the growing branch against the WKB form (unit coefficient) times 1/(2 - nu), constant C: {float(max(ke)):.1e} (bar 1e-2)")
    nu, w = mp.mpf("0.2"), 10; n = w * w / nu; a, b, c = abc(w, n); zs = [mp.mpf(v) for v in ("0.1", "0.3")]
    r = [abs(sol2(a, b, c, z) / (z ** (-n / 2 - .5) * (1 - z) ** (n / 2 - 1j * w - 1)) * (1 - nu * z / 2) - 1) for z in zs]
    say(max(r) < 5e-3, f"growing branch over its two-term WKB form is 1/(1 - S), S = nu z/2, at z = 0.1 and 0.3: {float(max(r)):.1e} (bar 5e-3)")
    t = tail_shift(5.0, 2000.0); say(abs(t / (2 * 5.0 / 2000) - 1) < 0.02, f"tail_shift = {t:.5f} against 2 w/n = {2 * 5.0 / 2000:.5f} at w = 5, n = 2000 (bar 2%)")
    import csv
    P = list(csv.DictReader(open(HERE + "data/ladder_law_parts_at_solutions.csv"))); e = max(abs(N.SIZE[int(r["solution"])] + (.01 if MUT == "ak" else 0) - (float(r["ln_K"]) - float(r["ln_factor"]))) for r in P)
    say(e < 1e-3, f"a_k of limit_next is ln|K| - ln|tau| of the parts table at its {len(P)} solutions: largest difference {e:.1e} (bar 1e-3)")
    w, nn = 4.26, N.FAR * 4.26 ** 2; d = abs(balance(w, nn, .017) - BASE(w, nn, .017)); say(d < 1e-7, f"at D = infinity the term vanishes: {d:.1e} (bar 1e-7)")
    rows = N.solved(); mm = {}
    try:
        for k in (5, 8, 11):
            Ds = N.near(rows, k, (.05, .1, .2))
            for lab, bal in (("next", BASE), ("left", balance)):
                N.balance = bal; T = N.periods(k, Ds); mm[k, lab] = max(abs(T[D] / rows[k][D] - 1) if D in T else 9.0 for D in Ds)
    finally: N.balance = BASE
    say(all(mm[k, "left"] < 1.5e-2 for k in (5, 8, 11)), "solved periods of 5, 8, 11 at k/n near 0.05, 0.1, 0.2, largest miss with the term: " + ", ".join(f"{k}: {100 * mm[k, 'left']:.2f}% (limit_next {100 * mm[k, 'next']:.2f}%)" for k in (5, 8, 11)) + " (bar 1.5%)")
    print("PASS" if not bad else f"{bad} FAILED"); return bad


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[:1] == ["check"]: sys.exit(1 if check() else 0)
    elif a[:1] == ["table"]: table(next((v.split("=", 1)[1] for v in sys.argv if v.startswith("--csv=")), ""))
    elif a[:1] == ["leftover"]: leftover(next((v.split("=", 1)[1] for v in sys.argv if v.startswith("--csv=")), ""))
    elif a[:1] == ["gaps"]: gaps(a[1:])
    elif a[:1] == ["shape"]: shape(a[1:], [float(x) for x in next((v.split("=", 1)[1] for v in sys.argv if v.startswith("--g=")), "2,0.08,0,1").split(",")])
    elif a[:1] == ["center"]: center(a[1], float(a[2]), [float(v) for v in a[3:]], "--v" in sys.argv)
    else: sys.exit(__doc__)
