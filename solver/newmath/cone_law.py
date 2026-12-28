#!/usr/bin/env python3
"""cone_law.py: the exponent at a light cone of a self-similar solution, and the number J it gives (notes/CONNECTION_LAWS.md, 1 and 2).

n = D - 2, x the mean over an echo (in ln r) of 2 (dphi/d ln r)^2 along the cone, field in the normalization R_ab = 2n d_a phi d_b phi.  A disturbance of rate lam is not smooth across
the cone like (distance)^(nu + 1) with nu + 1 = (n/2 - lam)/(1 - x).  N = n/(2(1 - x)) is its value at lam = 0 and J = N - n/2 = (n/2) x/(1 - x).

  exponent [--mutate=mean|sign]     the lemma: symbolic, then against the linearized equations at the cone of 12 stored echoing solutions (cone_data.csv)
  d3 [--mutate=sign]                the same exponent against the published solutions and rates at D = 3
  table [--csv=FILE] [--mutate=half]  J of every echoing solution in cone_data.csv and at D = infinity (cone_law_J.csv); two grids of one solution must agree
  phase [--csv=FILE] [--mutate=turn]   the phase and size conditions of the period law with J measured instead of solved for
  shuffle [--times=20]              the same with the measured x of another case: how often a number comes back by chance
Exit 1 when a bar is missed."""
import collections
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..")
KW = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); MUT = KW.get("mutate", "")


def say(ok, text):
    print(("ok   " if ok else "FAIL ") + text, flush=True); return not ok


def cone_rows():
    """{(solution, D as text): [(points, Delta, m on half an echo)]}, the most points first"""
    d = collections.defaultdict(list)
    for r in csv.DictReader(open(os.path.join(ROOT, "solver/cauchy/data/cone_data.csv"))): d[int(r["solution"]), r["D"], int(r["M"]), r["Delta"]].append((int(r["k"]), float(r["m"])))
    out = collections.defaultdict(list)
    for (s, D, M, De), v in d.items():
        v.sort(); m = np.array([a for _, a in v])
        if len(m) == M: out[s, D].append((M, float(De), m))
    return {k: sorted(v, key=lambda a: -a[0]) for k, v in out.items()}


def number(n, x): return n / 2 * x / (1 - x)


def fourier(M, Delta):
    """d/dtau on 2 M points of a full echo"""
    N = 2 * M; j = np.arange(N); d = j[:, None] - j[None, :]
    with np.errstate(divide="ignore", invalid="ignore"): A = np.where(d == 0, 0, math.pi / Delta * (-1.0)**d / np.tan(math.pi * d / N))
    return A


def exponent():
    import sympy as sp
    bad = 0; u, v, n, lam, x, De = sp.symbols("u v n lambda x Delta", positive=True); r, A = sp.Function("r")(u, v), sp.Function("A")(u); k = sp.symbols("k", positive=True)
    wave = lambda g: sp.diff(g, u, v) + n / 2 * (sp.diff(r, u) * sp.diff(g, v) + sp.diff(r, v) * sp.diff(g, u)) / r       # box in ds^2 = -2 f du dv + r^2 dOmega_n
    R, S = sp.Function("R")(u), sp.Function("S")(u); lead = sp.limit(sp.expand(wave(A * v**k) / v**(k - 1)).subs({r: R + v * S}).doit(), v, 0)
    bad += say(sp.simplify(lead - k * (sp.diff(A, u) + n / 2 * sp.diff(R, u) / R * A)) == 0, "box(A(u) v^k): the leading power needs (r^(n/2) A)_u = 0, so A = const r^(-n/2) along the cone v = 0")
    ph = sp.Function("phi")(u); F = sp.Function("F")(u); ray = -n * sp.diff(R, u, 2) / R + n * sp.diff(R, u) * sp.diff(F, u) / (R * F) - 2 * n * sp.diff(ph, u)**2     # R_uu = 2 n phi_u^2
    ray = sp.simplify(ray.subs({R: -u}).doit()); sol = sp.solve(ray, sp.diff(F, u))[0]
    bad += say(sp.simplify(-u * sol / F * (-1) - 2 * (u * sp.diff(ph, u))**2) == 0, "R_uu = 2 n phi_u^2 with r = -u: d ln f/d ln r = 2 (dphi/d ln r)^2, so f gains e^(-x Delta) over an echo")
    al, z = sp.symbols("alpha z"); half = 1 if MUT != "mean" else sp.Rational(1, 2)       # mean: x taken as the mean of (dphi/d ln r)^2
    # the repeat: u -> e^-Delta u, v -> e^(-alpha Delta) v, metric e^(-2 Delta): f e^(-Delta) e^(-alpha Delta) = e^(-2 Delta) f
    a = sp.solve(sp.Eq(-x * half - 1 - al, -2), al)[0]; bad += say(sp.simplify(a - (1 - x)) == 0, f"the metric repeats at the scale e^(-Delta): v is stretched at the rate alpha = 1 - x (found {a})")
    zz = sp.solve(sp.Eq(-al * z + n / 2, lam), z)[0].subs(al, 1 - x); bad += say(sp.simplify(zz - (n / 2 - lam) / (1 - x)) == 0, f"r^(-n/2) v^z grows by e^(lam Delta): z = nu + 1 = {zz}")
    # the equations of outer_patch.py linearized at K = 1: s dp/ds -> [dp_tau + (1 - g - n/2) dp + ...]/(-(1 - g)); lam enters as d/dtau + lam
    worst, shown = 0.0, []; rows = cone_rows(); pick = [k for k in sorted(rows, key=lambda t: (t[0], float(t[1]))) if rows[k][0][0] <= 160]; pick = pick[:: max(1, len(pick) // 12)][:12]
    for key in pick:
        M, Delta, h = rows[key][0]; nn = float(key[1]) - 2; m = np.concatenate([h, -h]); T = fourier(M, Delta)
        w = np.linalg.solve(-T + np.diag(2 * m * m + nn - 1), np.full(2 * M, nn - 1.0)); g = (nn - 1) * (1 / w - 1)     # 1/b from -b_tau = b (2 m^2 - g)
        xm = float(np.mean(2 * m * m) * half); sg = -1 if MUT != "sign" else 1; J = sg * np.diag(1 / (1 - g)) @ (T + np.diag(1 - g - nn / 2)); ev = np.linalg.eigvals(J)
        for j in (1, 3, 5):                                                                       # the harmonics of a disturbance with the symmetry of p
            want = (nn / 2 - 2j * math.pi * j / Delta) / (1 - xm) - 1; worst = max(worst, float(np.min(np.abs(ev - want)) / abs(want)))
        shown.append(f"{key[0]}@{float(key[1]):g}")
    bad += say(worst < 1e-6, f"eigenvalues of the linearized equations at the cone, harmonics 1, 3, 5 of solutions@D {', '.join(shown)}: worst relative miss {worst:.1e} (bar 1e-6)")
    xs = sp.symbols("xs"); bad += say(sp.simplify((n / 2) / (1 - xs) - n / (2 * (1 - xs))) == 0 and "n / (2 * (1 - x))" in open(os.path.join(ROOT, "lean/DSS/HorizonExponent.lean")).read(), "lam = 0 is the horizon's 1 + eps = n/(2 (1 - x)) of lean/DSS/HorizonExponent.lean (one_add_eps)")
    return bad


def d3():
    """D = 3: Garfinkle and Gundlach, gr-qc/0205107, their background, its equations (their 4 pi) and their list of rates k = m/(2q), q the number of the solution"""
    import sympy as sp
    q, m, u, w = sp.symbols("q m u w", positive=True); U = u; y = w**q / sp.sqrt(U); T = -sp.log(U); bad = 0                             # u stands for their -u
    c2 = (2 * q - 1) / (8 * sp.pi * q); B = sp.exp(-T) * (1 - y**2) / 2; ph = T - 2 * sp.log((1 + y) / 2); A = sp.log(q) / 2 + (1 - 1 / (2 * q)) * (-T / 2 + 2 * sp.log((1 + y) / 2)); d = sp.diff
    e1 = 2 * d(B, w) * d(A, w) - d(B, w, 2) - 4 * sp.pi * B * c2 * d(ph, w)**2; e2 = 2 * B * d(ph, u, w) + d(B, u) * d(ph, w) + d(B, w) * d(ph, u)
    num = lambda e: max(abs(sp.N(e.subs({q: a, u: sp.Rational(7, 5), w: sp.Rational(3, 7)}), 30)) for a in (1, 2, 4)); bad += say(num(e1) < 1e-25 and num(e2) < 1e-25, "D = 3: the published background solves its equations at solutions 1, 2, 4")
    k = 4 * sp.pi if MUT != "sign" else 8 * sp.pi; slope = sp.simplify((u * d(ph, u)).subs(w, 0) / (u * d(B, u) / B).subs(w, 0))       # dphi/d ln r along the cone w = 0, over c
    x = sp.simplify(2 * (k / 2) * c2 * slope**2); bad += say(sp.simplify(1 - x - 1 / (2 * q)) == 0, f"D = 3: R_ab = 4 pi d_a phi d_b phi gives 1 - x = {sp.factor(1 - x)} on the past light cone")
    z = sp.simplify((sp.Rational(1, 2) - m / (2 * q)) / (1 - x)); bad += say(sp.simplify(z - (q - m)) == 0, f"D = 3: (n/2 - lam)/(1 - x) at lam = m/(2q) is {z}, the power of their rough part; so their rates are the whole multiples m (1 - x)")
    return bad


def table():
    bad, rows = 0, []; diff = 0.0
    for (s, D), v in sorted(cone_rows().items(), key=lambda t: (t[0][0], float(t[0][1]))):
        n = float(D) - 2; M, Delta, m = v[0]; x = float(np.mean(2 * m * m)); h = abs(np.fft.rfft(np.concatenate([m, -m]))); tail = float(h[-6:].max() / h.max())
        if len(v) > 1: diff = max(diff, abs(float(np.mean(2 * v[1][2]**2)) / x - 1))
        rows.append([s, D, M, f"{Delta:.12f}", f"{2 * math.pi / Delta:.10f}", f"{x:.10f}", f"{n / (2 * (1 - x)):.8f}", f"{number(n, x):.8f}", f"{number(n, x) - 2 * s:.8f}", f"{tail:.1e}"])
    fin = len(rows); bad += say(diff < 1e-6, f"{fin} solutions at finite D; two grids of one solution give x to {diff:.1e} (bar 1e-6)")
    for r in csv.DictReader(open(os.path.join(ROOT, "solver/inner_conv/data/ladder_law_states.csv"))):
        J = float(r["half_mean_F2"]); rows.append([r["solution"], "inf", r["M"], r["Delta"], r["omega"], "0", "inf", f"{J:.8f}", f"{J - 2 * int(r['solution']):.8f}", ""])
    print(f"     {len(rows) - fin} at D = infinity, where J = <F^2>/2 of ladder_law_states.csv, F = dphi/d ln|t| at the center")
    by = collections.defaultdict(list)
    for r in rows: by[int(r[0])].append((float("inf") if r[1] == "inf" else float(r[1]), float(r[7])))
    for k in range(1, 12): w = by[k]; print(f"     solution {k:2d}: " + "  ".join(f"{D:g}: {J:.3f}" for D, J in (w[-6:] if len(w) > 6 else w)))
    mono = all(b[1] > c[1] for v in by.values() for c, b in zip(v, v[1:]))
    n1, n2 = by[1][-3][0] - 2, by[1][-2][0] - 2; J1, J2 = by[1][-3][1], by[1][-2][1]; lim = J2 + (J2 - J1) * n1 / (n2 - n1) if MUT != "half" else (J2 + (J2 - J1) * n1 / (n2 - n1)) / 2
    bad += say(abs(lim - by[1][-1][1]) < 0.02, f"solution 1: J at D {n1 + 2:g} and {n2 + 2:g} taken on in 1/n gives {lim:.4f}; <F^2>/2 of the D = infinity solve is {by[1][-1][1]:.4f} (bar 0.02)")
    bad += say(mono, "J grows with D for each solution, up to D = infinity")
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", "D", "points", "Delta", "omega", "x", "N", "J", "J_minus_2k", "last_harmonics"]] + rows)
    return bad


def conditions():
    """[(k, n, x, omega)] of the solved cases with k >= 3, and the function (k, n, x, omega) -> (k found - k, size left, theta_0): theta_0 of limit_next.py from the
    measured J (its q at the light cone is x), then its two conditions"""
    from scipy.optimize import brentq
    argv = sys.argv; sys.argv = sys.argv[:1]; sys.path.insert(0, os.path.join(ROOT, "solver/inner_conv")); import limit_next as L; sys.argv = argv
    G = lambda t: float(L.G(np.array([t]))[0]); dG = lambda t: (G(t * (1 + 1e-5)) - G(t * (1 - 1e-5))) / (2e-5 * t); ys = np.linspace(-9, 3, 200); dg = np.array([dG(math.exp(y)) for y in ys])

    def find(k, n, x, w):
        nu = w * w / n; s = nu * dg / 2 - x; best = None
        for i in np.nonzero(s[1:] * s[:-1] < 0)[0]:
            t = math.exp(brentq(lambda y: nu * dG(math.exp(y)) / 2 - x, ys[i], ys[i + 1])); t0 = t - nu * G(t) / 2
            if t0 <= 0: continue
            l = L.balance(w, n, t0); c = (l.imag / 2 / math.pi * (2 if MUT == "turn" else 1) - L.phase_left(w) - k, l.real - L.SIZE[k], t0)
            if best is None or abs(c[0]) < abs(best[0]): best = c
        return best
    rows = [(int(r["solution"]), float(r["D"]) - 2, float(r["x"]), float(r["omega"])) for r in csv.DictReader(open(os.path.join(HERE, "cone_law_J.csv"))) if r["D"] != "inf"]
    return [r for r in rows if r[0] >= 3], find


def phase():
    """k back from the phase condition with J measured, and what is left of the size condition"""
    cases, find = conditions(); got = [(k, n, k / n, *c) for k, n, x, w in cases if (c := find(k, n, x, w))]; bad = 0
    for lo, hi in ((0, .1), (.1, .2), (.2, .4), (.4, .7), (.7, 2)):
        v = [g for g in got if lo <= g[2] < hi]
        if v: print(f"     k/n {lo} to {hi}: {len(v)} cases, phase k_found - k mean {np.mean([g[3] for g in v]):+.3f}, largest {max((g[3] for g in v), key=abs):+.3f};  size left mean {np.mean([g[4] for g in v]):+.2f}, largest {max((g[4] for g in v), key=abs):+.2f}")
    v = [g for g in got if g[2] < .4]; worst = max(v, key=lambda g: abs(g[3]))
    bad += say(abs(worst[3]) < 0.25 and len(v) > 40, f"{len(v)} solved cases with k >= 3 and k/n < 0.4: the phase gives the number back within {abs(worst[3]):.3f} (solution {worst[0]}, n {worst[1]:g}; bar 0.25)")
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", "n", "k_over_n", "k_found_minus_k", "size_left", "theta_0"]] + [[g[0], f"{g[1]:.10g}", f"{g[2]:.6f}", f"{g[3]:.6f}", f"{g[4]:.6f}", f"{g[5]:.8f}"] for g in got])
    return bad


def shuffle():
    """how often the phase gives a number back when the measured x is another case's: x permuted among all cases, and among cases of neighboring n"""
    cases, find = conditions(); rng = np.random.default_rng(1326); bad = 0; order = sorted(range(len(cases)), key=lambda i: cases[i][1])
    for name, blocks in (("all cases", [list(range(len(cases)))]), ("10 cases of neighboring n", [order[i:i + 10] for i in range(0, len(order), 10)])):
        hit = whole = tot = 0
        for _ in range(int(KW.get("times", 20))):
            for b in blocks:
                q = rng.permutation(b)
                for i, j in zip(b, q):
                    if cases[i][0] == cases[j][0]: continue
                    k, n, _x, w = cases[i]; c = find(k, n, cases[j][2], w); tot += 1
                    if c: hit += abs(c[0]) < 0.12; whole += abs(c[0] - round(c[0])) < 0.12
        real = sum(1 for k, n, x, w in cases if (c := find(k, n, x, w)) and abs(c[0]) < 0.121)
        print(f"     x permuted among {name}: the case's own number comes back within 0.12 in {hit} of {tot} ({100 * hit / tot:.1f}%), some whole number in {100 * whole / tot:.0f}% (chance 24%); unpermuted {real} of {len(cases)}"); bad += hit / tot > 0.1
    return say(not bad, "fewer than 10% of the permuted cases pass") if not bad else say(False, "permuted cases pass too often")


if __name__ == "__main__":
    todo = [a for a in sys.argv[1:] if not a.startswith("--")] or ["exponent", "d3", "table", "phase", "shuffle"]; bad = sum({"exponent": exponent, "d3": d3, "table": table, "phase": phase, "shuffle": shuffle}[t]() for t in todo)
    print("PASS" if not bad else f"{bad} FAILED"); sys.exit(1 if bad else 0)
