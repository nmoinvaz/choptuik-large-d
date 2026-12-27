#!/usr/bin/env python3
"""static_cone.py: the static scale-invariant solution of the Einstein-scalar equations in D = n + 2 dimensions and its linear
perturbations, tested against the plateau of the echoing solutions (#1326, notes/EVEN_SPACING.md).

Coordinates U = -u, V = -v, r = U/V, f = 2 b U/V^3 (metric -2 f du dv + r^2 dOmega_n), scalar field h = q ln(U V), with
b = n/(n - 1) and q = 1/sqrt 2. In the variables of outer_patch.py it has g = (n - 1)(b - 1) = 1, m = -p = q, K = 1.
Perturbations go like exp(lambda tau + alpha s) with tau = -ln U, s = -ln V (the cone is s = const); with T = tau + ln(r)/2 and
gamma the exponent of r, lambda = Lam/2 - gamma and alpha = Lam/2 + gamma, where Lam is the rate in T.

usage: static_cone.py static [--mutate=q]      the static solution against the covariant equations (n symbolic; n = 2, 3 from the metric)
       static_cone.py linear [--mutate=half]   the perturbations from the covariant equations and again from the reduced ones: one
                                               relation 2 a c - n a + n c - 4 n = 0 (a = -lambda, c = -alpha), the same from both
       static_cone.py cone [--mutate=mobius]   the relation against the cone data of solutions 4 to 6: alpha from the series at the cone
                                               at d = 1 - 2 m^2 = 0.1 on the arriving side against alpha(lambda) from the relation
       static_cone.py modes                    the rates of the relation at D 5.5 to 13 (Lam, gamma, threshold) and those of the plateau
       static_cone.py explain [--mutate=...]   tests of the explanations of the even steps (notes/EVEN_SPACING.md section 3)
Exit 1 when a check fails. Needs sympy; cone and explain need numpy and gmpy2 (outer_patch.py) and data/plateau.csv."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
mutate = next((a[9:] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
bad = 0


def say(ok, text):
    global bad
    bad += not ok
    print("ok  " if ok else "FAIL", text)


def sympy_part(which):
    import sympy as sp
    D = sp.diff
    n = sp.symbols("n", positive=True)
    U, V = sp.symbols("U V", positive=True)
    b = n / (n - 1)
    q = sp.Rational(7, 10) if mutate == "q" else sp.sqrt(2) / 2

    def covariant(r, f, h, nn):
        """R_UU, R_UV, R_VV minus 2 n h_a h_b, the angular equation and the wave operator, from the forms of equations.py"""
        ray = lambda w: -nn / r * (D(r, w, 2) - D(r, w) * D(f, w) / f)  # noqa: E731
        uv = -nn * D(r, U, V) / r - D(sp.log(f), U, V)
        ang = (nn - 1) * (1 + 2 * D(r, U) * D(r, V) / f) + 2 * r * D(r, U, V) / f
        box = -2 / f * (D(h, U, V) + nn / (2 * r) * (D(r, U) * D(h, V) + D(r, V) * D(h, U)))
        return [ray(U) - 2 * nn * D(h, U) ** 2, uv - 2 * nn * D(h, U) * D(h, V), ray(V) - 2 * nn * D(h, V) ** 2, ang, box]

    if which == "static":
        r, f, h = U / V, 2 * b * U / V ** 3, q * sp.log(U * V)
        say(all(sp.simplify(e) == 0 for e in covariant(r, f, h, n)), "static solution: R_ab = 2 n d_a h d_b h and box h = 0, n symbolic")
        ru, rv = D(r, U), D(r, V)
        red = {"b": -f / (2 * ru * rv), "p": r * D(h, V) / rv, "m": r * D(h, U) / ru, "K": r / (U * ru)}
        say(sp.simplify(red["b"] - b) == 0 and sp.simplify(red["K"] - 1) == 0 and sp.simplify(red["m"] + red["p"]) == 0
            and sp.simplify(red["m"] ** 2 - sp.Rational(1, 2)) == 0 and sp.simplify((n - 1) * (red["b"] - 1) - 1) == 0,
            "reduced variables: b = n/(n-1), g = 1, K = 1 (K = r/(u r_u), the sign of u cancels), m = -p, m^2 = 1/2")
        for nn in (2, 3):
            th = sp.symbols(f"t1:{nn + 1}")
            X = (U, V) + th
            g = sp.zeros(nn + 2)
            g[0, 1] = g[1, 0] = -f.subs(n, nn)
            w = r ** 2
            for i in range(nn):
                g[i + 2, i + 2] = w
                w *= sp.sin(th[i]) ** 2
            gi = g.inv()
            N = range(nn + 2)
            G = [[[sum(gi[a, d] * (D(g[d, bb], X[c]) + D(g[d, c], X[bb]) - D(g[bb, c], X[d])) for d in N) / 2 for c in N] for bb in N] for a in N]
            ric = lambda i, j: sum(D(G[a][i][j], X[a]) - D(G[a][i][a], X[j]) + sum(G[a][a][d] * G[d][i][j] - G[a][j][d] * G[d][i][a] for d in N)
                                   for a in N)  # noqa: E731
            hh = h.subs(n, nn)
            ok = all(sp.simplify(ric(i, j) - 2 * nn * D(hh, X[i]) * D(hh, X[j])) == 0 for i, j in ((0, 0), (0, 1), (1, 1), (2, 2)))
            say(ok, f"n = {nn}: the Ricci tensor of the metric itself, R_ab = 2 n d_a h d_b h")
        return

    a, c, R0, F0, H0, e = sp.symbols("a c R0 F0 H0 e")
    X = U ** a * V ** c
    r, f, h = U / V * (1 + e * R0 * X), 2 * b * U / V ** 3 * (1 + e * F0 * X), q * sp.log(U * V) + e * H0 * X
    rows = [sp.expand(sp.simplify(D(E, e).subs(e, 0) / X)) for E in covariant(r, f, h, n)]
    amp = [R0, F0, H0]
    mat = sp.Matrix([[sp.simplify(row.coeff(v) * (U * V if i == 1 else (U ** 2 if i in (0, 2) else (V ** 2 if i == 4 else 1)))) for v in amp]
                     for i, row in enumerate(rows)])
    rel = 2 * a * c - n * a + n * c - 4 * n
    sol = sp.solve([mat[0, :].dot(sp.Matrix(amp)), mat[2, :].dot(sp.Matrix(amp))], [F0, H0], dict=True)[0]
    left = [sp.factor(sp.simplify(sum(mat[i, j] * [R0, F0, H0][j] for j in range(3)).subs(sol))) for i in (1, 3, 4)]
    cov_ok = all(sp.simplify(sp.rem(sp.numer(sp.together(x)), rel, c)) == 0 for x in left)
    say(cov_ok, "covariant: the five linearized equations leave one relation, 2 a c - n a + n c - 4 n = 0 (a, c the powers of U, V)")

    lam, al, B, P, Mm, Kk = sp.symbols("lam al B P Mm Kk")
    half = n / 2 + (sp.Rational(1, 7) if mutate == "half" else 0)
    m0, p0, b0 = q, -q, b
    g1 = (n - 1) * B
    lin = [al * B - b0 * (4 * p0 * P - g1),
           al * Mm - (-m0 * g1 - half * (P + Mm)),
           al * Kk - (-g1),
           lam * P - p0 * g1 - half * (P + Mm),
           -lam * B - b0 * (4 * m0 * Mm - g1)]
    s1 = sp.solve([lin[0], lin[4]], [P, Mm], dict=True)[0]
    last = [sp.factor(sp.simplify(lin[i].subs(s1))) for i in (1, 3)]
    rel_red = rel.subs({a: -lam, c: -al})
    red_ok = all(sp.simplify(sp.rem(sp.numer(sp.together(x / B)), sp.expand(rel_red), al)) == 0 for x in last)
    say(red_ok, "reduced equations at K = 1 (b_s, m_s, p_tau, and the one left out): the same relation with a = -lambda, c = -alpha")
    say(sp.simplify(sp.expand((lam * (2 * al + n) - n * (al + 4)) - rel_red)) == 0,
        "lambda (2 alpha + n) = n (alpha + 4), a Moebius map between the two rates")
    Lam, gam = sp.symbols("Lam gam")
    say(sp.simplify(rel_red.subs({lam: Lam / 2 - gam, al: Lam / 2 + gam}) - 2 * (Lam ** 2 / 4 - gam ** 2 - n * gam - 2 * n)) == 0,
        "in T and r: gamma^2 + n gamma + 2 n = Lam^2/4 (Lam = lambda + alpha the rate in T, gamma = (alpha - lambda)/2 the power of r)")


def alpha_of(lam, n):
    return n * (4 - lam) / (2 * lam - n * (1 if mutate != "mobius" else 2 / 3))


def lam_of(alpha, n):
    return n * (alpha + 4) / (2 * alpha + n)


def gam_of(Lam, n):
    """the larger root of gamma^2 + n gamma + 2 n = Lam^2/4, regular at the center, or None when it is complex"""
    d = n * n / 4 - 2 * n + Lam * Lam / 4
    return -n / 2 + math.sqrt(d) if d >= 0 else None


def read_plateau():
    return [{k: (float(v) if v != "" else float("nan")) for k, v in r.items()} for r in csv.DictReader(open(os.path.join(HERE, "data", "plateau.csv")))]


def cone_data(name):
    """n, Delta, and at the cone: b, b_s, m, p on the M points of half an echo, from outer_patch.py's series"""
    import numpy as np
    sys.path.insert(0, HERE)
    import outer_patch as O
    o = O.Outer(name, 128)
    b, m, K, p = o.cone_series(2)
    f = lambda a: np.array([float(x) for x in a])  # noqa: E731
    return float(o.n), float(o.Delta), f(b[0]), f(b[1]), f(m[0]), f(p[0])


def cone():
    import numpy as np
    for name in ("7:96:5", "8:96:6", "8.5:96:6", "8:64:5", "8.5:64:5", "10:64:6", "8:96:4"):
        n, Delta, B0, B1, M0, P0 = cone_data(name)
        M = len(B0)
        bs = n / (n - 1)
        d = 1 - 2 * M0 ** 2
        db = B0 - bs
        w = 2 * np.pi * np.fft.fftfreq(M, Delta / (2 * M))
        dtau = np.fft.ifft(1j * w * np.fft.fft(db)).real
        sg = np.sign(M0)
        i0 = int(np.argmin(np.where(sg == sg[np.argmin(d)], d, 9)))
        idx = [i for i in range(M) if sg[i] == sg[i0] and d[i] < 0.1 + 0.02]
        i = min((j for j in idx if j < i0), key=lambda j: abs(d[j] - 0.1), default=None)
        lam, al = dtau[i] / db[i], B1[i] / db[i]
        pred = alpha_of(lam, n)
        text = (f"solution {name} (least d {d.min():.4f}): arriving side at d {d[i]:.3f}: lambda {lam:+.2f}, alpha from the series {al:+.2f}, "
                f"from the relation {pred:+.2f}")
        if d.min() < 0.012:
            say(abs(al - pred) <= 0.1 * abs(pred), text)
        else:
            print("info", text, f"({100 * (al / pred - 1):+.0f}%, a shallow plateau, not a check)")
        j = max(k for k in idx if k > i0) if any(k > i0 for k in idx) else None
        if j is not None:
            lam2, al2 = dtau[j] / db[j], B1[j] / db[j]
            print(f"     leaving side at d {d[j]:.3f}: lambda {lam2:+.2f}, alpha from the series {al2:+.2f}, from the relation "
                  f"{alpha_of(lam2, n):+.2f} (the pole at lambda = n/2 = {n / 2:.2f} makes this one sensitive; not a check)")


def pairs(lo=5.5, hi=13.0, kmin=3):
    """(D, k, step, F, dmin of k and k + 1) for consecutive solutions k >= kmin at the same D of solutions_all_D.csv with a plateau row"""
    sol = {}
    for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv"))):
        if r["best"] == "1":
            sol.setdefault((float(r["D"]), int(r["solution"])), float(r["Delta"]))
    out = []
    for (D, k), Dl in sorted(sol.items()):
        if lo <= D <= hi and k >= kmin and (D, k + 1) in sol:
            out.append((D, k, sol[(D, k + 1)] - Dl))
    return out


def modes():
    print("   D      n  Lam_min (gamma>0)  Lam at gamma 0 |  largest growth for real gamma Lam = sqrt(n(8-n))")
    for D in (5.5, 6, 7, 8, 8.5, 9, 10, 11, 12, 13):
        n = D - 2
        print(f"{D:5.1f} {n:5.1f}  {math.sqrt(8 * n):8.3f} {'':10s} {math.sqrt(8 * n):8.3f}   | {math.sqrt(n * (8 - n)) if n < 8 else float('nan'):8.3f}")


def explain():
    """the explanations of notes/EVEN_SPACING.md section 3 against the steps of solutions k >= 3 at D 5.5 to 13"""
    import statistics
    plat = {(int(r["solution"]), r["D"]): r for r in read_plateau()}
    prs = pairs()
    rows = []
    for D, k, st in prs:
        a, b = plat.get((k, D)), plat.get((k + 1, D))
        if a is None or b is None:
            continue
        rows.append(dict(D=D, n=D - 2, k=k, step=st, F=a["dmin"] / b["dmin"], dmin=b["dmin"], ra=b["rate_a_0.1"], rl=b["rate_l_0.1"],
                         Delta=b["Delta"]))
    print(f"{len(prs)} consecutive pairs k >= 3 at D 5.5 to 13, {len(rows)} with a plateau row for both; D values: {sorted({r['D'] for r in rows})}")
    ok_pairs = lambda f: [(r, f(r)) for r in rows]  # noqa: E731

    def judge(name, f, ctl=None):
        errs = [(r["D"], f(r) / r["step"] - 1) for r in rows if f(r) == f(r)]
        good = {D for D, e in errs if abs(e) <= 0.02}
        allgood = {D for D in good if all(abs(e) <= 0.02 for D2, e in errs if D2 == D)}
        worst = max((abs(e) for _, e in errs), default=float("nan"))
        txt = f"{name}: {len(errs)} pairs, {len(allgood)} D within 2% for every pair, largest |error| {100 * worst:.1f}%"
        verdict = len(allgood) >= 8
        if ctl is not None:
            cerr = [(r["D"], ctl(r) / r["step"] - 1) for r in rows if ctl(r) == ctl(r)]
            cg = {D for D, e in cerr if abs(e) <= 0.02}
            txt += f"; control (rate of D + 2): {len(cg)} D within 2%"
            verdict = verdict and len(cg) < 8
        say(not verdict if mutate == "invert" else True, ("PASS " if verdict else "fail ") + txt)
        return verdict

    # (a) a fixed factor between the least d of successive solutions
    Fs = {}
    for r in rows:
        Fs.setdefault(r["D"], []).append(r["F"])
    spread = [max(v) / min(v) - 1 for v in Fs.values() if len(v) > 1]
    print(f"(a) factor F = dmin_k/dmin_(k+1): at one D it varies by up to {100 * max(spread):.0f}% over solutions k = 3, 4, 5; "
          f"over D it runs from {min(r['F'] for r in rows):.2f} to {max(r['F'] for r in rows):.2f}")
    for nm, rate in (("4 (alpha = 0)", lambda n: 4.0), ("n/2 (the pole)", lambda n: n / 2)):
        judge(f"(a) step = 2 ln F / {nm}, F measured", lambda r, rate=rate: 2 * math.log(r["F"]) / rate(r["n"]),
              lambda r, rate=rate: 2 * math.log(r["F"]) / rate(r["n"] + 2))
    # (b) a half turn
    def b_formulas():
        k0 = lambda n: math.sqrt(2 * n - n * n / 4) if n < 8 else float("nan")
        sig = lambda r: 2 * math.pi / r["Delta"]
        kk = lambda r, n: math.sqrt(max(sig(r) ** 2 / 4 + 2 * n - n * n / 4, 0.0))
        return [("(b1) pi / Im(lambda) at Lam = 0, Im = sqrt(2n - n^2/4)", lambda r: math.pi / k0(r["n"]), lambda r: math.pi / k0(r["n"] + 2)),
                ("(b2) pi / Im(alpha) at Lam = i 2 pi/Delta, Im alpha = sigma/2 + k", lambda r: math.pi / (sig(r) / 2 + kk(r, r["n"])),
                 lambda r: math.pi / (sig(r) / 2 + kk(r, r["n"] + 2))),
                ("(b3) pi / Im(lambda) at Lam = i 2 pi/Delta, Im lambda = sigma/2 - k", lambda r: math.pi / abs(sig(r) / 2 - kk(r, r["n"])),
                 lambda r: math.pi / abs(sig(r) / 2 - kk(r, r["n"] + 2)))]
    for nm, f, c in b_formulas():
        judge(nm, f, c)
    # (c) a null round trip across the static cone
    st = [r["step"] * r["n"] ** 1.5 for r in rows]
    big = max(r["step"] for r in rows)
    sm = min(r["step"] for r in rows)
    print(f"(c) a null round trip across a static region of fixed extent takes a time without n in it; step runs from {sm:.3f} to {big:.3f} "
          f"({big / sm:.1f}-fold); the best constant leaves {100 * max(abs(r['step'] / statistics.median(r2['step'] for r2 in rows) - 1) for r in rows):.0f}% error")
    judge("(c) step = median step (a constant, the best case, a fitted one)", lambda r: statistics.median(r2["step"] for r2 in rows),
          lambda r: statistics.median(r2["step"] for r2 in rows))
    # (d) what step 1 suggests: the plateau is the hyperbolic pair of the relation
    lam_l = [(r["D"], r["rl"], r["ra"]) for r in rows if r["rl"] == r["rl"] and r["ra"] == r["ra"] and r["dmin"] < 0.02]
    print("(d) the plateau as a pair of modes of the relation: rates of the deep plateaus (d_min < 0.02) at d = 0.1")
    print("    D     n   lam_leave  lam_arrive   Lam = l - a   gamma = -(l + a)/2   Lam^2/4 - (gamma^2 + n gamma + 2n)   step n^1.5")
    for r in rows:
        if r["rl"] == r["rl"] and r["ra"] == r["ra"] and r["dmin"] < 0.02:
            Lam, gam = r["rl"] + r["ra"], (r["ra"] - r["rl"]) / 2
            print(f"{r['D']:6.2f} {r['n']:5.2f} {r['rl']:9.2f} {-r['ra']:11.2f} {Lam:12.2f} {gam:14.2f} {Lam ** 2 / 4 - (gam ** 2 + r['n'] * gam + 2 * r['n']):22.2f}"
                  f" {r['step'] * r['n'] ** 1.5:18.2f}")


if __name__ == "__main__":
    cmd = next((a for a in sys.argv[1:] if not a.startswith("--")), "")
    if cmd == "static":
        sympy_part("static")
    elif cmd == "linear":
        sympy_part("linear")
    elif cmd == "cone":
        cone()
    elif cmd == "modes":
        modes()
    elif cmd == "explain":
        explain()
    else:
        sys.exit(__doc__)
    print("PASS" if not bad else f"{bad} FAILED")
    sys.exit(bad > 0)
