#!/usr/bin/env python3
"""no_echo_phase.py: the solutions without an echo at D = infinity from an angle, at any number, and a formula for their rates r_j (notes/NO_ECHO_FORMULA.md).

    no_echo_phase.py saddle [--orders=60] [--mutate=residue]     exact fractions: the residues of step 1 below add up to 2/t^2, order by order
    no_echo_phase.py parity [--mutate=axis]                      the angle of f_c - f_1 at zeta = 1 + 20i/r is -pi/2 plus odd powers of 1/r (mutation: a point off that line)
    no_echo_phase.py rates J... --csv=FILE [--procs=8]           r_j^2 to 240 digits as a zero of the late coefficient g_J (no_echo_infinity.py), J = 6j + 900; adds rows
    no_echo_phase.py fit [--csv=FILE] [--mutate=even]            the numbers beta_k from solver/newmath/no_echo_rates.csv
    no_echo_phase.py check [--mutate=tip]                        the angle at rates of the recursion: a whole multiple of pi
    no_echo_phase.py list J... | --range=FROM:TO:STEP --csv=FILE [--procs=2] [--fine] [--mutate=beta]    r_j and the formula's error; by the angle from j = 40 up, below from
                                                                 the stored rates.  Exit 1 if from j = 40 up four numbers miss r by 1e-11 or seven by 1e-17
    no_echo_phase.py summary RAW.csv --csv=FILE [--mutate=gap]   the largest errors per range of numbers in a table of every number from 40 to 100000
                                                                 (raw I1326-echofree-rates-sprite/all.csv).  Exit 1 if a number is missing, r^2 - 2j does not
                                                                 fall, a phase misses its multiple of pi by 1e-15, or a formula misses the limits of list
The committed table: list 1 2 ... 39 and 100 numbers from 40 to 100000, --fine (90 s on three processes).

1. With lam = r^2, z = zeta - 1, L = lam/2 and omega = L(ln zeta + 1/zeta - 1), equation (1) of notes/NO_ECHO_LARGE_D.md at kappa = 0 is
   zeta D (2 zeta z f' - 1 - f) = lam z^2 f, D = 1 + zeta (2f + f^2).  Its slow solution is f = sum_k P_k(z)/z^(2k) lam^-k, and the difference d of two
   solutions near it has d'/d = omega' + (ln z - ln zeta)'/2 + sum_k lam^(1-k) G_k(z)/z^(2k), G_k polynomials.
2. The solution f_c of the lower side of the slit and f_1 of the upper side are carried by Taylor steps of (1) to omega = -X.  From there to zeta < 0 the
   sum of step 1 is integrated term by term.  The solution is smooth at the cone exactly when Phi = arg(f_c - f_1) on zeta < 0 is a multiple of pi
   (Theorem A, step 3); solution number j has Phi = (j - 1) pi.
3. Formula: t = (sqrt(r^2 + 8) - r)/2, r = 2/t - t, and 4/t^2 + t^2/2 - 3/2 = 2j + beta_1 t + beta_3 t^3 + beta_5 t^5 + ...  The left side is derived (saddle),
   the beta_k are fitted.  The terms shrink to about the 20th to 40th and then grow, so the sum is a good approximation, not an identity.
Numerical evidence: arithmetic in balls, but the truncations (K orders, Taylor order, X) are tested by a second setting, not bounded."""
import csv
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

from flint import acb, arb, ctx, fmpq, fmpq_poly

HERE = os.path.dirname(os.path.abspath(__file__))
kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
args = [a for a in sys.argv[1:] if not a.startswith("--")]
mutate = kw.get("mutate")
NORMAL, FINE = dict(K=50, X=70, W=170, order=56, prec=330), dict(K=70, X=120, W=300, order=90, prec=700)


def slow(K):
    """P_k and G_k of step 1"""
    zeta, z, zero, one = fmpq_poly([1, 1]), fmpq_poly([0, 1]), fmpq_poly([0]), fmpq_poly([1])
    P, D, F2, B = [zero], [one], [zero], [-one]                                       # f, D, f^2 and 2 zeta z f' - 1 - f by orders
    for k in range(K):
        p = zeta * sum((D[i] * B[k - i] for i in range(k + 1)), zero); P.append(p); m = k + 1
        F2.append(sum((P[i] * P[m - i] for i in range(1, m)), zero)); D.append(zeta * (2 * p + F2[m])); B.append(2 * zeta * (z * p.derivative() - 2 * m * p) - p)
    inv = [one]
    for m in range(1, K + 1): inv.append(-sum((D[i] * inv[m - i] for i in range(1, m + 1)), zero))
    inv2 = [sum((inv[i] * inv[m - i] for i in range(m + 1)), zero) for m in range(K + 1)]
    N = [one] + [-zeta * F2[m] for m in range(1, K + 1)]; G = []
    for k in range(1, K + 1):
        q, r = divmod(z * sum((N[i] * inv2[k - i] for i in range(k + 1)), zero), zeta * zeta)
        if r != 0: raise SystemExit(f"order {k}: a pole at the cone")
        G.append(q * fmpq(1, 2))
    return P, G


def saddle(K):
    """each G_k/z^(2k) has poles at z = 0 and infinity only, so rho = sum_k lam^(1-k) (residue of G_k/z^(2k) at 0) is minus the residue at infinity.  There (U = 1, k = 1, A = r) the plane
    system k' = r - Ak, A' = 1 - k^2 has a saddle of rates t and -2/t, so d ~ zeta^(2/t^2), while step 1 gives zeta^(L + rho).  Hence rho = 2/t^2 - lam/2 = 2 - 2/lam + 8/lam^2 - ..."""
    P, G = slow(K); bad = sum(P[k](-1) != 0 or P[k].degree() >= 2 * k or G[k - 1][0] != 0 for k in range(1, K + 1))          # P_k = 0 at zeta = 0, O(1/zeta) at infinity
    for k, g in enumerate(G):                                                         # 2/t^2 = (lam + 4 + lam sqrt(1 + 8/lam))/4, so the coefficient of lam^-k is binom(1/2, k + 1) 8^(k+1)/4
        c = fmpq(1)
        for i in range(k + 1): c = c * (fmpq(1, 2) - i) / (i + 1)
        want = c * fmpq(8)**(k + 1) / 4 + (1 if k == 0 else 0)
        rho = g[2 * k + 1] + (1 if mutate == "residue" and k == 7 else 0); bad += rho != want
        if k < 7 or rho != want: print(f"lam^-{k}: residue {rho}, 2/t^2 - lam/2 gives {want}")
    print(f"{K} orders, {bad} differ: {'FAIL' if bad else 'PASS'}")
    return 1 if bad else 0


def parity():
    """arg(f_c - f_1) - Im omega at zeta = 1 + i eta/r, eta = 20, for 26 values of r, fitted by powers of 1/r: the even ones must vanish (notes/NO_ECHO_FORMULA.md, step 3)"""
    from mpmath import lu_solve, matrix, mp, mpf, nstr, pi
    mp.dps = 80; R = [100 + 36 * i for i in range(26)]
    with ProcessPoolExecutor(int(kw.get("procs", 3))) as pool: v = [mpf(q) for q in pool.map(tip_angle, R)]
    c = lu_solve(matrix([[mpf(1) / r**k for k in range(len(R))] for r in R]), matrix(v)); size = [abs(c[k]) / 100**k for k in range(8)]
    print(f"at r = infinity {nstr(c[0] / pi, 25)} pi; share of 1/r^k at r = 100: " + ", ".join(f"{k}: {nstr(size[k], 2)}" for k in range(1, 8)))
    ok = abs(c[0] + pi / 2) < mpf("1e-15") and max(size[2], size[4], size[6]) < mpf("1e-12"); print("PASS" if ok else "FAIL")
    return 0 if ok else 1


def tip_angle(r):
    if 70 not in TAB: TAB[70] = slow(70)
    s, f = Angle(r * r, TAB[70], **FINE), []; x0 = 1 + 20 * (acb(0, 1) * (arb.pi() / 2 + (arb("0.1") if mutate == "axis" else 0))).exp() / r
    for side in (1, -1): x, v = s.carry(side); f.append(s.step(x, v, x0 - x))
    return ((f[1] - f[0]) * (-s.omega(x0)).exp()).log().imag.mid().str(70, radius=False)          # Im omega is odd in 1/r on this line, and it winds


def ev(p, z):
    t = acb(0)
    for i in range(p.degree(), -1, -1): t = t * z + arb(p[i])
    return t


def mid(v): return acb(v.real.mid(), v.imag.mid())


class Angle:
    def __init__(s, lam, tab, K, X, W, order, prec):
        ctx.prec = prec; s.lam = arb(lam); s.L = s.lam / 2; s.K, s.X, s.W, s.order, (s.P, s.G) = K, X, W, order, tab

    def omega(s, x): return s.L * (x.log() + 1 / x - 1)

    def inverse(s, w, x):
        for _ in range(60):
            d = (s.omega(x) - w) / (s.L * (x - 1) / x**2); x = mid(x - d)
            if abs(d) < arb(2)**(40 - ctx.prec): return x
        raise SystemExit("no zeta for this omega: the number is too small for this X")

    def step(s, a, f, h):
        """one Taylor step of (1) from zeta = a to a + h"""
        n, z0, F, q, G, Y = s.order, a - 1, [f], [], [], []; Q = []
        c, zz, aa = [2 * a * z0, 2 * (a + z0), acb(2)], [z0 * z0, 2 * z0, acb(1)], [a * a, 2 * a, acb(1)]
        for k in range(n):
            q.append(2 * F[k] + sum((F[i] * F[k - i] for i in range(k + 1)), acb(0)))
            G.append(sum((aa[i] * q[k - i] for i in range(min(k, 2) + 1)), acb(0)) + (a if k == 0 else 1 if k == 1 else 0))
            Q.append(sum((c[i] * G[k - i] for i in range(min(k, 2) + 1)), acb(0)))
            right = G[k] + sum((G[i] * F[k - i] for i in range(k + 1)), acb(0)) + s.lam * sum((zz[i] * F[k - i] for i in range(min(k, 2) + 1)), acb(0))
            Y.append(mid((right - sum((Q[i] * Y[k - i] for i in range(1, k + 1)), acb(0))) / Q[0])); F.append(Y[k] / (k + 1))
        t = acb(0)
        for v in reversed(F): t = t * h + v
        return mid(t)

    def carry(s, side):
        """f_1 (side 1, zeta > 1) or f_c (side -1, zeta < 1) from omega = W on the slit to X and then half a turn around the tip to -X"""
        w, path = float(s.W), []
        while w > s.X + 1e-9: path.append(acb(w)); w -= min(12.0, 0.12 * w, max(w - s.X, 1e-6))
        path += [acb(s.X) * (acb(0, 1) * arb.pi() * i / 36 * side).exp() for i in range(37)]
        q = s.W / float(s.L); lo, hi = (0.0, q + 2.0) if side > 0 else (-math.log(q + 3.0) - 1.0, 0.0)
        for _ in range(100):
            m = (lo + hi) / 2; far = m + math.exp(-m) - 1 > q
            if far == (side > 0): hi = m
            else: lo = m
        x = s.inverse(path[0], acb(math.exp(lo) if abs(lo) > 1e-5 else 1 + lo)); y = 1 / (s.lam * (x - 1)**2); f = acb(0)
        for k in range(s.K, 0, -1): f = (f + ev(s.P[k], x - 1)) * y
        for p in path[1:]:
            new = s.inverse(p, x + (p - s.omega(x)) / (s.L * (x - 1) / x**2)); f = s.step(x, f, new - x); x = new
        return x, f

    def value(s):
        """Phi/pi"""
        x, f1 = s.carry(1); xc, fc = s.carry(-1); assert abs(x - xc) < arb("1e-50"); z = x - 1; rho, rest = arb(0), acb(0)
        for k in range(s.K, 0, -1):
            g, t = s.G[k - 1], acb(0)
            for i in range(g.degree() + 1):
                e = i - 2 * k + 1
                if e: t += arb(g[i]) * z**e / e
                elif not (mutate == "tip" and k == 5): rho += arb(g[i]) * s.lam**(1 - k)
            rest += t * s.lam**(1 - k)
        start = ((z.log() - x.log()) / 2 + s.L * (x.log() + 1 / x) + rho * z.log() + rest).imag
        return ((fc - f1).log().imag - start) / arb.pi() + s.L + rho


def betas():
    with open(f"{HERE}/no_echo_beta.csv") as h: return [r["beta"] for r in csv.DictReader(h)]


def formula(j, B):
    """r_j^2 of the formula with the numbers B"""
    C = 2 * arb(j) + arb("1.5"); t = 2 / C.sqrt(); b = [arb(v) for v in B]
    for _ in range(200):
        g = 4 / t**2 + t**2 / 2 - C - sum((c * t**(2 * k + 1) for k, c in enumerate(b)), arb(0)); dg = -8 / t**3 + t - sum((c * (2 * k + 1) * t**(2 * k) for k, c in enumerate(b)), arb(0))
        d = (g / dg).mid(); t = (t - d).mid()
        if abs(d) < arb(2)**(30 - ctx.prec): break
    return ((2 / t - t)**2).mid()


def old(j):
    """the first rule: r^2 = 2j - 5/2 + 1.82052/r"""
    q = (2 * arb(j) - arb("2.5")).sqrt() if j > 1 else arb(1)
    for _ in range(100): q = (2 * arb(j) - arb("2.5") + arb("1.82052") / q).sqrt().mid()
    return q * q


def errors(j, x, B):
    off = lambda y: f"{float(((y / x).sqrt() - 1).mid()):.3e}"
    return [off(old(j)), off(formula(j, B[:1])), off(formula(j, B[:4])), off(formula(j, B[:7]))]


TAB, STORED = {}, {1: "1"}
for name in ("no_echo_list_infinity.csv", "no_echo_rates.csv"):
    if os.path.exists(f"{HERE}/{name}"):
        with open(f"{HERE}/{name}") as h: STORED.update({int(r["number"]): r["r2"] for r in csv.DictReader(h) if r["number"] != "1"})


def one(job):
    j, st, B = job
    if j < 40:
        ctx.prec = st["prec"]; x = arb(STORED[j]).mid(); return [j, x.str(40 if j > 2 else 20, radius=False), x.sqrt().mid().str(30 if j > 2 else 20, radius=False)] + errors(j, x, B) + ["series"]
    if st["K"] not in TAB: TAB[st["K"]] = slow(st["K"])
    ctx.prec = st["prec"]; x = formula(j, B[:7])
    for _ in range(3):
        v = (Angle(x, TAB[st["K"]], **st).value() - (j - 1)).mid(); q = (x + 8).sqrt(); r = x.sqrt(); t = (q - r) / 2
        x = (x - v / ((-4 / t**3 + t / 2 - arb(B[0]) / 2) * -t / (2 * q * r))).mid()
        if abs(v) < arb("1e-14"): break
    return [j, x.str(40, radius=False), x.sqrt().mid().str(30, radius=False)] + errors(j, x, B) + ["angle"]


def rates(js, out):
    sys.path.insert(0, HERE); new = not os.path.exists(out)
    with ProcessPoolExecutor(int(kw.get("procs", 8))) as pool, open(out, "a", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        if new: w.writerow(["number", "order_J", "r2"])
        for row in pool.map(late, js): w.writerow(row); h.flush(); print(*row[:2], row[2][:40], flush=True)


def late(j):
    from no_echo_infinity import members
    J = 6 * j + 900; ctx.prec = 1500 + 3 * J; b = arb(2 * j) - arb("2.5") + arb("1.82") / (arb(2 * j) - 2).sqrt(); a = b - arb("1e-3"); fa, fb = members(a, J).mid(), members(b, J).mid()
    for _ in range(40):
        c = (b - fb * (b - a) / (fb - fa)).mid(); d = abs(c - b); a, fa, b = b, fb, c; fb = members(b, J).mid()
        if d < arb("1e-250"): return j, J, b.str(240, radius=False)
    return j, J, "nan"


def fit(out):
    """beta_1, beta_3, ... from as many rates as numbers; the spread is against a fit with two rates less.  With every power t^k free, the even ones must vanish."""
    from mpmath import lu_solve, matrix, mp, mpf, nstr, sqrt
    mp.dps = 260
    with open(f"{HERE}/no_echo_rates.csv") as h: R = {int(r["number"]): mpf(r["r2"]) for r in csv.DictReader(h)}
    t = {j: (sqrt(x + 8) - sqrt(x)) / 2 for j, x in R.items()}
    left = {j: 4 / v**2 + (0 if mutate == "even" else v**2 / 2) - mpf(3) / 2 - 2 * j for j, v in t.items()}

    def solve(js, powers):
        A = matrix(len(js), len(js)); b = matrix(len(js), 1)
        for i, j in enumerate(js):
            b[i] = left[j]
            for k, p in enumerate(powers): A[i, k] = t[j]**p
        return lu_solve(A, b)
    js = sorted(j for j in R if j >= 13); n = len(js); f, g = solve(js, range(1, 2 * n, 2)), solve(js[2:], range(1, 2 * n - 4, 2)); rows = []
    for k in range(n - 2):
        s = abs(f[k] - g[k])
        if s > abs(f[k]) * mpf("1e-6"): break
        rows.append([2 * k + 1, nstr(f[k], 40 if s < mpf("1e-45") else 12), nstr(s, 2)])
    if len(rows) < 7:
        print(f"only {len(rows)} numbers are the same in the two fits: odd powers alone do not describe the rates\nFAIL")
        return 1
    free = solve(js, range(0, n)); even = max(abs(free[k]) for k in range(0, 8, 2)); small = min(range(1, len(rows)), key=lambda k: abs(mpf(rows[k][1])))
    print(f"{n} rates, {len(rows)} numbers; beta_1 {rows[0][1]}, beta_3 {rows[1][1]}, beta_5 {rows[2][1]}, beta_7 {rows[3][1]}")
    print(f"smallest at t^{rows[small][0]} ({rows[small][1]}), then growing to {rows[-1][1]} at t^{rows[-1][0]}")
    print(f"every power free: the coefficients of t^0, t^2, t^4, t^6 are at most {nstr(even, 2)} (0 wanted)")
    for j in (3, 5, 10):
        off = [abs(sum(f[i] * t[j]**(2 * i + 1) for i in range(k)) - left[j]) for k in range(1, len(rows) + 1)]; k = off.index(min(off)); print(f"number {j}, not in the fit: best with {k + 1} terms, 2j off by {nstr(off[k], 2)}")
    if out:
        with open(out, "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([["power", "beta", "spread"]] + rows)
    ok = even < mpf("1e-10"); print("PASS" if ok else "FAIL")
    return 0 if ok else 1


def check():
    with open(f"{HERE}/no_echo_rates.csv") as h: R = {int(r["number"]): r["r2"] for r in csv.DictReader(h)}
    tab, bad = slow(FINE["K"]), 0
    for j in (64, 100, 200):
        v = Angle(R[j], tab, **FINE).value(); off = float(abs(v - (j - 1)).mid()); bad += off > 1e-40; print(f"number {j}: Phi/pi is {off:.1e} from {j - 1}", flush=True)
    print("FAIL" if bad else "PASS")
    return 1 if bad else 0


def listing(js, out):
    st, B, t0 = FINE if "fine" in kw else NORMAL, betas(), time.time()
    if mutate == "beta": B[1] = "0.1013235"
    with ProcessPoolExecutor(int(kw.get("procs", 2))) as pool, open(out, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(["number", "r2", "r", "first_rule", "one_number", "four_numbers", "seven_numbers", "method"]); worst = [0.0] * 4
        for row in pool.map(one, ((j, st, B) for j in js), chunksize=4):
            w.writerow(row)
            if row[0] >= 40: worst = [max(a, abs(float(b))) for a, b in zip(worst, row[3:7])]
    print(f"{len(js)} solutions, {time.time() - t0:.0f} s; largest error of r from number 40 up: first rule {worst[0]:.1e}, one number {worst[1]:.1e}, four {worst[2]:.1e}, seven {worst[3]:.1e}")
    return 0 if worst[2] < 1e-11 and worst[3] < 1e-17 else 1


def summary(raw, out):
    rows = list(csv.DictReader(open(raw))); num = [int(r["number"]) for r in rows]
    if mutate == "gap": del rows[500], num[500]
    whole = num == list(range(40, 100001)); r2 = [Fraction(r["r2"]) for r in rows]
    step = [b - a for a, b in zip(r2, r2[1:])]; falls = all(1 < s < 2 for s in step) and all(a < b for a, b in zip(step, step[1:]))
    cols = ("old_formula_rel", "four_numbers_rel", "seven_numbers_rel", "phase_residual"); top = {}
    with open(out, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(["from", "to", "solutions", "first_rule", "four_numbers", "seven_numbers", "phase_over_pi"])
        for a, b in ((40, 99), (100, 999), (1000, 9999), (10000, 100000), (40, 100000)):
            part = [r for n, r in zip(num, rows) if a <= n <= b]; top = {c: max(abs(float(r[c])) for r in part) for c in cols}
            w.writerow([a, b, len(part)] + [f"{top[c]:.2e}" for c in cols])
    ok = whole and falls and top[cols[1]] < 1e-11 and top[cols[2]] < 1e-17 and top[cols[3]] < 1e-15
    print(f"{len(rows)} solutions, every number from 40 to 100000: {whole}; steps of r^2 rise all along, {float(step[0]):.8f} to {float(step[-1]):.8f}: {falls}")
    print("largest over all: " + ", ".join(f"{c} {top[c]:.2e}" for c in cols) + (": PASS" if ok else ": FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    cmd = args[0] if args else ""
    if cmd == "saddle": sys.exit(saddle(int(kw.get("orders", 60))))
    if cmd == "parity": sys.exit(parity())
    if cmd == "rates": rates([int(a) for a in args[1:]], kw["csv"]); sys.exit(0)
    if cmd == "fit": sys.exit(fit(kw.get("csv")))
    if cmd == "check": sys.exit(check())
    if cmd == "summary": sys.exit(summary(args[1], kw["csv"]))
    if cmd == "list": sys.exit(listing(list(range(*(lambda a, b, c: (a, b + 1, c))(*map(int, kw["range"].split(":"))))) if "range" in kw else [int(a) for a in args[1:]], kw["csv"]))
    sys.exit(__doc__)
