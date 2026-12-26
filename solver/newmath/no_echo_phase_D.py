#!/usr/bin/env python3
"""no_echo_phase_D.py: the angle of no_echo_phase.py at every D, and the formula for the drift rates there (notes/NO_ECHO_FORMULA.md, "Every D").

    no_echo_phase_D.py saddle [--q=1/2] [--orders=40] [--mutate=residue]   exact fractions: the residues at the tip add up to E - L, order by order
    no_echo_phase_D.py fit --q=1/2,1/5 [--csv=FILE] [--procs=6] [--mutate=saddle]     the powers of 1/r in 4/t^2 + t^2/2 - 3/2 - 2(Phi/pi + 1): the even ones must
                                                                           vanish; adds a row of the first eleven to FILE (no_echo_gamma.csv).  15 s a value of q on 7 processes
    no_echo_phase_D.py poly [--csv=FILE] [--mutate=degree]                 the coefficient of r^-k is a polynomial of degree k in q: fitted to k + 1 values of q in
                                                                           no_echo_gamma.csv, tested on the others; writes FILE (no_echo_gamma_poly.csv)
    no_echo_phase_D.py list [--csv=FILE] [--mutate=q]                      the formula against the stored solutions of no_echo_list_by_D.csv (D 3.1 to 502) and
                                                                           no_echo_rule.csv (D 27 to 152); writes FILE (no_echo_formula_D.csv)
    no_echo_phase_D.py check [--mmin=16] [--mutate=q]                      Phi at the solutions of no_echo_rule.csv is a whole multiple of pi

n = D - 2, Q = r^2/n, q = 1 - Q, N = n/(2q), L = N - n/2, 2L = R^2 = r^2/q, t = (sqrt(R^2 + 8) - R)/2.  With c = 1 + q z, zeta = 1 + z the equation is
[c(1 + 2 zeta f) + zeta^2 f^2](2 zeta z f' - 1 - f) = r^2 z^2 f, step 0 of notes/NO_ECHO_LARGE_D.md; D = infinity is q = 1.
Formula: 4/t^2 + t^2/2 - 3/2 = 2j + g_1(q)/r + g_3(q)/r^3 + ..., g_k a polynomial of degree k, j = m + 2.
The difference d of two solutions has d'/d = 1/(2 zeta z) + r^2 z (c - zeta^2 f^2)/(2 zeta W^2), W the bracket.  Along the slow solution f = sum P_k z^(-2k) r^(-2k) this is
omega' + (ln z - ln zeta)'/2 + sum r^(2-2k) G_k z^(-2k), omega = N ln c - (n/2) ln zeta, G_k polynomials.  Numerical evidence, as no_echo_phase.py."""
import csv
import math
import sys
from concurrent.futures import ProcessPoolExecutor

from flint import acb, arb, ctx, fmpq, fmpq_poly

import no_echo_phase as base

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
args = [a for a in sys.argv[1:] if not a.startswith("--")]
mutate = kw.get("mutate")


def slow(K, q):
    """P_k and G_k as polynomials in z; every P_k is a multiple of c"""
    zeta, z, zero, one, c = fmpq_poly([1, 1]), fmpq_poly([0, 1]), fmpq_poly([0]), fmpq_poly([1]), fmpq_poly([fmpq(1), q])
    P, H, W, B, S = [zero], [zero], [one], [-one], [zero]                             # f = c h, W/c, 2 zeta z f' - 1 - f, zeta^2 c h^2
    for k in range(K):
        h = sum((W[i] * B[k - i] for i in range(k + 1)), zero); H.append(h); P.append(c * h); m = k + 1; p = P[m]
        S.append(zeta * zeta * c * sum((H[i] * H[m - i] for i in range(1, m)), zero)); W.append(2 * zeta * p + S[m]); B.append(2 * zeta * (z * p.derivative() - 2 * m * p) - p)
    inv = [one]
    for m in range(1, K + 1): inv.append(-sum((W[i] * inv[m - i] for i in range(1, m + 1)), zero))
    inv2 = [sum((inv[i] * inv[m - i] for i in range(m + 1)), zero) for m in range(K + 1)]; N = [one] + [-S[m] for m in range(1, K + 1)]; G = []
    for k in range(1, K + 1):
        g, rem = divmod(z * sum((N[i] * inv2[k - i] for i in range(k + 1)), zero), zeta * c)
        if rem != 0: raise SystemExit(f"order {k}: a pole at the cone or the center")
        G.append(g * fmpq(1, 2))
    return P, G


def saddle():
    q, K = fmpq(*map(int, kw.get("q", "1/2").split("/"))), int(kw.get("orders", 40)); P, G = slow(K, q)
    bad = sum(P[k].degree() >= 2 * k or P[k](-1 / q) != 0 or G[k - 1][0] != 0 for k in range(1, K + 1))          # O(1/zeta) at infinity, 0 at the cone
    for k, g in enumerate(G):                                    # E = 2/t^2, L = R^2/2, E - L = 2 - 2/R^2 + 8/R^4 - ..., R^2 = r^2/q
        c = fmpq(1)
        for i in range(k + 1): c = c * (fmpq(1, 2) - i) / (i + 1)
        want = (c * fmpq(8)**(k + 1) / 4 + (1 if k == 0 else 0)) * q**k; rho = g[2 * k + 1] + (1 if mutate == "residue" and k == 7 else 0); bad += rho != want
        if k < 5 or rho != want: print(f"r^-{2 * k}: residue {rho}, E - L gives {want}")
    print(f"q {q}, {K} orders, {bad} differ: {'FAIL' if bad else 'PASS'}")
    return 1 if bad else 0


class Angle(base.Angle):
    def __init__(s, lam, q, tab, K, X, W, order, prec):
        super().__init__(lam, tab, K, X, W, order, prec); s.q = arb(q.p) / arb(q.q) if isinstance(q, fmpq) else arb(q); s.L = s.lam / (2 * s.q); s.one = float(s.q) == 1.0
        if not s.one: s.n = s.lam / (1 - s.q); s.N = s.n / (2 * s.q)

    def omega(s, x): return super().omega(x) if s.one else s.N * (1 + s.q * (x - 1)).log() - s.n / 2 * x.log()

    def slope(s, x): return s.lam * (x - 1) / (2 * x * (1 + s.q * (x - 1)))

    def inverse(s, w, x):
        for _ in range(80):
            d = (s.omega(x) - w) / s.slope(x); x = base.mid(x - d)
            if abs(d) < arb(2)**(40 - ctx.prec): return x
        raise SystemExit("no zeta for this omega: the number is too small for this X")

    def step(s, a, f, h):
        """one Taylor step from zeta = a to a + h of 2 zeta z W f' = W (1 + f) + lam z^2 f, W = c (1 + 2 zeta f) + zeta^2 f^2"""
        n, z0, F, Y, W, Q = s.order, a - 1, [f], [], [], []; zero = acb(0); q = s.q
        co, cz = [1 + q * z0, acb(q)], [(1 + q * z0) * 2 * a, 2 * (1 + q * z0) + 2 * q * a, acb(2 * q)]
        c2, zz, aa = [2 * a * z0, 2 * (a + z0), acb(2)], [z0 * z0, 2 * z0, acb(1)], [a * a, 2 * a, acb(1)]; F2 = []
        for k in range(n):
            F2.append(sum((F[i] * F[k - i] for i in range(k + 1)), zero))
            W.append(sum((cz[i] * F[k - i] + aa[i] * F2[k - i] for i in range(min(k, 2) + 1)), zero) + (co[k] if k < 2 else 0))
            Q.append(sum((c2[i] * W[k - i] for i in range(min(k, 2) + 1)), zero))
            right = W[k] + sum((W[i] * F[k - i] for i in range(k + 1)), zero) + s.lam * sum((zz[i] * F[k - i] for i in range(min(k, 2) + 1)), zero)
            Y.append(base.mid((right - sum((Q[i] * Y[k - i] for i in range(1, k + 1)), zero)) / Q[0])); F.append(Y[k] / (k + 1))
        t = zero
        for v in reversed(F): t = t * h + v
        return base.mid(t)

    def carry(s, side):
        w, path = float(s.W), []; cap = 0.3 * (float(s.L) if side > 0 or s.one else float(s.n) / 2)          # ln zeta moves by 0.3 at most: zeta = 0 is singular
        while w > s.X + 1e-9: path.append(acb(w)); w -= min(12.0, 0.12 * w, cap, max(w - s.X, 1e-6))
        path += [acb(s.X) * (acb(0, 1) * arb.pi() * i / 36 * side).exp() for i in range(37)]
        lo, hi = (arb(0), arb(1)) if side > 0 else (arb(-1), arb(0))                    # ln zeta at omega = W
        while side > 0 and s.omega(acb(hi.exp())).real < s.W: hi *= 2
        while side < 0 and s.omega(acb(lo.exp())).real < s.W: lo *= 2
        for _ in range(60):
            m = ((lo + hi) / 2).mid(); far = s.omega(acb(m.exp())).real > s.W
            if far == (side > 0): hi = m
            else: lo = m
        x = s.inverse(path[0], base.mid(acb(lo.exp()))); y = 1 / (s.lam * (x - 1)**2); f = acb(0)
        for k in range(s.K, 0, -1): f = (f + base.ev(s.P[k], x - 1)) * y
        for p in path[1:]:
            new = s.inverse(p, x + (p - s.omega(x)) / s.slope(x)); f = s.step(x, f, new - x); x = new
        return x, f

    def value(s):
        """Phi/pi"""
        x, f1 = s.carry(1); xc, fc = s.carry(-1); assert abs(x - xc) < arb("1e-50"); z = x - 1; rho, rest = arb(0), acb(0)
        for k in range(s.K, 0, -1):
            g, t = s.G[k - 1], acb(0)
            for i in range(g.degree() + 1):
                e = i - 2 * k + 1
                if e: t += base_arb(g[i]) * z**e / e
                else: rho += base_arb(g[i]) * s.lam**(1 - k)
            rest += t * s.lam**(1 - k)
        start = ((z.log() - x.log()) / 2 + s.omega(x) + rho * z.log() + rest).imag
        return ((fc - f1).log().imag - start) / arb.pi() + s.L + rho


def base_arb(v): return arb(v.p) / arb(v.q)


def left(R2):
    t = ((R2 + 8).sqrt() - R2.sqrt()) / 2
    return t, 4 / t**2 + (0 if mutate == "saddle" else t**2 / 2) - arb("1.5")


TAB = {}


def rest(job):
    """4/t^2 + t^2/2 - 3/2 - 2(Phi/pi + 1) at r, up to a whole even number"""
    q, r = fmpq(*job[0]), job[1]; o = base.FINE
    if q not in TAB: TAB[q] = slow(o["K"], q)
    s = Angle(r * r, q, TAB[q], **o); v = left(s.lam / s.q)[1] - 2 * s.value(); return (v - 2 * round(float(v) / 2)).mid().str(70, radius=False)


def fit():
    return max(fit_one(tuple(map(int, q.split("/")))) for q in kw.get("q", "1/2").split(","))


def fit_one(q):
    from mpmath import lu_solve, matrix, mp, mpf, nstr
    mp.dps = 80; M = int(kw.get("points", 24)); R = [100 + 36 * i for i in range(M)]
    with ProcessPoolExecutor(int(kw.get("procs", 6))) as pool: v = [mpf(x) for x in pool.map(rest, [(q, r) for r in R])]
    c = lu_solve(matrix([[mpf(1) / r**k for k in range(M)] for r in R]), matrix(v)); size = [abs(c[k]) / 100**k for k in range(9)]
    ok = max(size[0], size[2], size[4], size[6]) < mpf("1e-30")
    print(f"q {q[0]}/{q[1]}: constant {nstr(c[0], 2)}; share of 1/r^k at r = 100: " + ", ".join(f"{k}: {nstr(size[k], 2)}" for k in range(1, 9)) + (" PASS" if ok else " FAIL"), flush=True)
    if kw.get("csv") and ok:
        with open(kw["csv"], "a", newline="") as h: csv.writer(h, lineterminator="\n").writerow([f"{q[0]}/{q[1]}"] + [nstr(c[k], 22) for k in ORDERS])
    return 0 if ok else 1


ORDERS = (1, 3, 5, 7, 9, 11)


def poly():
    from mpmath import lu_solve, matrix, mp, mpf, nstr
    mp.dps = 40; bad, rows = 0, []
    with open(f"{base.HERE}/no_echo_gamma.csv") as h: R = list(csv.DictReader(h))
    ev = lambda c, x: sum(a * x**k for k, a in enumerate(c))
    for m in ORDERS:
        pts = sorted((mpf(r["q"].split("/")[0]) / mpf(r["q"].split("/")[1]), mpf(r[f"g{m}"])) for r in R); miss = []
        for n in (m + 1, m):                                                     # degree m, and one less, which must miss
            n = max(1, n - (mutate == "degree")); idx = sorted({round(i * (len(pts) - 1) / max(n - 1, 1)) for i in range(n)}); use = [pts[i] for i in idx]
            c = lu_solve(matrix([[x**k for k in range(n)] for x, _ in use]), matrix([y for _, y in use])); miss.append(max(abs(ev(c, x) - y) for x, y in pts))
            if len(miss) == 1: rows += [[m, k, nstr(a, 14)] for k, a in enumerate(c)]; held = len(pts) - n
        ok = miss[0] < mpf("1e-17") and miss[1] > mpf("1e9") * miss[0]; bad += not ok
        print(f"g_{m}: degree {m} misses {held} held-out values by {nstr(miss[0], 2)}, degree {m - 1} by {nstr(miss[1], 2)}: {'ok' if ok else 'FAIL'}")
    if kw.get("csv") and not bad:
        with open(kw["csv"], "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([["order", "power_of_q", "coefficient"]] + rows)
    print("FAIL" if bad else "PASS"); return 1 if bad else 0


def list_D():
    from mpmath import findroot, mp, mpf, nstr, sqrt
    mp.dps = 30; C, out, bad = {}, [], 0
    with open(f"{base.HERE}/no_echo_gamma_poly.csv") as h:
        for r in csv.DictReader(h): C.setdefault(int(r["order"]), []).append(mpf(r["coefficient"]))
    rate = lambda n, N: sqrt(n * (1 - n / (2 * N)))

    def solve(n, j, top):
        def g(N):
            q = n / (2 * N) if mutate != "q" else mpf(1); r = rate(n, N); S = sqrt(2 * N - n); t = (sqrt(S * S + 8) - S) / 2
            return 4 / t**2 + t**2 / 2 - mpf(3) / 2 - 2 * j - sum(sum(a * q**k for k, a in enumerate(C[o])) / r**o for o in ORDERS if o <= top)
        try: return rate(n, findroot(g, n / 2 + j - mpf(5) / 4 + mpf("0.4") / sqrt(n)))
        except (ValueError, ZeroDivisionError): return None

    with open(f"{base.HERE}/no_echo_list_by_D.csv") as h: S = [(mpf(d["D"]), int(d["number"]), mpf(d["r"])) for d in csv.DictReader(h) if d["D"].strip()]
    with open(f"{base.HERE}/no_echo_rule.csv") as h: S += [(mpf(d["n"]) + 2, int(d["m"]) + 2, rate(mpf(d["n"]), mpf(d["N"]))) for d in csv.DictReader(h)]
    for D, j, r in sorted(S):
        if j < 2: continue
        x = [solve(D - 2, j, top) for top in (1, 5, 7, 11)]; e = [abs(v / r - 1) if v is not None else None for v in x]
        out.append([nstr(D, 6), j, nstr(r, 12)] + ["" if v is None else nstr(v, 2) for v in e]); limit = mpf(4) / j**5 if D >= 4 else mpf("0.005") if j > 2 else 1
        miss = j > 2 and (e[2] is None or e[2] > limit); bad += miss
        if miss: print("over the limit:", out[-1])
    if kw.get("csv") and not bad:
        with open(kw["csv"], "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([["D", "number", "r", "error_g1", "error_to_g5", "error_to_g7", "error_to_g11"]] + out)
    print(f"{len(out)} solutions, {bad} with an error of r above the limit (from number 3; 4/j^5 from D 4 up, 0.005 below): {'FAIL' if bad else 'PASS'}"); return 1 if bad else 0


def check():
    bad = 0
    with open(kw.get("csv", f"{base.HERE}/no_echo_rule.csv")) as h: rows = [r for r in csv.DictReader(h) if float(r["m"]) >= float(kw.get("mmin", 16))]
    for w in rows:
        ctx.prec = 330; n, N = arb(w["n"]), arb(w["N"]); q = n / (2 * N); lam = n * (1 - q)
        num = fmpq(int(math.floor(float(q) * 10**12)), 10**12)                      # the slow sum needs an exact q: move r with it on the curve N fixed
        n2 = 2 * N * base_arb(num); lam2 = n2 * (1 - base_arb(num)); X = min(40, int(2.2 * float(min(n / 2, N - n / 2))))     # the half turn must stay in the strip, X < pi min(n/2, L)
        s = Angle(lam2 if mutate != "q" else lam2 * arb("1.01"), num, slow(X, num), X, X, 3 * X, 48, 330)
        v = float(s.value()); off = v - round(v); bad += abs(off) > 1e-6; print(w["n"], w["m"], f"Phi/pi {v:.9f} off {off:.1e}", flush=True)
    print(f"{len(rows)} solutions, {bad} off by more than 1e-6: {'FAIL' if bad else 'PASS'}"); return 1 if bad else 0


if __name__ == "__main__": sys.exit(dict(saddle=saddle, fit=fit, poly=poly, list=list_D, check=check)[args[0]]())
