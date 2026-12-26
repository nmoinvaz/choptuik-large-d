#!/usr/bin/env python3
"""no_echo_formula_D_review.py: an independent check of the echo-free formula at every D (notes/NO_ECHO_EVERY_D_FORMULA_review.md).

Shares nothing with no_echo_phase.py, no_echo_phase_D.py or their tables except the values it is compared with.

    residues [--q=3/7] [--orders=12] [--mutate=residue|pole]   exact fractions: f_l is a multiple of c, the terms of the rate past omega' have a pole of order
                                                                 at most 2l-1 at z = 0 and none at zeta = 0 or c = 0, O(1/zeta) at infinity, and their residues
                                                                 add up to E - L with E = 1 + (L + sqrt(L^2 + 4L))/2
    degree  [--orders=5] [--mutate=degree]                     the coefficient of z^i in P_l and in G_l is a polynomial in q of degree <= i (Newton differences, exact)
    phase   --q=1/2 --r=6,8,10 --csv=FILE                      Phi/pi = arg(f_c - f_1)/pi on the top line by Taylor integration in arb (own code); appends rows
    g1      --csv=FILE [--mutate=main]                         extrapolates -2 r (Phi/pi - main) to r = infinity with powers r^-2: g_1 against b (1 + q)
    fit     --csv=FILE [--mutate=plant]                        fits c_1..c_K r^-i with every power free, prints the even ones; a planted even term must be found
    trunc   [--q=1/2] [--r=12] [--mutate=term]                  f_c and f_1 beyond the cone against the sum of K terms of the formal solution: error below lambda^-(K+1)
    members --D=4,12,102 --j=3,6,8 [--mutate=sign]             finds the member j of D by roots of Im f_c on the top line, and gives the README's error of r
    The CSV is written by: for q in 1/2 3/10 4/5: phase --q=$q --r=5,6,7,8,9,10,11,12,13,14,15,16,17,18 --csv=solver/newmath/no_echo_formula_D_review.csv  (about 12 minutes)
    (arguments as --key=value; --csv names the file the command writes or reads, solver/newmath/no_echo_formula_D_review.csv)

n = D - 2, lambda = r^2, q = 1 - r^2/n, c = 1 + q z, zeta = 1 + z, R^2 = r^2/q = 2L, t = (sqrt(R^2 + 8) - R)/2.  The ODE is
[c(1 + 2 zeta f) + zeta^2 f^2](2 zeta z f' - 1 - f) = lambda z^2 f.  The main term of Phi/pi is 2/t^2 + t^2/4 - 3/4 (mod 1); the rest is -(1/2) sum g_i r^-i.
Needs python-flint only (arb/acb); exact fractions use fractions.Fraction.  Numerical evidence, not a proof."""
import csv
import math
import sys
from fractions import Fraction as Fr

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
args = [a for a in sys.argv[1:] if not a.startswith("--")]
mutate = kw.get("mutate")
B_CLAIM = "0.9102721693395"


# ---------------------------------------------------------------- exact: the formal solution and its rate
def add(a, b):
    r = dict(a)
    for e, v in b.items():
        r[e] = r.get(e, 0) + v
        if r[e] == 0: del r[e]
    return r


def sc(a, s): return {e: v * s for e, v in a.items()} if s != 0 else {}


def mul(a, b):
    r = {}
    for e1, v1 in a.items():
        for e2, v2 in b.items(): r[e1 + e2] = r.get(e1 + e2, 0) + v1 * v2
    return {e: v for e, v in r.items() if v != 0}


def der(a): return {e - 1: v * e for e, v in a.items() if e != 0}


def divroot(a, root):
    """Laurent polynomial a divided by (z - root): quotient and remainder"""
    if not a: return {}, Fr(0)
    lo, hi = min(a), max(a); p = [a.get(lo + i, Fr(0)) for i in range(hi - lo + 1)]; n = len(p) - 1; b = [Fr(0)] * n; carry = Fr(0)
    for i in range(n, 0, -1): carry = p[i] + carry * root; b[i - 1] = carry
    return {lo + i: v for i, v in enumerate(b) if v != 0}, p[0] + carry * root


def formal(q, K):
    """f_l (l = 1..K) as Laurent polynomials in z, and G_l z^(1-2l) = H_l, the coefficient of lambda^(1-l) in mu - omega' - 1/(2 zeta z)"""
    one, z = {0: Fr(1)}, {1: Fr(1)}; zeta, c = {0: Fr(1), 1: Fr(1)}, {0: Fr(1), 1: q}; f, W, B = [None], [c], [sc(one, -1)]
    for j in range(K):
        rhs = {}
        for i in range(j + 1): rhs = add(rhs, mul(W[i], B[j - i]))
        fn = {e - 2: v for e, v in rhs.items()}; f.append(fn); k = j + 1; s = {}
        for i in range(1, k): s = add(s, mul(f[i], f[k - i]))
        W.append(add(sc(mul(mul(c, zeta), fn), 2), mul(mul(zeta, zeta), s))); B.append(add(sc(mul(mul(zeta, z), der(fn)), 2), sc(fn, -1)))
    g = [None]
    for k in range(1, K + 1):
        qd, rem = divroot(f[k], -1 / q)
        if rem != 0: raise SystemExit(f"f_{k} is not a multiple of c")
        g.append(sc(qd, 1 / q))
    prod = [None] * (K + 1)
    for k in range(1, K + 1):
        t = {}
        for i in range(1, k): t = add(t, mul(f[i], g[k - i]))
        prod[k] = mul(mul(zeta, zeta), t)                                              # zeta^2 f g = zeta^2 f^2 / c
    u = [{}] + [add(sc(mul(zeta, f[k]), 2), prod[k]) for k in range(1, K + 1)]
    inv = [{0: Fr(1)}]
    for m in range(1, K + 1):
        s = {}
        for i in range(1, m + 1): s = add(s, mul(u[i], inv[m - i]))
        inv.append(sc(s, -1))
    inv2 = [None] * (K + 1)
    for m in range(K + 1):
        s = {}
        for i in range(m + 1): s = add(s, mul(inv[i], inv[m - i]))
        inv2[m] = s
    num = [{0: Fr(1)}] + [sc(prod[k], -1) for k in range(1, K + 1)]; H = [None]
    for k in range(1, K + 1):
        s = {}
        for i in range(k + 1): s = add(s, mul(num[i], inv2[k - i]))
        a, r1 = divroot(mul({1: Fr(1)}, s), Fr(-1)); b, r2 = divroot(a, -1 / q)
        if r1 != 0 or r2 != 0: raise SystemExit(f"order {k}: a pole at zeta = 0 or at the cone")
        H.append(sc(b, Fr(1, 2) / q))
    return f, H


def parse_q(s): a, b = (s.split("/") + ["1"])[:2]; return Fr(int(a), int(b))


def residues():
    q, K = parse_q(kw.get("q", "3/7")), int(kw.get("orders", 12)); f, H = formal(q, K); bad = 0; binom = Fr(1)
    for k in range(1, K + 1):
        lo, hi = min(f[k]), max(f[k]); ok = lo >= -2 * k and hi <= -1
        hlo, hhi = min(H[k]), max(H[k]); pole = 2 * k - 2 if mutate == "pole" else 2 * k - 1; ok &= hlo >= -pole and hhi <= -1
        binom = binom * (Fr(1, 2) - (k - 1)) / k
        want = q**(k - 1) * binom * 8**k / 4 + (1 if k == 1 else 0)                                       # E - L = 1 + (1/4) sum binom(1/2,k) 8^k (q/lambda)^(k-1)
        rho = H[k].get(-1, Fr(0)) + (1 if mutate == "residue" and k == 7 else 0); bad += (rho != want) or not ok
        if k <= 4 or rho != want or not ok: print(f"l={k}: f_l powers z^{lo}..z^{hi}, H_l powers z^{hlo}..z^{hhi}, residue {rho}, E - L gives {want}{'' if rho == want and ok else '  <-- differs'}")
    print(f"q {q}, {K} orders, {bad} differ: {'FAIL' if bad else 'PASS'}"); return 1 if bad else 0


def degree():
    K, bad, worst = int(kw.get("orders", 5)), 0, {}
    qs = [Fr(1, j + 2) for j in range(2 * K + 6)]; data = [formal(q, K) for q in qs]
    for l in range(1, K + 1):
        for name, pick, shift in (("P", lambda d: d[0][l], 2 * l), ("G", lambda d: d[1][l], 2 * l - 1)):
            exps = sorted(set(e for d in data for e in pick(d)))
            for e in exps:
                i = e + shift; ys = [pick(d).get(e, Fr(0)) for d in data]; xs = qs; dd = list(ys); deg = -1
                for m in range(len(xs)):                                          # Newton divided differences: the highest nonzero one is the degree
                    if m > 0: dd = [(dd[j + 1] - dd[j]) / (xs[j + m] - xs[j]) for j in range(len(dd) - 1)]
                    if dd and dd[0] != 0: deg = m
                limit = i - 1 if mutate == "degree" else i
                worst[(name, l)] = max(worst.get((name, l), -9), deg - i)
                if deg > limit or deg >= len(xs) - 1: bad += 1; print(f"{name}_{l}: z^{i} has degree {deg} in q (limit {limit})")
    print("largest (degree in q - power of z) per polynomial: " + ", ".join(f"{k[0]}{k[1]}: {v}" for k, v in sorted(worst.items())))
    print(f"orders 1..{K}, {bad} exceed the bound: {'FAIL' if bad else 'PASS'}"); return 1 if bad else 0


# ---------------------------------------------------------------- numbers: Taylor integration of the ODE in arb
def taylor(zeta0, f0, lam, q, N):
    from flint import acb
    z0 = zeta0 - 1; c0 = 1 + q * z0; zz0 = zeta0 * z0; zz1 = zeta0 + z0; a = [f0]; u = []; W = []; B = []
    for k in range(N):
        uk = zeta0 * a[k] + (a[k - 1] if k else 0); u.append(uk); ck = c0 if k == 0 else (q if k == 1 else 0)
        Wk = (ck + 2 * (c0 * uk + (q * u[k - 1] if k else 0)) + sum((u[j] * u[k - j] for j in range(k + 1)), acb(0))).mid(); W.append(Wk)
        Bp = 2 * (zz1 * k * a[k] + ((k - 1) * a[k - 1] if k >= 2 else 0)) - (1 if k == 0 else 0) - a[k]
        res = W[0] * Bp + sum((W[i] * B[k - i] for i in range(1, k + 1)), acb(0))
        res -= lam * (z0 * z0 * a[k] + (2 * z0 * a[k - 1] if k >= 1 else 0) + (a[k - 2] if k >= 2 else 0))
        an = (-res / (W[0] * 2 * zz0 * (k + 1))).mid(); a.append(an); B.append((Bp + 2 * zz0 * (k + 1) * an).mid())
    return a


def taylor_center(lam, q, N):
    """the solution analytic at zeta = 0"""
    from flint import acb
    c0 = 1 - q; a = []; u = []; W = []; B = []
    for k in range(N + 1):
        uk = a[k - 1] if k else acb(0); u.append(uk); ck = c0 if k == 0 else (q if k == 1 else 0)
        Wk = (ck + 2 * (c0 * uk + (q * u[k - 1] if k else 0)) + sum((u[j] * u[k - j] for j in range(k + 1)), acb(0))).mid(); W.append(Wk)
        Bp = 2 * (((k - 1) * a[k - 1]) if k >= 2 else 0) - (1 if k == 0 else 0)
        res = W[0] * Bp + sum((W[i] * B[k - i] for i in range(1, k + 1)), acb(0))
        res -= lam * ((a[k - 1] * (-2) if k >= 1 else 0) + (a[k - 2] if k >= 2 else 0))
        ak = (-res / (W[0] * (-2 * k - 1) - lam)).mid(); a.append(ak); B.append((Bp + (-2 * k - 1) * ak).mid())
    return a


def taylor_inf(lam, q, N):
    """the analytic solution at zeta = infinity, f = sum b_j y^j, y = 1/zeta, b_1 the small root of q(1 + 2b)^2 + lam b = 0"""
    from flint import acb
    P1 = 1 - q; bs = [acb(0), (-(4 * q + lam) + (lam * (lam + 8 * q)).sqrt()) / (8 * q)]; Wl = [acb(0), q * (1 + 2 * bs[1])]; Bl = [-(1 + 2 * bs[1])]
    for m in range(2, N + 1):
        bs.append(acb(0)); Bp = 2 * (m - 1) * bs[m - 1] - bs[m - 1]; Am1 = (1 if m - 1 == 1 else 0) + 2 * bs[m - 1]
        Wm = P1 * Am1 + sum((bs[j] * bs[m - j] for j in range(1, m)), acb(0))
        res = Wm * Bl[0] + sum((Wl[i] * Bl[m - i] for i in range(2, m)), acb(0)) + Wl[1] * Bp - lam * (-2 * bs[m - 1] + bs[m - 2])
        bm = (-res / (2 * q * Bl[0] - 2 * m * Wl[1] - lam)).mid(); bs[m] = bm; Wl.append((Wm + 2 * q * bm).mid()); Bl.append((Bp - 2 * m * bm).mid())
    return bs


def fval(a, h):
    from flint import acb
    s = acb(0)
    for c in reversed(a): s = s * h + c
    return s


def follow(pts, f0, lam, q, sing, N, P):
    cur, f = pts[0], f0
    for tgt in pts[1:]:
        while True:
            d = tgt - cur; dist = min(abs(complex(cur) - s) for s in sing); L = abs(complex(d))
            if L == 0: break
            h = min(L, 0.2 * dist); hh = d * (h / L) if h < L else d; a = taylor(cur, f, lam, q, N)
            while abs(complex(a[N])) * abs(complex(hh)) ** N > 2.0 ** (-P + 20) * max(1.0, abs(complex(f))): hh = hh / 2
            f = fval(a, hh).mid(); cur = (cur + hh).mid()
            if abs(complex(tgt - cur)) < 1e-30 * max(1, abs(complex(tgt))): cur = tgt; break
    return f


def top_line(q_exact, lam_exact, both=True, rho_frac=0.7, extra=150, second=False):
    """f_c (and f_1) at the point zeta_s = zeta_cone - rho of the top line; q_exact, lam_exact are fmpq"""
    from flint import acb, arb, ctx
    q0 = float(q_exact.p) / float(q_exact.q); lam0 = float(lam_exact.p) / float(lam_exact.q); n0 = lam0 / (1 - q0); N0 = n0 / (2 * q0)
    kappa = 1 / q0 - 1; zc = 1 - 1 / q0; rho = rho_frac * kappa; zs = zc - rho
    xs = N0 * math.log(q0 * rho) - n0 / 2 * math.log(abs(zs)); P = int(abs(xs) * 1.4427 + extra); ctx.prec = P
    q = arb(q_exact.p) / arb(q_exact.q); lam = arb(lam_exact.p) / arb(lam_exact.q); Nord = int(0.5 * P) + 20; sing = [0.0, 1.0, zc]
    ac = taylor_center(lam, q, Nord); z1 = acb(-0.2 * min(1.0, kappa))
    if abs(float((fval(ac, z1) - fval(ac[:-10], z1)).abs_upper())) > 2.0 ** (-P + 30): raise SystemExit("the series at the center does not converge at 0.2 of the radius")
    pts = [z1, acb(zc + rho)]; nth = int(math.ceil(math.pi / 0.25))
    for j in range(1, nth + 1): th = math.pi * j / nth; pts.append(acb(zc) + rho * acb(math.cos(th), math.sin(th)))
    pts[-1] = acb(zs); fc = follow(pts, fval(ac, z1), lam, q, sing, Nord, P); out = dict(P=P, xs=xs, fc=fc)
    if both:
        ry = min(1.0, q0 / (1 - q0)); A = 1.0 / (0.3 * ry); bs = taylor_inf(lam, q, Nord); y0 = acb(-1.0 / A)
        f1 = follow([1 / y0, acb(zs)], fval(bs, y0), lam, q, sing, Nord, P); out.update(f1=f1, delta=fc - f1)
        if second:
            z2 = acb(zs - 0.1 * rho); out["delta2"] = follow([acb(zs), z2], fc, lam, q, sing, Nord, P) - follow([acb(zs), z2], f1, lam, q, sing, Nord, P)
    return out


def phase():
    from flint import arb, ctx, fmpq
    qs = kw["q"]; q = fmpq(*map(int, qs.split("/"))); f = kw.get("csv", "solver/newmath/no_echo_formula_D_review.csv"); new = False
    try: open(f).close()
    except OSError: new = True
    with open(f, "a", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        if new: w.writerow(["q", "r", "bits", "phase_minus_main", "agree_second_point"])
        for rs in kw["r"].split(","):
            r = fmpq(*map(int, rs.split("/"))) if "/" in rs else fmpq(int(rs)); o = top_line(q, r * r, second=True); ctx.prec = o["P"]
            qq = arb(q.p) / arb(q.q); R = arb(r.p) / arb(r.q) / qq.sqrt(); t = ((R * R + 8).sqrt() - R) / 2; main = 2 / (t * t) + t * t / 4 - arb(3) / 4
            d = o["delta"].arg() / arb.pi() - main; d = d - d.floor()
            if float(d) > 0.5: d = d - 1
            d2 = o["delta2"].arg() / arb.pi() - main; d2 = d2 - d2.floor()
            if float(d2) > 0.5: d2 = d2 - 1
            w.writerow([qs, rs, o["P"], d.str(40, radius=False), (d - d2).abs_upper().str(2)]); h.flush(); print(qs, rs, o["P"], d.str(20, radius=False), flush=True)
    return 0


def rows(f):
    out = {}
    with open(f) as h:
        for d in csv.DictReader(h): out.setdefault(d["q"], []).append((Fr(d["r"]), d["phase_minus_main"]))
    return out


def g1():
    import mpmath as mp
    mp.mp.dps = 40; bad = 0; b = mp.mpf(B_CLAIM)
    for qs, v in rows(kw.get("csv", "solver/newmath/no_echo_formula_D_review.csv")).items():
        q = mp.mpf(parse_q(qs).numerator) / parse_q(qs).denominator; pts = sorted(v)[-5:]
        shift = mp.mpf("0.25") if mutate == "main" else 0
        D = [(mp.mpf(r.numerator) / r.denominator, -2 * mp.mpf(r.numerator) / r.denominator * (mp.mpf(y) + shift)) for r, y in pts]
        res = []
        for nt in (3, 5):
            if len(D) < nt: continue
            A = mp.matrix([[r**(-2 * j) for j in range(nt)] for r, _ in D[-nt:]]); x = mp.lu_solve(A, mp.matrix([d for _, d in D[-nt:]])); res.append((x[0], x[1]))
        g = res[-1][0]; ok = abs(g / (b * (1 + q)) - 1) < 3e-8; bad += not ok
        print(f"q {qs}: g_1 from 3 and from 5 powers {mp.nstr(res[0][0], 12)}, {mp.nstr(res[-1][0], 12)}; b(1+q) = {mp.nstr(b * (1 + q), 12)}; g_3 {mp.nstr(res[-1][1], 8)}; {'ok' if ok else 'DIFFERS'}")
    print(f"{bad} values of q differ by more than 3e-8: {'FAIL' if bad else 'PASS'}"); return 1 if bad else 0


def fit():
    import mpmath as mp
    mp.mp.dps = 60; bad = 0; K = int(kw.get("powers", 12))
    for qs, v in rows(kw.get("csv", "solver/newmath/no_echo_formula_D_review.csv")).items():
        v = sorted(v)[-K:]
        if len(v) < K: continue
        rr = [mp.mpf(r.numerator) / r.denominator for r, _ in v]; y = [-2 * mp.mpf(s) for _, s in v]
        A = mp.matrix([[x**(-i) for i in range(1, K + 1)] for x in rr])
        if mutate == "plant": y = [yy + mp.mpf("1e-2") * x**-2 for yy, x in zip(y, rr)]                    # an even term the criterion must catch
        c = mp.lu_solve(A, mp.matrix(y)); plant = mp.mpf("1e-6"); y2 = [yy + plant * x**-2 for yy, x in zip(y, rr)]; c2 = mp.lu_solve(A, mp.matrix(y2))
        odd, even = [abs(c[i - 1]) for i in range(1, 8, 2)], [abs(c[i - 1]) for i in range(2, 8, 2)]
        found = c2[1] - c[1]; ok = max(even[:2]) < mp.mpf("1e-3") * min(odd[:2]) and abs(found / plant - 1) < 1e-6
        bad += not ok
        print(f"q {qs}: {K} points r {mp.nstr(rr[0], 3)}..{mp.nstr(rr[-1], 3)}; |c_1|, |c_3|, |c_5| = {', '.join(mp.nstr(x, 4) for x in odd[:3])}; |c_2|, |c_4|, |c_6| = {', '.join(mp.nstr(x, 3) for x in even)};")
        print(f"      after planting 1e-6 r^-2 the fit gives c_2 changed by {mp.nstr(found, 8)}; {'PASS' if ok else 'FAIL'}")
    print("PASS" if not bad else "FAIL"); return 1 if bad else 0


def trunc():
    """f_c and f_1 at the end of the path, beyond the cone, against the sum of the first K terms of the formal solution: error below lambda^-(K+1)"""
    import mpmath as mp
    from flint import fmpq
    mp.mp.dps = 40; q = parse_q(kw.get("q", "1/2")); r = int(kw.get("r", 12)); K = 6; f, _ = formal(q, K); frac = mp.mpf("0.7"); kap = 1 / mp.mpf(q.numerator / q.denominator) - 1
    o = top_line(fmpq(q.numerator, q.denominator), fmpq(r * r), both=True, rho_frac=0.7); zs = (1 - 1 / (mp.mpf(q.numerator) / q.denominator)) - frac * kap - 1; lam = mp.mpf(r * r); bad = 0
    fc, f1 = (mp.mpf(o[k].real.str(30, radius=False)) for k in ("fc", "f1")); S = mp.mpf(0)
    for k in range(1, K + 1):
        S += sum(mp.mpf(v.numerator) / v.denominator * zs**e for e, v in f[k].items() if not (mutate == "term" and k == 2)) / lam**k
        ok = abs(fc - S) < lam**(-k - 1) and abs(f1 - S) < lam**(-k - 1); bad += not ok
        print(f"K={k}: |f_c - sum| {mp.nstr(abs(fc - S), 3)}, |f_1 - sum| {mp.nstr(abs(f1 - S), 3)}, lambda^-(K+1) {mp.nstr(lam**(-k - 1), 3)}{'' if ok else '  <-- over'}")
    print(f"q {q}, r {r}: {bad} orders over the bound: {'FAIL' if bad else 'PASS'}"); return 1 if bad else 0


# ---------------------------------------------------------------- members of D and the README's errors
def im_fc(D, r, extra=300):
    from flint import fmpq
    D, r = fmpq(D.numerator, D.denominator), fmpq(r.numerator, r.denominator); n = D - 2; q = 1 - r * r / n
    if q <= 0: raise SystemExit("r^2 >= D - 2")
    o = top_line(q, r * r, both=False, extra=extra, rho_frac=0.05); return float(o["fc"].imag.mid()) if mutate != "sign" else float(o["fc"].real.mid())


def members():
    from fractions import Fraction
    from mpmath import mp, mpf, sqrt, findroot
    import mpmath
    mp.dps = 30; C = {}
    with open(__file__.rsplit("/", 1)[0] + "/no_echo_gamma_poly.csv") as h:
        for d in csv.DictReader(h): C.setdefault(int(d["order"]), []).append(mpf(d["coefficient"]))
    stored = {}
    with open(__file__.rsplit("/", 1)[0] + "/no_echo_list_by_D.csv") as h:
        for d in csv.DictReader(h): stored[(d["D"], int(d["number"]))] = d["r"]
    bad = 0
    for Ds, js in zip(kw["D"].split(","), kw["j"].split(",")):
        D, j = Fraction(Ds), int(js); n = D - 2; st = float(stored[(Ds, j)]); step = Fraction(1, 100); r = Fraction(math.floor((st - 0.08) * 100), 100); rmax = Fraction(math.ceil((st + 0.08) * 100), 100)
        roots = []; prev = im_fc(D, r)
        while r < rmax:                                                         # a window of +-0.08 around the stored r: the number j itself is taken from the list
            r2 = r + step
            if r2 * r2 >= n: break
            cur = im_fc(D, r2)
            if prev * cur < 0:
                lo, hi, flo = r, r2, prev
                for _ in range(40):
                    mid = (lo + hi) / 2; fm = im_fc(D, mid)
                    if flo * fm < 0: hi = mid
                    else: lo, flo = mid, fm
                roots.append(float((lo + hi) / 2))
            r, prev = r2, cur
        mine = min(roots, key=lambda x: abs(x - st)) if roots else float("nan")
        # the README's formula for number j: solve 4/t^2 + t^2/2 - 3/2 = 2j + sum g_i(q)/r^i with the stored g
        def left(rr):
            q = 1 - rr * rr / (mpf(n.numerator) / n.denominator); R = rr / sqrt(q); t = (sqrt(R * R + 8) - R) / 2
            return 4 / t**2 + t**2 / 2 - mpf(3) / 2 - 2 * j - sum(sum(a * q**k for k, a in enumerate(C[o])) / rr**o for o in (1, 3, 5, 7))
        rf = findroot(left, (mpf(mine) * mpf('0.99'), mpf(mine) * mpf('1.01')), solver='anderson').real; err = abs(rf / mpf(mine) - 1); ok = abs(mine / st - 1) < 1e-6; bad += not ok
        print(f"D {Ds}, number {j}: own r {mine:.10f} ({len(roots)} roots in the window), stored {st:.10f}, formula to g_7 {float(rf):.10f}, relative error of the formula {float(err):.1e}; {'ok' if ok else 'DIFFERS'}", flush=True)
    print(f"{bad} entries differ from the stored list: {'FAIL' if bad else 'PASS'}"); return 1 if bad else 0


if __name__ == "__main__": sys.exit(dict(residues=residues, degree=degree, phase=phase, g1=g1, fit=fit, trunc=trunc, members=members)[args[0]]())
