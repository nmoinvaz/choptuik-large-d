#!/usr/bin/env python3
"""no_echo_formula_review.py PART [--mutate=...] [--csv=FILE]: a referee's checks of notes/NO_ECHO_FORMULA.md
(D = infinity). It shares no code with no_echo_phase.py; it reads solver/newmath/no_echo_rates.csv and
no_echo_beta.csv as data only. Exit 1 when a check fails.

  residues [--orders=14]   exact fractions: the formal solution of (1) in 1/lam, all of M-hat's orders are Laurent
                           polynomials in z with powers -(2k+1)..-1 only (no pole at zeta = 0, O(1/zeta) at infinity),
                           and the residues at z = 0 sum to 2/t^2 - lam/2 (closed form from the binomial series).
                           --mutate=residue changes one residue by 1; --mutate=pole adds 1/zeta to one order;
                           --mutate=slope changes one coefficient of f-hat at infinity (the slope of f-hat in 1/zeta must be -t^2/4,
                           the curve that leaves the rest point at rate t).
  fit [--P=30] [--j0=6]   fits V_j = 4/t^2 + t^2/2 - 3/2 - 2j from the stored rates with every power of t free, P
                           terms on P numbers, and gives the even coefficients; a planted even term 1e-9 t^2 must be found
                           (--mutate=noplant leaves it out: the plant check must then fail; --mutate=even adds 1e-9 t^2 to
                           the data: the even-power check must fail).
  phase [--rs=8,10,12,14]
                           integrates f_c (from its series at zeta = 0.3) and f_1 (from the formal series at zeta = 4)
                           by Taylor steps in the upper half plane to zeta = -0.6, and compares arg(f_c - f_1)/pi
                           - (2/t^2 + t^2/4 - 5/4) - 1/2 mod 1 (the 1/2 is the +-1/2 of (4)) with -(1/2)(beta_1 t + beta_3 t^3 + ...).
                           --mutate=sign flips the sign of the exponent in the comparison; --mutate=lower integrates
                           f_c through the lower half plane (the wrong sheet): the comparison must fail.
The committed table (about 1 minute on one core), from the repository root:
    python3 solver/newmath/no_echo_formula_review.py phase --csv=solver/newmath/no_echo_formula_review.csv
Needs only python-flint (acb), mpmath and numpy; no np.longdouble."""
import csv
import math
import os
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
args = [a for a in sys.argv[1:] if not a.startswith("--")]
mutate = kw.get("mutate")


# ---------------------------------------------------------------- residues (Laurent polynomials in z, Fractions)
def ladd(a, b, s=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + s * v
        if r[k] == 0: del r[k]
    return r


def lmul(a, b):
    r = {}
    for i, x in a.items():
        for j, y in b.items(): r[i + j] = r.get(i + j, 0) + x * y
    return {k: v for k, v in r.items() if v != 0}


def lsc(a, c): return {k: v * c for k, v in a.items() if v * c != 0}
def lder(a): return {k - 1: v * k for k, v in a.items() if k != 0}


def smul(A, B, n):
    R = [{} for _ in range(n)]
    for i, a in enumerate(A):
        if not a: continue
        for j, b in enumerate(B):
            if i + j < n and b: R[i + j] = ladd(R[i + j], lmul(a, b))
    return R


def divzeta(a):
    lo, hi = min(a), max(a)
    cf = [a.get(lo + i, Fr(0)) for i in range(hi - lo + 1)]
    q, prev = [], Fr(0)
    for c in cf[:-1]:
        prev = c - prev; q.append(prev)
    if cf[-1] != prev: raise ValueError("pole at zeta = 0")
    return {lo + i: v for i, v in enumerate(q) if v != 0}


def residues(K):
    ONE, Z, ZETA = {0: Fr(1)}, {1: Fr(1)}, {1: Fr(1), 0: Fr(1)}
    n = K + 2
    f = [{} for _ in range(n)]
    for k in range(1, n):
        f2 = smul(f, f, n)
        D = [ladd(lmul(ZETA, ladd(lsc(f[i], 2), f2[i])), ONE if i == 0 else {}) for i in range(n)]
        inner = [ladd(ladd(lsc(lmul(lmul(ZETA, Z), lder(f[i])), 2), lsc(f[i], -1)), {0: Fr(-1)} if i == 0 else {}) for i in range(n)]
        Lh = [lmul(ZETA, x) for x in smul(D, inner, n)]
        f[k] = lmul(Lh[k - 1], {-2: Fr(1)})
    f2 = smul(f, f, n)
    D = [ladd(lmul(ZETA, ladd(lsc(f[i], 2), f2[i])), ONE if i == 0 else {}) for i in range(n)]
    D2 = smul(D, D, n)
    inv = [{} for _ in range(n)]; inv[0] = ONE
    for k in range(1, n):
        s = {}
        for j in range(1, k + 1): s = ladd(s, lmul(D2[j], inv[k - j]))
        inv[k] = lsc(s, -1)
    num = [ladd(ONE if i == 0 else {}, lmul(ZETA, f2[i]), -1) for i in range(n)]
    c = smul(num, inv, n)
    return f, [divzeta(divzeta(lmul({1: Fr(1, 2)}, c[k + 1]))) for k in range(K + 1)]


def binom_half(n):
    b = Fr(1)
    for i in range(n): b *= (Fr(1, 2) - i) / (i + 1)
    return b


def part_residues():
    K = int(kw.get("orders", 14))
    f, m = residues(K)
    if mutate == "pole": m[3] = ladd(m[3], {-1: Fr(1)}); m[3][0] = Fr(1)
    bad = 0
    for k in range(K + 1):
        if m[k] and (max(m[k]) > -1 or min(m[k]) < -(2 * k + 1)): bad += 1; print(f"order {k}: powers outside -(2k+1)..-1")
    # rho = 2/t^2 - lam/2 = 1 + lam (sqrt(1 + 8/lam) - 1)/4, in x = 1/lam: 1 + sum_{n>=1} binom(1/2, n) 8^n x^(n-1) / 4
    for k in range(K + 1):
        res = m[k].get(-1, Fr(0))
        if mutate == "residue" and k == 9: res += 1
        want = (Fr(1) if k == 0 else Fr(0)) + binom_half(k + 1) * 8 ** (k + 1) / 4
        ok = res == want; bad += not ok
        print(f"x^{k}: residue of M-hat at z = 0 is {res}, 2/t^2 - lam/2 gives {want}" + ("" if ok else "  DIFFERENT"))
    for k in range(1, K + 1):
        a = f[k].get(-1, Fr(0))
        if mutate == "slope" and k == 5: a += 1
        want = binom_half(k + 1) * 8 ** k
        ok = a == want; bad += not ok
        if not ok or k <= 3: print(f"x^{k}: 1/z coefficient of f-hat at infinity is {a}, slope -t^2/4 of the curve leaving the rest point gives {want}" + ("" if ok else "  DIFFERENT"))
    print("f-hat: O(1/z) at infinity at every order:", all(max(f[k]) <= -1 for k in range(1, K + 2)),
          "; no positive power:", all(min(f[k]) >= -2 * k for k in range(1, K + 2)))
    print(f"{K + 1} orders, {bad} differ: " + ("PASS" if bad == 0 else "FAIL"))
    return int(bad != 0)


# ---------------------------------------------------------------- fit of the stored rates, even powers free
def part_fit():
    import mpmath as mp
    mp.mp.dps = 260
    P, j0 = int(kw.get("P", 30)), int(kw.get("j0", 6))
    rows = list(csv.DictReader(open(os.path.join(HERE, "no_echo_rates.csv"))))
    data = [(int(r["number"]), mp.mpf(r["r2"])) for r in rows if int(r["number"]) >= j0]
    data.sort()
    sel = [data[int(i * (len(data) - 1) / (P - 1))] for i in range(P)]

    def solve(plant):
        A = mp.matrix(P, P); b = mp.matrix(P, 1)
        for i, (j, r2) in enumerate(sel):
            r = mp.sqrt(r2); t = (mp.sqrt(r2 + 8) - r) / 2
            v = 4 / t**2 + t**2 / 2 - mp.mpf(3) / 2 - 2 * j
            v += plant * t**2 + (mp.mpf("1e-9") * t**2 if mutate == "even" else 0)
            for k in range(P): A[i, k] = t**k
            b[i] = v
        return mp.lu_solve(A, b), [mp.sqrt(r2) for j, r2 in sel]
    c0, rs = solve(0)
    cp, _ = solve(mp.mpf("1e-9"))
    ev = [0, 2, 4, 6]
    print(f"{P} numbers from j = {sel[0][0]} to {sel[-1][0]} (r = {float(rs[0]):.1f} to {float(rs[-1]):.1f}), powers t^0..t^{P - 1} free")
    for k in range(P):
        if k <= 9: print(f"  t^{k}: {mp.nstr(c0[k], 12)}")
    bad = 0
    big = max(abs(c0[k]) for k in ev)
    print("largest even coefficient among t^0, t^2, t^4, t^6:", mp.nstr(big, 3), "; each:", [mp.nstr(c0[k], 2) for k in ev])
    ok1 = big < mp.mpf("1e-14"); bad += not ok1
    print("even powers below 1e-14 (the odd ones are 0.91, 0.10, -0.011):", "PASS" if ok1 else "FAIL")
    found = cp[2] - c0[2]
    ok2 = abs(found - mp.mpf("1e-9")) < mp.mpf("1e-13") and mutate != "noplant"
    bad += not ok2
    print("planted 1e-9 t^2 recovered as", mp.nstr(found, 10), ": error", mp.nstr(abs(found - mp.mpf("1e-9")), 2), ":", "PASS" if ok2 else "FAIL")
    beta = {int(r["power"]): mp.mpf(r["beta"]) for r in csv.DictReader(open(os.path.join(HERE, "no_echo_beta.csv")))}
    ok3 = all(abs(c0[k] - beta[k]) < mp.mpf("1e-10") * (1 + abs(beta[k])) for k in (1, 3, 5))
    bad += not ok3
    print("odd t^1, t^3, t^5 agree with no_echo_beta.csv to 1e-10:", "PASS" if ok3 else "FAIL")
    return int(bad != 0)


# ---------------------------------------------------------------- the phase by integrating f_c and f_1
def part_phase():
    from flint import acb, arb, ctx
    rs = [float(x) for x in kw.get("rs", "8,10,12,14").split(",")]
    beta = {int(r["power"]): arb(r["beta"]) for r in csv.DictReader(open(os.path.join(HERE, "no_echo_beta.csv")))}
    out = kw.get("csv")
    rows, bad = [], 0
    global NT
    for r in rs:
        digits = 0.7 * r * r + 60
        ctx.prec = int(digits * 3.33 + 64)
        NT = int((digits + 10) / 1.3)
        lam = arb(r) ** 2
        t = ((lam + 8).sqrt() - arb(r)) / 2
        fc = f_center(lam)
        print(f"r = {r}: f_c done, f_c(-0.6) = {complex(fc):.6e}", file=sys.stderr, flush=True)
        f1 = f_far(lam)
        print(f"r = {r}: f_1 done, f_1(-0.6) = {complex(f1):.6e}", file=sys.stderr, flush=True)
        zt = acb(-0.6)
        if mutate == "lower": fc = f_center(lam, lower=True)
        d = fc - f1
        arg = d.arg() / arb.pi()
        main = 2 / t**2 + t**2 / 4 - arb(5) / 4
        x = arg - main - arb(1) / 2
        x = x - (x + arb(1) / 2).floor()
        x = float(x.mid())
        pred = -0.5 * sum(float(beta[k].mid()) * float(t.mid()) ** k for k in (1, 3, 5, 7, 9, 11)) * (-1 if mutate == "sign" else 1)
        rows.append((r, x * r, pred * r, abs(d)))
        ok = abs(x - pred) < 2e-9
        bad += not ok
        print(f"r = {r:5.1f}: |f_c - f_1| = {float(abs(d).log().mid() / math.log(10)):7.1f} (log10), r*x = {x * r:.9f}, "
              f"r*(-sum beta t^k / 2) = {pred * r:.9f}, gamma_1/pi estimate {x * r:.7f}  {'ok' if ok else 'DIFFERENT'}")
    if out:
        with open(out, "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["r", "r_times_offset", "r_times_predicted", "log10_abs_delta"])
            for r, a, b, d in rows: w.writerow([r, a, b, float(d.log().mid() / math.log(10))])
    if len(rows) > 2:
        import numpy as np
        a3 = rows[-3:]
        M = np.array([[1, 1 / q[0]**2, 1 / q[0]**4] for q in a3]); v = np.array([q[1] for q in a3])
        print(f"r*x = a + b/r^2 + c/r^4 on the last three: a = {np.linalg.solve(M, v)[0]:.7f}  vs -beta_1 = -0.9102722 (gamma_1 = pi a = {math.pi * np.linalg.solve(M, v)[0]:.5f})")
    print("PASS" if bad == 0 else "FAIL")
    return int(bad != 0)


NT = 80


def mid(x):
    from flint import acb
    return acb(x.real.mid(), x.imag.mid())


FORMAL = 26


def taylor(lam, z0c, f0, hs):
    """Taylor coefficients of the solution of (1) at zeta0 = z0c with f(z0c) = f0; returns list c_0..c_NT"""
    from flint import acb
    zt0, zz0 = z0c, z0c - 1
    n = NT
    c, E, D, W, A, fp = [f0], [], [], [], [], []
    f2 = []
    for k in range(n):
        f2.append(sum((c[i] * c[k - i] for i in range(k + 1)), acb(0)))
        E.append(2 * c[k] + f2[k])
        D.append((1 if k == 0 else 0) + zt0 * E[k] + (E[k - 1] if k else 0))
        D[k] = mid(D[k])
        W.append(mid(zt0 * D[k] + (D[k - 1] if k else 0)))
        Rk = lam * (zz0**2 * c[k] + (2 * zz0 * c[k - 1] if k >= 1 else 0) + (c[k - 2] if k >= 2 else 0))
        s = sum((W[i] * A[k - i] for i in range(1, k + 1)), acb(0))
        Ak = (Rk - s) / W[0]
        Ak = mid(Ak)
        A.append(Ak)
        gk = (Ak + (1 if k == 0 else 0) + c[k]) / 2
        known = (zt0 + zz0) * (fp[k - 1] if k >= 1 else 0) + (fp[k - 2] if k >= 2 else 0)
        fpk = (gk - known) / (zt0 * zz0)
        fp.append(mid(fpk))
        c.append(mid(fpk / (k + 1)))
    return c


def integrate(lam, f0, path):
    """path: list of complex points (acb); Taylor steps with step <= 0.08 * distance to 0 and 1 (and a cap)"""
    from flint import acb
    z, f = path[0], f0
    for target in path[1:]:
        while True:
            dist = min(abs(complex(z)), abs(complex(z - 1)))
            seg = target - z
            h = seg if abs(complex(seg)) <= 0.05 * dist else seg * (0.05 * dist / abs(complex(seg)))
            c = taylor(lam, z, f, h)
            f = mid(sum((c[k] * h**k for k in range(NT)), acb(0)))
            z = z + h
            if abs(complex(target - z)) < 1e-12: z = target; break
    return f


def f_center(lam, lower=False):
    """the power series f = sum c_j zeta^j (the solution bounded at zeta = 0) summed at zeta = 0.3 to its smallest term,
    Taylor steps to zeta = 0.6, then along |zeta| = 0.6 through the upper (mutated: lower) half plane to -0.6"""
    from flint import acb
    eps = acb("0.3")
    # order k of zeta D A = lam z^2 f, with (zeta D)_i = D_(i-1), A_m = 2(m-1)c_(m-1) - (2m+1)c_m - [m=0], D_k = 2c_(k-1) + [f^2]_(k-1)
    cc, Dm, Am, f2 = [acb(0), None], [acb(1)], [acb(-1)], [acb(0)]
    tot, last = acb(0), None
    for k in range(1, 4000):
        s = sum((Dm[i - 1] * Am[k - i] for i in range(1, k + 1)), acb(0))
        cc[k] = mid(s / lam + 2 * cc[k - 1] - (cc[k - 2] if k >= 2 else 0))
        term = abs(complex(cc[k] * eps**k))
        tot += cc[k] * eps**k
        if k > 20 and term < 1e-95: break
        if k > 20 and term > last:
            tot -= cc[k] * eps**k
            if last > 1e-30: raise SystemExit(f"the series for f_c has its smallest term {last:.1e}: take a smaller zeta")
            break
        last = term
        cc.append(None)
        f2.append(sum((cc[i] * cc[k - i] for i in range(1, k)), acb(0)))
        Dm.append(mid(2 * cc[k - 1] + f2[k - 1]))
        Am.append(mid(2 * (k - 1) * cc[k - 1] - (2 * k + 1) * cc[k]))
    pts = [acb("0.3"), acb("0.6")]
    th = 24
    for i in range(1, th + 1):
        pts.append(acb("0.6") * (acb(-i if lower else i) / th).exp_pi_i() if i < th else acb("-0.6"))
    return integrate(lam, mid(tot), pts)


def f_far(lam):
    """the formal series f-hat at zeta = 3 summed to its smallest term (it is asymptotic only), Taylor steps along |zeta| = 3 through the upper half plane to -3, then along the negative axis to -0.6"""
    from flint import acb
    f, _ = residues(FORMAL)
    z = acb(2)
    tot, last = acb(0), 1.0
    for k in range(1, FORMAL + 1):
        term = sum((acb(v.numerator) / v.denominator * z**e for e, v in f[k].items()), acb(0)) / lam**k
        if k > 3 and abs(complex(term)) > last: break
        last = abs(complex(term)); tot += term
    pts = [acb(3)]
    th = 24
    for i in range(1, th):
        pts.append(acb(3) * (acb(i) / th).exp_pi_i())
    pts += [acb(-3), acb(-2), acb(-1), acb("-0.6")]
    return integrate(lam, mid(tot), pts)


if __name__ == "__main__":
    cmd = args[0] if args else ""
    if cmd == "residues": sys.exit(part_residues())
    if cmd == "fit": sys.exit(part_fit())
    if cmd == "phase": sys.exit(part_phase())
    sys.exit(__doc__)
