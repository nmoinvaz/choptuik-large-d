#!/usr/bin/env python3
"""no_echo_modes.py [--D=inf,4,5,12] [--j=0,1,2] [--K=120] [--box=6,8] [--csv=FILE]: spherical modes of the solutions of no_echo.py that grow like
(-t)^-lam, by the same test: at a trial rate lam the mode's series in x^2 (c fixed to 1 at the center; at D = infinity c = 1 at s = 0) is analytic at the
light cone only if its late coefficients lose their growing part. The late coefficient is an entire function of lam: real modes are its sign changes,
and its winding around the box -0.487 < Re lam < 6, |Im lam| < 8 counts all of them, real or not (--count; steps are halved until the phase moves by
less than 1 between points). A rate that moves with --K is a zero of the cut series, not a mode, and
so is a strength: one that moves by 1e-3 from K to 5K/4 is refused.
Expected in every case: lam = 1 (shift of t); at D = infinity also lam = 0 (shift of phi, which finite D does not see, since the unknowns there are the
derivatives of phi) and, for r not +-1, lam = 2 (shift of s). --mutate=shift leaves out one term and must lose lam = 1."""
import csv
import math
import sys

from flint import acb, arb, ctx

ARGS = sys.argv[:]; sys.argv = ARGS[:1]
import no_echo as ne

sys.argv = ARGS; kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); ctx.prec = int(kw.get("prec", 600)); mut = kw.get("mutate"); Z = arb(0)


def cv(a, b, k, lo=0, hi=None): return sum((a[i] * b[k - i] for i in range(lo, (k if hi is None else hi) + 1)), Z)


def back_inf(r, K):
    ph, c, ic, f, ka, dk, kk = [Z], [arb(1)], [], [], [], [], []
    for k in range(K):
        ic.append(arb(1) if k == 0 else -cv(c, ic, k, 1)); f.append(r if k == 0 else -2 * k * ph[k]); ka.append(cv(f, ic, k)); dk.append(-(1 + 2 * k) * ka[k])
        ph.append(cv(dk, ic, k) / (k + 1)); kk.append(cv(ka, ka, k)); c.append(cv(kk, c, k) / (k + 1))
    return ic, f, dk, kk, [cv(ic, ic, k) for k in range(K)]


def mode_inf(B, lam, K):
    ic, f, dk, kk, i2 = B; a, b, di, dka, ddk = [lam * 0 + 1], [lam * 0], [], [], []
    for k in range(K):
        di.append(-cv(b, i2, k)); dka.append(cv([-(lam + 2 * i) * v for i, v in enumerate(a)], ic, k) + cv(di, f, k)); ddk.append(-(1 + lam * (mut != "shift") + 2 * k) * dka[k])
        a.append((cv(ddk, ic, k) + cv(di, dk, k)) / (k + 1)); b.append((2 * cv(dka, f, k) + cv(b, kk, k)) / (k + 1))
    return a[-1]


def back(n, r, K):
    c, E, O = ne.center(n, r, K); EO = [cv(E, O, k) for k in range(K)]
    q = [2 * cv(E, E, k) + (2 * cv(O, O, k - 1) if k else 0) - 4 * cv(c, EO, k) for k in range(K)]; return n, c, E, O, q, [cv(c, [v + (n - 1 if i == 0 else 0) for i, v in enumerate(q[:k + 1])], k) for k in range(K)]


def mode(B, lam, K):
    """b = dB/B, B = (n-1)/(n-1+q), comes from the radial constraint x b' + (n-1+q) b = -4 (E e + O o), whose divisor 2k + n-1 has no zero in lam"""
    n, c, E, O, q, cw = B
    e, o, d, g, b = [lam * 0], [lam * 0 + 1], [lam * 0], [lam * 0], [lam * 0]; G = [2 * k * v for k, v in enumerate(c)]; h = [(2 * k + n - 1) * v for k, v in enumerate(E)]; O2 = [2 * k * v for k, v in enumerate(O)]
    for k in range(1, K):
        he = [(2 * i + n - 1) * v for i, v in enumerate(e)]; s = (2 * k - 1 + (lam if mut != "shift" else 0)) * o[k - 1] - cv(he, c, k, 0, k - 1) - cv(d, h, k, 0, k - 1) - cv(e, G, k, 0, k - 1) - cv(g, E, k, 0, k - 1)
        e.append(s / (2 * k + n - 1)); b.append(-(4 * cv(e, E, k) + 4 * cv(o, O, k - 1) + cv(b, q, k, 0, k - 1)) / (2 * k + n - 1))
        g.append(cv(d, q, k, 0, k - 1) - cv(b, cw, k)); d.append(g[k] / (2 * k))
        o.append(((2 * k + lam) * e[k] - cv([2 * i * v for i, v in enumerate(o)], c, k, 0, k - 1) - cv(d, O2, k) - cv(o, G, k, 0, k - 1) - cv(g, O, k)) / (2 * k))
    return o[-1]


def strength(n, j, K):
    """r_j to the working precision"""
    x = ne.roots(n, K, j + 1)[j]; a, b = arb(x) - arb(1e-9), arb(x) + arb(1e-9); s = ne.sign(n, a, K)
    for _ in range(int(ctx.prec * 0.8)):
        m = ((a + b) / 2).mid(); a, b = (m, b) if ne.sign(n, m, K) == s else (a, m)
    return m


def real_modes(f, lo, hi, step=0.05):
    out, x, s = [], lo, None
    while x < hi:
        v = f(arb(x)); t = (v > 0) - (v < 0)
        if s is not None and s * t < 0:
            a, b = arb(x - step), arb(x)
            for _ in range(45): m = ((a + b) / 2).mid(); w = f(m); a, b = (m, b) if (w > 0) - (w < 0) == s else (a, m)
            out.append(float(m))
        s, x = t, x + step
    return out


def winding(f, x0, x1, y1, step=0.25, top=1.0):
    """winding number on the box, and the largest change of phase between two points: every step above top radians is halved"""
    c = [complex(x0, -y1), complex(x1, -y1), complex(x1, y1), complex(x0, y1), complex(x0, -y1)]; P = []
    for a, b in zip(c, c[1:]): k = max(2, int(abs(b - a) / step)); P += [a + (b - a) * i / k for i in range(k)]
    val = lambda p: f(acb(p.real, p.imag)); P.append(P[0]); v = [val(p) for p in P[:-1]]; v.append(v[0]); tot = big = 0.0
    for i in range(len(P) - 1):
        todo = [(P[i], v[i], P[i + 1], v[i + 1])]
        while todo:
            p, a, q, b = todo.pop(); t = float((b / a).arg())
            if abs(t) > top and abs(q - p) > 1e-3: m = (p + q) / 2; w = val(m); todo += [(m, w, q, b), (p, a, m, w)]
            else: tot += t; big = max(big, abs(t))
    return tot / (2 * math.pi), big


if __name__ == "__main__":
    K = int(kw.get("K", 120)); X, Y = map(float, kw.get("box", "6,8").split(",")); rows, bad = [], 0
    for D in kw.get("D", "inf,4").split(","):
        n = None if D == "inf" else int(D) - 2
        for j in map(int, kw.get("j", "0,1").split(",")):
            r = strength(n, j, K); r2 = ne.roots(n, K + K // 4, j + 1)[j]; still = abs(float(r2) - float(r)) < 1e-3; B = back_inf(r, K) if n is None else back(n, r, K); f = (lambda l: mode_inf(B, l, K)) if n is None else (lambda l: mode(B, l, K))
            m = real_modes(f, -0.487, X); w, big = winding(f, -0.487, X, Y) if "count" in kw else (float("nan"), 0); one = any(abs(v - 1) < 1e-6 for v in m); sure = "count" not in kw or big < 1.6; bad += not (one and sure and still)
            print(f"D {D}  r_{j} = {float(r):.12f}  real rates {[round(v, 9) for v in m]}  winding {w:.6f} (largest step {big:.2f})  {f'FAIL: the strength moves to {float(r2):.6f} at K = {K + K // 4}, no member' if not still else 'FAIL: no rate 1' if not one else 'OK' if sure else 'FAIL: the phase jumps, no count'}", flush=True); rows.append([D, j, f"{float(r):.15g}", " ".join(f"{v:.10g}" for v in m), f"{w:.4f}", K])
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows([["D", "j", "r", "real_rates", "winding", "K"]] + rows)
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
