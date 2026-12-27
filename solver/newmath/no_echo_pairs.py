#!/usr/bin/env python3
"""no_echo_pairs.py [--D=4.5,5,12,inf] [--j=1,2,3,4] [--K=80|auto] [--target=-4] [--csv=FILE] [--mutate=shift]: every rate of the modes of the smooth solutions without an
echo (no_echo.py) whose real part lies above the resolution limit and whose |Im| < 12, real or complex, by the late coefficient of no_echo_modes.py.
Other modes: --merge=a.csv,b.csv --csv=OUT (a later file replaces an earlier one for the same D and j; rows whose limit is above 0.3 are dropped), --summary=CSV and --follow=CSV
(tables for the note), --edge=LO (real rates in (LO, -0.5) at K and 5K/4), --exponent (the exponent nu at the cone against its formula), --bracket=Da,Db,Re,Im [--level=0] (follows a pair from Da to Db and bisects D to 1e-3 where its real part meets the level; exit 1 when it does not).

A rate is a zero of the late coefficient F(lam), an entire function of lam. Real rates are its sign changes (grid 0.1, 0.02 when the winding count is higher). Complex ones are found by
the winding number of F around boxes of the upper half plane (Im from 0.002 to 12), halved until a box holds one zero, and then by Newton; the total winding of the whole box must equal
the real rates plus twice the complex ones found. A rate counts only if it moves by less than 1e-6 when K goes to 5K/4 (the strength r is found again at 5K/4).
Resolution limit (finite D, notes/WINDING_MODES.md 2.1): near the light cone a mode of rate lam has a part (distance)^nu with nu = N - 1 - lam/(1 - Q), Q = r^2/n, N = n/(2(1 - Q)). F sees
it through the K-th coefficient, that of (1 - u/u_c)^nu, u_c = x_c^2; `nu_limit` is where that coefficient stops beating the analytic tail (u_2/u_c)^(-K) by e^14, and never beyond K/2.
A case whose series of c ends before the cone (u_2 <= u_c), or whose limit lies above 0.3 (so the planted rate 1 cannot be checked), is skipped. At D = infinity there is no such formula:
the box ends at -0.8 K, and only the K test decides (the edge lies between -0.32 K and -0.34 K on r_3 and between -0.60 K and -0.83 K on r_1, at K = 60).
Planted check: every case must return the rate 1 (shift of t) and at D = infinity also 0 and 2; --mutate=shift drops a term of no_echo_modes.mode and must lose it, exit 1.
Needs python-flint; mp precision --prec=400."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import no_echo_modes as nm   # noqa: E402  (it reads the same --options)
from flint import acb, arb, ctx   # noqa: E402

kw = nm.kw; ne = nm.ne; ctx.prec = int(kw.get("prec", 400)); Y = float(kw.get("Y", 12)); TOP = 6.0
cz = lambda a: complex(float(a.real.mid()), float(a.imag.mid()))


def tails(n, r, K):
    """Q = r^2/n, N = n/(2(1-Q)), u_c = x_c^2 where c(x) = x (the light cone), and the ratio u_2/u_c, u_2 the radius at which the analytic background's own series (c) ends"""
    c = [float(v) for v in ne.center(n, r, K)[0]]; Q = float(r)**2 / n; a, b = 0.3, 2.0
    for _ in range(60): m = (a + b) / 2; a, b = (m, b) if sum(v * m**(2 * i) for i, v in enumerate(c[:60])) > m else (a, m)
    lg = lambda i: math.log(abs(c[i])) if c[i] else -1e9; env = lambda k: max(lg(i) for i in range(k - 4, k + 4))
    return Q, n / (2 * (1 - Q)), a * a, math.exp((env(K // 2) - env(K - 8)) / (K - 8 - K // 2)) / (a * a)


def nu_limit(K, ratio, c1=14.0):
    """the largest nu at which the K-th coefficient of (1 - u/u_c)^nu (size ~ B(nu+1, K-nu)) beats the analytic tail ratio^(-K) by e^c1, and never beyond K/2, where B is smallest"""
    g = lambda v: math.lgamma(v + 1) + math.lgamma(K - v) - math.lgamma(K + 1) + K * math.log(ratio) - c1
    if g(K / 2) >= 0: return K / 2
    a, b = 0.0, K / 2
    for _ in range(60): m = (a + b) / 2; a, b = (m, b) if g(m) > 0 else (a, m)
    return a


def limit(n, r, K):
    """Re lam above which the test sees a mode: nu(lam) = N - 1 - lam/(1 - Q) must stay below nu_limit"""
    if n is None: return -float(kw.get("inf_limit", 0.8 * K))
    Q, N, uc, ratio = tails(n, r, K)
    if ratio <= 1: return None
    return -(1 - Q) * (nu_limit(K, ratio) - N + 1)


def build(n, j, K):
    r = nm.strength(n, j, K); B = nm.back_inf(r, K) if n is None else nm.back(n, r, K)
    return r, ((lambda l: nm.mode_inf(B, l, K)) if n is None else (lambda l: nm.mode(B, l, K)))


def wind(f, x0, x1, y0, y1, step=0.25, top=1.0):
    """winding number of f round the rectangle, and the largest phase change between two points (steps above top radians are halved)"""
    c = [complex(x0, y0), complex(x1, y0), complex(x1, y1), complex(x0, y1), complex(x0, y0)]; P = []
    for a, b in zip(c, c[1:]): k = max(2, int(abs(b - a) / step)); P += [a + (b - a) * i / k for i in range(k)]
    val = lambda p: f(acb(p.real, p.imag)); P.append(P[0]); v = [val(p) for p in P[:-1]]; v.append(v[0]); tot = big = 0.0
    for i in range(len(P) - 1):
        todo = [(P[i], v[i], P[i + 1], v[i + 1])]
        while todo:
            p, a, q, b = todo.pop(); t = float((b / a).arg())
            if abs(t) > top and abs(q - p) > 1e-4: m = (p + q) / 2; w = val(m); todo += [(m, w, q, b), (p, a, m, w)]
            else: tot += t; big = max(big, abs(t))
    return tot / (2 * math.pi), big


def newton(f, z, box=None, tol=1e-12):
    h = 1e-7
    for _ in range(60):
        a = acb(z.real, z.imag); fz = f(a); d = (f(a + h) - f(a - h)) / (2 * h); dz = cz(fz / d); z -= dz
        if box and not (box[0] - 1 < z.real < box[1] + 1 and abs(z.imag) < box[3] + 1): return None
        if abs(dz) < tol: return z
    return None


def complex_zeros(f, x0, x1, y0, y1, out, depth=0):
    """zeros in the box: by winding, halving the longer side, one Newton run when the box holds one"""
    w, big = wind(f, x0, x1, y0, y1); k = round(w)
    if abs(w - k) > 0.05 or big > 1.6: out.append(("unsure", (x0 + x1) / 2, (y0 + y1) / 2, w)); return
    if k == 0: return
    if k == 1 and (x1 - x0) < 2.5 and (y1 - y0) < 2.5:
        z = newton(f, complex((x0 + x1) / 2, (y0 + y1) / 2), (x0, x1, y0, y1))
        if z is not None and x0 <= z.real <= x1 and y0 <= z.imag <= y1: out.append(("zero", z.real, z.imag, 1.0)); return
    if (x1 - x0) >= (y1 - y0): m = x0 + (x1 - x0) * 0.4871; complex_zeros(f, x0, m, y0, y1, out, depth + 1); complex_zeros(f, m, x1, y0, y1, out, depth + 1)
    else: m = y0 + (y1 - y0) * 0.4871; complex_zeros(f, x0, x1, y0, m, out, depth + 1); complex_zeros(f, x0, x1, m, y1, out, depth + 1)


def case(D, j, K):
    n = None if D == "inf" else float(D) - 2; r, f = build(n, j, K); lim = limit(n, r, K)
    if lim is None or lim > 0.3: return r, [], [], [], [], float("nan"), 0, 0, True, lim if lim is None else ("high", lim)
    hi = min(TOP, 1e9 if n is None else float(D) - 3.02)
    still = abs(float(ne.roots(n, K + K // 4, j + 1)[j]) - float(r)) < 1e-3
    real = nm.real_modes(f, lim + 0.0173, hi, 0.1); up = []; complex_zeros(f, lim + 0.0173, hi, 0.002, Y, up); w, big = nm.winding(f, lim + 0.0173, hi, Y) if "nowind" not in kw else (float("nan"), 0)
    pairs = [(a, b) for kind, a, b, _ in up if kind == "zero"]; unsure = [u for u in up if u[0] == "unsure"]
    seen = len(real) + 2 * len(pairs)
    if "nowind" not in kw and abs(w - seen) > 0.05 and not unsure: real = nm.real_modes(f, lim + 0.0173, hi, 0.02); seen = len(real) + 2 * len(pairs)
    # the same at 5K/4
    K2 = K + K // 4; r2, f2 = build(n, j, K2); moved = []
    for v in real:
        z = newton(f2, complex(v, 0)); moved.append(abs(z.real - v) if z is not None else float("inf"))
    for a, b in pairs:
        z = newton(f2, complex(a, b)); moved.append(abs(z - complex(a, b)) if z is not None else float("inf"))
    rows = [[D, j, f"{float(r):.15g}", i, f"{v:.9f}", "0", K, f"{moved[i]:.1e}", f"{lim:.3f}", "real"] for i, v in enumerate(real)]
    rows += [[D, j, f"{float(r):.15g}", len(real) + i, f"{a:.9f}", f"{b:.9f}", K, f"{moved[len(real) + i]:.1e}", f"{lim:.3f}", "pair"] for i, (a, b) in enumerate(pairs)]
    return r, rows, real, pairs, unsure, w, big, seen, still, lim


HEAD = ["D", "j", "r", "k", "Re_lambda", "Im_lambda", "K", "change_K", "limit", "kind"]

def auto_K(D, j, target=-4.0, ks=(80, 100, 120, 140, 160, 200, 240, 280, 320)):
    """the smallest K in ks whose limit reaches target, from the strength and the tails at K = 100; None when the series of c ends before the cone or no K in ks reaches it"""
    n = float(D) - 2; r = nm.strength(n, j, 100); Q, N, uc, ratio = tails(n, r, 100)
    if ratio <= 1: return None
    return next((K for K in ks if -(1 - Q) * (nu_limit(K, ratio) - N + 1) <= target), None)


def follow(fn):
    """for each j the stable complex pair with the largest real part at every D, and the straight line in 1/D through the three smallest D (an extrapolation, not data) with where Re and Im meet 0"""
    rows = [r for r in csv.reader(open(fn))][1:]; out = {}
    for r in rows:
        if r[9] == "pair" and float(r[7]) < 1e-6 and float(r[4]) < 0: out.setdefault((int(r[1]), r[0]), []).append((float(r[4]), float(r[5])))
    for j in sorted({k[0] for k in out}):
        ds = sorted((float(d), d) for jj, d in out if jj == j and d != "inf"); pts = [(d, max(out[(j, s)])) for d, s in ds]
        print(f"r_{j}: nearest pair by D: " + "  ".join(f"{d:g}: {p[0]:.3f}{p[1]:+.3f}i" for d, p in pts) + (f"  inf: {max(out[(j, 'inf')])[0]:.3f}" if (j, "inf") in out else ""))
        if len(pts) >= 3:
            import numpy as np
            (d_, v_) = zip(*pts[:3]); x_ = 1 / np.array(d_); cr = np.polyfit(x_, [v[0] for v in v_], 1); ci = np.polyfit(x_, [v[1] for v in v_], 1)
            hit = lambda c: -c[1] / c[0] if c[0] * c[1] < 0 else float("inf")
            print(f"   straight line in 1/D through the three smallest D ({', '.join(f'{d:g}' for d in d_)}): Re = {cr[1]:+.3f} {cr[0]:+.3f}/D, Im = {ci[1]:+.3f} {ci[0]:+.3f}/D;"
                  f" Re reaches 0 at D = {hit(cr[::-1]):.2f}, Im reaches 0 at D = {hit(ci[::-1]):.2f}")


def summary(fn):
    """one line for each D and j of the table: K, the limit, the K-stable real rates and complex pairs, the stable pair nearest to zero and the real rate nearest to zero below 0"""
    rows = [r for r in csv.reader(open(fn))][1:]; keys = []
    for r in rows:
        if (r[0], r[1]) not in keys: keys.append((r[0], r[1]))
    print("| D | j | r_j | K | limit | stable real | stable pairs | moving | nearest pair | nearest real below 0 |\n|---|---|---|---|---|---|---|---|---|---|")
    for D, j in keys:
        rs = [r for r in rows if (r[0], r[1]) == (D, j)]; st = [r for r in rs if float(r[7]) < 1e-6]; pr = sorted((r for r in st if r[9] == "pair"), key=lambda r: -float(r[4])); re_ = sorted((r for r in st if r[9] == "real" and float(r[4]) < -1e-6), key=lambda r: -float(r[4]))
        near = f"{float(pr[0][4]):.4f} ± {float(pr[0][5]):.4f}i" if pr else "none"; nr = f"{float(re_[0][4]):.4f}" if re_ else "-"
        print(f"| {D} | {j} | {float(rs[0][2]):.6f} | {rs[0][6]} | {float(rs[0][8]):.1f} | {sum(r[9] == 'real' for r in st)} | {len(pr)} | {len(rs) - len(st)} | {near} | {nr} |")
    ok = [r for r in rows if float(r[7]) < 1e-6]; pairs = [r for r in ok if r[9] == "pair"]; best = max(pairs, key=lambda r: float(r[4]))
    print(f"\n{len(keys)} cases, {len(ok)} stable rates ({sum(r[9] == 'real' for r in ok)} real, {len(pairs)} complex pairs) and {len(rows) - len(ok)} that move; the pair nearest to zero is {float(best[4]):.4f} ± {float(best[5]):.4f}i "
          f"(D {best[0]}, r_{best[1]}); |Im| of a stable pair lies between {min(float(r[5]) for r in pairs):.4f} and {max(float(r[5]) for r in pairs):.4f}; stable pairs with Re >= 0: {sum(float(r[4]) >= 0 for r in pairs)}; "
          f"the stable negative real rate nearest to zero: {max(float(r[4]) for r in ok if r[9] == 'real' and float(r[4]) < 0):.4f}; "
          f"the largest real part of any complex zero found, moving or not: {max(float(r[4]) for r in rows if r[9] == 'pair'):.4f}")


def track(D, j, K, z0):
    """the zero of F near z0 for this D (real D allowed), by Newton, and the strength"""
    n = float(D) - 2; r, f = build(n, j, K); return r, newton(f, z0)


def edge(D, j, K, lo):
    """real rates in (lo, -0.5) at K and at 5K/4: where do they stop agreeing, and what does the limit above predict"""
    n = None if D == "inf" else float(D) - 2; r, f = build(n, j, K); lim = limit(n, r, K); K2 = K + K // 4; r2, f2 = build(n, j, K2); zs = nm.real_modes(f, lo + 0.0173, -0.5, 0.1); Q = N = None
    if n is not None: Q = float(r)**2 / n; N = n / (2 * (1 - Q))
    print(f"D {D} r_{j} = {float(r):.12f}  K {K}  predicted limit {lim if lim is None else round(lim, 2)}" + (f"  (Q {Q:.4f}, N {N:.4f})" if n else ""))
    last = None
    for z in zs:
        w = newton(f2, complex(z, 0)); d = abs(w.real - z) if w is not None else float("inf"); nu = f"{N - 1 - z / (1 - Q):7.2f}" if n else "      -"
        print(f"   {z:11.5f}  nu {nu}  change at 5K/4 {d:.1e}  {'stable' if d < 1e-6 else 'MOVES'}"); last = last if d >= 1e-6 and last is not None else (z if d < 1e-6 else last)
    st = [z for z in zs if (lambda w: w is not None and abs(w.real - z) < 1e-6)(newton(f2, complex(z, 0)))]
    print(f"   lowest stable {min(st) if st else None}")


def exponent(D, j, K):
    """the exponent of the singular part against N - 1 - lam/(1 - Q): fit o_k/o_(k-1) = rho (1 - s/k + a/k^2) over k = K/2..K, s = nu + 1"""
    import numpy as np
    n = float(D) - 2; r = nm.strength(n, j, K); B = nm.back(n, r, K); Q = float(r)**2 / n; N = n / (2 * (1 - Q))
    for lam in (1.0, 0.0, -1.0, -3.0, -6.0):
        ks = list(range(K // 2, K)); o = [nm.mode(B, arb(lam), k + 1) for k in ks]; rat = [float(o[i] / o[i - 1]) for i in range(1, len(ks))]; kk = np.array(ks[1:], float)
        A = np.stack([np.ones_like(kk), -1 / kk, 1 / kk**2], 1); c = np.linalg.lstsq(A, np.array(rat), rcond=None)[0]; nu = N - 1 - lam / (1 - Q)
        print(f"D {D} r_{j} lam {lam:+.1f}: fitted nu = s - 1 = {c[1] / c[0] - 1:.3f}, formula {nu:.3f}, 1/rho = {c[0]:.5f}")


if __name__ == "__main__":
    if "merge" in kw:
        keep = {}
        for fn in kw["merge"].split(","):
            with open(fn) as g:
                for r in list(csv.reader(g))[1:]: keep.setdefault((r[0], r[1], fn), []).append(r)
        last = {}
        for (D, j, fn), v in keep.items(): last[(D, j)] = v
        rows = [r for v in last.values() for r in v if float(r[8]) <= 0.3]
        key = lambda r: (math.inf if r[0] == "inf" else float(r[0]), int(r[1]), -float(r[4]), float(r[5]))
        with open(kw["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows([HEAD] + sorted(rows, key=key))
        sys.exit(0)
    if "follow" in kw: follow(kw["follow"]); sys.exit(0)
    if "summary" in kw: summary(kw["summary"]); sys.exit(0)
    if "edge" in kw: edge(kw.get("D", "12"), int(kw.get("j", 1)), int(kw.get("K", 80)), float(kw["edge"])); sys.exit(0)
    if "exponent" in kw: exponent(kw.get("D", "12"), int(kw.get("j", 1)), int(kw.get("K", 80))); sys.exit(0)
    if "bracket" in kw:
        Da, Db, z0re, z0im = (float(v) for v in kw["bracket"].split(",")); j, K, lev = int(kw.get("j", 1)), int(kw.get("K", 80)), float(kw.get("level", 0))
        ra, za = track(Da, j, K, complex(z0re, z0im)); rb, zb = track(Db, j, K, za); print(f"D {Da:g}: {za:.9f}   D {Db:g}: {zb:.9f}   (Re - {lev:g} changes sign: {(za.real - lev) * (zb.real - lev) < 0})")
        if (za.real - lev) * (zb.real - lev) >= 0: sys.exit(1)
        while abs(Db - Da) > 1e-3:
            Dm = (Da + Db) / 2; rm, zm = track(Dm, j, K, za + (zb - za) * (Dm - Da) / (Db - Da))
            if (zm.real - lev) * (za.real - lev) > 0: Da, za = Dm, zm
            else: Db, zb = Dm, zm
        print(f"Re = {lev:g} between D = {Da:.4f} and {Db:.4f}; at D = {(Da + Db) / 2:.4f} the rate is {za:.6f}, period 2 pi / Im = {2 * math.pi / za.imag:.3f}"); sys.exit(0)
    K0 = kw.get("K", "80"); bad = 0; allrows = []
    for D in kw.get("D", "12").split(","):
        for j in map(int, kw.get("j", "1,2,3").split(",")):
            K = (80 if D == "inf" else auto_K(D, j, float(kw.get("target", -4)))) if K0 == "auto" else int(K0)
            if K is None: print(f"D {D}  r_{j}  SKIP: no K up to 320 puts the limit below {kw.get('target', -4)}, or the series of c ends before the cone", flush=True); continue
            r, rows, real, pairs, unsure, w, big, seen, still, lim = case(D, j, K)
            if lim is None: print(f"D {D}  r_{j}  SKIP: the series of c ends before the cone (u_2 below u_c), so its late coefficient does not test the cone", flush=True); continue
            if isinstance(lim, tuple): print(f"D {D}  r_{j} = {float(r):.12f}  SKIP: the limit {lim[1]:+.2f} is above the planted rate 1, so the test cannot be checked here at K = {K}", flush=True); continue
            want = [0.0, 1.0, 2.0] if D == "inf" else [1.0]
            found = all(any(abs(v - t) < 1e-6 for v in real) for t in want); counted = math.isnan(w) or abs(w - (seen + (1 if False else 0))) < 0.05
            good = still and found and not unsure and counted; bad += not good; allrows += rows
            stable = [x for x in rows if float(x[7]) < 1e-6]; near = sorted((x for x in stable if x[9] == "pair"), key=lambda x: -float(x[4]))
            print(f"D {D}  r_{j} = {float(r):.12f}  limit {lim:.2f}  real {len(real)}  pairs {len(pairs)}  winding {w:.3f} against {seen}  moving {len(rows) - len(stable)}  "
                  f"nearest pair {(near[0][4] + ' ' + near[0][5] + 'i') if near else None}  {'OK' if good else 'FAIL: ' + ('no rate ' + str(want) if not found else 'strength moves' if not still else 'unsure box' if unsure else 'winding differs')}", flush=True)
            if "csv" in kw:
                with open(kw["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows([HEAD] + allrows)
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
