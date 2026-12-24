#!/usr/bin/env python3
"""conv_mp.py: the convergent center series of conv.py in multiprecision (python-flint), reduced to its first coefficients (#361).

conv.py's rows 0, ..., J - 1 give D_(j+1) from the coefficients below it, so its whole system is equivalent to K = (M + 1)/2
complex equations D_(J+1, mu) = 0 for D_(0, mu) (with Re D_(0,1) = 0) and omega. The recursion amplifies an error in those by a
factor that grows like a factorial of J: float64 cannot carry it, PREC bits can, and the factor is then what makes the closure
exact: the error of D_(J+1) = 0 falls faster than any power. The Jacobian is exact (tangents carried along).
The numbers are midpoints, not enclosures.

    conv_mp.py zero NAME M:J0:J1:STEP[,M:J0:J1:STEP...] [--D=inf] [--prec=700] [--out=FILE.json]     from conv.py's ZEROS
    conv_mp.py go FILE.json M:J0:J1:STEP[,...] [--D=inf] [--prec=700] [--out=FILE.json]
    conv_mp.py center CENTER.json KEY M:J0:J1:STEP[,...] [--prec=700] [--rate=1] [--out=FILE.json]      from a full solve's center (center_dd.py), at its own D
    conv_mp.py check [--mutate=quasi|kinetic]     against stored values to 20 digits and more; exit 1 when one fails"""
import json
import math
import sys
import time

from flint import acb, acb_mat, arb, arb_mat, ctx, fmpq


class Field:
    """orders 0, 1, ... of one field: values by harmonic, and rows of (value, tangents)"""
    def __init__(s, rows, L): s.rows, s.L, s.val, s.w, s.d, s.zero = rows, L, [], [], [], acb(0)
    def add(s, flat, n):
        v = [s.zero] * (4 * s.L + 1)
        for i, r in enumerate(s.rows): v[r + 2 * s.L] = flat[i * n]
        s.val.append(v); s.w.append(flat); s.d.append([s.zero if i % n == 0 else x for i, x in enumerate(flat)])
    def scaled(s, c, n, f):
        """append c times the last order of f"""
        s.add([c * x for x in f.w[-1]], n)


class Series:
    def __init__(s, M, e, mutate=None):
        s.M, s.L, s.e, s.mutate = M, M + 1, e, mutate; s.o = [m for m in range(-s.L, s.L + 1) if m % 2]; s.v = [m for m in range(-s.L, s.L + 1) if m % 2 == 0]
        s.K = (M + 1) // 2; s.n = 2 * s.K + 1                 # value, then d/d(omega), d/d(Im D_01), d/d(Re, Im D_0mu)

    def run(s, D0, w, J):
        """D_(j) up to j = J + 1; the residual D_(J+1, mu) and its Jacobian"""
        n, L, o, v, e, K = s.n, s.L, s.o, s.v, s.e, s.K; e1 = e / (1 - e); I = acb(0, 1); z = acb(0); F = lambda r: Field(r, L)
        D, Dj, S, Se, G, C, H, Q = F(o), F(o), F(o), F(o), F(v), F(v), F(v), F(v)          # Dj = 2j D, Se = (1 + e(2j+1)) S, Q = P - H

        def mul(A, B, rows, l0, l1, k):                        # sum over l0 <= l < l1 of A_l B_(k - l), with tangents
            ca, cb, c = A.rows, B.rows, l1 - l0
            tb = [B.val[k - l][r - q + 2 * L] if -L <= r - q <= L else z for r in rows for l in range(l0, l1) for q in ca]
            ta = [A.val[k - l][r - q + 2 * L] if -L <= r - q <= L else z for r in rows for l in range(k - l1 + 1, k - l0 + 1) for q in cb]
            x = [y for l in range(l0, l1) for y in A.w[l]]; u = [y for l in range(k - l1 + 1, k - l0 + 1) for y in B.d[l]]
            return acb_mat(len(rows), c * len(ca), tb) * acb_mat(c * len(ca), n, x) + acb_mat(len(rows), c * len(cb), ta) * acb_mat(c * len(cb), n, u)

        first = [z] * (len(o) * n)
        for i, m in enumerate(o):
            k = (abs(m) - 1) // 2
            if k < K:
                first[i * n] = D0[k] if m > 0 else D0[k].conjugate(); sg = 1 if m > 0 else -1
                if k == 0: first[i * n + 2] = sg * I
                else: first[i * n + 1 + 2 * k] = acb(1); first[i * n + 2 + 2 * k] = sg * I
        D.add(first, n); Dj.add([z] * len(first), n); one = [z] * (len(v) * n); one[v.index(0) * n] = acb(1); G.add(one, n)
        for f in (C, H, Q): f.add([z] * len(one), n)

        def order(m):
            a = mul(D, D, v, 0, m, m - 1) / 2
            if m > 1 and e: a = a + mul(S, S, v, 0, m - 1, m - 2) * (e / 2)
            h = a
            if m > 1 and e: h = h + mul(H, Q, v, 1, m, m) * e1
            h = (h / (1 + 2 * m * e1)).mid(); H.add(h.entries(), n); Q.add((a - h).mid().entries(), n)
            c = mul(G, H, v, 0, m, m).mid(); C.add(c.entries(), n); G.add((c / (2 * m)).mid().entries(), n)

        def diag(flat, k, rows, val):                          # (k + i mu omega) times rows, with the omega tangent
            out = list(flat)
            for i, m in enumerate(rows):
                la = acb(k, m * w)
                for q in range(n): out[i * n + q] = la * flat[i * n + q]
                out[i * n + 1] += acb(0, m) * val[i * n]
            return acb_mat(len(rows), n, out)
        for j in range(J + 1):
            t = diag(D.w[j], 2 * j + 1, o, D.w[j])
            if j:
                t = t - mul(S if s.mutate == "kinetic" else Se, G, o, 0, j, j) * (0 if s.mutate == "quasi" else 1)
                if e: t = t - mul(S, C, o, 0, j, j) * e
            t = (t / (1 + e * (2 * j + 1))).mid(); S.add(t.entries(), n); Se.scaled(1 + e * (2 * j + 1), n, S)
            order(j + 1)
            q = diag(S.w[j], 2 * j + 2, o, S.w[j]) - mul(D, C, o, 0, j + 1, j + 1)
            if j: q = q - mul(Dj, G, o, 1, j + 1, j + 1)
            D.add((q / (2 * (j + 1))).mid().entries(), n); Dj.scaled(acb(2 * (j + 1)), n, D)
        return D

    def approach(s, D0, w, J, show=""):
        """the same zero from a start that is only close: D_(J+1) = q times its value at the start, q from 1 to 0"""
        D = s.run(D0, w, J); goal = [D.w[J + 1][s.o.index(2 * i + 1) * s.n] for i in range(s.K)]; q, h, k = 1.0, 0.25, 0
        while q > 0 and h > 1e-3 and k < 60:
            k += 1; t = max(0.0, q - h); a, b, D, ls = s.newton(D0, w, J, it=7, tol=arb("1e-12"), goal=[g * t for g in goal])
            if ls < -6 and abs(b - w) < 0.05: D0, w, q, h = a, b, t, 1.6 * h
            else: h /= 2
        if show: print(f"{show}M {s.M} J {J}: approach ends at q {q:.4f} in {k} solves, Delta {(2 * arb.pi() / w).str(12, radius=False)}  A {abs(D0[0]).str(10, radius=False)}", flush=True)
        return D0, w, q

    def newton(s, D0, w, J, it=12, tol=None, goal=None, rate=None):
        """Newton's method for D_(J+1, mu) = goal (0), or with rate = (b, c) for D_(J+1) = b D_J - c D_(J-1)"""
        n, K = s.n, s.K; tol = tol or arb(2) ** (-ctx.prec // 3); last = None
        for k in range(it):
            D = s.run(D0, w, J); f = list(D.w[J + 1]) if rate is None else [x - rate[0] * y + rate[1] * z for x, y, z in zip(D.w[J + 1], D.w[J], D.w[J - 1])]; rows = [s.o.index(2 * i + 1) for i in range(K)]
            if goal is not None:
                for i, r in enumerate(rows): f[r * n] = f[r * n] - goal[i]
            A = [[(f[r * n + 1 + q].real if p == 0 else f[r * n + 1 + q].imag) for q in range(2 * K)] for r in rows for p in (0, 1)]
            b = [[-(f[r * n].real if p == 0 else f[r * n].imag)] for r in rows for p in (0, 1)]
            A = [[x / max((abs(y).mid() for y in row), key=float_key) for x in row + c] for row, c in zip(A, b)]
            X = arb_mat([r[:-1] for r in A]).solve(arb_mat([[r[-1]] for r in A]), algorithm="approx"); d = [X[i, 0].mid() for i in range(2 * K)]
            step = max((abs(x) for x in d), key=float_key); lam = arb(1) if step < 0.05 else arb(0.05) / step
            w = (w + lam * d[0]).mid(); D0 = [(D0[i] + lam * (acb(0, d[1]) if i == 0 else acb(d[2 * i], d[2 * i + 1]))).mid() for i in range(K)]; ls = float_key(step)
            if step < tol: return D0, w, D, ls
            if last is not None and ls > last + 3 and k > 4: break
            last = ls
        return D0, w, D, ls


def float_key(x):
    """log10 of a positive arb, for comparisons far outside float64's range"""
    return float(x.log() / arb(10).log()) if x > 0 else -1e9


def rate(D, M, j, W=3):
    """b, c of D_(i+1) = b D_i - c D_(i-1) from the orders j - W, ..., j + 1: the pair of nearest singularities rho e^(+-i phi); and rho, phi"""
    r = range(1, min(M, 13) + 1, 2); f = lambda i, m: D.val[i][m + 2 * D.L]; A = [[0.0] * 2 for _ in range(2)]; y = [0.0] * 2
    for i in range(j - W + 1, j + 1):
        top = max((abs(f(i, m)).mid() for m in r), key=float_key)
        for m in r:
            u, v, q = (complex(float((f(k, m) / top).real.mid()), float((f(k, m) / top).imag.mid())) for k in (i, i - 1, i + 1))
            for p, z in enumerate((u, -v)): y[p] += (z.conjugate() * q).real; A[p][0] += (z.conjugate() * u).real; A[p][1] += (z.conjugate() * -v).real
    d = A[0][0] * A[1][1] - A[0][1] * A[1][0]; b, c = (y[0] * A[1][1] - A[0][1] * y[1]) / d, (A[0][0] * y[1] - A[1][0] * y[0]) / d; h = abs(c) ** -0.5
    return (arb(b), arb(c)), h, math.degrees(math.acos(max(-1, min(1, b * h / 2))))


def climb_rate(D0, w, M, Js, e, tag="", show=True, tol="1e-14"):
    """raise J with the series closed at the measured rate, taken from the orders below J of the last solve (of the start's own series at first)"""
    s = Series(M, e); D0 = (list(D0) + [acb(0)] * s.K)[:s.K]; D = s.run(D0, w, Js[0]); jr = Js[0] - 1; old = None
    for J in Js:
        t0 = time.time(); r, h, ph = rate(D, M, min(jr, J - 1)); a, b, D1, ls = s.newton(D0, w, J, it=14, tol=arb(tol), rate=r); Dl = 2 * arb.pi() / b
        if show: print(f"{tag}M {M} J {J}: closed at rate {h:.4f}, {ph:.0f} deg; Delta {Dl.str(16, radius=False)}  A {abs(a[0]).str(12, radius=False)}  last step 1e{ls:.0f}" + ("" if old is None else f"  change {float_key(abs(Dl - old)):.1f}") + f"  {time.time() - t0:.1f} s", flush=True)
        if ls > -8: return None
        D0, w, D, old, jr = a, b, D1, Dl.mid(), J
    return D0, w, D


def radius(D, J):
    m = [max(float_key(abs(x)) for x in D.val[j] if x != 0) for j in (J // 2, 3 * J // 4)]
    return 10 ** (-(m[1] - m[0]) / (3 * J // 4 - J // 2))


W0 = lambda: 2 * arb.pi() / arb("1.64389375")


def climb(D0, w, steps, e, mutate=None, show=True, tag="", near=False):
    """steps (M, J0, J1, dJ): raise J, each solve started from the last"""
    old = None
    for M, J0, J1, dJ in steps:
        s = Series(M, e, mutate); D0 = (list(D0) + [acb(0)] * s.K)[:s.K]
        if near:
            D0, w, q = s.approach(D0, w, J0, tag)
            if q > 0: return None
        for J in list(range(J0, J1, dJ)) + [J1]:
            t0 = time.time(); a, b, D, ls = s.newton(D0, w, J)
            if ls > -10: print(f"{tag}M {M} J {J}: no convergence, last step 1e{ls:.0f}", flush=True); return None
            D0, w = a, b; Dl = 2 * arb.pi() / w; ch = "" if old is None else f"  change {float_key(abs(Dl - old)) if Dl != old else -999:.1f}"; old = Dl.mid()
            if show: print(f"{tag}M {M} J {J}: Delta {Dl.str(40, radius=False)}  A {abs(D0[0]).str(20, radius=False)}  radius {radius(D, J):.4f}  last step 1e{ls:.0f}{ch}  {time.time()-t0:.1f} s", flush=True)
    return D0, w, D


def dump(f, M, J, D0, w, D): json.dump(dict(M=M, J=J, omega=w.str(60, radius=False), Delta=(2 * arb.pi() / w).str(60, radius=False), D0=[[x.real.str(60, radius=False), x.imag.str(60, radius=False)] for x in D0]), open(f, "w"), indent=1)


def check(mutate):
    from conv import ZEROS
    ctx.prec = 500; bad = 0
    M, A, w, H = ZEROS["first1"]; r = climb([acb(0, -arb(A))], arb(w) * W0(), [(1, 30, 60, 10)], arb(0), mutate, show=False)
    a = abs(r[0][0]) - arb("2.542148047617") if r else arb(1); ok = abs(a) < arb("1e-12"); bad += not ok; print("ok  " if ok else "FAIL", "M = 1 zero: A minus the stored value", a.str(3, radius=False))
    r = climb([acb(0, -arb("3.77059458050512828441054")), acb("0.01035351667408314161843", "-0.28036654632493338873929")], arb("1.12859250448639893999616") * W0(), [(3, 46, 66, 10)], arb(0), mutate, show=False)
    a = abs(r[0][0]) - arb("3.77059458050512828441054") if r else arb(1); ok = abs(a) < arb("1e-20"); bad += not ok; print("ok  " if ok else "FAIL", "second solution, M = 3: A minus the certified value", a.str(3, radius=False))
    import conv                                              # D = 1000, where the 1/n terms count: conv.py at the same truncation
    M, A, w, H = ZEROS["first"]; s = conv.Conv(3, 40, 0.06); x = s.newton(s.forward(A, w * conv.W0, H))[0]; q = conv.Conv(3, 40, 0.06, 1 / 998); x = q.newton(q.lift(s, x))[0]
    r = climb([acb(0, -arb(A))] + [acb(c, -b) for b, c in H], arb(w) * W0(), [(3, 40, 40, 1)], 1 / arb(998), mutate, show=False)
    a = float((r[1] - arb(float(x[-1]))).mid()) if r else 1.0; ok = abs(a) < 1e-12; bad += not ok; print("ok  " if ok else "FAIL", f"D 1000, M = 3: omega minus conv.py's {a:.1e}")
    return bad


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--")]; kw = dict(x[2:].split("=", 1) for x in sys.argv[1:] if x.startswith("--")); ctx.prec = int(kw.get("prec", 700))
    if a[0] == "check": bad = check(kw.get("mutate")); print("PASS" if not bad else f"{bad} FAILED"); sys.exit(1 if bad else 0)
    at = json.load(open(a[1]))[a[2]]["D"] if a[0] == "center" else kw.get("D", "inf"); e = arb(0) if at == "inf" else 1 / (arb(at) - 2)
    steps = [tuple(int(x) for x in v.split(":")) for v in a[3 if a[0] == "center" else 2].split(",")]
    if a[0] == "zero":
        from conv import ZEROS
        M, A, w, H = ZEROS[a[1]]; D0 = [acb(0, -arb(A))] + [acb(c, -b) for b, c in H]; w = arb(w) * W0()
    elif a[0] == "center":
        q = json.load(open(a[1]))[a[2]]; D0 = [acb(arb(x), arb(y)) for x, y in q["coef"][0]][:(steps[0][0] + 1) // 2]; w = arb(q["omega"]); D0[0] = acb(0, D0[0].imag)
    else: q = json.load(open(a[1])); D0 = [acb(arb(x), arb(y)) for x, y in q["D0"]]; w = arb(q["omega"])
    if "rate" in kw: M, J0, J1, dJ = steps[0]; r = climb_rate(D0, w, M, list(range(J0, J1 + 1, dJ)), e, tag=kw.get("tag", ""))
    else: r = climb(D0, w, steps, e, tag=kw.get("tag", ""), near=a[0] == "center")
    if r is None: sys.exit(1)
    if "out" in kw: dump(kw["out"], steps[-1][0], steps[-1][2], *r)
