#!/usr/bin/env python3
"""conv_vmp.py: conv_v.py's series in v = u/(u + a) in multiprecision (python-flint), solved for every coefficient at once (#361).

With y = xi Y, sigma = u Z, eta = u E and T = u d/du = v(1 - v) d/dv, e = 1/n, e1 = e/(1 - e), the equations are
  (2T + 1 + omega d_theta) Y = c (Z + e((2T + 1) Z + u E Z)),        u (2T + 2 + omega d_theta) Z = c (2T Y + u E Y),
  2T c = c u E,                                                    (1 + e1(2T + 2)) E = P + e1 u E (P - E), P = (Y^2 + e u Z^2)/2.
Order by order they give c_l, E_l, Z_l and then Y_(l+1) from the Y below. The unknowns are all Y_(l, mu), l <= J, and omega; the last equation is
Y_(J+1) = 0. A Newton step is one pass: every field carries its derivatives by omega and Y_0 and one more column, the change forced by the
residuals below it, so K = (M + 1)/2 complex equations are left at the end. That needs no large matrix, starts from a state that is only
close, and PREC bits carry the recursion's growth. The numbers are midpoints, not enclosures.

    conv_vmp.py go STATE.npz M:J[,M:J...] --D=46 [--prec=250] [--out=FILE.json]      STATE from conv_v.py or field_start.py (its a is kept)
    conv_vmp.py go STATE.json M:J[,...] [--D=...] [--prec=...] [--out=FILE.json]       from an own state
    conv_vmp.py check [--mutate=quasi|closing]     conv_v.py at the same truncation, and a stored full solve; exit 1 when one fails"""
import json
import sys
import time

from flint import acb, acb_mat, arb, arb_mat, ctx

from conv_mp import Field, float_key


class SeriesV:
    def __init__(s, M, a, e, mutate=None):
        s.M, s.L, s.a, s.e, s.mutate = M, M + 1, a, e, mutate; s.o = [m for m in range(-s.L, s.L + 1) if m % 2]; s.v = [m for m in range(-s.L, s.L + 1) if m % 2 == 0]
        s.K = (M + 1) // 2; s.n = 2 * s.K + 2                 # value; d/d(omega), d/d(Im Y_01), d/d(Re, Im Y_0mu); the forced change

    def mul(s, A, B, rows, l0, l1, k):
        """the coefficient k of A B from A_l, l0 <= l < l1, with derivatives"""
        L, n, ca, cb, c, z = s.L, s.n, A.rows, B.rows, l1 - l0, acb(0)
        tb = [B.val[k - l][r - q + 2 * L] if -L <= r - q <= L else z for r in rows for l in range(l0, l1) for q in ca]
        ta = [A.val[k - l][r - q + 2 * L] if -L <= r - q <= L else z for r in rows for l in range(k - l1 + 1, k - l0 + 1) for q in cb]
        x = [y for l in range(l0, l1) for y in A.w[l]]; u = [y for l in range(k - l1 + 1, k - l0 + 1) for y in B.d[l]]
        return acb_mat(len(rows), c * len(ca), tb) * acb_mat(c * len(ca), n, x) + acb_mat(len(rows), c * len(cb), ta) * acb_mat(c * len(cb), n, u)

    def run(s, Yg, w):
        """one pass over the iterate Yg[l][k]: the fields, and the rows of Y_(J+1)"""
        n, L, o, v, e, K, a = s.n, s.L, s.o, s.v, s.e, s.K, s.a; e1 = e / (1 - e); z = acb(0); F = lambda r: Field(r, L); J = len(Yg) - 1
        Y, Z, V, W, UZ = (F(o) for _ in range(5)); C, E, Q, UE = (F(v) for _ in range(4)); mat = lambda f, r: acb_mat(len(r), n, f.w[-1])

        def diag(f, l, k, rows):                               # (k + i mu omega) f_l, with the omega derivative
            out = []
            for i, m in enumerate(rows):
                la = acb(k, m * w); q = [la * x for x in f.w[l][i * n:(i + 1) * n]]; q[1] += acb(0, m) * f.w[l][i * n]; out += q
            return acb_mat(len(rows), n, out)

        def put(f, m): f.add((m.mid()).entries(), n)
        kth = [(abs(m) - 1) // 2 for m in o]; give = lambda l, i: z if kth[i] >= K else (Yg[l][kth[i]] if o[i] > 0 else Yg[l][kth[i]].conjugate())
        first = [z] * (len(o) * n)
        for i, m in enumerate(o):
            if kth[i] < K:
                first[i * n] = give(0, i); sg = acb(0, 1 if m > 0 else -1)
                if kth[i] == 0: first[i * n + 2] = sg
                else: first[i * n + 1 + 2 * kth[i]] = acb(1); first[i * n + 2 + 2 * kth[i]] = sg
        Y.add(first, n); W.add([z] * len(first), n); UZ.add([z] * len(first), n); UE.add([z] * (len(v) * n), n); one = [z] * (len(v) * n); one[v.index(0) * n] = acb(1); C.add(one, n); s.miss = []
        for l in range(J + 1):
            if l:
                put(UE, acb_mat(len(v), n, UE.w[l - 1]) + acb_mat(len(v), n, E.w[l - 1]) * a); put(UZ, acb_mat(len(o), n, UZ.w[l - 1]) + acb_mat(len(o), n, Z.w[l - 1]) * a)
                put(C, (acb_mat(len(v), n, C.w[l - 1]) * (2 * (l - 1)) + s.mul(UE, C, v, 1, l + 1, l)) / (2 * l))
            p = s.mul(Y, Y, v, 0, l + 1, l) / 2
            if l: p = p + s.mul(UZ, Z, v, 1, l + 1, l) * (e / 2)
            h = p
            if l: h = h + acb_mat(len(v), n, E.w[l - 1]) * (2 * e1 * (l - 1)) + s.mul(UE, Q, v, 1, l + 1, l) * e1
            put(E, h / (1 + e1 * (2 * l + 2))); put(Q, p - acb_mat(len(v), n, E.w[l]))
            t = diag(Y, l, 2 * l + 1, o)
            if l > 1: t = t - acb_mat(len(o), n, Y.w[l - 1]) * (2 * (l - 1))
            if l: t = t - s.mul(C, V, o, 1, l + 1, l)
            put(V, t)
            if l: t = t + acb_mat(len(o), n, Z.w[l - 1]) * (2 * e * (l - 1)) - s.mul(UE, Z, o, 1, l + 1, l) * (e if s.mutate != "quasi" else 0)
            put(Z, t / (1 + e * (2 * l + 1)))
            t = diag(Z, l, 2 * l + 2, o) * a
            if l > 1: t = t - acb_mat(len(o), n, Z.w[l - 1]) * (2 * a * (l - 1))
            if l: t = t - s.mul(C, W, o, 1, l + 1, l + 1)
            put(W, t); t = t + acb_mat(len(o), n, Y.w[l]) * (4 * l) - s.mul(E, Y, o, 0, l + 1, l) * a
            if l > 1: t = t - acb_mat(len(o), n, Y.w[l - 1]) * (2 * (l - 1))
            f = (t / (2 * (l + 1))).mid().entries()
            if l == J: return Y, ([x + (acb(1e-6) if i % n == 0 else 0) for i, x in enumerate(f)] if s.mutate == "closing" else f)
            for i in range(len(o)):
                if kth[i] >= K: f[i * n:(i + 1) * n] = [z] * n; continue
                g = give(l + 1, i); r = f[i * n] - g; f[i * n + n - 1] += r; f[i * n] = g
                if o[i] > 0: s.miss.append(r)
            Y.add(f, n)

    def step(s, Yg, w):
        """the residual's largest entry and the Newton step (dY, d omega)"""
        n, K = s.n, s.K; Y, f = s.run(Yg, w); at = [s.o.index(2 * i + 1) for i in range(K)]; big = max((abs(x).mid() for x in s.miss + [f[r * n] for r in at]), key=float_key)
        A = [[(f[r * n + 1 + q].real if p == 0 else f[r * n + 1 + q].imag) for q in range(2 * K)] for r in at for p in (0, 1)]
        b = [[-((f[r * n] + f[r * n + n - 1]).real if p == 0 else (f[r * n] + f[r * n + n - 1]).imag)] for r in at for p in (0, 1)]
        A = [[x / max((abs(y).mid() for y in row), key=float_key) for x in row + c] for row, c in zip(A, b)]
        X = arb_mat([r[:-1] for r in A]).solve(arb_mat([[r[-1]] for r in A]), algorithm="approx"); d = acb_mat(2 * K + 1, 1, [acb(X[i, 0].mid()) for i in range(2 * K)] + [acb(1)])
        return big, [(acb_mat(K, 2 * K + 1, [y for r in at for y in Y.w[l][r * n + 1:(r + 1) * n]]) * d).mid().entries() for l in range(len(Yg))], X[0, 0].mid()

    def newton(s, Yg, w, it=25, tol=-20, show=None):
        k, lam = 0, 1.0; big, d, dw = s.step(Yg, w)
        while k < it:
            k += 1; y = [[(p + q * arb(lam)).mid() for p, q in zip(u, v)] for u, v in zip(Yg, d)]; b, d2, dw2 = s.step(y, (w + dw * arb(lam)).mid()); size = float_key(max((abs(x).mid() for v in d for x in v), key=float_key))
            if show: print(f"{show}    it {k}: residual {float_key(b):.1f} (was {float_key(big):.1f}), step {size:.1f}, in omega {float_key(abs(dw)):.1f}, damping {lam:.3g}", flush=True)
            if b < big * (1 + arb(0.5) * 0) or size < tol: Yg, w, big, d, dw = y, (w + dw * arb(lam)).mid(), b, d2, dw2; lam = min(1.0, 4 * lam)
            else: lam /= 4
            if size < tol or lam < 1e-5: break
        return Yg, w, float_key(big), size


def load(path):
    """Y, omega, a from an own state or one of conv_v.py"""
    if path.endswith(".json"): q = json.load(open(path)); return [[acb(arb(x), arb(y)) for x, y in r] for r in q["Y"]], arb(q["omega"]), arb(q["a"]), q["D"]
    import numpy as np
    z = np.load(path); J, K, x = int(z["J"]), (int(z["M"]) + 1) // 2, z["x"]; Y = x[:2 * (J + 1) * K].reshape(J + 1, K, 2); return [[acb(float(p), float(q)) for p, q in r] for r in Y], arb(float(x[-1])), arb(float(z["a"])), None


def fit(Yg, M, J):
    K = (M + 1) // 2; out = [(r + [acb(0)] * K)[:K] for r in Yg[:J + 1]]; return out + [[acb(0)] * K for _ in range(J + 1 - len(out))]


def check(mutate):
    import numpy as np
    from conv_v import AT46, first
    ctx.prec = 250; bad = 0; q, x, r, _, _ = first(AT46[0], 9, 50, 0.09); K = q.K; Y = [[acb(float(p), float(z)) for p, z in v] for v in x[:2 * (q.J + 1) * K].reshape(q.J + 1, K, 2)]; Y[0][0] = acb(0, Y[0][0].imag); w = arb(float(x[-1])); e = 1 / (arb(str(AT46[0])) - 2)
    for M, J, want, tol, what in ((9, 50, 2 * np.pi / x[-1], 1e-11, "conv_v.py's"), (13, 60, AT46[1], 2e-8, "the stored solve")):
        Y, w, r, st = SeriesV(M, arb(0.09), e, mutate).newton(fit(Y, M, J), w, it=8); d = float((2 * arb.pi() / w).mid()) - want; ok = r < -30 and abs(d) < tol; bad += not ok
        print("ok  " if ok else "FAIL", f"D {AT46[0]}, {M} harmonics, {J} powers: residual 1e{r:.0f}, Delta minus {what} {d:+.1e}", flush=True)
    return bad


if __name__ == "__main__":
    if sys.argv[1] == "check": bad = check(dict(v[2:].split("=", 1) for v in sys.argv[2:]).get("mutate")); print("PASS" if not bad else f"{bad} FAILED"); sys.exit(1 if bad else 0)
    a = [x for x in sys.argv[1:] if not x.startswith("--")]; kw = dict(x[2:].split("=", 1) for x in sys.argv[1:] if x.startswith("--")); ctx.prec = int(kw.get("prec", 250))
    Y, w, A, D = load(a[1]); D = kw.get("D", D); e = 1 / (arb(D) - 2); tag = kw.get("tag", ""); old = None; Y[0][0] = acb(0, Y[0][0].imag)
    for M, J in ((int(p), int(q)) for p, q in (v.split(":") for v in a[2].split(","))):
        t0 = time.time(); s = SeriesV(M, A, e, kw.get("mutate")); Y = fit(Y, M, J); Y, w, r, st = s.newton(Y, w, show=tag if "show" in kw else None); Dl = 2 * arb.pi() / w; m = [max(float_key(abs(x)) for x in Y[l]) for l in (J // 2, J)]
        print(f"{tag}M {M} J {J} D {D}: Delta {Dl.str(22, radius=False)}  A {abs(Y[0][0]).str(14, radius=False)}  residual 1e{r:.0f}, step 1e{st:.0f}, tail 1e{m[1]:.1f}" + ("" if old is None else f", change {float_key(abs(Dl - old)):.1f}") + (f", minus {kw['want']}: {float(Dl.mid()) - float(kw['want']):+.2e}" if "want" in kw else "") + f"  {time.time() - t0:.0f} s", flush=True)
        if st > -8: sys.exit(1)
        old = Dl.mid()
        if "out" in kw: json.dump(dict(M=M, J=J, D=D, a=A.str(40, radius=False), omega=w.str(60, radius=False), Delta=Dl.str(60, radius=False), Y=[[[x.real.str(50, radius=False), x.imag.str(50, radius=False)] for x in r] for r in Y]), open(kw["out"], "w"))
