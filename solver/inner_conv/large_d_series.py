#!/usr/bin/env python3
"""large_d_series.py: the echo period as a power series in e = 1/(D - 2), every coefficient from the equations at D = infinity, no solve at a finite D and no fit.

The fields of conv_v.py (y = xi Y, sigma = u Z, u = x^2/n, v = u/(u + a)) and the frequency w are written as X = sum_j X_j e^j.  The equations
    (1 + 2 delta + w d_theta) Y = c (Z + e [(1 + 2 delta) Z + (u E) Z]),   (2 + 2 delta + w d_theta) Z = c [2 (1 - v)^2 Y_v / a + E Y],
    E + 2 e1 (1 + delta) E = Q/2 + e1 (u E)(Q/2 - E),  Q = Y^2 + e u Z^2,  2 (1 - v)^2 c_v = a c E,  c(0) = 1,  e1 = e/(1 - e) = e + e^2 + ...
give order j as L X_j = -(terms of the lower orders) with ONE linear operator L, the derivative of the equations at D = infinity.  In v: polynomials of degree J; in theta: odd
harmonics to M on G points of a half period.  L is factored in float64 and each X_j refined with residuals in `--prec` bits.

    large_d_series.py run STATE OUT.json [--J= --M= --a= --K=40 --prec=400 --G=]      STATE: a ladder text state at D = infinity ("M J a", w, then Y_k, Z_k by harmonic)
    large_d_series.py check STATE [--J=60 --M=21 --K=5] [--mutate=kinetic]            puts X_0 + ... + X_K e^K into the finite-D equations of conv_v.py: the residual in the powers below 20 and the first
                                                                                     four harmonics (above them the two truncations differ) must fall as e^(K + 1); without the term
                                                                                     2 e delta Z (kinetic) it falls as e, and the check exits 1
large_d_period.py turns the w_j into the period at any D and tests it against the solved points."""
import json, sys, time
import numpy as np
from flint import arb, arb_series, ctx, fmpq
KW = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and "=" in v); ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]


def read(path):
    t = open(path).read().split(); M, J, a, w = int(t[0]), int(t[1]), t[2], t[3]; K = (M + 1) // 2; v = t[4:]; assert len(v) == 4 * K * (J + 1), (len(v), K, J)
    f = lambda j, part, h, c: v[(2 * j + part) * 2 * K + 2 * h + c]
    return M, J, a, w, f


class Eq:
    def __init__(s, M, J, a, G):
        s.M, s.J, s.G, s.K, s.N = M, J, G, (M + 1) // 2, J + 1; s.a = arb(a); s.mu = [2 * h + 1 for h in range(s.K)]; ctx.cap = s.N
        cs = [(arb(fmpq(i, G)).cos_pi(), arb(fmpq(i, G)).sin_pi()) for i in range(2 * G)]; s.co = [[cs[m * g % (2 * G)][0] for g in range(G)] for m in s.mu]; s.si = [[cs[m * g % (2 * G)][1] for g in range(G)] for m in s.mu]
        s.r = arb_series([arb(k + 1) for k in range(s.N)], s.N)                                         # 1/(1 - v)^2
        s.fco, s.fsi = np.array([[float(x) for x in r] for r in s.co]), np.array([[float(x) for x in r] for r in s.si])

    ser = lambda s, c: arb_series(c, s.N)
    def cf(s, f): c = f.coeffs(); return c + [arb(0)] * (s.N - len(c))
    def grid(s, h):                                                                                      # h[mu] = (re series, im series) -> G series: sum 2 Re(h e^(i mu th))
        out = []
        for g in range(s.G):
            t = arb_series([0], s.N)
            for m in range(s.K): t += h[m][0] * (2 * s.co[m][g]) - h[m][1] * (2 * s.si[m][g])
            out.append(t)
        return out
    def modes(s, f):                                                                                     # projection of an odd field on the odd harmonics
        out = []
        for m in range(s.K):
            re, im = arb_series([0], s.N), arb_series([0], s.N)
            for g in range(s.G): re += f[g] * s.co[m][g]; im -= f[g] * s.si[m][g]
            out.append((re / s.G, im / s.G))
        return out
    def U(s, f):                                                                                         # u f = a v/(1 - v) f
        o, t = [arb(0)], arb(0)
        for x in s.cf(f)[:-1]: t += x; o.append(s.a * t)
        return s.ser(o)
    def dl(s, f):                                                                                        # delta f = v (1 - v) f_v
        c = s.cf(f); return s.ser([k * c[k] - (k - 1) * c[k - 1] if k else arb(0) for k in range(s.N)])
    def DY(s, f):                                                                                        # 2 (1 - v)^2 f_v / a, closed by f_(J+1) = 0
        c = s.cf(f) + [arb(0)]; return s.ser([2 * ((k + 1) * c[k + 1] - 2 * k * c[k] + ((k - 1) * c[k - 1] if k else 0)) / s.a for k in range(s.N)])
    def S(s, E): return s.ser((E * s.r * (s.a / 2)).integral().coeffs()[:s.N])                           # ln c


def mids(h): return [tuple(arb_series([x.mid() for x in p.coeffs()], p.prec) for p in q) for q in h]


class Solve:
    """the orders found so far, on the grid: Y, Z, their theta derivatives, E, c, S, W, B, T (what e1 multiplies in the equation of E)"""
    def __init__(s, q): s.q = q; s.w = []; s.hY, s.hZ = [], []; s.Y, s.Z, s.Yt, s.Zt, s.E, s.uE, s.X, s.c, s.S, s.W, s.B, s.Tsum = ([] for _ in range(12))

    def conv(s, key, A, B, j, g, fixed=False):
        """sum_i A_i B_(j - i) at the grid point g.  The part of the orders already known is formed once per order: all of it (fixed), or 1 <= i <= j - 1"""
        if (key, g) not in s.known:
            t = arb_series([0], s.q.N)
            for i in range(0 if fixed else 1, j + 1 if fixed else j): t += A[i][g] * B[j - i][g]
            s.known[key, g] = t
        t = s.known[key, g]
        if fixed: return t
        return t + A[0][g] * B[j][g] + (A[j][g] * B[0][g] if j else 0)

    def dth(s, h): return [(-m * p[1], m * p[0]) for m, p in zip(s.q.mu, h)]                             # d/dtheta of the harmonics

    def fields(s, j, hY, hZ, w):
        """all fields of order j from X_j = (hY, hZ, w), given the lower orders; returns the residual's harmonics and leaves the fields in s"""
        q = s.q; G = range(q.G); Yg, Zg = q.grid(hY), q.grid(hZ)
        for L, x in ((s.Y, Yg), (s.Z, Zg), (s.hY, hY), (s.hZ, hZ), (s.w, w), (s.Yt, q.grid(s.dth(hY))), (s.Zt, q.grid(s.dth(hZ)))): del L[j:]; L.append(x)
        for L in (s.E, s.uE, s.X, s.c, s.S, s.W, s.B, s.Tsum): del L[j:]
        if j != s.order: s.known, s.order = {}, j; s.low = [q.U(s.conv("ZZ", s.Z, s.Z, j - 1, g, True)) if j else arb_series([0], q.N) for g in G]
        half = [(s.conv("YY", s.Y, s.Y, j, g) + s.low[g]) / 2 for g in G]
        E = [half[g] + (s.Tsum[j - 1][g] if j else 0) for g in G]; s.E.append(E); s.uE.append([q.U(x) for x in E]); s.X.append([half[g] - E[g] for g in G])
        s.S.append([q.S(x) for x in E])
        if j == 0: s.c.append([x.exp() for x in s.S[0]])
        else:
            for g in G:
                if ("c", g) not in s.known: s.known["c", g] = sum((s.S[i][g] * s.c[j - i][g] * i for i in range(1, j)), arb_series([0], q.N)) / j
            s.c.append([s.known["c", g] + s.S[j][g] * s.c[0][g] for g in G])
        s.W.append([Zg[g] + ((s.Z[j - 1][g] + (0 if KW.get("mutate") == "kinetic" else 2) * q.dl(s.Z[j - 1][g]) + s.conv("uZ", s.uE, s.Z, j - 1, g, True)) if j else 0) for g in G])
        s.B.append([q.DY(Yg[g]) + s.conv("EY", s.E, s.Y, j, g) for g in G])
        out = []
        for part, (F, Ft, R) in enumerate(((s.Y, s.Yt, s.W), (s.Z, s.Zt, s.B))):
            f = []
            for g in G:
                t = F[j][g] * (part + 1) + 2 * q.dl(F[j][g])
                if ("w", part, g) not in s.known: s.known["w", part, g] = sum((Ft[j - i][g] * s.w[i] for i in range(1, j)), arb_series([0], q.N))
                t += s.known["w", part, g] + Ft[j][g] * s.w[0] + (Ft[0][g] * s.w[j] if j else 0)
                f.append(t - s.conv(("cR", part), s.c, R, j, g))
            out.append(q.modes(f))
        return out

    def close(s, j):
        """what order j + 1 needs: the running sum of T"""
        q = s.q; s.known = {}; T = [s.conv("T", s.uE, s.X, j, g, True) - 2 * (s.E[j][g] + q.dl(s.E[j][g])) for g in range(q.G)]; s.Tsum.append([T[g] + (s.Tsum[j - 1][g] if j else 0) for g in range(q.G)])


def jacobian(s):
    """L in float64: rows and columns (part, power, harmonic, re/im), w in the place of Im Y_(0,1)"""
    q = s.q; N, G, K = q.N, q.G, q.K; fl = lambda f: np.array([float(x) for x in q.cf(f)]); idx = np.arange(N)[:, None] - np.arange(N)[None, :]; low = idx >= 0
    tz = lambda c: np.where(low, c[np.abs(idx)], 0.0); a = float(q.a); w0 = float(s.w[0]); It = np.zeros((N, N)); It[np.arange(1, N), np.arange(N - 1)] = 1 / np.arange(1, N); r = tz(np.arange(1, N + 1.0))
    k = np.arange(N); dl = np.diag(k * 1.0); dl[k[1:], k[:-1]] -= k[:-1]; DY = np.diag(-4.0 * k / a); DY[k[:-1], k[1:]] += 2 * k[1:] / a; DY[k[1:], k[:-1]] += 2 * k[:-1] / a
    syn = np.stack([2 * q.fco, -2 * q.fsi], 1).reshape(2 * K, G); pro = np.stack([q.fco, -q.fsi], 1).reshape(2 * K, G) / G; n = 4 * K * N; A = np.zeros((2, N, 2 * K, 2, N, 2 * K))
    for g in range(G):
        Y, Z, E, c, B = (tz(fl(x[0][g])) for x in (s.Y, s.Z, s.E, s.c, s.B)); dc = c @ It @ r @ Y * (a / 2); P = np.einsum("a,b->ab", pro[:, g], syn[:, g])
        for i, j, m in ((0, 0, -Z @ dc), (0, 1, -c), (1, 0, -B @ dc - c @ (DY + Y @ Y + E))): A[i, :, :, j] += np.einsum("kl,ab->kalb", m, P)
    for part in (0, 1):
        for h in range(2 * K):
            A[part, :, h, part, :, h] += (part + 1) * np.eye(N) + 2 * dl; m = q.mu[h // 2] * w0
            A[part, :, h, part, :, h ^ 1] += np.eye(N) * (-m if h % 2 == 0 else m)
    A = A.reshape(n, n); h = np.stack([np.stack([np.stack([fl(p[0]), fl(p[1])], 1) for p in s.dth(H[0])], 1).reshape(N, 2 * K) for H in (s.hY, s.hZ)]).ravel(); A[:, 1] = h
    return A


def vec(R):
    N = R[0][0][0].prec; return [R[p][m][c][k] for p in (0, 1) for k in range(N) for m in range(len(R[0])) for c in (0, 1)]


def unvec(v, K, N, w=None):
    f = lambda p, m, c: arb_series([v[((p * N + k) * K + m) * 2 + c] if (p, k, m, c) != (0, 0, 0, 1) else 0 for k in range(N)], N); return [[(f(p, m, 0), f(p, m, 1)) for m in range(K)] for p in (0, 1)]


def run(path, out=None):
    ctx.prec = int(KW.get("prec", 400)); M0, J0, a0, w, f = read(path); M, J = int(KW.get("M", M0)), int(KW.get("J", J0)); G = int(KW.get("G", (3 * M + 5) // 2)); K = int(KW.get("K", 40)); a = KW.get("a", a0); t0 = time.time()
    q = Eq(M, J, a, G); s = Solve(q); s.order = -1; s.X0 = []; old = arb(a0); lam = 1 - old / q.a                     # v0 = u/(u + a0) as a series in v = u/(u + a): v0 = (a/a0) v / (1 - (1 - a/a0) v)
    ra = q.a / old; v0 = arb_series([0] + [ra * (1 - ra) ** (k - 1) for k in range(1, q.N)], q.N)
    def start(part, m, c):
        x = [arb(f(k, part, m, c)) if k <= J0 and m < (M0 + 1) // 2 else arb(0) for k in range(J0 + 1)]
        if a == a0: return arb_series([(x + [arb(0)] * q.N)[k] for k in range(q.N)], q.N)
        t = arb_series([0], q.N)
        for y in reversed(x): t = t * v0 + y
        return t
    from scipy.linalg import lu_factor, lu_solve
    h = [mids([(start(p, m, 0), start(p, m, 1)) for m in range(q.K)]) for p in (0, 1)]; w = arb(w); n = 4 * q.K * q.N; R = s.fields(0, h[0], h[1], w); A = jacobian(s); sc = np.abs(A).max(1); lu = lu_factor(A / sc[:, None]); tol = 10.0 ** (-0.301 * ctx.prec * 0.8)
    print(f"M {M} J {J} a {float(q.a):.5f} G {G} unknowns {n}, matrix and factors {time.time() - t0:.1f} s", flush=True); res = {"M": M, "J": J, "a": str(a), "G": G, "prec": ctx.prec, "state": path.split("/")[-1], "w": [], "size": []}
    for j in range(K + 1):
        if j: h, w = [[(arb_series([0], q.N),) * 2 for _ in range(q.K)] for _ in (0, 1)], arb(0); R = s.fields(j, h[0], h[1], w)
        last = None; top = 0.0
        for it in range(60):
            r = vec(R); big = max(abs(float(x.mid())) for x in r); unit = big or 1.0; b = np.array([float((x / unit).mid()) for x in r]) / sc; d = lu_solve(lu, b); step = float(np.abs(d).max()) * unit
            dv = [arb(x) * unit for x in d]; dw = dv[1]; H = unvec(dv, q.K, q.N); h = [mids([(h[p][m][0] - H[p][m][0], h[p][m][1] - H[p][m][1]) for m in range(q.K)]) for p in (0, 1)]; w = (w - dw).mid(); top = max(top, step); R = s.fields(j, h[0], h[1], w)
            if step < tol * top or (j == 0 and step < tol): break
            if last is not None and step > 0.5 * last and it > 3: break
            last = step
        s.close(j); res["w"].append(w.str(60, radius=False)); res["size"].append(top)
        s.X0.append((h[0], h[1], w))
        print(f"order {j:3d}: w_j {float(w):+.12e}  ratio {float(w) / float(s.w[j - 1]) if j else 0:+.4f}  passes {it + 1}, last step {step:.1e} of {top:.1e}  [{time.time() - t0:.0f} s]", flush=True); out and json.dump(res, open(out, "w"))
    return s


def check(path):
    from conv_v import ConvV
    for k, v in (("J", 60), ("M", 21), ("K", 5), ("prec", 300)): KW.setdefault(k, v)
    s = run(path); q = s.q; K = int(KW["K"]); last = None; ok = True
    X = [np.array([[[float(x) for x in q.cf(p)] for p in pair] for h in o[:2] for pair in h]).reshape(2, q.K, 2, q.N).transpose(0, 3, 1, 2).ravel() for o in s.X0]
    for e in (0.02, 0.01, 0.005):
        c = ConvV(q.M, q.J, float(q.a), e); x = np.append(sum(v * e ** j for j, v in enumerate(X)), sum(float(o[2]) * e ** j for j, o in enumerate(s.X0))); r = np.abs(c.res(x)[: c.n]).reshape(2, q.N, q.K, 2)[:, :20, :4].max()
        if last: rate = np.log2(last / r); ok &= rate > K + 0.5; print(f"  e {e}: residual {r:.2e}, falls as e^{rate:.2f}")
        else: print(f"  e {e}: residual {r:.2e}")
        last = r
    print("PASS" if ok else "FAIL", f"(at least e^{K + 0.5} wanted)"); return int(not ok)


if __name__ == "__main__":
    if ARGS and ARGS[0] == "run": run(ARGS[1], ARGS[2])
    elif ARGS and ARGS[0] == "check": sys.exit(check(ARGS[1]))
    else: sys.exit(__doc__)
