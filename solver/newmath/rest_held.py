#!/usr/bin/env python3
"""Fields that are not solutions: the misfit of a half period as the sum of two parts (notes/REST_LENGTH.md section 7, #1326).

Hold the half period h and the size A of the field at the center. Two pushes mu_i (r/R)^p_i of H at the center's reversal close the half period, and
    c = sum mu_i g(p_i),   g(p) = p^(lam-1) (1 + a/p + b/p^2),   lam = n h/(2 w) + i pi/w,   w the area of one reversal on the light cone,
is the misfit on the cone. a and b come from the answer of the two pushes to a third one at the same field. Notation as in rest_length.py.

Run from the repository's root as `python3 solver/newmath/rest_held.py CMD`. A CMD exits 1 when a bar is missed, and each --mutate= must exit 1.

  start  DIR K OUT.pkl                                   solution K at D 4, closed, as a start. DIR as in rest_wave.py
  start  FLOW.txt OUT.pkl                                 solution 5 at D 4 from a flow_period state, read onto these grids
  walk   START.pkl ROWS.jsonl END.pkl H,A,STEP ...       straight to each (h, A) in turn, a row per field; stops after --limit=500 seconds and goes on from END.pkl
  again  START.pkl OUTDIR WALK [WALK ...]                the fields of these walks once more, in order, with the center's path and the state of each kept as one .npz;
                                                         fields that OUTDIR has are skipped
  pairs  FIELD.pkl                                       c at one field from several pairs of pushes, and with a bump put in whose c is known
  enter  ROWS.jsonl ...                                  the rows of new walks into rest_held.csv (D 5: rest_held_D5.csv)
  tails  [--mutate=mass|sign]                            point 1 of the forecast: the tails alone, where the core's part is small
  line                                                   point 2: straight from one solution to the next, 2 to 3, 3 to 4 and as far as it was walked 4 to 5
  fit    [--mutate=one]                                  both parts free, c = exp(alpha) - exp(beta), alpha and beta polynomials in h and A: the first part against the tails'
                                                         closed form, and the zeros, with the fields near them left out. one: a single part
  beyond [--far=0.4]                                     the closed forms of both parts, each times the exponential of a linear function of h and A fitted to the fields:
                                                         solution 3 without the fields near it, and solutions 4 to 6. far: leaves out all fields within that distance of
                                                         solutions 2 and 3, and then misses
  core   [--mutate=mass|turn]                            the slopes of ln(core/tails) from the free fit against the closed form of the core's wave
  paths  OUTDIR                                          rest_held_wave.csv from the .npz files of `again`: the core's wave calculated from the center's field of each
  wave   [--mutate=mass|period]                          the calculated wave against the one that the free fit needs, on all those fields
  plant                                                  the same fit on a made-up sum that is no such polynomial
  plot   [--check]                                       rest_held.svg
  plotwave [--check]                                     rest_held_wave.svg

--points=N changes the grid, --push=P1,P2 the pushes. walk: --second=P1,P2 reads every field from a second pair too, --keep=DIR keeps every state,
--bar=B accepts a Newton step below B (3e-5 by default; the closing matrix's own noise passes that beyond h 7.5), --verbose=1 prints every step,
--pieces=S doubles the pieces of a start that has S/2. Keep them near 0.3 in the clock: with 0.6 Newton's method fails at these steps. Float64, D 4. One field takes about a minute on one core."""
import json
import math
import os
import pickle
import sys
import time

import numpy as np
from scipy.linalg import lu_factor, lu_solve

HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
DD = float(KW.get("D", 4))
argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import center_flip as cf  # noqa: E402
import rest_length as rl  # noqa: E402
from center_flow import flow  # noqa: E402
sys.argv = argv

THIRD = [8, 11, 14, 17, 22, 27, 33, 42, 50, 58]


class Held(cf.Pushed):
    """half a period from one reversal of the center to the next, with h and A given and the two pushes unknown"""
    P = tuple(float(v) for v in KW.get("push", "20,38").split(","))
    bump = None                                             # (eps, size) of a shape exp(-(ln X/eps)^2) that is put in and not solved for

    def begin(q):
        q.mu, q.sign = np.zeros(2), np.sign(q.H[0][0])
        q.A = abs(q.H[0][0]) * math.sqrt(2)

    def system(q):
        """closing matrix with the two pushes last, residual, and the change of the residual with h"""
        off = np.cumsum([0] + [f.M for f in q.f])
        T, X = off[-1], q.f[0].g.X
        M, b, dh = np.zeros((T + 2, T + 2)), np.zeros(T + 2), np.zeros(T + 2)
        for j, f in enumerate(q.f):
            k = (j + 1) % q.S
            to, sg = slice(off[k], off[k + 1]), 1 if k else -1
            _, steps = f.evolve(q.H[j], q.h / q.S, q.rtol)
            H, Z = f.tangent(q.H[j], steps)
            to_next = f.g.matrix(q.f[k].g.X)
            M[to, off[j]:off[j + 1]] += to_next @ Z
            M[to, to] -= sg * np.eye(q.f[k].M)
            b[to], dh[to] = sg * q.H[k] - to_next @ H, to_next @ f.rhs(H) / q.S
            if k == 0:
                for i in (0, 1):
                    b[to] += q.mu[i] * X**q.P[i]
                    M[to, T + i] = -X**q.P[i]
                if q.bump:
                    b[to] += q.bump[1] * np.exp(-(np.log(np.maximum(X, 1e-300)) / q.bump[0])**2)
        slope = q.f[0].g.slope[0] * q.f[0].g.X1 * 5
        M[T, :off[1]], b[T] = slope, -slope @ q.H[0]        # the center's field turns over at the start
        M[T + 1, 0], b[T + 1] = 1, q.sign * q.A / math.sqrt(2) - q.H[0][0]
        return M, b, dh, off

    def move(q, x, off, cut=1.0):
        q.H = [H + cut * x[off[j]:off[j + 1]] for j, H in enumerate(q.H)]
        q.mu = q.mu + cut * x[-2:]

    def solve(q, most=7, bar=None):
        bar = bar or float(KW.get("bar", 3e-5))
        last = 1e9
        for q.its in range(1, most + 1):
            M, b, dh, off = q.system()
            lu = lu_factor(M, overwrite_a=True, check_finite=False)
            x = lu_solve(lu, b, check_finite=False)
            q.size = abs(x[:-2]).max()
            if "verbose" in KW:
                print(f"        its {q.its} resid {abs(b[:-2]).max():.2e} step {q.size:.2e} mu {q.mu[0]:+.2e} {q.mu[1]:+.2e}", flush=True)
            q.move(x, off, min(1.0, 0.3 / q.size))
            q.last = lu, dh, off
            if q.size < bar:
                return True
            if q.size > 30 or (q.its > 3 and q.size > 2 * last):
                return False
            last = q.size
        return q.size < bar / 3

    def tangents(q):
        """change of all unknowns with h, with A, and with a third push of each p in THIRD, from the last matrix"""
        lu, dh, off = q.last
        R = np.zeros((len(dh), 2 + len(THIRD)))
        R[:, 0] = -dh
        R[-1, 1] = q.sign / math.sqrt(2)
        for i, p in enumerate(THIRD):
            R[:off[1], 2 + i] = q.f[0].g.X**p
        return lu_solve(lu, R, check_finite=False), off

    def on_cone(q, sub=4):
        """area w of one reversal, clock from the push to the middle of the next exact reversal, sign of q_v at the push"""
        from scipy.interpolate import CubicSpline
        t, g, s = [], [], math.sqrt(q.n + 1)
        for j, f in enumerate(q.f):
            for i in range(sub):
                H = f.evolve(q.H[j], q.h / q.S * i / sub, 1e-9)[0] if i else q.H[j]
                t.append((j + i / sub) * q.h / q.S)
                g.append(-math.sqrt(2) * (f.g.P[-1] @ f.rhs(H)))
        t, g = np.array(t), np.array(g)
        w = CubicSpline(np.r_[t, q.h], np.r_[1 - g**2, 1 - g[0]**2]).integrate(0, q.h)
        u = np.linspace(0, 1.6 * q.h, 20001)
        v = CubicSpline(np.r_[t, t + q.h, t + 2 * q.h], np.r_[g, -g, g])(u) * np.sign(g[0])
        return float(w), float(u[np.argmax((v < 1 / s) & (u > 0.05 * q.h))]), float(np.sign(q.f[0].g.q_v(q.H[0])[-1]))

    def regrid(q):
        size = [f.g.core(H) for f, H in zip(q.f, q.H)]
        for j in range(q.S):
            x1 = 0.45 * min(size[j], 1.25 * min(size[j - 1], size[(j + 1) % q.S]))
            if abs(math.log(x1 / q.f[j].g.X1)) > 0.3:
                new = flow(q.n, x1, N=q.N)
                q.H[j], q.f[j] = q.f[j].g.at(q.H[j], new.g.X), new

    def copy(q):
        return dict(h=q.h, A=q.A, mu=q.mu.copy(), f=list(q.f), H=[H.copy() for H in q.H])

    def back(q, c):
        q.h, q.A, q.mu, q.f, q.H = c["h"], c["A"], c["mu"].copy(), list(c["f"]), [H.copy() for H in c["H"]]

    def keep(q, path):
        pickle.dump(dict(n=q.n, S=q.S, N=q.N, rtol=q.rtol, h=q.h, A=q.A, mu=q.mu, P=q.P, sign=q.sign, X1=[f.g.X1 for f in q.f], H=q.H), open(path, "wb"))


def load(path):
    d = pickle.load(open(path, "rb"))
    q = Held.__new__(Held)
    for a in ("n", "S", "N", "rtol", "h", "A", "mu", "H"):
        setattr(q, a, d[a])
    q.sign = d.get("sign", d.get("sgn"))
    q.f = [flow(q.n, x, N=q.N) for x in d["X1"]]
    if int(KW.get("pieces", 0)) == 2 * q.S:                 # a new piece in the middle of each
        mid = [f.evolve(H, q.h / q.S / 2, 1e-10)[0] for f, H in zip(q.f, q.H)]
        q.S, q.f, q.H = 2 * q.S, [f for f in q.f for _ in (0, 1)], [H for two in zip(q.H, mid) for H in two]
    if tuple(d.get("P", ())) != q.P:
        q.mu = np.zeros(2)
    N = int(KW.get("points", q.N))
    if N != q.N:
        f = [flow(q.n, g.g.X1, N=N) for g in q.f]
        q.H, q.f, q.N = [a.g.at(H, b.g.X) for a, b, H in zip(q.f, f, q.H)], f, N
    return q


def row(q, seconds=0.0):
    """everything that the reading needs, as plain numbers"""
    x, _ = q.tangents()
    w, wait, q0 = q.on_cone()
    return dict(n=q.n, h=q.h, A=q.A, mu=list(q.mu), dmu_dh=list(x[-2:, 0]), dmu_dA=list(x[-2:, 1]), third=THIRD, answer=[list(x[-2:, 2 + i]) for i in range(len(THIRD))], P=q.P,
                w=w, wait=wait, q0=q0, its=q.its, size=q.size, S=q.S, N=q.N, seconds=round(seconds))


def read(r):
    """c, its slopes in h and A, how well the law holds, lam, g at the two pushes, and a, b"""
    lam, p = complex(r.get("n", DD - 2) * r["h"] / 2 / r["w"], math.pi / r["w"]), np.array(r["P"])
    t, D = np.array(r["third"], float), np.array(r["answer"])      # g(t) + D1 g(p1) + D2 g(p2) = 0
    i = (t >= 11) & (np.abs(D[:, 0]) + np.abs(D[:, 1]) > 0)
    t, D = t[i], D[i]

    def u(x, k):
        return x**(lam - 1 - k)
    col = [(u(t, k) + D[:, 0] * u(p[0], k) + D[:, 1] * u(p[1], k)) / np.abs(u(t, 0)) for k in (0, 1, 2)]
    z = np.linalg.lstsq(np.stack(col[1:], 1), -col[0], rcond=None)[0]
    miss = math.sqrt(np.mean(np.abs(np.stack(col[1:], 1) @ z + col[0])**2))
    g = u(p, 0) + z[0] * u(p, 1) + z[1] * u(p, 2)
    return complex(np.dot(r["mu"], g)), complex(np.dot(r["dmu_dh"], g)), complex(np.dot(r["dmu_dA"], g)), miss, lam, g, z


def tails_part(r, mass=None):
    """the part of the later reversals' tails in c, closed form with its phase"""
    n = r.get("n", DD - 2)
    s, h = math.sqrt(n + 1), r["h"]
    th, m = math.atanh(s / 3), math.sqrt(mass or 2 - n / 4)
    lam, d = complex(n * h / 2 / r["w"], math.pi / r["w"]), n * h / 2
    chi = (n * r["wait"] + math.log(2)) / (s + 1)
    a = 4 * rl.between(n + 2, th).real * math.exp(-2 * chi - (3 - s) * (d - chi) / 2)
    return -r["q0"] * a * np.exp(lam * math.log(m * n * math.exp(th) / (s - 1))) / (math.sqrt(2) * n * n)


def flow_file(path, N=18, rtol=1e-10):
    """a solution of solver/newmath/flow_period (its .txt file) as the Solution of center_flow.py: H on each piece, read onto this program's grids"""
    from center_flow import Solution
    from scipy.optimize import brentq
    t = np.array(open(path).read().split()[2:], float)
    dim, h, S = t[0] + t[1], t[2] + t[3], int(t[4])
    n0, nn, nf, jn, wn, wf, x1, xs, K = t[5:14]
    n0, nn, nf, jn, K = int(n0), int(nn), int(nf), int(jn), int(K)

    def edge(i):
        return -x1 - sum(wn if q < jn else wf for q in range(i))

    def cheb(m):
        return -np.cos(np.pi * np.arange(m) / (m - 1))

    def weights(m):
        return (-1.0)**np.arange(m) * np.r_[0.5, np.ones(m - 2), 0.5]

    def bary(z, x, w, f):
        d = np.subtract.outer(z, x)
        hit = np.abs(d) < 1e-14
        c = w / np.where(hit, 1, d)
        return np.where(hit.any(1), f[hit.argmax(1)], (c @ f) / c.sum(1))

    def piece(j, u):
        """the field of a piece with j domains in ln X as a function of X, and its points"""
        doms = [(i, nn if i < jn else nf, edge(i + 1), wn if i < jn else wf) for i in range(j - 1, -1, -1)]
        X, a = [np.exp(edge(j)) * (cheb(n0) + 1) / 2], [0]
        X[0][0] = 0.0
        for _, m, lo, width in doms:
            a.append(a[-1] + len(X[-1]) - 1)
            X.append(np.exp(lo + (cheb(m) + 1) / 2 * width))
        ser = u[len(u) - K - 1:]
        m = a[-1] + len(X[-1])
        f = np.r_[u[:m - 1], ser @ (-x1 / xs)**np.arange(K + 1)]

        def H(x):
            x = np.minimum(np.atleast_1d(np.asarray(x, float)), 1.0)
            l = np.log(np.maximum(x, 1e-300))
            out = np.polynomial.polynomial.polyval(l / xs, ser)
            core = x <= X[0][-1] * (1 + 1e-13)
            out[core] = bary(x[core], X[0], weights(n0), f[:n0])
            for q, (i, m, lo, width) in enumerate(doms):
                sel = ~core & (l <= -x1) & (l > lo - 1e-13 * (q > 0)) & (l <= lo + width + 1e-13)
                if sel.any():
                    out[sel] = bary(l[sel], np.log(X[q + 1]), weights(m), f[a[q + 1]:a[q + 1] + m])
            return out
        return H, np.concatenate([X[0]] + [v[1:] for v in X[1:]])[:-1], f[:-1]

    o, pos = Solution.__new__(Solution), 14
    o.n, o.h, o.S, o.rtol, o.f, o.H, o.worst = dim, h, S, rtol, [], [], 0.0
    for j in range(S):
        J, mm = int(t[pos]), int(t[pos + 1])
        u = t[pos + 2:pos + 2 + 2 * mm].reshape(mm, 2).sum(1)
        pos += 2 + 2 * mm
        Hj, Xj, fj = piece(J, u)
        o.worst = max(o.worst, abs(Hj(Xj) - fj).max())
        f = flow(o.n, 0.02, N=N)
        for _ in range(6):
            g = flow(o.n, 0.45 * f.g.core(Hj(f.g.X)), N=N)
            if g is f:
                break
            f = g
        o.f.append(f)
        o.H.append(Hj(f.g.X))
    assert pos == len(t), "the file has more pieces than it says"
    s = np.linspace(0, o.h, 4 * S + 1)
    w = np.array([o.omega(v) for v in s])
    i = np.where(w[:-1] * w[1:] < 0)[0][0]
    o.reversal = brentq(o.omega, s[i], s[i + 1], xtol=1e-9)
    o.sign = np.sign(o.omega(o.reversal + 0.3 * o.h))
    return o


def start():
    if ARGS[1].endswith(".txt"):
        o, out, k = flow_file(ARGS[1]), ARGS[2], 5
        print(f"{ARGS[1]}: D {o.n + 2:g} h {o.h:.10f} pieces {o.S}, its points read back within {o.worst:.1e}")
    else:
        directory, k, out = ARGS[1], int(ARGS[2]), ARGS[3]
        o = cf.solution(directory, (k, DD), pieces=max(8, 6 * k - 6))
    q = Held(o, int(KW.get("S", {2: 14, 3: 20}.get(k, 26))), N=int(KW.get("points", 20)), rtol=1e-10)
    q.begin()
    print(q.solve(), q.h, q.A, q.mu)
    q.keep(out)
    return 0


def told(q, sec):
    r = row(q, sec)
    c, _, _, miss, _, _, _ = read(r)
    ct = tails_part(r)
    print(f"h {q.h:.4f} A {q.A:.4f} mu {q.mu[0]:+.3e} {q.mu[1]:+.3e} its {q.its} {sec:.0f}s law {miss:.1e}  c/c_t {rl.show(c / ct)}  core/tails {rl.show(1 - c / ct)}", flush=True)
    return r


def walk():
    t0, q, limit = time.time(), load(ARGS[1]), float(KW.get("limit", 500))
    rows, end = open(ARGS[2], "a"), ARGS[3]

    def put(sec):
        r = told(q, sec)
        if "second" in KW:                                  # the same field from another pair of pushes, started where c is the same
            c, at, first, kept = read(r)[0], q.copy(), q.P, q.last
            q.P = tuple(float(v) for v in KW["second"].split(","))
            z, lam = read(r)[6], read(r)[4]
            g = [x**(lam - 1) * (1 + z[0] / x + z[1] / x**2) for x in q.P]
            q.mu = np.linalg.solve([[v.real for v in g], [v.imag for v in g]], [c.real, c.imag])
            r["second"] = [float("nan")] * 2
            if q.solve(4):
                other = read(row(q))[0]
                r["second"] = [other.real, other.imag]
                print(f"      from {KW['second']}: {rl.show(other / tails_part(r))}, off by {100 * abs(other - c) / abs(tails_part(r)):.2f} % of the tails'", flush=True)
            q.P, q.last = first, kept
            q.back(at)
        rows.write(json.dumps(r) + "\n")
        rows.flush()
        q.keep(end)
        if "keep" in KW:
            os.makedirs(KW["keep"], exist_ok=True)
            q.keep(os.path.join(KW["keep"], f"h{q.h:.5f}_A{q.A:.5f}.pkl"))
    if not q.solve():
        print("the start does not close", q.size)
        return 1
    put(time.time() - t0)
    for way in ARGS[4:]:
        h1, A1, step = map(float, way.split(","))
        before = None                                       # slope along the way at the field before, and its distance
        while math.hypot(h1 - q.h, A1 - q.A) > 1e-9:
            far = math.hypot(h1 - q.h, A1 - q.A)
            part, was, t1 = min(1.0, step / far), q.copy(), time.time()
            x, off = q.tangents()
            dh, dA, kept = part * (h1 - q.h), part * (A1 - q.A), q.last
            along, go = (x[:, 0] * (h1 - q.h) + x[:, 1] * (A1 - q.A)) / far, part * far
            bend = (along - before[0]) / before[1] if before and len(before[0]) == len(along) and before[2] == [id(f) for f in q.f] else 0
            grids = [id(f) for f in q.f]
            q.h, q.A = q.h + dh, q.A + dA
            q.move(along * go + bend * go**2 / 2, off)
            q.regrid()
            try:
                ok = q.solve()
            except (RuntimeError, np.linalg.LinAlgError):
                ok = False
            if not ok:
                q.back(was)
                q.last, step = kept, step / 2
                if step < 0.01:
                    print(f"stops at h {q.h:.4f} A {q.A:.4f}")
                    return 1
                continue
            before = along, go, grids
            put(time.time() - t1)
            if q.its <= 3:
                step *= 1.25
            if time.time() - t0 > limit:
                print("time")
                return 0
    print("there")
    return 0


def pairs():
    import mpmath as mp
    got, back = [], []
    for P in ((14, 27), (20, 38), (28, 54)):
        Held.P = tuple(map(float, P))
        q = load(ARGS[1])
        q.solve()
        r = told(q, 0)
        c, _, _, _, lam, _, z = read(r)
        got.append(c)
    for eps in (0.07, 0.1, 0.14):
        q = load(ARGS[1])                                   # the last pair
        q.bump = eps, 2e-6
        q.solve()
        c1 = read(row(q))[0]
        k = [mp.mpf(1), z[0] / (1 - lam), z[1] / (1 - lam) / (2 - lam)]      # the functional x^(-lam) (k0 + k1 x + k2 x^2), from g(p)
        terms = [complex(2e-6 * k[j] * mp.mpf(eps)**(j + 1 - lam) * mp.gamma((j + 1 - lam) / 2) / 2 / mp.gamma(1 - lam)) for j in range(3)]
        back.append((c - c1) / sum(terms))
        print(f"   bump of width {eps}: c moves by {c - c1:.5g}, known {sum(terms):.5g} (last term {abs(terms[2] / sum(terms)):.1%}), ratio {rl.show(back[-1])}", flush=True)
    off = max(abs(a / got[1] - 1) for a in got)
    a = rl.verdict(off < 0.03, f"three pairs of pushes give one c within {100 * off:.1f} % (bar 3 %)")
    b = rl.verdict(min(abs(v - 1) for v in back) < 0.03, f"the bump comes back within {100 * min(abs(v - 1) for v in back):.1f} % at the best width (bar 3 %)")
    return 0 if a and b else 1


def center_path(q, sub=10):
    """clock, field at the center and on the cone at that outgoing ray, and ln of the center's time left, over half a period from the center's reversal"""
    t, center_, cone, rate = [], [], [], []
    for j, f in enumerate(q.f):
        H, last = q.H[j], 0.0
        for i in range(sub):
            s = q.h / q.S * i / sub
            if i:
                H, last = f.evolve(H, s - last, 1e-9)[0], s
            G = f.g.terms(H)[2]
            t.append(j * q.h / q.S + s)
            center_.append(H[0])
            cone.append(f.g.P[-1] @ H)
            rate.append(2 / G[-1])                              # du/ds over the cone's radius, u the proper time at the center
    return tuple(map(np.array, (t, center_, cone, rate)))


def again():
    import csv
    t0, q, out = time.time(), load(ARGS[1]), ARGS[2]
    os.makedirs(out, exist_ok=True)
    todo = [(r["walk"], float(r["h"]), float(r["A"])) for w in ARGS[3:] for r in csv.DictReader(open(CSV)) if r["walk"] == w]
    print("start", q.solve(), flush=True)

    def name(h, A):
        return os.path.join(out, f"h{h:.5f}_A{A:.5f}")
    for walk_, h1, A1 in todo:
        if os.path.exists(name(h1, A1) + ".npz"):
            if os.path.exists(name(h1, A1) + ".pkl") and math.hypot(h1 - q.h, A1 - q.A) > 1e-9:
                q = load(name(h1, A1) + ".pkl")
                q.solve()
            continue
        if time.time() - t0 > float(KW.get("limit", 520)):
            print("time")
            return 0
        step, t1 = 1.0, time.time()
        while math.hypot(h1 - q.h, A1 - q.A) > 1e-9:
            was, kept = q.copy(), q.last
            x, off = q.tangents()
            dh, dA = step * (h1 - q.h), step * (A1 - q.A)
            q.h, q.A = q.h + dh, q.A + dA
            q.move(x[:, 0] * dh + x[:, 1] * dA, off)
            q.regrid()
            try:
                ok = q.solve()
            except (RuntimeError, np.linalg.LinAlgError):
                ok = False
            if ok:
                step = 1.0
            else:
                q.back(was)
                q.last, step = kept, step / 2
                if step < 0.05:
                    print(f"stops before h {h1:.4f} A {A1:.4f}")
                    return 1
        r = row(q)
        t, a, b, u = center_path(q)
        np.savez_compressed(name(h1, A1) + ".npz", h=q.h, A=q.A, mu=q.mu, clock=t, center=a, cone=b, rate=u, w=r["w"], wait=r["wait"], q0=r["q0"], sign=q.sign)
        q.keep(name(h1, A1) + ".pkl")
        print(f"{walk_} h {q.h:.4f} A {q.A:.4f} its {q.its} {time.time() - t1:.0f}s c/c_t {rl.show(read(r)[0] / tails_part(r))}", flush=True)
    print("done")
    return 0


CSV = os.path.join(HERE, KW.get("csv", "rest_held.csv" if DD == 4 else f"rest_held_D{DD:g}.csv"))
FIELDS = ["pair", "walk", "h", "A", "c_re", "c_im", "c_h_re", "c_h_im", "c_A_re", "c_A_im", "lam_re", "lam_im", "wait", "q0", "w", "law", "step", "second_off", "points"]
SOLVED_BY_D = {4.0: {2: (3.8481542612570783, 4.1034483276), 3: (5.662486172721211, 5.8894683692), 4: (7.505759526, 7.690241912), 5: (9.34408321, 9.46455), 6: (11.19586274, 11.23603)},
                5.0: {2: (2.959082954409716, 2.5776390197983687), 3: (4.270734796408843, 3.6680451592278707)}}
SOLVED = SOLVED_BY_D.get(DD, {})


def pair_of(name):
    """line34x lies between solutions 3 and 4, line45x between 4 and 5, all other walks between 2 and 3"""
    return {"line34": "3-4", "line45": "4-5"}.get(name[:6], "2-3")


def enter():
    import csv
    rows = {i: {"pair": "2-3", "second_off": "", **r} for i, r in enumerate(csv.DictReader(open(CSV)))} if os.path.exists(CSV) else {}
    have = {r["walk"] for r in rows.values()}                                   # a walk that the table has stays as it is
    for path in ARGS[1:]:
        name = os.path.basename(path).split(".")[0]
        if name in have:
            continue
        for text in open(path):
            r = json.loads(text)
            if r.get("n", DD - 2) != DD - 2:
                sys.exit(f"{path} is a field of n = {r['n']:g}: run with --D={r['n'] + 2:g}")
            c, ch, cA, miss, lam, _, _ = read(r)
            two = "" if "second" not in r else f"{abs(complex(*r['second']) - c) / abs(tails_part(r)):.1e}"      # the two readings' difference over the tails' part
            v = [pair_of(name), name, f"{r['h']:.9f}", f"{r['A']:.9f}"] + [f"{x:.8e}" for z in (c, ch, cA) for x in (z.real, z.imag)]
            v += [f"{lam.real:.8f}", f"{lam.imag:.8f}", f"{r['wait']:.5f}", f"{r['q0']:.0f}", f"{r['w']:.8f}", f"{miss:.1e}", f"{r['size']:.0e}", two, r["N"]]
            key = (v[0], round(r["h"], 6), round(r["A"], 6)) if pair_of(name) != "2-3" else (name, len(rows))
            if key not in rows or (two and not rows[key]["second_off"]):        # a field of 3-4 or 4-5 that was walked twice counts once, the row with two readings
                rows[key] = dict(zip(FIELDS, v))
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows.values())
    print(len(rows), "fields")
    return 0


def fields(*walks, pair="2-3"):
    import csv
    out = []
    for r in csv.DictReader(open(CSV)):
        if r["pair"] == pair and (not walks or r["walk"].startswith(walks)) and float(r["step"]) < (1e-5 if pair == "2-3" else 1e-4):
            v = {k: float(r[k]) for k in FIELDS[2:-1] if k != "second_off"}
            v["second_off"] = float(r["second_off"]) if r["second_off"] else None
            v.update(walk=r["walk"], c=complex(v["c_re"], v["c_im"]), lam=complex(v["lam_re"], v["lam_im"]))
            v["ct"] = tails_part(v, 2.0 if MUT == "mass" else None) * (-1 if MUT == "sign" else 1)
            out.append(v)
    return out


def powers(h, A, order):
    u, v = h - 4.7, A - 5.0
    return np.stack([u**i * v**(j - i) for j in range(order + 1) for i in range(j + 1)], -1)


def two_parts(h, A, c, orders=(1, 2), one=False, tries=40):
    """c = exp(alpha) - exp(beta) by least squares of c over its own size; returns the two functions and the rms"""
    from scipy.optimize import least_squares
    Ba, Bb = powers(h, A, orders[0]), powers(h, A, orders[1])
    na, nb = Ba.shape[1], Bb.shape[1]
    scale = np.abs(c) + 0.05 * np.median(np.abs(c))

    def split(x):
        return x[:na] + 1j * x[na:2 * na], x[2 * na:2 * na + nb] + 1j * x[2 * na + nb:]

    def miss(x):
        a, b = split(x)
        v = ((0 if one else np.exp(np.clip((Ba @ a).real, -40, 40) + 1j * (Ba @ a).imag)) - np.exp(np.clip((Bb @ b).real, -40, 40) + 1j * (Bb @ b).imag) - c) / scale
        return np.r_[v.real, v.imag]
    best, rng = None, np.random.default_rng(4)
    for _ in range(tries):
        x0 = np.r_[np.log(np.median(np.abs(c))) + rng.normal(0, 1), rng.normal(0, 1, na - 1), rng.uniform(-3, 3), rng.normal(0, 1, na - 1),
                   np.log(np.median(np.abs(c))) + rng.normal(0, 1), rng.normal(0, 2, 2), rng.normal(0, 0.2, nb - 3), rng.uniform(-3, 3), rng.normal(0, 3, 2), rng.normal(0, 0.2, nb - 3)]
        o = least_squares(miss, x0, max_nfev=400)
        best = o if best is None or o.cost < best.cost else best
    a, b = split(best.x)
    return lambda h, A: np.exp(powers(h, A, orders[0]) @ a), lambda h, A: np.exp(powers(h, A, orders[1]) @ b), math.sqrt(2 * best.cost / len(c))


def zero_of(f, near, scale):
    """the zero of f closest to `near`, from starts around it that are not it; a zero counts when f falls below 1e-7 of scale"""
    from scipy.optimize import least_squares
    found = []
    for i in range(12):
        x0 = np.array(near) + 0.35 * np.array([math.cos(i * math.pi / 6), math.sin(i * math.pi / 6)])
        o = least_squares(lambda u: (lambda z: (z.real, z.imag))(complex(f(np.array(u[0]), np.array(u[1]))) / scale), x0, xtol=1e-14, ftol=1e-14, gtol=1e-14)
        if math.sqrt(2 * o.cost) < 1e-7:
            found.append(o.x)
    return min(found, key=lambda u: math.hypot(u[0] - near[0], u[1] - near[1])) if found else np.array([np.nan, np.nan])


def tails():
    ok, seen = True, 0
    for r in fields():
        u = r["c"] / r["ct"]
        if abs(1 - u) < 0.35:
            seen += 1
            good = 0.7 < abs(u) < 1.1 and abs(np.angle(u)) < 2 * math.pi * 0.06
            ok &= good
            print(f"{r['walk']:8s} h {r['h']:.4f} A {r['A']:.4f}: c over the tails' part {rl.show(u)}" + ("" if good else "   over the bar"))
    low = [r for r in fields() if r["A"] - 1.02 * r["h"] > max(q["A"] - 1.02 * q["h"] for q in fields()) - 0.15]
    for r in low:
        print(f"   farthest: h {r['h']:.4f} A {r['A']:.4f}: {rl.show(r['c'] / r['ct'])}")
    return 0 if rl.verdict(ok and seen > 2, f"{seen} fields with a small core's part: c is the tails' part, 0.7 to 1.1 in size and 0.06 of a turn") else 1


def line():
    good = True
    for pair, walk_ in (("2-3", "line23"), ("3-4", "line34"), ("4-5", "line45")):
        R = sorted(fields(walk_, pair=pair), key=lambda r: r["h"])
        out = [r for r in R if r["second_off"] is not None and not r["second_off"] < 0.05]
        R = [r for r in R if r not in out]
        if len(R) < 3:
            continue
        u = np.array([1 - r["c"] / r["ct"] for r in R])
        turn = np.unwrap(np.angle(u)) / 2 / math.pi
        turn -= turn[0]
        for r, v, x in zip(R, u, turn):
            print(f"{pair} h {r['h']:.4f} A {r['A']:.4f}: core over tails {abs(v):.3f}, {x:+.3f} turns" + (f", second reading {100 * r['second_off']:.2f} % off" if r["second_off"] is not None else ""))
        two = [r["second_off"] for r in R if r["second_off"] is not None]
        whole = abs(R[0]["h"] - SOLVED[int(pair[0])][0]) < 1e-4 and abs(R[-1]["h"] - SOLVED[int(pair[2])][0]) < 1e-4
        back = max([y - x for x, y in zip(turn, turn[1:])])
        good &= rl.verdict(back < 1e-3 and 0.6 < abs(u).min() and abs(u).max() < 1.6, f"{pair}: {len(R)} fields, {len(out)} left out, {abs(turn[-1]):.3f} of a turn" + ("" if whole else " (not the whole way)")
                           + f", never back, size {abs(u).min():.2f} to {abs(u).max():.2f} (bars 0.6 and 1.6)" + (f"; two readings at {len(two)}, at most {100 * max(two):.1f} % of the tails' apart" if two else ""))
    return 0 if good else 1


def away(R, k, far=0.4):
    """the fields farther from solution k than this share of the way from 2 to 3"""
    way = math.hypot(SOLVED[3][0] - SOLVED[2][0], SOLVED[3][1] - SOLVED[2][1])
    return [r for r in R if math.hypot(r["h"] - SOLVED[k][0], r["A"] - SOLVED[k][1]) > far * way]


def fit():
    R, ok = fields(), True
    step = SOLVED[3][0] - SOLVED[2][0], SOLVED[3][1] - SOLVED[2][1]
    for name, Q, k in (("all", R, None), ("without those near 3", away(R, 3), 3), ("without those near 2", away(R, 2), 2)):
        h, A, c = (np.array([r[x] for r in Q]) for x in ("h", "A", "c"))
        for orders in ((1, 1), (1, 2), (2, 2)):
            a, b, rms = two_parts(h, A, c, orders, one=MUT == "one")
            if rms > 0.1:
                print(f"{name}, orders {orders}: rms {rms:.3f}, no description of the fields")
                ok = False
                continue
            first = a(h, A) / np.array([r["ct"] for r in Q])
            swapped = b(h, A) / np.array([r["ct"] for r in Q])
            turned = False
            if abs(np.log(np.abs(swapped))).mean() < abs(np.log(np.abs(first))).mean():
                first, turned = -swapped, True
            text = f"{name}, {len(Q)} fields, orders {orders}: rms {rms:.4f}; first part over the tails' {abs(first).min():.2f} to {abs(first).max():.2f}, {np.angle(first).min() / 2 / math.pi:+.3f} to {np.angle(first).max() / 2 / math.pi:+.3f}"
            if orders == (1, 1):
                e = 1e-3

                def second(x, y, a=a, b=b, sign=-1 if turned else 1):
                    return sign * np.log(b(np.array(x), np.array(y)) / a(np.array(x), np.array(y)))
                got = [complex(second(4.7 + e, 5.0) - second(4.7 - e, 5.0)) / 2 / e, complex(second(4.7, 5.0 + e) - second(4.7, 5.0 - e)) / 2 / e]
                want = rl.slopes(DD, 4.7, 5.0)
                print(f"{name}: slopes of ln(core/tails) in h {got[0]:.3f}, closed form {want[0]:.3f}; in A {got[1]:.3f}, closed form {want[1]:.3f}")
            if k:
                z = zero_of(lambda h, A, a=a, b=b: a(h, A) - b(h, A), SOLVED[k], np.median(np.abs(c)))
                off = 100 * (z[0] - SOLVED[k][0]) / step[0], 100 * (z[1] - SOLVED[k][1]) / step[1]
                B = powers(h, A, 2)
                C = np.linalg.lstsq(B, c, rcond=None)[0]
                y = zero_of(lambda h, A, C=C: powers(h, A, 2) @ C, SOLVED[k], np.median(np.abs(c)))
                rival = 100 * (y[0] - SOLVED[k][0]) / step[0], 100 * (y[1] - SOLVED[k][1]) / step[1]
                text += f"; zero {k} off by {off[0]:+.1f} % of the step in h, {off[1]:+.1f} % in A; the rival {rival[0]:+.1f}, {rival[1]:+.1f}"
                if orders == (1, 2):
                    ok &= abs(off[0]) < 2 and abs(off[1]) < 3 and math.hypot(*rival) > 3 * math.hypot(*off)
            elif orders == (1, 2):
                ok &= np.abs(np.log(np.abs(first))).max() < 0.3 and np.abs(np.angle(first)).max() < 2 * math.pi * 0.06
            print(text, flush=True)
    return 0 if rl.verdict(ok, "first part the tails' within 0.3 and 0.06 of a turn; zeros within 2 % in h and 3 % in A, the rival three times as far (orders 1, 2)") else 1


def core():
    R, worst = fields(), 0.0
    h, A, c, ct = (np.array([r[x] for r in R]) for x in ("h", "A", "c", "ct"))
    a, b, rms = two_parts(h, A, c, (1, 1))
    turned = np.abs(np.log(np.abs(b(h, A) / ct))).mean() < np.abs(np.log(np.abs(a(h, A) / ct))).mean()
    x0, y0, e = float(np.mean(h)), float(np.mean(A)), 1e-3

    def ln(x, y):
        v = np.log(b(np.array(x), np.array(y)) / a(np.array(x), np.array(y)))
        return complex(-v if turned else v)
    got = (ln(x0 + e, y0) - ln(x0 - e, y0)) / 2 / e, (ln(x0, y0 + e) - ln(x0, y0 - e)) / 2 / e
    want = rl.slopes(DD, x0, y0, 2.0 if MUT == "mass" else None)
    if MUT == "turn":                                       # without the rapidity at which the core's field turns over
        w0 = 2 * math.atanh(1 / math.sqrt(DD - 1))
        eta = lambda x, y: math.atanh(x / math.hypot(rl.chain.distance(y, 2 * x, DD), x))  # noqa: E731
        want = want[0] - 1j * math.pi / w0 * (eta(x0 + e, y0) - eta(x0 - e, y0)) / 2 / e, want[1] - 1j * math.pi / w0 * (eta(x0, y0 + e) - eta(x0, y0 - e)) / 2 / e
    for name, u, v in zip("hA", got, want):
        worst = max(worst, abs(u - v) / abs(v))
        print(f"slope of ln(core/tails) in {name} at h {x0:.2f}, A {y0:.2f}: from {len(R)} fields {u:.3f}, closed form {v:.3f}, off by {100 * abs(u - v) / abs(v):.1f} %")
    return 0 if rl.verdict(worst < 0.06, f"both within {100 * worst:.1f} % (bar 6 %, set after the numbers were seen; rms of the fit {rms:.3f})") else 1


def corrected(R, tries=30):
    """c = c_t (exp(alpha) - exp(beta) exp(G)), G the closed form of ln(core/tails) less that at solution 2; alpha, beta linear. Returns ln of the second over the first"""
    from scipy.optimize import least_squares
    h, A, c, ct = (np.array([r[x] for r in R]) for x in ("h", "A", "c", "ct"))
    G0 = rl.parts_ratio(DD, *SOLVED[2])
    G, B = np.array([rl.parts_ratio(DD, x, y) - G0 for x, y in zip(h, A)]), powers(h, A, 1)
    u = c / ct
    scale = np.abs(u) + 0.05

    def miss(x):
        v = (np.exp(B @ (x[:3] + 1j * x[3:6])) - np.exp(B @ (x[6:9] + 1j * x[9:]) + G) - u) / scale
        return np.r_[v.real, v.imag]
    rng = np.random.default_rng(5)
    best = min((least_squares(miss, rng.normal(0, 0.3, 12)) for _ in range(tries)), key=lambda o: o.cost)
    x = best.x
    a, b = x[:3] + 1j * x[3:6], x[6:9] + 1j * x[9:]
    return lambda h, A: complex(powers(np.array(float(h)), np.array(float(A)), 1) @ (b - a) + rl.parts_ratio(DD, float(h), float(A)) - G0), np.exp(B @ a), math.sqrt(2 * best.cost / len(c))


def next_zero(ratio, start, turns):
    """where ln(core/tails) is 2 pi i times a whole number of turns"""
    from scipy.optimize import fsolve
    u, info, ok, _ = fsolve(lambda u: (lambda z: (z.real, z.imag + 2 * math.pi * turns))(ratio(*u)), start, full_output=True)
    return u if ok == 1 and np.abs(info["fvec"]).max() < 1e-6 else np.array([np.nan, np.nan])


def beyond():
    R, ok = fields(), True
    if "far" in KW:
        R = [r for r in R if min(math.hypot(r["h"] - SOLVED[k][0], r["A"] - SOLVED[k][1]) for k in (2, 3)) > float(KW["far"])]
    for name, Q, k, turns, start in (("solution 3, without the fields near it", away(R, 3), 3, 1, (5.5, 5.8)), ("solution 4, all fields", R, 4, 2, (7.2, 7.3)), ("solution 5, all fields", R, 5, 3, (9.0, 9.1)),
                                       ("solution 6, all fields", R, 6, 4, (10.8, 10.9))):
        ratio, first, rms = corrected(Q)
        z = next_zero(ratio, start, turns)
        step = SOLVED[k][0] - SOLVED[k - 1][0], SOLVED[k][1] - SOLVED[k - 1][1]
        off = [100 * (z[i] - SOLVED[k][i]) / step[i] for i in (0, 1)]
        print(f"{name}: {len(Q)} fields, rms {rms:.4f}, tails' factor {abs(first).min():.2f} to {abs(first).max():.2f} at {np.angle(first).min() / 2 / math.pi:+.3f} to {np.angle(first).max() / 2 / math.pi:+.3f};"
              f" zero at h {z[0]:.4f} A {z[1]:.4f}, solved {SOLVED[k][0]:.4f} {SOLVED[k][1]:.4f}, off by {off[0]:+.1f} % of the step in h, {off[1]:+.1f} % in A", flush=True)
        ok &= max(map(abs, off)) < (5 if k < 5 else 10)
    return 0 if rl.verdict(ok, "solutions 3 and 4 within 5 % of the step, 5 and 6 within 10 %") else 1


def plant():
    """a sum made of Hankel functions and the closed tails, at the places of the fields, which no polynomial contains"""
    R = fields()
    G0 = rl.parts_ratio(DD, *SOLVED[2])
    c = np.array([r["ct"] * 0.8 * np.exp(0.2j) * (1 - np.exp(rl.parts_ratio(DD, r["h"], r["A"]) - G0)) for r in R]) * (1 + 1e-3 * np.random.default_rng(3).normal(size=len(R)))
    true = zero_of(lambda h, A: np.exp(rl.parts_ratio(DD, float(h), float(A)) - G0) - 1, SOLVED[3], 1.0)
    h, A = np.array([r["h"] for r in R]), np.array([r["A"] for r in R])
    keep = np.hypot(h - true[0], A - true[1]) > 0.4 * math.hypot(true[0] - SOLVED[2][0], true[1] - SOLVED[2][1])
    a, b, rms = two_parts(h[keep], A[keep], c[keep])
    z = zero_of(lambda h, A: a(h, A) - b(h, A), true, np.median(np.abs(c)))
    first = [f(h[keep], A[keep]) / np.array([r["ct"] for r in R])[keep] / (0.8 * np.exp(0.2j)) for f in (a, b)]
    first = min((first[0], -first[1]), key=lambda v: np.abs(v - 1).max())
    off = np.abs(z - true) / np.abs(true - np.array(SOLVED[2]))
    print(f"planted next zero {true}, found {z}; first part over the planted one {np.abs(first).min():.3f} to {np.abs(first).max():.3f}; rms {rms:.4f}")
    return 0 if rl.verdict(max(off) < 0.02 and np.abs(first - 1).max() < 0.1 and np.isfinite(z).all(), f"zero within {100 * max(off):.1f} % of the step (bar 2 %), first part within {100 * np.abs(first - 1).max():.0f} % (bar 10 %)") else 1


WAVE, WAVE_FIELDS = os.path.join(HERE, "rest_held_wave.csv"), ["h", "A", "I_re", "I_im", "I_mass_re", "I_mass_im", "I_period_re", "I_period_im", "F", "offset"]


def rest_of(path):
    """a rest of the center as rest_length.center gives it, from the path that `again` kept"""
    from scipy.interpolate import CubicSpline
    d = np.load(path)
    h, s, up = float(d["h"]), d["clock"], float(d["sign"])
    many = 4
    clock = np.concatenate([s + j * h for j in range(-many, 2 * many)])
    f = np.concatenate([d["center"] * (-1)**j for j in range(-many, 2 * many)])
    cone = np.concatenate([d["cone"] * (-1)**j for j in range(-many, 2 * many)])
    rate = CubicSpline(np.r_[s, h], np.r_[d["rate"], d["rate"][0]], bc_type="periodic")
    fine = np.linspace(0, h, 2001)
    e = np.exp(-fine) * rate(fine)
    from scipy.integrate import cumulative_simpson
    part = np.r_[0, cumulative_simpson(e, x=fine)]
    left = (part[-1] / (1 - math.exp(-h)) - part) * np.exp(fine)               # the center's time left over the cone's radius, periodic
    lnT = CubicSpline(fine, np.log(np.r_[left[:-1], left[0]]), bc_type="periodic")
    F, B = CubicSpline(clock, f * math.sqrt(2)), CubicSpline(clock, cone * math.sqrt(2))
    x = np.linspace(-2.5 * h, 4.5 * h, 70001)
    t = x - lnT(x % h)                                                          # -ln T at the center, ln of the cone's radius is -x
    g = np.gradient(B(x), x)
    i = np.where((x > 0.4 * h) & (x < 1.6 * h))[0]
    i = i[np.argmax(np.abs(g[i]))]
    up = np.sign(g[i])
    fixed = -x[i] + up * B(x[i]) + h * math.sqrt(DD - 1) / 2
    fc, Fc, L = up * F(x), up * F(x, 1) / np.gradient(t, x), -t - fixed
    ends = np.where(np.diff(np.sign(Fc)) != 0)[0]
    a, b = min(((a + 1, b) for a, b in zip(ends, ends[1:]) if fc[b] > fc[a]), key=lambda v: abs(L[v[0]] + math.sqrt(DD - 1) * fc[v[1]] - h / 2 - 1.1))
    return dict(h=h, A=fc[b], f=fc[a:b + 1], L=L[a:b + 1], F=Fc[a:b + 1])


def paths():
    import csv
    import glob
    rows = []
    for path in sorted(glob.glob(os.path.join(ARGS[1], "*.pkl"))):              # states that walk --keep kept have no path yet
        if not os.path.exists(path[:-4] + ".npz"):
            q = load(path)
            t, a, b, u = center_path(q)
            np.savez_compressed(path[:-4] + ".npz", h=q.h, A=q.A, mu=q.mu, clock=t, center=a, cone=b, rate=u, sign=q.sign)
    for path in sorted(glob.glob(os.path.join(ARGS[1], "*.npz"))):
        c = rest_of(path)
        v = [rl.both(c, D=DD), rl.both(c, mass=2.0, D=DD), rl.both(rl.rescale(c, 1.03 * c["h"], c["A"], DD), D=DD)]
        share = (c["L"][0] - c["L"]) / (c["L"][0] - c["L"][-1])
        rows.append([f"{c['h']:.9f}", f"{float(np.load(path)['A']):.9f}"] + [f"{x:.6e}" for z in v for x in (z.real, z.imag)] + [f"{np.interp(0.3, share, c['F']):.5f}", f"{c['L'][0] + math.sqrt(DD - 1) * c['A'] - c['h'] / 2:.5f}"])
        print(f"{os.path.basename(path)[:-4]}: center {c['A']:.4f}, offset {rows[-1][-1]}, I over its right side {rl.show(v[0])}, F {rows[-1][-2]}", flush=True)
    old = [r for r in csv.reader(open(WAVE))][1:] if os.path.exists(WAVE) else []
    new = {(r[0][:8], r[1][:8]) for r in rows}
    with open(WAVE, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(WAVE_FIELDS)
        w.writerows(sorted([r for r in old if (r[0][:8], r[1][:8]) not in new] + rows, key=lambda r: (float(r[0]), float(r[1]))))
    return 0


def factor(F, mass=None):
    """what the core's wave takes at the later reversals, by rest_length.between at the complex rapidity of a steady tail of rate F (rest_length_review.py `factor` has its own)"""
    import mpmath as mp
    n = DD - 2
    m, w0 = math.sqrt(mass or 2 - n / 4), 2 * math.atanh(1 / math.sqrt(DD - 1))
    a, b = F * F - 1, n * F * F
    g = complex(-b, -math.sqrt(8 * a * b - b * b)) / (2 * a)
    return rl.between(DD, complex(mp.log(g / (math.sqrt(n) * F * m) + (math.sqrt(n) / 2 + g / math.sqrt(n)) / m)) - w0 / 2)


def wave(told=True):
    import csv
    show = print if told else (lambda *a, **k: None)
    R = fields()
    h, A, c, ct = (np.array([r[x] for r in R]) for x in ("h", "A", "c", "ct"))
    a, b, _ = two_parts(h, A, c, (1, 2))
    turned = np.abs(np.log(np.abs(b(h, A) / ct))).mean() < np.abs(np.log(np.abs(a(h, A) / ct))).mean()
    whole = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(WAVE))]
    W, W34 = [r for r in whole if r["h"] < 5.67], [r for r in whole if r["h"] > 5.67]
    x, y = np.array([r["h"] for r in W]), np.array([r["A"] for r in W])
    need = a(x, y) / b(x, y) if turned else b(x, y) / a(x, y)
    tag = {"mass": "I_mass", "period": "I_period"}.get(MUT, "I")
    I = np.array([complex(r[tag + "_re"], r[tag + "_im"]) for r in W])
    K = I * np.array([factor(r["F"]) for r in W])
    Q = K / need
    near = np.argsort(np.hypot(x - 3.848, y - 4.103))
    size, turn = np.log(np.abs(Q)), np.angle(Q * np.exp(-1j * np.angle(Q[near[0]]))) / 2 / math.pi + np.angle(Q[near[0]]) / 2 / math.pi
    for i in np.lexsort((x, y - 0.985 * x)):
        show(f"h {x[i]:.3f} A {y[i]:.3f}: needed {rl.show(need[i])}; calculated {rl.show(K[i])}; calculated over needed {math.exp(size[i]):.3f} at {turn[i]:+.3f}")
    B, out = np.stack([np.ones(len(x)), x - x.mean(), (y - 0.985 * x) - (y - 0.985 * x).mean()], 1), []
    for name, v, unit in (("ln size", size, 0.2), ("turns", turn, 0.08)):
        f = np.linalg.lstsq(B, v, rcond=None)[0]
        flat, tilted, change = float(np.std(v)), float(np.std(v - B @ f)), float(np.ptp(B @ f))
        out.append((flat, tilted, change, unit))
        show(f"{name}: mean {v.mean():+.3f}, rms about it {flat:.3f}, about a plane {tilted:.3f}; the plane has {f[1]:+.3f} per unit of h along the line of the solutions, {f[2]:+.3f} per unit of A across it, and changes by {change:.3f}")
    (s0, _, cs, _), (t0, _, ct_, _) = out
    one = s0 < 0.08 and t0 < 0.025 and cs < 0.1 and ct_ < 0.03
    term = any(tilted < flat / 2 and change > unit for flat, tilted, change, unit in out)
    points, held = [(r['h'], n_, k_) for r, n_, k_ in zip(W, need, K)], True
    if W34:
        H = {(round(r["h"], 5), round(r["A"], 5)): 1 - r["c"] / r["ct"] for r in fields("line34", pair="3-4")}
        q = [(r, complex(r[tag + "_re"], r[tag + "_im"]) * factor(r["F"]) / H[round(r["h"], 5), round(r["A"], 5)]) for r in W34 if (round(r["h"], 5), round(r["A"], 5)) in H]
        points += [(r['h'], complex(r[tag + '_re'], r[tag + '_im']) * factor(r['F']) / v, complex(r[tag + '_re'], r[tag + '_im']) * factor(r['F'])) for r, v in q]
        for r, v in q:
            show(f"3-4 h {r['h']:.3f} A {r['A']:.3f}: calculated over needed {rl.show(v)}")
        sizes, turns = [abs(v) for _, v in q], [np.angle(v) / 2 / math.pi for _, v in q]
        held = (rl.verdict if told else (lambda *a: True))(0.52 < min(sizes) and max(sizes) < 0.64 and -0.01 < min(turns) and max(turns) < 0.08, f"between 3 and 4, {len(q)} fields: {min(sizes):.3f} to {max(sizes):.3f} at {min(turns):+.3f} to {max(turns):+.3f} of a turn (bars 0.52 to 0.64, -0.01 to +0.08)")
    show(f"{len(W)} fields between 2 and 3. Decision by the rule of the note: " + ("one constant is missing" if one else "a term is missing" if term else "undecided"))
    return points if not told else 0 if held else 1


def plotwave():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
    import data_graphs as G
    svg, Q = G.Svg(760), wave(False)
    top = G.caption(svg, 16, 26, "The core's wave, calculated from the field at the center, against the wave that is needed",
                    "Four dimensions. Each dot is a field that is no solution: blue between solutions 2 and 3, orange between 3 and 4.") + 30
    side, tall = 300, 300
    for x0, lo, hi, ticks, xname, yname, slope, text in ((64, 0, 1.45, (0, 0.5, 1), "size needed (the tails are 1)", "size calculated", 0.6, "0.6 times the needed"),
                                                         (436, -0.5, 0.5, (-0.5, -0.25, 0, 0.25, 0.5), "angle needed, in turns", "angle calculated", 1, "the same angle")):
        X, Y = (lambda v, x0=x0, lo=lo, hi=hi: x0 + side * (v - lo) / (hi - lo)), (lambda v, lo=lo, hi=hi: top + tall * (hi - v) / (hi - lo))
        for v in ticks:
            svg.line(X(v), top, X(v), top + tall, G.GRID, 1)
            svg.line(x0, Y(v), x0 + side, Y(v), G.GRID, 1)
            svg.text(X(v), top + tall + 20, f"{v:g}", size=13, anchor="middle")
            svg.text(x0 - 8, Y(v) + 4, f"{v:g}", size=13, anchor="end")
        svg.text(x0 + side / 2, top + tall + 44, xname, size=14, fill=G.INK, anchor="middle")
        svg.text(x0 - 30, top - 12, yname, size=14, fill=G.INK)
        svg.line(X(lo), Y(slope * lo), X(hi), Y(slope * hi), G.INK_SOFT, 2)
        svg.text(x0 + side - 6, Y(slope * hi) - 12 if slope < 1 else top + tall - 60, "line: " + text, size=13, anchor="end")
        for h, n_, k_ in Q:
            u, v = (abs(n_), abs(k_)) if slope < 1 else (np.angle(n_) / 2 / math.pi, np.angle(n_) / 2 / math.pi + np.angle(k_ / n_) / 2 / math.pi)
            if v <= hi:
                svg.add(f'<circle cx="{X(u):.1f}" cy="{Y(v):.1f}" r="5" fill="{G.SERIES[0] if h < 5.67 else G.SERIES[1]}" stroke="{G.SURFACE}" stroke-width="1"/>')
    low = G.footnote(svg, ["rest_held_wave.csv, rest_held.csv; notes/REST_LENGTH.md section 7"], None, ["angles that leave the frame at the top are not drawn. Why 0.6 and not 1 is not known"], top + tall + 64)
    out, path = svg.finish(low), os.path.join(HERE, "rest_held_wave.svg")
    if "check" in KW:
        return 0 if rl.verdict(open(path, encoding="utf-8").read() == out, "the picture is that of the tables") else 1
    open(path, "w", encoding="utf-8").write(out)
    return 0


def plot():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
    import data_graphs as G
    svg = G.Svg(760)
    top = G.caption(svg, 16, 26, "From one solution to the next the core's wave makes one full turn",
                    "Four dimensions. Each dot is a field that is no solution. Its misfit at the light cone is divided by the calculated part of the tails.") + 20
    x0, side, span = 60, 430, 2.9
    X, Y = lambda z: x0 + side * (z.real + 0.5) / span, lambda z: top + side * (1.45 - z.imag) / span
    for v in (0, 1, 2):
        svg.line(X(v), top, X(v), top + side, G.GRID, 1)
        svg.text(X(v), top + side + 20, str(v), size=13, anchor="middle")
    for v in (-1, 0, 1):
        svg.line(x0, Y(1j * v), x0 + side, Y(1j * v), G.GRID, 1)
        svg.text(x0 - 10, Y(1j * v) + 4, str(v), size=13, anchor="end")
    svg.add(f'<circle cx="{X(1):.1f}" cy="{Y(0):.1f}" r="{side / span:.1f}" fill="none" stroke="{G.INK_SOFT}" stroke-width="1.5" stroke-dasharray="4 5"/>')
    for start, color in ((("line23",), G.SERIES[0]), (("parB",), G.SERIES[1]), (("parC",), G.SERIES[2])):
        R = sorted(fields(*start), key=lambda r: r["h"])
        z = [r["c"] / r["ct"] for r in R]
        points = " ".join(f"{X(v):.1f},{Y(v):.1f}" for v in z)
        svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="2.5" stroke-linejoin="round" points="{points}"/>')
        for v in z:
            svg.add(f'<circle cx="{X(v):.1f}" cy="{Y(v):.1f}" r="5" fill="{color}" stroke="{G.SURFACE}" stroke-width="1"/>')
    svg.add(f'<circle cx="{X(0):.1f}" cy="{Y(0):.1f}" r="9" fill="{G.INK}"/>')
    svg.text(x0 + side / 2, top + side + 42, "misfit over tails, real part", size=13, anchor="middle")
    svg.text(x0 - 8, top - 8, "imaginary part", size=13, anchor="middle")
    svg.text(X(0) - 14, Y(0) - 8, "solutions", size=13, fill=G.INK, anchor="end")
    svg.text(X(0) - 14, Y(0) + 18, "2 and 3", size=13, fill=G.INK, anchor="end")
    svg.add(f'<circle cx="{X(1):.1f}" cy="{Y(0):.1f}" r="7" fill="none" stroke="{G.INK}" stroke-width="2.5"/>')
    svg.text(X(1), Y(0) - 16, "the tails alone", size=14, fill=G.INK, anchor="middle")
    for i, (v, c) in enumerate((("blue: straight from solution", G.SERIES[0]), ("2 to 3, one full turn", G.SERIES[0]), ("", G.INK), ("green: a smaller field at the", G.SERIES[2]), ("center, the core's wave is", G.SERIES[2]),
                                ("stronger", G.SERIES[2]), ("", G.INK), ("orange: a larger one, the", G.SERIES[1]), ("core's wave is weaker", G.SERIES[1]), ("", G.INK), ("distance from the ring:", G.INK), ("size of the core's wave", G.INK_SOFT),
                                ("", G.INK), ("dashed: as large as the tails,", G.INK_SOFT), ("the size a solution needs", G.INK_SOFT))):
        svg.text(x0 + side + 24, top + 24 + 22 * i, v, size=14, fill=c)
    low = G.footnote(svg, ["rest_held.csv; notes/REST_LENGTH.md section 7"], None, ["the tails that are read from the fields are 0.79 to 1.05 of the calculated ones"], top + side + 68)
    out, path = svg.finish(low), os.path.join(HERE, "rest_held.svg")
    if "check" in KW:
        return 0 if rl.verdict(open(path, encoding="utf-8").read() == out, "the picture is that of the table") else 1
    open(path, "w", encoding="utf-8").write(out)
    return 0


if __name__ == "__main__":
    sys.exit({"start": start, "walk": walk, "pairs": pairs, "enter": enter, "tails": tails, "line": line, "fit": fit, "plant": plant, "beyond": beyond, "core": core, "plot": plot, "again": again, "paths": paths, "wave": wave, "plotwave": plotwave}[ARGS[0]]())
