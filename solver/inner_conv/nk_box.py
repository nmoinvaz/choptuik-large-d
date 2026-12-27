#!/usr/bin/env python3
"""nk_box.py: one certificate for every real e = 1/n = 1/(D - 2) in a box [a, b], a >= 0, every harmonic (#361, proof/A_all.md section 7).

The center xbar(e) = (Y, w) and the inverse X'(e) are polynomials in s = (e - e_c)/h, in Chebyshev form. nk_point.py's bounds are taken at the N Chebyshev nodes of the box.
Between the nodes, a function f(e) with values in a Banach space, analytic and bounded by B inside the ellipse with foci a, b and sum of half axes rho_B h, obeys
    sup |f| <= (max_i |f(e_i)| + eps)/cos(pi d/(2N)) + eps,   eps = 2 B rho_B^-d/(rho_B - 1),   any d < N    (Ehlich and Zeller 1964; Trefethen, ATAP, Theorem 8.2).
It serves the columns of 1 - X'F' near the block and X'F. The bounds of the far columns are norms of the fields, enlarged at each node to hold up to halfway to its neighbors (grow).
The factor H has poles at e1 = -1/(2j + 2), so f uses H with the powers above N frozen; what that changes at real e is added (tau).

    nk_box.py nodes a b K                         "k D" lines: solve each with nk_point.py ... D J M --centre=1 --save=DIR/c<k>.json
    nk_box.py inverse a b K DIR J M k             DIR/X<k>.npy, the inverse at node k
    nk_box.py poly a b K DIR J M                  DIR/poly.json, DIR/X.npy
    nk_box.py sample a b K DIR J M N i            DIR/s<N>_<i>.npz; the middle i = (N - 1)/2 (N odd) also bounds B on the ellipses
    nk_box.py join a b K DIR J M N                the verdict: exit 0 if it closes
    nk_box.py run a b K DIR J M N i,j,...         inverse (all K) and poly with X' kept in memory (no X*.npy: K times 16 (n+1)^2 bytes), then the samples not yet in DIR,
                                                  then join once all N are there; the same numbers and the same tag as the four commands above make
    nk_box.py margin a b K DIR J M N [--procs=8]  at every node and weight: the contraction constant of E on its whole ball against the one used; exit 0 if none is above (--mutate=tight: without the 2%, exits 1)
the options of nk_point.py (--rho --Jc --Mc --M2 --dm --d1 --dN --dL) must be the same in every call;
--ell=R,... (in sample and join alike): the ellipses of the middle sample, default 3 to 20; a short box allows larger ones, and ellipse() refuses those that reach the poles.
--xsum=small (in sample and join alike): X'(e) is summed with X_0 last, and tau takes the rounding bound of that order instead of 20 K times the sum of |X_k|,
which is above 1 at the second solution (|X'| 6e10, far.op 486); nk_box_xsum_check.py checks the bound against exact sums.
--M2inv=: the window of the matrices the inverse is formed from, default M2. The block needs no column above M, and any X' is allowed; at the second
solution M2 = 161 is 6 GB of matrices an inverse, and 55 gives the block the same columns.
--mutate=center (xbar(e) = xbar(e_c)) or inverse0 (X'(e) = X'(e_c)) in sample must not close"""
import hashlib
import json
import os
import sys
import time
from fractions import Fraction
from types import SimpleNamespace

import numpy as np
from flint import acb, arb, arb_mat

import nk_fixed
import nk_point
from nk_fixed import Fld, Z0, top, up
from nk_point import Matrices, Norms, Point, grow, kw, pack, unpacked

mutate = kw.get("mutate"); ELL = tuple(float(v) for v in kw.get("ell", "3,4,5,6,8,10,12,14,17,20").split(",")); assert min(ELL) > 1, ELL
node = lambda k, K: Fraction(round(np.cos(np.pi * (2 * k + 1) / (2 * K)) * 2 ** 30), 2 ** 30)
ball = lambda f: arb(f.numerator) / f.denominator
SMALL = kw.get("xsum") == "small"; assert kw.get("xsum") in (None, "small")


def Xsum(X, t):
    """X'(e) = sum t_k X_k in float64; with --xsum=small the terms k >= 1 first and X_0, whose factor is exactly 1, last"""
    if SMALL: return sum(c * v for c, v in zip(X[:0:-1], t[:0:-1])) + X[0] * t[0]
    return sum(c * v for c, v in zip(X, t))


def Xround(nX):
    """a bound of what Xsum is off by, in the norm that nX holds for each X_k (K of them). With --xsum=small, u = 2^-53, per real part: t_0 = 1 exactly, so X_0 takes only the
    last addition, u |X_0|. A term k >= 1, with |T_k| <= 1, takes the rounding of t_k to float64 (2 u if not to nearest), of the product (u), of at most K - 2 additions among
    these terms and of the last one: (K + 2) u |X_k|. A complex modulus keeps both bounds (Minkowski). 2.3e-16 is over 2 u."""
    if SMALL: return 2.3e-16 * (nX[0] + (len(nX) + 2) * nX[1:].sum())
    return 20 * len(nX) * 2.3e-16 * nX.sum()


def cheb(s, K):
    """T_0(s), ..., T_(K-1)(s)"""
    t = [s * 0 + 1, s]
    while len(t) < K: t.append(2 * s * t[-1] - t[-2])
    return t[:K]


class Box:
    def __init__(s, a, b, K, folder, J, M):
        s.a, s.b, s.K, s.dir, s.J, s.M = a, b, K, folder, J, M; s.c, s.h = (a + b) / 2, (b - a) / 2; s.fr = Fraction(kw.get("rho", "41/1024")); s.inv = s.X = None          # the K inverses and X' where `run` keeps them in memory
    def point(s, x): t0 = time.time(); return Point(ball(s.c + s.h * x), s.fr, s.J, s.M, lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True))

    def tag(s):
        """the box, and a hash of its polynomials, of the programs and of the options: samples of one run agree in it"""
        if not hasattr(s, "seal"):
            h = hashlib.sha256(repr(sorted(v for v in kw.items() if v[0] != "mutate")).encode())
            for f in (f"{s.dir}/poly.json", f"{s.dir}/X.npy", __file__, nk_point.__file__, nk_fixed.__file__):
                if s.X is not None and f.endswith("/X.npy"): np.save(SimpleNamespace(write=h.update), s.X); continue          # the bytes the file would hold
                with open(f, "rb") as b:
                    while part := b.read(1 << 24): h.update(part)
            s.seal = h.hexdigest()[:16]
        return [str(s.a), str(s.b), str(s.K), str(s.J), str(s.M), str(s.fr), s.seal]

    def poly(s):
        """the Chebyshev coefficients of Y, w, E - Y^2/2 and X' from the K solved nodes"""
        K = s.K; T = arb_mat([[ball(v) for v in cheb(node(k, K), K)] for k in range(K)]).inv(); pts = []
        for k in range(K): p = s.point(node(k, K)); pts.append(p.load(f"{s.dir}/c{k}.json"))
        mix = lambda vals, m: sum((v * T[m, k] for k, v in enumerate(vals)), Z0).mid(); rows = lambda get, m: [[mix(v, m) for v in zip(*r)] for r in zip(*[get(q) for q in pts])]
        out = dict(rho=str(s.fr), w=[sum((q[1] * T[m, k] for k, q in enumerate(pts)), arb(0)).mid().str(45, radius=False) for m in range(K)], Y=[pack(rows(lambda q: q[0], m), p.Mc) for m in range(K)], Eh=[pack(rows(lambda q: q[2].rows(), m), p.L) for m in range(K)])
        json.dump(out, open(f"{s.dir}/poly.json", "w")); X = np.stack(s.inv if s.inv else [np.load(f"{s.dir}/X{k}.npy") for k in range(K)]); Tf = np.array([[float(T[m, k].mid()) for k in range(K)] for m in range(K)]); C = np.tensordot(Tf, X, 1)
        if s.inv: s.X, s.inv = C, None
        else: np.save(f"{s.dir}/X.npy", C)
        print("Chebyshev coefficients: w", " ".join(f"{abs(float(arb(v))):.1e}" for v in out["w"])); print("|Y_m|", " ".join(f"{sum(abs(complex(v[2], v[3])) for v in y):.1e}" for y in out["Y"])); print("|X_m|", " ".join(f"{np.abs(c).sum(0).max():.1e}" for c in C), flush=True)

    def inverse(s, k):
        p = s.point(node(k, s.K)); full, w, Eh = p.load(f"{s.dir}/c{k}.json"); p.defect(p.real(full), w, Eh); p.st.derivative_fields(); X = p.inverse(Matrices(p.st, p.J, int(kw.get("M2inv", p.M2)), p.Lm, p.N1, p.tol)); p.say("inverse", k); return X

    def read(s, p):
        """xbar's coefficients as rows and their float64 moduli"""
        o = json.load(open(f"{s.dir}/poly.json")); s.w = [arb(v).mid() for v in o["w"]]; s.Y, s.Eh = [], []
        for y in o["Y"]:
            r = [[Z0] * (2 * p.Mc + 1) for _ in range(p.Jc + 1)]
            for v in y: r[v[0]][v[1] + p.Mc] = unpacked(v)
            s.Y.append(p.real(r))
        for y in o["Eh"]:
            r = [[Z0] * (2 * p.L + 1) for _ in range(p.N + 1)]
            for v in y: r[v[0]][v[1] + p.L] = acb(v[2], v[3])
            s.Eh.append(r)
        s.aY = np.array([[[abs(complex(v)) for v in q] for q in r] for r in s.Y]) * (1 + 1e-12); s.aw = np.array([abs(float(v)) for v in s.w]) * (1 + 1e-12); s.Xm = s.X if s.X is not None else np.load(f"{s.dir}/X.npy", mmap_mode="r"); s.nX = np.array([np.abs(c).sum(0).max() for c in s.Xm]) * (1 + 1e-9)
    def normY(s, sigma=0.0, x=1.0): L = s.aY.shape[2] // 2; return (s.aY * (x ** np.arange(s.aY.shape[1]))[None, :, None] * np.exp(sigma * abs(np.arange(-L, L + 1)))[None, None]).sum((1, 2))

    def at(s, p, x, m=None):
        """the fields at xbar(e), e = e_c + h x, and X'(e)"""
        t = cheb(ball(x), s.K); t = t[:1] + [v * 0 for v in t[1:]] if m == "center" else t; add = lambda C: [[sum((v * c for v, c in zip(q, t)), Z0) for q in zip(*r)] for r in zip(*C)]; p.defect(add(s.Y), sum((v * c for v, c in zip(s.w, t)), arb(0)), Fld.of([[v.mid() for v in r] for r in add(s.Eh)], p.L), True, 5)
        tf = [float(v.mid()) for v in cheb(ball(x), s.K)]; tf = tf[:1] + [0.0] * (s.K - 1) if m == "inverse0" else tf; return Xsum(s.Xm, tf)

    def change(s, ex, mt, de, y1, w1, sigma, x, low, gH=1.0):
        """nk_point.grow from the exact fields around the state's e to every e' with |e' - e| <= de, Re e' >= low; there |H'/H - 1| = m|e' - e|/((1 - e)|1 + e'(m - 1)|), m = 2j + 2"""
        e, w = mt.e0, mt.w0; v = ex(sigma, x)
        if v is None or w1 >= w: return None
        n, row, d = v; m = 2 * np.arange(len(row)) + 2.0; eta = m * de / ((1 - e) * (1 + low * (m - 1))); return grow(n, mt.rf * x, e, de, y1, 1 / (1 - w1 / w), (eta * row).sum() * (1 + 1e-9) + (1 + gH) * (1 + eta.max()) * d, gH)

    def sample(s, N, i):
        x = node(i, N); p = s.point(x); s.read(p); X = s.at(p, x, mutate); xs = sorted([float(node(k, N)) for k in range(N)]); g = [-1.0] + [(u + v) / 2 for u, v in zip(xs, xs[1:])] + [1.0]; r = xs.index(float(x)); gap = max(g[r + 1] - xs[r], xs[r] - g[r]) * (1 + 1e-9)
        k2 = np.minimum(2.0, np.arange(s.K) ** 2 * gap); a, h = float(s.a), float(s.h); de = h * gap; e = float(p.e); low = max(a, e - de); w1 = float(s.aw @ k2)
        def near(n, mt, sigma, q):
            return s.change(p.exact, mt, de, float(s.normY(sigma, q) @ k2), w1, sigma, q, low)
        k = 1 / (1 - w1 / float(p.w)) * (1 + 1e-12); grownX = float(s.nX @ k2); p.reach = (de, k, 1.0); o = p.bounds(X, near); mt = p.mt; XA0 = o["XA"]; Af = 1 / np.sqrt(1 + (o["w0"] / k) ** 2) + o["e0"] + de; XA = top(Af, XA0 * k + (float(s.nX.sum()) * k * de + grownX * Af)) * (1 + 1e-9)          # |X'(e) A_e| for e up to the neighbors
        p.reach = (de, k, XA / XA0); far = o["far"]; f = far.n; b, rf = e + de, p.rf; t = b / (1 - b)
        # wide again with the enlarged weight: its last term is linear in it
        o["wide"] += (XA - XA0) * min(q.op * np.exp(-v * (p.M2 + 2 - p.M)) if q.q < 1 else np.inf for v, q in zip(o["sgf"], o["sigf"]))
        # tau: the difference between H and H frozen above the power N, at real e
        TE = Td = Tw = np.inf
        good = [q for q in np.arange(1.1, 1.75, 0.05) if Norms(mt, x=q).q < 0.5]
        for q in good[-1:-6:-2]:
            v = Norms(mt, x=q, extra=True, near=near)
            if not v.q < 1: continue
            u, rx = v.n, rf * q; TE = min(TE, q ** -float(p.N + 1) * (u["P"] + t * rx * u["E"] * (u["P"] + u["E"]))); arg = lambda src, d: u["Z1"] * (u["W"] * d / 2 + src) + u["R1"] * d
            Td = min(Td, q ** -float(p.N - p.J) * (u["Y1"] + arg(u["c"] / rx, v.d0))); zs = u["Z"] * k / o["w0"]; Tw = min(Tw, q ** -float(p.N + 1) * arg(zs, u["Z1"] * zs / (1 - v.q)))
        q, d0 = far.q, top(far.d0, f["Z1"] * f["Z"] * k / o["w0"] / (1 - far.q)); src = top(f["c"] / rf, f["Z"] * k / o["w0"]); tE = 1.01 * TE / (1 - q); assert q < 0.9 and tE < 1e-6, (q, tE); dc = 1.01 * f["c"] * rf * tE / 2; dW = dc * f["Y"]; dZ = 1.01 * k * dW / rf; ds = top(dc / rf, dZ * k / o["w0"]); dG = 1.01 * (dc * f["Z"] + f["c"] * dZ); dP = 1.01 * b * rf * f["Z"] * dZ
        dd = (top(Td, Tw) + t * rf * tE * f["Y"] + 1.01 * b * rf * ((1 + t * rf * f["E"]) * dZ + t * rf * tE * f["Z"]) * (f["W"] * d0 / 2 + src) + f["Z1"] * (dW * d0 / 2 + ds) + t * rf * (dP + 2 * tE) * d0) / (1 - q) * 1.01
        tV = 1.01 * XA * (rf * f["G"] * dd / 2 + dG * rf * d0 / 2 + dc * (f["W"] * d0 / 2 + src) + f["c"] * (dW * d0 / 2 + f["W"] * dd / 2 + ds) + dG * k / o["w0"]) + Xround(s.nX) * (2 + far.op); tF = 1.01 * XA * dG + Xround(s.nX) * up(sum((abs(z) for z in p.inblock()), arb(0)))
        res = dict(z=o["z"], zw=o["zw"], high=o["high"], wide=o["wide"], R=o["R"], tV=tV, tF=tF, XA=XA, w0=o["w0"] / k, e=b, n=np.array([f[v] for v in ("Y", "c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1")]), N=N, i=i, box=np.array(s.tag()), own=top(o["z"].max(), o["zw"]))
        if 2 * i == N - 1: res["B"] = np.array([s.ellipse(p.exact, mt, v) for v in ELL])
        np.savez(f"{s.dir}/s{N}_{i}{mutate or str()}.npz", **res); print(f"node {i}/{N}: e {e:.4e} (up to {de:.1e} away) near columns {o['z'].max():.4f}, w {o['zw']:.1e}, high {o['high']:.4f}, wide {o['wide']:.4f}; R {o['R']:.2e}; |X'A| {XA0:.2e} (box {XA:.2e}); tau {tV:.1e}, {tF:.1e}", flush=True)
        if "B" in res: print("ellipses:", " ".join(f"{v:.0f}: {b[0]:.1e}, {b[1]:.1e};" for v, b in zip(ELL, res["B"])), flush=True)

    def ellipse(s, ex, mt, R):
        """(bound of |(1 - X'F')h|, bound of |X'F|) for e inside the ellipse of parameter R, or infinities"""
        al = (R + 1 / R) / 2; h, e, rf = float(s.h) * (1 + 1e-12), mt.e0, mt.rf; t = np.array([(R ** m + R ** -m) / 2 for m in range(s.K)]) * (1 + 1e-9); t1 = np.where(np.arange(s.K) > 0, t + 1, 0); low = e - h * al; high = e + h * al; last = 1 + min(low, 0) * (2 * ex.N + 1); bad = (np.inf, np.inf)
        if last <= 0.05 or high > 0.2: return bad
        gH = (1 + high) / last; w1 = float(s.aw @ t1); g = s.change(ex, mt, h * al, float(s.normY() @ t1), w1, 0.0, 1.0, low, gH)
        if g is None: return bad
        w = mt.w0; k = 1 / (1 - w1 / w); q = gH * (k * g["Z1"] * g["W"] / 2 + g["R1"])
        if q >= 1: return bad
        d0 = gH * (g["Y1"] + g["Z1"] * g["c"] * k / rf) / (1 - q); back = (g["c"] * g["W"] * k + rf * g["G"]) / 2; op = g["c"] ** 2 * k / rf + d0 * back; opz = g["c"] + gH * g["Z1"] / (1 - q) * back; A = k * (1 + high); XO = top(1.0, s.nX @ t); return 1 + XO * (2 + A * top(op, (opz * g["Z"] + g["G"]) * k / w)), XO * (g["Y"] + A * g["G"])

    def join(s, N):
        f = [np.load(f"{s.dir}/s{N}_{i}{mutate or str()}.npz") for i in range(N)]; B = f[(N - 1) // 2]["B"]; get = lambda k: top(*[float(v[k]) for v in f])
        if any(int(v["N"]) != N or int(v["i"]) != i or v["box"].tolist() != s.tag() or not all(np.isfinite(v[k]).all() for k in ("z", "zw", "high", "wide", "R", "tV", "tF", "XA", "w0", "e", "n", "own")) for i, v in enumerate(f)): print("DOES NOT CLOSE: a sample is not finite or belongs to another run"); return 1
        def between(most, tau, col):
            best = (np.inf,)
            for v, b in zip(ELL, B):
                for d in range(1, N):
                    eps = 2 * b[col] * v ** -float(d) / (v - 1); cos = np.cos(np.pi * d / (2 * N)) - d * N * 2 ** -30; val = (most + tau + eps) / cos + eps + tau if cos > 0 else np.inf; best = min(best, (val, v, d, eps, 1 / cos))
            return best
        nz = between(get("own"), get("tV"), 0); nr = between(get("R"), get("tF"), 1); Z, R = top(nz[0], get("high"), get("wide")) * (1 + 1e-9), nr[0] * (1 + 1e-9); D = lambda e: "infinity" if e == 0 else str(2 + 1 / e)
        print(f"near columns: at the nodes {max(float(v['own']) for v in f):.4f}, on the box {nz[0]:.4f} (ellipse {nz[1]:.0f}, degree {nz[2]}, eps {nz[3]:.1e}, factor {nz[4]:.3f}); high powers {get('high'):.4f}; high harmonics {get('wide'):.4f}; tau {get('tV'):.1e}")
        print(f"X'F: at the nodes {get('R'):.2e}, on the box {R:.2e} (ellipse {nr[1]:.0f}, degree {nr[2]}, eps {nr[3]:.1e}, factor {nr[4]:.3f})"); r = 2 * R / max(1e-3, 1 - Z); C = 0.0; p = s.point(Fraction(0)); names = ("Y", "c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1")
        for v in f: C = top(C, p.curvature(r, float(v["XA"]), dict(zip(names, map(float, v["n"]))), float(v["w0"]), float(v["e"]))[0])
        left = R + (Z - 1) * r + C * r * r / 2; ok = left < 0 and Z + C * r < 1; print(f"Z {Z:.4f}; |X'F''| <= {C:.2e}; r {r:.2e}: R + (Z - 1) r + C r^2/2 = {left:.2e}, Z + C r = {Z + C * r:.4f}")
        om = [arb(v) for v in json.load(open(f"{s.dir}/poly.json"))["w"]]; ends = [2 * arb.pi() / (sum((v * x ** m for m, v in enumerate(om)), arb(0)) + arb(0, r)) for x in (1, -1)]; print(f"Delta at D = {D(s.b)}: {ends[0].str(25)}; at D = {D(s.a)}: {ends[1].str(25)}")
        print(f"{'CLOSES' if ok else 'DOES NOT CLOSE'}: every real D from {D(s.b)} to {D(s.a)}, one solution within {r:.1e} of the center polynomial (degree {s.K - 1}), {N} nodes, J {s.J}, M {s.M}, rho {s.fr}", flush=True); return 0 if ok else 1


def margin(job):
    """the largest (constant on the ball)/(constant at its center) over the weights nk_point.py may take, at one node"""
    s, N, i = job; x = node(i, N); p = s.point(x); s.read(p); s.Xm = np.zeros((s.K, 1, 1)); nk_point.State.seen.clear(); s.at(p, x); p.st.derivative_fields(); ex = nk_point.Exact(p.st)
    got = sum(ex(g, y) is not None for g, y in [(0.0, 1.0)] + [(g, 1.0) for g in np.arange(0.05, 0.9, 0.05)] + [(0.0, y) for y in np.arange(1.05, 1.75, 0.05)]); v = [(q1 / q * 1.02, eps, q) for eps, q1, q in nk_point.State.seen if q < 0.9 and eps < 1e-2]
    return i, float(p.e), got, len(v), max(v)


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; lo, hi, K = Fraction(a[1]), Fraction(a[2]), int(a[3])
    if a[0] == "nodes":
        for k in range(K): print(k, 2 + 1 / ((lo + hi) / 2 + (hi - lo) / 2 * node(k, K)))
        return 0
    s = Box(lo, hi, K, a[4], int(a[5]), int(a[6]))
    if a[0] == "inverse":
        k = int(a[7]); np.save(f"{s.dir}/X{k}.npy", s.inverse(k))
    elif a[0] == "poly": s.poly()
    elif a[0] == "sample": s.sample(int(a[7]), int(a[8]))
    elif a[0] == "join": return s.join(int(a[7]))
    elif a[0] == "run":
        N = int(a[7]); out = lambda i: f"{s.dir}/s{N}_{i}{mutate or str()}.npz"; todo = [int(v) for v in a[8].split(",") if not os.path.exists(out(int(v)))]
        s.inv = [s.inverse(k) for k in range(K)]; s.poly()
        for i in todo: s.sample(N, i)
        return s.join(N) if all(os.path.exists(out(i)) for i in range(N)) else 0
    elif a[0] == "margin":
        import multiprocessing as mp; N = int(a[7]); worst = 0.0; cap = 1.0 if mutate == "tight" else 1.02; fewest = 99
        with mp.get_context("spawn").Pool(int(kw.get("procs", 8))) as pool:
            for i, e, got, n, (r, eps, q) in pool.imap_unordered(margin, [(s, N, i) for i in range(N)]): worst = max(worst, r); fewest = min(fewest, n); print(f"node {i}: e {e:.4e}, {got} weights enclosed, {n} balls; largest rise {r:.8f} at radius {eps:.1e}, constant {q:.3f}", flush=True)
        ok = worst <= cap and fewest > 0; print(f"{'PASS' if ok else 'FAIL'}: {N} nodes, the constant rises by a factor of at most {worst:.8f} on its ball, {cap} allowed"); return 0 if ok else 1
    else: sys.exit("nodes, inverse, poly, sample, join, run or margin")
    return 0


if __name__ == "__main__": sys.exit(main())
