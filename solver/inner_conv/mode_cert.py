#!/usr/bin/env python3
"""mode_cert.py: a certificate of the number of singular points of 1 - K(lam) at D = infinity, by a contour in lam (#361, proof/A_all_modes.md).

    python3 mode_cert.py run CENTER.json J M --radius=R --from=RE,IM --to=RE,IM --out=FILE.jsonl [--M2= --dm= --d1=] [--mutate=half|inverse]     one stretch of the contour, piece by piece; a stretch that was cut off goes on
    python3 mode_cert.py join FILE.jsonl... --corners=B,W,A [--want=3]     the stretches must join up from B over B + iW and A + iW to A; exit 0 when the count is certain (and is --want)
    python3 mode_cert.py right CENTER.json --radius=R      the B from which on |K(lam)| < 1 by norms alone

CENTER.json with --radius: a zero of F lies within R of it (nk_point.py's verdict for that file, --save). K(lam) h = A (G I(Y h) + c B(W I(Y h) + c h)), A = 1/(2j + 1 + lam + i mu w), B: u^(j+1) -> 2(j + 1)/(2j + 2 + lam + i mu w) u^j.
On a piece |t| <= r about l: X0 = inverse of the block 1 - P K(l) P in float64, X' = X0 on the block and 1 elsewhere, K(l + t) = sum K_m t^m. Every column of 1 - X'(1 - K) below 1 makes the homotopy from 1 - P K P to 1 - K invertible;
the phase of det(1 - P K P) over the piece comes from log det(1 - N) = -sum tr(N^k)/k, N = 1 - X0 (1 - P K P), with an error bound in the nuclear norm of l^1.
half: lam left out of B. inverse: X0 times 2.1."""
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np
from flint import arb

from nk_point import Point, kw

U = 2.0 ** -53; mutate = kw.get("mutate"); g4 = lambda k: 4 * (k + 4) * U * 1.01; point = lambda s: complex(*[float(v) for v in s.split(",")])


class Tail:
    """tail(s): the sum over shifts beyond s of a sum of (factor times convolution of the fields' profiles), by harmonic (axis 0) or by power (axis 1)"""
    def __init__(s, axis, parts):
        tot = np.zeros(1)
        for x, fs in parts:
            v = np.ones(1)
            for f in fs: v = np.convolve(v, np.abs(f).sum(axis))
            if axis == 0: h = len(v) // 2; v = np.concatenate([v[h:h + 1], v[h + 1:] + v[h - 1::-1]]) if h else v
            n = max(len(tot), len(v)); tot = np.pad(tot, (0, n - len(tot))) + x * np.pad(v, (0, n - len(v)))
        s.t = np.concatenate([tot[::-1].cumsum()[::-1][1:], [0.0]]) * (1 + 1e-9) + 1e-30
    def __call__(s, k): return s.t[min(int(k), len(s.t) - 1)] if k >= 0 else np.inf


class Fields:
    """the fields at the zero, as float64 arrays, the norms of their errors, and what the norms alone say"""
    def __init__(s, name, J, M):
        kw.setdefault("Jc", "130"); kw.setdefault("Mc", "71"); p = Point(arb(0), Fraction(kw.get("rho", "41/1024")), J, M); full, w, _ = p.load(name); p.defect([[v.mid() for v in r] for r in p.real(full)], w, None, True); st = p.st
        R = s.R = float(kw["radius"]) + 1e-25; r = s.r = float(p.rf); s.w = float(w); s.f, e, n = {}, {}, {}
        for k in ("Y", "c", "W", "Z", "G"): s.f[k], e[k] = getattr(st, k).floats(); n[k] = float(getattr(st, k).norm()) * (1 + 1e-12)
        s.kap = max(1.5 / s.w, 1 / 0.7); dw = s.dw = R + abs(float((w - arb(s.w)).abs_upper())); dY = R; dc = n["c"] * np.expm1(r * (n["Y"] * R + R * R / 2) / 2) * (1 + 1e-9) + 1e-300; dW = dc * (n["Y"] + R) + n["c"] * dY; dZ = dW / r + n["Z"] * dw * s.kap; dG = dc * (n["Z"] + dZ) + n["c"] * dZ
        s.e = {k: e[k] + d for k, d in (("Y", dY), ("c", dc), ("W", dW), ("G", dG))}; s.n = {k: n[k] + d for k, d in (("Y", dY), ("c", dc), ("W", dW), ("G", dG))}
    def defect(s, bB):
        """the norm of the change of K without its last factor A, from the fields' errors and from w; relative rounding of a and b is in the column bounds"""
        n, e, r = s.n, s.e, s.r; return 1.01 * (bB * (2 * n["c"] * e["c"] / r + (e["c"] * n["W"] * n["Y"] + n["c"] * e["W"] * n["Y"] + n["c"] * n["W"] * e["Y"]) / 2) + r / 2 * (e["G"] * n["Y"] + n["G"] * e["Y"]) + 2 * s.dw * s.kap * (bB * (n["c"] ** 2 / r + n["c"] * n["W"] * n["Y"] / 2) + r / 2 * n["G"] * n["Y"]))
    def right(s, R):
        """|K(lam)| for Re lam >= R > 1: 2p/((2p - 1 + R)(2p + R)) <= 1/(4R - 3)"""
        n = s.n; return (n["c"] ** 2 / s.r + n["c"] * n["W"] * n["Y"] / 2) / (4 * R - 3) + s.r / 2 * n["Y"] * n["G"] / (1 + R)


class Count(Fields):
    def __init__(s, name, J, M, say):
        super().__init__(name, J, M); s.J, s.M, s.say = J, M, say; s.M2 = int(kw.get("M2", M + 34)) // 2 * 2 + 1; s.Lm = s.M2 + int(kw.get("dm", 24)) // 2 * 2; s.N1 = J + int(kw.get("d1", 16)); R = s.N1 + 2; r = s.r
        odd = lambda l: (lambda v: v[v % 2 != 0])(np.arange(-l, l + 1)); s.o = odd(s.Lm); v = np.arange(-s.Lm, s.Lm + 1); v = v[v % 2 == 0]; mi = odd(s.M2); q = len(s.o); s.jc, s.mc = np.repeat(np.arange(J + 2), len(mi)), np.tile(mi, J + 2)
        full = lambda name, ra, rb: s.toep(name, ra, R, rb, R); k = s.toep("Y", v, R, mi, J + 2); k = np.concatenate([np.zeros((len(v), k.shape[1]), complex), k[:-len(v)]]) * np.repeat(np.concatenate([[0], r / 2 / np.arange(1, R)]), len(v))[:, None]; ak = np.abs(k)
        g, s.top = (s.N1 + 1) * q, q; T = full("G", s.o, v); s.R0 = (T @ k)[:g]; s.aR0 = (np.abs(T) @ ak)[:g]; T = full("W", s.o, v); u = s.toep("c", s.o, R, mi, J + 2); low, alow = T @ k + u, np.abs(T) @ ak + np.abs(u); del T, u, k, ak
        s.low, s.alow = low[q:], alow[q:]; C = full("c", s.o, s.o)[:g, :g]; s.aC = np.abs(C); s.jr, s.mr = np.repeat(np.arange(s.N1 + 1), q), np.tile(s.o, s.N1 + 1); s.inr = (s.jr <= J) & (abs(s.mr) <= M); s.inc = (s.jc <= J) & (abs(s.mc) <= M)
        s.n0 = int(s.inc.sum()); s.Cin, s.Cout = C[s.inr], C[~s.inr]; del C; s.R0in, s.R0out = s.R0[s.inr], s.R0[~s.inr]; del s.R0; s.pos = np.nonzero(s.inc)[0]; s.round = g4(len(v) * R) + g4(g) + g4(s.n0) + 4e-14
        c, W, Y, G = (s.f[x] for x in ("c", "W", "Y", "G")); al = [(1 / r, (c, c)), (0.5, (c, W, Y)), (r / 2, (G, Y))]; s.far, s.farj = Tail(0, al), Tail(1, al); s.first, s.onec = Tail(0, [(1, (c,)), (r / 2, (W, Y))]), Tail(0, [(1, (c,))]); s.tY, s.home = Tail(0, [(1, (Y,))]), Tail(0, [(1 / r, (c, W)), (1, (G,))])
        say(f"block {s.n0}, {len(s.jc)} columns, {g} rows; |Y| {s.n['Y']:.3f} |c| {s.n['c']:.4f} |cY| {s.n['W']:.3f} |cZ| {s.n['G']:.3f}, errors {s.e['Y']:.0e} {s.e['c']:.0e} {s.e['W']:.0e} {s.e['G']:.0e}; w {s.w:.15f}")

    def toep(s, name, ra, Ra, rb, Rb):
        """the matrix of the product with a field, from (power, harmonic) in Rb x rb to Ra x ra"""
        f = s.f[name]; h = f.shape[1] // 2; m = ra[:, None] - rb[None]; ok = abs(m) <= h; out = np.zeros((Ra * len(ra), Rb * len(rb)), complex); T = [np.where(ok, f[d][np.clip(m + h, 0, 2 * h)], 0) for d in range(min(Ra, len(f)))]
        for a in range(Ra):
            for b in range(max(0, a - len(T) + 1), min(a + 1, Rb)): out[a * len(ra):(a + 1) * len(ra), b * len(rb):(b + 1) * len(rb)] = T[a - b]
        return out

    def times_c(s, C, jr, v):
        """C diag(v) low, for the rows of powers jr: a row of power a needs the middle powers up to a, and these reach the columns j <= a + 1"""
        q, nm, out, X = len(s.o), len(s.jc) // (s.J + 2), np.zeros((len(jr), s.low.shape[1]), complex), v[:, None] * s.low
        for a in range(0, s.N1 + 1, 8):
            i, k = np.searchsorted(jr, (a, a + 8)); e, c = min(a + 8, s.N1 + 1) * q, min(a + 9, s.J + 2) * nm; out[i:k, :c] = C[i:k, :e] @ X[:e, :c]
        return out

    def piece(s, l, r, u, goal):
        """the columns on |lam - l| <= r and the change of log det over l + u [-r, r] with its error; None and a shorter r if a column passes goal"""
        J, M, w, n0, inc, inr = s.J, s.M, s.w, s.n0, s.inc, s.inr; sg = l.real - r; assert sg > -0.3 and abs(l.imag) + 0 * r <= w * (1 + 1e-12); hat = max(0.0, abs(l.imag) + (r if u.imag else 0) - w); half = mutate == "half"
        da, db = 2 * s.jr + 1 + l + 1j * s.mr * w, 2 * s.jr + 2 + (0 if half else l) + 1j * s.mr * w; a, b = 1 / da, 2 * (s.jr + 1) / db / s.r; qa, qb = np.abs(1 / da), np.abs(1 / db) * (0 if half else 1); ab_ = np.abs(b); ain = a[inr][:, None]; aout = a[~inr][:, None]; jin, jout = s.jr[inr], s.jr[~inr]
        Kin = ain * (s.R0in + s.times_c(s.Cin, jin, b)); F0 = np.eye(n0) - Kin[:, inc]; X = np.linalg.inv(F0); X = X * 2.1 if mutate == "inverse" else X; col = np.abs(X).sum(0) * (1 + 1e-10); Xn = max(1.0, col.max())
        # S_m: the sum of moduli over the paths of order m in t, for rows with the weights wt; what the series leaves out, and the rounding of what it keeps
        wi, wo = np.zeros(len(a)), np.ones(len(a)); wi[inr] = col; wo[inr] = 0; tail = 45
        def orders(wt, top):
            g = [(wt * abs(a) * qa ** i * r ** i) @ s.aC for i in range(top)]; return [(wt * abs(a) * qa ** m * r ** m) @ s.aR0 + sum(g[i] * ab_ * qb ** (m - i) * r ** (m - i) for i in range(m + 1)) @ s.alow for m in range(top)]
        Si, So = orders(wi, tail), orders(wo, 12); q = r * max(qa.max(), qb.max()); assert q < 0.4; crude = lambda S0, m: S0 * (m + 1) * q ** m / (1 - q) ** 2; Ri = np.cumsum((Si + [crude(Si[0], tail)])[::-1], 0)[::-1]; Ro = np.cumsum((So + [crude(So[0], 12)])[::-1], 0)[::-1]
        D = next(m for m in range(2, tail) if Ri[m + 1].max() < 4e-3 and Ri[m + 1][inc].sum() < 4e-3); Do = next(m for m in range(1, 12) if Ro[m + 1].max() < 4e-3); rnd = s.round * (Ri[0] + Ro[0]) * 1.01
        # the block rows: |N| on the block columns, |X0 K| on the others
        N0 = np.zeros_like(Kin); N0[:, ~inc] = X @ Kin[:, ~inc]; N0[:, inc] = -(X @ F0); N0[np.arange(n0), s.pos] += 1; size = np.abs(N0); Np, Nm = N0[:, inc].copy(), N0[:, inc].copy(); K, slope = Kin, 0.0; bm = b.copy()
        for m in range(1, D + 1):
            bm = bm * (0 if half else -1 / db); K = -ain * K + ain * s.times_c(s.Cin, jin, bm); H = (X @ K) * r ** m; A = np.abs(H); slope = A.sum(0) / r if m == 1 else slope; size += A; Np += u ** m * H[:, inc]; Nm += (-u) ** m * H[:, inc]
        z = size.sum(0); K = aout * (s.R0out + s.times_c(s.Cout, jout, b)); zo = np.abs(K).sum(0); bm = b.copy()
        for m in range(1, Do + 1): bm = bm * (0 if half else -1 / db); K = -aout * K + aout * s.times_c(s.Cout, jout, bm); zo += np.abs(K).sum(0) * r ** m
        # what the box leaves out
        Am, bB, n, rho = 1 / (1 + sg), max(1.0, 2 / (2 + sg)), s.n, s.r; XA = max(Am, (col * np.abs(a[inr]) / (1 - r * qa[inr])).max()) * (1 + 1e-9); mc = abs(s.mc); wL = (s.Lm + 1) * w - hat
        cut = np.array([bB * s.far(s.Lm - v) / wL + bB * s.farj(s.N1 - j - 1) / (2 * s.N1 + 3 + sg) for j, v in zip(s.jc, mc)]); into = np.array([s.first(s.Lm - v) * bB / rho * XA * s.onec(s.Lm - M) + rho / 2 * s.tY(s.Lm - v) * XA * s.home(s.Lm - M) * bB for v in mc])
        back = into + np.array([s.first(s.Lm - v) * bB / rho * n["c"] * Am + rho / 2 * s.tY(s.Lm - v) * (n["c"] * n["W"] / rho * bB + n["G"]) * Am for v in mc]); dK = s.defect(bB); err = Xn * Am * dK; total = (z + zo + Ri[D + 1] + Ro[Do + 1] + rnd) * (1 + 1e-9) + cut + back + err
        high = bB * n["c"] ** 2 / rho / (2 * J + 3 + sg) + rho / 2 * n["Y"] / (J + 3) * (bB * n["c"] * n["W"] / rho + n["G"]) / (2 * J + 5 + sg) + err
        def beyond(k): x = (s.M2 + 1 - k) * w - hat; g = 1 / (2 * x) + (1 + max(0.0, -sg)) / x ** 2; return g * (n["c"] ** 2 / rho + n["c"] * n["W"] * n["Y"] / 2) + rho / 2 * n["Y"] * n["G"] / x + s.far(k) * bB * Am + s.first(k) * bB * n["c"] / rho / x + XA * bB * s.far(s.M2 + 1 - M)
        wide = min(beyond(k) for k in range(4, s.M2 - M)) + err; near = float(total.max()); steep = float(slope.max()); at = int(total.argmax()); worst = max(near, high, wide); info = dict(near=near, high=float(high), wide=float(wide), at=[int(s.jc[at]), int(s.mc[at])], X=float(Xn), D=D, middle=float((np.abs(N0).sum(0) + zo).max()), steep=steep, cuts=float((cut + back).max()), errors=float(rnd.max() + err), left=float((Ri[D + 1] + Ro[Do + 1]).max()))
        if not worst < goal: return None, info
        # the phase: log det(1 - N) at both ends; the nuclear norm of the error of N bounds the error
        nuc = Xn * float(np.abs(a[inr] / (1 - r * qa[inr])).sum()) * dK + float((Ri[D + 1] + rnd + into)[inc].sum()); out, e = [], 0.0
        for N in (Np, Nm):
            N2 = N @ N; N3 = N2 @ N; tr = [np.trace(N), np.sum(N * N.T), np.sum(N2 * N.T), np.sum(N2 * N2.T), np.sum(N3 * N2.T), np.sum(N3 * N3.T)]; size = lambda x: (float(np.abs(x).sum(0).max()), min(float(np.abs(x).sum(0).sum()), float(np.abs(x).max(1).sum()))); v = size(N)[0]; v3, t3 = size(N3)
            v += float((Ri[D + 1] + rnd + into)[inc].max()) + err; assert v < 1 and v3 < 1; rest = t3 * v3 * (v / 7 + v * v / 8 + v3 / 9) / (1 - v3); e += rest + nuc / (1 - v) + 1e-6; out.append(-sum(x / (k + 1) for k, x in enumerate(tr)))
        d = out[0] - out[1]; info.update(dlog=[float(d.real), float(d.imag)], derr=float(e)); return info, info


def run(name, J, M):
    t0 = time.time(); say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True); s = Count(name, J, M, say); p, q, goal = point(kw["from"]), point(kw["to"]), float(kw.get("goal", 0.95)); L = abs(q - p); u = (q - p) / L; t, r = 0.0, float(kw.get("r", 0.05)); file = kw["out"]
    if os.path.exists(file):
        for v in map(json.loads, open(file)): t, r = v["t"][1], v["r"]
    while t < L * (1 - 1e-13):
        h = min(r, (L - t) / 2); h = (L - t) / 2 if L - t - 2 * h < 1e-3 * h else h; ok, i = s.piece(p + u * (t + h), h, u, goal); best = 0.92 * max(0.02, goal - 0.01 - i["middle"]) / i["steep"]
        if ok is None: r = min(0.7 * h, best); say(f"  too long at {p + u * (t + h):.5f}: r {h:.4f}, near {i['near']:.3f} high {i['high']:.3f} wide {i['wide']:.3f}, middle {i['middle']:.3f}, slope {i['steep']:.2f}, |X| {i['X']:.1e}, D {i['D']}"); assert r > 1e-4 and max(i["high"], i["wide"], i["middle"]) < goal; continue
        b = q if t + 2 * h >= L * (1 - 1e-13) else p + u * (t + 2 * h); a = p + u * t; rec = dict(center=name.split("/")[-1], J=J, M=M, M2=s.M2, mutate=mutate, start=[a.real, a.imag], end=[b.real, b.imag], t=[t, t + 2 * h if b != q else L], r=h, **ok)
        with open(file, "a") as f: f.write(json.dumps(rec) + "\n")
        say(f"{a:.5f} to {b:.5f}: near {i['near']:.4f} at {i['at']} (middle {i['middle']:.4f}, slope {i['steep']:.2f}, cuts {i['cuts']:.1e}, errors {i['errors']:.1e}), high {i['high']:.4f}, wide {i['wide']:.4f}; |X| {i['X']:.1e} D {i['D']}; phase/pi {ok['dlog'][1] / np.pi:+.6f} +- {ok['derr'] / np.pi:.1e}"); t = rec["t"][1]; r = min(best, 1.6 * h)
    say("stretch done"); return 0


def join(files):
    B, W, A = (float(v) for v in kw["corners"].split(",")); rec = [json.loads(v) for f in files for v in open(f)]; key = lambda v: (round(v[0], 9), round(v[1], 9)); start = {key(v["start"]): v for v in rec}; assert len(start) == len(rec) and len({(v["center"], v["J"], v["M"], str(v["mutate"])) for v in rec}) == 1
    at, n, phase, err, worst = [B, 0.0], 0, 0.0, 0.0, 0.0; goalpost = [[B, W], [A, W], [A, 0.0]]
    while goalpost:
        v = start.get(key(at)); assert v is not None, ("no piece starts at", at); g = goalpost[0]; assert (abs(v["end"][0] - at[0]) < 1e-12 or abs(v["end"][1] - at[1]) < 1e-12) and max(abs(x - y) for x, y in zip(v["start"], at)) < 1e-9
        phase += v["dlog"][1]; err += v["derr"]; worst = max(worst, v["near"], v["high"], v["wide"]); n += 1; at = v["end"]; goalpost = goalpost[1:] if max(abs(x - y) for x, y in zip(at, g)) < 1e-9 else goalpost
    k, d = phase / np.pi, err / np.pi; near = round(k); sure = abs(k - near) + d < 0.5 and worst < 1 and n == len(rec); print(f"{n} pieces of {len(rec)}, columns at most {worst:.4f}; singular points with Re lam from {A:g} to {B:g}: {k:.6f} +- {d:.1e}" + (f": {near}" if sure else ": NOT CERTAIN")); return int(not sure or "want" in kw and near != int(kw["want"]))


def right(name):
    s = Fields(name, 60, 31); R = 2.0
    while s.right(R) >= 0.99: R += 1.0
    print(f"|K(lam)| <= {s.right(R):.4f} for Re lam >= {R:g} (|Y| {s.n['Y']:.3f}, |c| {s.n['c']:.4f}, |cY| {s.n['W']:.3f}, |cZ| {s.n['G']:.3f}); w {s.w!r}"); return 0


def main(): a = [v for v in sys.argv[1:] if not v.startswith("--")]; return run(a[1], int(a[2]), int(a[3])) if a[0] == "run" else join(a[1:]) if a[0] == "join" else right(a[1])


if __name__ == "__main__": sys.exit(main())
