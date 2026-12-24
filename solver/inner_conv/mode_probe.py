#!/usr/bin/env python3
"""mode_probe.py: probes of mode_cert.py with other code (#361, proof/A_all_modes_review.md).

    python3 mode_probe.py dump CENTER.json J M --radius=R --at=RE,IM --u=RE,IM --r=H --out=FILE.npz [--M2= --Jc= --Mc= --mutate=half|inverse --thin=sign]
    python3 mode_probe.py columns CENTER.json FILE.npz [--points=3] [--mutate=inverse|sign]
    python3 mode_probe.py phase CENTER.json FILE.npz [--steps=200] [--mutate=reverse]
    python3 mode_probe.py series CENTER.json FILE.npz [--mutate=rows]
    python3 mode_probe.py residuals CENTER.json FILE.npz [--points=4] [--sample=24] [--mutate=sign|h]
    python3 mode_probe.py crafted DIR PIECES.jsonl...
    python3 mode_probe.py count CENTER.json J M [--a=-0.1 --b=73 --Jc= --Mc= --want=3 --mutate=sign]

dump runs one piece of mode_cert.py and saves its bounds; only dump imports mode_cert.py. crafted writes faulty inputs for its join. columns, phase, series and count rebuild c, W, G and K(lam) from the
center's Y with numpy alone: c by the recursion of u c' = u Y^2 c / 4, products by FFT, on a box much larger than the program's.
columns: the norm of every column of 1 - X'(1 - K) at random lam in the piece's disc, against the piece's bound.
series: the error of the border's polynomial for s against the true s of my own box operator, by column, against the piece's bound.
phase: the change of log det(1 - P K P) over the piece by numpy's slogdet in small steps, against dlog +- derr.
residuals: what mode_cert's polynomials Z, Y and q miss, with K applied a second time in acb_poly from mode_cert's float fields (shared, with the border U, V).
count: the winding of det(1 - P K P) around the whole rectangle, both halves, and the zeros inside by Newton.

    python3 mode_probe.py records CENTER.json PIECES.jsonl... [--rev=HEAD --bound=73 --want=3 --op=1 --old=1 --mutate=hole|phase|disc|column|end|center|code|top|height|sign]

records checks the finished contour without mode_cert.py: one code (that of --rev) and center, the discs cover the half contour once, columns below 1,
phase and error give --want, the top- and left-edge radii, the columns between the float height and w; --op=1 takes the phase of every piece again from my own determinant. --old=1: records without hashes.
Exit 1 when a check fails."""
import hashlib
import json
import math
import os
import subprocess
import sys
import time
from fractions import Fraction

import numpy as np

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); mutate = kw.get("mutate"); T0 = time.time()
say = lambda *v: print(f"[{time.time() - T0:5.0f} s]", *v, flush=True)
point = lambda s: complex(*[float(v) for v in s.split(",")])


class Box:
    """fields on powers j < P and harmonics |mu| <= L, coefficient of (u/rho)^j e^(i mu theta) at [j, mu + L]; the norm is the sum of the moduli"""

    def __init__(s, path, P, L, Jc, Mc):
        o = json.load(open(path)); n, d = o["rho"].split("/"); s.rho = int(n) / int(d); s.w = float(o["omega"]); s.P, s.L, s.H = P, L, 2 * L + 1
        s.mu = np.arange(-L, L + 1); s.j = np.arange(P)[:, None]; s.shape = (fast(2 * P - 1), fast(2 * s.H - 1))
        Y = np.zeros((P, s.H), complex)
        for j, m, x, y, xl, yl in o["Y"]:
            if j <= min(Jc, P - 1) and abs(m) <= min(Mc, L) and m % 2: Y[j, m + L] = complex(x + xl, y + yl)
        s.Y = Y; Y2 = s.conv(s.F(Y), s.F(Y)); c = np.zeros((P, s.H), complex); c[0, L] = 1
        for j in range(1, P): c[j] = s.rho / 4 / j * sum(np.convolve(Y2[k], c[j - 1 - k])[L:L + s.H] for k in range(j))
        s.c = c; s.FY, s.Fc = s.F(Y), s.F(c); s.W = s.conv(s.Fc, s.FY); s.Z = s.B(s.W, 0.0); s.G = s.conv(s.Fc, s.F(s.Z)); s.FW, s.FG = s.F(s.W), s.F(s.G)

    def F(s, a): return np.fft.fft2(a, s.shape)
    def conv(s, A, B): return np.fft.ifft2(A * B)[..., :s.P, s.L:s.L + s.H]

    def B(s, f, lam):
        out = np.zeros_like(f); j = s.j[:-1]; out[..., :-1, :] = 2 * (j + 1) * f[..., 1:, :] / (s.rho * (2 * j + 2 + lam + 1j * s.mu * s.w)); return out

    def half_I(s, f):
        out = np.zeros_like(f); out[..., 1:, :] = s.rho / 2 * f[..., :-1, :] / s.j[1:]; return out

    def A(s, lam): return 1 / (2 * s.j + 1 + lam + 1j * s.mu * s.w)

    def mask(s, N, L): return (s.j <= N) & (abs(s.mu) <= L)

    def stages(s, h, box=None):
        """the lam-independent parts of K h: low = W I(Y h) + c h and G I(Y h); box = (N, L) cuts the paths at power N and harmonic L"""
        cut = (lambda f, N: f) if box is None else (lambda f, N: f * s.mask(N, box[1]))
        H = s.F(h); I = cut(s.half_I(s.conv(s.FY, H)), box[0] + 1 if box else 0); I = s.F(I)
        return cut(s.conv(s.FW, I) + s.conv(s.Fc, H), box[0] + 1 if box else 0), cut(s.conv(s.FG, I), box[0] if box else 0)

    def K(s, lam, h, box=None):
        low, gi = s.stages(h, box); b = s.B(low, lam)
        if box: b = b * s.mask(*box)
        out = s.conv(s.Fc, s.F(b))
        if box: out = out * s.mask(*box)
        return s.A(lam) * (out + (-gi if mutate == "sign" else gi))

    def units(s, cols):
        e = np.zeros((len(cols), s.P, s.H), complex)
        for i, (j, m) in enumerate(cols): e[i, j, m + s.L] = 1
        return e


def fast(n):
    """the smallest 2^a 3^b 5^c >= n"""
    while True:
        k = n
        for p in (2, 3, 5):
            while k % p == 0: k //= p
        if k == 1: return n
        n += 1


odd = lambda M: [m for m in range(-M, M + 1) if m % 2]


class Block:
    """1 - P K(lam) P on j <= J, |mu| <= M as a dense matrix, the paths cut at (N, Lm)"""

    def __init__(s, box, J, M, N, Lm, chunk=32):
        s.box, s.J, s.M = box, J, M; s.cols = [(j, m) for j in range(J + 1) for m in odd(M)]; n = s.n = len(s.cols)
        s.jr = np.repeat(np.arange(N + 1), len(odd(Lm))); s.mr = np.tile(odd(Lm), N + 1); s.low = np.zeros((len(s.jr), n), complex); s.gi = np.zeros((n, n), complex)
        jb, mb = np.array(s.cols).T; s.jb, s.mb = jb, mb
        for i in range(0, n, chunk):
            low, gi = box.stages(box.units(s.cols[i:i + chunk]), (N, Lm)); s.low[:, i:i + chunk] = low[:, s.jr + 1, s.mr + box.L].T; s.gi[:, i:i + chunk] = gi[:, jb, mb + box.L].T
        dj = jb[:, None] - s.jr[None]; dm = mb[:, None] - s.mr[None]; ok = (dj >= 0) & (abs(dm) <= box.L)
        s.C = np.where(ok, box.c[np.clip(dj, 0, box.P - 1), np.clip(dm + box.L, 0, box.H - 1)], 0)

    def __call__(s, lam, deriv=False):
        x, w, rho = s.box, s.box.w, s.box.rho; a = 1 / (2 * s.jb + 1 + lam + 1j * s.mb * w); d = 2 * s.jr + 2 + lam + 1j * s.mr * w; b = 2 * (s.jr + 1) / (rho * d)
        inner = s.C @ (b[:, None] * s.low) + (-s.gi if mutate == "sign" else s.gi); F = np.eye(s.n) - a[:, None] * inner
        if not deriv: return F
        return F, a[:, None] ** 2 * inner + a[:, None] * (s.C @ ((b / d)[:, None] * s.low))


quiet = np.errstate(all="ignore")


def logdet_path(block, pts):
    """the change of log det along the points, and the largest step of the phase"""
    total, big, old = 0, 0.0, None
    for lam in pts:
        with np.errstate(all="ignore"): s, l = np.linalg.slogdet(block(lam))  # Accelerate sets spurious float flags
        if old: d = complex(l - old[1], np.angle(s * np.conj(old[0]))); total += d; big = max(big, abs(d.imag))
        old = (s, l)
    return total, big


def load(path, piece):
    z = np.load(piece); J, M, M2, Lm, N1, Jc, Mc = (int(z[k]) for k in ("J", "M", "M2", "Lm", "N1", "Jc", "Mc"))
    return z, Box(path, N1 + 31, Lm + 40, Jc, Mc), J, M, M2, Lm, N1


def residual(x):
    """how well the center solves (2T + 1 + w d_theta) Y = c Z, and the two exact modes d_theta Y at 0 and c Z at 1, in relative norm"""
    r = (2 * x.j + 1 + 1j * x.mu * x.w) * x.Y - x.G; n = lambda v: np.abs(v).sum()
    say(f"|(2T + 1 + w d) Y - cZ| / |Y| = {n(r) / n(x.Y):.1e}")
    for lam, h, name in ((0.0, 1j * x.mu * x.Y, "d_theta Y at 0"), (1.0, x.G, "cZ at 1")):
        say(f"|(1 - K) h| / |h| = {n(h - x.K(lam, h[None])[0]) / n(h):.1e} for h = {name}")


def columns(path, piece):
    z, x, J, M, M2, Lm, N1 = load(path, piece); residual(x); l, r = complex(z["l"]), float(z["r"]); total = z["total"]; index = {(int(j), int(m)): i for i, (j, m) in enumerate(zip(z["jc"], z["mc"]))}
    blk = Block(x, J, M, N1, Lm); inb = x.mask(J, M)
    classes = {"block": [c for c in index if c[0] <= J and abs(c[1]) <= M], "in the box": [c for c in index if not (c[0] <= J and abs(c[1]) <= M)],
               "j > J + 1": [(j, m) for j in (J + 2, J + 3, J + 5, J + 9, J + 14) for m in sorted({s * k for s in (1, -1) for k in (1, 3, 7, M, M + 2, M2, M2 + 2, M2 + 8)})],
               "|mu| > M2": [(j, m) for j in (0, 1, 2, 4, 8, 16, J, J + 1, J + 2) for m in (s * (M2 + k) for s in (1, -1) for k in (2, 4, 6, 12, 24))]}
    bound = {"block": lambda c: total[index[c]], "in the box": lambda c: total[index[c]], "j > J + 1": lambda c: float(z["high"]), "|mu| > M2": lambda c: float(z["wide"])}
    rng = np.random.default_rng(int(kw.get("seed", 7))); pts = [l, l + r * np.exp(2j * np.pi * rng.random())]
    pts += [l + r * np.sqrt(rng.random()) * np.exp(2j * np.pi * rng.random()) for _ in range(int(kw.get("points", 3)) - 2)]
    worst = {k: (0.0, None, None) for k in classes}
    for lam in pts:
        X = np.linalg.inv(blk(lam)) * (2.1 if mutate == "inverse" else 1)
        for name, cols in classes.items():
            for i in range(0, len(cols), 32):
                part = cols[i:i + 32]; v = x.K(lam, x.units(part)); pk = v[:, blk.jb, blk.mb + x.L].T; v[:, inb] = 0; top = X @ pk
                if name == "block":
                    for k, c in enumerate(part): t = blk.cols.index(c); e = np.zeros(blk.n); e[t] = 1; top[:, k] = e - X @ (e - pk[:, k])
                norm = np.abs(top).sum(0) + np.abs(v).sum((1, 2))
                for c, y in zip(part, norm):
                    if y / bound[name](c) > worst[name][0]: worst[name] = (y / bound[name](c), c, (y, bound[name](c), lam))
        say(f"lam {lam:.5f}: " + ", ".join(f"{k} {v[0]:.4f}" for k, v in worst.items()))
    print(f"piece {l - r * complex(z['u']):.5f} to {l + r * complex(z['u']):.5f}, block J {J} M {M} M2 {M2}, {len(pts)} points of the disc" + (f", mutate={mutate}" if mutate else ""))
    print("| class | columns | largest actual / bound | at (j, mu) | actual | bound |\n|---|---|---|---|---|---|")
    for k, (q, c, (y, b, lam)) in worst.items(): print(f"| {k} | {len(classes[k])} | {q:.6f} | ({c[0]}, {c[1]}) | {y:.6g} | {b:.6g} |")
    bad = [k for k, v in worst.items() if not v[0] <= 1]; print("FAILS: " + ", ".join(bad) if bad else "no column passes its bound"); return 1 if bad else 0


def phase(path, piece):
    z, x, J, M, M2, Lm, N1 = load(path, piece); l, r, u = complex(z["l"]), float(z["r"]), complex(z["u"]); steps = int(kw.get("steps", 200))
    ts = np.linspace(-r, r, steps + 1)[::-1 if mutate == "reverse" else 1]; got, big = logdet_path(Block(x, J, M, N1, Lm), l + u * ts)
    full, _ = logdet_path(Block(x, J, M, N1 + 24, Lm + 30), (l - u * r, l + u * r)); dlog, derr = complex(z["dlog"]), float(z["derr"]); gap = abs(got - dlog)
    ok = big < 1 and gap <= derr + 1e-6
    print(f"piece {l - r * u:.5f} to {l + r * u:.5f}, J {J} M {M}" + (f", mutate={mutate}" if mutate else "") + f": slogdet in {steps} steps {got.real:+.8f} {got.imag:+.8f}i (largest step {big:.1e});"
          f" mode_cert dlog {dlog.real:+.8f} {dlog.imag:+.8f}i +- {derr:.1e}; |difference| {gap:.2e}; block with longer paths, ends only, imaginary part {full.imag:+.8f} mod 2 pi: " + ("AGREES" if ok else "FAILS"))
    return 0 if ok else 1


def series(path, piece):
    """the true s(lam), the corner of the inverse of the bordered block of my own operator, against mode_cert's polynomial and its error by column"""
    z, x, J, M, M2, Lm, N1 = load(path, piece); l, r = complex(z["l"]), float(z["r"]); blk = Block(x, J, M, N1, Lm); n = blk.n; Bh, Zb, ec = z["Bh"].copy(), z["Zb"], z["ec"]; k = len(ec)
    rng = np.random.default_rng(int(kw.get("seed", 7))); pts = [r * v for v in (0, 1, -1, 1j, -1j)] + [r * np.sqrt(rng.random()) * np.exp(2j * np.pi * rng.random()) for _ in range(4)] + [r * complex(z["u"]), -r * complex(z["u"])]
    cols = rows = 0.0; size = 0.0
    for d in pts:
        Bh[:n, :n] = blk(l + d)
        with np.errstate(all="ignore"): true = np.linalg.inv(Bh)[n:, n:]
        err = np.abs(true - sum(Zb[m] * d ** m for m in range(len(Zb)))); cols = max(cols, float((err.sum(0) / ec).max())); rows = max(rows, float((err.sum(1) / ec).max())); size = max(size, float(err.sum(0).max()))
    u, W = complex(z["u"]), z["W"]; need, have = 0.0, 0.0
    for v in (1, -1):      # the worst error that column sums ec allow (mutate=rows: row sums ec) against mode_cert's sum
        inv = np.linalg.inv(sum(Zb[m] * (v * r * u) ** m for m in range(len(Zb)))); w = inv.T if mutate == "rows" else inv; E = np.zeros((k, k), complex); p = np.abs(w).argmax(1); E[p, np.arange(k)] = ec * np.conj(w[np.arange(k), p]) / np.abs(w[np.arange(k), p])
        E = E.T if mutate == "rows" else E; need += abs(np.trace(inv @ E)); have += float(ec @ np.abs(sum(m_ * (v * u) ** m for m, m_ in enumerate(W))).max(1))
    q = max(cols, need / have / (1 + 1e-6))
    print(f"  the trace term of derr: the worst allowed error needs {need:.6e}; mode_cert's sum {have:.6e}, needed / given {need / have:.6f}")
    print(f"piece at {l:.5f}, r {r}" + (f", mutate={mutate}" if mutate else "") + f": {len(pts)} points of the disc, {len(Zb)} orders; largest error of s by column {size:.2e}, bound {ec.max():.2e} (by column {ec.min():.2e} to {ec.max():.2e});"
          f" largest column sum / bound {cols:.3e}, largest row sum / the bound of the same index {rows:.3e}: " + ("COVERED" if q <= 1 else "FAILS")); return 0 if q <= 1 else 1


def crafted(out, files):
    """files for mode_cert.py join: run's records with near, high and wide set to 0.5 so that only join's checks of the pieces decide,
    as they are (base), and with one fault each: an edge piece led off the contour and back (detour), one record with another M2 (mixed),
    every record marked mutate = half (marked), one piece removed (hole)"""
    rec = [dict(json.loads(v), near=0.5, high=0.5, wide=0.5) for f in files for v in open(f)]
    left = [i for i, v in enumerate(rec) if abs(v["start"][0] + 0.1) < 1e-9 and abs(v["end"][0] + 0.1) < 1e-9]; i = left[len(left) // 2]; v = rec[i]; off = [[0.5, v["start"][1]], [0.5, v["end"][1]]]
    path = [dict(v, end=off[0]), dict(v, start=off[0], end=off[1], dlog=[0, 0], derr=0), dict(v, start=off[1], dlog=[0, 0], derr=0)]
    cases = dict(base=rec, detour=rec[:i] + path + rec[i + 1:], mixed=rec[:i] + [dict(v, M2=v["M2"] + 2)] + rec[i + 1:], marked=[dict(x, mutate="half") for x in rec], hole=rec[:i] + rec[i + 1:])
    for name, data in cases.items():
        with open(f"{out}/join_{name}.jsonl", "w") as h: h.writelines(json.dumps(x) + "\n" for x in data)
    print("wrote " + ", ".join(f"join_{k}.jsonl" for k in cases) + f" in {out}"); return 0


class Exact:
    """K(lam) h on the program's box in python-flint acb_poly balls at 200 bits, from the program's float fields: a second application of K beside its class Thin.
    A grid is a dict (j, mu) -> acb. Cuts: g = I(Y h) at power N1 + 1, the middle at power N1, every step at |mu| <= Lm"""

    def __init__(s, z, J, M, N1, Lm):
        from flint import acb, acb_poly, arb, ctx
        ctx.prec = 200; s.acb, s.poly = acb, acb_poly; s.J, s.M, s.N1, s.Lm = J, M, N1, Lm; s.rho, s.w = arb(float(z["rho"])), arb(float(z["w"])); s.f = {}
        halves = {name: min(z["f" + name].shape[1] // 2, 2 * Lm) for name in ("c", "W", "Y", "G")}; s.S = 2 * Lm + 2 * max(halves.values()) + 1
        for name, k in halves.items():
            f = z["f" + name]; h = f.shape[1] // 2; flat = [acb(0)] * ((N1 + 3) * s.S)
            for j in range(min(len(f), N1 + 3)):
                for m in range(-k, k + 1): v = complex(f[j, m + h]); flat[j * s.S + m + k] = acb(v.real, v.imag)
            s.f[name] = acb_poly(flat), k

    def conv(s, name, x, top):
        poly, k = s.f[name]; flat = [s.acb(0)] * ((max(j for j, m in x) + 1) * s.S)
        for (j, m), v in x.items(): flat[j * s.S + m + s.Lm] = v
        c = (poly * s.poly(flat)).coeffs(); n = len(c); return {(j, m): c[i] for j in range(top + 1) for m in range(-s.Lm, s.Lm + 1) for i in (j * s.S + m + s.Lm + k,) if i < n and c[i] != 0}

    def K(s, lam, x):
        L = lam if isinstance(lam, s.acb) else s.acb(lam.real, lam.imag); I = s.acb(0, 1); g = {(j + 1, m): s.rho / (2 * (j + 1)) * v for (j, m), v in s.conv("Y", x, s.N1).items()}
        low = s.conv("W", g, s.N1 + 1) if g else {}
        for key, v in s.conv("c", x, s.N1 + 1).items(): low[key] = low.get(key, 0) + v
        e = {(j - 1, m): 2 * j * v / (s.rho * (2 * j + L + I * m * s.w)) for (j, m), v in low.items() if j}
        out = s.conv("c", e, s.J)
        for key, v in s.conv("G", g, s.J).items(): out[key] = out.get(key, 0) + (-v if mutate == "sign" else v)
        return [out.get((j, m), s.acb(0)) / (2 * j + 1 + L + I * m * s.w) for j in range(s.J + 1) for m in odd(s.M)]


def residuals(path, piece):
    """what the program's polynomials Z, Y and q miss, at points of the disc, against its rz, ry, ec and L0, with K applied by Exact; and the factor h(d) for the orders above d"""
    z = np.load(piece); J, M, N1, Lm = (int(z[k]) for k in ("J", "M", "N1", "Lm")); x = Exact(z, J, M, N1, Lm); acb = x.acb
    l, r, u = complex(z["l"]), float(z["r"]), complex(z["u"]); Z, Y, qc, rz, ry, ec, L0, U, V = (z[k] for k in ("Z", "Y", "qc", "rz", "ry", "ec", "L0", "U", "V")); n, k = U.shape
    cols = [(int(j), int(m)) for j, m in zip(z["jc"], z["mc"])]; farc, block = z["farc"], [(j, m) for j in range(J + 1) for m in odd(M)]; far = [c for c, f in zip(cols, farc) if f]; index = {c: i for i, c in enumerate(cols)}; where = {c: i for i, c in enumerate(block)}
    C = lambda v: acb(float(v.real), float(v.imag)); up = lambda v: float(v.abs_upper())
    rng = np.random.default_rng(int(kw.get("seed", 7))); count = int(kw.get("sample", 24))
    pts = [r * u, -r * u, 0j] + [r * np.exp(2j * np.pi * rng.random()) for _ in range(int(kw.get("points", 4)) - 3)]
    worst = dict(rz=0.0, ry=0.0, ec=0.0, q=0.0)
    for d in pts:
        D = C(d); lam = C(l) + D; powers = [acb(1)]      # l + d in float64 would move lam by an ulp of l but not Z(d)
        for _ in range(max(len(Z), len(Y))): powers.append(powers[-1] * D)
        Zd = [[sum((C(Z[m, i, c]) * powers[m] for m in range(len(Z))), acb(0)) for c in range(k)] for i in range(n + k)]
        Yd = [[sum((C(Y[m, a, i]) * powers[m] for m in range(len(Y))), acb(0)) for i in range(n + k)] for a in range(k)]
        res = [[None] * k for _ in range(n + k)]
        for c in range(k):
            Kz = x.K(lam, {block[i]: Zd[i][c] for i in range(n)})
            for i in range(n): res[i][c] = Zd[i][c] - Kz[i] + sum((C(U[i, a]) * Zd[n + a][c] for a in range(k)), acb(0))
            for a in range(k): res[n + a][c] = sum((C(V[a, i]) * Zd[i][c] for i in range(n)), acb(0)) - int(a == c)
        worst["rz"] = max(worst["rz"], max(up(res[i][c]) / rz[i, c] for i in range(n + k) for c in range(k)))
        for c in range(k):      # |s true - s polynomial| = |Y(x) residual of Z|
            err = sum(up(sum((Yd[a][i] * res[i][c] for i in range(n + k)), acb(0))) for a in range(k)); worst["ec"] = max(worst["ec"], err / ec[c])
        for name, group in (("ry", block), ("q", far)):
            for t in rng.choice(len(group), count, replace=False):
                c = group[t]; Ke = x.K(lam, {c: acb(1)}); YK = [sum((Yd[a][i] * Ke[i] for i in range(n)), acb(0)) for a in range(k)]
                if name == "ry":
                    i0 = where[c]; got = sum(up(Yd[a][i0] - YK[a] + sum((Yd[a][n + b] * C(V[b, i0]) for b in range(k)), acb(0))) for a in range(k)); worst["ry"] = max(worst["ry"], got / ry[i0])
                else:
                    f = far.index(c); got = sum(up(YK[a] - sum((C(qc[m, a, f]) * (powers[m] / acb(r) ** m) for m in range(len(qc))), acb(0))) for a in range(k))
                    worst["q"] = max(worst["q"], got / (L0[index[c]] + 1e-15 * float(np.abs(qc[:, :, f]).sum()) + 1e-28))
        for b in range(k):
            got = sum(up(sum((Yd[a][i] * C(U[i, b]) for i in range(n)), acb(0)) - int(a == b)) for a in range(k)); worst["ry"] = max(worst["ry"], got / ry[n + b])
        say(f"d {d:.5f}: " + ", ".join(f"{k_} {v:.4g}" for k_, v in worst.items()))
    # the orders above d: |K(l + x) z - sum over i <= d of K_i x^i z| <= right(|z|) h(d), with the program's float K_i
    Ki, q = z["Ki"], float(z["q"]); zv = Z[0, :n, 0]; full = x.K(l + r * u, {block[i]: C(zv[i]) for i in range(n)}); full = np.array([complex(v.mid()) for v in full]); tail = {}
    right = np.abs(z["ain"]) * (z["aR0b"] @ np.abs(zv) + z["aCb"] @ (np.abs(z["b"]) * (z["alowb"] @ np.abs(zv)))) * 1.01
    for d in (1, 2, 3):
        cut = sum(Ki[i] @ zv * (r * u) ** i for i in range(d + 1)); dd = d + (2 if mutate == "h" else 0); tail[d] = float((np.abs(full - cut) / (right * (dd + 2) * q ** (dd + 1) / (1 - q) ** 2)).max())
    print(f"piece at {l:.5f}, r {r}, J {J} M {M}" + (f", mutate={mutate}" if mutate else "") + f": {len(pts)} points of the disc, degrees of Z and Y {len(Z) - 1} and {len(Y) - 1}; largest actual / bound: residual of Z {worst['rz']:.4f}, "
          f"residual of Y ({count} block columns and the {k} of the border) {worst['ry']:.4f}, error of s {worst['ec']:.4f}, q on {count} far columns {worst['q']:.4f}; tail above order 1, 2, 3 at q {q:.3f}: " + ", ".join(f"{v:.3g}" for v in tail.values()))
    bad = [n_ for n_, v in worst.items() if not v <= 1] + [f"tail {d}" for d, v in tail.items() if not v <= 1]; print("FAILS: " + ", ".join(bad) if bad else "all within the bounds"); return 1 if bad else 0


def count(path, J, M):
    N, Lm = J + 24, M + 56; x = Box(path, N + 31, Lm + 20, int(kw.get("Jc", 130)), int(kw.get("Mc", 71))); residual(x); blk = Block(x, J, M, N, Lm)
    a, b, w = float(kw.get("a", -0.1)), float(kw.get("b", 73)), x.w; say(f"block {blk.n}, a {a}, b {b}")
    value = quiet(lambda lam: np.linalg.slogdet(blk(lam))); corners = [b - 1j * w, b + 1j * w, a + 1j * w, a - 1j * w, b - 1j * w]; total, evals = 0, 1
    for p, q in zip(corners, corners[1:]):
        t, h, old = 0.0, 0.01, value(p)
        while t < 1:
            h = min(h, 1 - t); mid, new = value(p + (q - p) * (t + h / 2)), value(p + (q - p) * (t + h)); evals += 2
            d1 = complex(mid[1] - old[1], np.angle(mid[0] * np.conj(old[0]))); d2 = complex(new[1] - mid[1], np.angle(new[0] * np.conj(mid[0])))
            if max(abs(d1.imag), abs(d2.imag)) > 0.4: h /= 2; assert h > 1e-9; continue
            total += d1 + d2; t += h; old = new
            if max(abs(d1.imag), abs(d2.imag)) < 0.1: h *= 1.6
        say(f"edge {p:.3f} to {q:.3f} done, phase/2pi so far {total.imag / 2 / np.pi:.6f}")
    k = total.imag / 2 / np.pi; n = round(k)
    print(f"count J {J} M {M}" + (f" mutate={mutate}" if mutate else "") + f": winding of det(1 - PKP) around Re {a} to {b}, |Im| <= w: {k:.8f} ({evals} determinants)")
    found = []
    for start in (0.6 + 0.4j, 1.4 - 0.3j, 0.2 + 0.1j, 2.3 + 0.4j, 0.05 - 0.05j, -0.05 + 1.5j, 3.0 - 1j):
        if len(found) >= min(n, 6): break
        lam = start
        for _ in range(60):
            F, D = blk(lam, deriv=True); step = 1 / (np.trace(np.linalg.solve(F, D)) - sum(1 / (lam - z) for z in found)); lam -= step
            if not (abs(step) >= 1e-10 and abs(lam) < 1e3): break
        if not (abs(step) < 1e-10 and a <= lam.real <= b and abs(lam.imag) <= w + 1e-6): continue
        sv = np.linalg.svd(blk(lam), compute_uv=False); found.append(lam)
        print(f"  zero {lam.real:+.10f} {lam.imag:+.10f}i by deflated Newton from {start}, last step {abs(step):.1e}, two smallest singular values {sv[-1]:.1e} {sv[-2]:.1e}")
    want = int(kw.get("want", 3)); print(f"count {n}, wanted {want}: " + ("AGREES" if n == want and abs(k - n) < 0.01 else "FAILS")); return 0 if n == want and abs(k - n) < 0.01 else 1


def dump(path, J, M):
    at, u, r = point(kw["at"]), point(kw["u"]), float(kw["r"]); kw.setdefault("Jc", "130"); kw.setdefault("Mc", "71"); kw.setdefault("goal", "1e6")
    sys.argv = [sys.argv[0]] + [f"--{k}={v}" for k, v in kw.items()]; import mode_cert as C
    if kw.get("thin") == "sign":       # a planted error in the program's class Thin: G with the wrong sign
        times = C.Thin.times; C.Thin.times = lambda s, name, *a: tuple(-v if name == "G" else v for v in times(s, name, *a))
    s = C.Count(path, J, M, say); seen = {}

    def hook(frame, event, arg):
        if event == "return" and frame.f_code.co_name == "piece": seen.update(frame.f_locals)

    sys.setprofile(hook); ok, info = s.piece(at, r, u / abs(u), float(kw["goal"])); sys.setprofile(None)
    if ok is None: print("mode_cert refuses the piece: " + ", ".join(f"{k} {v:.4g}" for k, v in info.items() if not isinstance(v, list))); return 1
    np.savez(kw["out"], total=seen["total"], jc=s.jc, mc=s.mc, high=info["high"], wide=info["wide"], near=info["near"], dlog=complex(*ok["dlog"]), derr=ok["derr"], l=at, r=r, u=u / abs(u), J=J, M=M, M2=s.M2, Lm=s.Lm,
             N1=s.N1, Jc=int(kw["Jc"]), Mc=int(kw["Mc"]), Bh=seen["Bh"], ec=seen["ec"], Zb=np.array([y[s.n0:] for y in seen["Z"]]), W=np.array(seen["W"]), trunc=seen["trunc"], XX=seen["XX"],
             Z=np.array(seen["Z"]), Y=np.array(seen["Y"]), qc=np.array(seen["qc"]), rz=seen["rz"], ry=seen["ry"], L0=seen["L0"], farc=seen["farc"], U=seen["Bh"][:s.n0, s.n0:], V=seen["Bh"][s.n0:, :s.n0], rho=s.r, w=s.w, fc=s.f["c"], fW=s.f["W"], fY=s.f["Y"], fG=s.f["G"],
             Ki=np.array([y[:, s.inc] for y in seen["K"][:4]]), q=seen["q"], ain=seen["ain"][:, 0], b=seen["b"], aR0b=s.aR0b, aCb=s.aCb, alowb=s.alowb)
    print(f"near {info['near']:.6g}, high {info['high']:.6g}, wide {info['wide']:.6g}, nu {info['nu']:.3f}, rest of the series of s^-1 {seen['trunc']:.1e}; saved {kw['out']}"); return 0


def records(path, files):
    """run's records with my own code: one code and center, the discs cover the half contour once, columns below 1, phase and error give --want, and the
    phase of every piece against my own determinant. --mutate=hole|phase|disc|column|end|center|code|top|height|sign puts in one fault"""
    rec = [json.loads(v) for f in files for v in open(f)]; bad = []; old = "old" in kw; big_j = float(kw.get("bound", 73)); w = float(json.load(open(path))["omega"])
    keys = ("code", "center", "radius", "J", "M", "M2", "Jc", "Mc", "mutate") + (() if old else ("sha", "flint"))
    src = lambda v: subprocess.run(["git", "show", f"{kw.get('rev', 'HEAD')}:solver/inner_conv/{v}"], capture_output=True, check=True, cwd=os.path.dirname(os.path.abspath(__file__))).stdout
    top = [v for v in rec if v["start"][1] == w and v["end"][1] == w]; t = top[len(top) // 2]
    if mutate == "hole": rec.remove(t)
    if mutate == "phase": t["dlog"][1] += 0.3
    if mutate == "disc": t["r"] *= 0.9
    if mutate == "column": t["near"] = 1.01
    if mutate == "end": t["end"][0] -= 0.01
    if mutate == "center": t["sha"] = "0" * 12
    if mutate == "code": t["code"] = "0" * 12
    if mutate == "top": t["r"], t["end"] = 0.02, [t["start"][0] - 0.04, w]
    one = {k: sorted({str(v.get(k)) for v in rec}) for k in keys}; bad += [f"{k} differs" for k, v in one.items() if len(v) != 1]
    print("; ".join(f"{k} {' / '.join(v)}" for k, v in one.items()))
    if not old:
        sha = hashlib.sha256(open(path, "rb").read()).hexdigest()[:12]; code = " ".join(hashlib.sha256(src(v)).hexdigest()[:12] for v in ("mode_cert.py", "nk_point.py", "nk_fixed.py", "nk_cert.py"))
        bad += ["center hash is not that of my file"] * (one["sha"] != [sha]) + [f"code hashes are not those of {kw.get('rev', 'HEAD')}"] * (one["code"] != [code])
    bad += ["mutated records"] * (one["mutate"] != ["None"])
    start = {}; A = min(v["start"][0] for v in rec); B = max(v["start"][0] for v in rec)
    for v in rec: start.setdefault((round(v["start"][0], 9), round(v["start"][1], 9)), []).append(v)
    corners = [complex(B, 0), complex(B, w), complex(A, w), complex(A, 0)]; at, edge, path_, gap = corners[0], 0, [], 0.0
    while edge < 3:
        here = start.get((round(at.real, 9), round(at.imag, 9)), [])
        if len(here) != 1: bad.append(f"{len(here)} pieces start at {at:.9f}"); break
        v = here[0]; a, b = complex(*v["start"]), complex(*v["end"]); p, q = corners[edge], corners[edge + 1]; u = (q - p) / abs(q - p)
        gap = max(gap, abs(a - at)); along = lambda z: (z - p) * u.conjugate()
        if max(abs(along(a).imag), abs(along(b).imag)) > 0 or not along(a).real < along(b).real <= abs(q - p): bad.append(f"the piece at {a:.6f} leaves the contour"); break
        if abs(b - a) > 2 * v["r"] + 1e-10: bad.append(f"the disc of the piece at {a:.6f} does not reach its end")
        path_.append(v); at = b
        if at == q: edge += 1
    bad += [f"gap {gap:.1e} between pieces"] * (gap > 1e-12) + [f"{len(rec) - len(path_)} records off the path"] * (len(path_) != len(rec))
    bad += [f"A = {A}, B = {B}: not left of -0.1 and right of {big_j}"] * (not (A <= -0.1 and B >= big_j)) + ["does not end on the real axis"] * (at != corners[3])
    worst = {k: max(v[k] for v in rec) for k in ("near", "high", "wide")}; bad += [f"column {k} {v} is not below 1" for k, v in worst.items() if not v < 1]
    want = int(kw.get("want", 3)); k = math.fsum(v["dlog"][1] for v in path_) / np.pi; d = math.fsum(v["derr"] for v in path_) / np.pi
    bad += [f"phase / pi {k:.6f} +- {d:.1e} is not {want}"] * (not (abs(k - want) <= d + 1e-9 and d < 0.5))
    radii = [v["r"] for v in path_ if v["start"][1] == w and v["end"][1] == w]; low = min(radii, default=0.0); bad += [f"a top-edge radius is {low:.4f}, below the note's 0.03"] * (low < 0.03)
    lefts = [v["r"] for v in path_ if v["start"][0] == A and v["end"][0] == A]; least = min(lefts, default=0.0); bad += [f"a left-edge radius is {least:.4f}, below 0.03"] * (least < 0.03)
    print(f"{len(path_)} of {len(rec)} pieces chain from {corners[0]} to {at}, largest gap {gap:.1e}; columns at most " + ", ".join(f"{n} {v:.6f}" for n, v in worst.items()) +
          f"\n  phase / pi {k:.9f} +- {d:.1e} (sum of the records' derr); top edge: {len(radii)} pieces, smallest radius {low:.4f}; left edge: {len(lefts)}, smallest {least:.4f}; centre radius {one['radius']}")
    v = rec[0]; J, M, N, Lm = v["J"], v["M"], v["J"] + 16, v["M2"] + 24; x = Box(path, N + 31, Lm + 40, int(v.get("Jc", 130)), int(v.get("Mc", 71)))
    # the top edge is run at a float height h, not at w: K = A N, and X'(K' - K) = X'A((lam - lam')A'N' + N' - N), |A| <= 1/0.9 for Re lam >= -0.1
    n = lambda a: float(np.abs(a).sum()); cB = n(x.c) * 2 / (1.9 * x.rho) * (n(x.W) * x.rho * n(x.Y) / 2 + n(x.c)); per = (n(x.G) * x.rho * n(x.Y) / 2 + cB) / 0.9 + cB / 1.9
    if "XA" in rec[0]:
        d = float(abs(Fraction(json.load(open(path))["omega"]) - Fraction(w))) + float(rec[0]["radius"] or 0) + (1e-6 if mutate == "height" else 0)
        edge_ = [u for u in path_ if u["start"][1] == w and u["end"][1] == w]; change = max(per * u["XA"] * d for u in edge_); col = max(per * u["XA"] * d + max(u["near"], u["high"], u["wide"]) for u in edge_)
        print(f"  heights: they differ by at most {d:.2e}; a column of X'K changes by at most {per:.1f} |X'A| d <= {change:.2e} (|X'A| <= {max(u['XA'] for u in edge_):.2e}); column plus change at most {col:.6f}")
        bad += [f"a column between the two heights reaches {col:.4f}"] * bool(not col < 1)
    if "op" in kw:
        residual(x); blk = Block(x, J, M, N, Lm); say(f"block {blk.n}")
        value = quiet(lambda lam: np.linalg.slogdet(blk(lam))); old_ = value(corners[0]); total, far, over, evals = 0.0, 0.0, -1.0, 1
        for i, v in enumerate(path_):
            a, b = complex(*v["start"]), complex(*v["end"]); s_, h, got = 0.0, 1.0, 0.0
            while s_ < 1:
                h = min(h, 1 - s_); new = value(a + (b - a) * (s_ + h)); evals += 1; step = np.angle(new[0] * np.conj(old_[0]))
                if abs(step) > 1: h /= 2; assert h > 1e-6; continue
                got += step; s_ += h; old_ = new
            if abs(got) > 1.5 or h < 1:       # a long turn: the same piece again in 8 steps
                pts = [value(a + (b - a) * j / 8) for j in range(9)]; evals += 9; got = sum(np.angle(pts[j + 1][0] * np.conj(pts[j][0])) for j in range(8))
            gap_ = abs(got - v["dlog"][1]); far = max(far, gap_); over = max(over, gap_ - v["derr"]); total += got
            if i % 25 == 0: say(f"piece {i}: {a:.4f} mine {got:+.6f} theirs {v['dlog'][1]:+.6f}")
        bad += [f"my determinant differs from a piece's phase by {over:.1e} more than its derr"] * bool(over > 1e-6) + [f"my phase / pi {total / np.pi:.6f} is not {want}"] * bool(abs(total / np.pi - want) > 1e-6)
        print(f"  my operator, J {J} M {M}, paths cut at {N}, {Lm}: phase / pi {total / np.pi:.9f} ({evals} determinants); largest difference from a piece's phase {far:.2e}, largest difference less its derr {over:.2e}")
    print(f"records" + (f" mutate={mutate}" if mutate else "") + ": " + ("FAILS: " + "; ".join(bad) if bad else "all checks pass")); return 1 if bad else 0


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[0] == "dump": return dump(a[1], int(a[2]), int(a[3]))
    if a[0] == "crafted": return crafted(a[1], a[2:])
    if a[0] == "records": return records(a[1], a[2:])
    if a[0] == "count": return count(a[1], int(a[2]), int(a[3]))
    return {"columns": columns, "phase": phase, "series": series, "residuals": residuals}[a[0]](a[1], a[2])


if __name__ == "__main__": sys.exit(main())
