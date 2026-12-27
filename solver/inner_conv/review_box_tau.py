#!/usr/bin/env python3
"""review_box_tau.py: an independent bound of what freezing H above a power N0 changes in a sample of nk_box.py (#361, proof/A_all_second_box_tau_review.md).

No import of nk_box_tau.py. The fields of a sample (its State, and the enclosures at weights x, nk_point.Exact) and the step from a node to the halves of the gaps to its neighbors
(Box.change = nk_point.grow) are nk_box.py's and nk_point.py's, imported as they are on disk; everything that follows from them is formed here from the derivation in the note.

    review_box_tau.py norms LO HI K DIR J M N I OUT.npz [options of the samples] [--weights=1.10,...]   fields of the sample at the node: unit and weighted norms of the 10 fields (slow, 2.6 GB)
    review_box_tau.py tau   NORMS.npz SAMPLE.npz N0,... [--xr=VALUE]                                       my tV and tF at each N0 (a stored sample: its XA, its X' rounding)
    review_box_tau.py join  N N0 FILE,FILE,...                                                             the join's arithmetic with my cosine and the author's, on the samples given
    review_box_tau.py direct [--mutate=...]                                                                the dense small case: V and X'F with H and with H frozen against my tau
    review_box_tau.py selftest                                                                             runs every control of this file and prints the exit code each must give

--mutate=NAME (planted faults, each must exit 1): see FAULTS."""
import json
import os
import subprocess
import sys
import time
from fractions import Fraction
from types import SimpleNamespace

import numpy as np

MINE = ("--mutate=", "--weights=", "--xr=", "--tail=", "--kap=", "--amp=", "--e=", "--use=")
OWN = {}
for v in sys.argv[1:]:
    if v.startswith(MINE): OWN[v[2:].split("=", 1)[0]] = v.split("=", 1)[1]
ARGV = [v for v in sys.argv[1:] if not v.startswith(MINE)]
MUT = OWN.get("mutate")
FAULTS = ("pole", "highN0", "dropdelta", "nocontract", "cosine", "mixed", "x0")
tail_exp = lambda N0: N0 + 1 + (MUT == "highN0")
assert MUT is None or MUT in FAULTS, FAULTS
KEYS = ("Y", "c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1")
U = 2.0 ** -52
up = lambda v: float(v) * (1 + 4 * U)


def pownorm(f, x):
    """my norm of a Fld at weight x: the sum of |coefficient| x^j over every power and every harmonic, both signs of the harmonic, and the remainder"""
    a = np.array([[abs(complex(z)) for z in r] for r in f.rows()]); return float((a.sum(1) * x ** np.arange(len(a))).sum()) * (1 + 1e-10), float(f.e)


def setup(argv):
    """the sample's state, as Box.sample builds it, without X'"""
    sys.argv = [sys.argv[0]] + argv
    import nk_box
    import nk_point
    from flint import arb
    from nk_box import ball, cheb, node
    from nk_fixed import Fld, Z0
    a = [v for v in argv if not v.startswith("--")]; lo, hi, K = Fraction(a[0]), Fraction(a[1]), int(a[2])
    s = nk_box.Box(lo, hi, K, a[3], int(a[4]), int(a[5])); N, i = int(a[6]), int(a[7]); x = node(i, N); p = s.point(x); s.read(p)
    t = cheb(ball(x), s.K); add = lambda C: [[sum((v * c for v, c in zip(q, t)), Z0) for q in zip(*r)] for r in zip(*C)]
    p.defect(add(s.Y), sum((v * c for v, c in zip(s.w, t)), arb(0)), Fld.of([[v.mid() for v in r] for r in add(s.Eh)], p.L), True, 5)
    xs = sorted([float(node(k, N)) for k in range(N)]); g = [-1.0] + [(u + v) / 2 for u, v in zip(xs, xs[1:])] + [1.0]; r = xs.index(float(x)); gap = max(g[r + 1] - xs[r], xs[r] - g[r]) * (1 + 1e-9)
    k2 = np.minimum(2.0, np.arange(s.K) ** 2 * gap); de = float(s.h) * gap; low = max(float(s.a), float(p.e) - de); w1 = float(s.aw @ k2); k = 1 / (1 - w1 / float(p.w)) * (1 + 1e-12)
    st = p.st; st.derivative_fields(); p.exact = nk_point.Exact(st)
    mt = SimpleNamespace(st=st, w0=float(st.w), e0=float(st.e), rf=float(st.rho))
    return s, p, st, mt, dict(de=de, low=low, w1=w1, k=k, k2=k2, N=N, i=i, nk=nk_point, nk_box=nk_box)


def norms_stage(argv, out):
    t0 = time.time(); s, p, st, mt, c = setup(argv); de, low, w1, k, k2 = c["de"], c["low"], c["w1"], c["k"], c["k2"]
    ws = [float(v) for v in OWN.get("weights", "1.05,1.1,1.15,1.2,1.25,1.3,1.35,1.4,1.45").split(",")]; allw = [1.0] + ws; A = {}
    for v in KEYS: F = getattr(st, v); A[v] = (np.array([[abs(complex(z)) for z in r] for r in F.rows()]), float(F.e))
    res = dict(w=np.array(allw), de=de, k=k, e0=mt.e0, w0=mt.w0, rf=mt.rf, J=p.J, N=p.N, i=c["i"], inblock=float(sum(abs(complex(z)) for z in p.inblock())) * (1 + 1e-9))
    for j, q in enumerate(allw):
        n = s.change(p.exact, mt, de, float(s.normY(0.0, q) @ k2), w1, 0.0, q, low); v = p.exact(0.0, q)
        res[f"n{j}"] = np.array([n[v_] for v_ in KEYS]) if n is not None else np.full(len(KEYS), np.nan)
        res[f"d{j}"] = v[2] if v is not None else np.nan
        res[f"m{j}"] = np.array([(a.sum(1) * q ** np.arange(len(a))).sum() * (1 + 1e-10) for a, e in A.values()]) if v is not None else np.full(len(KEYS), np.nan)
        print(f"weight {q}: {'no enclosure' if n is None else 'enlarged norms ' + ' '.join(f'{x:.4g}' for x in res[f'n{j}'])}; remainder of the argument {res[f'd{j}']:.2e} ({time.time() - t0:.0f} s)", flush=True)
    ex1 = p.exact(0.0, 1.0); res["row"] = ex1[1]; res["h"] = float(s.h); res["a"] = float(s.a); res["K"] = s.K; res["mid"] = int(2 * c["i"] == c["N"] - 1)
    if res["mid"]:
        ELL = c["nk_box"].ELL; res["ELL"] = np.array(ELL); t = lambda R: np.array([(R ** m + R ** -m) / 2 for m in range(s.K)]) * (1 + 1e-9); t1 = lambda R: np.where(np.arange(s.K) > 0, t(R) + 1, 0)
        res["yR"] = np.array([float(s.normY() @ t1(R)) for R in ELL]); res["wR"] = np.array([float(s.aw @ t1(R)) for R in ELL]); res["w_node"] = float(p.w)
    np.savez(out, **res); print(f"{out}: {time.time() - t0:.0f} s", flush=True); return 0


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# my tau: what H frozen above N0 changes at real e (derivation in the note, section 2)

def load(path):
    with np.load(path) as v: return {k: v[k] for k in v.files}


def tau(Nz, N0, XA, xr, mut=None, use=None):
    """(tV, tF) for H frozen above N0 >= the window, from the enlarged norms Nz of `norms`. xr = (Xround (2 + Op), Xround times the block's defect): the X' rounding terms, which do not depend on N0.
    Every step is in arb arithmetic and the upper end of the last ball is returned. The steps are those of section 2 of the note, with no first-order step"""
    from flint import arb
    B = lambda v: arb(float(v)); rho, k, w0 = B(Nz["rf"]), B(Nz["k"]), B(Nz["w0"]); b = B(Nz["e0"]) + B(Nz["de"]); t = b / (1 - b); J = int(Nz["J"]); window = int(Nz["N"])
    assert N0 >= window, "the powers of the window keep H"
    n = dict(zip(KEYS, map(B, Nz["n0"]))); q = n["Z1"] * n["W"] / 2 + n["R1"]
    if not q < 0.9: return np.inf, np.inf
    TE = Td = Tw = None; used = []
    for j, x in enumerate(Nz["w"]):
        jj = j
        if mut == "nocontract":
            while jj > 1 and not np.isfinite(Nz[f"n{jj}"]).all(): jj -= 1
        if j == 0 or not np.isfinite(Nz[f"n{jj}"]).all() or (use is not None and not any(abs(x - v) < 1e-9 for v in use)): continue
        u = dict(zip(KEYS, map(B, Nz[f"n{jj}"]))); xx = B(x); r = rho * xx; qx = u["Z1"] * u["W"] / 2 + u["R1"]
        if not qx < 1: continue
        if mut == "x0": xx = B(1.0)
        d0 = (u["Y1"] + u["Z1"] * u["c"] / r) / (1 - qx); arg = lambda src, d: u["Z1"] * (u["W"] * d / 2 + src) + u["R1"] * d; pw = lambda e: xx ** (-int(e))
        te = pw(tail_exp(N0)) * (u["P"] + t * r * u["E"] * (u["P"] + u["E"])); td = pw(tail_exp(N0) - (J + 1)) * (u["Y1"] + arg(u["c"] / r, d0))
        zs = u["Z"] * k / w0; dw = u["Z1"] * zs / (1 - qx); tw = pw(tail_exp(N0)) * arg(zs, dw); used.append((float(x), float(qx.upper()), float(Nz[f"d{j}"])))
        TE = te if TE is None or te < TE else TE; Td = td if Td is None or td < Td else Td; Tw = tw if Tw is None or tw < Tw else Tw
    if TE is None: return np.inf, np.inf
    dE = TE / (1 - q); dc = n["c"] * ((rho * dE / 2).exp() - 1); dW = dc * n["Y"]; dZ = dW / rho; dG = dc * n["Z"] + n["c"] * dZ + dc * dZ
    if mut == "dropdelta": dG = dG / 1e30
    dP = b * rho * n["Z"] * dZ + b * rho * dZ * dZ / 2; dY1 = t * rho * n["Y"] * dE; dZ1 = b * rho * ((1 + t * rho * n["E"]) * dZ + t * rho * dE * (n["Z"] + dZ)); dR1 = t * rho * (dP + 2 * dE)
    d0 = (n["Y1"] + n["Z1"] * n["c"] / rho) / (1 - q); zs = n["Z"] * k / w0; dw0 = n["Z1"] * zs / (1 - q); src = n["c"] / rho
    ed = (Td + dY1 + dZ1 * (n["W"] * d0 / 2 + src) + n["Z1"] * (dW * d0 / 2 + dc / rho) + dR1 * d0) / (1 - q)
    ew = (Tw + dZ1 * (n["W"] * dw0 / 2 + zs) + n["Z1"] * (dW * dw0 / 2 + k * dZ / w0) + dR1 * dw0) / (1 - q)
    kc = rho / 2 * (dG * d0 + n["G"] * ed) + dc * (n["W"] * d0 / 2 + src) + n["c"] * (dW * d0 / 2 + n["W"] * ed / 2 + dc / rho)
    kw_ = rho / 2 * (dG * dw0 + n["G"] * ew) + dc * (n["W"] * dw0 / 2 + zs) + n["c"] * (dW * dw0 / 2 + n["W"] * ew / 2 + k * dZ / w0) + k * dG / w0
    XAb = B(XA); big = lambda a, c: a if a > c else c; tV = XAb * big(kc, kw_) + B(xr[0]); tF = XAb * dG + B(xr[1])
    return float(tV.upper()) * (1 + 1e-15), float(tF.upper()) * (1 + 1e-15), used, (float(TE.upper()), float(Td.upper()), float(Tw.upper()))


def rounding_terms(Nz, tV_stored300):
    """the rounding terms of X' in tV and tF of a stored sample: Xround (2 + Op) and Xround times the block's defect. They do not depend on N0. Xround is the stored tV at N0 = 300 divided by 2 + Op: the
    first part there is below 1e-20 of it (my tau at 300 shows how much), so this is a bound a little above it"""
    from flint import arb
    B = lambda v: arb(float(v)); n = dict(zip(KEYS, map(B, Nz["n0"]))); rho = B(Nz["rf"]); q = n["Z1"] * n["W"] / 2 + n["R1"]; d0 = (n["Y1"] + n["Z1"] * n["c"] / rho) / (1 - q)
    op = n["c"] ** 2 / rho + d0 * (n["c"] * n["W"] + rho * n["G"]) / 2; xr = B(tV_stored300) / (2 + op)
    return float(B(tV_stored300).upper()), float((xr * B(Nz["inblock"])).upper()), float(op.upper())


def tau_stage(argv):
    Nz = load(argv[0]); i = int(Nz["i"]); a = load(argv[1]); b = load(argv[2]); xr = rounding_terms(Nz, b["tV"]); out = {}; ok = True; use = [float(v) for v in OWN["use"].split(",")] if "use" in OWN else None
    for lab, uu in (("my weights", None), ("the author's weights", use)):
        if lab != "my weights" and uu is None: continue
        for N0 in (210, 300) + (tuple(int(v) for v in OWN.get("tail", "").split(",") if v) if uu is None else ()):
            r = tau(Nz, N0, float(a["XA"]), xr[:2], MUT, uu); out[lab, N0] = r
            print(f"sample {i}, {lab}, N0 {N0}: my tV {r[0]:.6e}, tF {r[1]:.6e} (weights {[x for x, _, _ in r[2]]}); ", end="")
            if N0 in (210, 300): s = a if N0 == 210 else b; print(f"stored tV {float(s['tV']):.6e}, tF {float(s['tF']):.6e}; mine/stored {r[0] / float(s['tV']):.4f}, {r[1] / float(s['tF']):.3e}", end="")
            print(f"; TE, Td, Tw = {r[3][0]:.2e}, {r[3][1]:.2e}, {r[3][2]:.2e}", flush=True)
    ref = "the author's weights" if use else "my weights"
    bad = [(x, qx) for x, qx, dj in out["my weights", 300][2] if not (qx < 1 and np.isfinite(dj))]
    if bad: print("a weight is used where E's equation does not contract or has no enclosure (x, q, remainder):", bad); ok = False
    for N0, s in ((210, a), (300, b)):
        for mine, st, what in ((out[ref, N0][0], float(s["tV"]), "tV"), (out[ref, N0][1], float(s["tF"]), "tF")):
            if not 0.05 < mine / st < 50: print(f"my {what} at N0 {N0} (with {ref}) is {mine / st:.3g} times the stored one: more than 20 times apart"); ok = False
    f210, f300 = out["my weights", 210][1] - xr[1], out["my weights", 300][1] - xr[1]; xmax = max(x for x, _, _ in out["my weights", 300][2] if np.isfinite(_) or True); rate = (f300 / f210) if f210 > 0 and f300 > 0 else 0.0
    print(f"tF without the X' rounding term (my weights): {f210:.3e} at 210, {f300:.3e} at 300: falls by {rate:.3e}; the largest weight {xmax} gives {xmax ** -90.0:.3e} (a weight x gives x^-90)")
    if not (f210 > 0 and f300 <= 1e3 * xmax ** -90.0 * f210): print("it does not fall like the weight's power"); ok = False
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# my join: the closing arithmetic of section 7 of A_all.md for the samples given, and Lemma 2

def step(most, tau_, B, ELL, N, how):
    """the best bound of sup |f| on the box from the bound `most` of |f + change| at the N nodes, `tau_` the change from H frozen, and B on the ellipses. how: 'author' cos(pi d/2N) - d N 2^-30;
    'markov' my cosine, cos(pi d/2N) - d^2 2^-31 (a node moved by 2^-31 changes a polynomial of degree d by at most d^2 2^-31 times its maximum, Markov); 'lebesgue' the interpolant at the N nodes:
    sup <= L (most) + (1 + L) eps_{N-1} with L = 1 + 2 ln(N)/pi, the Lebesgue constant of the zeros of T_N"""
    best = (np.inf, 0, 0, 0, 0)
    for R, b in zip(ELL, B):
        if not np.isfinite(b): continue
        if how == "lebesgue":
            L = 1 + 2 * np.log(N) / np.pi; d = N - 1; eps = 2 * b * R ** -float(d) / (R - 1); val = L * (most + tau_) + (1 + L) * eps + tau_
            if val < best[0]: best = (val, R, d, eps, L)
            continue
        for d in range(1, N):
            eps = 2 * b * R ** -float(d) / (R - 1); cos = np.cos(np.pi * d / (2 * N)) - (d * N * 2.0 ** -30 if how == "author" else d * d * 2.0 ** -31)
            if MUT == "cosine": cos = np.cos(np.pi * d / (2 * N)) + 0.3
            if cos > 0:
                val = (most + tau_ + eps) / cos + eps + tau_
                if val < best[0]: best = (val, R, d, eps, 1 / cos)
    return best


def join_stage(argv):
    from fractions import Fraction
    folder, N = argv[0], int(argv[1]); idx = [int(v) for v in argv[2].split(",")]; f = {i: load(f"{folder}/s{N}_{i}.npz") for i in idx}; mid = (N - 1) // 2
    assert mid in f and "B" in f[mid], "the middle sample holds B"; B = f[mid]["B"]; ELL = [float(v) for v in OWN.get("ell", "3,5,8,12,16,20,25,30,35").split(",")]; assert len(ELL) == len(B)
    if MUT == "mixed": f[idx[0]]["freeze"] = np.array(210.0)
    fr = {float(v["freeze"]) for v in f.values() if "freeze" in v}; mx = lambda k: max(float(v[k]) for v in f.values())
    print(f"{len(f)} samples of {N} ({','.join(map(str, idx))}); frozen above {sorted(fr) or 'the window'}")
    if len(fr) > 1: print("the samples were made with different powers: the join of nk_box.py does not check it"); return 1
    print("the factor of the step from the nodes to the box against the supremum of the ratio (linear programs):"); 
    if ez_check(N, mut=MUT): print("the factor 1/cos is below the true supremum of the ratio: the join's step is wrong"); return 1
    own, tV, tF, Rn = mx("own"), mx("tV"), mx("tF"), mx("R"); res = {}
    for how in ("author", "markov", "lebesgue"):
        nz = step(own, tV, B[:, 0], ELL, N, how); nr = step(Rn, tF, B[:, 1], ELL, N, how); Z = max(nz[0], mx("high"), mx("wide")) * (1 + 1e-9); R = nr[0] * (1 + 1e-9); res[how] = (Z, R, nz, nr)
        print(f"{how:9s}: near columns at the nodes {own:.4f} + tau {tV:.4f}: box {nz[0]:.4f} (ellipse {nz[1]:.0f}, degree {nz[2]}, eps {nz[3]:.1e}, factor {nz[4]:.3f}); X'F at the nodes {Rn:.2e} + {tF:.1e}: box {nr[0]:.2e} (ellipse {nr[1]:.0f}, degree {nr[2]}, eps {nr[3]:.1e}, factor {nr[4]:.3f}); Z {Z:.4f}, R {R:.3e}")
    if "opt" in OWN or True:
        a = [v for v in argv[3:] if not v.startswith("--")]
        import nk_box
        s = nk_box.Box(Fraction(0), Fraction(1, 10000), 9, folder, 90, 41); p = s.point(Fraction(0))
        closes = {}
        for how, (Z, R, nz, nr) in res.items():
            r = 2 * R / max(1e-3, 1 - Z); C = max(p.curvature(r, float(v["XA"]), dict(zip(KEYS, map(float, v["n"]))), float(v["w0"]), float(v["e"]))[0] for v in f.values())
            left = R + (Z - 1) * r + C * r * r / 2; ok = left < 0 and Z + C * r < 1
            closes[how] = ok; print(f"{how:9s}: C {C:.3e}, r {r:.3e}; (1 - Z)^2 {(1 - Z) ** 2:.3e} against 2 C R {2 * C * R:.3e}; R + (Z - 1) r + C r^2/2 = {left:.3e}, Z + C r = {Z + C * r:.4f}: {'CLOSES' if ok else 'DOES NOT CLOSE'}")
    return 0 if closes["author"] else 1


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# the direct test: a small dense model of the equations of section 6 of A_all.md in float64 (powers u^j scaled by rho, harmonics on a grid of G angles, products pointwise in the angle), with H and with H
# frozen above N0, and the change of F and of the columns of K = A_e(G I d + c dZ) against my tau chain with the norms of the model itself

class Dense:
    def __init__(s, N, G, rho, e, w, Y):
        s.N, s.G, s.rho, s.e, s.w = N, G, rho, e, w; s.e1 = e / (1 - e); s.Y = Y; s.mu = np.fft.fftfreq(G, 1.0 / G); j = np.arange(N + 1)[:, None]; s.jj = j
        s.Hv = 1 / (1 + s.e1 * (2 * np.arange(N + 1) + 2)); s.Ae = (1 + e * (2 * j + 1)) / (2 * j + 1 + 1j * s.mu[None] * w); s.Bf = 2 * (j + 1) / ((2 * j + 2 + 1j * s.mu[None] * w) * rho)
    def frozen(s, N0, zero=False):
        if N0 is None: return s.Hv
        if zero: return np.where(np.arange(s.N + 1) <= N0, s.Hv, 0.0)
        return s.Hv[np.minimum(np.arange(s.N + 1), N0)]
    def mul(s, f, g):
        out = np.empty_like(f)
        for n in range(s.N + 1): out[n] = np.einsum("mg,mg->g", f[:n + 1], g[n::-1])
        return out
    def sh(s, f): out = np.zeros_like(f); out[1:] = f[:-1]; return out
    def I(s, f): out = np.zeros_like(f); out[1:] = f[:-1] * (s.rho / 2 / np.arange(1, s.N + 1))[:, None]; return out
    def fou(s, f, fac): return np.fft.ifft(np.fft.fft(f, axis=1) * fac, axis=1)
    def B(s, W): out = np.zeros_like(W); out[:-1] = s.fou(W[1:], s.Bf[:-1]); return out
    def A(s, f): return s.fou(f, s.Ae)
    def exp(s, S):
        c = np.zeros_like(S); c[0] = 1
        for n in range(1, s.N + 1): c[n] = np.einsum("mg,mg->g", (np.arange(1, n + 1)[:, None] * S[1:n + 1]), c[n - 1::-1][:n]) / n
        return c
    def fields(s, Hv):
        Y = s.Y; E = 0.5 * s.mul(Y, Y); z = None
        for it in range(200):
            c = s.exp(s.I(E)); W = s.mul(c, Y); Z = s.B(W); P = 0.5 * (s.mul(Y, Y) + s.e * s.rho * s.sh(s.mul(Z, Z))); new = Hv[:, None] * (P + s.e1 * s.rho * s.sh(s.mul(E, P - E)))
            if np.abs(new - E).max() < 1e-17: E = new; break
            E = new
        c = s.exp(s.I(E)); W = s.mul(c, Y); Z = s.B(W); P = 0.5 * (s.mul(Y, Y) + s.e * s.rho * s.sh(s.mul(Z, Z))); Gf = s.mul(c, Z)
        Y1 = Y + s.e1 * s.rho * s.sh(s.mul(E, Y)); Z1 = s.e * s.rho * s.sh(Z + s.e1 * s.rho * s.sh(s.mul(E, Z))); R1 = s.e1 * s.rho * s.sh(P - 2 * E)
        return dict(Y=Y, c=c, W=W, Z=Z, G=Gf, E=E, P=P, Y1=Y1, Z1=Z1, R1=R1, Hv=Hv)
    def column(s, f, h, omega):
        """K h for the column h (an array of the grid) or for omega: A_e(G I d + c dZ) (+ the gain of A_e's omega for omega)"""
        d = np.zeros_like(h); Hv = f["Hv"][:, None]
        for it in range(200):
            dZ = s.B(s.mul(f["W"], s.I(d))) + (s.B(s.mul(f["c"], h)) if not omega else -1j * s.mu[None] / (2 * s.jj + 2 + 1j * s.mu[None] * s.w) * f["Z"])
            new = Hv * ((s.mul(f["Y1"], h) if not omega else 0) + s.mul(f["Z1"], dZ) + s.mul(f["R1"], d))
            if np.abs(new - d).max() < 1e-18 * max(1.0, np.abs(new).max()): d = new; break
            d = new
        dZ = s.B(s.mul(f["W"], s.I(d))) + (s.B(s.mul(f["c"], h)) if not omega else -1j * s.mu[None] / (2 * s.jj + 2 + 1j * s.mu[None] * s.w) * f["Z"]); K = s.A(s.mul(f["G"], s.I(d)) + s.mul(f["c"], dZ))
        if omega: K = K + s.fou(s.A(f["G"]), -1j * s.mu[None] / (2 * s.jj + 1 + 1j * s.mu[None] * s.w))
        return K, d
    def Fval(s, f): return s.Y - s.A(f["G"])


def nrm(f, x=1.0):
    """sum over powers and harmonics of |coefficient| x^j (the model's weighted norm)"""
    G = f.shape[1]; return float((np.abs(np.fft.fft(f, axis=1) / G).sum(1) * x ** np.arange(f.shape[0])).sum())


def tau_dense(fs, ws, N0, rho, e, w, k=1.0):
    """my tau chain on the norms of the dense fields: fs = (true fields, frozen fields at N0), the larger of each norm; the same formulas as tau()"""
    n = {v: max(nrm(f[v]) for f in fs) for v in KEYS}; b = e; t = e / (1 - e); q = n["Z1"] * n["W"] / 2 + n["R1"]; J = 15; TE = Td = Tw = np.inf; used = []
    for x in ws:
        u = {v: max(nrm(f[v], x) for f in fs) for v in KEYS}; r = rho * x; qx = u["Z1"] * u["W"] / 2 + u["R1"]
        if not qx < 1: continue
        d0 = (u["Y1"] + u["Z1"] * u["c"] / r) / (1 - qx); arg = lambda src, d: u["Z1"] * (u["W"] * d / 2 + src) + u["R1"] * d
        TE = min(TE, x ** -float(tail_exp(N0)) * (u["P"] + t * r * u["E"] * (u["P"] + u["E"]))); Td = min(Td, x ** -float(tail_exp(N0) - (J + 1)) * (u["Y1"] + arg(u["c"] / r, d0))); zs = u["Z"] * k / w; Tw = min(Tw, x ** -float(tail_exp(N0)) * arg(zs, u["Z1"] * zs / (1 - qx))); used.append(x)
    dE = TE / (1 - q); dc = n["c"] * np.expm1(rho * dE / 2); dW = dc * n["Y"]; dZ = dW / rho; dG = dc * n["Z"] + n["c"] * dZ + dc * dZ
    dP = b * rho * n["Z"] * dZ + b * rho * dZ ** 2 / 2; dY1 = t * rho * n["Y"] * dE; dZ1 = b * rho * ((1 + t * rho * n["E"]) * dZ + t * rho * dE * (n["Z"] + dZ)); dR1 = t * rho * (dP + 2 * dE)
    d0 = (n["Y1"] + n["Z1"] * n["c"] / rho) / (1 - q); zs = n["Z"] * k / w; dw0 = n["Z1"] * zs / (1 - q); src = n["c"] / rho
    ed = (Td + dY1 + dZ1 * (n["W"] * d0 / 2 + src) + n["Z1"] * (dW * d0 / 2 + dc / rho) + dR1 * d0) / (1 - q); ew = (Tw + dZ1 * (n["W"] * dw0 / 2 + zs) + n["Z1"] * (dW * dw0 / 2 + k * dZ / w) + dR1 * dw0) / (1 - q)
    kc = rho / 2 * (dG * d0 + n["G"] * ed) + dc * (n["W"] * d0 / 2 + src) + n["c"] * (dW * d0 / 2 + n["W"] * ed / 2 + dc / rho)
    kw_ = rho / 2 * (dG * dw0 + n["G"] * ew) + dc * (n["W"] * dw0 / 2 + zs) + n["c"] * (dW * dw0 / 2 + n["W"] * ew / 2 + k * dZ / w) + k * dG / w
    return dict(kc=kc, kw=kw_, dG=dG, dE=dE, used=used, TE=TE, q=q, dc=dc, dW=dW, dZ=dZ, dP=dP, dY1=dY1, dZ1=dZ1, dR1=dR1, ed=ed, ew=ew)


def direct_stage(argv):
    N, G, J, M, rho, kap = 100, 96, 15, 9, 1 / 36, float(OWN.get("kap", 1.3)); rng = np.random.default_rng(7); w = 4.2; ok = True; out = []
    Jc = 85; th = 2 * np.pi * np.arange(G) / G; Y = np.zeros((N + 1, G), complex); a0 = float(OWN.get("amp", 1.0))
    for j in range(Jc + 1):
        for m in range(1, M + 1, 2):
            v = a0 * kap ** -j * (rng.normal() + 1j * rng.normal()) / (1 + m) / 4; Y[j] += v * np.exp(1j * m * th) + np.conj(v) * np.exp(-1j * m * th)
    cols = [(j, m) for j in range(0, J + 2) for m in range(1, M + 1, 2)]; ws = [1.02, 1.05, 1.1, 1.15, 1.2, 1.25, 1.27, 1.29, 1.31, 1.35]
    for e in [float(v) for v in OWN.get("e", "0.0005,0.002,0.008").split(",")]:
        D = Dense(N, G, rho, e, w, Y); f0 = D.fields(D.frozen(None)); XA = 1 + e
        for N0, zero in [(v, False) for v in (60, 68, 76, 84)] + [(v, True) for v in (60, 68, 76, 84)]:
            f1 = D.fields(D.frozen(N0, zero)); T = tau_dense((f0, f1), ws, N0, rho, e, w)
            fn = lambda a: np.abs(np.fft.fft(a, axis=1) / G).sum(); dF = fn(D.A(f1["G"]) - D.A(f0["G"])); act = 0.0; actd = 0.0
            for (j, m) in cols:
                h = np.zeros_like(Y); h[j] = np.exp(1j * m * th); K1, d1 = D.column(f1, h, False); K0, d0 = D.column(f0, h, False); act = max(act, fn(K1 - K0)); actd = max(actd, fn(d1 - d0))
            h0 = np.zeros_like(Y); K1, d1 = D.column(f1, h0, True); K0, d0 = D.column(f0, h0, True); actw = fn(K1 - K0); actdw = fn(d1 - d0)
            stage = dict(dE=fn(f1["E"] - f0["E"]), dc=fn(f1["c"] - f0["c"]), dW=fn(f1["W"] - f0["W"]), dZ=fn(f1["Z"] - f0["Z"]), dG=fn(f1["G"] - f0["G"]), dP=fn(f1["P"] - f0["P"]), dY1=fn(f1["Y1"] - f0["Y1"]), dZ1=fn(f1["Z1"] - f0["Z1"]), dR1=fn(f1["R1"] - f0["R1"]), ed=actd, ew=actdw)
            bad = [k_ for k_, v_ in stage.items() if v_ > T[k_]]
            if bad: print("  a stage is above its bound:", {k_: (stage[k_], T[k_]) for k_ in bad}); ok = False
            bound, boundw, boundF = XA * T["kc"], XA * T["kw"], XA * T["dG"]; good = act <= bound and actw <= boundw and dF <= boundF
            ok &= good; out.append((e, N0 + 1000 * zero, act, bound, actw, boundw, dF, boundF))
            print(f"e {e:.4f} N0 {N0}{' (H = 0 above N0)' if zero else ''}: change of the columns {act:.3e} (bound {bound:.3e}, x{bound / act if act else np.inf:.2g}), of omega's {actw:.3e} ({boundw:.3e}), of F {dF:.3e} ({boundF:.3e}); weights {T['used'][-1] if T['used'] else None}; {'ok' if good else 'VIOLATED'}", flush=True)
    for e in sorted({v[0] for v in out}):
        r = [v for v in out if v[0] == e and v[1] < 1000]; print(f"e {e}: change of the columns falls by {r[0][2] / r[-1][2]:.3g} from N0 {r[0][1]} to {r[-1][1]}, the bound by {r[0][3] / r[-1][3]:.3g}; F: {r[0][6] / r[-1][6]:.3g} against {r[0][7] / r[-1][7]:.3g}")
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# the bound B on the ellipses: my own form of |H| <= (1 + |e|)/(1 - (2 N0 + 1) max(0, -Re e)) and of the change of H on the window's rows and beyond (A_all.md section 7)

def ell_stage(argv, out):
    """the unit norms of the middle sample's fields (not enlarged), its rows and remainder, and what the ellipses need of Y and omega"""
    s, p, st, mt, c = setup(argv); ex = p.exact(0.0, 1.0); nk_box = c["nk_box"]; ELL = nk_box.ELL
    t = lambda R: np.array([(R ** m + R ** -m) / 2 for m in range(s.K)]) * (1 + 1e-9); t1 = lambda R: np.where(np.arange(s.K) > 0, t(R) + 1, 0)
    res = dict(n=np.array([ex[0][v] for v in KEYS]), row=ex[1], d=ex[2], ELL=np.array(ELL), yR=np.array([float(s.normY() @ t1(R)) for R in ELL]), wR=np.array([float(s.aw @ t1(R)) for R in ELL]),
               h=float(s.h), e0=mt.e0, w0=mt.w0, rf=mt.rf, N=p.N, K=s.K, nXt=np.array([float(v) for v in []]))
    np.savez(out, **res); print(f"{out}: row {len(ex[1])} powers, remainder {ex[2]:.2e}", flush=True); return 0


def ell_terms(E, N0, iR, extra_R=None, mut=None):
    """(the multiplier of X' in the bound of the columns: 2 + A max(Op, ...) in the author's form; the multiplier of X'F) for the ellipse of ELL[iR] (or R = extra_R) with H frozen above N0"""
    from nk_point import grow
    R = float(E["ELL"][iR]) if extra_R is None else extra_R; al = (R + 1 / R) / 2; h = float(E["h"]) * (1 + 1e-12); e, rf, w = float(E["e0"]), float(E["rf"]), float(E["w0"]); low = e - h * al; high = e + h * al
    last = 1 + min(low, 0) * (2 * N0 + 1) if mut != "pole" else 1.0
    if last <= 0.05 or high > 0.2: return None
    gH = (1 + high) / last; w1 = float(E["wR"][iR]) if extra_R is None else float(E["wR"][-1]); y1 = float(E["yR"][iR]) if extra_R is None else float(E["yR"][-1]); de = h * al; row = E["row"]; m = 2 * np.arange(len(row)) + 2.0
    eta = m * de / ((1 - e) * (1 + low * (m - 1))); dE = (eta * row).sum() * (1 + 1e-9) + (1 + gH) * float(E["d"]); n = dict(zip(KEYS, map(float, E["n"]))); k = 1 / (1 - w1 / w)
    g = grow(n, rf, e, de, y1, k, dE, gH)
    if g is None: return None
    q = gH * (k * g["Z1"] * g["W"] / 2 + g["R1"])
    if q >= 1: return None
    d0 = gH * (g["Y1"] + g["Z1"] * g["c"] * k / rf) / (1 - q); back = (g["c"] * g["W"] * k + rf * g["G"]) / 2; op = g["c"] ** 2 * k / rf + d0 * back; opz = g["c"] + gH * g["Z1"] / (1 - q) * back; A = k * (1 + high)
    return 2 + A * max(op, (opz * g["Z"] + g["G"]) * k / w), g["Y"] + A * g["G"], gH, last


def ellipse_stage(argv, mut=None):
    E = load(argv[0]); stored = {int(v.split("=")[0]): load(v.split("=")[1]) for v in argv[1:] if "=" in v and not v.startswith("--")}; ok = True; ELL = [float(v) for v in E["ELL"]]
    print("ellipse: pole at e = -1/(2 N0 + 1): N0 210 at %.3e, N0 300 at %.3e; the ellipse's left end e - h (R + 1/R)/2" % (-1 / 421, -1 / 601))
    rows = {}
    for N0 in (210, 300):
        rows[N0] = [ell_terms(E, N0, i, None, mut) for i in range(len(ELL))]
    for i, R in enumerate(ELL):
        a, b = rows[210][i], rows[300][i]; st210, st300 = stored[210]["B"][i], stored[300]["B"][i]; line = f"R {R:4.0f}: left end {float(E['e0']) - float(E['h']) * (R + 1 / R) / 2:+.3e}; "
        if a is None: line += "N0 210: refused; "
        if b is None: line += "N0 300: refused; "
        if a and b:
            XO = (st210[0] - 1) / a[0]; XO1 = st210[1] / a[1]; pred0, pred1 = 1 + XO * b[0], XO1 * b[1]; line += f"N0 210 -> 300: columns {pred0:.4e} against stored {st300[0]:.4e} (x{pred0 / st300[0]:.4f}); X'F {pred1:.4e} against {st300[1]:.4e} (x{pred1 / st300[1]:.4f}); |H| bound {a[2]:.4f} -> {b[2]:.4f}"
            if not (0.99 < pred0 / st300[0] < 1.01 and 0.99 < pred1 / st300[1] < 1.01) and np.isfinite(st300).all(): ok = False; line += "  DIFFERENT"
        if (a is None) != (not np.isfinite(st210[0])) or (b is None) != (not np.isfinite(st300[0])): ok = False; line += "  REFUSAL DIFFERS FROM THE STORED"
        print(line)
    for i, R in enumerate(ELL):
        al = (R + 1 / R) / 2; h = float(E["h"]); e = float(E["e0"]); low = e - h * al; de = h * al; t = rows[300][i]
        if t is None: continue
        eta = (2 * 300 + 2) * de / ((1 - e) * (1 + low * (2 * 300 + 1)))
        if not eta <= 1 + t[2]: print(f"R {R}: eta at the power 300 is {eta:.3f}, above 1 + g_H = {1 + t[2]:.3f}"); ok = False
    print("the change of H on the powers 211 to 300 (eta at m = 602) is below 1 + g_H on every ellipse that is not refused" if ok else "eta above 1 + g_H")
    far = ell_terms(E, 300, 0, extra_R=70.0, mut=mut); print("the ellipse R = 70 reaches past the pole of N0 = 300 (left end %.3e < %.3e): %s" % (float(E["e0"]) - float(E["h"]) * (70 + 1 / 70) / 2, -1 / 601, "refused" if far is None else "NOT refused"))
    if far is not None: ok = False
    return 0 if ok else 1


# the exponent of the weight: a part above a power N0 of a series is at most x^-(N0+1) times its norm at weight x, with equality for a single term at N0 + 1
def tail_unit(N0, used, x=1.3):
    f = np.zeros(400); f[N0 + 1] = 1.0; tail = f[N0 + 1:].sum(); wn = (f * x ** np.arange(400)).sum(); rng = np.random.default_rng(3); g = rng.random(400) * x ** -np.arange(400)
    return tail <= x ** -(used + 1.0) * wn * (1 + 1e-12) and g[N0 + 1:].sum() <= x ** -(used + 1.0) * (g * x ** np.arange(400)).sum() * (1 + 1e-12)


# the factor of the step from the nodes to the box, tested against the supremum of the ratio over the polynomials of degree d (a linear program per point): 1/cos(pi d/2N) must be above it
def ez_check(N=27, ds=(8, 14, 20, 24), mut=None):
    from scipy.optimize import linprog
    nodes = np.cos(np.pi * (2 * np.arange(N) + 1) / (2 * N)); ok = True
    for d in ds:
        V = np.polynomial.chebyshev.chebvander(nodes, d); best = 0.0
        for t in np.cos(np.linspace(0, np.pi, 400))[::4]:
            row = np.polynomial.chebyshev.chebvander(np.array([t]), d)[0]; r = linprog(-row, A_ub=np.vstack([V, -V]), b_ub=np.ones(2 * N), bounds=[(None, None)] * (d + 1), method="highs")
            if r.status == 0: best = max(best, -r.fun)
        cos = np.cos(np.pi * d / (2 * N)) - d * N * 2.0 ** -30
        if mut == "cosine": cos = np.cos(np.pi * d / (2 * N)) + 0.45
        print(f"degree {d}: the largest ratio of the maximum on [-1, 1] to the maximum at the {N} nodes (LP over 100 points) {best:.4f}; 1/cos used {1 / cos:.4f}: {'ok' if best <= 1 / cos else 'ABOVE'}"); ok &= best <= 1 / cos
    return 0 if ok else 1


# every control of this file, run as a process with the exit code it must give: selftest NORMS13 NORMS0 ELL13 DIR210 DIR300 (directories with the stored samples of both powers)
def selftest(argv):
    n13, n0, ell, d210, d300 = argv[:5]; me = os.path.abspath(__file__); opt = ["--rho=1/36", "--Jc=130", "--Mc=121", "--M2=161", "--dN=80", "--dL=130", "--xsum=small", "--ell=3,5,8,12,16,20,25,30,35", "--tol=1e-14", "--errv=weighted"]
    runs = [(["exponent"], 0), (["exponent", "--mutate=highN0"], 1), (["ez"], 0), (["ez", "--mutate=cosine"], 1),
            (["tau", n13, f"{d210}/s27_13.npz", f"{d300}/s27_13.npz", "--use=1.3,1.2,1.1"], 0), (["tau", n13, f"{d210}/s27_13.npz", f"{d300}/s27_13.npz", "--use=1.3,1.2,1.1", "--mutate=dropdelta"], 1),
            (["tau", n13, f"{d210}/s27_13.npz", f"{d300}/s27_13.npz", "--use=1.3,1.2,1.1,1.4,1.45", "--mutate=nocontract"], 1), (["tau", n13, f"{d210}/s27_13.npz", f"{d300}/s27_13.npz", "--use=1.3,1.2,1.1", "--mutate=x0"], 1),
            (["ellipse", ell, f"210={d210}/s27_13.npz", f"300={d300}/s27_13.npz"], 0), (["ellipse", ell, f"210={d210}/s27_13.npz", f"300={d300}/s27_13.npz", "--mutate=pole"], 1),
            (["join", d300, "27", "0,1,2,6,13,23,26"] + opt, 0), (["join", d210, "27", "0,1,2,6,13,23,26"] + opt, 1), (["join", d300, "27", "0,1,2,6,13,23,26", "--mutate=mixed"] + opt, 1), (["direct", "--e=0.0005"], 0)]
    bad = 0
    for args, want in runs:
        r = subprocess.run([sys.executable, me] + args, capture_output=True, text=True); got = r.returncode; ok = got == want; bad += not ok
        print(f"{'ok ' if ok else 'BAD'} exit {got} (must be {want}): {' '.join(os.path.basename(a) if os.sep in a else a for a in args[:1] + [a for a in args[1:] if a.startswith('--mutate')])}", flush=True)
        if not ok: print(r.stdout[-600:], r.stderr[-600:])
    return 1 if bad else 0


if __name__ == "__main__":
    if ARGV and ARGV[0] == "norms": sys.exit(norms_stage(ARGV[1:], [v for v in ARGV[1:] if not v.startswith("--")][8]))
    elif ARGV and ARGV[0] == "ellnorms": sys.exit(ell_stage(ARGV[1:], [v for v in ARGV[1:] if not v.startswith("--")][8]))
    elif ARGV and ARGV[0] == "ellipse": sys.exit(ellipse_stage(ARGV[1:], MUT))
    elif ARGV and ARGV[0] == "tau": sys.exit(tau_stage(ARGV[1:]))
    elif ARGV and ARGV[0] == "join": sys.argv = [sys.argv[0]] + [v for v in sys.argv[1:] if not v.startswith(MINE)]; sys.exit(join_stage(ARGV[1:]))
    elif ARGV and ARGV[0] == "direct": sys.exit(direct_stage(ARGV[1:]))
    elif ARGV and ARGV[0] == "ez": sys.exit(ez_check(mut=MUT))
    elif ARGV and ARGV[0] == "exponent": sys.exit(0 if all(tail_unit(n0, tail_exp(n0) - 1) for n0 in (60, 210, 300)) else 1)
    elif ARGV and ARGV[0] == "selftest": sys.exit(selftest(ARGV[1:]))
    else: sys.exit(__doc__)
