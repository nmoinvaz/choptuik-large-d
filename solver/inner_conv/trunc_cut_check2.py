#!/usr/bin/env python3
"""trunc_cut_check2.py: the bounds and fields of nk_point.py --cut=M against sums and columns formed here by plain convolution (#361, proof/A_all_truncation_review2.md).

trunc_cut_check.py compares the matrices' columns with central differences. It does not see State's W and G, Norms, `high`, `wide` or the remainders (the seven faulty copies of
trunc_review_faults.py that it passed). This check forms, with its own code (class Ref: 2-D convolutions of the arrays [power, harmonic], every product cut at |mu| <= M + 1, no import from
conv.py, trunc_*.py or nk_*.py except the program under test), the exact M-system and its derivative, and compares.

Part A (the center of nk_point.py --cut=CUT at the block J, MB; default CUT 11, J 24, MB 3, M2 7, so that the columns of harmonic 9 and 11 are beyond the box and `wide` is computed):
  A1 the fields c, E, W, Z, G of State and its residual against mine (relative 1e-9 of the field's largest entry), and the matrices' entries V against the columns of my K'(Y);
  A2 every column of 1 - X'F' (X' the program's inverse, F' mine), summed over every row and power up to Jc, is at most the bound the program prints for it (z), and the column of w at most zw;
  A3 the columns of powers J + 2 ... J + 8 are at most `high`; A4 the columns of harmonic M2 + 2 ... 2 CUT + 3 are at most `wide` (the ones of harmonic <= CUT are needed, those above are shown);
  A5 Norms: the sums of c, Y, Z, E at the weights (sigma, x) = (0, 1), (0.3, 1), (0, 1.3) against mine, and Lemma D: for every unit column d of delta E, |Pi(Y dc)| and |Pi(Z dc)| at most (rho x / 2) n[W], n[G]
     (dc = my propagated delta c, norms with the weights);
  A6 remainders: those of E, W, G are what their operands give (products cut by Pi add nothing: e(W) <= e(c)|Y| + e(Y)|c| + 1e-24); A7 the center's residual R is at least half mine.
Part B (planted, CUT 1, tiny): the Picard solution of c for an E whose exponential is known in closed form; the fields at planted Y; and Lemma D at a Y where the propagator is needed (the
true |Pi(Y dc)| and |Pi(Z dc)| exceed |c||Y|, |c||Z|, so n[W], n[G] without the propagator would be too small).
    trunc_cut_check2.py START_M11.npz [--cut=11 --J=24 --MB=3 --M2=7 --Jc=44 --dN=40 --d1=6 --dm=6] [--mutate=NAME]      exit 1 when a comparison fails; START: conv.py zero first 46 0.0402 5,7,9,11 --out=START_M11.npz
    --part=A|B runs one part;  --mutate= (the check's own controls, each must exit 1): refc (my c with 1/k for 1/(2k)), refpi (my cut one harmonic low), bounds (the program's z, high, wide times 1e-3),
    nopropref (Lemma D compared with n[W] without the propagator), plantedtruth (Part B's closed form with a wrong ratio)"""
import os
import sys
from fractions import Fraction

import numpy as np
from scipy.signal import convolve2d

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
args = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); MUT = kw.get("mutate"); PART = kw.get("part")
CUT = int(kw.get("cut", 1 if PART == "B" else 11)); J = int(kw.get("J", 24)); MB = int(kw.get("MB", 3)); M2 = int(kw.get("M2", 7)); RHO = Fraction("41/1024"); rho = float(RHO)
FAILS = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""), flush=True)
    if not ok: FAILS.append(name)


class Ref:
    """the M-system at D = infinity, again: arrays a[j, mu + H] of the coefficients scaled by rho^j, a product is a 2-D convolution cut to the powers < n and the harmonics |mu| <= CUT + 1"""
    def __init__(s, n, cut, rho, w, H=None):
        s.n, s.cut, s.rho, s.w, s.H = n, cut, rho, w, H or 2 * cut + 4; s.mu = np.arange(-s.H, s.H + 1); s.keep = np.abs(s.mu) <= cut + (0 if MUT == "refpi" else 1); s.j = np.arange(n)[:, None]
    def pi(s, a): return a * s.keep[None]
    def mul(s, a, b): return s.pi(convolve2d(a, b)[:s.n, s.H:3 * s.H + 1])
    def toep(s, f):
        H = s.H; i = np.arange(2 * H + 1)[:, None] - np.arange(2 * H + 1)[None] + H; ok = (i >= 0) & (i <= 2 * H); return np.where(ok[None], f[:, np.clip(i, 0, 2 * H)], 0)
    def fields(s, Y):
        E = 0.5 * s.mul(Y, Y); TE = s.toep(E); c = np.zeros_like(E); c[0, s.H] = 1; kind = 1.0 if MUT == "refc" else 2.0
        for k in range(1, s.n): c[k] = s.pi(np.einsum("lrs,ls->r", TE[:k][::-1], c[:k])[None])[0] * s.rho / (kind * k)
        W = s.mul(c, Y); Z = s.B(W); Phi = s.mul(c, Z); return dict(Y=Y, E=E, TE=TE, c=c, Tc=s.toep(c), W=W, Z=Z, Phi=Phi, G=Phi)
    def B(s, W, w=None):
        w = s.w if w is None else w; Z = np.zeros_like(W); j = np.arange(s.n - 1)[:, None]; Z[:-1] = 2 * (j + 1) / (s.rho * (2 * j + 2 + 1j * s.mu[None] * w)) * W[1:]; return Z
    def A(s, f): return f / (2 * s.j + 1 + 1j * s.mu[None] * s.w)
    def dc(s, F, dE):
        d = np.zeros_like(dE)
        for k in range(1, s.n): d[k] = s.pi((np.einsum("lrs,ls->r", F["TE"][:k][::-1], d[:k]) + np.einsum("lrs,ls->r", F["Tc"][:k], dE[:k][::-1]))[None])[0] * s.rho / (2 * k)
        return d
    def tangent(s, F, e):
        """A delta Phi for the column e of Y; delta c with it"""
        dE = s.mul(F["Y"], e); dc = s.dc(F, dE); dW = s.mul(dc, F["Y"]) + s.mul(F["c"], e); dZ = s.B(dW); return s.A(s.mul(dc, F["Z"]) + s.mul(F["c"], dZ)), dc
    def omega(s, F):
        j = np.arange(s.n - 1)[:, None]; dB = np.zeros_like(F["Y"]); dB[:-1] = -2 * (j + 1) * 1j * s.mu[None] / (s.rho * (2 * j + 2 + 1j * s.mu[None] * s.w) ** 2) * F["W"][1:]
        dA = -1j * s.mu[None] / (2 * s.j + 1 + 1j * s.mu[None] * s.w) ** 2; return dA * F["Phi"] + s.A(s.mul(F["c"], dB))
    def unit(s, j, m): e = np.zeros((s.n, 2 * s.H + 1), complex); e[j, m + s.H] = 1; return e


def wnorm(a, ref, sg, x): return float((np.abs(a) * (x ** np.arange(ref.n))[:, None] * np.exp(sg * np.abs(ref.mu))[None]).sum())


def place(F, ref):
    """a program field (floats(): powers, harmonics -L..L) in my layout"""
    L = F.shape[1] // 2; a = np.zeros((ref.n, 2 * ref.H + 1), complex); m = min(ref.n, F.shape[0]); a[:m, ref.H - L:ref.H + L + 1] = F[:m]; return a


def lemma_d(ref, F, sg, x):
    """the largest |Pi(Y dc)| and |Pi(Z dc)| over the unit columns d of delta E (powers 0 .. 3, even harmonics), in the weights, divided by r / 2 (r = rho x): what n[W], n[G] must bound"""
    wt = (x ** np.arange(ref.n))[:, None] * np.exp(sg * np.abs(ref.mu))[None]; r = ref.rho * x; out = [0.0, 0.0]
    for l in range(4):
        for nu in range(-ref.cut - 1, ref.cut + 2, 2):
            d = np.zeros_like(F["E"]); d[l, nu + ref.H] = 1; dc = ref.dc(F, d); nd = wt[l, nu + ref.H]
            for i, g in enumerate((F["Y"], F["Z"])): out[i] = max(out[i], float((np.abs(ref.mul(dc, g)) * wt).sum()) / (r / 2) / nd)
    return out


def build(kind):
    """the program at the small block: the module nk_point imported with the options below"""
    global K
    sys.argv = [sys.argv[0], args[0], "inf", str(J), str(MB), f"--Jc={kw.get('Jc', 44)}", f"--Mc={CUT}", f"--cut={CUT}", f"--dN={kw.get('dN', 40)}", f"--d1={kw.get('d1', 6)}", f"--dm={kw.get('dm', 6)}", f"--M2={M2}", "--rho=41/1024", "--goal=1e-14"]
    import nk_point as K
    s = K.Point(K.arb(0), RHO, J, MB, lambda *v: None); s.newton(*s.load(args[0]), 1e-14, 20); s.defect(s.Ya, s.w, s.st.Eh, True); return s, s.bounds()


def part_a():
    import time
    t0 = time.time(); s, o = build("A")
    if MUT == "bounds": o = dict(o, z=o["z"] * 1e-3, high=o["high"] * 1e-3, wide=o["wide"] * 1e-3, zw=o["zw"] * 1e-3)
    st, mt, X = s.st, s.mt, s.X; w = float(st.w); jj, mc = mt.cols; N1, n = mt.N1, s.n; nref = len(s.Ya); say = lambda *v: print(f"[{time.time() - t0:4.0f} s]", *v, flush=True)
    ref = Ref(nref, CUT, rho, w); Y = np.zeros((nref, 2 * ref.H + 1), complex)
    for j, p in enumerate(s.Ya):
        for i, v in enumerate(p): Y[j, i - s.Mc + ref.H] = complex(v)
    F = ref.fields(Y); say(f"my fields: |c| {np.abs(F['c']).sum():.6f} |Y| {np.abs(Y).sum():.6f} |E| {np.abs(F['E']).sum():.4f}; the program's: |c| {np.abs(mt.f['c']).sum():.6f} |Y| {np.abs(mt.f['Y']).sum():.6f} |E| {np.abs(mt.f['E']).sum():.4f}")
    # A1 fields
    for k in ("c", "E", "W", "Z", "Y"):
        a = place(mt.f[k], ref); b = F[k]; m = min(N1 + 1, ref.n); d = np.abs(a[:m] - b[:m]).max() / max(np.abs(b[:m]).max(), 1e-300); check(f"A1 field {k}: largest difference / largest entry {d:.1e}", d < 1e-9)
    G = place(mt.f["G"], ref); d = np.abs(G[:N1] - F["Phi"][:N1]).max() / np.abs(F["Phi"][:N1]).max(); check(f"A1 field G: {d:.1e}", d < 1e-9)
    AG = place(np.array([[complex(v) for v in q] for q in st.AG.rows()]), ref); d = np.abs(AG[:N1] - F["Phi"][:N1] / (2 * ref.j[:N1] + 1 + 1j * ref.mu[None] * w)).max() / np.abs(AG[:N1]).max(); check(f"A1 A G: {d:.1e}", d < 1e-9)
    # columns
    half = s.half; mo = s.mo; lo = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(jj, mc))}
    inrow = lambda a, b: a <= J and abs(b) <= MB
    rows_o = [(j, m) for j in range(nref) for m in range(-CUT, CUT + 1, 2) if not inrow(j, m)]; ro = np.array([j for j, m in rows_o]); rm = np.array([m + ref.H for j, m in rows_o])
    def column(dK, unit_in_block=None, phase=0.0, omega=False):
        """the mass of (1 - X'F') e: block rows by X, the rows outside by themselves; dK = A delta Phi"""
        blk = np.array([dK[j, m + ref.H] for (j, m) in sorted(half, key=half.get)]); f = -blk if omega else (-blk).copy()
        if not omega and unit_in_block is not None: f[half[unit_in_block]] += 1.0
        h = X @ np.append(f, phase); e = np.zeros(n + 1, complex)
        if omega: e[n] = 1.0
        elif unit_in_block is not None: e[half[unit_in_block]] = 1.0
        return np.abs(h - e).sum() + np.abs(dK[ro, rm]).sum()
    worst, worstv, bad, ratios = 0.0, 0.0, 0, []; zp = o["z"]
    for i, (j, m) in enumerate(zip(jj, mc)):
        e = ref.unit(int(j), int(m)); dK, _ = ref.tangent(F, e); V = mt.V[:, i].reshape(N1 + 1, len(mt.o)); mine = np.stack([dK[:N1 + 1, int(q) + ref.H] for q in mt.o], 1)
        worstv = max(worstv, np.abs(V - mine).max() / max(np.abs(mine).max(), 1e-300)); inb = (int(j), int(m)) if inrow(int(j), int(m)) else None
        z = column(dK, inb, 1.0 if (j == 0 and m == 1) else 0.0); ratios.append(z / zp[i]); bad += z > zp[i] * (1 + 1e-9)
    check(f"A1 matrices: {len(jj)} columns, largest relative difference of the entries {worstv:.1e}", worstv < 1e-9)
    check(f"A2 columns: {bad} of {len(jj)} above the bound z; largest actual / bound {max(ratios):.10f} (at column {int(np.argmax(ratios))}: j {jj[int(np.argmax(ratios))]}, mu {mc[int(np.argmax(ratios))]})", bad == 0)
    dw = ref.omega(F); zw = column(dw, None, 0.0, True); check(f"A2 column of w: actual {zw:.4g} <= zw {o['zw']:.4g}", zw <= o["zw"] * (1 + 1e-9))
    # high, wide
    hi = max(column(ref.tangent(F, ref.unit(jh, m))[0], None) for jh in range(J + 2, J + 9) for m in range(1, CUT + 1, 2)); check(f"A3 columns of power J + 2 .. J + 8: actual {hi:.4g} <= high {o['high']:.4g}", hi <= o["high"] * (1 + 1e-9))
    need, ghost = [0.0, 0.0], 0.0
    for jw in (0, 1, 4, J, J + 1):
        for m in range(M2 + 2, 2 * CUT + 4, 2):
            v = column(ref.tangent(F, ref.unit(jw, m))[0], None)
            if m <= CUT: need[0] = max(need[0], v)
            else: ghost = max(ghost, v)
    if M2 < CUT: check(f"A4 columns of harmonic {M2 + 2} .. {CUT} (j <= J + 1): actual {need[0]:.4g} <= wide {o['wide']:.4g}", need[0] <= o["wide"] * (1 + 1e-9))
    else: print(f"     A4 M2 {M2} >= CUT {CUT}: no column of harmonic <= CUT is outside the matrices (wide {o['wide']:.3g}); the columns above CUT reach {ghost:.4g} and are not needed")
    if M2 < CUT: print(f"     A4 the columns above CUT (harmonic {CUT + 2} .. {2 * CUT + 3}), not needed: actual {ghost:.4g} against wide {o['wide']:.4g}")
    far = o["far"]; ef = s.reach[0]; hp = (1 / (2 * J + 3) + ef) * np.array([far.n["c"] ** 2 / s.rf, far.d0 * far.back / (J + 3)])
    print(f"     pieces of high: c^2 / rho {hp[0]:.4g}, d0 back / (J + 3) {hp[1]:.4g}; of wide: landing term {s.reach[2] * o['land'](s.M2) if M2 < CUT else 0.0:.4g} of {o['wide']:.4g}; of the column bounds: tail beyond the box (cut) {o['cut']:.3g}, errors {o['err']:.3g} of {zp.max():.4g}")
    # A5 Norms
    for sg, x in ((0.0, 1.0), (0.3, 1.0), (0.0, 1.3)):
        nn = K.Norms(mt, sigma=sg, x=x); r = rho * x; mine = {k: wnorm(F[k], ref, sg, x) for k in ("c", "Y", "Z", "E")}
        for k in ("c", "Y", "Z", "E"): check(f"A5 Norms n[{k}] at (sigma {sg}, x {x}): program {nn.n[k]:.8g}, mine {mine[k]:.8g}", abs(nn.n[k] - mine[k]) <= 1e-6 * mine[k])
        dW, dG = lemma_d(ref, F, sg, x); nW, nG = nn.n["W"], nn.n["G"]; kk = float(np.exp(min(r * nn.n["E"] / 2, 300.0))) if MUT != "nopropref" else 1.0
        check(f"A5 Lemma D at (sigma {sg}, x {x}): |Pi(Y dc)|/(r/2) {dW:.4g} <= n[W] {nW:.4g}; |Pi(Z dc)|/(r/2) {dG:.4g} <= n[G] {nG:.4g}", dW <= nW * (1 + 1e-9) and dG <= nG * (1 + 1e-9))
        check(f"A5 n[W], n[G] at (sigma {sg}, x {x}) are e^(r |E| / 2) |c| |Y|, |c| |Z|: {nW / (kk * mine['c'] * mine['Y']):.6f}, {nG / (kk * mine['c'] * mine['Z']):.6f}", abs(nW / (kk * mine["c"] * mine["Y"]) - 1) < 1e-6 and abs(nG / (kk * mine["c"] * mine["Z"]) - 1) < 1e-6)
    # A6 remainders: Pi adds nothing, so what is left is the factors' remainders and the powers above N
    nm = lambda f: f.norm(); N = st.N; full = ref.__class__(2 * nref - 1, CUT, rho, w); Yf = np.zeros((full.n, 2 * full.H + 1), complex); Yf[:nref] = Y; Y2 = convolve2d(Yf, Yf)[:full.n, full.H:3 * full.H + 1]
    keep = np.abs(full.mu) <= CUT + 1; tailE = float(np.abs(0.5 * Y2 * keep[None])[N + 1:].sum()); dropE = float(np.abs(0.5 * Y2 * ~keep[None])[:N + 1].sum())
    for name, got, want in (("E", st.YY.e, st.Y.e * nm(st.Y) + tailE), ("W", st.W.e, st.c.e * nm(st.Y) + st.Y.e * nm(st.c)), ("G", st.G.e, st.c.e * nm(st.Z) + st.Z.e * nm(st.c))):
        check(f"A6 remainder of {name}: {got:.3e} <= what its factors give {want:.3e} (+ 1e-24)", got <= want * 1.001 + 1e-24)
    print(f"     A6 size of what Pi drops from Y^2/2: {dropE:.3e} (a fault that keeps it as a remainder adds that to E, which is {st.YY.e:.1e}); the powers of Y^2/2 above N: {tailE:.1e}")
    # A7 the residual R at the center is at least mine: block rows weighted by X', the others by 1
    Fres = Y - ref.A(F["Phi"]); col = np.abs(X).sum(0) * (1 + 1e-10); blk = np.array([Fres[j, m + ref.H] for (j, m) in sorted(half, key=half.get)]); Rm = float((col[:n] * np.abs(blk)).sum()) + float(np.abs(Fres[ro, rm]).sum()); Rm += col[n] * float(abs(s.Ya[0][s.Mc + 1] + s.Ya[0][s.Mc - 1]).upper())          # the phase row of the center, from its balls
    check(f"A7 R of the program {o['R']:.3e} >= half my residual of the center {Rm:.3e} (mine is float64: its rounding, times X', is up to 5% of it)", o["R"] >= 0.5 * Rm)
    return 1 if FAILS else 0


def planted_Y(n, ref):
    """Y at planted values: powers 0 .. n - 1, harmonics +-1, decaying; a plain formula, no random numbers"""
    Y = np.zeros((n, 2 * ref.H + 1), complex)
    for j in range(n): Y[j, ref.H + 1] = 11 * 0.55 ** j * np.exp(1j * (0.7 + 1.3 * j)); Y[j, ref.H - 1] = 4.5 * 0.55 ** j * np.exp(-1j * (0.4 + 0.9 * j))
    return Y


def part_b():
    """planted truth: closed forms and a plain-loop implementation first, then the program at the same inputs"""
    from flint import acb, arb
    global K
    sys.argv = [sys.argv[0], f"--cut={CUT}"]
    import nk_point as K
    prec = K.ctx.prec; rA = arb(RHO.numerator) / RHO.denominator; Z0 = acb(0)
    # B1: delta-free Picard solution against the exponential of a constant matrix: E has power 0 only, so c_k = (rho / 2k) T c_(k-1), T the Toeplitz matrix of E on the harmonics -2, 0, 2
    Eh = {-2: acb(315 * 0.2, -315 * 0.5), 0: acb(180 * 0.9, 180 * 0.1), 2: acb(450 * 0.6, 450 * 0.3)}; hs = (-2, 0, 2); N, L = 150, 2; K.Fld.S = 4 * max(L, 2) + 3
    T = [[Eh.get(a - b, Z0) for b in hs] for a in hs]; ck = [[Z0, acb(1), Z0]]
    for k in range(1, N + 1): ck.append([sum((T[r][s] * ck[-1][s] for s in range(3)), Z0) * rA / (2 * k) * (1 if MUT != "plantedtruth" else 2) for r in range(3)])
    Efld = K.Fld.of([[Eh.get(h, Z0) for h in (-2, -1, 0, 1, 2)]], L); c = K.cut_exponential(Efld, rA, N, L); rows = c.rows(); gap = arb(0)
    for k in range(len(rows)):
        for i, h in enumerate(hs): gap += abs(rows[k][h + L] - ck[k][i])
    x = float(rho * Efld.norm() / 2); check(f"B1 c of the Picard series (x = rho |E| / 2 = {x:.1f}) against (rho T / 2)^k e0 / k!: sum of differences {float(gap.abs_upper()):.2e} <= its remainder {c.e:.2e}", float(gap.abs_lower()) <= c.e)
    check(f"B1 that remainder is below 1e-25 (powers above N = {N} included): {c.e:.2e}", c.e < 1e-25)
    # B2: my Ref against a plain-loop version in balls, at planted Y (powers 0 .. 5, harmonics +-1, cut at 2)
    n, w = 6, 3.8; ref = Ref(n, CUT, rho, w); Y = planted_Y(n, ref); F = ref.fields(Y)
    def hconv(a, b):
        out = {}
        for h1, u in a.items():
            for h2, v in b.items():
                if abs(h1 + h2) <= CUT + 1: out[h1 + h2] = out.get(h1 + h2, Z0) + u * v
        return out
    cx = lambda z: acb(float(z.real), float(z.imag)); Yd = [{h: cx(Y[j, ref.H + h]) for h in (-1, 1)} for j in range(n)]
    def pmul(a, b):
        out = []
        for k in range(n):
            acc = {}
            for l in range(k + 1):
                for h, v in hconv(a[l], b[k - l]).items(): acc[h] = acc.get(h, Z0) + v
            out.append(acc)
        return out
    Ed = [{h: v / 2 for h, v in q.items()} for q in pmul(Yd, Yd)]; cd = [{0: acb(1)}]
    for k in range(1, n):
        acc = {}
        for l in range(k):
            for h, v in hconv(cd[l], Ed[k - 1 - l]).items(): acc[h] = acc.get(h, Z0) + v
        cd.append({h: v * rA / (2 * k) for h, v in acc.items()})
    Wd = pmul(cd, Yd); wA = arb(w); Zd = [{h: v * 2 * (j + 1) / (rA * acb(2 * j + 2, h * wA)) for h, v in Wd[j + 1].items()} for j in range(n - 1)] + [{}]; Pd = pmul(cd, Zd)
    for name, plain, mine in (("E", Ed, F["E"]), ("c", cd, F["c"]), ("W", Wd, F["W"]), ("Z", Zd, F["Z"]), ("Phi", Pd, F["Phi"])):
        d = max((abs(complex(plain[j].get(h, Z0)) - mine[j, ref.H + h]) for j in range(n - (name == "Z" or 0)) for h in range(-CUT - 1, CUT + 2)), default=0.0); sc = max(np.abs(mine).max(), 1e-300)
        check(f"B2 my {name} against the plain-loop balls: {d / sc:.1e}", d / sc < 1e-12)
    # B3: my tangent against central differences of my own map
    h = 1e-6; worst = 0.0
    for (j, m) in ((0, 1), (0, -1), (2, 1), (3, -1)):
        e = ref.unit(j, m); dK, _ = ref.tangent(F, e); Fp, Fm = ref.fields(Y + h * e), ref.fields(Y - h * e); fd = (ref.A(Fp["Phi"]) - ref.A(Fm["Phi"])) / (2 * h); worst = max(worst, np.abs(dK[:n - 1] - fd[:n - 1]).max() / np.abs(fd).max())
    check(f"B3 my tangent columns against central differences: {worst:.1e}", worst < 1e-7)
    # B4: the program's fields at the same Y (40 powers of mine), with the cut at CUT + 1 = 2
    n = 60; ref = Ref(n, CUT, rho, w); Y = planted_Y(n, ref); F = ref.fields(Y)
    Fl = lambda a: K.Fld.of([[acb(float(v.real), float(v.imag)) if v != 0 else Z0 for v in row[ref.H - L:ref.H + L + 1]] for row in a], L)
    Yf = K.Fld.of([[acb(float(v.real), float(v.imag)) if (v != 0 and abs(i - L) <= 1) else Z0 for i, v in enumerate(row[ref.H - L:ref.H + L + 1])] for row in Y], L); st = K.State(Yf, arb(w), arb(0), rA, 120, L, None); st.derivative_fields()
    for k in ("c", "E", "W", "Z", "G"):
        a = place(getattr(st, k).floats()[0], ref); b = F["Phi"] if k == "G" else F[k]; d = np.abs(a[:n - 1] - b[:n - 1]).max() / np.abs(b[:n - 1]).max(); check(f"B4 the program's {k} against mine: {d:.1e}", d < 1e-9)
    nY = st.Y.norm(); nc = st.c.norm(); nZ = st.Z.norm()
    for name, got, want in (("W", st.W.e, st.c.e * nY + st.Y.e * nc), ("G", st.G.e, st.c.e * nZ + st.Z.e * nc)): check(f"B4 remainder of {name} {got:.3e} <= what its factors give {want:.3e} (+ 1e-24)", got <= want * 1.001 + 1e-24)
    # B5: the same Y in Norms and Lemma D
    mt = K.Matrices(st, 2, 3, 10, 8, 1e-9); nn = K.Norms(mt); dW, dG = lemma_d(ref, F, 0.0, 1.0); kk = float(np.exp(rho * nn.n["E"] / 2)); nWm, nGm = kk * np.abs(F["c"]).sum() * np.abs(Y).sum(), kk * np.abs(F["c"]).sum() * np.abs(F["Z"]).sum()
    check(f"B5 at the planted Y (x = {rho * nn.n['E'] / 2:.1f}): Lemma D, |Pi(Y dc)|/(r/2) {dW:.4g} <= n[W] {nn.n['W']:.4g}; |Pi(Z dc)|/(r/2) {dG:.4g} <= n[G] {nn.n['G']:.4g}", dW <= nn.n["W"] * (1 + 1e-9) and dG <= nn.n["G"] * (1 + 1e-9))
    check(f"B5 n[W], n[G] are e^(r |E| / 2) |c| |Y|, |c| |Z|: {nn.n['W'] / nWm:.6f}, {nn.n['G'] / nGm:.6f}", abs(nn.n["W"] / nWm - 1) < 1e-6 and abs(nn.n["G"] / nGm - 1) < 1e-6)
    # B7: x = rho |E| / 2 above 38 is refused with a message (the tail's factorial overflows a float there), x = 37 runs
    big = lambda x: K.Fld.of([[Z0, Z0, acb(2 * x / rho), Z0, Z0]], L)
    try: K.cut_exponential(big(45.0), rA, 40, L); got = "no refusal"
    except AssertionError as err: got = str(err)
    except OverflowError as err: got = "OverflowError: " + str(err)
    check(f"B7 x = 45 is refused: {got[:90]}", "38" in got and "Overflow" not in got)
    c37 = K.cut_exponential(big(37.0), rA, 40, L); check(f"B7 x = 37 runs: c has {c37.N + 1} powers, remainder {c37.e:.2e}", np.isfinite(c37.e))
    return 1 if FAILS else 0


def main():
    if PART == "A": return part_a()
    if PART == "B": return part_b()
    import subprocess
    codes = [subprocess.run([sys.executable, os.path.join(HERE, "trunc_cut_check2.py")] + sys.argv[1:] + [f"--part={p}"]).returncode for p in ("A", "B")]
    print("PASS" if not any(codes) else "FAIL", codes); return 1 if any(codes) else 0


if __name__ == "__main__": sys.exit(main())
