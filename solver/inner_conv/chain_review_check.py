#!/usr/bin/env python3
"""chain_review_check.py: an independent check of nk_point.py --cut=M --chain=1 (#361, proof/A_all_truncation_chain_review.md).

usage: chain_review_check.py CENTRE.json RHO J M M2 [nk_point flags: --Jc= --Mc= --dN= --d1= ...] [--cols=48] [--bits=256] [--only=ABCD] [--mutate=NAME]

It reads the float64 fields of the program's Matrices at a centre and shares no code with Matrices.sweep, propagate,
weighted or gamma: the matrix products are formed again from the equations dK = A(Z dc + c dZ), dZ = B(c h + Y dc),
dc = I Pi(dc E + c dE) in python-flint at --bits bits (256), with b = B's multipliers and a = A's formed exactly from
the float64 w and rho, and the chain on the moduli is written again in numpy.
  A  the bound's algebra: for every p in 0..N1+1 the relative error of a path of p steps of propagate, counted here from
     the operations (complex products sqrt2 gamma_2, sums gamma_n, depth of the accumulation, 8 u for the division in b and a),
     is at most Gamma (1 + RISE)^p with Gamma = the program's gamma(). No convexity is used: the maximum over p is taken.
  B  for >= 40 columns (unit columns over powers and harmonics, and w's) and the real weights of the program's bounds
     (the column sums of |X'| on the block rows, 1 elsewhere), unit weights and random ones: the column sums of wt |V64 - V_exact|
     against gamma() * Matrices.weighted(wt) and against my own Gamma * my own chain. Every ratio must be < 1. Also with the
     exact rho (1/36 is not a float64): the rounding of rho is not in gamma(), the ratio shows what it adds.
  C  my chain on the moduli equals Matrices.weighted column by column (relative 1e-9).
  D  the wiring of nk_point.bounds, run twice (gamma() and gamma() patched to 0): the difference of each column's Z (and of w's zw) is
     gamma() * my chain with the real weights, to 1e-6.
     --mutate=gam_drop and --mutate=wt_one are nk_point's own and lower the bound only; D must fail for them.
My own mutants (each must exit 1): bound_div (B's bound / 1e7), gam_small (A's gamma / 1e3), ref_shift (the reference's b uses 2j + 1),
v_flip (one entry of V64 changed by 1e-6 relative (1e-9 passes: the bound is 4 orders above the rounding)), chain_flat (my chain without the raise, C and D must fail).
No 80-bit np.longdouble is needed: the reference is python-flint's arbitrary precision, so it runs the same on an ARM Mac.
Exit 0 if every part run passes, 1 if one fails."""
import os
import sys
import time
from fractions import Fraction

import numpy as np
from flint import acb, acb_mat, arb, ctx

args = [v for v in sys.argv[1:] if not v.startswith("--")]; flags = [v for v in sys.argv[1:] if v.startswith("--")]
kw = dict(v[2:].split("=", 1) for v in flags if "=" in v)
MINE = {"bound_div", "gam_small", "ref_shift", "v_flip", "chain_flat"}; mut = kw.get("mutate")
BITS = int(kw.get("bits", 256)); NCOL = int(kw.get("cols", 48)); ONLY = kw.get("only", "ABCD")
centre, rho, J, M, M2 = args[0], Fraction(args[1]), int(args[2]), int(args[3]), int(args[4])
sys.argv = ["nk_point.py", centre, "inf", str(J), str(M), f"--rho={rho}", f"--cut={M}", "--chain=1", f"--M2={M2}"] + [v for v in flags if v.split("=")[0] not in ("--cols", "--bits", "--only", "--mutate")] + ([f"--mutate={mut}"] if mut and mut not in MINE else [])
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nk_point as P

t0 = time.time(); say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True); fails = []


def check(name, ok, text):
    say(("ok   " if ok else "FAIL ") + name + ": " + text)
    if not ok: fails.append(name)


# ---- the state and the program's matrices -------------------------------------------------------------------------
s = P.Point(P.arb(0), rho, J, M, lambda *v: None)
s.newton(*s.load(centre), 1e-30, 0); s.defect(s.Ya, s.w, s.st.Eh, True); s.st.derivative_fields()
mt = P.Matrices(s.st, s.J, s.M2, s.Lm, s.N1, 1e-3)
assert mt.pro and mt.e0 == 0, "this check is for --cut at D = infinity"
N1, o, v, nc = mt.N1, mt.o, mt.v, mt.nc; n2 = N1 + 2; U = 2.0 ** -53; t = P.RISE; r2 = 2 ** 0.5
V = mt.V.copy()
if mut == "v_flip": V[len(o) * 3 + 1, 5] *= 1 + 1e-6


def weights():
    """the weights of nk_point.bounds: the column sums of |X'| on the block's rows, 1 elsewhere"""
    X = s.inverse(mt); col = np.abs(X).sum(0) * (1 + 1e-10); jj, mc = mt.cols; inb = (mt.jr <= s.J) & (abs(mt.mr) <= s.M); wt = np.ones(len(mt.jr)); wt[inb] = col[:s.n]; return wt


# ---- A: the algebra of gamma() ------------------------------------------------------------------------------------
def part_A():
    g = lambda k: k * U / (1 - k * U); lv, lo = len(v), len(o)
    step = r2 * g(lv + 2 * N1 + 6)                                      # one step: a product over lv terms, the sum over d (<= N1 + 1), over l (<= N1), the scale (2)
    post = r2 * g((lv + N1 + 3) + 10 + 1 + (lo + N1 + 3) + 1 + 10)       # dc -> product with Y -> times b (8 u in b, 2 in the product) -> add -> product with c -> add -> times a
    p = np.arange(0, n2 + 1); rel = np.expm1(p * np.log1p(step) + np.log1p(post))
    G = (rel / (1 + t) ** p).max(); gp = mt.gamma() / (1e3 if mut == "gam_small" else 1)
    check("A gamma covers every path length", gp >= G, f"gamma {gp:.3e}, my Gamma {G:.3e} (step {step:.2e}, post {post:.2e}), at p = {int(p[(rel / (1 + t) ** p).argmax()])}; margin {gp / G:.1f}")
    return G


# ---- the exact reference at BITS bits -----------------------------------------------------------------------------
def am(a):
    r, c = a.shape; return acb_mat(r, c, [acb(float(x.real), float(x.imag)) for x in a.ravel()])


def toe(name, d, ra, rb):
    f = mt.f[name]; h = f.shape[1] // 2; m = ra[:, None] - rb[None]; return np.where(abs(m) <= h, f[d][np.clip(m + h, 0, 2 * h)], 0)


def reference(cols, rho_x=None):
    """V of the unit columns (j, mu) and w's (cols[k] = None) from the equations, exactly from the float64 fields; rows (j = 0..N1, mu in o)"""
    ctx.prec = BITS; f = mt.f; nf = lambda k: min(n2, len(f[k])); rh = arb(rho_x.numerator) / rho_x.denominator if rho_x is not None else arb(mt.rf); w0 = arb(mt.w0)
    unit = [k for k, c in enumerate(cols) if c is not None]; hasw = any(c is None for c in cols); nu = len(unit); out = {}
    def dg(vals): return acb_mat(len(vals), len(vals), [vals[i] if i == k else acb(0) for i in range(len(vals)) for k in range(len(vals))])
    sh = 1 if mut == "ref_shift" else 2                                                   # b = 2 (j + 1) / (2 j + 2 + i mu w) / rho; the mutant uses 2 j + 1
    bj = [dg([2 * (j + 1) / acb(2 * j + sh, arb(int(m)) * w0) / rh for m in o]) for j in range(n2)]
    aj = [dg([1 / acb(2 * j + 1, arb(int(m)) * w0) for m in o]) for j in range(n2)]
    zero = lambda a: acb_mat(a, max(nu, 1))
    if nu:
        jc = np.array([cols[k][0] for k in unit]); mc = np.array([cols[k][1] for k in unit])
        def colvec(name, ra, m):                     # the unit columns' operand at power m: f[m - j][mu - mu_c]
            h = f[name].shape[1] // 2; out_ = np.zeros((len(ra), nu), complex)
            for k in range(nu):
                d = m - jc[k]
                if 0 <= d < nf(name):
                    dm = ra - mc[k]; ok = abs(dm) <= h; out_[ok, k] = f[name][d][dm[ok] + h]
            return am(out_)
        D = [colvec("Y1", v, m) for m in range(n2)]; Cu = [colvec("c", o, m) for m in range(n2)]
        Tc = [am(toe("c", d, v, v)) for d in range(nf("c"))]; TE = [am(toe("E", d, v, v)) for d in range(nf("E"))]; TY = [am(toe("Y", d, o, v)) for d in range(nf("Y"))]
        TZ = [am(toe("Z", d, o, v)) for d in range(nf("Z"))]; Tco = [am(toe("c", d, o, o)) for d in range(nf("c"))]
        cd = []
        for m in range(n2):
            a = zero(len(v))
            for d in range(min(m + 1, len(Tc))): a = a + Tc[d] * D[m - d]
            cd.append(a)
        dc = [zero(len(v))]
        for m in range(1, n2):
            a = cd[m - 1]
            for l in range(1, m):
                if m - 1 - l < len(TE): a = a + TE[m - 1 - l] * dc[l]
            dc.append(a * acb(rh / 2 / m))
        dZ = []
        for m in range(n2):
            if m == N1 + 1: dZ.append(zero(len(o))); continue
            y = zero(len(o))
            for d in range(min(m + 2, len(TY))): y = y + TY[d] * dc[m + 1 - d]
            dZ.append(bj[m] * (Cu[m + 1] + y))
        res = []
        for m in range(N1 + 1):
            a = zero(len(o))
            for d in range(min(m + 1, len(TZ))): a = a + TZ[d] * dc[m - d]
            for d in range(min(m + 1, len(Tco))): a = a + Tco[d] * dZ[m - d]
            res.append(aj[m] * a)
        for q, k in enumerate(unit): out[k] = [[res[m][i, q] for i in range(len(o))] for m in range(N1 + 1)]
    if hasw:
        Zb = mt.box(f["Z"], o); Gb = mt.box(f["G"], o); Tco = [am(toe("c", d, o, o)) for d in range(nf("c"))]
        sz = []
        for m in range(n2):
            if m == N1 + 1: sz.append(acb_mat(len(o), 1)); continue
            sz.append(acb_mat(len(o), 1, [acb(float(Zb[m, i].real), float(Zb[m, i].imag)) * (acb(0, -int(o[i])) / acb(2 * m + 2, arb(int(o[i])) * w0)) for i in range(len(o))]))
        col = []
        for m in range(N1 + 1):
            a = acb_mat(len(o), 1)
            for d in range(min(m + 1, len(Tco))): a = a + Tco[d] * sz[m - d]
            a = aj[m] * a
            col.append([a[i, 0] + acb(0, -int(o[i])) / acb(2 * m + 1, arb(int(o[i])) * w0) * aj[m][i, i] * acb(float(Gb[m, i].real), float(Gb[m, i].imag)) for i in range(len(o))])
        out[cols.index(None)] = col
    return out


def ref_err(cols, ref, wt):
    """the column sums of wt |V64 - reference| in float64 (upper bounds)"""
    tot = []
    for k, c in enumerate(cols):
        ci = nc - 1 if c is None else int(np.nonzero((mt.cols[0] == c[0]) & (mt.cols[1] == c[1]))[0][0]); s_ = arb(0); i = 0
        for m in range(N1 + 1):
            for q in range(len(o)):
                z = ref[k][m][q]; y = V[i, ci]; i += 1
                if wt[i - 1] != 0: s_ += arb(float(wt[i - 1])) * abs(acb(float(y.real), float(y.imag)) - z)
        tot.append(float(s_.upper()))
    return np.array(tot)


# ---- my chain on the moduli, in numpy -----------------------------------------------------------------------------------
def chain(wt, cols, rise=None):
    """column sums of wt times the moduli chain of V's entries, every step of propagate raised by 1 + rise"""
    rise = t if rise is None else rise; f = {k: np.abs(a) for k, a in mt.f.items()}; unit = [c for c in cols if c is not None]; nu = len(unit); res = np.zeros(len(cols)); rf = mt.rf; w0 = mt.w0
    jb = np.arange(n2)[:, None]; b = np.abs(2 * (jb + 1) / (2 * jb + 2 + 1j * o[None] * w0) / rf); a = np.abs(1 / (2 * jb + 1 + 1j * o[None] * w0))
    def tm(name, d, ra, rb): h = f[name].shape[1] // 2; m = ra[:, None] - rb[None]; return np.where(abs(m) <= h, f[name][d][np.clip(m + h, 0, 2 * h)], 0.0)
    if nu:
        jc = np.array([c[0] for c in unit]); mc = np.array([c[1] for c in unit]); nfn = lambda k: min(n2, len(f[k]))
        def colvec(name, ra, m):
            h = f[name].shape[1] // 2; out_ = np.zeros((len(ra), nu))
            for k in range(nu):
                d = m - jc[k]
                if 0 <= d < nfn(name): dm = ra - mc[k]; ok = abs(dm) <= h; out_[ok, k] = f[name][d][dm[ok] + h]
            return out_
        D = [colvec("Y1", v, m) for m in range(n2)]; Cu = [colvec("c", o, m) for m in range(n2)]
        Tc = [tm("c", d, v, v) for d in range(nfn("c"))]; TE = [tm("E", d, v, v) for d in range(nfn("E"))]; TY = [tm("Y", d, o, v) for d in range(nfn("Y"))]
        TZ = [tm("Z", d, o, v) for d in range(nfn("Z"))]; Tco = [tm("c", d, o, o) for d in range(nfn("c"))]
        cd = [sum(Tc[d] @ D[m - d] for d in range(min(m + 1, len(Tc)))) for m in range(n2)]; dc = [np.zeros((len(v), nu))]
        for m in range(1, n2): dc.append((cd[m - 1] + sum(TE[m - 1 - l] @ dc[l] for l in range(1, m) if m - 1 - l < len(TE))) * (rf / 2 / m * (1 + rise)))
        dZ = [np.zeros((len(o), nu)) if m == N1 + 1 else b[m][:, None] * (Cu[m + 1] + sum(TY[d] @ dc[m + 1 - d] for d in range(min(m + 2, len(TY))))) for m in range(n2)]
        P_ = np.array([a[m][:, None] * (sum(TZ[d] @ dc[m - d] for d in range(min(m + 1, len(TZ)))) + sum(Tco[d] @ dZ[m - d] for d in range(min(m + 1, len(Tco))))) for m in range(N1 + 1)])
        tu = (wt.reshape(N1 + 1, len(o), 1) * P_).sum((0, 1)); q = 0
        for k, c in enumerate(cols):
            if c is not None: res[k] = tu[q]; q += 1
    if any(c is None for c in cols):
        Zb = np.abs(mt.box(mt.f["Z"], o)); Gb = np.abs(mt.box(mt.f["G"], o)); Tco = [tm("c", d, o, o) for d in range(min(n2, len(f["c"])))]; fz = np.abs(o[None] / (2 * jb + 2 + 1j * o[None] * w0)); fg = np.abs(o[None] / (2 * jb + 1 + 1j * o[None] * w0))
        sz = Zb * fz; sz[N1 + 1] = 0; tot = 0.0
        for m in range(N1 + 1): tot += (wt[m * len(o):(m + 1) * len(o)] * (a[m] * sum(Tco[d] @ sz[m - d] for d in range(min(m + 1, len(Tco)))) + fg[m] * a[m] * Gb[m])).sum()
        res[cols.index(None)] = tot
    return res


# ---- the sample ---------------------------------------------------------------------------------------------------------
jj, mc_ = mt.cols
cand = [(int(j), int(m)) for j in sorted({0, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 100, 110, 120, s.J, s.J + 1} & set(range(s.J + 2))) for m in mt.mi]
rng = np.random.default_rng(11); last = [c for c in cand if c[0] >= s.J]; rest = [c for c in cand if c[0] < s.J]; NC = max(NCOL, 40)       # the columns at the top powers, w's, and the rest in a fixed random order
cols = last + [None] + [rest[i] for i in sorted(rng.permutation(len(rest))[:max(0, NC - len(last) - 1)])]
while len(cols) < NC:
    c = (int(rng.integers(0, s.J + 2)), int(rng.choice(mt.mi)))
    if c not in cols: cols.append(c)
assert len(cols) >= 40 and None in cols and len(set(cols)) == len(cols)
if "A" in ONLY: G = part_A()
wt_real = weights(); rnd = rng.random(len(wt_real)) * 10.0 ** rng.integers(0, 6, len(wt_real))
if "B" in ONLY or "C" in ONLY:
    say(f"sample of {len(cols)} columns, {BITS} bits; weights: real ({wt_real.min():.2g} to {wt_real.max():.2g}), unit, random")
    ref = reference(cols); say("reference done"); refx = reference(cols, rho) if "B" in ONLY else None
    gam = mt.gamma() / (1e7 if mut == "bound_div" else 1); worst = 0.0; worstx = 0.0; worstm = 0.0; cdiff = 0.0
    for label, wt in (("real", wt_real), ("unit", np.ones(len(wt_real))), ("random", rnd)):
        wtil = mt.weighted(wt); idx = [nc - 1 if c is None else int(np.nonzero((jj == c[0]) & (mc_ == c[1]))[0][0]) for c in cols]; mine = chain(wt, cols, 0.0 if mut == "chain_flat" else None)
        if "C" in ONLY: d = np.abs(mine / wtil[idx] - 1).max(); cdiff = max(cdiff, d)
        if "B" in ONLY:
            e = ref_err(cols, ref, wt); ex = ref_err(cols, refx, wt); rp = e / (gam * wtil[idx]); rm = e / (G * mine) if "A" in ONLY else rp; rx = ex / (gam * wtil[idx])
            worst, worstx, worstm = max(worst, rp.max()), max(worstx, rx.max()), max(worstm, rm.max()); k = int(rp.argmax())
            say(f"weights {label}: error / (gamma * weighted): max {rp.max():.2e} at column {cols[k]}, median {np.median(rp):.2e}; / (my Gamma * my chain) max {rm.max():.2e}; with the exact rho: max {rx.max():.2e}; error / weighted max {(e / wtil[idx]).max():.2e}; w's column {rp[cols.index(None)]:.2e}")
    if "B" in ONLY:
        check("B the true error of 40+ columns is below the bound", worst < 1, f"largest ratio {worst:.2e} (program's bound), {worstm:.2e} (mine); with rho exact (not float64) {worstx:.2e}")
        check("B the rounding of rho and w costs less than the bound's slack", worstx < 1, f"{worstx:.2e}")
    if "C" in ONLY: check("C my chain equals Matrices.weighted", cdiff < 1e-9, f"largest relative difference {cdiff:.1e}")
if "D" in ONLY:
    o1 = s.bounds(); g_ = mt.gamma(); orig = P.Matrices.gamma; P.Matrices.gamma = lambda self: 0.0                  # the same bounds with the rounding charged 0: the difference is what bounds() charges
    try: o0 = s.bounds()
    finally: P.Matrices.gamma = orig
    allc = [(int(a), int(b)) for a, b in zip(jj, mc_)] + [None]; Tm = chain(wt_real, allc, 0.0 if mut == "chain_flat" else None); want = g_ * Tm; dz = o1["z"] - o0["z"]; dzw = o1["zw"] - o0["zw"]
    tol = 1e-6 * want[:-1] + 1e-15 * (np.abs(o1["z"]) + np.abs(o0["z"])) + 1e-14                                         # Z's own float64 rounding is relative 1e-16 of Z
    bad = np.abs(dz - want[:-1]) > tol; big = want[:-1] > 1e-9; rel = np.abs(dz[big] / want[:-1][big] - 1).max() if big.any() else 0.0
    check("D every column's Z is charged gamma * my chain with the real weights", not bad.any(), f"{int(bad.sum())} of {len(dz)} columns differ by more than 1e-6 of the charge plus Z's rounding; largest relative difference {rel:.1e} where the charge is above 1e-9 ({int(big.sum())} columns); the largest charge {want.max():.4e}")
    check("D w's column is charged gamma * my chain with the real weights", abs(dzw - want[-1]) < 1e-14 + 1e-6 * want[-1] + 1e-15 * (abs(o1["zw"]) + abs(o0["zw"])), f"charged {dzw:.4e}, gamma chain {want[-1]:.4e}")
print(("PASS" if not fails else "FAIL: " + ", ".join(fails)) + f" ({time.time() - t0:.0f} s)"); sys.exit(1 if fails else 0)
