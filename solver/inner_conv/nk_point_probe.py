#!/usr/bin/env python3
"""nk_point_probe.py: probes of the bounds of nk_point.py, by an exact derivative on larger boxes (#361, proof/A_all_finite_review.md).

Runs nk_point.main() at small sizes with its locals handed back (the source is patched at one return), takes the bound it uses for every unit column of
(1 - X'F'(x0)), and compares it with that column computed independently: F(Y, w) is evaluated from its definition (E by iteration to its fixed point,
c = exp(I E), Z = B(cY), F = Y - A_e(cZ)) in float64 on boxes of N2 powers and L2 harmonics far beyond the code's, and its derivative along h by dual numbers
(the product rule on those definitions, not on the formulas d, dZ, dK of the code). Checks, each with its largest ratio exact / bound:
  cols   the 2*(J+2)*(M2+1)/2 columns j <= J + 1, 0 < mu <= M2 (and the same for -mu: the symmetry), against Zc, and the distance of the exact vector from the one
         the code's matrices give against what the code adds for cuts, errors and rounding (the part of the bound that is not the sum of the matrix entries)
  high   columns j >= J + 2 against `high`;  wide  columns |mu| > M2 against `wide`;  omega  the column of w against zw, and a difference quotient of F in w
  E      the enclosure of E (State) against E from the iteration at 200 bits;  fields  the claimed error of each float field against the actual one
  sup    |X' A c'B(c'Y')| at random points of the complex ball against sup(x);  second  |X' F''(x)(h, h)| (central differences) against C
  round  the float64 box matrices against the same code in 80-bit long double (--roundcheck=1; exits with a message where np.longdouble has 64 bits)
  --residual=1 START   F of the reference at a converged conv.py state must vanish (the equations against conv.py's own)
Exit 0 when no ratio exceeds 1.  --mutate=Z1|R1|Ae|rem|cut|eps|sym (and round, with --roundcheck=1; eq|B with --residual=1) makes the code's side wrong; each must exit 1.

    nk_point_probe.py START D J M [--module=nk_point.py] [--rho=41/1024] [--M2=25] [--out=FILE.json] [--cols=N] [--procs=4] [--skip=E,sup,second] [--Ebox=45]
                                  [--plant=LAMBDA,NOISE,SEED,FILE.json] [--roundcheck=1] [--mutate=...]     (other flags, such as --Jc --Mc --d1 --dm --tol, go to nk_point)
START is a state of conv.py (a D = infinity or a finite D one), or a saved centre (json). Without --plant the centre is that state cut to J and M and made real, not a solution;
--plant multiplies it by LAMBDA and adds symmetric relative noise. The 80-bit check needs x86-64 (np.longdouble)."""
import importlib.util
import json
import multiprocessing as mp
import os
import sys
import time
from fractions import Fraction

import numpy as np
from scipy.signal import fftconvolve

HERE = os.path.dirname(os.path.abspath(__file__))
argv = sys.argv[1:]; kw = dict(v[2:].split("=", 1) for v in argv if v.startswith("--")); pos = [v for v in argv if not v.startswith("--")]
OWN = ("roundcheck", "residual", "skip", "plant", "module", "out", "cols", "procs", "mutate", "N2", "L2", "seed", "second")
MUT = {   # name: (old text, new text) in nk_point.py, each old text must occur exactly once
    "Z1": ("s.Z1 = scale(times_u(one(s.Z), s.rho), acb(s.e)).cut(N, L) if s.e != 0 else z", "s.Z1 = z"),
    "R1": ("scale(times_u(add(s.P, s.E, 1, -2), s.rho), acb(s.e1))", "scale(times_u(add(s.P, s.E, 1, -2), s.rho), acb(-s.e1))"),
    "Ae": ("s.a = (1 + e * (2 * j + 1)) / (2 * j + 1 + 1j * s.o[None] * w)", "s.a = 1 / (2 * j + 1 + 1j * s.o[None] * w)"),
    "rem": ("if s.rem < tol or s.m_it >= 12: break", "s.rem = 0.0; break"),
    "eps": ("dc = c.norm() * np.expm1(r / 2 * eps) * 1.01; c.e += dc;", "dc = 0.0; c.e += dc;"),
    "sym": [("full[:n, k2] = -K[g, i].conj()", "full[:n, k2] = -K[g, i]"), ("return (X + X[np.ix_(g, g)].conj()) / 2, inb, inside, half", "return X, inb, inside, half")],
    "cut": ("Zc[:-1] += cut + err", "Zc[:-1] += 0 * cut + err"),
}


G = {}


def work(i):
    """one column: exact against the code's (module level, so that a pool can call it)"""
    exact, approx, jj, mc, Zc = G["exact"], G["approx"], G["jj"], G["mc"], G["Zc"]; j, m = int(jj[i]), int(mc[i]); o, ow, nrm, res = exact(j, m); a, aw = approx(i); dist = float(np.abs(o - a).sum() + abs(ow - aw))
    r = dict(i=i, j=j, m=m, exact=nrm, bound=float(Zc[i]), approx=float(np.abs(a).sum() + abs(aw)), dist=dist, slack=float(Zc[i] - np.abs(a).sum() - abs(aw)), resid=res); r["exact_neg"] = exact(j, -m)[2]; return r


def load_code(path, mutate):
    """nk_point.py as a module whose main() returns its locals"""
    src = open(path).read(); tail = "return 0 if ok else 1"; assert src.count(tail) == 1; src = src.replace(tail, "return dict(locals())")
    if mutate in MUT:
        for old, new in (MUT[mutate] if isinstance(MUT[mutate], list) else [MUT[mutate]]): assert src.count(old) == 1, mutate; src = src.replace(old, new)
    mod = type(sys)("nk_point_probed"); mod.__file__ = path; sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    exec(compile(src, path, "exec"), mod.__dict__); return mod


# ---- the reference: F and F' from the definitions, on a big box, in float64 -----------------------------------------------------------------------------------

class Ref:
    def __init__(s, Y, w, e, rho, N2, L2):
        s.N2, s.L2, s.w, s.e, s.rho = N2, L2, w, e, rho; s.e1 = e / (1 - e); s.j = np.arange(N2 + 1)[:, None]; s.m = np.arange(-L2, L2 + 1)[None]; s.Y = Y
        s.iw = 1 / (1 + s.e1 * (2 * s.j + 2)); s.solve()

    def mul(s, a, b): return fftconvolve(a, b)[:s.N2 + 1, s.L2:3 * s.L2 + 1]
    def u(s, f): o = np.zeros_like(f); o[1:] = f[:-1] * s.rho; return o
    def I(s, f): o = np.zeros_like(f); o[1:] = f[:-1] * (s.rho / (2 * np.arange(1, s.N2 + 1)))[:, None]; return o
    def b(s, w): return 2 * (s.j + 1) / (2 * s.j + 2 + 1j * s.m * w) / s.rho
    def a(s, w): return (1 + s.e * (2 * s.j + 1)) / (2 * s.j + 1 + 1j * s.m * w)
    def B(s, f, w): o = np.zeros_like(f); o[:-1] = f[1:] * s.b(w)[:-1]; return o
    def dB(s, f, w): o = np.zeros_like(f); o[:-1] = f[1:] * (s.b(w) * (-1j * s.m) / (2 * s.j + 2 + 1j * s.m * w))[:-1]; return o
    def dA(s, f, w): return f * s.a(w) * (-1j * s.m) / (2 * s.j + 1 + 1j * s.m * w)

    def exp(s, q):
        """exp(q), q with no power 0: the series stops at the N2-th power"""
        out = np.zeros_like(q); out[0, s.L2] = 1; t = out.copy()
        for k in range(1, s.N2 + 1): t = s.mul(t, q) / k; out = out + t
        return out

    def fields(s, E, w):
        c = s.exp(s.I(E)); W = s.mul(c, s.Y); Z = s.B(W, w); P = (s.mul(s.Y, s.Y) + s.e * s.u(s.mul(Z, Z))) / 2; return c, W, Z, P

    def solve(s, tol=1e-13):
        w = s.w; E = s.mul(s.Y, s.Y) / 2; s.its = 0
        for _ in range(100):
            c, W, Z, P = s.fields(E, w); En = s.iw * (P + s.e1 * s.u(s.mul(E, P - E))); s.its += 1; err = np.abs(En - E).sum(); E = En
            if err < tol: break
        s.err = err; s.E = E; s.c, s.W, s.Z, s.P = s.fields(E, w); s.G = s.mul(s.c, s.Z); s.F1 = s.Y - s.a(w) * s.G

    def value(s, Y, w):
        """the Ref's F at another point: the first component and a fresh solve"""
        return Ref(Y, w, s.e, s.rho, s.N2, s.L2).F1

    def dF(s, hY, hw=0.0, tol=1e-13):
        """derivative of the first component of F along (hY, hw): dual numbers on E = H(P + e1 u E (P - E)), P = (Y^2 + e u Z^2)/2, Z = B(cY), c = exp(I E), F1 = Y - A (cZ)"""
        w = s.w; Ed = np.zeros_like(s.E); cY = s.mul(s.c, hY); dBW = s.dB(s.W, w) * hw
        for _ in range(100):
            cd = s.mul(s.c, s.I(Ed)); Wd = s.mul(cd, s.Y) + cY; Zd = s.B(Wd, w) + dBW; Pd = s.mul(s.Y, hY) + s.e * s.u(s.mul(s.Z, Zd))
            En = s.iw * (Pd + s.e1 * s.u(s.mul(Ed, s.P - s.E) + s.mul(s.E, Pd - Ed))); err = np.abs(En - Ed).sum(); Ed = En
            if err < tol: break
        cd = s.mul(s.c, s.I(Ed)); Wd = s.mul(cd, s.Y) + cY; Zd = s.B(Wd, w) + dBW; Gd = s.mul(cd, s.Z) + s.mul(s.c, Zd)
        return hY - s.a(w) * Gd - s.dA(s.G, w) * hw, err


def embed(f, N2, L2):
    """a (power, harmonic) array of the code to the box N2, L2"""
    o = np.zeros((N2 + 1, 2 * L2 + 1), complex); n, l = min(N2 + 1, f.shape[0]), min(L2, f.shape[1] // 2); h = f.shape[1] // 2; o[:n, L2 - l:L2 + l + 1] = f[:n, h - l:h + l + 1]; return o


def plant(start, lam, noise, seed, out, rho):
    """a centre that is not a solution: the state's Y times lam plus symmetric noise (relative), and w moved by the noise, as the json that nk_point reads"""
    import conv
    q, x = conv.load(start); D, w = q.unpack(x); rng = np.random.default_rng(seed); Y = D * lam; L = q.L
    for j in range(Y.shape[0]):
        for k in range(1, L + 1, 2):
            z = Y[j, L + k] * (1 + noise * (rng.normal() + 1j * rng.normal())); Y[j, L + k] = z; Y[j, L - k] = np.conj(z)
    ent = [[j, m - L, float(Y[j, m].real), float(Y[j, m].imag)] for j in range(Y.shape[0]) for m in range(2 * L + 1) if (m - L) % 2 and abs(Y[j, m]) > 1e-40]
    json.dump(dict(rho=str(q.rho) if rho is None else rho, D="plant", omega=repr(float(w * (1 + noise * rng.normal()))), Y=ent), open(out, "w")); return out


def roundcheck(R, mod_src_path, say):
    """the float64 products of Matrices against the same code in 80-bit long double: the difference of every column against the rounding allowance of `err`
    (g4(size)(2 m_it + 6) Op, before the weight |X'A|). Needs an 80-bit np.longdouble: stops with a message where there is none (ARM Macs have 64)"""
    if np.finfo(np.longdouble).nmant < 63: sys.exit("np.longdouble has fewer than 64 bits here: --roundcheck needs an x86-64 machine")
    src = open(mod_src_path).read(); a, b = src.index("class Matrices:"), src.index("class Norms:"); head = src[:a]; cls = src[a:b].replace("complex)", "np.clongdouble)"); assert cls.count("np.clongdouble") >= 5
    tail = src[b:].replace("return 0 if ok else 1", "return 0"); mod = type(sys)("nk_point_ld"); exec(compile(head + cls + tail, mod_src_path, "exec"), mod.__dict__)
    mt = R["mt"]; ld = mod.Matrices(R["st"], R["J"], R["M2"], R["Lm"], R["N1"], 2e-9); Vf = mt.V.astype(np.complex64).astype(complex) if kw.get("mutate") == "round" else mt.V; d = np.abs(ld.V.astype(complex) - Vf).sum(0);          # --mutate=round rounds V to single precision first
    b0 = R["b0"]; allow = b0.op * (4 * (len(mt.jr) + 4) * 2.0 ** -53 * 1.01) * (2 * mt.m_it + 6)
    say(f"rounding: float64 against long double, max column l1 difference {d.max():.2e}; allowance g4(2 m_it+6)Op = {allow:.2e} (Op {b0.op:.1f}, {mt.m_it} inner steps, {ld.m_it} in long double)"); return dict(max_diff=float(d.max()), allowance=float(allow), ratio=float(d.max() / allow))


def residual():
    """F of the reference at a converged state of conv.py (its own equations, solved by Newton in other code): F must vanish there to the state's tail.
    --mutate=eq uses 1.01 e, --mutate=B drops the 2(j+1) of B"""
    import conv
    q, x = conv.load(pos[0]); D, w = q.unpack(x); N2, L2 = q.J + 20, q.L + 20; e = q.e * (1.01 if kw.get("mutate") == "eq" else 1)
    ref = Ref(embed(D[:, :2 * q.L + 1], N2, L2), w, e, q.rho, N2, L2)
    if kw.get("mutate") == "B": ref.b = lambda w: (ref.j + 1) / (2 * ref.j + 2 + 1j * ref.m * w) / ref.rho; ref.solve()
    f = ref.F1; h9 = 9; low = np.abs(f[:q.J - 2, L2 - h9:L2 + h9 + 1]).sum(); print(f"conv.py state D {pos[1] if len(pos) > 1 else '?'} e {q.e:.3g} J {q.J} M {q.M}: |F| over j <= J - 3, |mu| <= 9: {low:.2e} (E iteration {ref.its} steps, {ref.err:.0e})"); ok = low < 1e-9; print("PASS" if ok else "FAIL"); return 0 if ok else 1


def main():
    if "residual" in kw: return residual()
    t0 = time.time(); say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True); mutate = kw.get("mutate")
    if "plant" in kw:        # --plant=lam,noise,seed,FILE.json: START is replaced by the planted centre (its rho is the START's, nk_point rescales)
        lam, noise, seed, fn = kw["plant"].split(","); pos[0] = plant(pos[0], float(lam), float(noise), int(seed), fn, None); say(f"planted {fn}: scale {lam}, noise {noise}")
    sys.argv = [sys.argv[0]] + pos + [f"--{k}={v}" for k, v in kw.items() if k not in OWN] + ["--its=" + kw.get("its", "0")] * ("its" not in kw)
    sys.argv += ["--M2=" + kw.get("M2", "25")] * ("M2" not in kw); mod = load_code(kw.get("module", os.path.join(HERE, "nk_point.py")), mutate)
    R = mod.main(); say("nk_point ran")
    st, mt, X, inb, inside, half, Zc, cut, err = R["st"], R["mt"], R["X"], R["inb"], R["inside"], R["half"], R["Zc"], R["cut"], R["err"]
    J, M, n, M2, Lm, N1, Jc, Mc, L, N = R["J"], R["M"], R["n"], R["M2"], R["Lm"], R["N1"], R["Jc"], R["Mc"], R["L"], R["N"]; rho, e, w = mt.rf, mt.e0, mt.w0; jj, mc = mt.cols
    N2, L2 = int(kw.get("N2", N1 + 30)), int(kw.get("L2", Lm + 30)); say(f"J {J} M {M} M2 {M2} Lm {Lm} N1 {N1}; box N2 {N2} L2 {L2}; e {e:.3g} w {w:.6f}; code: Z {R['Z_']:.4f} R {R['R']:.2e} C {R['C']:.2e} r {R['r']:.2e}")
    Ya = np.array([[complex(z) for z in p] for p in R["Ya"]]); Y = embed(Ya, N2, L2); ref = Ref(Y, w, e, rho, N2, L2); say(f"reference: {ref.its} iterations, last step {ref.err:.1e}")
    out = dict(J=J, M=M, M2=M2, e=e, w=w, rho=rho, N2=N2, L2=L2, mutate=mutate, code=dict(Z=R["Z_"], R=R["R"], C=R["C"], r=R["r"], high=R["high"], wide=R["wide"], zw=R["zw"]), checks={})
    # the centre as the code has it against the reference
    cf = mt.f["c"]; dc = np.abs(embed(cf, N2, L2) - ref.c).sum(); out["fields"] = dict(c_diff=float(dc), F1_def=float(np.abs(ref.F1).sum()), Z_diff=float(np.abs(embed(mt.f["Z"], N2, L2) - ref.Z).sum()), E_diff=float(np.abs(embed(st.E.floats()[0], N2, L2) - ref.E).sum()), E_eps=float(getattr(st, "eps", 0.0)))
    e1 = ref.e1; one = lambda f: f + e1 * ref.u(ref.mul(ref.E, f)); rf_ = dict(c=ref.c, W=ref.W, Z=ref.Z, G=ref.G, Y1=one(ref.Y), Z1=e * ref.u(one(ref.Z)), R1=e1 * ref.u(ref.P - 2 * ref.E)); fr = {}
    for k, v in rf_.items(): d_ = float(np.abs(embed(mt.f[k], N2, L2) - v).sum()); fr[k] = dict(diff=d_, claimed=float(mt.err[k]), ratio=d_ / max(float(mt.err[k]), 1e-11))        # the claimed error of a field: its tail and rounding, with E's error added
    out["fields"]["enclosure"] = fr; out["checks"]["fields"] = dict(ratio=max(v["ratio"] for v in fr.values()), per_field={k: round(v["ratio"], 4) for k, v in fr.items()}); say("field errors, actual / claimed: " + ", ".join(f"{k} {v['diff']:.1e}/{v['claimed']:.1e}" for k, v in fr.items()))
    say(f"fields: |c - c_ref| {dc:.1e}, |Z - Z_ref| {out['fields']['Z_diff']:.1e}, |E - E_ref| {out['fields']['E_diff']:.1e} (eps claimed {out['fields']['E_eps']:.1e})")
    # (1 - X'F') e of a unit column, from the reference: X on the block and the row of w, the identity elsewhere
    mo = np.arange(-M, M + 1); mo = mo[mo % 2 == 1]; keys = [(j, int(m)) for j in range(J + 1) for m in mo]; assert len(keys) == n and all(half[k] == i for i, k in enumerate(keys))
    jb = np.array([k[0] for k in keys]); mb = np.array([k[1] for k in keys])

    def exact(j, m, hw=0.0, dm=0.0):
        """the vector (1 - X'F') e as (array on the box, value in w) for e = unit coordinate (j, m) (j < 0: the column of w), and its l1 norm"""
        hY = np.zeros_like(Y)
        if j >= 0: hY[j, L2 + m] = 1.0
        else: hw = 1.0
        f, resid = ref.dF(hY, hw); fw = (hY[0, L2 + 1] + hY[0, L2 - 1]) if True else 0.0; fb = f[jb, L2 + mb]; v = np.append(fb, fw); xv = X @ v
        o = hY - f; o[jb, L2 + mb] = hY[jb, L2 + mb] - xv[:n]; ow = (1.0 if j < 0 else 0.0) - xv[n]; return o, ow, float(np.abs(o).sum() + abs(ow)), resid

    def approx(i):
        """the code's vector for column i: block entries from H, the rest from the matrices, as (array on the box, value in w)"""
        o = np.zeros((N2 + 1, 2 * L2 + 1), complex); H = R["H"]; o[jb, L2 + mb] = -H[:n, i]; V = mt.V; rows = ~inb; o[mt.jr[rows], L2 + mt.mr[rows]] = V[rows, i]; return o, -H[n, i]

    # columns j <= J + 1, 0 < mu <= M2
    ncol = len(jj); order = np.arange(ncol); rng = np.random.default_rng(int(kw.get("seed", 1)))
    if "cols" in kw and int(kw["cols"]) < ncol: order = np.sort(rng.choice(ncol, int(kw["cols"]), replace=False))
    G.update(exact=exact, approx=approx, jj=jj, mc=mc, Zc=Zc)
    with mp.get_context("fork").Pool(int(kw.get("procs", 4))) as pool: rows = pool.map(work, [int(i) for i in order], chunksize=4)
    say(f"{len(rows)} columns done")
    ra = lambda f: max(f(r) for r in rows)
    out["checks"]["cols"] = dict(n=len(rows), max_ratio=ra(lambda r: r["exact"] / r["bound"]), max_ratio_neg=ra(lambda r: r["exact_neg"] / r["bound"]), max_dist_over_slack=ra(lambda r: r["dist"] / r["slack"] if r["slack"] > 0 else np.inf), min_slack=min(r["slack"] for r in rows), max_resid=ra(lambda r: r["resid"]),
                                  max_ratio_small=max([r["exact"] / r["bound"] for r in rows if r["bound"] < 1], default=0.0), rows=[[r["j"], r["m"], r["exact"], r["bound"], r["dist"], r["slack"]] for r in rows], worst=max(rows, key=lambda r: r["exact"] / r["bound"]), worst_dist=max(rows, key=lambda r: r["dist"] / max(r["slack"], 1e-300)), sym_diff=ra(lambda r: abs(r["exact"] - r["exact_neg"])))
    c = out["checks"]["cols"]; say(f"cols: max exact/bound {c['max_ratio']:.4f} ({c['max_ratio_small']:.4f} over the columns with a bound below 1) (-mu: {c['max_ratio_neg']:.4f}), max dist/slack {c['max_dist_over_slack']:.4f}, mu-symmetry |diff| {c['sym_diff']:.1e}")
    # the column of w
    iw = len(Zc) - 1; o, ow, nrm, res = exact(-1, 0); a, aw = approx(iw); dist = float(np.abs(o - a).sum() + abs(ow - aw)); h = 1e-4; fp = ref.value(Y, w + h); fm = ref.value(Y, w - h); dq = (fp - fm) / (2 * h)
    f, _ = ref.dF(np.zeros_like(Y), 1.0); out["checks"]["omega"] = dict(exact=nrm, bound=R["zw"], ratio=nrm / R["zw"], dist=dist, slack=R["zw"] - float(np.abs(a).sum() + abs(aw)), quotient_diff=float(np.abs(dq - f).sum()), quotient_norm=float(np.abs(f).sum()), quotient_h=h)
    q = out["checks"]["omega"]; say(f"omega: exact {q['exact']:.3e} bound {q['bound']:.3e} ratio {q['ratio']:.4f}; difference quotient vs dual: {q['quotient_diff']:.1e} of {q['quotient_norm']:.1e}")
    # j >= J + 2 and |mu| > M2
    hi = [(j, m) for j in (J + 2, J + 3, J + 4, J + 6, J + 10) for m in (1, 3, 5, 9, 15, 25, 41, M2 + 2)]; wi = [(j, m) for j in (0, 1, J, J + 1) for m in (M2 + 2, M2 + 6, M2 + 20, Lm + 4, Lm + 20)]
    out["checks"]["high"] = dict(bound=R["high"], ratios=[exact(j, m)[2] / R["high"] for j, m in hi]); out["checks"]["wide"] = dict(bound=R["wide"], ratios=[exact(j, m)[2] / R["wide"] for j, m in wi])
    say(f"high: max exact/bound {max(out['checks']['high']['ratios']):.4f};  wide: max exact/bound {max(out['checks']['wide']['ratios']):.4f}")
    # E in high precision
    skip = kw.get("skip", "").split(","); out["checks"]["round"] = roundcheck(R, kw.get("module", os.path.join(HERE, "nk_point.py")), say) if "roundcheck" in kw else dict(ratio=0.0, skipped=True)
    out["checks"]["E"] = E_check(R, st, ref, N2, L2, say) if "E" not in skip else dict(ratio=0.0, skipped=True)
    # second derivative: central differences of F, X' applied
    out["checks"]["sup"] = supcheck(R, ref, Y, X, jb, mb, L2, rng, say) if "sup" not in skip else dict(ratio=0.0, skipped=True)
    sec = second(R, ref, Y, X, jb, mb, n, L2, rng, say) if "second" not in skip else dict(ratio=0.0, skipped=True); out["checks"]["second"] = sec
    if "out" in kw: json.dump(out, open(kw["out"], "w"), indent=1, default=float)
    ratios = dict(cols=c["max_ratio"], cols_neg=c["max_ratio_neg"], dist=c["max_dist_over_slack"], omega=q["ratio"], high=max(out["checks"]["high"]["ratios"]), wide=max(out["checks"]["wide"]["ratios"]), E=out["checks"]["E"]["ratio"], fields=out["checks"]["fields"]["ratio"], round=out["checks"]["round"]["ratio"], second=sec["ratio"], sup=out["checks"]["sup"]["ratio"], omega_dist=q["dist"] / q["slack"] if q["slack"] > 0 else np.inf)
    ok = all(v <= 1 for v in ratios.values()); say("largest ratios:", {k: round(float(v), 4) for k, v in ratios.items()}); print("PASS" if ok else "FAIL", f"(mutate {mutate})", flush=True); return 0 if ok else 1


def E_check(R, st, ref, N2, L2, say):
    """E of State (an enclosure, the polynomial of midpoints and the norm eps of the rest) against the fixed point at 200 bits"""
    from flint import acb, acb_poly, arb, ctx
    ctx.prec = 200; e = Fraction(R["ef"]); eb = arb(e.numerator) / e.denominator; e1 = eb / (1 - eb); rho = arb(R["fr"].numerator) / R["fr"].denominator; N, L = min(N2, st.N, int(kw.get("Ebox", 45))), min(L2, st.L); S = 4 * L + 3; w = R["w"]      # E at power j needs only the lower powers, so the first N powers are exact
    Ya = R["Ya"]; Mc = R["Mc"]
    def pk(a): return acb_poly([x for r in a for x in list(r) + [acb(0)] * (S - len(r))])
    def mul(a, b): p = (pk(a) * pk(b)).coeffs(); p += [acb(0)] * ((2 * N + 1) * S - len(p)); return [[p[j * S + 2 * L + k].mid() for k in range(-L, L + 1)] for j in range(N + 1)]
    z = [[acb(0)] * (2 * L + 1) for _ in range(N + 1)]
    def emb(a): o = [list(r) for r in z]; [o[j].__setitem__(L + k, a[j][Mc + k]) for j in range(min(len(a), N + 1)) for k in range(-min(Mc, L), min(Mc, L) + 1)]; return o
    Y = emb(Ya); add = lambda a, b, s=1, t=1: [[(x * s + y * t) for x, y in zip(p, q)] for p, q in zip(a, b)]
    u = lambda a: [[acb(0)] * (2 * L + 1)] + [[x * rho for x in r] for r in a[:-1]]
    Ig = lambda a: [[acb(0)] * (2 * L + 1)] + [[x * rho / (2 * (j + 1)) for x in r] for j, r in enumerate(a[:-1])]
    Bf = lambda a: [[x * 2 * (j + 1) / acb(2 * j + 2, k * w) / rho for k, x in zip(range(-L, L + 1), r)] for j, r in enumerate(a[1:])] + [[acb(0)] * (2 * L + 1)]
    def ex(q):
        out = [list(r) for r in z]; out[0][L] = acb(1); t = [list(r) for r in out]
        for k in range(1, N + 1): t = [[x / k for x in r] for r in mul(t, q)]; out = add(out, t)
        return out
    Yw = [[x.mid() for x in r] for r in Y]; E = [[x / 2 for x in r] for r in mul(Yw, Yw)]; Y2 = [list(r) for r in E]; t0 = time.time()
    for it in range(60):
        c = ex(Ig(E)); Z = Bf(mul(c, Yw)); P = add(Y2, [[x * eb / 2 for x in r] for r in u(mul(Z, Z))]); t = add(P, E, 1, -1); En = add(P, [[x * e1 for x in r] for r in u(mul(E, t))])
        En = [[x / (1 + e1 * (2 * j + 2)) for x in r] for j, r in enumerate(En)]; d = sum((abs(x - y) for p, q in zip(En, E) for x, y in zip(p, q)), arb(0)); E = En
        if d < arb(10) ** -45: break
    E0 = st.E.rows(); eps = st.E.e; lo = min(L, st.E.L); dif = arb(0)         # eps bounds all the powers, the compared rows are a part of them
    for j in range(N + 1):
        for k in range(-L, L + 1): dif += abs(E[j][L + k] - (E0[j][st.E.L + k] if j < len(E0) and abs(k) <= lo else acb(0)))
    tot = float(dif.abs_upper()); say(f"E at 200 bits ({it + 1} iterations, {time.time() - t0:.0f} s): |E - E_State| {tot:.2e}, eps {eps:.2e}")
    return dict(diff=tot, eps=float(eps), ratio=tot / max(float(eps), 1e-30), iterations=it + 1, last=float(d.abs_upper()))


def supcheck(R, ref, Y, X, jb, mb, L2, rng, say, per=12):
    """sup(x), the bound of |X' A c B(c Y')| on the complex ball |dY| + |dw| <= x, against the reference at random complex points of the sphere |dY| + |dw| = x
    (a few coordinates, or all of them, or w alone), E solved afresh at each point"""
    w0 = ref.w; rows = []
    def Kv(Yp, wp):
        r2 = Ref(Yp, wp, ref.e, ref.rho, ref.N2, ref.L2); K = r2.a(wp) * r2.G; v = np.append(K[jb, L2 + mb], 0.0); o = K.copy(); o[jb, L2 + mb] = 0; return float(np.abs(X @ v).sum() + np.abs(o).sum()), r2.err
    for x in (0.01, 0.03, 0.1, 0.3, 1.0):
        bound = float(R["sup"](x))
        if not np.isfinite(bound): rows.append(dict(x=x, bound=bound, worst=None)); continue
        worst = 0.0; nbad = 0
        for t in range(per):
            dY = np.zeros_like(Y); dw = 0j; kind = t % 4
            if kind == 0: idx = [(int(rng.integers(0, R["J"] + 1)), int(rng.choice([-7, -5, -3, -1, 1, 3, 5, 7]))) for _ in range(4)]
            elif kind == 1: idx = [(j, m) for j in range(R["J"] + 1) for m in (-3, -1, 1, 3)]
            elif kind == 2: idx = [(0, 1), (0, -1), (1, 1), (1, -1)]
            else: idx = []
            for j, m in idx: dY[j, L2 + m] = rng.normal() + 1j * rng.normal()
            nrm = np.abs(dY).sum(); wfrac = 1.0 if kind == 3 else (0.5 if rng.random() < 0.5 else 0.0)
            if nrm > 0: dY *= x * (1 - wfrac) / nrm
            dw = x * wfrac * np.exp(2j * np.pi * rng.random()); v, res = Kv(Y + dY, w0 + dw); worst = max(worst, v); nbad += res > 1e-9
        rows.append(dict(x=x, bound=bound, worst=worst, ratio=worst / bound, unconverged=int(nbad)))
    fin = [r_ for r_ in rows if r_["worst"] is not None]; say("sup on the complex ball: " + ", ".join(f"x {r_['x']:g}: {r_['worst']:.2e} / {r_['bound']:.2e}" for r_ in fin) + f"; infinite for {[r_['x'] for r_ in rows if r_['worst'] is None]}")
    return dict(rows=rows, ratio=max([r_["ratio"] for r_ in fin], default=0.0))


def second(R, ref, Y, X, jb, mb, n, L2, rng, say):
    """|X' F''(x)(h, h)| for unit h, from central differences of the reference F (E solved at each point), against C"""
    C, r = R["C"], R["r"]; rows = []
    if not np.isfinite(C): r = 1e-6; C = min(2 * R["sup"](x) / (x - r) ** 2 for x in np.geomspace(0.02, 2.5, 50) if x > 2 * r); say(f"the code's C is infinite (Z > 1): C at the radius {r:g} from its sup instead: {C:.3e}")
    w = ref.w; t = 2e-3
    def Fv(dY, dw): return Ref(ref.Y + dY, w + dw, ref.e, ref.rho, ref.N2, ref.L2).F1
    dirs = [(j, m) for j in (0, 1, 2, 4, R["J"]) for m in (1, 3, min(7, R["M"]))] + [(-1, 0)]
    for j, m in dirs:
        hY = np.zeros_like(Y); hw = 0.0
        if j >= 0: hY[j, L2 + m] = 1.0
        else: hw = 1.0
        for sgn in (1.0,):
            x = np.zeros_like(Y); xw = 0.0; fp, fm, f0 = Fv(x + t * hY, xw + t * hw), Fv(x - t * hY, xw - t * hw), ref.F1; d2 = (fp - 2 * f0 + fm) / t ** 2
            v = np.append(d2[jb, L2 + mb], 0.0); xv = X @ v; o = d2.copy(); o[jb, L2 + mb] = 0; val = float(np.abs(xv).sum() + np.abs(o).sum()); rows.append(dict(j=j, m=m, val=val))
    w0 = R["mt"].w0; guard = {f"{x:g}": float(R["sup"](x * w0)) for x in (0.5, 0.9, 1.1, 2.0)}         # the complex ball must stay inside |dw| < w: a finite value for x >= 1 is a bound that does not hold
    ratio = max(r_["val"] for r_ in rows) / C; say(f"sup(x w) for x = 0.5, 0.9, 1.1, 2: {guard}"); say(f"second: max |X' F''(h,h)| {max(r_['val'] for r_ in rows):.3e} against C {C:.3e}"); return dict(rows=rows, C=C, ratio=ratio, sup_guard=guard)


if __name__ == "__main__": sys.exit(main())
