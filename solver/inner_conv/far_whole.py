#!/usr/bin/env python3
"""far_whole.py: nk_forecast.py's bounds with the far matrices saved, and the float64 defect of the box with the far parametrix of far_inverse.py (#89).
*numerical evidence*, nothing here is a bound; the rigorous machinery of nk_point.py is untouched.

    far_whole.py save STATE D J M --vout=FILE.npz [nk_forecast.py's options]    runs nk_forecast.py and saves V, X and the row and column labels
    far_whole.py table --csv=FILE.csv LABEL=LOG ...                              one row per nk_forecast.py log: its result line, and the wide(M2) lines
    far_whole.py q STATE --csv=FILE.csv [--mutate=rho] --Jc=90 --Mc=13 --M2=21 --d1=28 --dN=40
                                                                                  the contraction number q of nk_point.py's State against rho (J 84, M 13 centre)
    far_whole.py sv FILE.npz [--mutate=pin]                                       the largest singular values of X' of a saved run and the true float64 residual of X' V
"""
import sys
import numpy as np

import nk_forecast
import nk_point as K


def parts(s, o):
    """the terms of the largest block, next, high and wide bounds of Point.bounds, rebuilt from the same fields (no bound of its own)"""
    mt, X, V, n = s.mt, s.X, s.mt.V, s.n; jj, mc = mt.cols; J, M, Lm, N1, ins = s.J, s.M, s.Lm, s.N1, s.inside; ex = s.exact
    inb = (mt.jr <= J) & (abs(mt.mr) <= M); idx = np.array([s.half[(int(a), int(b))] for a, b in zip(jj[ins], mc[ins])]); ci = np.nonzero(ins)[0]
    Vin = -V[inb]; Vin[idx, ci] += 1; H = X[:, :n] @ Vin; H[:, np.nonzero((jj == 0) & (mc == 1))[0]] += X[:, n:n + 1]; H[idx, ci] -= 1; H[n, -1] -= 1
    Hs = np.abs(H).sum(0)[:-1]; outV = np.concatenate([np.abs(V[:, c:c + 800][~inb]).sum(0) for c in range(0, V.shape[1], 800)])[:-1]
    col = np.abs(X).sum(0) * (1 + 1e-10); gt = (K.g4(n + 2) * ((col[:n] @ np.abs(Vin)) + col[n]))[:-1]; errV = o["errV"][:-1]; errf = o["err"] - o["errV"].max(); z = o["z"]
    b0, XA, w0, e0 = o["b0"], o["XA"], o["w0"], o["e0"]; Amax = 1 / np.sqrt(1 + (w0 * 0.999999) ** 2) + e0; aN = 1 / (2 * N1 + 3) + e0
    print(f"err {o['err']:.4g} = errf {errf:.4g} + errV max {o['errV'].max():.4g}; XA {XA:.3g} Op {b0.op:.4g} back {b0.back:.4g} rem {mt.rem:.2g} m_it {mt.m_it}; XA*Op*1e-13 {XA * b0.op * 1e-13:.4g}; XA*rem*back {XA * mt.rem * b0.back:.4g}", flush=True)
    sg = np.arange(0.05, 0.9, 0.05); xs = np.arange(1.05, 1.75, 0.05); size = lambda b, f: b.op * f if b.q < 1 else np.inf
    fs, fx = [K.Norms(mt, sigma=g) for g in sg], [K.Norms(mt, x=x) for x in xs]; enclosed = lambda ws, i, at, ok=None: next((ws[k] for k in range(int(i), -1, -1) if (ok(ws[k]) if ok else ex(*at(ws[k])) is not None)), ws[0])
    at_s, at_x = lambda g: (g, 1.0), lambda x: (0.0, x)
    best_s = lambda *k, ok=None: sorted({enclosed(sg, np.argmin([size(b, np.exp(-g * q)) for g, b in zip(sg, fs)]), at_s, ok) for q in k}); best_x = lambda *k: sorted({enclosed(xs, np.argmin([size(b, x ** -float(q)) for x, b in zip(xs, fx)]), at_x) for q in k})
    sgc, xsc = best_s(Lm + 1 - s.M2, Lm + 1, 2 * Lm + 2 - s.M2 - M), best_x(N1 - J, N1 + 1); sig, pw = [K.Norms(mt, sigma=g, exact=ex) for g in sgc], [K.Norms(mt, x=x, exact=ex) for x in xsc]
    moved = lambda k, sig=sig, sg=sgc: min(size(b, np.exp(-g * k)) for g, b in zip(sg, sig)); raised = lambda k: min(size(b, x ** -float(k)) for x, b in zip(xsc, pw))
    print(f"cut norms: sigma {sgc}, x {xsc}; Lm {Lm} N1 {N1} J {J} M {M} M2 {s.M2}; Amax {Amax:.4g} aN {aN:.4g}", flush=True)
    for name, sel in (("block", ins), ("next", ~ins)):
        c = int(np.argmax(np.where(sel, z, -1))); m, j = int(mc[c]), int(jj[c]); t1, t2, t3 = Amax * moved(Lm + 1 - m), XA * moved(2 * Lm + 2 - m - M), aN * raised(N1 + 1 - j)
        rest = z[c] - (Hs[c] + outV[c] + gt[c] + 1e-14 + errf + errV[c])
        print(f"{name} {z[c]:.6g} at column j {j} mu {m}: |X'V-1| {Hs[c]:.3g}, outside block {outV[c]:.3g}, g4 term {gt[c]:.3g}, errf {errf:.3g}, errV {errV[c]:.3g}, cut {rest:.6g} = Amax*moved(Lm+1-m) {t1:.4g} + XA*moved(2Lm+2-m-M) {t2:.4g} + aN*raised(N1+1-j) {t3:.4g} (sum {t1 + t2 + t3:.6g})", flush=True)
    far = o["far"]; rf = s.rf; ef = e0 + s.reach[0]; wf = w0 * 0.999999 / s.reach[1]; near = None
    print(f"high {o['high']:.5g} = (1/(2J+3)+ef) {(1 / (2 * J + 3) + ef):.4g} x (c^2/rho {far.n['c'] ** 2 / rf:.4g} + d0*back/(J+3) {far.d0 * far.back / (J + 3):.4g}) + errf {errf:.4g}; ef {ef:.4g}", flush=True)
    held = lambda **at: K.Norms(mt, exact=ex, near=near, **at).q < 1; xb = enclosed(xs, np.argmin([b.op / np.log(x) if b.q < 1 else np.inf for x, b in zip(xs, fx)]), at_x, lambda x: held(x=x)); lift = 2 * K.Norms(mt, x=xb, exact=ex, near=near).op / (np.e * np.log(xb)) * (1 + 1e-9)
    sigf, sgf = o["sigf"], o["sgf"]; Af = 1 / np.sqrt(1 + wf ** 2) + ef; mv = lambda k: min(size(b, np.exp(-g * k)) for g, b in zip(sgf, sigf)); aw = o["aw"]
    for M2 in (s.M2, 91, 121, 141):
        best = None
        for k in range(4, M2 + 2 - M):
            x = (M2 + 2 - k) * wf; g = 1 / (2 * x) + 1 / x ** 2; T = [g * (far.n["c"] ** 2 / rf + far.d0 * far.n["c"] * far.n["W"] / 2), far.d0 * rf * far.n["G"] / (2 * x), ef * min(far.op, ((2 * J + 3) * far.op + lift) / x), Af * mv(k), s.reach[2] * sum(aw[m] * mv(M2 + 2 - m) for m in range(1, M + 1, 2))]
            if best is None or sum(T) < sum(best[1]): best = (k, T)
        print(f"wide(M2 {M2}) {sum(best[1]) + errf:.5g} at k {best[0]}: g*(c^2/rho+..) {best[1][0]:.4g}, far G {best[1][1]:.4g}, ef*op {best[1][2]:.4g}, Af*moved {best[1][3]:.4g}, land {best[1][4]:.4g}, errf {errf:.4g}", flush=True)


def save_run():
    out = K.kw["vout"]; orig = K.Point.bounds

    def bounds(s, *a, **k):
        o = orig(s, *a, **k); mt = s.mt; jj, mc = mt.cols
        np.savez(out, V=mt.V, X=s.X, inside=s.inside, jr=mt.jr, mr=mt.mr, jj=jj, mc=mc, z=o["z"], zw=o["zw"], high=o["high"], wide=o["wide"], err=o["err"], XA=o["XA"],
                 J=s.J, M=s.M, M2=s.M2, N1=s.N1, Lm=s.Lm, rho=s.rf, e=mt.e0, w=mt.w0, n=s.n, errV=o["errV"])
        if "parts" in K.kw:
            try: parts(s, o)
            except Exception:
                import traceback; traceback.print_exc()
        return o
    K.Point.bounds = bounds; return nk_forecast.main()


def table(csv_out, items):
    import re
    with open(csv_out, "w") as h:
        h.write("label,rho,J,M,M2,Xn,XA,Op,R,err,block,next,high,wide_M2,wide_91,wide_121,wide_141,time_s\n")
        for it in items:
            lab, log = it.split("=", 1); s = open(log).read()
            m = re.search(r"\[\s*(\d+) s\] J (\d+) M (\d+) M2 (\d+) rho ([\d.]+): \|X'\| (\S+) \|X'A\| (\S+) Op (\S+); R (\S+); err (\S+); block (\S+); next (\S+) \(cuts \S+\); high (\S+); wide\(M2 \d+\) (\S+);", s)
            w = {k: re.search(r"M2 %d: wide = (\S+)" % k, s).group(1) for k in (91, 121, 141)}
            h.write(",".join([lab, m.group(5), m.group(2), m.group(3), m.group(4)] + [m.group(i) for i in (6, 7, 8, 9, 10, 11, 12, 13, 14)] + [w[91], w[121], w[141], m.group(1)]) + "\n")


def qscan(state, csv_out, mut=None):
    from fractions import Fraction
    rows = []
    for fr in (["21/1024", "23/1024", "26/1024", "28/1024", "31/1024"] if mut == "rho" else ["41/1024", "46/1024", "51/1024", "56/1024", "61/1024"]):
        e = 1 / K.arb(58); s = K.Point(e, Fraction(fr), 84, 13, lambda *a: None)
        try:
            s.newton(*s.load(state), 1e-14, 12); s.defect(s.Ya, s.w, s.st.Eh, True); q, eps = "", ""; ok = 1
        except AssertionError as ex:
            q, eps = ex.args[0]; ok = 0
        rows.append((fr, float(Fraction(fr)), ok, q, eps))
    with open(csv_out, "w") as h:
        h.write("rho_fraction,rho,state_ok,q,eps\n")
        for r in rows: h.write(",".join(str(v) for v in r) + "\n")
    return 0 if rows[0][2] == 1 and rows[-1][2] == 0 else 1


def sv(f, mut=None):
    z = np.load(f); X = z["X"]; V = z["V"]; inside, jr, mr, jj, mc = z["inside"], z["jr"], z["mr"], z["jj"], z["mc"]; J, M, n = int(z["J"]), int(z["M"]), int(z["n"])
    s = np.linalg.svd(X, compute_uv=False); inb = (jr <= J) & (abs(mr) <= M); mo = np.arange(-M, M + 1)[::2] if M % 2 else np.arange(-M + 1, M, 2); nm = len(mo)
    half = {(j, m): j * nm + i for j in range(J + 1) for i, m in enumerate(mo)}
    Vin = -V[inb]; idx = np.array([half[(int(a), int(b))] for a, b in zip(jj[inside], mc[inside])]); ci = np.nonzero(inside)[0]; Vin[idx, ci] += 1
    H = X[:, :n] @ Vin; H[idx, ci] -= 1; om = np.nonzero((jj == 0) & (mc == 1))[0]
    if mut != "pin": H[:, om] += X[:, n:n + 1]
    cs = np.abs(H).sum(0)[:-1][inside]
    print(f"{f}: largest singular values of X' {s[0]:.3e} {s[1]:.3e} {s[2]:.3e}; residual |X'V - 1| of the inside columns: max {cs.max():.3e}, median {np.median(cs):.3e}")
    return cs.max()


if __name__ == "__main__":
    a0 = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a0 and a0[0] == "table":
        table(next(v[6:] for v in sys.argv if v.startswith("--csv=")), a0[1:]); sys.exit(0)
    if a0 and a0[0] == "q":
        mut = next((v[9:] for v in sys.argv if v.startswith("--mutate=")), None)
        sys.exit(qscan(a0[1], next(v[6:] for v in sys.argv if v.startswith("--csv=")), mut))
    if a0 and a0[0] == "sv":
        mut = next((v[9:] for v in sys.argv if v.startswith("--mutate=")), None); sys.exit(0 if sv(a0[1], mut) < 1e-3 else 1)
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a and a[0] == "save":
        sys.argv = [sys.argv[0]] + sys.argv[2:]; sys.exit(save_run())
    print(__doc__); sys.exit(2)
