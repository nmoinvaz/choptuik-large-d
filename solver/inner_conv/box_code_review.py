#!/usr/bin/env python3
"""box_code_review.py: a referee's own computations on the changes of nk_point.py and nk_box_join_curv.py behind the box runs of the second solution (#361, proof/A_all_box_code_review.md).

    box_code_review.py selftest CENTRE.json WORKDIR      every check below and its mutation as processes, with the exit code each must give (about 15 minutes, one core, 3 GB)
    box_code_review.py rows CENTRE.json J M [--chunk=3 ...nk_point options] [--mutate=low]      A.1: the lowest nonzero row of every array of the chain, on whole arrays, against j0 - 1 of its piece
    box_code_review.py compare CENTRE.json J M --old=FILE --new=FILE [options] [--mutate=ulp]    A.3: V, the step count and `weighted` of two nk_point.py files at one point, bit for bit
    box_code_review.py moduli CENTRE.json J M --new=FILE [options] [--mutate=round]    A.2: the chain on the moduli in float64 against 80 bits (needs np.longdouble of 80 bits: x86 only; it stops with a message on ARM Macs)
    box_code_review.py series CENTRE.json --source=nk_point.py of 1dde7ce1c [--e=0,1e-4] [--mutate=series|slope]      B.4, B.5: the majorant series in ball arithmetic against Point.curvature, slope and grow
    box_code_review.py diffs CENTRE.json --source=... [--e=0,1e-4 --r=1e-16,0.2 --syn=1 --w=0.5] [--mutate=low|class]    B.6: second differences of K from my own evaluation against the bound
    box_code_review.py nodes [--a=1b30b671c --b=1dde7ce1c]      C.7: the definitions of nk_point.py that differ between two commits, by syntax tree (run in the repository)
    box_code_review.py plant DIR CENTRE.json [nk_box options]      C.8: 27 planted samples for nk_box.py join (PLANT_FAULT=z|C|tag in the environment plants a fault)
    box_code_review.py reflect [--J=45 --M=41 --mutate=asym], box_code_review.py xsym DIR J M [--mutate=asym]      C.9: is X'(e) symmetric under the reflection to the bit?

Run from solver/inner_conv (the commands read the files nk_point.py needs there) and under `nice -n 10`. Exit 0 when every check passes; each mutation must exit 1."""
import sys
from fractions import Fraction

import numpy as np

args = [v for v in sys.argv[1:] if not v.startswith("--")]
opt = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
mutate = opt.get("mutate")


def rows_check():
    """arrays of nk_point.Matrices.sweep on whole arrays: the lowest row that is not zero, per piece"""
    import nk_point
    from nk_point import Matrices, Point
    from flint import arb
    import json

    f, J, M = args[1], int(args[2]), int(args[3]); D = json.load(open(f))["D"]
    e = 0 if D == "inf" else 1 / (Fraction(D) - 2); step = int(opt.get("chunk", 12))
    log = []

    class Whole(Matrices):
        lo = property(lambda s: 0, lambda s, v: None)

    def watch(name):
        base = getattr(Matrices, name)

        def f(self, *a, **k):
            out = base(self, *a, **k)
            low = np.nonzero(np.abs(out).reshape(len(out), -1).max(1) > 0)[0]
            log.append((len(done), name, int(low.min()) if len(low) else 10 ** 9, bool(self.ab)))
            return out
        return f

    done = []
    for name in ("unit", "mul", "B", "I", "propagate"): setattr(Whole, name, watch(name))
    sweep = Matrices.sweep

    def sweep_put(self, put):
        def p(c0, nk, P):
            low = np.nonzero(np.abs(P).reshape(len(P), -1).max(1) > 0)[0]
            log.append((len(done), "result", int(low.min()) if len(low) else 10 ** 9, bool(self.ab))); done.append(1); put(c0, nk, P)
        done.clear(); return sweep(self, p)
    Whole.sweep = sweep_put
    pt = Point(arb(0) if D == "inf" else arb(e.numerator) / e.denominator, Fraction(nk_point.kw.get("rho", "41/1024")), J, M, lambda *v: None)
    full, w, Eh = pt.load(f); pt.defect(pt.real(full), w, Eh, True, 5); pt.st.derivative_fields()
    mt = Whole(pt.st, J, pt.M2, pt.Lm, pt.N1, pt.tol)
    mt.weighted(np.random.default_rng(3).random(len(mt.jr)))
    pieces = list(range(0, J + 2, step)) + [None]; bad = 0; worst = {}
    for piece, name, low, ab in log:
        j0 = pieces[piece % len(pieces)]; lo = (j0 or 0) if mutate == "low" else max((j0 or 0) - 1, 0)
        worst[name] = min(worst.get(name, 10 ** 9), low - lo if low < 10 ** 9 else 10 ** 9)
        if low < lo: bad += 1
    print(f"D {D}, J {J}, M {M}, {len(pieces)} pieces of {step} powers, {len(log)} arrays; lowest nonzero row minus (j0 - 1), per operator: " + ", ".join(f"{k} {v}" for k, v in worst.items()))
    print(f"{'PASS' if not bad else 'FAIL'}: {bad} arrays have a nonzero row below j0 - 1")
    return 0 if not bad else 1


class Fields:
    """K = A_e(c B(c Y)) in float64 numpy, written from the equations of nk_point.py's docstring and sharing no code with it: arrays [power, harmonic + L], powers scaled by rho^j"""
    def __init__(s, rho, N, L, e):
        from scipy.signal import fftconvolve
        s.rho, s.N, s.L, s.e = rho, N, L, e; s.e1 = e / (1 - e); s.j = np.arange(N + 1)[:, None]; s.mu = np.arange(-L, L + 1)[None]
        s.mul = lambda a, b: fftconvolve(a, b)[:N + 1, L:3 * L + 1]
        s.H = 1 / (1 + s.e1 * (2 * s.j + 2))
    def I(s, f): out = np.zeros_like(f); out[1:] = f[:-1] * (s.rho / 2 / s.j[1:]); return out
    def u(s, f): out = np.zeros_like(f); out[1:] = f[:-1] * s.rho; return out
    def B(s, f, w): out = np.zeros_like(f); out[:-1] = (2 * (s.j[:-1] + 1) / (2 * s.j[:-1] + 2 + 1j * s.mu * w) / s.rho) * f[1:]; return out
    def A(s, f, w): return (1 + s.e * (2 * s.j + 1)) / (2 * s.j + 1 + 1j * s.mu * w) * f
    def exp(s, f):
        c, term = np.zeros_like(f), np.zeros_like(f); c[0, s.L] = term[0, s.L] = 1
        for n in range(1, 80):
            term = s.mul(term, f) / n; c = c + term
            if np.abs(term).sum() < 1e-18: break
        return c
    def fields(s, Y, w):
        YY = s.mul(Y, Y) / 2; E = YY.copy()
        for it in range(40):
            if not s.e: break
            c = s.exp(s.I(E)); Z = s.B(s.mul(c, Y), w); P = YY + s.e / 2 * s.u(s.mul(Z, Z)); new = s.H * (P + s.e1 * s.u(s.mul(E, P - E))); gap = np.abs(new - E).sum(); E = new
            if gap < 1e-11 * np.abs(E).sum(): break
        c = s.exp(s.I(E)); W = s.mul(c, Y); Z = s.B(W, w); P = YY + s.e / 2 * s.u(s.mul(Z, Z)) if s.e else YY
        return dict(Y=Y, c=c, W=W, Z=Z, G=s.mul(c, Z), E=E, P=P)
    def K(s, Y, w): return s.A(s.fields(Y, w)["G"], w)
    def norms(s, F): return {k: float(np.abs(v).sum()) for k, v in F.items()}


def centre(path, rho, Jc, Mc, N, L):
    import json
    o = json.load(open(path)); Y = np.zeros((N + 1, 2 * L + 1), complex); g = float(Fraction(rho) / Fraction(o["rho"]))
    for v in o["Y"]:
        if v[0] <= Jc and abs(v[1]) <= Mc: Y[v[0], v[1] + L] = complex(v[2] + (v[4] if len(v) > 4 else 0), v[3] + (v[5] if len(v) > 4 else 0)) * g ** v[0]
    return Y, float(o["omega"][:40])


def majorant(n, rho, e, w0, cap, ay=1, bw=1):
    """the power series in t of S(t)/XA = k(t) Gm(t), with Gm from the scalar relations of A_all.md section 7 solved by Picard steps on series (ball arithmetic)"""
    from flint import arb, arb_series, ctx
    ctx.prec = 200; ctx.cap = cap; a = lambda x: arb(float(x)); t = arb_series([0, 1]); r = a(rho); ee = a(e); tau = ee / (1 - ee); nY, nc, nZ, nE, nG = (a(n[k]) for k in ("Y", "c", "Z", "E", "G"))
    y = nY + ay * t; kk = 1 / (1 - bw * t / a(w0)); p0 = (nY * nY + ee * r * nZ * nZ) / 2; base = p0 + tau * r * nE * (p0 + nE); d = arb_series([0])
    for _ in range(400):
        c = nc * (r * d / 2).exp(); zz = kk * (nZ + (c * y - nc * nY) / r); En = nE + d; p = (y * y + ee * r * zz * zz) / 2; new = p + tau * r * En * (p + En) - base
        if all(abs(float((new - d)[i])) < 1e-60 for i in range(cap)): d = new; break
        d = new
    else: raise SystemExit("the series of d did not settle")
    c = nc * (r * d / 2).exp(); zz = kk * (nZ + (c * y - nc * nY) / r); return kk * (nG + c * zz - nc * nZ)


def program(path_source, name):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path_source); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def series_check():
    """B.5: the series' own S''(r) at the center, e = 0 and e = 1e-4, against Point.curvature of 1dde7ce1c"""
    from types import SimpleNamespace
    rho = 1 / 36; N, L, Jc, Mc = int(opt.get("N", 210)), int(opt.get("L", 251)), int(opt.get("J", 130)), int(opt.get("M", 121)); Y, w = centre(args[1], "1/36", Jc, Mc, N, L); mod = program(opt["source"], "nk_point_1dde"); ok = True; cap = int(opt.get("cap", 60))
    for e in [float(v) for v in opt.get("e", "0,1e-4").split(",")]:
        F = Fields(rho, N, L, e); n = F.norms(F.fields(Y, w)); n.update(Y1=0.0, Z1=0.0, R1=0.0); XA = float(opt.get("XA", 1.249e9)); r = float(opt.get("r", 2.23e-16)); S = majorant(n, rho, e, w, cap); c = [float(S[i]) * XA for i in range(cap)]
        mine = sum(k * (k - 1) * c[k] * r ** (k - 2) for k in range(2, len(c))) * (100 if mutate == "series" else 1); C, at = mod.Point.curvature(SimpleNamespace(rf=rho), r, XA, n, w, e)
        cauchy = min(4 * XA * mod.grow(n, rho, e, y1=x, k=1 / (1 - x / w))["G"] / (1 - x / w) / (x - r) ** 2 for x in np.geomspace(0.02, 2.5, 50) if 2 * r < x < 0.99 * w and mod.grow(n, rho, e, y1=x, k=1 / (1 - x / w)))
        print(f"e {e:g}: |c| {n['c']:.6f} |Z| {n['Z']:.6f} |G| {n['G']:.6f} |E| {n['E']:.4f} |Y| {n['Y']:.4f} w {w:.6f}; series s_0..s_3 / XA {c[0] / XA:.6g} {c[1] / XA:.6g} {c[2] / XA:.6g} {c[3] / XA:.6g}")
        print(f"   S''(r) from the series {mine:.6e}; Point.curvature {C:.6e} (t {at:.3f}), {C / mine:.4f} times; Cauchy's {cauchy:.4e}, {cauchy / C:.1f} times it")
        ok &= C >= mine
        sl = mod.slope(n, rho, e, w) * (2 if mutate == "slope" else 1); s1 = c[1] / XA; low0 = n["G"] * (1 - 1e-12) <= float(S[0])
        print(f"   S(0) {float(S[0]):.9g}, |G| (1 - 1e-12) {n['G'] * (1 - 1e-12):.9g}: below {low0}; slope(n, ...) {sl:.9g}, series s_1 {s1:.9g}: {sl / s1:.12f} times it")
        ok &= low0 and 1 - 1e-9 <= sl / s1 <= 1
        for t in (0.02, 0.1, 0.5, 1.0, 2.0):
            g = mod.grow(n, rho, e, y1=t, k=1 / (1 - t / w))
            if g is None: print(f"   t {t}: grow gives None"); continue
            up, ser = g["G"] / (1 - t / w), sum(float(S[i]) * t ** i for i in range(cap)); tail = float(S[cap - 1]) * t ** (cap - 1); ok &= up >= ser * (1 - 1e-12)
            print(f"   t {t}: grow's k G {up:.9g}, the series {ser:.9g} (last term {tail:.1e}): grow is {up / ser - 1:.2e} above")
    print("PASS" if ok else "FAIL"); return 0 if ok else 1


def diffs_check():
    """B.6: second differences of K at random points x0 + y and directions h, k against Point.curvature, with X' = 1 (so |X'A| is the largest entry of A)"""
    from types import SimpleNamespace
    rho = 1 / 36; N, L, Jc, Mc = int(opt.get("N", 80)), int(opt.get("L", 120)), int(opt.get("J", 40)), int(opt.get("M", 60)); Y, w = centre(args[1], "1/36", Jc, Mc, N, L); mod = program(opt["source"], "nk_point_1dde"); rng = np.random.default_rng(int(opt.get("seed", 1))); ok = True; worst = 0.0
    if opt.get("syn"):
        Y = np.zeros_like(Y); w = float(opt.get("w", 1e-6))
        for q, row in enumerate(([1.0, 0.5], [0.8, 0.4], [0.5, 0.2])):
            for m, v in zip((1, 3), row): Y[q, L + m] = Y[q, L - m] = v
    nrm = lambda h: float(np.abs(h[0]).sum()) + abs(h[1])
    def direction(mass=None):
        h = np.zeros_like(Y); q = rng.integers(0, 12, 6); m = 2 * rng.integers(-6, 6, 6) + 1; h[q, L + m] = rng.normal(size=6) + 1j * rng.normal(size=6); a = rng.uniform() if mass is None else mass; z = rng.normal() + 1j * rng.normal() if opt.get("complex") else rng.normal()
        return h * (1 - a) / np.abs(h).sum(), z * a / abs(z)
    for e in [float(v) for v in opt.get("e", "0,1e-4").split(",")]:
        F = Fields(rho, N, L, e); n = F.norms(F.fields(Y, w)); n.update(Y1=0.0, Z1=0.0, R1=0.0); j, mu = np.arange(N + 1)[:, None], np.arange(-L, L + 1)[None]; XA = float(np.abs(((1 + e * (2 * j + 1)) / (2 * j + 1 + 1j * mu * w))[:, (np.arange(-L, L + 1) % 2 == 1)]).max()); ep = float(opt.get("eps", 2e-3))
        for r in [float(v) for v in opt.get("r", "1e-16,0.05,0.2").split(",")]:
            C, at = mod.Point.curvature(SimpleNamespace(rf=rho), r, XA, n, w, e); C /= 1000 if mutate == "low" else 1; best = 0.0; classes = {}
            pairs = [(direction(0.0), direction(0.0)), (direction(1.0), direction(1.0)), (direction(0.0), direction(1.0))] + [(direction(), direction()) for _ in range(int(opt.get("n", 12)))]
            ydir = (Y / np.abs(Y).sum() * 1.0, 0.0); pairs.append((ydir, ydir)); unit = lambda a: (lambda h: (h, 0.0) if a != "w" else (h, 1.0))(np.zeros_like(Y) if a == "w" else np.zeros_like(Y) + 0)
            def mode(a):
                h = np.zeros_like(Y)
                if a == "w": return h, 1.0
                h[a[0], L + a[1]] = 1.0; return h, 0.0
            ms = ["w"] + [(jj, m) for jj in range(int(opt.get("scanj", 3))) for m in range(-int(opt.get("scanm", 7)), int(opt.get("scanm", 7)) + 1) if m % 2]; pairs += [(mode(a), mode(b)) for i, a in enumerate(ms) for b in ms[i:]]
            for h, k in pairs:
                y0 = direction(); y = (np.abs(Y) / np.abs(Y).sum() * r, 0.0) if (opt.get('syn') and r > 1e-10) else ((y0[0] * r, y0[1] * r) if r > 1e-10 else (0 * y0[0], 0.0)); at_ = lambda a, b: (Y + y[0] + ep * (a * h[0] + b * k[0]), w + y[1] + ep * (a * h[1] + b * k[1]))
                v = lambda a, b: F.K(*at_(a, b)); d2 = (v(1, 1) - v(1, -1) - v(-1, 1) + v(-1, -1)) / (4 * ep * ep); got = float(np.abs(d2).sum()) / (nrm(h) * nrm(k)); best = max(best, got)
                if r < 1e-10 and (h[0] == 0).all() | (k[0] == 0).all() | True:
                    cls = 'w' * (abs(h[1]) > 0.5) + 'w' * (abs(k[1]) > 0.5); cls = {0: 'YY', 1: 'Yw', 2: 'ww'}[len(cls)] if (abs(h[1]) in (0.0, 1.0) and abs(k[1]) in (0.0, 1.0)) and (np.abs(h[0]).sum() in (0.0, 1.0) and np.abs(k[0]).sum() in (0.0, 1.0)) else None
                    if cls: classes[cls] = max(classes.get(cls, 0.0), got)
            worst = max(worst, best / C); ok &= best <= C
            if classes:
                sec = {c: 2 * XA * float(majorant(n, rho, e, w, 4, *ab)[2]) * (1 / 100 if mutate == "class" else 1) for c, ab in (("YY", (1, 0)), ("ww", (0, 1)))}; sec["Yw"] = XA * (float(majorant(n, rho, e, w, 4, 1, 1)[2]) - sec["YY"] / 2 / XA - sec["ww"] / 2 / XA) * (1 / 100 if mutate == "class" else 1)
                for c, v in classes.items(): ok &= v <= sec[c] * (1 + 1e-3); print(f"   pairs of single modes, class {c}: largest {v:.4e}, the series' own bound for the class {sec[c]:.4e}, {sec[c] / v:.2f} times it")
            print(f"e {e:g} r {r:g}: largest |D^2 K(h, k)| of {len(pairs)} pairs {best:.4e}; Point.curvature with XA {XA:.4f}: {C:.4e} (t {at:.3f}), {C / best:.1f} times it")
    print(f"{'PASS' if ok else 'FAIL'}: the largest second difference is {worst:.4f} of the bound"); return 0 if ok else 1



def compare_check():
    """A.3: Matrices of two nk_point.py files at the same point: V bit for bit, and `weighted` for several weights, column by column"""
    import json
    from flint import arb
    f, J, M = args[1], int(args[2]), int(args[3]); D = json.load(open(f))["D"]; e = 0 if D == "inf" else 1 / (Fraction(D) - 2); ok = True; out = {}
    for name, src in (("old", opt["old"]), ("new", opt["new"])):
        mod = program(src, "nk_point_" + name); pt = mod.Point(arb(0) if D == "inf" else arb(e.numerator) / e.denominator, Fraction(mod.kw.get("rho", "41/1024")), J, M, lambda *v: None)
        full, w, Eh = pt.load(f); pt.defect(pt.real(full), w, Eh, True, 5); pt.st.derivative_fields(); mt = mod.Matrices(pt.st, J, pt.M2, pt.Lm, pt.N1, pt.tol); rng = np.random.default_rng(5); n = len(mt.jr)
        out[name] = dict(V=mt.V, steps=mt.m_it, rem=mt.rem, **{f"weighted{i}": mt.weighted(v) for i, v in enumerate([np.ones(n), rng.random(n), rng.random(n) ** 8 * (np.arange(n) % 7 == 0), np.random.default_rng(7).random(n)])})
    a, b = out["old"], out["new"]
    for k in a:
        x, y = np.asarray(a[k]), np.asarray(b[k]); same = np.array_equal(x, y); rel = float(np.max(np.abs(x - y) / np.maximum(np.abs(x), 1e-300))) if x.shape == y.shape and x.size else 0.0
        sign = f", new/old - 1 in [{float(np.min(y / x - 1)):.1e}, {float(np.max(y / x - 1)):.1e}]; columns that differ {np.nonzero(x != y)[0].tolist()} of {len(x)} (the last is w's)" if k.startswith("weighted") else ""
        print(f"D {D}, J {J}, M {M}: {k}: {'bit for bit equal' if same else f'differs, largest relative difference {rel:.2e}'}{sign}")
        if mutate == "ulp" and k == "V": same = False
        ok &= same or (k.startswith("weighted") and rel < 1e-13)
    print("PASS" if ok else "FAIL"); return 0 if ok else 1



def moduli_check():
    """A.2: the chain on the moduli in float64 against the same chain in 80-bit numbers (np.longdouble: x86 only): its own rounding is far below the 1 % in gamma"""
    import json
    from flint import arb
    if np.finfo(np.longdouble).eps > 1e-18: sys.exit("this check needs an 80-bit np.longdouble (x86); this machine has " + str(np.finfo(np.longdouble)))
    f, J, M = args[1], int(args[2]), int(args[3]); D = json.load(open(f))["D"]; e = 0 if D == "inf" else 1 / (Fraction(D) - 2); mod = program(opt["new"], "nk_point_new")
    pt = mod.Point(arb(0) if D == "inf" else arb(e.numerator) / e.denominator, Fraction(mod.kw.get("rho", "41/1024")), J, M, lambda *v: None); full, w, Eh = pt.load(f); pt.defect(pt.real(full), w, Eh, True, 5); pt.st.derivative_fields()
    mt = mod.Matrices(pt.st, J, pt.M2, pt.Lm, pt.N1, pt.tol); wt = np.random.default_rng(2).random(len(mt.jr)); mt.dt = np.float32 if mutate == "round" else complex; t64 = mt.weighted(wt); mt.dt = np.longdouble; tld = mt.weighted(wt)
    off = float(np.max(np.abs(t64 - tld) / tld)); g = mt.gamma(); print(f"D {D}, J {J}, M {M}, {mt.m_it} steps: the chain on the moduli, float64 against 80 bits: largest relative difference {off:.2e}; gamma {g:.2e}")
    ok = off < 1e-13; print("PASS" if ok else "FAIL"); return 0 if ok else 1



def plant():
    """C.8: a box of 27 planted samples for nk_box.py join, with the numbers of A_all_second_box.md sections 4 and 5 and the norms of the second solution's center at e = 1e-4 (the fields are this file's own).
    box_code_review.py plant DIR CENTRE.json [nk_box.py options] (PLANT_FAULT=z|C|tag in the environment) writes DIR; then run nk_box_join_curv.py join 0 1/10000 9 DIR 90 41 27 [the same options]
    PLANT_FAULT=z raises the near column of sample 7 to 1.0 (join must refuse), PLANT_FAULT=C makes the norms of sample 20 ten times larger (the new C must still be a bound or the join must fail), PLANT_FAULT=tag writes sample 3 under another box's tag"""
    import json
    import os
    import nk_box
    D = args[1]; os.makedirs(D, exist_ok=True); rho = 1 / 36; Y, w = centre(args[2], "1/36", 130, 121, 210, 251); F = Fields(rho, 210, 251, 1e-4); nn = F.norms(F.fields(Y, w)); n = [nn[k] for k in ("Y", "c", "W", "Z", "G", "E", "P")] + [0.0, 0.0, 0.0]
    s = nk_box.Box(Fraction(0), Fraction(1, 10000), 9, D, 90, 41); json.dump(dict(rho="1/36", w=[repr(w)] + [repr(1e-3 * 0.5 ** m) for m in range(8)], Y=[], Eh=[]), open(f"{D}/poly.json", "w")); np.save(f"{D}/X.npy", np.zeros((9, 3, 3)))
    tag = s.tag(); N = 27; fault = os.environ.get("PLANT_FAULT")
    for i in range(N):
        near = 0.69 if i % 3 else 0.68; z = 1.0 if fault == "z" and i == 7 else near; nv = np.array(n) * (10 if fault == "C" and i == 20 else 1)
        res = dict(z=np.array([z]), zw=0.46, high=0.67, wide=0.61, R=3.8e-17, tV=0.035, tF=1e-17, XA=1.29e9, w0=w - 1e-6, e=1e-4, n=nv, N=N, i=i, box=np.array(tag if not (fault == "tag" and i == 3) else tag[:-1] + ["0" * 16]), own=max(z, 0.46))
        if 2 * i == N - 1: res["B"] = np.array([[1e3, 1.0]] * len(nk_box.ELL))
        np.savez(f"{D}/s{N}_{i}.npz", **res)
    print(f"planted {N} samples in {D}, tag {tag[-1]}, fault {fault}"); return 0



def reflect_check():
    """C.9: Lemma 2 reads only the columns mu > 0 of 1 - X'F' (by the reflection), which needs X' to commute with the reflection bit for bit. nk_box.py poly forms the polynomial's coefficients by np.tensordot of
    K symmetric inverses with a float matrix: is the product symmetric to the bit? Random symmetric inverses of the box's size (J 90, M 41: n + 1 = 1912), K = 9."""
    from flint import arb, arb_mat
    J, M, K = int(opt.get("J", 90)), int(opt.get("M", 41)), int(opt.get("K", 9)); mo = np.arange(-M, M + 1); mo = mo[mo % 2 == 1]; n = (J + 1) * len(mo); rng = np.random.default_rng(int(opt.get("seed", 1)))
    g = np.append(np.arange(n).reshape(J + 1, -1)[:, ::-1].ravel(), n); ix = np.ix_(g, g); sym = lambda X: (X + X[ix].conj()) / 2
    node = lambda k: np.cos(np.pi * (2 * k + 1) / (2 * K)); T = np.array([[np.cos(m * np.arccos(node(k))) for m in range(K)] for k in range(K)]); Tf = np.linalg.inv(T)
    X = np.stack([sym((rng.normal(size=(n + 1, n + 1)) + 1j * rng.normal(size=(n + 1, n + 1))) * 10.0 ** rng.uniform(-3, 3, (n + 1, 1))) for _ in range(K)])
    for k in range(K): assert np.array_equal(X[k], X[k][ix].conj()), "the inverse is not exactly symmetric"
    C = np.tensordot(Tf, X, 1); bad = int((C != C[:, g][:, :, g].conj()).sum()); print(f"K {K}, n + 1 = {n + 1}: the {K} inverses are symmetric to the bit; their tensordot has {bad} entries of {C.size} that differ from the reflected one")
    if mutate == "asym": C[0, 5, 7] = complex(np.nextafter(C[0, 5, 7].real, np.inf), C[0, 5, 7].imag); bad = int((C != C[:, g][:, :, g].conj()).sum()); print(f"mutated: {bad} entries differ")
    print("PASS" if not bad else "FAIL"); return 0 if not bad else 1



def nodes_check():
    """C.7: nk_point.py of the samples' commit and of the curvature's commit, by syntax tree: the functions and methods that differ. The wrapper replaces `curvature` and adds `slope`, so
    these must be the only ones (and the module-level statements equal)"""
    import ast
    import subprocess
    old, new = (subprocess.run(["git", "show", f"{c}:solver/inner_conv/nk_point.py"], capture_output=True, check=True).stdout.decode() for c in (opt.get("a", "1b30b671c"), opt.get("b", "1dde7ce1c")))
    def pieces(text):
        out = {}
        for n in ast.parse(text).body:
            if isinstance(n, ast.ClassDef):
                for m in n.body: out[f"{n.name}.{getattr(m, 'name', 'body')}"] = ast.dump(m)
            else: out[getattr(n, "name", ast.dump(n)[:60])] = ast.dump(n)
        return out
    a, b = pieces(old), pieces(new); same = sorted(k for k in a if k in b and a[k] == b[k]); differ = sorted(k for k in a if k in b and a[k] != b[k]); gone = sorted(set(a) - set(b)); added = sorted(set(b) - set(a))
    print(f"{opt.get('a', '1b30b671c')} against {opt.get('b', '1dde7ce1c')}: {len(same)} definitions equal; changed {differ}; only in the first {gone}; only in the second {added}")
    ok = differ == ["Point.curvature"] and gone == [] and added == ["slope"]; print("PASS" if ok else "FAIL"); return 0 if ok else 1



def selftest():
    """every check above and its mutation, as processes, with the exit code each must give; `box_code_review.py selftest CENTRE.json WORKDIR` (CENTRE: centre_36_m131.json, WORKDIR: an empty folder for derived files).
    nice -n 10 python3 box_code_review.py selftest centre_36_m131.json WORKDIR > bcr.log takes about 16 minutes on one core and 3 GB"""
    import json
    import os
    import subprocess
    centre, work = os.path.abspath(args[1]), os.path.abspath(args[2]); os.makedirs(work, exist_ok=True); here = os.path.dirname(os.path.abspath(__file__)); me = os.path.join(here, "box_code_review.py")
    o = json.load(open(centre)); o["D"] = "10002"; c10 = os.path.join(work, "c_10002.json"); json.dump(o, open(c10, "w"))
    files = {}
    for name, commit in (("b588", "b58842676"), ("1b30", "1b30b671c"), ("1dde", "1dde7ce1c")):
        files[name] = os.path.join(work, f"nk_point_{name}.py"); open(files[name], "wb").write(subprocess.run(["git", "show", f"{commit}:solver/inner_conv/nk_point.py"], cwd=here, capture_output=True, check=True).stdout)
    small = "--Jc=30 --Mc=23 --M2=9 --dN=40 --dL=30 --rho=1/36 --d1=12 --dm=4 --tol=1e-14 --errv=weighted --chunk=3".split()
    box = "--rho=1/36 --Jc=130 --Mc=121 --M2=161 --dN=80 --dL=130 --xsum=small --ell=3,5,8,12,16,20,25,30,35 --tol=1e-14 --errv=weighted".split()
    sm = lambda *v: [me, *v]
    diffs = ["diffs", centre, f"--source={files['1dde']}", "--n=3", "--scanj=2", "--scanm=5", "--r=1e-16,0.2", "--J=30", "--M=40", "--N=50", "--L=70", "--e=0,1e-4"]
    ser = ["series", centre, f"--source={files['1dde']}"]
    jobs = [("A.1 rows, e = 0", [*sm("rows", centre, "8", "5"), *small], 0, {}), ("A.1 rows, e = 1e-4", [*sm("rows", c10, "8", "5"), *small], 0, {}), ("A.1 rows, --cut=9 --chain=1", [*sm("rows", centre, "8", "5"), *small, "--cut=9", "--chain=1"], 0, {}),
            ("A.1 rows, --mutate=low", [*sm("rows", c10, "8", "5"), *small, "--mutate=low"], 1, {}),
            ("A.3 compare, D = inf", [*sm("compare", centre, "8", "5"), *small, f"--old={files['b588']}", f"--new={files['1b30']}"], 0, {}), ("A.3 compare, D = 10002", [*sm("compare", c10, "8", "5"), *small, f"--old={files['b588']}", f"--new={files['1b30']}"], 0, {}),
            ("A.3 compare, --mutate=ulp", [*sm("compare", c10, "8", "5"), *small, f"--old={files['b588']}", f"--new={files['1b30']}", "--mutate=ulp"], 1, {}),
            ("A.3 compare, D = inf, J 14, M 9 (the w column: 1 ulp)", [*sm("compare", centre, "14", "9"), "--Jc=40", "--Mc=31", "--M2=21", "--dN=50", "--dL=40", "--rho=1/36", "--tol=1e-14", "--errv=weighted", f"--old={files['b588']}", f"--new={files['1b30']}"], 0, {}),
            ("A nk_point_rows_check --old, D = inf, J 14, M 9: its finding", ["nk_point_rows_check.py", centre, "14", "9", "--Jc=40", "--Mc=31", "--M2=21", "--dN=50", "--dL=40", "--rho=1/36", "--tol=1e-14", "--errv=weighted", f"--old={files['b588']}"], 1, {}),
            ("A.2 moduli, 80 bits", [*sm("moduli", c10, "8", "5"), *small, f"--new={files['1b30']}"], 0, {}), ("A.2 moduli, --mutate=round", [*sm("moduli", c10, "8", "5"), *small, f"--new={files['1b30']}", "--mutate=round"], 1, {}),
            ("A nk_point_rows_check, D = inf", ["nk_point_rows_check.py", centre, "8", "5", *small], 0, {}), ("A nk_point_rows_check, --old", ["nk_point_rows_check.py", c10, "8", "5", *small, f"--old={files['b588']}"], 0, {}),
            ("A nk_point_rows_check, --mutate=low", ["nk_point_rows_check.py", c10, "8", "5", *small, "--mutate=low"], 1, {}),
            ("B.5 series", sm(*ser), 0, {}), ("B.5 series, --mutate=series", sm(*ser, "--mutate=series"), 1, {}), ("B.5 series, --mutate=slope", sm(*ser, "--mutate=slope"), 1, {}),
            ("B.6 diffs", sm(*diffs), 0, {}), ("B.6 diffs, --mutate=low", sm(*diffs, "--mutate=low"), 1, {}), ("B.6 diffs, --mutate=class", sm(*diffs, "--mutate=class"), 1, {}), ("B.6 diffs, positive fields", sm(*diffs[:-1], "--e=0", "--syn=1", "--w=0.5", "--scanj=3"), 0, {}),
            ("C.7 syntax trees, 1b30b671c and 1dde7ce1c", sm("nodes"), 0, {}), ("C.7 syntax trees, b58842676 and 1dde7ce1c", sm("nodes", "--a=b58842676"), 1, {}),
            ("C.9 reflection of X' (tensordot), n + 1 = 1933", sm("reflect", "--J=45", "--M=41"), 0, {}), ("C.9 reflection, --mutate=asym", sm("reflect", "--J=45", "--M=41", "--mutate=asym"), 1, {})]
    for fault, expect, mut in ((None, 0, []), ("z", 1, []), ("C", 1, []), ("tag", 1, []), (None, 1, ["--mutate=curv"])):
        d = os.path.join(work, f"box_{fault or 'plain'}"); jobs.append((f"C.8 planted box, fault {fault}{' ' + mut[0] if mut else ''}: plant", sm("plant", d, centre, *box), 0, {"PLANT_FAULT": fault} if fault else {}))
        jobs.append((f"C.8 planted box, fault {fault}{' ' + mut[0] if mut else ''}: nk_box_join_curv", ["nk_box_join_curv.py", "join", "0", "1/10000", "9", d, "90", "41", "27", *box, *mut], expect, {}))
    xs = os.path.join(work, "xs"); os.makedirs(xs, exist_ok=True); jj, mm, kk = 6, 5, 3; mo = np.arange(-mm, mm + 1); mo = mo[mo % 2 == 1]; nn = (jj + 1) * len(mo); gg = np.append(np.arange(nn).reshape(jj + 1, -1)[:, ::-1].ravel(), nn); rg = np.random.default_rng(1)
    Xs = np.stack([(lambda A: (A + A[np.ix_(gg, gg)].conj()) / 2)(rg.normal(size=(nn + 1, nn + 1)) + 1j * rg.normal(size=(nn + 1, nn + 1))) for _ in range(kk)]); np.save(os.path.join(xs, "X.npy"), Xs)
    jobs.append(("C.9 xsym on a symmetric X.npy", sm("xsym", xs, str(jj), str(mm)), 0, {})); xs2 = os.path.join(work, "xs2"); os.makedirs(xs2, exist_ok=True); Xs[1, 3, 4] *= 1 + 1e-15; np.save(os.path.join(xs2, "X.npy"), Xs); jobs.append(("C.9 xsym with one entry changed by an ulp", sm("xsym", xs2, str(jj), str(mm)), 1, {}))
    if np.finfo(np.longdouble).eps > 1e-18: jobs = [j for j in jobs if "moduli" not in j[0]]; print("the checks of A.2 `moduli` are skipped: they need an 80-bit np.longdouble (x86); this machine has 64 bits")
    ok = True; print(f"{'check':58} {'exit':>5} {'wanted':>6}  decisive line")
    for name, cmd, want, env in jobs:
        run = subprocess.run([sys.executable, *cmd], cwd=here, capture_output=True, text=True, env={**os.environ, **env}); lines = [v for v in (run.stdout + run.stderr).strip().splitlines() if v.strip()]
        line = next((v for v in lines if v.startswith("== Cauchy")), None) or next((v for v in reversed(lines) if v.split()[0] in ("PASS", "FAIL", "REFUSED", "CLOSES", "DOES", "planted", "PASS:", "FAIL:") or "bit" in v), lines[-1] if lines else "")
        ok &= run.returncode == want; print(f"{name:58} {run.returncode:5d} {want:6d}  {line[:150]}", flush=True)
    print("PASS" if ok else "FAIL"); return 0 if ok else 1



def xsym_check():
    """C.9 on a real run: box_code_review.py xsym DIR J M. Is DIR/X.npy (the Chebyshev coefficients of X'(e), K x (n + 1) x (n + 1)) and each DIR/X<k>.npy symmetric under the reflection to the bit?
    Lemma 2 of A_all.md reads the columns mu > 0 only. Exit 1 if one entry differs; the number is the size of the asymmetry to put into Z otherwise (|X'| u (2 + Op))"""
    import glob
    D, J, M = args[1], int(args[2]), int(args[3]); mo = np.arange(-M, M + 1); mo = mo[mo % 2 == 1]; n = (J + 1) * len(mo); g = np.append(np.arange(n).reshape(J + 1, -1)[:, ::-1].ravel(), n); bad = 0; files = sorted(glob.glob(f"{D}/X*.npy"))
    for f in files:
        X = np.load(f, mmap_mode="r"); X = X if X.ndim == 3 else X[None]
        for k in range(len(X)):
            c = np.asarray(X[k]); t = c[np.ix_(g, g)].conj(); worst = np.abs(c - t).sum(0).max() if (c != t).any() else 0.0; bad += int((c != t).sum())
            if mutate == "asym" and k == 0 and f == files[0]: bad += 1
            print(f"{f} [{k}]: {int((c != t).sum())} entries differ from the reflected one; largest column sum of the differences {worst:.2e}")
    print("PASS" if not bad else "FAIL"); return 0 if not bad else 1


if __name__ == "__main__":
    cmd = args[0] if args else ""
    if cmd == "rows": sys.exit(rows_check())
    if cmd == "compare": sys.exit(compare_check())
    if cmd == "moduli": sys.exit(moduli_check())
    if cmd == "plant": sys.exit(plant())
    if cmd == "reflect": sys.exit(reflect_check())
    if cmd == "nodes": sys.exit(nodes_check())
    if cmd == "selftest": sys.exit(selftest())
    if cmd == "xsym": sys.exit(xsym_check())
    if cmd == "series": sys.exit(series_check())
    if cmd == "diffs": sys.exit(diffs_check())
    sys.exit(__doc__)
