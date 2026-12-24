#!/usr/bin/env python3
"""nk_box_probe.py: try to break the bounds of nk_box.py (#361) with F and F' computed directly at random e.

nk_box.py's samples are run on a small box, their locals kept, and join's numbers read from join itself. F and F' are then computed again in complex128, sharing no code with
nk_point.py or nk_box.py: E is solved power by power (its power p needs only lower ones), c, W, Z, cZ with it, and F' by differentiating that recursion. Only poly.json and X.npy are
read. Each value is divided by the bound nk_box.py would use for it; a ratio above 1 breaks the bound.

    nk_box_probe.py DIR a b K J M N [--mutate=cos|gap|tau|notau|power] [--e=40] [--procs=3] [--csv=FILE] [nk_point.py's box options]

DIR holds poly.json and X.npy of "nk_box.py poly a b K DIR J M"; the samples are written into DIR. The table of proof/A_all_box_review.md is written from this directory by

    nk_box_probe.py DIR 0 1/500 6 16 9 9 --Jc=40 --Mc=21 --M2=21 --dm=10 --d1=10 --dN=40 --dL=44 --csv=data/nk_box_probe.csv

and again with each --mutate. cos, gap, notau and power must exit 1:
  cos    the bound between nodes replaced by the largest value at the 3 nodes of N = 3 (cosine factor and remainders dropped);
  gap    each node's change of the fields computed for half the gap to its neighbors;
  tau    tau halved where its ratio is above 0.5, at the lowest frozen power where one is (it cannot fire where no ratio is);
  notau  tau taken as 0;
  power  the part of A_e with the factor e, for |mu| > M2, bounded as if every path ended at power 0.
Exit 0 when no ratio is above 1, else 1.

    nk_box_probe.py norms START D J M [--csv=FILE] [--mutate=blow] [nk_point.py's box options]

nk_point's bounds at one D, then cut, zw and wide again with each weighted norm enclosed (nk_box.Exact) instead of summed over the float fields. Exit 0 when Z stays below 1;
blow multiplies the enclosed norms by 1000 and must exit 1.

    nk_box_probe.py spot DIR a b K J M N [--e=20] [--csv=FILE] [--mutate=half]

the columns of a finished run of nk_box.py (poly.json, X.npy, s<N>_<i>.npz in DIR) at three nodes, both ends and random e, against its samples. half halves every bound and must exit 1.

    nk_box_probe.py xf DIR a b K J M N --nr=BOUND [--e=3] [--csv=FILE] [--mutate=half|shift]

|X'F| of the same run at e near the upper end and at random e, F in 150 bits from the equations. half halves the bound; shift moves omega by 1e-12; both must exit 1.

    nk_box_probe.py point START D J M --wide=BOUND [--csv=FILE] [--mutate=half] [nk_point.py's box options]

|(1 - X'F')h| for columns |mu| > M2 at one D, against the bound nk_point.py printed. half must exit 1.

    nk_box_probe.py exact START D J M [--csv=FILE] [--small=4] [--P=] [--L=] [--mutate=norem|nodouble] [nk_point.py's box options]

nk_box.Exact at sigma 0.2 to 0.85 and x 1.05 to 1.7 against lower bounds from the fields built here: the weighted norms, the moved state's remainders and the sum
change() forms. norem takes the remainders as 0 and nodouble drops the double count of mu > 0; both must exit 1."""
import json
import multiprocessing as mp
import os
import random
import sys
import time
from fractions import Fraction

import numpy as np

T0 = time.time()
say = lambda *v: print(f"[{time.time() - T0:5.0f} s]", *v, flush=True)
RHO, NT, PMAX = 41 / 1024, 256, 150
HARM = np.rint(np.fft.fftfreq(NT) * NT).astype(int)
coef = lambda a: np.fft.fft(a, axis=-1) / NT
phys = lambda a: np.fft.ifft(a, axis=-1) * NT
KEYS = ("Y", "c", "W", "Z", "G", "E", "P")


# ---------------------------------------------------------------- F and F', from the equations alone

def conv(a, b, p, lo, hi):
    """sum over k in [lo, hi] of a[..., k, :] b[p - k]"""
    if hi < lo: return 0
    return np.einsum("...kt,kt->...t", a[..., lo:hi + 1, :], b[p - hi:p - lo + 1][::-1])


class Fields:
    """the fields at (e, w, Y), Y[j, m + Mc] scaled by rho^j, as values in theta; H keeps the value of power n0 above n0"""
    def __init__(s, e, w, Yc, n0=10 ** 9, P=PMAX):
        s.e, s.w, s.P, e1 = e, w, P, e / (1 - e); s.e1 = e1; Mc = Yc.shape[1] // 2
        Yh = np.zeros((P, NT), complex); Yh[np.ix_(np.arange(len(Yc)), np.arange(-Mc, Mc + 1) % NT)] = Yc
        Y = s.Y = phys(Yh); p_ = np.arange(P); s.H = 1 / (1 + e1 * (2 * np.minimum(p_, n0) + 2))
        c, W, Z, E, Pp, S, kq = (np.zeros((P, NT), complex) for _ in range(7))
        for p in range(P):
            if p == 0: c[0] = 1
            else: kq[p] = RHO * E[p - 1] / 2; c[p] = conv(kq, c, p, 1, p) / p
            W[p] = conv(c, Y, p, 0, p)
            if p: Z[p - 1] = phys(coef(W[p]) * (2 * p / (RHO * (2 * p + 1j * HARM * w))))
            Pp[p] = (conv(Y, Y, p, 0, p) + (e * RHO * conv(Z, Z, p - 1, 0, p - 1) if p else 0)) / 2
            E[p] = s.H[p] * (Pp[p] + (e1 * RHO * conv(E, S, p - 1, 0, p - 1) if p else 0)); S[p] = Pp[p] - E[p]
        G = np.array([conv(c, Z, p, 0, p) for p in range(P)])
        s.c, s.W, s.Z, s.E, s.Pp, s.S, s.kq, s.G = c, W, Z, E, Pp, S, kq, G
        s.Gh = coef(G); s.F = Yh - s.Gh * ((1 + e * (2 * p_[:, None] + 1)) / (2 * p_[:, None] + 1 + 1j * HARM[None] * w))

    def norms(s):
        return {k: coef(getattr(s, "Pp" if k == "P" else k)) for k in KEYS}

    def diff(s, cols):
        """F'h and G'h for the unit columns (j, mu), or "w"; the coefficient at [p, i] belongs to the harmonic mu + HARM[i]"""
        P, e, e1, w, b = s.P, s.e, s.e1, s.w, len(cols)
        dY, dc, dW, dZ, dE, dP, dD, kdq, dG = (np.zeros((b, P, NT), complex) for _ in range(9))
        mu = np.array([0 if c == "w" else c[1] for c in cols]); dom = np.array([1.0 if c == "w" else 0.0 for c in cols])[:, None]
        for i, c in enumerate(cols):
            if c != "w": dY[i, c[0]] = 1
        K = mu[:, None] + HARM[None]
        for p in range(P):
            if p:
                kdq[:, p] = RHO * dE[:, p - 1] / 2
                dc[:, p] = (conv(kdq, s.c, p, 1, p) + conv(dc, s.kq, p, 0, p - 1)) / p
            dW[:, p] = conv(dc, s.Y, p, 0, p) + conv(dY, s.c, p, 0, p)
            if p:
                z = 2 * p + 1j * K * w
                dZ[:, p - 1] = phys(coef(dW[:, p]) * (2 * p / (RHO * z)) + dom * coef(s.W[p])[None] * (-1j * K * 2 * p / (RHO * z * z)))
            dP[:, p] = conv(dY, s.Y, p, 0, p) + (e * RHO * conv(dZ, s.Z, p - 1, 0, p - 1) if p else 0)
            dE[:, p] = s.H[p] * (dP[:, p] + (e1 * RHO * (conv(dE, s.S, p - 1, 0, p - 1) + conv(dD, s.E, p - 1, 0, p - 1)) if p else 0))
            dD[:, p] = dP[:, p] - dE[:, p]
        for p in range(P): dG[:, p] = conv(dc, s.Z, p, 0, p) + conv(dZ, s.c, p, 0, p)
        dGh = coef(dG); p_ = np.arange(P)[None, :, None]; z = 2 * p_ + 1 + 1j * K[:, None, :] * w; a = (1 + e * (2 * p_ + 1)) / z
        dF = coef(dY) - dGh * a - dom[:, None] * s.Gh[None] * (-1j * K[:, None, :] * a / z)
        return dF, dGh


class Data:
    """the polynomial centre and inverse, read from DIR"""
    def __init__(s, folder, a, b, K, J, M):
        o = json.load(open(f"{folder}/poly.json")); s.K, s.J, s.M = K, J, M; s.a, s.b = a, b; s.c, s.h = float((a + b) / 2), float((b - a) / 2)
        s.w = np.array([float(v) for v in o["w"]]); Jc = max(v[0] for y in o["Y"] for v in y); Mc = max(abs(v[1]) for y in o["Y"] for v in y); s.Mc = Mc
        s.Y = np.zeros((K, Jc + 1, 2 * Mc + 1), complex)
        for k, y in enumerate(o["Y"]):
            r = np.zeros((Jc + 1, 2 * Mc + 1), complex)
            for v in y: r[v[0], v[1] + Mc] = complex(v[2], v[3])
            odd = np.arange(-Mc, Mc + 1) % 2 == 1; r = np.where(odd, (r + r[:, ::-1].conj()) / 2, 0); x = 1j * r[0, Mc + 1].imag; r[0, Mc + 1], r[0, Mc - 1] = x, -x; s.Y[k] = r
        s.X = np.load(f"{folder}/X.npy", mmap_mode="r")
        mo = np.arange(-M, M + 1); mo = mo[mo % 2 == 1]; s.jb = np.repeat(np.arange(J + 1), len(mo)); s.mb = np.tile(mo, J + 1); s.n = len(s.jb)

    def T(s, x):
        t = [1.0 + 0 * x, x]
        while len(t) < s.K: t.append(2 * x * t[-1] - t[-2])
        return np.array(t[:s.K])

    def at(s, x, n0=10 ** 9):
        """the fields and X' at e = c + h x"""
        t = s.T(x); f = Fields(s.c + s.h * x, (s.w * t).sum(), np.tensordot(t, s.Y, 1), n0); f.Xi = np.tensordot(t, s.X, 1); return f

    def block(s, v, mu=0):
        """the block's entries of a field whose harmonics are mu + HARM"""
        d = s.mb - mu; ok = (d >= -NT // 2) & (d < NT // 2); return np.where(ok, v[s.jb, d % NT], 0), ok

    def XF(s, f):
        """(|X' F|, |F|)"""
        v, _ = s.block(f.F); y = f.Xi @ np.append(v, 0); out = np.abs(f.F).sum() - np.abs(v).sum()
        return float(np.abs(y).sum() + out), float(np.abs(f.F).sum())

    def columns(s, f, cols, batch=48):
        """|(1 - X'F')h|, |F'h| and what the checks of the far columns need"""
        out = []
        for at in range(0, len(cols), batch):
            part = cols[at:at + batch]; dF, dG = f.diff(part)
            for i, h in enumerate(part):
                r = dF[i]; mu = 0 if h == "w" else h[1]; v, ok = s.block(r, mu); ph = 1.0 if h != "w" and h[0] == 0 and abs(h[1]) == 1 else 0.0
                y = f.Xi @ np.append(v, ph); hb = np.zeros(s.n); hw = 1.0 if h == "w" else 0.0; rest = -r
                if h != "w":
                    j = h[0]
                    if j <= s.J and abs(mu) <= s.M: hb[(s.jb == j) & (s.mb == mu)] = 1
                    else: rest = rest.copy(); rest[j, 0] += 1
                bi = (s.jb[ok], (s.mb[ok] - mu) % NT); out_norm = np.abs(rest).sum() - np.abs(rest[bi]).sum()
                rec = dict(v=float(np.abs(hb - y[:-1]).sum() + abs(hw - y[-1]) + out_norm), F=float(np.abs(r).sum()), dF=None)
                if h != "w": rec["g"] = dG[i]
                rec["dF"] = y, v, r
                out.append(rec)
        return out


# ---------------------------------------------------------------- the box's own numbers

def capture(code, call):
    got = {}; mon = sys.monitoring; mon.use_tool_id(2, "probe")

    def on_return(c, offset, value): got.update(sys._getframe(1).f_locals); got["return"] = value

    mon.register_callback(2, mon.events.PY_RETURN, on_return); mon.set_local_events(2, code, mon.events.PY_RETURN)
    try: call()
    finally: mon.set_local_events(2, code, 0); mon.free_tool_id(2)
    return got


BOX = None


def tau(g, n0):
    """the lines of Box.sample that bound what freezing H above the power n0 changes, with n0 for p.N"""
    from nk_box import Norms, top, up
    p, o, far, f, k, near, XA, rf, b, t = (g[v] for v in ("p", "o", "far", "f", "k", "near", "XA", "rf", "b", "t")); box = BOX[0]; mt = p.mt
    TE = Td = Tw = np.inf
    good = [q for q in np.arange(1.1, 1.75, 0.05) if Norms(mt, x=q).q < 0.5]
    for q in good[-1:-6:-2]:
        v = Norms(mt, x=q, extra=True, near=near)
        if not v.q < 1: continue
        u, rx = v.n, rf * q; TE = min(TE, q ** -float(n0 + 1) * (u["P"] + t * rx * u["E"] * (u["P"] + u["E"]))); arg = lambda src, d: u["Z1"] * (u["W"] * d / 2 + src) + u["R1"] * d
        Td = min(Td, q ** -float(n0 - p.J) * (u["Y1"] + arg(u["c"] / rx, v.d0))); zs = u["Z"] * k / o["w0"]; Tw = min(Tw, q ** -float(n0 + 1) * arg(zs, u["Z1"] * zs / (1 - v.q)))
    q, d0 = far.q, top(far.d0, f["Z1"] * f["Z"] * k / o["w0"] / (1 - far.q)); src = top(f["c"] / rf, f["Z"] * k / o["w0"]); tE = 1.01 * TE / (1 - q); dc = 1.01 * f["c"] * rf * tE / 2; dW = dc * f["Y"]; dZ = 1.01 * k * dW / rf; ds = top(dc / rf, dZ * k / o["w0"]); dG = 1.01 * (dc * f["Z"] + f["c"] * dZ); dP = 1.01 * b * rf * f["Z"] * dZ
    dd = (top(Td, Tw) + t * rf * tE * f["Y"] + 1.01 * b * rf * ((1 + t * rf * f["E"]) * dZ + t * rf * tE * f["Z"]) * (f["W"] * d0 / 2 + src) + f["Z1"] * (dW * d0 / 2 + ds) + t * rf * (dP + 2 * tE) * d0) / (1 - q) * 1.01
    tV = 1.01 * XA * (rf * f["G"] * dd / 2 + dG * rf * d0 / 2 + dc * (f["W"] * d0 / 2 + src) + f["c"] * (dW * d0 / 2 + f["W"] * dd / 2 + ds) + dG * k / o["w0"]) + 20 * box.K * 2.3e-16 * box.nX.sum() * (2 + far.op); tF = 1.01 * XA * dG + 20 * box.K * 2.3e-16 * box.nX.sum() * up(sum((abs(z) for z in p.inblock()), __import__("flint").arb(0)))
    return float(tV), float(tF), 20 * box.K * 2.3e-16 * box.nX.sum() * (2 + far.op)


def sample(i):
    """run Box.sample at node i and keep what the checks compare with"""
    from nk_box import Box, Norms, node
    box, N = BOX[0], BOX[1]; g = capture(Box.sample.__code__, lambda: box.sample(N, i)); p, o, mt, near, ex = (g[v] for v in ("p", "o", "mt", "near", "ex")); far = g["far"]; k = g["k"]
    jj, mc = mt.cols; res = dict(i=i, x=float(node(i, N)), gap=g["gap"], N=p.N, J=p.J, M2=p.M2, M=p.M, cols=[(int(a), int(b)) for a, b in zip(jj, mc)], z=o["z"], zw=float(o["zw"]), high=float(o["high"]), wide=float(o["wide"]), R=float(o["R"]),
                                 tV=float(g["tV"]), tF=float(g["tF"]), cut=float(o["cut"]), err=float(o["err"]), n={v: float(far.n[v]) for v in far.n}, op=float(far.op), e=g["e"], w=float(mt.w0))
    # the pieces of beyond(): x(k) and the path lift, at this node
    xs = np.arange(1.05, 1.75, 0.05); pw = [Norms(mt, x=q) for q in xs]; xb = min(zip(xs, pw), key=lambda v: v[1].op / np.log(v[0]) if v[1].q < 1 else np.inf)[0]; v = Norms(mt, x=xb, extra=True, near=near)
    ef, wf = mt.e0 + p.reach[0], mt.w0 * 0.999999 / p.reach[1]
    res.update(ef=ef, wf=wf, xb=float(xb), opy=float(v.op), lift=float(2 * v.op / (np.e * np.log(xb))), beyond={j: float(o["beyond"](j)) for j in range(4, p.M2 + 2 - p.M)})
    # the change of the fields at the full gap (as saved) and at half of it
    s = box; e, de = mt.e0, g["de"]; half = np.minimum(2.0, np.arange(s.K) ** 2 * g["gap"] / 2)
    grown = s.change(ex[0], mt, de / 2, float(s.normY() @ half), float(s.aw @ half), 0.0, 1.0, max(float(s.a), e - de / 2))
    res["half"] = grown; res["node"] = ex[0](0.0, 1.0)[0]
    res["tau"] = {n0: tau(g, n0) for n0 in (20, 24, 32, 48, p.N)}
    return res


# ---------------------------------------------------------------- the weighted norms, enclosed

def norms_check(argv):
    """nk_point.bounds at one D, then cut, zw and wide again with every weighted norm enclosed by nk_box.Exact instead of summed over the float fields"""
    mutate = next((v.split("=")[1] for v in argv if v.startswith("--mutate=")), None)
    a = [v for v in argv if not v.startswith("--")]; sys.argv = ["nk_point.py", *[v for v in argv if v.startswith("--") and not v.startswith(("--mutate", "--csv"))]]
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import nk_box
    from nk_point import Norms, Point, kw
    from flint import arb
    start, Dn, J, M = a[0], a[1], int(a[2]), int(a[3]); fr = Fraction(kw.get("rho", "41/1024")); e = Fraction(0) if Dn == "inf" else 1 / (Fraction(Dn) - 2)
    p = Point(arb(e.numerator) / e.denominator, fr, J, M, say); full, w, Eh = p.load(start); p.defect(p.real(full), w, Eh, True)
    o = p.bounds(); mt = p.mt; say("float bounds done")
    ex = nk_box.Exact(p.st); blow = 1000.0 if mutate == "blow" else 1.0

    def near(n, mt_, sg, x):
        v = ex(sg, x); return None if v is None else {k: blow * z for k, z in v[0].items()}

    sg = np.arange(0.05, 0.9, 0.05); xs = np.arange(1.05, 1.75, 0.05)
    norms = dict(float=([Norms(mt, sigma=g) for g in sg], [Norms(mt, x=x) for x in xs]), enclosed=([Norms(mt, sigma=g, near=near) for g in sg], [Norms(mt, x=x, near=near) for x in xs])); say("enclosed norms done")
    jj, mc = mt.cols; J, M, M2, Lm, N1, rf = p.J, p.M, p.M2, p.Lm, p.N1, p.rf; e0, w0 = mt.e0, mt.w0; XA = o["XA"]; far = o["far"]; err = o["err"]
    Amax = 1 / np.sqrt(1 + (w0 * 0.999999) ** 2) + e0; aN = 1 / (2 * N1 + 3) + e0; wf = w0 * 0.999999

    def parts(kind):
        sig, pw = norms[kind]; moved = lambda k: min(b.op * np.exp(-g * k) if b.q < 1 else np.inf for g, b in zip(sg, sig)); raised = lambda k: min(b.op * x ** -float(k) if b.q < 1 else np.inf for x, b in zip(xs, pw))
        cut = np.array([Amax * moved(Lm + 1 - m) + XA * moved(2 * Lm + 2 - m - M) + aN * raised(N1 + 1 - j) for j, m in zip(jj, mc)])
        zf = mt.f["Z"]; hz = lambda g, b: b.n["Z"] / w0 if kind == "enclosed" else float((np.abs(zf) * np.exp(g * abs(np.arange(zf.shape[1]) - zf.shape[1] // 2))[None]).sum()) / w0; xz = lambda x, b: b.n["Z"] / w0 if kind == "enclosed" else float((np.abs(zf) * (x ** np.arange(len(zf)))[:, None]).sum()) / w0
        lost = min((Amax * np.exp(-g * (Lm + 1)) + XA * np.exp(-g * (2 * Lm + 2 - M))) * hz(g, b) * b.opz if b.q < 1 else np.inf for g, b in zip(sg, sig)) + aN * min(x ** -float(N1 + 1) * xz(x, b) * b.opz if b.q < 1 else np.inf for x, b in zip(xs, pw))
        xb, bx = min(zip(xs, norms["float"][1]), key=lambda v: v[1].op / np.log(v[0]) if v[1].q < 1 else np.inf); up_ = Norms(mt, x=xb, extra=True, near=near if kind == "enclosed" else None); lift = 2 * up_.op / (np.e * np.log(xb))

        def beyond(k):
            x = (M2 + 2 - k) * wf; g = 1 / (2 * x) + 1 / x ** 2
            return g * (far.n["c"] ** 2 / rf + far.d0 * far.n["c"] * far.n["W"] / 2) + far.d0 * rf * far.n["G"] / (2 * x) + e0 * min(far.op, ((2 * J + 3) * far.op + lift) / x) + (1 / np.sqrt(1 + wf ** 2) + e0) * moved(k) + XA * moved(M2 + 2 - M)

        return cut, lost, min(beyond(k) for k in range(4, M2 + 2 - M)) + err

    cf, lf, wif = parts("float"); ce, le, wie = parts("enclosed")
    assert abs(cf.max() - o["cut"]) <= 1e-9 * o["cut"] and abs(wif - o["wide"]) <= 1e-9 * o["wide"], (cf.max(), o["cut"], wif, o["wide"])
    z = o["z"] - cf + ce; zw = o["zw"] - lf + le
    ratio = lambda ks: max((u.op / v.op for u, v in zip(norms["enclosed"][ks], norms["float"][ks]) if u.q < 1 and v.q < 1), default=np.inf)
    rows = [("cut, largest", cf.max(), ce.max()), ("near columns", o["z"].max(), z.max()), ("column of w", o["zw"], zw), ("high harmonics", o["wide"], wie), ("Z", max(o["z"].max(), o["zw"], o["high"], o["wide"]), max(z.max(), zw, o["high"], wie))]
    print(f"D {Dn} J {J} M {M}: enclosed / float, largest over sigma {ratio(0):.4g}, over x {ratio(1):.4g}")
    for n, u, v in rows: print(f"{n:16s} float {u:.6g}  enclosed {v:.6g}")
    csv = next((v.split("=")[1] for v in argv if v.startswith("--csv=")), None)
    if csv:
        new = not os.path.exists(csv)
        with open(csv, "a") as fh:
            if new: fh.write("D,J,M,mutate,quantity,float,enclosed\n")
            for n, u, v in rows: fh.write(f"{Dn},{J},{M},{mutate or ''},{n.replace(',', ';')},{u:.8g},{v:.8g}\n")
    ok = rows[-1][2] < 1; say("PASSES: Z below 1 with the enclosed norms" if ok else "FAILS: Z not below 1 with the enclosed norms")
    return 0 if ok else 1


# ---------------------------------------------------------------- a finished run

def spot(argv):
    """the columns of a finished run of nk_box.py, computed at its nodes and at random e, against the stored samples s<N>_<i>.npz"""
    kw = dict(v[2:].split("=", 1) for v in argv if v.startswith("--")); a = [v for v in argv if not v.startswith("--")]
    folder, lo, hi, K, J, M, N = a[0], Fraction(a[1]), Fraction(a[2]), int(a[3]), int(a[4]), int(a[5]), int(a[6]); mutate = kw.get("mutate"); ne = int(kw.get("e", 20)); M2 = int(kw.get("M2", M + 58)) // 2 * 2 + 1
    node = lambda k: Fraction(round(np.cos(np.pi * (2 * k + 1) / (2 * N)) * 2 ** 30), 2 ** 30)
    S = [dict(np.load(f"{folder}/s{N}_{i}.npz"), x=float(node(i))) for i in range(N)]; B = S[(N - 1) // 2]["B"]; ELL = (3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 14.0, 17.0, 20.0)
    mi = np.arange(1, M2 + 1, 2); cols = [(int(j), int(m)) for j in range(J + 2) for m in mi]; assert all(len(v["z"]) == len(cols) for v in S)
    zmax = np.max([v["z"] for v in S], 0); tV = max(float(v["tV"]) for v in S)

    def between(most):
        return min(((most + tV + eps) / c + eps + tV for v, b in zip(ELL, B) for d in range(1, N) for eps, c in [(2 * b[0] * v ** -float(d) / (v - 1), np.cos(np.pi * d / (2 * N)) - d * N * 2 ** -30)] if np.isfinite(eps) and c > 0), default=np.inf)

    nz = between(max(float(v["own"]) for v in S)); D = Data(folder, lo, hi, K, J, M); R = random.Random(361); T = Table(); say(f"{len(cols)} near columns, on the box {nz:.4f}")
    ins = [c for c, (j, m) in enumerate(cols) if j <= J and m <= M]; out = [c for c in range(len(cols)) if c not in set(ins)]
    pick = list(np.argsort(zmax)[::-1][:6]) + list(np.argsort(np.where(np.arange(len(cols)) % 1 == 0, zmax, 0) * np.isin(np.arange(len(cols)), ins))[::-1][:2]) + R.sample(ins, 5) + R.sample(out, 5)
    odd = lambda u, v: R.choice(range(u | 1, v + 1, 2))
    far_high = lambda: [(J + 2, 1), (J + 2, odd(1, M2))] + [(R.randint(J + 2, J + 30), odd(1, 2 * M2)) for _ in range(3)]
    far_wide = lambda: [(J + 1, M2 + 2), (0, M2 + 2), (J, M2 + 2)] + [(R.randint(0, J + 1), odd(M2 + 2, M2 + 16)) for _ in range(3)] + [(R.randint(0, J + 1), odd(2 * M2, 3 * M2))]
    xs = [float(node(i)) for i in (0, (N - 1) // 2, N - 1)] + [-1.0, 1.0] + [R.uniform(-1, 1) for _ in range(ne)]
    for it, x in enumerate(xs):
        f = D.at(x); v = min(S, key=lambda s_: abs(s_["x"] - x)); at_node = it < 3; hi_, wi_ = far_high(), far_wide(); names = [cols[c] for c in pick] + ["w"] + hi_ + wi_
        got = D.columns(f, names, batch=24); n_ = len(pick); halve = 0.5 if mutate == "half" else 1.0
        for c, r in zip(pick, got[:n_]):
            at = f"x {x:.4f} j {cols[c][0]} mu {cols[c][1]}"
            if at_node: T.add("at a node: near column / z", r["v"], halve * v["z"][c], at)
            else: T.add("near column / bound on the box", r["v"], halve * nz, at); T.add("near column / its own interpolation", r["v"], halve * between(zmax[c]), at)
        T.add("column of w / its own interpolation", got[n_]["v"], halve * between(max(float(s_["zw"]) for s_ in S)), f"x {x:.4f}")
        for h, r in zip(hi_, got[n_ + 1:]): T.add("column j >= J+2 / nearest node's high", r["v"], halve * float(v["high"]), f"x {x:.4f} j {h[0]} mu {h[1]}")
        for h, r in zip(wi_, got[n_ + 1 + len(hi_):]): T.add("column |mu| > M2 / nearest node's wide", r["v"], halve * float(v["wide"]), f"x {x:.4f} j {h[0]} mu {h[1]}")
        say(f"e {it + 1} of {len(xs)} done")
    return report(T, kw, f"{lo} {hi},{J},{M},{N},{mutate or ''}")


def report(T, kw, head):
    bad = [k for k, v in T.rows.items() if v[3]]
    print()
    for k, (n, best, where, over) in T.rows.items(): print(f"{k:45s} {n:5d}  largest ratio {best:10.4g}  over 1: {over:4d}  at {where}")
    if "csv" in kw:
        new = not os.path.exists(kw["csv"])
        with open(kw["csv"], "a") as fh:
            if new: fh.write("box,J,M,N,mutate,class,count,largest_ratio,over_1,at\n")
            for k, (n, best, where, over) in T.rows.items(): fh.write(f"{head},{k.replace(',', ';')},{n},{best:.6g},{over},{str(where).replace(',', ';')}\n")
    say("FAILS: " + "; ".join(bad) if bad else "PASSES: nothing above its bound")
    return 1 if bad else 0


# ---------------------------------------------------------------- F itself, in extended precision

def fields(e, w, Y, L=115, P=150, prec=150):
    """the fields at (Y, w, e) in ball arithmetic, power by power, a power a polynomial in exp(i theta) cut at |mu| <= L; Y[j] = {mu: acb} scaled by rho^j"""
    from flint import acb, acb_poly, arb, ctx
    ctx.prec = prec; rho = arb(41) / 1024; e1 = e / (1 - e); ms = range(-L, L + 1); zero = acb_poly([0])
    mul = lambda a, b: acb_poly((a * b).coeffs()[L:3 * L + 1])
    conv = lambda a, b, p, lo, hi: sum((mul(a[k], b[p - k]) for k in range(lo, hi + 1)), zero)
    diag = lambda a, f: (lambda c: acb_poly([v * f(i - L) for i, v in enumerate(c)]))(a.coeffs())
    y = [acb_poly([Y[p].get(m, 0) if p < len(Y) else 0 for m in ms]) for p in range(P)]
    c, W, Z, E, Pp, S, kq = ([zero] * P for _ in range(7))
    for p in range(P):
        if p == 0: c[0] = acb_poly([1 if m == 0 else 0 for m in ms])
        else: kq[p] = E[p - 1] * (rho / 2); c[p] = conv(kq, c, p, 1, p) * (arb(1) / p)
        W[p] = conv(c, y, p, 0, p)
        if p: Z[p - 1] = diag(W[p], lambda m: 2 * p / (rho * acb(2 * p, m * w)))
        Pp[p] = (conv(y, y, p, 0, p) + (conv(Z, Z, p - 1, 0, p - 1) * (e * rho) if p else zero)) * (arb(1) / 2)
        E[p] = (Pp[p] + (conv(E, S, p - 1, 0, p - 1) * (e1 * rho) if p else zero)) * (1 / (1 + e1 * (2 * p + 2))); S[p] = Pp[p] - E[p]
    return dict(Y=y, c=c, W=W, Z=Z, E=E, P=Pp, S=S, conv=conv, diag=diag, rho=rho, e1=e1, zero=zero)


def residual(e, w, Y, X, J, M, L=115, P=150, prec=150):
    """(|X' F|, |F|) at real e"""
    from flint import acb, arb
    d = fields(e, w, Y, L, P, prec); conv, diag, y, c, Z = d["conv"], d["diag"], d["Y"], d["c"], d["Z"]
    mo = [m for m in range(-M, M + 1) if m % 2]; block = np.zeros((J + 1) * len(mo) + 1, complex); out = arb(0); total = arb(0)
    for p in range(P - 1):
        G = diag(conv(c, Z, p, 0, p), lambda m: (1 + e * (2 * p + 1)) / acb(2 * p + 1, m * w)); f = (y[p] - G).coeffs(); f += [acb(0)] * (2 * L + 1 - len(f))
        for i, v in enumerate(f):
            m = i - L; a = abs(v); total += a
            if p <= J and m % 2 and abs(m) <= M: block[p * len(mo) + mo.index(m)] = complex(float(v.real.mid()), float(v.imag.mid()))
            else: out += a
    return float(np.abs(X @ block).sum() + float(out.mid())), float(total.mid())


def xf(argv):
    """|X' F| of a finished box run at random e in extended precision, against join's bound --nr and the nearest sample's R"""
    from flint import acb, arb, ctx
    kw = dict(v[2:].split("=", 1) for v in argv if v.startswith("--")); a = [v for v in argv if not v.startswith("--")]; ctx.prec = 150
    folder, lo, hi, K, J, M, N = a[0], Fraction(a[1]), Fraction(a[2]), int(a[3]), int(a[4]), int(a[5]), int(a[6]); nr = float(kw["nr"]); mutate = kw.get("mutate")
    node = lambda k: Fraction(round(np.cos(np.pi * (2 * k + 1) / (2 * N)) * 2 ** 30), 2 ** 30); S = [dict(np.load(f"{folder}/s{N}_{i}.npz"), x=float(node(i))) for i in range(N)]
    o = json.load(open(f"{folder}/poly.json")); X = np.load(f"{folder}/X.npy", mmap_mode="r"); R = random.Random(362); T = Table()
    val = lambda v, i: arb(v[2 + i]) + (v[4 + i] if len(v) > 4 else 0); ball = lambda f: arb(f.numerator) / f.denominator; Mc = max(abs(v[1]) for y in o["Y"] for v in y)
    for it in range(int(kw.get("e", 3))):
        x = Fraction(R.randint(-10 ** 6, 10 ** 6), 10 ** 6) if it else Fraction(999, 1000); ctx.prec = 150; s = ball(x); t = [arb(1), s]
        while len(t) < K: t.append(2 * s * t[-1] - t[-2])
        e = ball((lo + hi) / 2 + (hi - lo) / 2 * x); w = sum((arb(v) * q for v, q in zip(o["w"], t)), arb(0)).mid()
        rows = {}
        for y, q in zip(o["Y"], t):
            for v in y: rows[v[0], v[1]] = rows.get((v[0], v[1]), 0) + acb(val(v, 0), val(v, 1)) * q
        Y = [dict() for _ in range(max(j for j, m in rows) + 1)]
        for (j, m), v in rows.items():
            if m % 2: Y[j][m] = ((v + rows.get((j, -m), acb(0)).conjugate()) / 2).mid()
        v1 = (Y[0].get(1, acb(0)) - Y[0].get(1, acb(0)).conjugate()) / 2; Y[0][1], Y[0][-1] = v1, -v1
        Xi = np.tensordot(np.array([float(q.mid()) for q in t]), X, 1); got, F = residual(e.mid(), w, Y, Xi, J, M); v = min(S, key=lambda s_: abs(s_["x"] - float(x)))
        half = 0.5 if mutate == "half" else 1.0
        if mutate == "shift": w += arb("1e-12"); got, F = residual(e.mid(), w, Y, Xi, J, M)
        say(f"x {float(x):+.6f} e {float(e.mid()):.6e}: |F| {F:.3e} |X'F| {got:.3e}; bound on the box {nr:.3e}, nearest node's {float(v['R']):.3e}")
        T.add("|X'F| / bound on the box", got, half * nr, f"x {float(x):.6f}")
    return report(T, kw, f"{lo} {hi},{J},{M},{N},{mutate or ''}")


# ---------------------------------------------------------------- the columns |mu| > M2 at one D

def point(argv):
    """|(1 - X'F')h| for columns |mu| > M2 at one D, against nk_point's printed bound --wide; X' is nk_point's, F' is this file's"""
    kw = dict(v[2:].split("=", 1) for v in argv if v.startswith("--")); a = [v for v in argv if not v.startswith("--")]; mutate = kw.get("mutate"); wide = float(kw["wide"])
    sys.argv = ["nk_point.py", *[v for v in argv if v.startswith("--") and v[2:].split("=")[0] not in ("wide", "mutate", "csv")]]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from nk_point import Matrices, Point, kw as opt
    from flint import arb
    start, Dn, J, M = a[0], a[1], int(a[2]), int(a[3]); fr = Fraction(opt.get("rho", "41/1024")); e = 1 / (Fraction(Dn) - 2)
    p = Point(arb(e.numerator) / e.denominator, fr, J, M, say); full, w, Eh = p.load(start); p.defect(p.real(full), w, Eh); p.st.derivative_fields()
    X = p.inverse(Matrices(p.st, p.J, p.M2, p.Lm, p.N1, p.tol)); say("X' of nk_point")
    o = json.load(open(start)); Mc = p.Mc; Y = np.zeros((p.Jc + 1, 2 * Mc + 1), complex)
    for v in o["Y"]:
        if v[0] <= p.Jc and abs(v[1]) <= Mc: Y[v[0], v[1] + Mc] = complex(float(v[2]), float(v[3]))
    f = Fields(float(e), float(o["omega"]), Y); f.Xi = X
    D = Data.__new__(Data); D.J, D.M = J, M; mo = np.arange(-M, M + 1); mo = mo[mo % 2 == 1]; D.jb = np.repeat(np.arange(J + 1), len(mo)); D.mb = np.tile(mo, J + 1); D.n = len(D.jb)
    say(f"|F| {np.abs(f.F).sum():.1e}")
    cols = [(j, p.M2 + 2) for j in (0, 1, 2, J // 4, J // 2, 3 * J // 4, J - 2, J - 1, J, J + 1)] + [(j, p.M2 + d) for j in (0, J, J + 1) for d in (4, 8, 16, 40)] + [(J + 1, m) for m in (2 * p.M2 + 1, 4 * p.M2 + 1)]
    got = D.columns(f, cols, batch=16); T = Table(); bound = wide * (0.5 if mutate == "half" else 1.0)
    for h, r in zip(cols, got): T.add("column |mu| > M2 / nk_point's wide", r["v"], bound, f"j {h[0]} mu {h[1]} value {r['v']:.4f}")
    for h, r in sorted(zip(cols, got), key=lambda q: -q[1]["v"])[:6]: say(f"j {h[0]} mu {h[1]}: |(1 - X'F')h| = {r['v']:.4f} (bound {wide})")
    return report(T, kw, f"D {Dn},{J},{M},,{mutate or ''}")


# ---------------------------------------------------------------- Exact: the fields at a moved radius and a shifted theta

def exact(argv):
    """nk_box.Exact's norms, rows and remainders against fields built here, at the state's own box and at a box barely larger than Y's"""
    kw = dict(v[2:].split("=", 1) for v in argv if v.startswith("--")); a = [v for v in argv if not v.startswith("--")]; mutate = kw.get("mutate")
    sys.argv = ["nk_point.py", *[v for v in argv if v.startswith("--") and v[2:].split("=")[0] not in ("mutate", "csv", "P", "L", "small")]]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import nk_box
    from nk_point import Point, State, kw as opt
    from flint import acb, arb, ctx
    start, Dn, J, M = a[0], a[1], int(a[2]), int(a[3]); fr = Fraction(opt.get("rho", "41/1024")); e = 1 / (Fraction(Dn) - 2); assert fr == Fraction(41, 1024)
    p = Point(arb(e.numerator) / e.denominator, fr, J, M, say); full, w, Eh = p.load(start); p.defect(p.real(full), w, Eh); st = p.st; st.derivative_fields(); say(f"state: box {st.N}, {st.L}; eps {st.eps:.1e}")
    Y = [dict() for _ in range(st.Y.N + 1)]
    for j, q in enumerate(st.Y.rows()):
        for i, v in enumerate(q):
            if i - st.Y.L and (v != 0): Y[j][i - st.Y.L] = v
    Pb, Lb = int(kw.get("P", st.N + 40)), int(kw.get("L", st.L + 80)); d = fields(st.e, st.w, Y, Lb, Pb, 220)
    conv, diag, y, c, Z, E, Pp, rho, e1, zero = (d[v] for v in ("conv", "diag", "Y", "c", "Z", "E", "P", "rho", "e1", "zero")); ee = st.e
    one = lambda f: [f[q] + (conv(E, f, q - 1, 0, q - 1) * (e1 * rho) if q else zero) for q in range(Pb)]
    d["G"] = [conv(c, Z, q, 0, q) for q in range(Pb)]; d["Y1"] = one(y); oz = one(Z); d["Z1"] = [zero] + [oz[q - 1] * (ee * rho) for q in range(1, Pb)]
    d["R1"] = [zero] + [(Pp[q - 1] - E[q - 1] * 2) * (e1 * rho) for q in range(1, Pb)]
    say(f"fields to power {Pb - 1}, harmonics {Lb}")
    full_coeffs = lambda f: (lambda v: v + [acb(0)] * (2 * Lb + 1 - len(v)))(f.coeffs())
    B = {k: [full_coeffs(d[k][q]) for q in range(Pb - 1)] for k in nk_box.Exact.KEYS}                   # the last power of Z is not formed
    low = lambda v: max(0.0, float(v.abs_lower()))
    mod = {k: np.array([[low(v) for v in r] for r in B[k]]) for k in B}
    made = []; orig = nk_box.State
    def keep(*args, **kws): made.append(orig(*args, **kws)); return made[-1]
    nk_box.State = keep; T = Table(); ctx.prec = 128
    small = State(st.Y, st.w, st.e, st.rho, st.Y.N + int(kw.get("small", 4)), st.Y.L + int(kw.get("small", 4)), None, its=4, rigorous=True, most=1e-2); small.derivative_fields()
    say(f"small box {small.N}, {small.L}; eps {small.eps:.1e}")
    pairs = [(g, 1.0) for g in (0.2, 0.5, 0.85)] + [(0.0, x) for x in (1.05, 1.35, 1.7)]
    mm = np.arange(-Lb, Lb + 1); js = np.arange(Pb - 1)
    for name, base in (("state's box", st), ("small box", small)):
        ex = nk_box.Exact(base)
        for sg, x in pairs:
            made.clear(); ctx.prec = 128; got = ex(sg, x); at = f"{name}, sigma {sg}, x {x}"
            if got is None: say(f"{at}: Exact gives up (no bound, so nothing to test)"); continue
            n, row, dd = got; moved = made[-1] if made else base; moved.derivative_fields(); ctx.prec = 220
            wj = x ** js; wa = np.exp(sg * np.abs(mm)); N, L = moved.N, moved.L
            px = [arb(float(x)) ** int(j) for j in js]; pm = [(arb(float(sg)) * int(m)).exp() for m in mm]
            for k in ex.KEYS:
                F = getattr(moved, k); rows = F.rows(); true = float((mod[k] * wj[:, None] * wa[None]).sum())
                T.add(f"{name}: weighted norm / Exact's", true, n[k] if mutate != "nodouble" else float(F.moduli()[:, F.L:].sum()), f"{k}, sigma {sg}, x {x}")
                gap = arb(0)
                for q in range(Pb - 1):
                    for i, v in enumerate(B[k][q]):
                        m = i - Lb; u = v * (px[q] * pm[i])
                        if q <= F.N and abs(m) <= F.L: u = u - rows[q][m + F.L]
                        gap += u.abs_lower()
                T.add(f"{name}: distance from the moved state / its remainder", float(gap.mid()), 0.0 if mutate == "norem" else F.e, f"{k}, sigma {sg}, x {x}")
            # the sum change() forms from the rows of E and the remainder, at the box's ends
            de = float(kw.get("de", 2e-6)); e0 = float(st.e.mid()); lo = e0 - de; mj = 2 * np.arange(len(row)) + 2.0; eta = mj * de / ((1 - e0) * (1 + lo * (mj - 1)))
            gH = (1 + e0 + de) / (1 + min(lo, 0) * (2 * ex.N + 1)); bound = (eta * row).sum() * (1 + 1e-9) + (1 + gH) * (1 + eta.max()) * dd
            En = (mod["E"] * wj[:, None] * wa[None]).sum(1)
            for ep in (e0 - de, e0 + de):
                t = lambda v: v / (1 - v); h = lambda v: 1 / (1 + t(v) * (2 * js + 2))
                T.add(f"{name}: |(H' - H) E/H| / change()'s", float((np.abs(h(ep) / h(e0) - 1) * En).sum()), bound, f"sigma {sg}, x {x}, e' - e {ep - e0:+.0e}")
            say(f"{at}: done, eps {getattr(moved, 'eps', 0):.1e}")
    nk_box.State = orig
    return report(T, kw, f"{Dn},{J},{M},,{mutate or ''}")


# ---------------------------------------------------------------- the tests

class Table:
    def __init__(s): s.rows = {}
    def add(s, name, value, bound, at=""):
        r = value / bound if bound > 0 else np.inf; n, best, where, over = s.rows.get(name, (0, -1.0, "", 0))
        if not np.isfinite(value): r = np.inf
        s.rows[name] = (n + 1, max(best, r), at if r > best else where, over + (not r <= 1))


def near_cols(S, R, top, rand):
    """the columns with the largest node bounds, and random ones of the block and beside it"""
    z = np.max([v["z"] for v in S], 0); cols = S[0]["cols"]; J, M = S[0]["J"], BOX[0].M
    pick = list(np.argsort(z)[::-1][:top]); ins = [c for c, (j, m) in enumerate(cols) if j <= J and m <= M]; out = [c for c in range(len(cols)) if c not in set(ins)]
    return pick + R.sample(ins, rand) + R.sample(out, rand), z


def main():
    global BOX
    if sys.argv[1] == "norms": return norms_check(sys.argv[2:])
    if sys.argv[1] == "spot": return spot(sys.argv[2:])
    if sys.argv[1] == "xf": return xf(sys.argv[2:])
    if sys.argv[1] == "point": return point(sys.argv[2:])
    if sys.argv[1] == "exact": return exact(sys.argv[2:])
    mine = ("mutate", "e", "procs", "csv")
    kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and v[2:].split("=")[0] in mine)
    opts = [v for v in sys.argv[1:] if v.startswith("--") and v[2:].split("=")[0] not in mine]
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; folder, lo, hi, K, J, M, N = a[0], Fraction(a[1]), Fraction(a[2]), int(a[3]), int(a[4]), int(a[5]), int(a[6])
    mutate, ne = kw.get("mutate"), int(kw.get("e", 40))
    sys.argv = ["nk_box.py", *opts]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import nk_box
    box = nk_box.Box(lo, hi, K, folder, J, M); BOX = (box, N)
    with mp.get_context("fork").Pool(int(kw.get("procs", 3)), maxtasksperchild=1) as pool: S = pool.map(sample, range(N), chunksize=1)
    say("samples done")
    g = capture(nk_box.Box.join.__code__, lambda: box.join(N)); nz, nr, between = g["nz"], g["nr"], g["between"]; say("join done")
    D = Data(folder, lo, hi, K, J, M); R = random.Random(361); T = Table(); Jm, M2 = S[0]["J"], S[0]["M2"]
    B = np.load(f"{folder}/s{N}_{(N - 1) // 2}.npz")["B"]
    pick, zmax = near_cols(S, R, 6, 10); cols = S[0]["cols"]
    odd = lambda lo_, hi_: R.choice(range(lo_ | 1, hi_ + 1, 2))
    far_high = lambda: [(Jm + 2, odd(1, 3)), (Jm + 2, odd(1, M2))] + [(R.randint(Jm + 2, 60), odd(1, 3 * M2)) for _ in range(4)]
    far_wide = lambda: [(Jm + 1, M2 + 2), (0, M2 + 2), (Jm, M2 + 2)] + [(R.randint(0, Jm + 1), odd(M2 + 2, M2 + 16)) for _ in range(4)] + [(R.randint(0, Jm + 1), odd(3 * M2, 5 * M2)) for _ in range(2)]

    # the nodes of N = 3 among those of N, for the control of the cosine factor
    three = [S[i] for i in ((N - 3) // 6, (N - 1) // 2, N - 1 - (N - 3) // 6)] if N % 6 == 3 else []
    zmax3 = np.max([v["z"] for v in three], 0) if three else None

    def near_bound(most, tauv, col, nodes):
        if mutate == "cos": return most
        return between(most, tauv, col)[0]

    tV = max(v["tV"] for v in S); tF = max(v["tF"] for v in S)

    # 1. at the nodes, against the node's own bounds
    for v in S:
        f = D.at(v["x"]); picks = pick[:6] + R.sample(range(len(cols)), 6)
        got = D.columns(f, [cols[c] for c in picks] + ["w"])
        for c, r in zip(picks, got): T.add("at a node: near column / z", r["v"], v["z"][c], f"node {v['i']} j {cols[c][0]} mu {cols[c][1]}")
        T.add("at a node: column of w / zw", got[-1]["v"], v["zw"], f"node {v['i']}")
        T.add("at a node: |X'F| / R", D.XF(f)[0], v["R"], f"node {v['i']}")
    say("nodes done")

    # 2. the increments that grow allows, at both ends of each node's gap
    for v in S:
        base = D.at(v["x"]).norms()
        nb = v["half"] if mutate == "gap" else v["n"]
        for side in (-1, 1):
            x = min(1.0, max(-1.0, v["x"] + side * v["gap"] * 0.999))
            if abs(x - v["x"]) < 0.5 * v["gap"]: continue
            new = D.at(x).norms()
            for key in KEYS:
                T.add(f"change of |{key}| / allowed by grow", float(np.abs(new[key] - base[key]).sum()), nb[key] - v["node"][key], f"node {v['i']} x {x:.4f}")
    say("gaps done")

    # 3. random real e between the nodes
    xs = [-1.0, 1.0] + [R.uniform(-1, 1) for _ in range(ne - 2)]; Z = max(nz[0], max(v["high"] for v in S), max(v["wide"] for v in S))
    for it, x in enumerate(xs):
        f = D.at(x); e = D.c + D.h * x; v = min(S, key=lambda s_: abs(s_["x"] - x))
        hi_, wi_ = far_high(), far_wide(); names = [cols[c] for c in pick] + ["w"] + hi_ + wi_
        got = D.columns(f, names); np_ = len(pick)
        for c, r in zip(pick, got[:np_]):
            T.add("near column / bound on the box", r["v"], near_bound(nz_most(S, three, mutate), max(s_["tV"] for s_ in S), 0, S) if mutate == "cos" else nz[0], f"x {x:.4f} j {cols[c][0]} mu {cols[c][1]}")
            T.add("near column / its own interpolation", r["v"], near_bound(zmax3[c] if mutate == "cos" else zmax[c], tV, 0, S), f"x {x:.4f} j {cols[c][0]} mu {cols[c][1]}")
        zw = max(s_["zw"] for s_ in (three if mutate == "cos" else S))
        T.add("column of w / its own interpolation", got[np_]["v"], near_bound(zw, tV, 0, S), f"x {x:.4f}")
        xf = D.XF(f)[0]
        T.add("|X'F| / bound on the box", xf, max(s_["R"] for s_ in three) if mutate == "cos" else nr[0], f"x {x:.4f}")
        for h, r in zip(hi_, got[np_ + 1:]):
            T.add("column j >= J+2 / nearest node's high", r["v"], v["high"], f"x {x:.4f} j {h[0]} mu {h[1]}")
        for h, r in zip(wi_, got[np_ + 1 + len(hi_):]):
            T.add("column |mu| > M2 / nearest node's wide", r["v"], v["wide"], f"x {x:.4f} j {h[0]} mu {h[1]}")
            wide_parts(T, D, f, h, r, v, mutate, x, e)
        if it % 10 == 9: say(f"real e: {it + 1} of {len(xs)}")

    # 4. tau: H frozen above n0 against H
    tau_rows(T, D, S, R, pick, cols, mutate)
    say("tau done")

    # 5. complex e on the ellipses
    ellipses = [(r_, B[i]) for i, r_ in enumerate(nk_box.ELL) if np.isfinite(B[i]).all()]; n0 = S[0]["N"]
    for rb, bb in ellipses:
        for it in range(12):
            th = 2 * np.pi * (it + R.random()) / 12; s_ = (rb * np.exp(1j * th) + np.exp(-1j * th) / rb) / 2
            f = D.at(s_, n0); t = np.array([(rb ** m + rb ** -m) / 2 for m in range(K)]); XO = max(1.0, float(box_nX(folder) @ t))
            names = [cols[c] for c in pick[:6]] + ["w"] + [cols[c] for c in R.sample(range(len(cols)), 6)] + far_high()[:3] + far_wide()[:4]
            for h, r in zip(names, D.columns(f, names)):
                what = "w" if h == "w" else "Y"
                T.add(f"ellipse {rb:g}: |(1 - X'F')h| / B, {what}", r["v"], bb[0], f"theta {th:.2f} h {h}")
                T.add(f"ellipse {rb:g}: |F'h| / ((B-1)/|X'|), {what}", r["F"], (bb[0] - 1) / XO, f"theta {th:.2f} h {h}")
            xf, ff = D.XF(f); T.add(f"ellipse {rb:g}: |X'F| / B", xf, bb[1], f"theta {th:.2f}"); T.add(f"ellipse {rb:g}: |F| / (B/|X'|)", ff, bb[1] / XO, f"theta {th:.2f}")
        say(f"ellipse {rb:g} done")

    return report(T, kw, f"{lo} {hi},{J},{M},{N},{mutate or ''}")


def box_nX(folder):
    return np.array([np.abs(c).sum(0).max() for c in np.load(f"{folder}/X.npy", mmap_mode="r")])


def nz_most(S, three, mutate):
    return max(max(v["z"].max() for v in three), max(v["zw"] for v in three))


def wide_parts(T, D, f, h, r, v, mutate, x, e):
    """the step for |mu| > M2: the part of A_e with the factor e, and the rise of the paths"""
    j, mu = h; g = r["g"]; P = f.P; p = np.arange(P)[:, None]; K = mu + HARM[None]; part = np.abs(e * (2 * p + 1) / (2 * p + 1 + 1j * K * f.w) * g)
    y = v["xb"]; T.add("rise: sum |G'h| y^(p - j) / Op_y", float((np.abs(g) * y ** (p - j).astype(float)).sum()), v["opy"], f"x {x:.4f} j {j} mu {mu}")
    for k in (4, 8, 12):
        xx = (D_M2[0] + 2 - k) * v["wf"]
        if abs(mu) < D_M2[0] + 2: return
        within = float(part[:, np.abs(HARM) <= k].sum())
        bound = v["ef"] * (v["op"] / xx if mutate == "power" else min(v["op"], ((2 * D_J[0] + 3) * v["op"] + v["lift"]) / xx))
        T.add(f"e part of A_e, shifts up to {k} / its bound", within, bound, f"x {x:.4f} j {j} mu {mu}")


D_M2, D_J = [0], [0]


def tau_rows(T, D, S, R, pick, cols, mutate):
    low = None
    for n0 in (20, 24, 32, 48, S[0]["N"]):
        worst, rows = 0.0, []
        for x in (-1.0, 0.0, 1.0):
            v = min(S, key=lambda s_: abs(s_["x"] - x)); f = D.at(x); ft = D.at(x, n0); names = [cols[c] for c in pick[:6]] + ["w"] + [cols[c] for c in R.sample(range(len(cols)), 4)]
            a, b = D.columns(f, names), D.columns(ft, names); tV, tF, floor = v["tau"][n0]
            for h, p, q in zip(names, a, b):
                yd = p["dF"][0] - q["dF"][0]; vb = p["dF"][1] - q["dF"][1]; rd = p["dF"][2] - q["dF"][2]
                d = float(np.abs(yd).sum() + np.abs(rd).sum() - np.abs(vb).sum()); rows.append(("column", d, tV, f"x {x} h {h}"))
            u, w_ = D.block(f.F)[0], D.block(ft.F)[0]; d = float(np.abs(f.Xi @ np.append(u - w_, 0)).sum() + np.abs(f.F - ft.F).sum() - np.abs(u - w_).sum()); rows.append(("X'F", d, tF, f"x {x}"))
        halve = mutate == "tau" and low is None and any(d / b > 0.5 for _, d, b, _ in rows)
        if halve: low = n0
        for name, d, b, at in rows: T.add(f"tau, H frozen above {n0}: {name}", d, 0.0 if mutate == "notau" else b / 2 if halve and d / b > 0.5 else b, at)


if __name__ == "__main__":
    if sys.argv[1] in ("norms", "spot", "xf", "point", "exact"): sys.exit(main())
    opt = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
    D_M2[0] = int(opt["M2"]); D_J[0] = int([v for v in sys.argv[1:] if not v.startswith("--")][4])
    sys.exit(main())
