#!/usr/bin/env python3
"""nk_box_probe.py: try to break the bounds of nk_box.py (#361) with F and F' computed directly at random e.

nk_box.py's samples are run on a small box, their locals kept, and join's numbers read from join itself. F and F' are then computed again in complex128, sharing no code with
nk_point.py or nk_box.py: E is solved power by power (its power p needs only lower ones), c, W, Z, cZ with it, and F' by differentiating that recursion. Only poly.json and X.npy are
read. Each value is divided by the bound nk_box.py would use for it; a ratio above 1 breaks the bound.

    nk_box_probe.py DIR a b K J M N [--mutate=cos|gap|tau|power] [--e=40] [--procs=3] [--csv=FILE] [nk_point.py's box options]

DIR holds poly.json and X.npy of "nk_box.py poly a b K DIR J M"; the samples are written into DIR. The table of proof/A_all_box_review.md is written from this directory by

    nk_box_probe.py DIR 0 1/500 6 16 9 9 --Jc=40 --Mc=21 --M2=21 --dm=10 --d1=10 --dN=40 --dL=44 --csv=data/nk_box_probe.csv

and again with each --mutate, which must exit 1:
  cos    the bound between nodes replaced by the largest value at the 3 nodes of N = 3 (cosine factor and remainders dropped);
  gap    each node's change of the fields computed for half the gap to its neighbors;
  tau    tau halved where its ratio is above 0.5, at the lowest frozen power where one is;
  power  the part of A_e with the factor e, for |mu| > M2, bounded as if every path ended at power 0.
Exit 0 when no ratio is above 1, else 1.

    nk_box_probe.py norms START D J M [--csv=FILE] [--mutate=blow] [nk_point.py's box options]

nk_point's bounds at one D, then cut, zw and wide again with each weighted norm enclosed (nk_box.Exact) instead of summed over the float fields. Exit 0 when Z stays below 1;
blow multiplies the enclosed norms by 1000 and must exit 1."""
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
        s.X = np.load(f"{folder}/X.npy")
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

    bad = [k for k, v in T.rows.items() if v[3]]
    print()
    for k, (n, best, where, over) in T.rows.items(): print(f"{k:45s} {n:5d}  largest ratio {best:10.4g}  over 1: {over:4d}  at {where}")
    if "csv" in kw:
        new = not os.path.exists(kw["csv"])
        with open(kw["csv"], "a") as fh:
            if new: fh.write("box,J,M,N,mutate,class,count,largest_ratio,over_1,at\n")
            for k, (n, best, where, over) in T.rows.items(): fh.write(f"{lo} {hi},{J},{M},{N},{mutate or ''},{k.replace(',', ';')},{n},{best:.6g},{over},{str(where).replace(',', ';')}\n")
    say("FAILS: " + "; ".join(bad) if bad else "PASSES: nothing above its bound")
    return 1 if bad else 0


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
        for name, d, b, at in rows: T.add(f"tau, H frozen above {n0}: {name}", d, b / 2 if halve and d / b > 0.5 else b, at)


if __name__ == "__main__":
    if sys.argv[1] == "norms": sys.exit(main())
    opt = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
    D_M2[0] = int(opt["M2"]); D_J[0] = int([v for v in sys.argv[1:] if not v.startswith("--")][4])
    sys.exit(main())
