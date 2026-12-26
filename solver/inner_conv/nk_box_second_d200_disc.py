#!/usr/bin/env python3
"""nk_box_second_d200_disc.py: the bound M of Lemma 4 on the complex disc, tested at points (review of #361, D 200).

It shares no code with nk_box_second.py or nk_box_second_wide.py.  At a complex t with |t| <= r (e = m + h t, omega the
centre's omega(t), both complex), it forms the fields of the cut centre's Y by the recursion of section 2 in float64, then
the derivative of Phi by the linear recursion of nk_box_low_check.py (imported; patched to take complex e), and measures
|| P D Phi h || on the block rows (p <= J, |mu| <= M) for 21 unit columns.  The record's Mh (Mw for omega) bounds that
norm on the whole disc (Lemma 4); a measured value above it is a failure.  Values below it are lower bounds of the sup.

    nk_box_second_d200_disc.py disc --centre=FILE --record=FILE [--theta=0,30,...,180] [--radii=1,10,r] [--left] [--mutate=bound]
    nk_box_second_d200_disc.py selftest --centre=FILE --record=FILE      complex-capable fields against the fixed-point ones at a real t
Exit 0 only when every measured norm is below the record's bound.  --left puts one real point at e = -(1 + 1e-3)/(2 (J // 2) + 1), next to the pole of the multiplier of E's equation at power J // 2
(information: the multiplier there is about 1000, and M is 17 times above the norms, so the norm does not reach M).
--mutate=bound multiplies M by 0.04, which must fail.  Needs numpy,
python-flint (through nk_box_low_check).  Run from solver/inner_conv."""
import argparse
import inspect
import json
import math
import sys
import types
from fractions import Fraction

import numpy as np

import nk_box_low_check as lc

say = lc.say
RHO = float(lc.RHO)


def patched_dphi():
    src = inspect.getsource(lc.dPhi).replace("ef = float(e)", "ef = complex(e)").replace("def dPhi(", "def dPhi_c(")
    ns = dict(vars(lc))
    exec(src, ns)
    return ns["dPhi_c"]


dPhi_c = patched_dphi()


def shifted(cen, a, b, kdeg, name="Y"):
    """coefficients in t of the centre cut at kdeg: the field (kdeg + 1, rows, harmonics) complex float, omega (kdeg + 1)"""
    wide = cen["bmax"] - cen["amin"]
    n = len(cen["w"])
    s0 = (a + b - 2 * cen["amin"]) / wide - 1; sig = (b - a) / wide
    T = [[Fraction(math.comb(k, j)) * s0 ** (k - j) * sig ** j if k >= j else Fraction(0) for k in range(n)] for j in range(kdeg + 1)]
    Tf = np.array([[float(x) for x in row] for row in T])
    sc = 2.0 ** -cen["S"]
    re, im = (np.array(x.astype(float)) * sc for x in cen[name])
    Y = np.einsum("jk,kpm->jpm", Tf, re + 1j * im)
    w = [float(sum(Fraction(cen["w"][k]) * T[j][k] for k in range(n)) / (1 << cen["S"])) for j in range(kdeg + 1)]
    return Y, w


def cv(a, Ka, b, Kb, Kw):
    """product of two harmonic arrays (harmonics -K..K in steps of 2), the window -Kw..Kw of the result"""
    full = np.convolve(a, b)
    start = (Ka + Kb - Kw) // 2
    out = np.zeros(Kw + 1, complex)
    seg = full[max(start, 0):start + Kw + 1]
    out[max(-start, 0):max(-start, 0) + len(seg)] = seg
    return out


def fields_c(Yr, w, e, P, win):
    """c, E, Z, Pf, Phi rows as complex arrays on the windows of win (the recursion of section 2 in float64); e, w complex"""
    Ko, Ke = win.Ko, win.Ke
    mo, me = win.mo, win.me
    e1 = e / (1 - e)
    zo = lambda: np.zeros(Ko + 1, complex)
    ze = lambda: np.zeros(Ke + 1, complex)
    c, E, Z, Pf, PmE = [], [], [], [], []
    for p in range(P + 1):
        if p == 0:
            cp = ze(); cp[Ke // 2] = 1.0
        else:
            acc = ze()
            for m in range(p): acc += cv(E[m], Ke, c[p - 1 - m], Ke, Ke)
            cp = acc * RHO / (2 * p)
        c.append(cp)
        if p >= 1:
            acc = zo()
            for m in range(p + 1): acc += cv(c[m], Ke, Yr[p - m], Ko, Ko)
            Z.append(acc * (2 * p / RHO) / (2 * p + 1j * mo * w))
        if p > P: break
        acc = ze()
        for m in range(p + 1): acc += cv(Yr[m], Ko, Yr[p - m], Ko, Ke)
        Pr = acc / 2
        if p >= 1:
            acc = ze()
            for m in range(p): acc += cv(Z[m], Ko, Z[p - 1 - m], Ko, Ke)
            Pr = Pr + e * RHO / 2 * acc
            acc = ze()
            for m in range(p): acc += cv(E[m], Ke, PmE[p - 1 - m], Ke, Ke)
            P2 = Pr + e1 * RHO * acc
        else:
            P2 = Pr
        Ep = P2 / (1 + e1 * (2 * p + 2))
        Pf.append(Pr); E.append(Ep); PmE.append(Pr - Ep)
    Phi = []
    for p in range(P):
        acc = zo()
        for m in range(p + 1): acc += cv(c[m], Ke, Z[p - m], Ko, Ko)
        Phi.append(acc * (1 + e * (2 * p + 1)) / (2 * p + 1 + 1j * mo * w))
    return dict(c=np.array(c), E=np.array(E), Z=np.array(Z[:P]), P=np.array(Pf), Phi=np.array(Phi))


def columns_norms(Yc, wc, e, rec, win, P, M):
    """||P D Phi h|| on the block rows for the 20 columns at (e, wc)"""
    J = rec["J"]
    Yr = np.zeros((P + 2, win.no), complex)
    d = (win.no - Yc.shape[1]) // 2
    Yr[:min(P + 2, Yc.shape[0]), d:d + Yc.shape[1]] = Yc[:P + 2]
    fx = fields_c(Yr, wc, e, P, win)
    Fs = types.SimpleNamespace(win=win, c=fx["c"], E=fx["E"], Z=fx["Z"], P=fx["P"], Phi=fx["Phi"], Y=Yr, cache={})
    specs = [("omega", None), ("block", (0, 1)), ("block", (0, 3)), ("block", (1, 1)), ("block", (10, 7)), ("block", (30, 25)), ("block", (J // 2, 1)),
             ("block", (J - 1, 51)), ("block", (J, 1)), ("block", (J, 51)),
             ("beside_mu", (5, 53)), ("beside_mu", (40, 91)),
             ("beside_j", (J + 1, 1)), ("beside_j", (J + 1, 3)), ("beside_j", (J + 1, 11)), ("beside_j", (J + 1, 91)),
             ("far_j", (J + 2, 1)), ("far_j", (J + 6, 1)), ("far_j", (J + 20, 5)),
             ("far_mu", (7, 103)), ("far_mu", (20, 121))]
    order = sorted(range(len(specs)), key=lambda i: (-1 if specs[i][1] is None else specs[i][1][0]))
    cols = [specs[i][1] for i in order if specs[i][1] is not None]
    store = {}
    dPhi_c(Fs, e, wc, cols, P - 2, win, True, lambda p, o: store.__setitem__(p, o.copy()))
    sel = np.searchsorted(win.mo, np.arange(-M, M + 1, 2))
    out = []
    for kind, sp in specs:
        ci = 0 if sp is None else 1 + cols.index(sp)
        tot = 0.0
        for p in range(J + 1):
            if p in store and store[p].shape[0] > ci: tot += float(np.abs(store[p][ci][sel]).sum())
        out.append((kind, sp, tot))
    return out


def disc(args):
    cen = lc.load_centre(args.centre)
    rec = json.load(open(args.record))
    a, b = Fraction(rec["a"]), Fraction(rec["b"]); m, h = float((a + b) / 2), float((b - a) / 2)
    J, M = rec["J"], rec["M"]
    win = lc.Win(args.K)
    Yc, wk = shifted(cen, a, b, rec["KDEG"])
    r = rec["disc"]["r"]
    Mh, Mw = rec["disc"]["Mh"], rec["disc"]["Mw"]
    if args.mutate == "bound": Mh, Mw = Mh * 0.04, Mw * 0.04
    if args.left:
        pts = [((-1 / (2 * (J // 2) + 1)) * (1 + 1e-3) - m) / h * 1.0 + 0j]
    else:
        radii = [float(x) if x != "r" else r for x in args.radii.split(",")]
        pts = [rad * np.exp(1j * math.radians(float(th))) for rad in radii for th in args.theta.split(",")]
    say(f"[{rec['a']}, {rec['b']}], r = {r:.3f}, J = {J}: Mh {Mh:.2f}, Mw {Mw:.2f}; {len(pts)} points of the disc")
    worst = 0.0; ok = True
    for t in pts:
        e = m + h * t
        Yt = sum(Yc[j] * t ** j for j in range(Yc.shape[0]))
        wt = sum(wk[j] * t ** j for j in range(len(wk)))
        if args.fields:
            Yr = np.zeros((J + 6, win.no), complex); d = (win.no - Yt.shape[1]) // 2
            Yr[:, d:d + Yt.shape[1]] = Yt[:J + 6]
            fx = fields_c(Yr, wt, e, J + 4, win)
            errs = []
            for nm, lim in (("E", J + 1), ("c", J + 2), ("Z", J + 1)):
                ar = sum(shifted(cen, a, b, rec["KDEG"], nm)[0][j] * t ** j for j in range(rec["KDEG"] + 1))
                C = np.zeros_like(fx[nm][:lim + 1]); wd = ar.shape[1]; dd = (C.shape[1] - wd) // 2
                nr = min(lim + 1, ar.shape[0]); C[:nr, dd:dd + wd] = ar[:nr]
                errs.append(float(np.abs(fx[nm][:lim + 1] - C).sum()))
            say(f"    fields: |E - Ebar| {errs[0]:.2e} (record's eps on the disc {rec['disc']['eps']:.2e}), |c - cbar| {errs[1]:.2e}, |Z - Zbar| {errs[2]:.2e}")
            ok &= errs[0] <= rec["disc"]["eps"]
        res = columns_norms(Yt, wt, e, rec, win, args.P if args.P else J + 4, M)
        top = max(res, key=lambda x: x[2] / (Mw if x[0] == "omega" else Mh))
        ratio = max(x[2] / (Mw if x[0] == "omega" else Mh) for x in res)
        worst = max(worst, ratio)
        say(f"  t = {t.real:+8.3f}{t.imag:+8.3f}i  |t| = {abs(t):6.2f}  e = {e.real:.6f}{e.imag:+.6f}i  Re omega {wt.real:.4f}: largest "
            f"norm / bound {ratio:.4f} ({top[0]} {top[1]}, norm {top[2]:.3f})")
        ok &= ratio <= 1
    say(f"largest measured / bound {worst:.4f}")
    say("every measured norm is below the record's M" if ok else "a measured norm is ABOVE the record's M")
    return 0 if ok else 1


def selftest(args):
    """the float complex-capable fields and columns against the fixed-point routines of nk_box_low_check at a real t"""
    lc.ctx.prec = 200
    cen = lc.load_centre(args.centre)
    rec = json.load(open(args.record))
    a, b = Fraction(rec["a"]), Fraction(rec["b"]); J, M, KD = rec["J"], rec["M"], rec["KDEG"]
    win = lc.Win(args.K)
    t = Fraction(3, 10)
    e_, win_, Yr, w, fx = lc.one_point(cen, a, b, t, KD, J, M, args.K, J + 4, None)
    Fs = lc.Fl(fx, Yr, win_, J + 4)
    Yc, wk = shifted(cen, a, b, KD)
    tt = float(t)
    Yt = sum(Yc[j] * tt ** j for j in range(Yc.shape[0])); wt = sum(wk[j] * tt ** j for j in range(len(wk)))
    e = float((a + b) / 2 + (b - a) / 2 * t)
    mine = columns_norms(Yt, wt, e, rec, win, J + 4, M)
    # the same norms by lc, from its own fields
    specs = [x[:2] for x in mine]
    cols = sorted([s for _, s in specs if s is not None], key=lambda s: s[0])
    store = {}
    lc.dPhi(Fs, e_, float(Fraction(w, 1 << lc.B)), cols, J + 2, win_, True, lambda p, o: store.__setitem__(p, o.copy()))
    sel = np.searchsorted(win_.mo, np.arange(-M, M + 1, 2))
    worst = 0.0
    for kind, sp, val in mine:
        ci = 0 if sp is None else 1 + cols.index(sp)
        ref = sum(float(np.abs(store[p][ci][sel]).sum()) for p in range(J + 1) if p in store and store[p].shape[0] > ci)
        worst = max(worst, abs(val - ref) / max(ref, 1e-300))
    say(f"selftest: largest relative difference of the 20 column norms, float complex route against the fixed-point route: {worst:.2e}")
    ok = worst < 1e-6
    say("selftest OK" if ok else "selftest FAILS")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=["disc", "selftest"])
    ap.add_argument("--centre", required=True); ap.add_argument("--record", required=True)
    ap.add_argument("--K", type=int, default=151); ap.add_argument("--P", type=int, default=0)
    ap.add_argument("--theta", default="0,45,90,135,180"); ap.add_argument("--radii", default="1,10,r")
    ap.add_argument("--fields", action="store_true", help="disc: also |E - Ebar| (p <= J + 1) against the record's eps of Lemma 1 on the disc")
    ap.add_argument("--mutate", choices=["bound"])
    ap.add_argument("--left", action="store_true", help="disc: one real point left of the interval, next to a pole of Lemma 10's multiplier")
    args = ap.parse_args()
    if not __debug__: raise SystemExit("run without -O")
    lc.ctx.prec = 200
    return {"disc": disc, "selftest": selftest}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
