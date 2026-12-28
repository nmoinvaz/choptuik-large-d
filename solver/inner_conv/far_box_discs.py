#!/usr/bin/env python3
"""far_box_discs.py: the discs that cover the boundary of the Bernstein ellipse, each with a proved bound of how far the centre moves over it (#89, proof/A_far_box.md section 5.2).

    far_box_discs.py check [--mutate=firstorder|nogap]   planted checks: the Taylor bound of a polynomial centre covers its true variation on a disc; a bound below the proved one fails; a dropped disc leaves a gap
    far_box_discs.py radius --fields=PKL --states=F1,F2,.. [--mults=1,3]    the largest disc of one enclosure, with the proved variation of Y and omega (and the 1x and 3x first-order values beside it)
    far_box_discs.py plan --pilots=PKL,PKL,PKL (right, top, left) --states=F1,.. --rho=3 --out=JSON    discs one after another along the upper half of the boundary from the right end to the left end
    far_box_discs.py cover --plan=JSON [--mutate=nogap]      every point of the upper half boundary inside a disc, in balls; prints the largest uncovered gap; exit 1 when one is left

The centre is a polynomial in e through the states' vectors (x real). The lower half of the boundary follows by e -> conj(e): the centre's coefficients are real, so x(conj e) = conj x(e), the fields and omega at conj(e)
are the conjugates and every norm is the same. A disc is e' with |e' - e0| <= de; the variation of the centre over it is bounded by the Taylor terms of the polynomial at e0, in balls (200 bits):
|Y' - Y0|_Om <= sum_{j >= 1} |L b_j|_Om de^j and |omega' - omega0| <= sum_{j >= 1} |b_j[-1]| de^j, b_j the j-th Taylor coefficient of x at e0 and L the linear map of the state vector to the fields' rows."""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
_argv = sys.argv; sys.argv = sys.argv[:1]
import far_box_ell as be  # noqa: E402
import far_box_pilot as fp  # noqa: E402
sys.argv = _argv
from flint import acb, acb_mat, arb, ctx  # noqa: E402

ctx.prec = 200
H = 2.211867405921906e-3
EC = 0.007992214226731154
EPS_RND = 1e-9


def _cx(v): return acb(float(v.real), float(v.imag))


def taylor_mono(C, e0):
    """the Taylor coefficients b_j (j < m) at the complex point e0 of sum_k C[k] e^k, C of shape (m, d) floats taken as exact; in balls (200 bits); returns (midpoints, largest radius)"""
    m, d = C.shape; z0 = _cx(e0); pw = [acb(1)]
    for _ in range(m): pw.append(pw[-1] * z0)
    out = []; rad = 0.0
    for j in range(m):
        w = [acb(math.comb(k, j)) * pw[k - j] for k in range(j, m)]; v = [sum((w[i] * arb(float(C[j + i, c])) for i in range(len(w))), acb(0)) for c in range(d)]
        out.append(np.array([complex(x.real.mid(), x.imag.mid()) for x in v])); rad = max(rad, max(float(x.real.rad()) + float(x.imag.rad()) for x in v))
    return out, rad


def taylor_cheb(cx, ea, eb, e0):
    """the same for sum_k cx[k] T_k(s(e)), s = 2 (e - ea)/(eb - ea) - 1, from the recurrence of T_k as polynomials in u = e' - e0 with ball coefficients"""
    m, d = cx.shape; z0 = _cx(e0); s0 = 2 * (z0 - arb(ea)) / arb(eb - ea) - 1; sl = 2 / arb(eb - ea)
    T = [[acb(1)], [s0, acb(sl)]]
    for k in range(2, m):
        t = [acb(0)] * (k + 1)
        for i, c in enumerate(T[k - 1]): t[i] += 2 * s0 * c; t[i + 1] += 2 * sl * c
        for i, c in enumerate(T[k - 2]): t[i] -= c
        T.append(t)
    out = []; rad = 0.0
    for j in range(m):
        v = [sum((T[k][j] * arb(float(cx[k, c])) for k in range(j, m)), acb(0)) for c in range(d)]
        out.append(np.array([complex(x.real.mid(), x.imag.mid()) for x in v])); rad = max(rad, max(float(x.real.rad()) + float(x.imag.rad()) for x in v))
    return out, rad


def poly_coeffs(files):
    zs = [np.load(f) for f in files]; es = np.array([float(z["e"]) for z in zs]); X = np.array([z["x"] for z in zs])
    return np.linalg.solve(np.vander(es, len(es), increasing=True), X), int(zs[0]["M"]), int(zs[0]["J"]), float(zs[0]["rho"])


def make_centre():
    """(taylor_at, M, J, rho0): taylor_at(e0) the Taylor coefficients of the centre at e0; --cheb=NPZ --Kc=K the Chebyshev interpolant (K terms) of the nodes' states of cheb_wide.py over [1/173, 1/98], else the polynomial through --states"""
    zs = [np.load(f) for f in KW["states"].split(",")]; M, J, rho0 = int(zs[0]["M"]), int(zs[0]["J"]), float(zs[0]["rho"])
    if "cheb" in KW:
        z = np.load(KW["cheb"]); ea, eb = 1 / 173, 1 / 98; Kc = int(KW.get("Kc", 8)); sv = 2 * (z["e"] - ea) / (eb - ea) - 1
        cx = np.polynomial.chebyshev.chebfit(sv, z["X"], len(sv) - 1)[:Kc]; return (lambda e0: taylor_mono_or_cheb(cx, ea, eb, e0)), M, J, rho0
    C = poly_coeffs(KW["states"].split(","))[0]; return (lambda e0: taylor_mono(C, e0)), M, J, rho0


def taylor_mono_or_cheb(cx, ea, eb, e0): return taylor_cheb(cx, ea, eb, e0)


def var_terms(b, M, J, rho0):
    """for j >= 1: |L b_j|_Om (Y part) and |b_j[-1]| (omega part), float with a margin for the rounding of b_j and of the norm"""
    ys = []; ws = []
    for bj in b[1:]:
        ct = fp.center(bj, M, J, rho0, 0.0); ys.append(fp.Fx.of_acb(ct.rows).norm_arr() * (1 + EPS_RND)); ws.append(abs(complex(bj[-1])) * (1 + EPS_RND))
    return ys, ws


def variation(ys, ws, de, mutate=None):
    """(y1, w1): sums of the terms times de^j; the first-order values only under --mutate=firstorder"""
    n = 1 if mutate == "firstorder" else len(ys)
    return sum(y * de ** (j + 1) for j, y in enumerate(ys[:n])), sum(w * de ** (j + 1) for j, w in enumerate(ws[:n]))


def disc_radius(n, e, ys, ws, w0, mutate=None):
    """the largest de (bisection; grow closes at it) with the proved variation; e complex"""
    ee = abs(e); lo, hi = 0.0, min(e.real, ee) * 0.999
    ok = lambda de: be.grow(n, ee, de, *variation(ys, ws, de, mutate), w0, ere=e.real, s=n["s"], ome=abs(1 - e)) is not None  # noqa: E731
    if ok(hi): return hi
    for _ in range(50):
        mid = (lo + hi) / 2
        if mid > 0 and ok(mid): lo = mid
        else: hi = mid
    return lo


def norms_from(res, e):
    import types
    fp.fc.setup(res["N"], res["L"], res["X"], res["SG"]); ct = types.SimpleNamespace(r=arb(1) / 25, e1=acb(e.real, e.imag) / (1 - acb(e.real, e.imag))); n = fp.norms_of(res, ct); n["s"] = res["s"]; return n


def radius():
    import pickle
    res = pickle.load(open(KW["fields"], "rb")); e = complex(res["e"]); n = norms_from(res, e); tay, M, J, rho0 = make_centre()
    b, rad = tay(e); ys, ws = var_terms(b, M, J, rho0); w0 = abs(res["omega"])
    print(f"e {e.real:.9f}{e.imag:+.9f}i; Taylor coefficients to degree {len(b) - 1} at 200 bits, radius {rad:.1e}; |L b_j|_Om {['%.4g' % y for y in ys]}, |b_j[-1]| {['%.4g' % w for w in ws]}")
    for m in [float(v) for v in KW.get("mults", "1,3").split(",")]:
        d = be.max_disc(n, abs(e), m * ys[0], m * ws[0], w0, top=e.real, ere=e.real, s=n["s"], ome=abs(1 - e)); print(f"  {m:g}x first order: largest disc {d:.3e}")
    d = disc_radius(n, e, ys, ws, w0, MUTATE); y1, w1 = variation(ys, ws, d, MUTATE); print(f"  proved variation: largest disc {d:.4e} (Y moves by at most {y1:.4g} = {y1 / n['Y']:.3g} |Y|, omega by {w1:.4g})")
    return 0


def zpt(t, rho):
    a, b = H * (rho + 1 / rho) / 2, H * (rho - 1 / rho) / 2; return complex(EC + a * math.cos(t), b * math.sin(t))


def arclen_table(rho, n=20001):
    a, b = H * (rho + 1 / rho) / 2, H * (rho - 1 / rho) / 2; t = np.linspace(0, math.pi, n); sp = np.hypot(a * np.sin(t), b * np.cos(t)); cum = np.concatenate([[0], np.cumsum((sp[1:] + sp[:-1]) / 2 * np.diff(t))]); return t, cum


def plan():
    """discs from the right end (t 0) to the left (t pi): each one from its predicted radius (the pilots' norms interpolated in t), the next centre at arc length 0.9 (r_i + r_next); the real run recomputes every disc's enclosure and the cover command checks the radii it got"""
    import pickle
    rho = float(KW["rho"]); tay, M, J, rho0 = make_centre(); pil = []
    for f, t in zip(KW["pilots"].split(","), (0.0, math.pi / 2, math.pi)):
        res = pickle.load(open(f, "rb")); pil.append((t, res, norms_from(res, complex(res["e"]))))
    smax = max(p[2]["s"] for p in pil)
    def norms_at(t):
        i = 0 if t <= pil[1][0] else 1; u = (t - pil[i][0]) / (pil[i + 1][0] - pil[i][0]); a, b = pil[i][2], pil[i + 1][2]
        return {k: (a[k] * (1 - u) + b[k] * u if isinstance(a[k], float) else a[k]) for k in a}
    def rad_at(t):
        e = zpt(t, rho); n = norms_at(t); n["s"] = smax; b, _ = tay(e); ys, ws = var_terms(b, M, J, rho0)
        return disc_radius(n, e, ys, ws, abs(complex(b[0][-1])), None) * float(KW.get("safety", 0.92)), ys, ws
    tt, cum = arclen_table(rho); t_of = lambda s_: float(np.interp(s_, cum, tt)); s_of = lambda t_: float(np.interp(t_, tt, cum))
    discs = []; t = 0.0
    while True:
        r, ys, ws = rad_at(t); z = zpt(t, rho); y1, w1 = variation(ys, ws, r); discs.append(dict(t=t, e=[z.real, z.imag], r=r, y1=y1, w1=w1)); print(f"disc {len(discs) - 1}: t {t:.5f} e {z.real:.7f}{z.imag:+.7f}i r {r:.3e}", flush=True)
        if t >= math.pi - 1e-12: break
        t2 = t_of(s_of(t) + 1.8 * r)
        for _ in range(10):
            r2 = rad_at(min(t2, math.pi))[0]; t2n = t_of(s_of(t) + 0.9 * (r + r2))
            if abs(t2n - t2) < 1e-9: break
            t2 = t2n
        t = min(math.pi, t2)
        if cum[-1] - s_of(t) < 0.45 * r: t = math.pi
    json.dump(dict(rho=rho, H=H, EC=EC, discs=discs), open(KW["out"], "w"), indent=1); print(f"{len(discs)} discs on the upper half; {2 * len(discs) - 2} on the whole boundary (the lower half by conjugation)"); return 0


def verify():
    """--plan=JSON --fields=PKL (for the norm tables): each disc's enclosure was made with a declared variation (y1, w1) and radius; recompute the proved variation of the centre at that radius and fail when it is larger than what the enclosure used"""
    import pickle
    p = json.load(open(KW["plan"])); tay, M, J, rho0 = make_centre(); bad = 0; res = pickle.load(open(KW["fields"], "rb")); fp.fc.setup(res["N"], res["L"], res["X"], res["SG"])
    for i, d in enumerate(p["discs"]):
        e = complex(*d["e"]); b, _ = tay(e); ys, ws = var_terms(b, M, J, rho0); y1, w1 = variation(ys, ws, d["r"])
        uy, uw = d["y1"] * (0.5 if MUTATE == "low" else 1.0), d["w1"] * (0.5 if MUTATE == "low" else 1.0)
        if y1 > uy * (1 + 1e-12) or w1 > uw * (1 + 1e-12): bad += 1; print(f"FAIL disc {i}: proved variation ({y1:.4g}, {w1:.4g}) exceeds what the enclosure used ({uy:.4g}, {uw:.4g})")
    print(f"{len(p['discs'])} discs, {bad} with a variation larger than the enclosure's"); return 1 if bad else 0


def cover_check(discs, rho, sub=2000):
    """the largest uncovered stretch (|dz|) of the upper half boundary: each of `sub` pieces of t is inside the ball of centre z(t_mid) and radius a dt / 2 (|z'| <= a), covered when some disc holds that ball"""
    a, b = H * (rho + 1 / rho) / 2, H * (rho - 1 / rho) / 2; ts = np.linspace(0, math.pi, sub + 1); worst = 0.0; run = 0.0; un = []
    ec = [complex(*d["e"]) for d in discs]; rr = [d["r"] for d in discs]
    for k in range(sub):
        tm = (ts[k] + ts[k + 1]) / 2; z = complex(EC + a * math.cos(tm), b * math.sin(tm)); rad = a * (ts[k + 1] - ts[k]) / 2 * (1 + 1e-12)
        got = any(abs(z - c) + rad <= r * (1 - 1e-12) for c, r in zip(ec, rr)); seg = abs(complex(-a * math.sin(tm), b * math.cos(tm))) * (ts[k + 1] - ts[k])
        if got: run = 0.0
        else: run += seg; worst = max(worst, run); un.append(k)
    return worst, un


def cover():
    p = json.load(open(KW["plan"])); discs = p["discs"]
    if MUTATE == "nogap": discs = discs[:len(discs) // 2] + discs[len(discs) // 2 + 1:]
    worst, un = cover_check(discs, p["rho"]); print(f"{len(discs)} discs, largest uncovered gap {worst:.3e} ({len(un)} of 2000 pieces); " + ("covered" if not un else "NOT covered")); return 0 if not un else 1


def check():
    bad = []
    def ok(name, cond, val=""):
        print(f"{'ok  ' if cond else 'FAIL'} {name} {val}", flush=True)
        if not cond: bad.append(name)
    rng = np.random.default_rng(1); es = np.array([0.0079, 0.0080, 0.0081, 0.0082]); X = rng.normal(size=(4, 12)); e0 = complex(0.0080, 0.0030)
    C = np.linalg.solve(np.vander(es, 4, increasing=True), X); b, rad = taylor_mono(C, e0); de = 4e-4; worst = 0.0; scale = 0.0
    for th in np.linspace(0, 2 * np.pi, 13):
        z = e0 + de * np.exp(1j * th); direct = np.array([z ** k for k in range(4)]) @ C; taylor = sum(b[j] * (de * np.exp(1j * th)) ** j for j in range(4)); worst = max(worst, float(np.abs(direct - taylor).max())); scale = max(scale, float(np.abs(direct).max()))
    ok("the Taylor coefficients (power basis) reproduce the polynomial on the circle", worst < 1e-9 * scale, f"max difference {worst:.2e} of {scale:.2e}")
    ea, eb = 0.0075, 0.0085; cx = rng.normal(size=(6, 5)); bc, _ = taylor_cheb(cx, ea, eb, e0); worst = 0.0; scale = 0.0
    for th in np.linspace(0, 2 * np.pi, 13):
        z = e0 + de * np.exp(1j * th); sv = 2 * (z - ea) / (eb - ea) - 1; direct = np.polynomial.chebyshev.chebval(sv, cx); taylor = sum(bc[j] * (de * np.exp(1j * th)) ** j for j in range(6)); worst = max(worst, float(np.abs(direct - taylor).max())); scale = max(scale, float(np.abs(direct).max()))
    ok("the Taylor coefficients (Chebyshev basis) reproduce the series on the circle", worst < 1e-9 * scale, f"max difference {worst:.2e} of {scale:.2e}")
    bound = sum(float(np.linalg.norm(b[j])) * de ** j for j in range(1, 4)); first = float(np.linalg.norm(b[1])) * de; true = max(float(np.linalg.norm(sum(b[j] * (de * np.exp(1j * th)) ** j for j in range(1, 4)))) for th in np.linspace(0, 2 * np.pi, 13))
    ok("the sum of the terms covers the variation", bound >= true * (1 - 1e-12), f"{bound:.4g} >= {true:.4g}")
    ok("the first-order term alone does not (the mutation's input)", first < true, f"{first:.4g} < {true:.4g}")
    ys = [1.0, 0.5, 0.2]; ws = [1.0, 0.5, 0.2]; y1, _ = variation(ys, ws, 1e-2, MUTATE); full, _ = variation(ys, ws, 1e-2, None)
    ok("the variation used is at least the proved one", y1 >= full * (1 - 1e-15), f"{y1:.6g} vs {full:.6g}")
    rho = 3.0; a = H * (rho + 1 / rho) / 2; discs = [dict(e=[zpt(t, rho).real, zpt(t, rho).imag], r=0.6 * a * (math.pi / 40)) for t in np.linspace(0, math.pi, 41)]
    if MUTATE == "nogap": discs = discs[:20] + discs[21:]
    worst, un = cover_check(discs, rho); ok("the discs cover the half boundary", not un, f"largest gap {worst:.2e}")
    print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    cmd = POS[0] if POS else ""
    fn = {"check": check, "radius": radius, "plan": plan, "cover": cover, "verify": verify}.get(cmd)
    if fn is None: print(__doc__); sys.exit(2)
    sys.exit(fn())
