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


def lagrange_taylor(es, X, e0):
    """the Taylor coefficients b_0..b_{m-1} at the complex point e0 of the polynomial through (es[i], X[i]); b_j as an acb_mat row-product, returned as complex arrays (midpoints) and the largest radius"""
    m = len(es); z0 = acb(float(e0.real), float(e0.imag)); L = []
    for i in range(m):
        poly = [acb(1)]
        for k in range(m):
            if k == i: continue
            c0 = (z0 - arb(float(es[k]))) / arb(float(es[i]) - float(es[k])); inv = 1 / arb(float(es[i]) - float(es[k]))
            new = [acb(0)] * (len(poly) + 1)
            for j, c in enumerate(poly): new[j] += c * c0; new[j + 1] += c * inv
            poly = new
        L.append(poly)
    Xm = acb_mat(m, X.shape[1], [acb(float(v)) for v in np.asarray(X, float).ravel()]); out = []; rad = 0.0
    for j in range(m):
        row = acb_mat(1, m, [L[i][j] for i in range(m)]); prod = row * Xm; vals = [prod[0, c] for c in range(X.shape[1])]
        out.append(np.array([complex(v.real.mid(), v.imag.mid()) for v in vals])); rad = max(rad, max(float(v.real.rad()) + float(v.imag.rad()) for v in vals))
    return out, rad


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


def load_states(files):
    zs = [np.load(f) for f in files]; return np.array([float(z["e"]) for z in zs]), np.array([z["x"] for z in zs]), int(zs[0]["M"]), int(zs[0]["J"]), float(zs[0]["rho"])


def norms_from(res, e):
    import types
    fp.fc.setup(res["N"], res["L"], res["X"], res["SG"]); ct = types.SimpleNamespace(r=arb(1) / 25, e1=acb(e.real, e.imag) / (1 - acb(e.real, e.imag))); n = fp.norms_of(res, ct); n["s"] = res["s"]; return n


def radius():
    import pickle
    res = pickle.load(open(KW["fields"], "rb")); e = complex(res["e"]); n = norms_from(res, e); es, X, M, J, rho0 = load_states(KW["states"].split(","))
    b, rad = lagrange_taylor(es, X, e); ys, ws = var_terms(b, M, J, rho0); w0 = abs(res["omega"])
    print(f"e {e.real:.9f}{e.imag:+.9f}i; Taylor coefficients to degree {len(b) - 1} at 200 bits, radius {rad:.1e}; |L b_j|_Om {['%.4g' % y for y in ys]}, |b_j[-1]| {['%.4g' % w for w in ws]}")
    for m in [float(v) for v in KW.get("mults", "1,3").split(",")]:
        d = be.max_disc(n, abs(e), m * ys[0], m * ws[0], w0, top=e.real, ere=e.real, s=n["s"], ome=abs(1 - e)); print(f"  {m:g}x first order: largest disc {d:.3e}")
    d = disc_radius(n, e, ys, ws, w0, MUTATE); y1, w1 = variation(ys, ws, d, MUTATE); print(f"  proved variation: largest disc {d:.4e} (Y moves by at most {y1:.4g} = {y1 / n['Y']:.3g} |Y|, omega by {w1:.4g})")
    return 0


def zpt(t, rho):
    a, b = H * (rho + 1 / rho) / 2, H * (rho - 1 / rho) / 2; return complex(EC + a * math.cos(t), b * math.sin(t))


def plan():
    import pickle
    rho = float(KW["rho"]); es, X, M, J, rho0 = load_states(KW["states"].split(",")); pil = []
    for f, t in zip(KW["pilots"].split(","), (0.0, math.pi / 2, math.pi)):
        res = pickle.load(open(f, "rb")); pil.append((t, res, norms_from(res, complex(res["e"]))))
    def norms_at(t):
        ts = [p[0] for p in pil]; i = 0 if t <= ts[1] else 1; u = (t - ts[i]) / (ts[i + 1] - ts[i]); a, b = pil[i][2], pil[i + 1][2]
        return {k: (a[k] * (1 - u) + b[k] * u if isinstance(a[k], float) else a[k]) for k in a}, pil[i][1]["omega"] * (1 - u) + pil[i + 1][1]["omega"] * u
    def rad_at(t):
        e = zpt(t, rho); n, om = norms_at(t); b, _ = lagrange_taylor(es, X, e); ys, ws = var_terms(b, M, J, rho0); n = dict(n); n["s"] = max(p[2]["s"] for p in pil)
        return disc_radius(n, e, ys, ws, abs(complex(b[0][-1])), None) * float(KW.get("safety", 0.92))
    discs = []; t = 0.0
    while t < math.pi - 1e-12:
        r = rad_at(t); discs.append(dict(t=t, e=[zpt(t, rho).real, zpt(t, rho).imag], r=r)); print(f"disc {len(discs) - 1}: t {t:.5f} e {zpt(t, rho):.7f} r {r:.3e}", flush=True)
        t2 = min(math.pi, t + 2 * r / H * 0.9)
        for _ in range(8):
            r2 = rad_at(t2) if t2 < math.pi else rad_at(math.pi - 1e-9); s = 0.9 * (r + r2); t_new = min(math.pi, t + s / abs(1j * H * 0 + (zpt(t + 1e-6, rho) - zpt(t, rho)) / 1e-6));
            if abs(t_new - t2) < 1e-7: break
            t2 = t_new
        t = t2
        if t >= math.pi - 1e-12: break
    r = rad_at(math.pi - 1e-9); discs.append(dict(t=math.pi, e=[zpt(math.pi, rho).real, zpt(math.pi, rho).imag], r=r)); print(f"disc {len(discs) - 1}: t {math.pi:.5f} r {r:.3e}")
    json.dump(dict(rho=rho, H=H, EC=EC, discs=discs), open(KW["out"], "w"), indent=1); print(f"{len(discs)} discs on the upper half; {2 * len(discs) - 2} on the whole boundary (the lower half by conjugation)"); return 0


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
    rng = np.random.default_rng(1); es = np.array([0.0079, 0.0080, 0.0081, 0.0082]); X = rng.normal(size=(4, 12)); e0 = complex(0.0080, 0.0030); b, rad = lagrange_taylor(es, X, e0)
    V = np.vander(es, 4, increasing=True); C = np.linalg.solve(V, X); de = 4e-4; worst = 0.0
    for th in np.linspace(0, 2 * np.pi, 13):
        z = e0 + de * np.exp(1j * th); direct = np.array([z ** k for k in range(4)]) @ C; taylor = sum(b[j] * (de * np.exp(1j * th)) ** j for j in range(4)); worst = max(worst, float(np.abs(direct - taylor).max()))
    ok("the Taylor coefficients reproduce the polynomial on the circle", worst < 1e-9 * np.abs(direct).max(), f"max difference {worst:.2e}")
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
    fn = {"check": check, "radius": radius, "plan": plan, "cover": cover}.get(cmd)
    if fn is None: print(__doc__); sys.exit(2)
    sys.exit(fn())
