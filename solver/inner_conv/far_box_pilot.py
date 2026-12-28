#!/usr/bin/env python3
"""far_box_pilot.py: the fields of far_weighted_cert.py at a complex e' (#89, proof/A_far_box.md section 5.2).

    far_box_pilot.py check [--mutate=noim|nobmax]            planted checks of the complex operators, exit 1 when one fails
    far_box_pilot.py poly --states=F1,F2,.. --e=RE,IM --out=NPZ    the centre x(e') of the polynomial through the states, and its e-derivative
    far_box_pilot.py enclose --center=NPZ --N= --L= --X= --SG= --out=PKL [--ere= --eim=]
                                                                   the fixed-point enclosure of the fields of the centre at e' (complex e, omega and Y)
    far_box_pilot.py disc --fields=PKL --dy=ABS --dw=ABS ...       the largest disc |e - e'| <= de the growth of far_box_ell.py closes on

The centre Y at e' is data (a polynomial in e, or a solved state): the fields are the fixed point of G for that Y, which needs no F(Y) = 0. The operators are those of far_weighted_cert.py with
e, e1 and omega complex: the scalars e and e1 multiply by a complex fixed-point pair, H divides by 1 + e1 (2p + 2) entrywise, and B by 2p + 2 + i mu omega, whose entries are no longer bounded
by 1/(2p + 2) (their largest, times r, enters the Lipschitz constant as s)."""
import math
import os
import sys
import time
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
MUTATE = KW.get("mutate")
_argv = sys.argv; sys.argv = sys.argv[:1]
import far_weighted_cert as fc  # noqa: E402
import far_box_ell as be  # noqa: E402
sys.argv = _argv
from flint import acb, arb  # noqa: E402

MARG, PB, ULP, Fx = fc.MARG, fc.PB, fc.ULP, fc.Fx
fixed = fc.fixed


def _cmul(f, kr, ki, dr, di, zabs):
    na = f.norm_arr(); Om = fc.omega(Fx.N, Fx.L); rnd = 3 * ULP * float(Om.sum())
    return Fx((f.re * kr - f.im * ki) >> PB, (f.re * ki + f.im * kr) >> PB, (f.e * zabs + (dr + di) * na + rnd) * MARG)


def cx_scale(f, z):
    """z f for an acb z"""
    z = acb(z); kr, dr = fixed(z.real); ki, di = fixed(z.imag)
    if MUTATE == "noim": ki, di = 0, 0.0
    return _cmul(f, kr, ki, dr, di, float(abs(z).upper()) * MARG)


def cx_H(f, e1):
    """(H f)[p] = f[p] / (1 + e1 (2 p + 2)): the sup of the entries multiplies the remainder"""
    v = [1 / (1 + acb(e1) * (2 * p + 2)) for p in range(Fx.N + 1)]; fr = [fixed(x.real) for x in v]; fi = [fixed(x.imag) for x in v]
    kr = np.array([x[0] for x in fr], dtype=object)[:, None]; ki = np.array([x[0] for x in fi], dtype=object)[:, None]
    return _cmul(f, kr, ki, max(x[1] for x in fr), max(x[1] for x in fi), max(float(abs(x).upper()) for x in v) * MARG)


def h_sup(e1):
    return max(float(abs(1 / (1 + acb(e1) * (2 * p + 2))).upper()) for p in range(Fx.N + 1)) * MARG


def b_table(r, w):
    """the entries 2 (p + 1) / (r (2 p + 2 + i mu omega)) of B as fixed-point pairs, their largest modulus times r (s), and the table's rounding"""
    N, L = Fx.N, Fx.L; b = np.zeros((N + 1, 2 * L + 1), dtype=object); bi = np.zeros((N + 1, 2 * L + 1), dtype=object); dmax = 0.0; s = 0.0; w = acb(w)
    for p in range(N + 1):
        for i in range(2 * L + 1):
            mu = i - L; v = 2 * (p + 1) / (r * (acb(2 * p + 2) + acb(0, 1) * mu * w)); a1, d1 = fixed(v.real); a2, d2 = fixed(v.imag); b[p, i] = a1; bi[p, i] = a2
            dmax = max(dmax, d1 + d2); s = max(s, float(abs(v).upper()) * float(r))
    return b, bi, dmax, 1.0 if MUTATE == "nobmax" else s * MARG


_BT = {}


def table_of(r, w):
    key = (Fx.N, Fx.L, str(w), str(r))
    if key not in _BT: _BT[key] = b_table(r, w)
    return _BT[key]


def cx_B(f, r, w):
    N, L = Fx.N, Fx.L; b, bi, dmax, s = table_of(r, w)
    Om = fc.omega(N, L); re = np.zeros_like(f.re); im = np.zeros_like(f.im)
    re[:-1] = (f.re[1:] * b[:-1] - f.im[1:] * bi[:-1]) >> PB; im[:-1] = (f.re[1:] * bi[:-1] + f.im[1:] * b[:-1]) >> PB
    na = f.norm_arr(); rnd = 3 * ULP * float(Om.sum()); inv = s / (fc.fl(r) * fc.Wt.X)
    return Fx(re, im, (f.e * inv + dmax * na + rnd) * MARG)


def G_map(E, Y, ct, parts=False):
    r, e, e1 = ct.r, ct.e, ct.e1
    c = fc.fx_exp(fc._fx_I(E, r)); W = fc.fx_mul(c, Y); Z = cx_B(W, r, ct.omega)
    P = fc.fx_scale(fc.fx_add(fc.fx_mul(Y, Y), cx_scale(fc.fx_up(fc.fx_mul(Z, Z), r), e)), arb(1) / 2)
    inner = fc.fx_add(P, cx_scale(fc.fx_up(fc.fx_mul(E, fc.fx_add(P, E, 1, -1)), r), e1))
    Gm = cx_H(inner, e1)
    return (Gm, c, W, Z, P) if parts else Gm


def lipschitz(c, W, Z, P, E, eps, ct):
    """far_weighted_cert.lipschitz with |e|, |e1|, the sup of |H| and the factor s of B"""
    r = ct.r; tau = fc.fl(r) * fc.Wt.X; a = tau / 2; nc, w0, nZ = c.norm(), W.norm(), Z.norm(); nE = E.norm_arr(); s = b_table(r, ct.omega)[3] if (fc.Fx.N, fc.Fx.L, str(ct.omega), str(r)) not in _BT else _BT[(fc.Fx.N, fc.Fx.L, str(ct.omega), str(r))][3]
    nPE = fc.fx_add(P, E, 1, -2).norm(); g = np.exp(a * eps)
    Lz = s * (w0 / 2) * g ** 3; Zb = nZ + s * (w0 / tau) * (g - 1); ea, e1a = float(abs(acb(ct.e)).upper()), float(abs(acb(ct.e1)).upper()); Lp = ea * tau * Zb * Lz
    d0 = h_sup(ct.e1)
    return d0 * (Lp * (1 + e1a * tau * (nE + eps)) + e1a * tau * (nPE + Lp * eps + 2 * eps)) * MARG


def solve_fields(ct, iters=40, tol=1e-30, verbose=True):
    Y = Fx.of_acb(ct.rows); r, e1 = ct.r, ct.e1
    E = cx_H(fc.fx_scale(fc.fx_mul(Y, Y), arb(1) / 2), e1).mid()
    for it in range(iters):
        t0 = time.time(); Gm, c, W, Z, P = G_map(E, Y, ct, parts=True)
        dfx = fc.fx_add(Gm, E, 1, -1); d = dfx.norm()
        if verbose: print(f"  iter {it}: defect {d:.3e} (array {dfx.norm_arr():.3e}, remainder {dfx.e:.3e}) [{time.time() - t0:.1f} s]", flush=True)
        if d < tol or (it > 3 and dfx.norm_arr() < dfx.e * 2): break
        E = Gm.mid()
    q0 = lipschitz(c, W, Z, P, E, 0.0, ct); eps = 1.01 * d / (1 - q0) if q0 < 1 else float("inf"); q = lipschitz(c, W, Z, P, E, eps, ct) if q0 < 1 else q0
    if not (q < 1 and eps >= d / (1 - q)): return dict(closes=False, q0=q0, q=q, d=d, eps=eps)
    Et = Fx(E.re, E.im, eps); Gm, c, W, Z, P = G_map(Et, Y, ct, parts=True)
    return dict(closes=True, Y=Y, E=Et, c=c, W=W, Z=Z, P=P, d=d, q=q, q0=q0, eps=eps)


def center(x, M, J, rho0, e, r=None):
    """the centre of a (complex) state vector x of conv.py at e: rows[p][mu] as far_weighted_cert.Center, with the pair a +- i b taken over complex a, b"""
    r = arb(1) / 25 if r is None else r; Lc = M + 1; K = (M + 1) // 2; n = 2 * K * (J + 1); assert len(x) == n + 1
    zz = np.asarray(x[:n]).reshape(J + 1, K, 2); f = r / arb(rho0); rows = []
    ac = lambda v: acb(float(np.real(v)), float(np.imag(v)))  # noqa: E731
    for p in range(J + 1):
        fp = f ** p; row = [acb(0)] * (2 * Lc + 1)
        for i in range(K):
            mu = 2 * i + 1; a, b = ac(zz[p, i, 0]) * fp, ac(zz[p, i, 1]) * fp; row[Lc + mu] = a + acb(0, 1) * b; row[Lc - mu] = a - acb(0, 1) * b
        rows.append(row)
    e = acb(float(np.real(e)), float(np.imag(e)))
    return types.SimpleNamespace(rows=rows, r=r, e=e, e1=e / (1 - e), omega=ac(x[n]), M=M, J=J)


def norms_of(res, ct):
    P, E = res["P"], res["E"]; r = ct.r
    inner = fc.fx_add(P, cx_scale(fc.fx_up(fc.fx_mul(E, fc.fx_add(P, E, 1, -1)), r), ct.e1))
    n = {k: res[k].norm() for k in ("Y", "E", "c", "W", "Z", "P")}
    n["PE"] = fc.fx_add(P, E, 1, -1).norm(); n["PE2"] = fc.fx_add(P, E, 1, -2).norm(); n["inner"] = inner.norm(); n["tau"] = fc.fl(r) * fc.Wt.X
    return n


def poly(files, e):
    """the polynomial of degree len(files) - 1 in e through the states' vectors: x(e') and dx/de at e' (complex)"""
    zs = [np.load(f) for f in files]; es = np.array([float(z["e"]) for z in zs]); X = np.array([z["x"] for z in zs]); m = len(es)
    V = np.vander(es, m, increasing=True); C = np.linalg.solve(V, X)
    ev = np.array([e ** k for k in range(m)]); dv = np.array([k * e ** (k - 1) if k else 0 for k in range(m)])
    return ev @ C, dv @ C, int(zs[0]["M"]), int(zs[0]["J"]), float(zs[0]["rho"])


# ---------------------------------------------------------------------------------------------------- planted checks
def np_G(E, Y, ct, N, L):
    """the same map in numpy complex128 on arrays (N + 1, 2 L + 1): an independent implementation for the planted check"""
    from scipy.signal import fftconvolve
    r = float(ct.r); e = complex(ct.e.real.mid(), ct.e.imag.mid()); e1 = e / (1 - e); w = complex(ct.omega.real.mid(), ct.omega.imag.mid())
    mul = lambda f, g: fftconvolve(f, g)[:N + 1, L:3 * L + 1]  # noqa: E731
    up = lambda f: np.vstack([np.zeros((1, 2 * L + 1)), r * f[:-1]])  # noqa: E731
    pp = np.arange(N + 1)[:, None]; mu = np.arange(-L, L + 1)[None, :]
    I = lambda f: np.vstack([np.zeros((1, 2 * L + 1)), r * f[:-1] / (2 * pp[1:])])  # noqa: E731
    B = lambda f: np.vstack([2 * (pp[:-1] + 1) * f[1:] / (r * (2 * pp[:-1] + 2 + 1j * mu * w)), np.zeros((1, 2 * L + 1))])  # noqa: E731
    h = np.zeros_like(E); h[0, L] = 1; t = h.copy()
    a = I(E)
    for k in range(1, 60): t = mul(a, t) / k; h = h + t
    c = h; W = mul(c, Y); Z = B(W); P = (mul(Y, Y) + e * up(mul(Z, Z))) / 2
    inner = P + e1 * up(mul(E, P - E)); return inner / (1 + e1 * (2 * pp + 2))


def arr(f):
    return (np.array(fc.objf(f.re)) + 1j * np.array(fc.objf(f.im)))


def toy_ct(e, w, N=24, L=14, seed=1):
    rows = be.toy(N, L, 1.02, 0.2, seed)
    return types.SimpleNamespace(rows=rows, r=arb(1) / 25, e=acb(*e), e1=acb(*e) / (1 - acb(*e)), omega=acb(*w))


def check():
    N, L = 24, 14; bad = []
    for e, w in (((1 / 98, 0.0), (3.6275, 0.0)), ((0.00799, 0.0029), (3.65, -0.058)), ((0.0117, 0.0), (3.6, 0.0))):
        fc.setup(N, L, 1.02, 0.2); ct = toy_ct(e, w, N, L); res = solve_fields(ct, verbose=False)
        if not res["closes"]: print("  FAIL did not close", e, w); bad.append(("close", e)); continue
        Ea = arr(res["E"]); d = np.abs(np_G(Ea, arr(res["Y"]), ct, N, L) - Ea) * fc.omega(N, L); dn = float(d.sum()); tol = 1e-9
        ok = dn <= tol; print(f"  {'ok  ' if ok else 'FAIL'} e {e} omega {w}: numpy G(E) - E in Om {dn:.3e} <= {tol:.0e}, q {res['q']:.4f}"); ok or bad.append(("np", e))
        pp = np.arange(N + 1)[:, None]; mu = np.arange(-L, L + 1)[None, :]; sn = float((2 * (pp + 1) / np.abs(2 * pp + 2 + 1j * mu * complex(*w))).max())
        sc = table_of(ct.r, ct.omega)[3]; ok = sc >= sn * (1 - 1e-12) and sc <= sn * (1 + 1e-6); print(f"  {'ok  ' if ok else 'FAIL'} s = {sc:.9f} against numpy max |2 (p + 1)/(2 p + 2 + i mu omega)| = {sn:.9f}"); ok or bad.append(("s", e))
        if w[1] == 0.0 and e[1] == 0.0:
            ctr = types.SimpleNamespace(rows=ct.rows, r=ct.r, e=arb(e[0]), e1=arb(e[0]) / (1 - arb(e[0])), omega=w[0]); rr = fc.solve_fields(ctr, verbose=False)
            df = fc.fx_add(rr["E"], res["E"], 1, -1).norm_arr(); ok = df <= rr["eps"] + res["eps"] + 1e-12
            print(f"  {'ok  ' if ok else 'FAIL'} e {e}: complex code against far_weighted_cert's real code: |E - E_real| {df:.2e} <= sum of the radii {rr['eps'] + res['eps']:.2e}"); ok or bad.append(("real", e))
    fc.setup(N, L, 1.02, 0.2); w = (0.2, 0.5); pp = np.arange(N + 1)[:, None]; mu = np.arange(-L, L + 1)[None, :]; sn = float((2 * (pp + 1) / np.abs(2 * pp + 2 + 1j * mu * complex(*w))).max())
    sc = table_of(arb(1) / 25, acb(*w))[3]; ok = sc >= sn * (1 - 1e-12) and sn > 1.2; print(f"  {'ok  ' if ok else 'FAIL'} omega {w} (a planted case with s > 1): s = {sc:.6f} against numpy {sn:.6f}"); ok or bad.append(("s", w))
    print("check", "FAILED: " + ", ".join(str(b) for b in bad) if bad else "passed", f"(mutate {MUTATE})")
    return 1 if bad else 0


def enclose():
    z = np.load(KW["center"]); x = z["x"]; e = complex(float(KW["ere"]), float(KW.get("eim", 0)))
    if "xi" in z.files: x = x + 1j * z["xi"]
    N, L, X, SG = int(KW["N"]), int(KW["L"]), float(KW["X"]), float(KW["SG"]); fc.setup(N, L, X, SG)
    ct = center(x, int(z["M"]), int(z["J"]), float(z["rho"]), e); t0 = time.time(); res = solve_fields(ct)
    print(f"closes {res['closes']} q {res['q']:.4f} eps {res['eps']:.3e} defect {res['d']:.3e} [{time.time() - t0:.0f} s]", flush=True)
    if not res["closes"]: return 1
    import pickle
    s = table_of(ct.r, ct.omega)[3]; res.update(N=N, L=L, X=X, SG=SG, e=complex(e), omega=complex(ct.omega.real.mid(), ct.omega.imag.mid()), s=s, ere=float(e.real))
    pickle.dump(res, open(KW["out"], "wb")); print("norms", {k: round(v, 5) for k, v in norms_of(res, ct).items()}, "s", s); return 0


def disc():
    """--fields=PKL --states=F1,.. [--mults=1,3,10]: the largest disc around the pilot point the growth closes on, with |Y' - Y| <= m |dY/de| de and |omega' - omega| <= m |domega/de| de"""
    import pickle
    res = pickle.load(open(KW["fields"], "rb")); fc.setup(res["N"], res["L"], res["X"], res["SG"]); e = complex(res["e"]); ct = types.SimpleNamespace(r=arb(1) / 25, e1=acb(e.real, e.imag) / (1 - acb(e.real, e.imag)))
    n = norms_of(res, ct); x, dx, M, J, r0 = poly(KW["states"].split(","), e); dct = center(dx, M, J, r0, 0.0); ydot = Fx.of_acb(dct.rows).norm_arr(); wdot = abs(complex(dx[-1])); w0 = abs(res["omega"])
    s = res["s"]; out = []
    for m in [float(v) for v in KW.get("mults", "1,3,10").split(",")]:
        de = be.max_disc(n, abs(e), m * ydot, m * wdot, w0, top=e.real, ere=e.real, s=s, ome=abs(1 - e)); out.append((m, de))
        print(f"|e'| {abs(e):.6f} Re {e.real:.6f} |dY/de|_Om {ydot:.4g} ({ydot / n['Y']:.3g} |Y|) |domega/de| {wdot:.4g}: with {m:g}x the variation, the largest disc is {de:.3e}", flush=True)
    return 0


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    raise SystemExit({"check": check, "enclose": enclose, "disc": disc}[cmd]())
