#!/usr/bin/env python3
"""far_box_ell.py: the norms of a node's fields at every (e', Y', omega') near the node (#89, proof/A_far_box.md section 5.2).

    far_box_ell.py check [--mutate=nodh|nok|noy|node|noq]               planted check on a small system, exit 1 when it fails
    far_box_ell.py table --fields=F [--D=100] [--yrel=0.001]            the largest disc |e' - e0| <= de the growth closes on, for the fields F of a node

The fields are those of far_weighted_cert.py: E is the fixed point of G(E) = H(P + e1 u(E (P - E))), c = exp(I E), W = c Y, Z = B W, P = (Y^2 + e u(Z^2))/2, in the algebra of the norm Om
(coefficients times x^p exp(SG |mu|)). A parameter set (e', Y', omega') with |e' - e0| <= de < e0 (so Re e' > 0 and every denominator 1 + (m - 1) e', m = 2p + 2, is away from 0), |Y' - Y0| <= y1 in Om and
1/|2p + 2 + i mu omega'| <= k/|2p + 2 + i mu omega0| (k = 1/(1 - |omega' - omega0|/omega0)) gives a map G' with the center E0 (the exact fixed point at e0) moved by
    dG = |H' - H| |inner0| + |H'| |inner' - inner0|        (H = (1 - e)/(1 + (m - 1) e), H' - H = -m (e' - e0)/((1 + (m - 1) e')(1 + (m - 1) e0)))
and a Lipschitz constant q(eps) of G' on the ball of radius eps around E0 (the formula of far_weighted_cert.lipschitz with Z' = B' c Y', |B' - B| <= (k - 1)|B| entrywise, |e'| <= e0 + de). When
q(eps) < 1 and eps >= 1.01 dG/(1 - q(eps)), the fixed point E' of G' (the fields at the new parameters) lies within eps of E0, so ||E'|| <= ||E0|| + eps, ||c'|| <= ||c0|| exp(tau eps/2) and so on
(`grow` returns them). Norms are float64 with the margin of far_weighted_cert (1 + 1e-9) on every product. It is a bound in the algebra norm Om only: it does not give the multiplier norm
M_s of the fields (the sup on the torus), which is the node's value plus the increment in Om. For complex e' only |e'| and |1 - e'| >= 1 - |e'| enter, and the check runs at real e'."""
import math
import os
import sys
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
MUTATE = KW.get("mutate")
_argv = sys.argv; sys.argv = sys.argv[:1]
import far_weighted_cert as fc  # noqa: E402
sys.argv = _argv
from flint import arb  # noqa: E402

MARG = fc.MARG
MUTS = ("nodh", "nok", "noy", "node", "noq")


def h_bounds(e0, de, ere=None, ome=None):
    """(d0, dH): sup over |e' - e0| <= de and m = 2p + 2 >= 2 of |H'| and of |H' - H|; the sup of m/((1 + (m - 1) a)(1 + (m - 1) b)) is at the root of a b u^2 + 2 a b u + (a + b - 1)
    (u = m - 1), a = e0 - de, b = e0; the sup over even integers is at most the one over real m >= 2"""
    ere = e0 if ere is None else ere
    a, b = ere - de, ere
    assert a > 0, "the disc contains the pole e' = -1/(m - 1) or reaches 0"
    d0 = ((1 - e0 if ome is None else ome) + de) / (1 + a)
    u = max(1.0, -1 + math.sqrt(1 + (1 - a - b) / (a * b))); m = u + 1
    return d0 * MARG, de * m / ((1 + u * a) * (1 + u * b)) * MARG


def norms_of(res, r, e):
    """the Om norms (with remainders) of the fields of a node, and of the combinations the map uses"""
    e = arb(e); e1 = e / (1 - e); P, E = res["P"], res["E"]
    inner = fc.fx_add(P, fc.fx_scale(fc.fx_up(fc.fx_mul(E, fc.fx_add(P, E, 1, -1)), r), e1))
    n = {k: res[k].norm() for k in ("Y", "E", "c", "W", "Z", "P")}
    n["PE"] = fc.fx_add(P, E, 1, -1).norm(); n["PE2"] = fc.fx_add(P, E, 1, -2).norm(); n["inner"] = inner.norm(); n["tau"] = fc.fl(r) * fc.Wt.X
    return n


def lip(n, e0, de, y1, k, eps, dP, mutate=None, ere=None, s=1.0, ome=None):
    """the Lipschitz constant of G' on the ball of radius eps around E0 (far_weighted_cert.lipschitz with the new parameters)"""
    tau, a = n["tau"], n["tau"] / 2; eb = e0 + de; tb = eb / (1 - eb); d0, _ = h_bounds(e0, de, ere, ome); g = math.exp(a * eps)
    w0 = n["W"] + n["c"] * y1
    Zn = k * (n["Z"] + s * n["c"] * y1 / tau); Lz = k * s * (w0 / 2) * g ** 3; Zb = Zn + k * s * (w0 / tau) * (g - 1); Lp = eb * tau * Zb * Lz
    return d0 * (Lp * (1 + tb * tau * (n["E"] + eps)) + tb * tau * (n["PE2"] + dP + Lp * eps + 2 * eps)) * MARG


def grow(n, e0, de, y1, w1, omega0, mutate=None, ere=None, s=1.0, ome=None):
    """norms of the fields at every (e', Y', omega') with |e' - e0| <= de, |Y' - Y0| <= y1, |omega' - omega0| <= w1; None when the fixed point's equation does not close"""
    tau = n["tau"]; eb = e0 + de; tb = eb / (1 - eb); k = 1 / (1 - w1 / omega0)
    if mutate == "nok": k = 1.0
    if mutate == "noy": y1 = 0.0
    if mutate == "node": de = 0.0
    d0, dH = h_bounds(e0, de, ere, ome) if de > 0 else (1.0, 0.0)
    if mutate == "nodh": dH = 0.0
    dle1 = de / ((1 - eb) * (1 - e0))
    Zn = k * (n["Z"] + s * n["c"] * y1 / tau); dZ = (k - 1) * n["Z"] + k * s * n["c"] * y1 / tau
    dP = (y1 * (2 * n["Y"] + y1) + tau * (de * Zn ** 2 + e0 * dZ * (Zn + n["Z"]))) / 2 * MARG
    dinner = dP * (1 + tb * tau * n["E"]) + dle1 * tau * n["E"] * n["PE"]
    dG = (dH * n["inner"] + d0 * dinner) * MARG
    q = lip(n, e0, de, y1, k, 0.0, dP, None, ere, s, ome)
    if not q < 1: return None
    eps = 1.01 * dG / (1 - q) + 1e-300
    for _ in range(200):
        q = lip(n, e0, de, y1, k, eps, dP, None, ere, s, ome)
        if not q < 1: return None
        new = 1.01 * dG / (1 - q) + 1e-300
        if mutate == "noq": new = 1.01 * dG
        if abs(new - eps) < 1e-12 * new: break
        eps = new
    else:
        return None
    eps = new * (1 + 1e-9); q = lip(n, e0, de, y1, k, eps, dP, None, ere, s, ome)
    if not (q < 1 and eps >= dG / (1 - q) or mutate == "noq"): return None
    g = math.exp(tau / 2 * eps) * MARG; w0 = n["W"] + n["c"] * y1
    cN = n["c"] * g; WN = w0 + n["c"] * (g - 1) * (n["Y"] + y1); ZN = Zn + k * s * (w0 / tau) * (g - 1)
    PN = n["P"] + dP + eb * tau / 2 * (ZN ** 2 - Zn ** 2)
    out = dict(E=n["E"] + eps, c=cN, W=WN, Z=ZN, P=PN, Y=n["Y"] + y1, eps=eps, q=q, dG=dG, k=k, dP=dP,
               dc=n["c"] * (g - 1), dW=n["c"] * (g - 1) * (n["Y"] + y1) + n["c"] * y1, dZ=dZ + k * s * (w0 / tau) * (g - 1), dPf=dP + eb * tau / 2 * (ZN ** 2 - Zn ** 2))
    return {a: float(v) * (MARG if a not in ("q", "k") else 1.0) for a, v in out.items()}


def max_disc(n, e0, y_per_e, w_per_e, omega0, top=None, **kw):
    """the largest de (bisection) with y1 = y_per_e de and w1 = w_per_e de for which grow closes"""
    lo, hi = 0.0, min(top or e0, e0) * 0.999
    if grow(n, e0, hi, y_per_e * hi, w_per_e * hi, omega0, **kw) is not None: return hi
    for _ in range(50):
        mid = (lo + hi) / 2
        if mid > 0 and grow(n, e0, mid, y_per_e * mid, w_per_e * mid, omega0, **kw) is not None: lo = mid
        else: hi = mid
    return lo


# ---------------------------------------------------------------------------------------------------- the planted check
def toy(N=24, L=14, X=1.02, SG=0.2, seed=1, amp=4.0):
    """a small Y (norm about 3) with the structure of the node's: a real-symmetric array whose harmonics fall off, in the algebra of the norm Om"""
    from flint import acb
    fc.setup(N, L, X, SG); rng = np.random.default_rng(seed); rows = []
    for p in range(N + 1):
        row = [acb(0)] * (2 * L + 1)
        for mu in range(1, L + 1, 2):
            a, b = rng.normal(size=2) * amp * 0.5 ** p * math.exp(-0.9 * mu); row[L + mu] = acb(a, b); row[L - mu] = acb(a, -b)
        rows.append(row)
    return rows


def ct_of(rows, e, w):
    r = arb(1) / 25; e = arb(e); return types.SimpleNamespace(r=r, e=e, e1=e / (1 - e), omega=float(w), rows=rows)


def perturb(rows, size, seed):
    from flint import acb
    rng = np.random.default_rng(seed); out = []
    for p, row in enumerate(rows):
        new = list(row)
        L = (len(row) - 1) // 2
        for mu in range(1, L + 1, 2):
            a, b = rng.normal(size=2) * size * 0.5 ** p * math.exp(-0.9 * mu); new[L + mu] = row[L + mu] + acb(a, b); new[L - mu] = row[L - mu] + acb(a, -b)
        out.append(new)
    return out


def check_toy(mutate=None, verbose=True):
    """true fixed points at moved parameters against the grown norms: returns the list of (name, true, bound, ok)"""
    e0, w0 = 1 / 98, 3.6275
    rows = toy(); ct = ct_of(rows, e0, w0); res = fc.solve_fields(ct, verbose=False)
    n = norms_of(res, ct.r, e0); out = []; allok = True
    for de, dw, ysize in ((0.0, 0.0, 0.02), (0.004, 0.0, 0.0), (0.0, 0.5, 0.0), (0.002, -0.3, 0.01), (-0.003, 0.2, 0.01)):
        e1 = e0 + de; w1 = w0 + dw; rows1 = perturb(rows, ysize, 5) if ysize else rows
        ct1 = ct_of(rows1, e1, w1); res1 = fc.solve_fields(ct1, verbose=False)
        dY = fc.fx_add(res1["Y"], res["Y"], 1, -1).norm(); dE = fc.fx_add(res1["E"], res["E"], 1, -1).norm_arr()
        g = grow(n, e0, abs(de), dY * (1 + 1e-6) + 1e-14, abs(dw), w0, mutate)
        if g is None: out.append((f"de {de} dw {dw} y {ysize}: grow closed", 0.0, 0.0, False)); allok = False; continue
        rows_ = [("dE of the arrays", dE, g["eps"]), ("(1 - q) eps - dG", g["dG"], g["eps"] * (1 - g["q"])), ("E", res1["E"].norm(), g["E"]), ("c", res1["c"].norm(), g["c"]), ("W", res1["W"].norm(), g["W"]), ("Z", res1["Z"].norm(), g["Z"]), ("P", res1["P"].norm(), g["P"])]
        for name, true, bound in rows_:
            ok = true <= bound; allok &= ok; out.append((f"de {de:+.3f} dw {dw:+.3f} dY {dY:.1e} {name}", true, bound, ok))
    if verbose:
        for name, t, b, ok in out: print(f"  {'ok  ' if ok else 'FAIL'} {name}: true {t:.6g} bound {b:.6g}  ratio {t / b if b else float('nan'):.4f}")
    return out, allok


def check():
    mut = MUTATE
    if mut is not None and mut not in MUTS: raise SystemExit(f"unknown mutation {mut}; {MUTS}")
    bad = []
    d0, dH = h_bounds(1 / 98, 0.003)
    if mut == "nodh": dH = 0.0
    m = np.arange(2, 4000, 2); a, b = 1 / 98 - 0.003, 1 / 98
    dens = m * 0.003 / ((1 + (m - 1) * a) * (1 + (m - 1) * b))
    ok = dens.max() <= dH and dH <= dens.max() * 1.02; print(f"  {'ok  ' if ok else 'FAIL'} sup |H' - H| {dH:.6g} from the root, grid max {dens.max():.6g}")
    if not ok: bad.append("dH")
    if mut == "nodh": d0, dH = h_bounds(1 / 98, 0.003)
    for e1 in (1 / 98 - 0.003, 1 / 98 + 0.003):
        m = np.arange(2, 4000, 2); h1 = abs(1 - e1) / abs(1 + (m - 1) * e1); h0 = (1 - 1 / 98) / (1 + (m - 1) / 98)
        ok = (h1 <= d0).all() and (np.abs(h1 - h0) <= dH).all(); print(f"  {'ok  ' if ok else 'FAIL'} |H'| <= {d0:.6f} and |H' - H| <= dH at e' = {e1:.5f}")
        if not ok: bad.append("H")
    out, allok = check_toy(mut)
    if not allok: bad.append("toy")
    print("check", "FAILED: " + ", ".join(bad) if bad else "passed", f"(mutate {mut})")
    return 1 if bad else 0


def table():
    fields = KW["fields"]; D = float(KW.get("D", 100)); e0 = 1 / (D - 2); yrel = float(KW.get("yrel", 0.001))
    import far_weighted_block as fb
    res = fb._Unpickler(open(fields, "rb")).load(); fc.setup(res["N"], res["L"], res["X"], res["SG"])
    r = arb(1) / 25; n = norms_of(res, r, e0); omega0 = res["omega"]
    print(f"fields {fields}: X {res['X']} SG {res['SG']} e0 {e0:.6g}; norms " + ", ".join(f"{k} {v:.5g}" for k, v in n.items()))
    for ypr in (0.0, 1.0, 5.0, 20.0):
        for wpr in (0.0, 1.0):
            de = max_disc(n, e0, ypr * n["Y"], wpr * omega0, omega0)
            print(f"  |Y' - Y| <= {ypr:g} |Y| per unit e, |w' - w| <= {wpr:g} w per unit e: largest de {de:.4g} ({de / e0:.2%} of e0)")
    return 0


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    raise SystemExit({"check": check, "table": table}[cmd]())
