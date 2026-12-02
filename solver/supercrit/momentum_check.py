#!/usr/bin/env python3
"""The momentum constraint on the truncated 1/n series of the supercritical branch (expand.py, expand_fast.py).

E1-E4 (hp/src/model.rs) do not contain the momentum constraint G_tr = kappa_E T_tr. For the metric
-alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega_n^2 and p + m = 2k r psi_r, p - m = 2k r (a/alpha) psi_t, k^2 = kappa_E/(2n), it is
a_t = alpha (p^2 - m^2)/(2r), i.e. in (x, tau) with b = a^2, c = alpha/a,
    R_M = (d_tau + x d_x) ln b - c (p^2 - m^2)/x = (d_tau + x d_x) ln b - c y sig / x = 0,   y = p - m, sig = p + m.
Its violation is the mode x^-(n-1)b of E1-E4 (brady_map.py, check 2b), which is beyond all orders in 1/n, so every
order of the series should satisfy it. ln b = O(1/n), so R_M = O(1/n) term by term and must fall like n^-(K+2) for a
series truncated at order K. The script rebuilds p, m, b, c from the series as formal_check.py does (30 digits,
numerical derivatives, no use of expand.py's algebra), fits the exponent of max |R_M| over n = 200..1600 and exits 1
unless it is below -(K + 2) + 0.3.

    python3 momentum_check.py logs/expand_K2_zero_css.pkl css
    python3 momentum_check.py logs/expand_K2_zero_fconst.pkl tauf
    python3 momentum_check.py logs/expand_K2_zero.pkl tau
    python3 momentum_check.py logs/expand_K2_zero_fconst.pkl tauf --mutate=drop   # Y_K, C_K dropped: must FAIL
"""
import pickle
import sys
import mpmath as mp
import numpy as np
import sympy as sp

args = [a for a in sys.argv[1:] if not a.startswith("--")]
mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
path, prof = args[0], args[1]
mp.mp.dps = 30
with open(path, "rb") as fh:
    E = pickle.load(fh)
K = E["K"]
z, eps, Bd, Fd, Ad, Cd, Lz, L1 = E["syms"]
tau, x, e = sp.symbols("tau x e", positive=True)
if prof == "css":
    beta_t, f_t = sp.Rational(13, 10), sp.Rational(9, 10)
elif prof == "tauf":
    beta_t, f_t = sp.Rational(17, 10) + sp.Rational(2, 5) * sp.sin(tau), sp.Rational(9, 10)
else:
    beta_t = sp.Rational(17, 10) + sp.Rational(2, 5) * sp.sin(tau)
    f_t = sp.Rational(4, 5) + sp.Rational(3, 10) * sp.cos(2 * tau)
sub = {Bd[j]: sp.diff(beta_t, tau, j) for j in range(len(Bd))}
sub.update({Fd[j]: sp.diff(f_t, tau, j) for j in range(len(Fd))})
for k in Ad:
    sub.update({a: 0 for a in Ad[k]})
    sub.update({a: 0 for a in Cd[k]})
zz = beta_t ** 2 * x ** 2 - 1
phys = lambda ex: sp.sympify(ex).subs(sub).subs({Lz: sp.log(z), L1: sp.log(z + 1)}).subs(z, zz)
Yser = [phys(E["Y"][j]) for j in range(K + 1)]
Cser = [phys(E["C"][j]) for j in range(K + 1)]
User = [phys(E["U"][j]) for j in range(K + 1)]
Sser = [phys(E["S"][j]) for j in range(1, K + 2)]
if mut == "drop":
    Yser[K] = 0
    Cser[K] = 0
w = sp.sqrt(zz)
y = sp.sqrt(2) * x / w * sum(e ** j * Yser[j] for j in range(K + 1))
c = w * sum(e ** j * Cser[j] for j in range(K + 1))
u = sum(e ** j * User[j] for j in range(K + 1))
s = sp.sqrt(2) * x ** 2 * sum(e ** (j + 1) * Sser[j] for j in range(K + 1))
F = {nm: sp.lambdify((x, tau, e), ex, "mpmath") for nm, ex in (("y", y), ("c", c), ("u", u), ("s", s))}


def lnb(xv, tv, ev):
    return mp.log(1 + F["u"](xv, tv, ev) * ev / (1 - ev))      # b = 1 + u/(n-1), n - 1 = (1 - eps)/eps


def RM(xv, tv, n):
    ev = mp.mpf(1) / n
    dl = xv * mp.diff(lambda xx: lnb(xx, tv, ev), xv) + mp.diff(lambda tt: lnb(xv, tt, ev), tv)
    return abs(dl - F["c"](xv, tv, ev) * F["y"](xv, tv, ev) * F["s"](xv, tv, ev) / xv)


pts = []
for tv in (mp.mpf("0.3"), mp.mpf("1.7")):
    bt = float(beta_t.subs(tau, tv)) if prof != "css" else float(beta_t)
    for zv in (0.5, 1.0, 3.0, 10.0):
        pts.append((mp.sqrt(1 + zv) / bt, tv))
print(f"{path}: K = {K}, profile {prof}" + (f", mutation {mut}" if mut else "") + "; max |R_M| over 8 points (z = 0.5..10):")
ns = [100, 200, 400, 800, 1600]
tab = []
for n in ns:
    v = max(float(RM(xv, tv, mp.mpf(n))) for xv, tv in pts)
    tab.append(v)
    print(f"   n = {n:5d}: |R_M| {v:.3e}   x n^{K + 2}: {v * n ** (K + 2):.4g}", flush=True)
sl = np.polyfit(np.log(ns[1:]), np.log(tab[1:]), 1)[0]
print(f"   fitted exponent (n = 200..1600): {sl:.3f}   (expected {-(K + 2)})")
ok = sl < -(K + 2) + 0.3
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
