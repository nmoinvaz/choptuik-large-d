#!/usr/bin/env python3
"""Finite-n check of the layer (layer.py) for a non-CSS front: the exact equations, tau-periodic, across beta x = 1.

css_bvp.py solves the exact CSS equations across the front. Here beta(tau) = beta0 + amp sin(tau) and f is constant,
and the solution is periodic in tau. In the comoving variable l = ln(beta(tau) x), with X = c/x, b = 1/h,
u = (n-1)(b-1), P = (y^2 + s^2)/2, s = p + m and g = 1 + beta'/beta, the exact equations (hp/src/model.rs) are
    g y_l - X s_l + y_tau = X (n-1) b s,     g s_l - X y_l + s_tau = X (u - 1) y,
    h_l = (n-1)(1 - h) - h P,                (ln c)_l = u,
with tau-derivatives at fixed l. Both characteristic speeds g -+ X are positive on the interval, so l is time-like
for the transport, and the stiff modes are those of css_bvp.py. Boundary conditions as there:
    at l_b (z_b = e^{2 l_b} - 1 = 0.6):  y, s, c from the outer series (expand_K2_zero_fconst.pkl through NNLO,
        or expand_K1_free.pkl through NLO; A_k = B_k = 0);
    at l_a (theta <= -7 at every tau):    h = (n-1)/(n-1+P), the slaved value.
tau on N_tau Fourier points (spectral derivative), l by the implicit-midpoint box scheme on an asinh mesh, Newton
with a banded LU. No large-n approximation. Shared with layer.py and css_bvp.py: only the field equations.

Prediction (notes/SUPERCRITICAL.md 3.3): at each tau the layer is the CSS layer with
kappa -> kt = f beta^2/(beta + beta'):
    y = n^{1/4} sqrt(kt) Y1(theta),  s = kt (C1 Y1 - sqrt2),  c = n^{-1/4} sqrt(f (beta+beta')) C1(theta)/beta,
    theta = sqrt(n) kt l,
and behind the front p, m freeze at fixed r, so (n-1)(b-1) -> (Y1(-inf)^2/2) kt(tau_f) sqrt(n), tau_f being the time
at which the front (theta_f = -1.002877) crossed that r. The control uses the instantaneous CSS kappa = f beta.

Criteria (posted on #359 before the run):
    C2  D_y = max over tau and |theta| < 5 of |y/y_layer - 1| falls with n (log-log slope < -0.15), < 0.06 at the
        largest n;
    C3  U6 = max over tau of |(n-1)(b-1)/(1.62686 kt(tau_f) sqrt n) - 1| at theta = -6 is < 0.05 at the largest n;
    X1  the control (kappa = f beta) fails C2 and C3.
Exit 0 only if C2, C3 pass and X1 holds. --planted (beta constant, NLO data) instead compares with css_bvp.py's log
(C0, 1e-3). --ref=<csv> compares D_y and U6 with an earlier run's CSV (C1, 1e-3).

    python3 layer_tau.py --csv=<dir>/layer_tau.csv
    python3 layer_tau.py --planted --bare-start           # C0: must reproduce logs/css_bvp_b1_f0.8.log
    python3 layer_tau.py --nlam=2400 --ref=<dir>/layer_tau.csv
    python3 layer_tau.py --ntau=45 --tau-every=3 --ns=100,400 --ref=<dir>/layer_tau.csv
    python3 layer_tau.py --mutate=static                  # tau-derivatives at fixed x dropped: must FAIL
--pertau prints D_y and U6 at each tau; --save=<npz> keeps the solutions (layer_tau_cmp.py). Other options: --amp,
--beta0, --f, --order (1 or 2), --ntau (odd), --nlam, --ns, --bare-start (css_bvp.py's start of the layer ODE),
--tau-every=k (report on every k-th tau point only: --ntau=45 --tau-every=3 uses the 15 points of the default).
"""
import csv
import pickle
import re
import sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_banded
from scipy.optimize import brentq

opt = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
mut = opt.get("mutate")
planted = "planted" in opt
amp = 0.0 if planted else float(opt.get("amp", 0.25))
beta0, f = float(opt.get("beta0", 1.0)), float(opt.get("f", 0.8))
order = int(opt.get("order", 1 if planted else 2))
NT = int(opt.get("ntau", 1 if planted else 15))
NL = int(opt.get("nlam", 1200))
ns = [int(v) for v in opt.get("ns", "100,400,1600,6400").split(",")]
zb = 0.6
R2 = np.sqrt(2.0)
assert NT % 2 == 1

tau = 2 * np.pi * np.arange(NT) / NT
tsel = np.arange(NT) % int(opt.get("tau-every", 1)) == 0      # the tau points the reported numbers use
bet = beta0 + amp * np.sin(tau)
betp = amp * np.cos(tau)
g = 1 + betp / bet
kt = f * bet ** 2 / (bet + betp)                      # the layer's kappa
kc = f * bet                                          # the control: CSS kappa at the instant
ct_kt = np.sqrt(f * (bet + betp)) / bet               # c = n^{-1/4} ct C1
ct_kc = np.sqrt(f / bet)
if mut == "static":
    g = np.ones(NT)
# spectral derivative on NT (odd) equispaced points
jj = np.arange(NT)
dif = jj[:, None] - jj[None, :]
with np.errstate(divide="ignore"):
    Dt = np.where(dif == 0, 0.0, 0.5 * (-1.0) ** dif / np.sin(np.pi * dif / NT))
if mut == "static":
    Dt = np.zeros((NT, NT))

# ---- outer series
pk = "logs/expand_K2_zero_fconst.pkl" if order == 2 else "logs/expand_K1_free.pkl"
with open(pk, "rb") as fh:
    E = pickle.load(fh)
z, eps, Bd, Fd, Ad, Cd, Lz, L1 = E["syms"]
ts = sp.Symbol("tau", real=True)
bt = beta0 + sp.nsimplify(amp) * sp.sin(ts)
sub = {Bd[j]: sp.diff(bt, ts, j) for j in range(len(Bd))}
sub.update({Fd[0]: sp.nsimplify(f)})
sub.update({Fd[j]: 0 for j in range(1, len(Fd))})
for k in Ad:
    sub.update({a: 0 for a in Ad[k]})
    sub.update({a: 0 for a in Cd[k]})
lam_ = lambda e: sp.lambdify((z, ts), sp.sympify(e).subs(sub).subs({Lz: sp.log(z), L1: sp.log(z + 1)}), "numpy")
Yh = [lam_(E["Y"][j]) for j in range(order + 1)]
Chh = [lam_(E["C"][j]) for j in range(order + 1)]
Sh = [lam_(E["S"][j]) for j in range(1, order + 2)]


def outer(n):
    e = 1.0 / n
    x = np.sqrt(1 + zb) / bet
    w = np.sqrt(zb)
    ev = lambda F, k: np.broadcast_to(F(zb, tau), tau.shape) * e ** k
    y = R2 * x / w * sum(ev(Yh[j], j) for j in range(order + 1))
    c = w * sum(ev(Chh[j], j) for j in range(order + 1))
    s = R2 * x ** 2 * sum(ev(Sh[j], j + 1) for j in range(order + 1))
    return y, s, c


# ---- universal layer (layer.py's ODE with its first integral)
th_hi = 60.0
lay = solve_ivp(lambda th, Z: [Z[1] * (Z[1] * Z[0] - R2), Z[1] * Z[0] ** 2 / 2], [th_hi, -30.0],
                [th_hi ** -0.5, np.sqrt(2 * th_hi)] if "bare-start" in opt else
                [th_hi ** -0.5 * (1 - 1 / (2 * th_hi ** 2)), np.sqrt(2 * th_hi) * (1 + 1 / (4 * th_hi ** 2))],
                method="LSODA", rtol=1e-12, atol=1e-30, dense_output=True)   # bare: css_bvp.py's start
Uinf = lay.y[0, -1] ** 2 / 2
TH_F = -1.002877


def layer_pred(l, n, kap, ct):
    th = np.sqrt(n) * kap * l
    Y1, C1 = lay.sol(np.clip(th, -30.0, th_hi).ravel())
    Y1, C1 = Y1.reshape(th.shape), C1.reshape(th.shape)
    return n ** 0.25 * np.sqrt(kap) * Y1, kap * (C1 * Y1 - R2), n ** -0.25 * ct * C1, th


# ---- the exact equations, vectorized over (nodes, tau)
def local(l, y, s, h, lc, Dy, Ds, n):
    X = np.exp(lc) * bet * np.exp(-l)
    b = 1 / h
    u = (n - 1) * (1 - h) / h
    A1 = X * (n - 1) * b * s - Dy
    A2 = X * (u - 1) * y - Ds
    det = g * g - X * X
    return [(g * A1 + X * A2) / det, (g * A2 + X * A1) / det, (n - 1) * (1 - h) - h * (y * y + s * s) / 2, u + 0 * y]


def F_and_J(l, Z, n):
    """F (N, 4, NT) and its Jacobian (N, 4NT, 4NT) at the points l (N,) for states Z (N, 4, NT)."""
    y, s, h, lc = (Z[:, q, :] for q in range(4))
    Dy, Ds = y @ Dt.T, s @ Dt.T
    L = l[:, None]
    F = np.stack(local(L, y, s, h, lc, Dy, Ds, n), axis=1)
    N = len(l)
    m = 4 * NT
    J = np.zeros((N, m, m))
    hs = 1e-30
    idx = np.arange(NT)
    for r in range(4):
        args = [v.astype(complex) for v in (y, s, h, lc)]
        args[r] = args[r] + 1j * hs
        d = local(L, *args, Dy, Ds, n)
        for q in range(4):
            J[:, q * NT + idx, r * NT + idx] = np.imag(d[q]) / hs
    X = np.exp(lc) * bet * np.exp(-L)
    det = g * g - X * X
    for q, (cy, cs) in ((0, (-g / det, -X / det)), (1, (-X / det, -g / det))):
        J[:, q * NT:(q + 1) * NT, 0:NT] += cy[:, :, None] * Dt[None, :, :]
        J[:, q * NT:(q + 1) * NT, NT:2 * NT] += cs[:, :, None] * Dt[None, :, :]
    return F, J


def solve(n, Z0, lm):
    N, m = len(lm), 4 * NT
    yb, sb, cb = outer(n)
    lo, up = NT + m - 1, 2 * m - 1 - NT
    dl = np.diff(lm)
    lmid = 0.5 * (lm[1:] + lm[:-1])
    rows_i = NT + np.arange(N - 1)[:, None, None] * m + np.arange(m)[None, :, None]
    cols_i = np.arange(N - 1)[:, None, None] * m + np.arange(m)[None, None, :]

    def resid(Z):
        Zm = 0.5 * (Z[1:] + Z[:-1])
        F, J = F_and_J(lmid, Zm, n)
        R_int = (Z[1:] - Z[:-1] - dl[:, None, None] * F).reshape(N - 1, m)
        y0, s0, h0 = Z[0, 0], Z[0, 1], Z[0, 2]
        P0 = (y0 * y0 + s0 * s0) / 2
        R_in = h0 - (n - 1) / (n - 1 + P0)
        R_out = np.concatenate([Z[-1, 0] - yb, Z[-1, 1] - sb, Z[-1, 3] - np.log(cb)])
        return np.concatenate([R_in, R_int.ravel(), R_out]), J, (y0, s0, P0)

    Z = Z0.copy()
    R, J, (y0, s0, P0) = resid(Z)
    for it in range(60):
        ab = np.zeros((lo + up + 1, N * m))

        def put(r, c, v):
            ab[up + r - c, c] = v

        jdx = np.arange(NT)
        put(jdx, 2 * NT + jdx, 1.0)
        put(jdx, jdx, (n - 1) * y0 / (n - 1 + P0) ** 2)
        put(jdx, NT + jdx, (n - 1) * s0 / (n - 1 + P0) ** 2)
        Bm = -0.5 * dl[:, None, None] * J
        eye = np.eye(m)[None]
        Rr, Cc = np.broadcast_to(rows_i, (N - 1, m, m)), np.broadcast_to(cols_i, (N - 1, m, m))
        put(Rr, Cc, Bm - eye)
        put(Rr, Cc + m, Bm + eye)
        base = NT + (N - 1) * m
        k = np.arange(3 * NT)
        cb_ = (N - 1) * m + np.where(k < 2 * NT, k, k + NT)
        put(base + k, cb_, 1.0)
        dZ = solve_banded((lo, up), ab, -R, overwrite_ab=True, check_finite=False).reshape(N, 4, NT)
        nr = np.max(np.abs(R))
        if nr < 1e-9 and np.max(np.abs(dZ)) < 1e-10:
            return Z, True, it, nr
        lam_s = 1.0
        for _ in range(12):
            Zt = Z + lam_s * dZ
            if np.all(Zt[:, 2] > 0):
                Rt, Jt, extra = resid(Zt)
                if np.all(np.isfinite(Rt)) and np.max(np.abs(Rt)) < max((1 - 0.1 * lam_s) * nr, 1e-11):
                    break
            lam_s /= 2
        else:
            return Z, False, it, nr
        Z, R, J, (y0, s0, P0) = Zt, Rt, Jt, extra
    return Z, False, 60, np.max(np.abs(R))


def mesh(n, kmin, kmid):
    la = -7.0 / (kmin * np.sqrt(n))
    lb = 0.5 * np.log(1 + zb)
    w = 1.0 / (kmid * np.sqrt(n))
    return w * np.sinh(np.linspace(np.arcsinh(la / w), np.arcsinh(lb / w), NL))


def tau_front(l6, j, n, kap_fun):
    """tau at which the front crossed the sphere through (l6, tau_j): ln r = l - ln beta - tau is constant."""
    btf = lambda t: beta0 + amp * np.sin(t)
    target = l6 - np.log(bet[j]) - tau[j]
    fn = lambda t: TH_F / (np.sqrt(n) * kap_fun(t)) - np.log(btf(t)) - t - target
    return brentq(fn, tau[j] - 1.0, tau[j] + 3.0)


kt_fun = lambda t: f * (beta0 + amp * np.sin(t)) ** 2 / (beta0 + amp * np.sin(t) + amp * np.cos(t))
kc_fun = lambda t: f * (beta0 + amp * np.sin(t))

print(f"layer_tau: beta = {beta0} + {amp} sin(tau), f = {f}, outer series order {order} ({pk}), N_tau = {NT}, "
      f"N_l = {NL}" + (f", mutation {mut}" if mut else "") + (", planted (CSS)" if planted else ""))
print(f"   kappa_tilde over tau: {kt.min():.4f}..{kt.max():.4f};  f beta: {kc.min():.4f}..{kc.max():.4f};  "
      f"Y1(-inf)^2/2 = {Uinf:.6f}")
rows = []
saved = dict(tau=tau, kt=kt, kc=kc, bet=bet, betp=betp)
for n in ns:
    lm = mesh(n, min(kt.min(), kc.min()), np.sqrt(kt.min() * kt.max()))
    kg, cg_ = (kc, ct_kc) if mut == "static" else (kt, ct_kt)
    yg, sg, cg, _ = layer_pred(lm[:, None], n, kg[None, :], cg_[None, :])
    hg = (n - 1) / (n - 1 + 0.5 * (yg ** 2 + sg ** 2))
    Z0 = np.stack([yg, sg, hg, np.log(cg)], axis=1)
    Z, conv, its, rmax = solve(n, Z0, lm)
    if not conv:
        print(f"n = {n}: Newton did not converge ({its} iterations, max|R| = {rmax:.2e})")
        rows.append(dict(n=n, conv=0))
        continue
    y, s, h, lc = Z[:, 0], Z[:, 1], Z[:, 2], Z[:, 3]
    out = dict(n=n, conv=1, its=its)
    for tag, kap, ct in (("kt", kt, ct_kt), ("kc", kc, ct_kc)):
        yl, sl, cl, th = layer_pred(lm[:, None], n, kap[None, :], ct[None, :])
        inl = (np.abs(th) < 5) & tsel[None, :]
        if "pertau" in opt and not planted:
            dj = [np.max(np.abs(y[:, j] / yl[:, j] - 1)[inl[:, j]]) for j in np.flatnonzero(tsel)]
            out[f"Dyj_{tag}"] = " ".join(f"{v:.4e}" for v in dj)
        if planted:          # css_bvp.py's sampling: 3000 uniform points from theta = -6 to l_b
            ll = np.linspace(lm[0] + 1.0 / (kap[0] * np.sqrt(n)), lm[-1], 3000)
            yy = CubicSpline(lm, y[:, 0])(ll)
            yl2, _, _, th2 = layer_pred(ll, n, kap[0], ct[0])
            out[f"Dy_{tag}"] = np.max(np.abs(yy / yl2 - 1)[np.abs(th2) < 5])
        else:
            out[f"Dy_{tag}"] = np.max(np.abs(y / yl - 1)[inl])
        out[f"Dc_{tag}"] = np.max(np.abs(np.exp(lc) / cl - 1)[inl])
        out[f"Ds_{tag}"] = np.max((np.abs(s - sl) / kap[None, :])[inl])
        u6, u6r = [], []
        kfun = kt_fun if tag == "kt" else kc_fun
        for j in np.flatnonzero(tsel):
            l6 = -6.0 / (np.sqrt(n) * kap[j])
            hj = CubicSpline(lm, h[:, j])(l6)
            uj = (n - 1) * (1 - hj) / hj
            u6.append(uj / (Uinf * kap[j] * np.sqrt(n)))
            u6r.append(uj / (Uinf * kfun(tau_front(l6, j, n, kfun)) * np.sqrt(n)) if amp else u6[-1])
        if "pertau" in opt and not planted:
            out[f"U6j_{tag}"] = " ".join(f"{v - 1:+.4e}" for v in u6r)
        out[f"U6plain_{tag}"] = np.max(np.abs(np.array(u6) - 1))
        out[f"U6_{tag}"] = np.max(np.abs(np.array(u6r) - 1))
        out[f"u6ratio_{tag}"] = float(np.array(u6)[0] * 1.0)
    # momentum-constraint residual R_M = g (ln b)_l + (ln b)_tau - X y s, relative to max|X y s|, for |theta| < 5
    lnb = -np.log(h)
    X = np.exp(lc) * bet[None, :] * np.exp(-lm)[:, None]
    RM = g[None, :] * np.gradient(lnb, lm, axis=0) + lnb @ Dt.T - X * y * s
    _, _, _, th = layer_pred(lm[:, None], n, kt[None, :], kt[None, :])
    inl = (np.abs(th) < 5) & tsel[None, :]
    out["RM_rel"] = np.max(np.abs(RM[inl])) / np.max(np.abs((X * y * s)[inl]))
    out["min_h"] = float(np.min(h))
    rows.append(out)
    saved.update({f"n{n}_lm": lm, f"n{n}_y": y, f"n{n}_s": s, f"n{n}_h": h, f"n{n}_lc": lc})
    print(f"n = {n:5d} ({its} Newton steps): layer with kt: D_y = {out['Dy_kt']:.3e}, D_c = {out['Dc_kt']:.3e}, "
          f"D_s = {out['Ds_kt']:.3e}, U6 = {out['U6_kt']:.3e} (at fixed tau {out['U6plain_kt']:.3e});  control f beta: "
          f"D_y = {out['Dy_kc']:.3e}, U6 = {out['U6_kc']:.3e};  momentum residual {out['RM_rel']:.2e}, "
          f"min 1/b {out['min_h']:.4f}", flush=True)
    if "pertau" in opt and not planted:
        print("           per tau (tau, kt, f beta, D_y with kt, D_y with f beta, U6 - 1 with kt, with f beta):")
        cols = zip(*(out[k].split() for k in ("Dyj_kt", "Dyj_kc", "U6j_kt", "U6j_kc")))
        for j, vals in zip(np.flatnonzero(tsel), cols):
            print(f"             {tau[j]:.4f} {kt[j]:.4f} {kc[j]:.4f} " + " ".join(vals))
    if planted:
        print(f"           (n-1)(b-1)/(kappa sqrt n) at theta = -6: {out['u6ratio_kt'] * Uinf:.4f}")

if "save" in opt:
    np.savez(opt["save"], **saved)
ok = all(r["conv"] for r in rows)
good = [r for r in rows if r["conv"]]
if "csv" in opt and good:
    keys = list(good[0].keys())
    with open(opt["csv"], "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, lineterminator="\n")
        w.writeheader()
        w.writerows(good)


def c2(tag):
    if len(good) < 3:
        return False, float("nan")
    sl = np.polyfit(np.log([r["n"] for r in good]), np.log([r[f"Dy_{tag}"] for r in good]), 1)[0]
    return bool(sl < -0.15 and good[-1][f"Dy_{tag}"] < 0.06), sl


if planted:
    text = open("logs/css_bvp_b1_f0.8.log").read()
    ref = {int(a): (float(b), float(c)) for a, b, c in
           re.findall(r"n =\s*(\d+):.*?max\|y/y_layer - 1\| = (\S+),.*?\(n-1\)\(b-1\)/\(kappa sqrt n\) = (\S+),", text)}
    for r in good:
        dy_ref, u_ref = ref[r["n"]]
        d1, d2 = abs(r["Dy_kt"] - dy_ref), abs(r["u6ratio_kt"] * Uinf - u_ref)
        print(f"C0 n = {r['n']}: D_y {r['Dy_kt']:.4e} vs css_bvp {dy_ref:.4e} (diff {d1:.1e});  u6 "
              f"{r['u6ratio_kt'] * Uinf:.4f} vs {u_ref:.4f} (diff {d2:.1e})")
        ok &= d1 < 1e-3 and d2 < 1e-3
elif "ref" in opt:
    with open(opt["ref"]) as fh:
        refrows = {int(r["n"]): r for r in csv.DictReader(fh)}
    for r in good:
        q = refrows[r["n"]]
        d1, d2 = abs(r["Dy_kt"] - float(q["Dy_kt"])), abs(r["U6_kt"] - float(q["U6_kt"]))
        print(f"C1 n = {r['n']}: change of D_y {d1:.1e}, of U6 {d2:.1e}")
        ok &= d1 < 1e-3 and d2 < 1e-3
else:
    p2, sl = c2("kt")
    p3 = bool(good and good[-1]["n"] == max(ns) and good[-1]["U6_kt"] < 0.05)
    q2, slc = c2("kc")
    q3 = bool(good and good[-1]["U6_kc"] < 0.05)
    print(f"C2 (layer with kt): D_y slope {sl:.3f}, D_y at n = {good[-1]['n'] if good else '-'}: "
          f"{good[-1]['Dy_kt'] if good else float('nan'):.3e} -> {'pass' if p2 else 'FAIL'}")
    print(f"C3 (frozen interior with kt): U6 at the largest n {good[-1]['U6_kt'] if good else float('nan'):.3e} -> "
          f"{'pass' if p3 else 'FAIL'}")
    print(f"X1 (control f beta): C2 {'passes' if q2 else 'fails'} (slope {slc:.3f}), C3 "
          f"{'passes' if q3 else 'fails'} -> {'as required' if not (q2 or q3) else 'CONTROL DOES NOT FIRE'}")
    ok &= p2 and p3 and not (q2 or q3)
print("PASS" if ok else "FAIL", f"(mutation: {mut})" if mut else "")
sys.exit(0 if ok else 1)
