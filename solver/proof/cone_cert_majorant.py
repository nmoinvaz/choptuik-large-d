#!/usr/bin/env python3
"""Profile majorant of the tangent cone map on the fixed ellipse E = E_eta_a (proof/EXISTENCE_CONE.md, B7 and B8).

The profile of f on the shell xi*Ebar is p_f(xi) = sup |f| there. A_p, multiplication by coefficient functions and the Volterra
solves act on profiles as in Lemma 19 (Hernanz): p_{A_p f}(xi) <= xi^-(p+1) int_0^xi t^p p_f dt, p_{fg} <= p_f p_g, and y = A_p[F + g y]
is bounded by the forward substitution below (Lemma 19(d)). Profiles are step functions on a grid of gauges (x_i, V_i), V_i the value
on (x_{i-1}, x_i]; Lemma 20 moves the grid with the inverse of d so that the transport T P is exact up to rounding.
Every evaluation is multiplied by 1 + 1e-9, which exceeds the rounding of its float64 sums, products and quotients.

From solver/proof:
  python3 cone_cert_majorant.py profiles --dir=WIN_DIR --out=PROF_DIR [--procs=P]   coefficient profiles of every window
  python3 cone_cert_majorant.py test --win=win_NN.pkl [--mutate=...]               majorant against samples of DN(x) v
  python3 cone_cert_majorant.py run --prof=PROF_DIR ...                             the flat majorant over the half period
Status words: the profile sup bounds use the enclosures of the verified pass (ball arithmetic) and the rounding factor above; the
elliptic coordinate of a shell is the maximum over 40000 boundary samples plus a margin of 1e-7 (numerical evidence at that step).
"""
import os
import pickle
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cone_cert_window as cw  # noqa: E402
from cone_cert_window import arg, fail  # noqa: E402

FAC = 1.0 + 1e-9
MUT = None


class Geo:
    """The ellipse E_eta_a with foci sa, sb and its shells xi*Ebar (dilations about s = 0)."""

    def __init__(self, sa, sb, eta_a, n, NT=6000, nphi=40000):
        self.sa, self.sb, self.eta_a, self.n = sa, sb, eta_a, n
        self.sc, self.h = 0.5 * (sa + sb), 0.5 * (sb - sa)
        ph = np.linspace(0.0, np.pi, nphi)
        s0 = self.sc + self.h * (np.cosh(eta_a) * np.cos(ph) + 1j * np.sinh(eta_a) * np.sin(ph))
        self.xt = np.linspace(0.0, 1.0, NT + 1)
        eta = np.zeros(NT + 1)
        for i, xi in enumerate(self.xt):
            t = (xi * s0 - self.sc) / self.h
            w = t + np.sqrt(t - 1) * np.sqrt(t + 1)
            eta[i] = np.log(np.maximum(np.abs(w), 1.0 / np.abs(w))).max()
        self.eta = np.maximum.accumulate(eta + 1e-7)
        self.eta[-1] = max(self.eta[-1], eta_a)
        self.smax = self.xt * np.abs(s0).max() * FAC
        self.g1 = 1.0 / (self.sc + self.h * np.cosh(eta_a))
        self.cosh = np.cosh(np.outer(self.eta, np.arange(n + 1)))

    def idx(self, x):
        """Index of the first table point at or above x (profiles are nondecreasing, so the table value bounds the cell)."""
        return np.minimum(np.searchsorted(self.xt, x * (1 - 1e-15), side="left"), len(self.xt) - 1)


def tf_profile(geo, tf):
    """Upper profile of a time function (series in tau on [0, wl] with remainders) on the table of gauges, float64."""
    n1 = geo.cosh.shape[1]
    ws = [float(w) for w in tf.wp()]
    out = np.zeros(len(geo.xt))
    for j, f in enumerate(tf.f):
        c = np.array([float(abs(x.mid()) + x.rad()) if x.rad() == x.rad() else np.inf for x in f.c[:n1]])
        out += ws[j] * (geo.cosh[:, :len(c)] @ c + float(f.r.upper()))
    out += float(tf.rt.upper())
    return out * FAC


def window_profiles(geo, win, ops=None):
    """Coefficient profiles of the candidate's cone functions on a window (all tau in [0, w])."""
    import cone_cert_series as cs
    from cone_cert_orbit import unpack
    from flint import arb, ctx
    ctx.prec = win["prec"]
    S = cw.Space(cw.frac(win["D"]), win["n"], cw.frac(geo.sa), cw.frac(geo.sb))
    ops = ops or cs.Ops(S)
    sw = {k: [unpack(v) for v in vals] for k, vals in win["sw"].items() if k != "time"}
    wl = arb(win["T"]) / 70
    enc, rep = cs.enclose(S, ops, wl, sw)
    t = enc["tfs"]
    one = 1
    one = 1

    def sprof(tf):
        """Profile of s * tf: the smaller of the coefficient bound of the product and smax(xi) times the profile of tf."""
        return np.minimum(tf_profile(geo, tf.times_s()), geo.smax * tf_profile(geo, tf) * FAC)

    P = {}
    for key in ("Psi", "chat", "kap", "chi", "beta", "Z", "Mh", "ichi", "betahat", "betap", "cp", "G", "qm"):
        P[key] = tf_profile(geo, t[key])
    P["Ps"] = P.pop("Psi")
    P["c"] = sprof(t["chat"])
    P["c1"] = np.minimum(tf_profile(geo, t["chat"].times_s() + one), 1.0 + P["c"]) * FAC
    P["skap"] = sprof(t["kap"])
    P["sPs"] = sprof(t["Psi"])
    P["sbeta"] = sprof(t["beta"])
    P["sZ"] = sprof(t["Z"])
    P["sMh"] = sprof(t["Mh"])
    P["wcs"] = sprof(t["W"] - t["chat"])
    P["rq"] = float(enc["rq"].norm().upper()) * FAC
    P["rW"] = float(enc["rW"].norm().upper()) * FAC
    return P


# ------------------------------------------------------------------------------------------------ scalar operators on profiles
def _w(x, p):
    xp = x ** (p + 1)
    return np.diff(np.r_[0.0, xp]), xp


def Aop(x, p, V):
    """p_{A_p f}(x_i) <= x_i^-(p+1) int_0^x_i t^p V dt for the step function V on the grid x (A_p, p > -1)."""
    w, xp = _w(x, p)
    return np.cumsum(w * V) / ((p + 1) * xp) * FAC


def Vol(x, p, F, g):
    """Forward substitution for y = A_p[F + g y] on the grid: S_i = (S_{i-1} + w_i F_i) / (1 - a_i), a_i = w_i g_i / ((p+1) x_i^(p+1))."""
    w, xp = _w(x, p)
    a = w * g / ((p + 1) * xp)
    if not np.all(a < 0.5):
        fail("volterra", f"a_i = {a.max():.3f} >= 1/2 at gauge {x[np.argmax(a)]:.4f}")
    lu = -np.log1p(-a)
    lU = np.cumsum(lu)
    b = w * F * np.exp(lu)
    S = np.exp(lU) * np.cumsum(b * np.exp(-lU))
    return S / ((p + 1) * xp) * FAC


def Bbar(geo, x, P, k, vq, vW, rec=None):
    """The positive operator of B7 on pairs of profiles given on the grid x; P holds the coefficient profiles at the grid.
    Mirrors Tangent.build: every sign is +, every A_p the scalar operator, every Volterra solve a forward substitution."""
    i = geo.idx(x)
    g = {key: (v[i] if isinstance(v, np.ndarray) else v) for key, v in P.items()}
    sm = geo.smax[i]
    h = k / 2 - 1
    dq, dW = vq, vW
    dPs = Aop(x, 1, dq)
    dch = Vol(x, 1, g["c1"] * dW + (4 / k) * g["sPs"] * dPs, g["skap"])
    dchi = g["chi"] * sm * Aop(x, 0, dW + 2 * dch) * FAC
    dbeta = Vol(x, k - 2, (k - 1) * dchi + k * g["sbeta"] * dch, k * g["c"])
    yy = g["Ps"] * dbeta + g["beta"] * dPs + g["sZ"] * dch
    dZ = Vol(x, h, (k / 2) * yy, (k / 2) * g["c"])
    f1 = 2 * g["Ps"] * g["beta"] * g["ichi"]
    f2 = g["Ps"] * g["Ps"] * g["ichi"]
    f3 = g["Ps"] * g["Ps"] * g["beta"] * g["ichi"] * g["ichi"]
    dF = f1 * dPs + f2 * dbeta + f3 * dchi
    dM = Vol(x, k, (2 / k) * dF + (k - 1) * g["sMh"] * dch, (k - 1) * g["c"])
    dchihat = Aop(x, 0, g["kap"] * dchi + g["chi"] * (dW + 2 * dch))
    dbetahat = Aop(x, k - 1, (k - 1) * dchihat + k * g["chat"] * dbeta + k * g["beta"] * dch)
    dbetap = (k - 1) * (dchihat + dbetahat) + k * g["chat"] * dbeta + k * g["beta"] * dch
    dcp = g["c1"] * (dW + dch) + g["wcs"] * dch + (4 / k) * g["sPs"] * dPs
    dG = yy + g["c1"] * dZ
    inner = (g["Ps"] * dbetap + g["betap"] * dPs + g["qm"] * dbetahat + g["betahat"] * (dq + 2 * dPs) + g["Z"] * dcp
             + g["cp"] * dZ + (k / 2) * (g["chat"] * dG + g["G"] * dch))
    dNq = (k / 2) * inner * FAC
    dNW = (2 * g["Ps"] * dZ + 2 * g["Z"] * dPs + k * (k - 1) * (g["Mh"] * dchi + g["chi"] * dM)) * FAC
    if rec is not None:
        rec.update(dPs=dPs, dch=dch, dchi=dchi, dbeta=dbeta, dZ=dZ, dM=dM, dchihat=dchihat, dbetahat=dbetahat, dbetap=dbetap,
                   dcp=dcp, dG=dG)
    return dNq, dNW


# ------------------------------------------------------------------------------------------------ test against samples of DN(x) v
def sample_profile(geo, c, gauges, nphi=400):
    """Sampled sup of |sum c_m T_m(t)| on the boundary of xi*Ebar (a lower estimate of the profile) for each xi in gauges."""
    ph = np.linspace(0.0, np.pi, nphi)
    s0 = geo.sc + geo.h * (np.cosh(geo.eta_a) * np.cos(ph) + 1j * np.sinh(geo.eta_a) * np.sin(ph))
    out = []
    for xi in gauges:
        t = (xi * s0 - geo.sc) / geo.h
        out.append(np.abs(np.polynomial.chebyshev.chebval(t, c)).max())
    return np.array(out)


def cmd_test(winf, opsf, nfam, mutate):
    global MUT
    import cone_cert_linear as cl
    ops = cl.load_ops(opsf)
    with open(winf, "rb") as f:
        win = pickle.load(f)
    m = int(ops["_nc"]) + 1
    k = float(ops["_k"])
    sa, sb = float(ops["_sc"]) - float(ops["_hw"]), float(ops["_sc"]) + float(ops["_hw"])
    geo = Geo(sa, sb, 0.22, win["n"])
    t0 = time.time()
    P = window_profiles(geo, win)
    print(f"coefficient profiles {time.time() - t0:.1f} s; at xi = 1: " + " ".join(f"{key} {v[-1]:.3g}" for key, v in P.items() if isinstance(v, np.ndarray)))
    if mutate == "div10":
        for key in ("Ps", "beta", "Z", "chi", "Mh"):
            P[key] = P[key] / 10
    T = cl.Tangent(k, m, float(ops["_sc"]), float(ops["_hw"]), 0.22)
    T.set_ops({a: b for a, b in ops.items() if not a.startswith("_")})
    Ff = cl.series_floats(win)
    B = T.build(cl.tau_values(Ff, 0.0))
    wt = np.r_[T.wt, T.wt]
    gauges = np.array([0.05, 0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9, 0.95, 1.0])
    ig = geo.idx(gauges)
    rng = np.random.default_rng(1)
    worst, tight = 0.0, 0.0
    for fam in range(nfam):
        dec = [0.0, 0.1, 0.2, 0.3][fam % 4]
        deg = [6, 20, 60, 90][(fam // 4) % 4]
        cq = np.zeros(m)
        cW = np.zeros(m)
        cq[:deg + 1] = rng.standard_normal(deg + 1) * np.exp(-dec * np.arange(deg + 1))
        cW[:deg + 1] = rng.standard_normal(deg + 1) * np.exp(-dec * np.arange(deg + 1))
        if fam % 8 == 7:
            cq[:], cW[:] = 0.0, 0.0
            cW[0] = 1.0
        pq = geo.cosh[:, :deg + 1] @ np.abs(cq[:deg + 1])
        pW = geo.cosh[:, :deg + 1] @ np.abs(cW[:deg + 1])
        d = np.r_[cq, cW] * wt
        out = (B @ d) / wt
        x = geo.xt[1:]
        Nq, NW = Bbar(geo, x, P, k, pq[1:], pW[1:])
        sq, sW = sample_profile(geo, out[:m], gauges), sample_profile(geo, out[m:], gauges)
        rq, rW = sq / Nq[ig - 1], sW / NW[ig - 1]
        worst = max(worst, rq.max(), rW.max())
        tight = max(tight, rq.max(), rW.max())
        print(f"  family {fam:2d} (degree {deg}, decay {dec}): max sampled/majorant q {rq.max():.3e} W {rW.max():.3e}; "
              f"input profile at 1: {pq[-1]:.3g} {pW[-1]:.3g}")
    print(f"largest ratio {worst:.3e} (must be < 1)")
    if worst >= 1:
        fail("majorant", f"a sampled profile of DN v exceeds the majorant (ratio {worst:.3e})")
    print("OK")


# ------------------------------------------------------------------------------------------------ the majorant step over time
def dmap(xs, h, g1):
    """d(xi) = max(xi, (1 - e^-h) g1 + e^-h xi) of Lemma 20 and the grid d^-1(xs) (points below d(0) have no preimage)."""
    a = (1.0 - np.exp(-h)) * g1
    keep = xs >= a
    xp = np.where(xs[keep] < g1, (xs[keep] - a) * np.exp(h), xs[keep])
    return keep, xp * (1 - 1e-15)


def step(geo, xs, Vq, VW, P, k, h, Rq, RW):
    """One step of Lemma 20 on the grid xs with values (Vq, VW): the grid moves to d^-1(xs) and (Q) is the least fixed point of
    Q = T V + h T[Bbar Q + R] found by iteration and then checked with a 1 + 1e-7 margin on every cell."""
    keep, xn = dmap(xs, h, geo.g1)
    Tq, TW = Vq[keep], VW[keep]
    xo = xs[keep]
    ish = np.minimum(np.searchsorted(xn, xo * (1 - 1e-15), side="left"), len(xn) - 1)
    Qq, QW = Tq.copy(), TW.copy()
    for it in range(40):
        Bq, BW = Bbar(geo, xn, P, k, Qq, QW)
        nq = Tq + h * (Bq[ish] + Rq)
        nW = TW + h * (BW[ish] + RW)
        nq, nW = np.maximum.accumulate(nq) * (1 + 1e-7), np.maximum.accumulate(nW) * (1 + 1e-7)
        done = np.all(nq <= Qq * (1 + 1e-6)) and np.all(nW <= QW * (1 + 1e-6))
        Qq, QW = np.maximum(Qq, nq), np.maximum(QW, nW)
        if done:
            break
    else:
        fail("step", f"the fixed point of Lemma 20 did not settle at h = {h:.3g}")
    Bq, BW = Bbar(geo, xn, P, k, Qq, QW)
    if not (np.all(Tq + h * (Bq[ish] + Rq) <= Qq) and np.all(TW + h * (BW[ish] + RW) <= QW)):
        fail("step", "Q does not dominate T P + h T[B Q + R]")
    return xn, Qq, QW


def run_windows(geo, wins, k, rho, hmax, nsub=None):
    """The majorant over the windows in order from the constant profile rho on every shell; returns the profile at gauge 1 after
    each window."""
    xs = geo.xt[1:].copy()
    Vq = np.full_like(xs, rho)
    VW = np.full_like(xs, rho)
    out = []
    for win in wins:
        P = window_profiles(geo, win)
        wl = float(win["T"]) / 70
        ns = max(1, int(np.ceil(wl / hmax)))
        h = wl / ns
        for _ in range(ns):
            xs, Vq, VW = step(geo, xs, Vq, VW, P, k, h, P["rq"], P["rW"])
        j = min(np.searchsorted(xs, 1.0 * (1 - 1e-15)), len(xs) - 1)
        out.append((float(Vq[j]), float(VW[j]), len(xs), float(xs[-1])))
        print(f"window {win['i']:2d}: profile at gauge 1  q {out[-1][0]:.4e}  W {out[-1][1]:.4e}  ({len(xs)} cells, steps {ns})", flush=True)
    return out


def cmd_run(winfs, opsf, rho, hmax):
    import cone_cert_linear as cl
    ops = cl.load_ops(opsf)
    k = float(ops["_k"])
    sa, sb = float(ops["_sc"]) - float(ops["_hw"]), float(ops["_sc"]) + float(ops["_hw"])
    wins = []
    for f in winfs:
        with open(f, "rb") as fh:
            wins.append(pickle.load(fh))
    geo = Geo(sa, sb, 0.22, wins[0]["n"])
    run_windows(geo, wins, k, rho, hmax)


def main():
    global MUT
    cmd = sys.argv[1]
    MUT = arg("mutate", None)
    if cmd == "test":
        cmd_test(arg("win", ""), arg("ops", ""), int(arg("nfam", "16")), MUT)
    elif cmd == "run":
        cmd_run(arg("wins", "").split(","), arg("ops", ""), float(arg("rho", "1e-5")), float(arg("hmax", "0.000236")))


if __name__ == "__main__":
    main()
