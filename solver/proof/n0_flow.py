#!/usr/bin/env python3
"""The exact-flow form of B5(1): a bound on W = Y_out - Y_in through the linear flow of the inner system (proof/B3_scope.md 13, #364).

Double precision, NOT rigorous: numerical evidence, no bound on Theorem B(M) and no certificate. M is set by --M= (1, 3 or 5).

W = Y_out - Y_in in the state Y = (P, Phi, C) (theta slaved), with eps = 1/n, obeys exactly
    W' = F_eps(Y_in + W) - F_0(Y_in) = A(z) W + eps f(z) + N(z, W),
along the path of n0_inner.py (the ray arg z = pi/2 + kappa from |z| = z0 to |z| = u*, then the arc |z| = u* down to arg z = 0).
  A(z)    the Jacobian of the inner field F_0 at Y_in(z) (a VALUE: Y_in is computed, not enclosed); its Phi block holds the fast
          term 1/(2z^2)
  f(z)    the forcing of order 1/n, d/d(eps) of the exact field at Y_in. The sup mode uses B5(1)'s BOUNDS: R_Phi/|z| in the Phi
          rows, R_C in the C rows (sampled sup over |z| <= Z = u*/cos(kappa), as n0_held.sampled_forcing), and the theta column
          of the C row times x_theta = 2 T_F + delta_theta. The true mode uses the VALUES |f(z)| of n0_inner's Z1 equation
  data    at z0: the bounds delta_Phi |z0|, delta_C (n0_held.lead's max over harmonics), and the part of P that the Phi data
          integrate to, delta_Phi z0/2, as in B5(1) (delta_P = 0). The true mode uses |P1|, |Phi1|, |C1| of the start data
  N       the quadratic and higher rest, of size 1/n relative: one Newton-Kantorovich step (below)
The flow bound is  x(z) = |Phi(z, z0)| delta + int |Phi(z, s)| |f(s)| |ds|  (componentwise, Phi the fundamental matrix of
W' = A W): |n W(z)| <= x(z) when |f| and delta bound the true ones. It is computed by one backward sweep of the rows of
Psi(s) = Phi(z, s), dPsi/ds = -Psi A, from the end point z to z0, with the integrals as extra unknowns.
  f_flow   = sum over harmonics of x_Phi(u*)/u* over the same sum of n0_inner's actual |Z1_Phi|/u*, as n0_held.py f1 defines f
             (f1 = f_samp x 2.514 there: the certification slack is a separate factor, 12.6)
Newton-Kantorovich: with u_j(z) = n |W_j(z)|/m_j(z), weights m_P = m_C = 1, m_Phi = |z|, and u = sup u_j, the exact W obeys
  u <= eta + theta u^2/n,  eta = max_{j,z} x_j(z)/m_j(z),  theta = max_{i,z} int sum_l |Phi_il(z, s)| q_l(s) |ds| / m_i(z),
  q_l = (1/2) sum_{jk} |d2 G_l/dw_j dw_k| (the second derivative of the field in the weighted variables, at Y_in: a value, not
  a sup over the bootstrap ball), which closes (a solution with u <= 2 eta) for n >= 4 eta theta, ln n_close = ln(4 eta theta).
  The max over z is over the end points asked for (--ends); the eps-parts of the field (relative size 1/(n |z0|)) are dropped, as in L.

    python3 n0_flow.py run   --M=1 --ustar=0.0081[,..] [--ends=r:0.004,a:0.7,..] [--mode=sup|true|both] [--rtol=1e-8] [--csv=f.csv] [--out=f.json]
        --cert (M = 1): the certified forcing (91.6, 3.43, 4.15) and data (122.309, 3.2313, 6.4632) in place of the sampled ones, so that
        sum x_Phi/u* over the actual is comparable with the certified 486.2 = 80732.9/166.07
    python3 n0_flow.py merge --in=a.json,b.json --csv=data/n0_flow.csv   the CSV of the runs' JSON files (the rows' M from each record)
    python3 n0_flow.py threshold --M=3 --csv=data/n0_flow.csv --rows=r=levers_r.json,inv=levers_inv.json [--floor=64.97] [--out=data/n0_flow_threshold_M3.csv]
                                 (the files data/n0_flow_threshold_M3.csv and data/n0_flow_threshold_M5.csv are its output at M = 3 and 5)
    python3 n0_flow.py trial [--frac=0.1] [--out=f.json]    arb trial of validated_int's Lohner steps with the variational matrix (M = 1)
    python3 n0_flow.py check [--M=1]  (a) at u* = 0.0081: x >= the actual |Z1| at every end point, sum x_Phi <= certified 80732.9, and
                                          the tolerance halved moves f by < 1e-3 relative;
                                      (b) a constant-coefficient 3 x 3 system with expm's Phi: x and theta agree to 1e-6;
                                      (d) q bounds the quadratic remainder of F_0 at Y_in: |F_0(Y + W) - F_0(Y) - A W|_l <= 1.05 q_l hh^2 for random W
                                      with |W_j| = m_j hh;
                                      (c) Psi(0) Z1(z0) + int Psi f dz, without absolute values, reproduces the actual Z1 at every end point to 1e-5
    mutations (--mutate=NAME, must make `check` exit 1): fastsign (the sign of A's fast term), noforce (the Phi forcing dropped),
        transpose (Phi replaced by its transpose in x), qscale (q divided by 10)
"""
import csv
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate")
KNOWN_MUT = (None, "fastsign", "noforce", "transpose", "qscale")
if MUT not in KNOWN_MUT:
    print(f"unknown mutation {MUT}")
    sys.exit(2)
sys.argv = [a for a in sys.argv if not a.startswith("--mutate")]     # n0_inner and n0_held have their own mutations
import n0_inner as NI  # noqa: E402
import n0_held as NH  # noqa: E402
import b5_numeric as BN  # noqa: E402
import b5_system as BS  # noqa: E402

M = BN.M
NO, NE, NY = NI.NO, NI.NE, NI.NY
ODD, EVEN = BS.ODD, BS.EVEN
KAPPA, ALPHA = NI.KAPPA, NI.ALPHA
RTOL = float(OPTS.get("rtol", "1e-8"))
FRTOL = float(OPTS.get("frtol", "1e-11"))      # the forward integration of Y_in and Z1 (n0_inner's default 1e-11, atol 1e-13)
CERT_SUM = 80732.9                       # b5_jump_d0_1e7.json: the certified sum over the two harmonics of x_Phi at u* = 0.0081 (M = 1)
Z0 = {1: 2e-3, 3: 5e-4, 5: 3e-4}[M]        # n0_inner's z0 per M (n0_held.py f1)
Z0 = float(OPTS.get("z0", Z0))


# ----------------------------------------------------------------------------------------------------------------------
# the generic engine: the backward sweep of Psi(s) = Phi(z_end, s)
# ----------------------------------------------------------------------------------------------------------------------
class Legs:
    """a path in pieces: leg k covers tau in [bnd[k], bnd[k+1]]; zdz(tau) = (z, dz/dtau)"""

    def __init__(self, bnd, zdz):
        self.bnd, self.zdz = bnd, zdz


def sweep(path, tau_end, Afun, Ffun, delta, qfun=None, rtol=1e-8, atol=1e-13, transpose=False, Fcfun=None, datac=None):
    """x = |Psi(0)| delta + int |Psi| F |dz|, theta = int |Psi| q |dz| (componentwise, rows i), Psi(tau) = Phi(z(tau_end), z(tau))
    solving dPsi/dtau = -Psi A(tau) dz/dtau from Psi = I at tau_end; one backward integration over the legs. With Fcfun (the
    complex forcing) and datac it also gives the linear representation Psi(0) datac + int Psi Fc dz of the solution, without
    absolute values. Returns (x, th, |Psi(0)|, steps, xc)"""
    n = len(delta)
    nn = n * n

    def rhs(tau, y):
        Psi = (y[:nn] + 1j * y[nn:2 * nn]).reshape(n, n)
        _, dz = path.zdz(tau)
        d = -(Psi @ Afun(tau)) * dz
        ab = np.abs(Psi.T if transpose else Psi)
        mag = abs(dz)
        xc = -(Psi @ Fcfun(tau)) * dz if Fcfun else np.zeros(n, complex)
        out = np.concatenate([d.real.ravel(), d.imag.ravel(), -(ab @ Ffun(tau)) * mag,
                              -(ab @ qfun(tau)) * mag if qfun else np.zeros(n), xc.real, xc.imag])
        return out

    y = np.concatenate([np.eye(n).ravel(), np.zeros(nn + 4 * n)])
    nst = 0
    hi = tau_end
    for k in range(len(path.bnd) - 2, -1, -1):
        a, b = path.bnd[k], path.bnd[k + 1]
        if tau_end <= a:
            continue
        top = min(b, tau_end)
        y, _, ns = NI.dopri(rhs, top, a, y, rtol=rtol, atol=atol)
        nst += ns
    Psic = (y[:nn] + 1j * y[nn:2 * nn]).reshape(n, n)
    Psi0 = np.abs(Psic.T if transpose else Psic)
    x = Psi0 @ np.asarray(delta) + y[2 * nn:2 * nn + n]
    xc = None
    if Fcfun:
        xc = Psic @ np.asarray(datac) + y[2 * nn + 2 * n:2 * nn + 3 * n] + 1j * y[2 * nn + 3 * n:]
    return x, y[2 * nn + n:2 * nn + 2 * n], Psi0, nst, xc


# ----------------------------------------------------------------------------------------------------------------------
# the inner problem: the path, Y_in, the actual Z1, A, f, q
# ----------------------------------------------------------------------------------------------------------------------
class Inner:
    def __init__(self, ustar, z0):
        self.u, self.z0 = ustar, z0
        Ua = 1 / z0
        self.e = NI.cis(-ALPHA)
        self.T1 = Ua - 1 / ustar
        self.T2 = ALPHA
        self.Ua = Ua
        self.path = Legs([0.0, self.T1, self.T1 + self.T2], self.zdz)
        self.fwd()

    def zdz(self, tau):
        if tau <= self.T1:
            U = self.Ua - tau
            return 1 / (U * self.e), 1 / (U * U * self.e)
        s = tau - self.T1
        z = self.u * NI.cis(ALPHA - s)
        return z, -1j * z

    def fwd(self):
        """Y_in and the actual Z1 along the path (n0_inner.lateral's integration, with the steps kept)"""
        z0c = self.z0 * NI.cis(ALPHA)
        Y0 = NI.series_state(z0c)
        Z10 = [NI.PHI1[m] * z0c / 2 for m in ODD] + [NI.PHI1[m] * z0c for m in ODD] + [-NI.F2.get(k, 0) for k in EVEN]
        self.Y0, self.Z10 = Y0, Z10

        def mk(leg):
            def f(s, y):
                z, dz = self.zdz(s + (self.T1 if leg else 0.0))
                parts = NI.unpack(y, 2)
                r = NI.rates(z, *parts)
                return NI.pack([[dz * x for x in r[i]] for i in range(2)])
            return f
        y = NI.pack([Y0, Z10])
        self.steps = []
        self.nfwd = 0
        for leg, T in ((0, self.T1), (1, self.T2)):
            y, st, ns = NI.dopri(mk(leg), 0.0, T, y, rtol=FRTOL, atol=FRTOL * 1e-2, keep=True)
            self.steps.append(st)
            self.nfwd += ns
        self.yend = NI.unpack(y, 2)

    def state(self, tau):
        leg = 0 if tau <= self.T1 else 1
        s = tau - (self.T1 if leg else 0.0)
        s = min(max(s, self.steps[leg][0][0]), self.steps[leg][-1][0])
        return NI.unpack(NI.hermite(self.steps[leg], s), 2)

    def tau_of(self, spec):
        """'r:<|z|>' on the ray (z0 <= |z| <= u*), 'a:<theta>' on the arc (arg z = theta, 0 <= theta <= alpha), 'end'"""
        if spec == "end":
            return self.T1 + self.T2
        kind, v = spec.split(":")
        v = float(v)
        if kind == "r":
            return self.Ua - 1 / v
        return self.T1 + ALPHA - v

    # A(z), the data and the forcing
    def A(self, tau):
        z, _ = self.zdz(tau)
        Y = self.state(tau)[0]
        h = 1e-5
        Amat = np.zeros((NY, NY), complex)
        for j in range(NY):
            yp, ym = list(Y), list(Y)
            yp[j] += h
            ym[j] -= h
            Amat[:, j] = [(a - b) / (2 * h) for a, b in zip(NI.f0(z, yp), NI.f0(z, ym))]
        if MUT == "fastsign":
            for i in range(NO, 2 * NO):
                Amat[i, i] -= 1 / (z * z)
        return Amat

    def Bv(self, tau):
        """|d(C')/d(theta)|, the theta column of the C rows (NY x NE), by differences (C' is linear in theta)"""
        z, _ = self.zdz(tau)
        Y = self.state(tau)[0]
        P, Phi, C = NI.split(Y)
        base = NI.M0.f_0(z, P, Phi, C, {k: 0j for k in EVEN})
        B = np.zeros((NY, NE))
        for c, k in enumerate(EVEN):
            vt = {kk: (1.0 + 0j if kk == k else 0j) for kk in EVEN}
            dC = NI.M0.f_0(z, P, Phi, C, vt)[2]
            for r, kk in enumerate(EVEN):
                B[2 * NO + r, c] = abs(dC[kk] - base[2][kk])
        return B

    def ftrue_c(self, tau):
        """the complex f of the Z1 equation (the values, with their phases)"""
        z, _ = self.zdz(tau)
        Y = self.state(tau)[0]
        h = NI.H1
        fp, fm = NI.feps(z, Y, h), NI.feps(z, Y, -h)
        f = np.array([(a - b) / (2 * h) for a, b in zip(fp, fm)])
        if MUT == "noforce":
            f[NO:2 * NO] = 0.0
        return f

    def ftrue(self, tau):
        """the values |f| of the Z1 equation: d/d(eps) of the exact field at Y_in with theta slaved (n0_inner's central difference)"""
        z, _ = self.zdz(tau)
        Y = self.state(tau)[0]
        h = NI.H1
        fp, fm = NI.feps(z, Y, h), NI.feps(z, Y, -h)
        return np.array([abs((a - b) / (2 * h)) for a, b in zip(fp, fm)])

    def q(self, z, Y, hh=1e-3):
        """q_l = (1/2) sum_{jk} |d2 G_l / dw_j dw_k| in the weighted variables W_j = m_j w_j (m_Phi = |z|), G = (P', G0, C')"""
        m = [1.0] * NO + [abs(z)] * NO + [1.0] * NE
        f0v = np.array(NI.g0rows(z, Y))

        def at(dj, dk=None):
            y = list(Y)
            for j, sg in dj:
                y[j] += sg * hh * m[j]
            return np.array(NI.g0rows(z, y))
        fp = [at([(j, 1)]) for j in range(NY)]
        fm = [at([(j, -1)]) for j in range(NY)]
        q = np.zeros(NY)
        for j in range(NY):
            q += 0.5 * np.abs((fp[j] + fm[j] - 2 * f0v) / hh ** 2)
            for k in range(j + 1, NY):
                fpp, fpm = at([(j, 1), (k, 1)]), at([(j, 1), (k, -1)])
                fmp, fmm = at([(j, -1), (k, 1)]), at([(j, -1), (k, -1)])
                q += np.abs((fpp - fpm - fmp + fmm) / (4 * hh ** 2))
        return q / 10 if MUT == "qscale" else q

    def qtable(self, nr=90, na=45):
        taus = [self.Ua - 1 / (self.z0 * (self.u / self.z0) ** (i / (nr - 1))) for i in range(nr)]
        taus += [self.T1 + ALPHA * (i + 1) / na for i in range(na)]
        tab = [(t, self.q(self.zdz(t)[0], self.state(t)[0])) for t in taus]
        ts = np.array([t for t, _ in tab])
        qs = np.array([v for _, v in tab])
        return lambda tau: np.array([np.interp(tau, ts, qs[:, i]) for i in range(NY)])


def weights(z):
    return np.array([1.0] * NO + [abs(z)] * NO + [1.0] * NE)


def data_vectors(inn, lead, forcing):
    """(delta_sup, delta_true) at z0, and the sup forcing's constants"""
    z0 = inn.z0
    dp = lead["delta_Phi"] * z0 / 2
    ds = np.array([dp] * NO + [lead["delta_Phi"] * z0] * NO + [lead["delta_C"] + forcing["R_C"] * z0] * NE)
    dt = np.array([abs(c) for c in inn.Z10])
    return ds, dt


def run_row(ustar, lead, mode, ends, rtol, with_theta=True):
    t0 = time.time()
    Z = ustar / math.cos(KAPPA)
    forcing = NH.sampled_forcing(NI.INNER, BN.omega(), Z, KAPPA) if mode in ("sup", "both") else None
    if "cert" in OPTS:                                  # M = 1: B5(1)'s certified constants and data (b5_bounds_k0.3_Z0.0085.json,
        assert M == 1, "--cert is B5(1)'s M = 1 certificate"   # b5_jump_d0_1e7.json), the inputs of the certified 80732.9
        forcing = dict(R_phi=91.6, R_C=3.43, T_F=4.15)
        lead = dict(lead, delta_Phi=122.309, delta_C=3.2313, delta_vt=6.4632)
    inn = Inner(ustar, Z0)
    ds, dt = data_vectors(inn, lead, forcing or {"R_C": 0.0})
    xth = 2 * (forcing["T_F"] if forcing else 0) + lead["delta_vt"]
    cache = {}

    def Bv_cached(tau):
        return inn.Bv(tau)

    def F_sup(tau):
        z, _ = inn.zdz(tau)
        f = np.array([0.0] * NO + [forcing["R_phi"] / abs(z)] * NO + [forcing["R_C"]] * NE)
        if MUT == "noforce":
            f[NO:2 * NO] = 0.0
        return f + Bv_cached(tau).sum(axis=1) * xth

    def F_true(tau):
        f = inn.ftrue(tau)
        if MUT == "noforce":
            f[NO:2 * NO] = 0.0
        return f
    qf = inn.qtable() if with_theta else None
    rows = []
    for spec in ends:
        tau = inn.tau_of(spec)
        z, _ = inn.zdz(tau)
        Yk, Zk = inn.state(tau)
        act = np.array([abs(c) for c in Zk])
        rec = dict(M=M, ustar=ustar, Z=Z, frtol=FRTOL, end=spec, z=[z.real, z.imag], z0=inn.z0, rtol=rtol, actual=act.tolist())
        for md, F, dl in (("sup", F_sup, ds), ("true", F_true, dt)):
            if mode not in (md, "both"):
                continue
            x, th, Psi0, nst, xc = sweep(inn.path, tau, inn.A, F, dl, qf, rtol=rtol, transpose=(MUT == "transpose"),
                                         Fcfun=inn.ftrue_c if md == "true" else None, datac=np.array(inn.Z10))
            m = weights(z)
            rec[md] = dict(x=x.tolist(), x_data=(Psi0 @ dl).tolist(), x_dataPF=(Psi0[:, :2 * NO] @ np.asarray(dl)[:2 * NO]).tolist(), theta_vec=th.tolist(), eta=float(np.max(x / m)),
                           theta=float(np.max(th / m)) if with_theta else None, steps=nst,
                           dominates=bool(np.all(x >= act * (1 - 1e-6) - 1e-12)),
                           rep_err=(None if xc is None else float(np.max(np.abs(xc - np.array(Zk))) / np.max(act))),
                           min_slack=float(np.min(x / np.maximum(act, 1e-300))))
        rows.append(rec)
    sec = time.time() - t0
    return dict(M=M, ustar=ustar, Z=Z, z0=Z0, rtol=rtol, mode=mode, cert=("cert" in OPTS), forcing=forcing, xi_theta=xth, lead=dict(
        delta_Phi=lead["delta_Phi"], delta_C=lead["delta_C"], delta_vt=lead["delta_vt"]), fwd_steps=inn.nfwd,
        sec=round(sec, 1), ends=rows, Z1_end=[[c.real, c.imag] for c in inn.yend[1]])


def summarize(rec):
    """f_flow (sup, true) at the end point u*, the Newton-Kantorovich closing ln n over the end points asked for"""
    u = rec["ustar"]
    no = rec["M"] + 1                                     # harmonics per block: -M, -M + 2, .., M
    end = [r for r in rec["ends"] if r["end"] == "end"][0]
    act_phi = sum(end["actual"][no:2 * no]) / u
    out = dict(cert=rec.get("cert", False), M=rec["M"], ustar=u, Z=rec["Z"], actual_sum=act_phi, rtol=rec["rtol"], z0=rec["z0"], frtol=rec["ends"][0].get("frtol", 1e-11))
    for md in ("sup", "true"):
        if md not in end:
            continue
        xs = sum(end[md]["x"][no:2 * no]) / u
        eta = max(r[md]["eta"] for r in rec["ends"])
        th = max(r[md]["theta"] for r in rec["ends"] if r[md]["theta"] is not None) if end[md]["theta"] is not None else None
        out[md] = dict(x_sum=xs, f=xs / act_phi, eta=eta, theta=th, ln_n_close=(math.log(4 * eta * th) if th else None),
                       dominates_all=all(r[md]["dominates"] for r in rec["ends"]),
                       min_slack=min(r[md]["min_slack"] for r in rec["ends"]))
    return out


CSV_FIELDS = ["M", "ustar", "Z", "z0", "rtol", "frtol", "mode", "actual_sum", "x_sum", "f", "eta", "theta", "ln_n_close", "dominates_all",
              "min_slack", "ends"]


def write_csv(path, recs):
    old = []
    if os.path.exists(path):
        old = list(csv.DictReader(open(path)))
    new = []
    for rec in recs:
        s = summarize(rec)
        for md in ("sup", "true"):
            if md in s:
                new.append(dict(M=rec["M"], ustar=s["ustar"], Z=f"{s['Z']:.6g}", z0=s["z0"], rtol=s["rtol"], frtol=s["frtol"], mode=md + ("_cert" if s["cert"] else ""),
                                actual_sum=f"{s['actual_sum']:.6g}", x_sum=f"{s[md]['x_sum']:.6g}", f=f"{s[md]['f']:.6g}",
                                eta=f"{s[md]['eta']:.6g}", theta="" if s[md]["theta"] is None else f"{s[md]['theta']:.6g}",
                                ln_n_close="" if s[md]["ln_n_close"] is None else f"{s[md]['ln_n_close']:.4f}",
                                dominates_all=s[md]["dominates_all"], min_slack=f"{s[md]['min_slack']:.4g}",
                                ends=len(rec["ends"])))
    key = lambda r: (str(r["M"]), str(r["ustar"]), str(r["mode"]), str(r["rtol"]), str(r["frtol"]), str(r["z0"]))
    keep = {key(r): r for r in old}
    keep.update({key(r): r for r in new})
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
        w.writeheader()
        for r in keep.values():
            w.writerow(r)


# ----------------------------------------------------------------------------------------------------------------------
def check_const():
    """(b) a constant-coefficient system with a known Phi = expm(A (z - s)) through the same engine"""
    from scipy.linalg import expm
    A = np.array([[-1.0, 2.0, 0.3], [0.1, -0.5, 1.0], [0.8, 0.0, -2.0]], dtype=complex)
    Fv = np.array([1.0, 0.5, 2.0])
    qv = np.array([0.3, 0.0, 1.0])
    dl = np.array([1.0, 0.2, 0.0])
    T = 2.5
    path = Legs([0.0, T], lambda tau: (complex(tau), 1.0 + 0j))
    x, th, _, _, _ = sweep(path, T, lambda tau: A, lambda tau: Fv, dl, lambda tau: qv, rtol=1e-11,
                        transpose=(MUT == "transpose"))
    gx, gw = np.polynomial.legendre.leggauss(80)
    s = (gx + 1) * T / 2
    w = gw * T / 2
    xr = np.abs(expm(A * T)) @ dl
    tr = np.zeros(3)
    for si, wi in zip(s, w):
        E = np.abs(expm(A * (T - si)))
        xr = xr + wi * (E @ Fv)
        tr = tr + wi * (E @ qv)
    ex = float(np.max(np.abs(x - xr) / xr))
    et = float(np.max(np.abs(th - tr) / tr))
    return ex, et


def check_quad(u, hh=1e-3, nsamp=30):
    """(d) q_l bounds the quadratic remainder of F_0 at Y_in: random W with |W_j| = m_j hh (random phases) at three path points"""
    inn = Inner(u, Z0)
    rng = np.random.default_rng(364)
    worst = 0.0
    for spec in ("r:0.004", "a:0.8", "end"):
        tau = inn.tau_of(spec)
        z, _ = inn.zdz(tau)
        Y = inn.state(tau)[0]
        A = inn.A(tau)
        if MUT == "fastsign":                              # the same A as the run's, with its sign changed
            pass
        q = inn.q(z, Y)
        m = np.array([1.0] * NO + [abs(z)] * NO + [1.0] * NE)
        f0v = np.array(NI.f0(z, Y))
        for _ in range(nsamp):
            W = m * hh * np.exp(2j * np.pi * rng.random(NY))
            N = np.array(NI.f0(z, list(np.array(Y) + W))) - f0v - A @ W
            worst = max(worst, float(np.max(np.abs(N) / np.maximum(q * hh * hh, 1e-9))))   # rows with q hh^2 < 1e-9 (the linear P rows) are at rounding
    good = worst <= 1.05
    print(f"(d) q against the quadratic remainder of F_0 at 3 path points, 30 random W each: largest |N_l|/(q_l hh^2) {worst:.3f} (<= 1.05): {good}")
    return good


def cmd_check():
    ok = True
    ex, et = check_const()
    good = ex < 1e-6 and et < 1e-6
    print(f"(b) constant coefficients, 3 x 3, T = 2.5: x against expm's, relative {ex:.2e}; theta {et:.2e} (< 1e-6): {good}")
    ok &= good
    lead = NH.lead()
    u = 0.0081
    ends = ["r:0.004", "r:0.0065", "a:1.3", "a:0.9", "a:0.5", "a:0.2", "end"]
    rec = run_row(u, lead, "both", ends, RTOL)
    s = summarize(rec)
    for md in ("sup", "true"):
        r = s[md]
        print(f"(a) {md}: sum x_Phi/u* = {r['x_sum']:.5g}, actual {s['actual_sum']:.5g}, f = {r['f']:.4g}; dominates the actual at all "
              f"{len(ends)} end points: {r['dominates_all']} (min x/actual {r['min_slack']:.3g}); ln n_close = {r['ln_n_close']:.3f}")
        good = r["dominates_all"]
        ok &= good
    good = s["sup"]["x_sum"] * u <= CERT_SUM * u and s["sup"]["x_sum"] <= CERT_SUM
    print(f"(a) sup: sum x_Phi {s['sup']['x_sum']:.5g} <= the certified {CERT_SUM} of B5(1): {good}")
    ok &= good
    good = s["true"]["f"] >= 1 - 1e-6
    print(f"(a) true: f >= 1: {good}")
    ok &= good
    rep = max(r["true"]["rep_err"] for r in rec["ends"])
    good = rep < 1e-5
    print(f"(c) the linear representation Psi(0) Z1(z0) + int Psi f dz (no absolute values) against the actual Z1 at the {len(ends)} "
          f"end points, worst relative to max|Z1|: {rep:.2e} (< 1e-5): {good}")
    ok &= good
    ok &= check_quad(u)
    rec2 = run_row(u, lead, "sup", ["end"], RTOL / 2, with_theta=False)
    s2 = summarize(rec2)
    d = abs(s2["sup"]["f"] - s["sup"]["f"]) / s["sup"]["f"]
    good = d < 1e-3
    print(f"(a) tolerance halved ({RTOL:g} -> {RTOL / 2:g}): f {s['sup']['f']:.6g} -> {s2['sup']['f']:.6g}, relative {d:.1e} (< 1e-3): {good}")
    ok &= good
    return ok


def dref():
    """the cost of a larger delta_ref (B5(1)'s bound on the (H8) data) in the flow bound, at one row: x(delta_ref) <= x + (delta_ref/delta_Phi
    - 1) x_dataPF, the part of x_Phi that the P and Phi data at z0 give (the C data do not scale with delta_Phi; older files hold x_data, all
    the data, which makes ln c an upper bound). --json=a run's JSON (with x_data), --dref=held/dref_M3.json (B8's floor L_H8 per delta_ref), --levers=a n0_levers.py --terms JSON at f = 1 (the
    row's a1; or --lever=a1 directly), --floor=S|V. Prints max(lever + ln f + ln c, floor) per delta_ref"""
    rec = json.load(open(OPTS["json"]))[0]
    end = [e for e in rec["ends"] if e["end"] == "end"][0]["sup"]
    no = rec["M"] + 1
    x = sum(end["x"][no:2 * no])
    xd = sum(end["x_dataPF" if "x_dataPF" in end else "x_data"][no:2 * no])   # only the P and Phi data scale with delta_Phi
    f = x / rec["ustar"] / (sum([e for e in rec["ends"] if e["end"] == "end"][0]["actual"][no:2 * no]) / rec["ustar"])
    lead_phi = rec["lead"]["delta_Phi"]
    a1 = (float(OPTS["lever"]) if "lever" in OPTS else
          [t["a1"] for t in json.load(open(OPTS["levers"]))["terms"] if abs(t["ustar"] - rec["ustar"]) < 1e-9][0])
    print(f"u* = {rec['ustar']}: f = {f:.4g}, the P and Phi data part of sum x_Phi is {xd / x:.3f} of it; lever at f = 1: {a1}")
    for row in json.load(open(OPTS["dref"]))["rows"]:
        c = 1 + (row["dref"] / lead_phi - 1) * xd / x if row["dref"] > lead_phi else 1.0
        fl = row["L_" + OPTS.get("floor", "S")]
        tot = max(a1 + math.log(f) + math.log(c), fl)
        print(f"   delta_ref = {row['dref']:6g}: ln c <= {math.log(c):.3f}, lever + ln f + ln c = {a1 + math.log(f) + math.log(c):.2f}, "
              f"B8's floor {fl:.2f}: ln n0 = {tot:.2f}")
    return 0


def threshold():
    """ln n0(3) of lever (a) with the flow bound's f in place of f1 (proof/B3_scope.md 13): per row ln n0 = a1 + ln f, a1 the lever's value
    at f = 1 from `n0_levers.py levers --terms --f1=1 --out=` (--rows r=levers_r.json,inv=levers_inv.json), f the CSV's sup-mode f at the
    rows measured (--csv=), log-interpolated in u* between them (marked) and not extrapolated. Prints each reading's table and the best row
    over the measured rows and over all rows; --floor= is B8's floor (reading inv, delta_ref = 200), --out= the CSV written"""
    rows = {}
    for r in csv.DictReader(open(OPTS["csv"])):
        if int(r["M"]) == M and r["mode"] == OPTS.get("mode", "sup"):
            rows[float(r["ustar"])] = float(r["f"])
    us = sorted(rows)
    floor = float(OPTS["floor"]) if "floor" in OPTS else None
    out = []
    for spec in OPTS["rows"].split(","):
        name, path = spec.split("=")
        terms = json.load(open(os.path.expanduser(path)))["terms"]
        print(f"reading {name}: f at the measured u*: " + ", ".join(f"{u}: {rows[u]:.4g}" for u in us))
        print("   u*      ln n0 (f = 1)  f        ln f    ln n0 (f)   measured/interpolated")
        best = {}
        for t in terms:
            u, a1 = t["ustar"], t["a1"]
            if not (us[0] <= u <= us[-1]) or a1 == float("inf"):
                continue
            meas = any(abs(u - v) < 1e-9 for v in us)
            if meas:
                f = rows[min(us, key=lambda v: abs(v - u))]
            else:
                k = max(i for i, v in enumerate(us) if v < u)
                w = (math.log(u) - math.log(us[k])) / (math.log(us[k + 1]) - math.log(us[k]))
                f = math.exp((1 - w) * math.log(rows[us[k]]) + w * math.log(rows[us[k + 1]]))
            lv = a1 + math.log(f)
            print(f"   {u:<7} {a1:9.2f}    {f:8.4g} {math.log(f):6.2f}  {lv:9.2f}   {'measured' if meas else 'interpolated'}")
            out.append(dict(reading=name, ustar=u, ln_n0_f1=f"{a1:.4f}", f=f"{f:.5g}", ln_f=f"{math.log(f):.4f}", ln_n0=f"{lv:.4f}",
                            measured=meas))
            for tag, ok in (("all", True), ("measured", meas)):
                if ok and (tag not in best or lv < best[tag][0]):
                    best[tag] = (lv, u)
        for tag, (lv, u) in best.items():
            print(f"   best over the {tag} rows: ln n0 = {lv:.2f} at u* = {u}"
                  + (f"; with B8's floor {floor:g}: {max(lv, floor):.2f}" if floor is not None and name == "inv" else ""))
    if "out" in OPTS:
        with open(OPTS["out"], "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out[0]))
            w.writeheader()
            w.writerows(out)
    return 0


def trial():
    """One trial of what a certificate of Phi would have to do (item 4), M = 1 only (validated_int.py is the M = 1 system in A_certify's
    variables, xi = z^(1/2), path: ray arg xi = 3 pi/8 then arc): the Lohner steps of validated_int.Lohner with the 9 x 9 variational
    matrix d(state)/d(state at the start) carried as the C^1 columns, over the fraction --frac of the ray (default 0.1) from
    xi0 = --r0 (default 0.05) to xi1 = --r1 (default 0.09, u* = xi1^2 = 0.0081). Prints the time, the steps and the radii of the
    state and of the matrix (the growth of the wrapping), and the entry of largest modulus of the matrix"""
    import validated_int as VI
    from flint import acb_mat, arb, ctx
    r0, r1, frac = OPTS.get("r0", "0.05"), OPTS.get("r1", "0.09"), float(OPTS.get("frac", "0.1"))
    ctx.prec = VI.PREC
    s = VI.Sys(gravity=True)
    ctx.prec = 320
    Ahat, wfhat = arb(BN.A_STAR), arb(BN.WF_STAR)
    ctx.prec = VI.PREC
    t0 = time.time()
    lo, _ = VI.start_lohner_fk(s, Ahat, wfhat, Ahat, wfhat, r0)
    n = s.n
    Id = acb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])
    lo = VI.Lohner(s, lo.c, lo.Q, lo.q, lo.N, (Id, Id, acb_mat(n, n)))
    t1 = time.time()
    rmid = arb(r0) + (arb(r1) - arb(r0)) * arb(frac)

    def radii():
        X, V = lo.box(), lo.var_box()
        return (max(VI.rad_of(x) for x in X[:s.nd]), max(VI.rad_of(V[i, j]) for i in range(s.nd) for j in range(n)),
                max(abs(complex(V[i, j].mid())) for i in range(s.nd) for j in range(n)))
    rad0 = radii()
    t1 = time.time()
    steps = lo.run(VI.Leg("ray", r0, rmid), 1e-3, verbose=False)
    rad = radii()
    sec = time.time() - t1
    out = dict(r0=r0, r1=r1, frac=frac, rmid=float(rmid), steps=steps, sec_start=round(t1 - t0, 1), sec=round(sec, 1), prec=VI.PREC,
               state_rad_start=rad0[0], var_rad_start=rad0[1], state_rad=rad[0], var_rad=rad[1], var_max_mid=rad[2],
               per_step=sec / max(steps, 1))
    if "arc" in OPTS:                                    # the arc |xi| = r1 down to the real axis, after the whole ray
        assert frac == 1.0, "--arc follows the whole ray"
        t2 = time.time()
        st2 = lo.run(VI.Leg("arc", r0, r1), 1e-3, verbose=False)
        rad2 = radii()
        out.update(arc_steps=st2, arc_sec=round(time.time() - t2, 1), arc_state_rad=rad2[0], arc_var_rad=rad2[1], arc_var_max_mid=rad2[2])
    print(json.dumps(out, indent=1))
    if "out" in OPTS:
        json.dump(out, open(OPTS["out"], "w"), indent=1)
    return 0


def main():
    cmd = POS[0] if POS else "check"
    if cmd == "check":
        ok = cmd_check()
        print(f"checks: {'PASS' if ok else 'FAIL'}" + (f"   [MUTATION {MUT}]" if MUT else ""))
        if MUT:
            print(f"MUTATION {MUT}: a check must FAIL: {'caught' if not ok else 'NOT caught'}")
        return 0 if ok else 1
    if cmd == "run":
        lead = NH.lead()
        us = [float(v) for v in OPTS["ustar"].split(",")]
        ends = OPTS.get("ends", "").split(",") if OPTS.get("ends") else []
        ends = [e for e in ends if e] + ["end"]
        recs = []
        for u in us:
            rec = run_row(u, lead, OPTS.get("mode", "both"), ends, RTOL, with_theta="notheta" not in OPTS)
            recs.append(rec)
            s = summarize(rec)
            line = f"M = {M} u* = {u}: actual sum {s['actual_sum']:.5g}"
            for md in ("sup", "true"):
                if md in s:
                    r = s[md]
                    line += (f"; {md}: sum x_Phi {r['x_sum']:.5g}, f = {r['f']:.4g}, eta {r['eta']:.4g}, theta "
                             f"{r['theta'] if r['theta'] is None else format(r['theta'], '.4g')}, ln n_close "
                             f"{'-' if r['ln_n_close'] is None else format(r['ln_n_close'], '.3f')}, dominates {r['dominates_all']}")
            print(line + f"  [{rec['sec']} s]", flush=True)
            if "out" in OPTS:
                json.dump(recs, open(OPTS["out"], "w"), indent=1)
            if "csv" in OPTS:
                write_csv(OPTS["csv"], recs)
        return 0
    if cmd == "dref":
        return dref()
    if cmd == "threshold":
        return threshold()
    if cmd == "trial":                                   # arb: validated_int's Lohner steps with the variational matrix, M = 1
        return trial()
    if cmd == "merge":                                   # the JSON files of several runs into the CSV, one process writes it
        recs = []
        for f in OPTS["in"].split(","):
            recs += json.load(open(os.path.expanduser(f)))
        write_csv(OPTS["csv"], recs)
        return 0
    print(f"unknown command {cmd}")
    return 2


if __name__ == "__main__":
    sys.exit(main())
