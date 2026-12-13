#!/usr/bin/env python3
"""Pseudo-arclength continuation in double-double, with the planted problems that test it (#1107 steps 2-3).

The driver follows a branch F(z, e) = 0 in (z, e) (Keller, in Applications of Bifurcation Theory, Academic Press
1977, 359): tangent t from the bordered system [F_z, F_e; t_prev] t = (0, 1) in double-double, predictor the
polynomial in s through the last four points, corrector on [F; t.(y - y_pred)] in two phases (Branch.corrector: chord
steps in the strong singular subspace of the Jacobian at the predictor, then full steps, refreshed when a step cuts
max|F| by less than 10x; the point of least max|F| is kept and accepted below facc). Each point records e, the
functional Delta, t_e (the e-component of the tangent) and the smallest singular value of F_z.

classify() reads the records near the end of the branch and decides between
  fold   : e(s) reverses; e* from a quartic e(s) through the points around the reversal; the exponent alpha of
           |Delta - Delta*| ~ |e* - e|^alpha from the points on the branch's first side
  pole   : |Delta| grows without bound; e* from a linear fit of 1/Delta against e; alpha from log|Delta| against
           log|e* - e| (alpha = -1 for a simple pole)
  other  : neither, alpha from a three-parameter fit of Delta = Delta* + C |e* - e|^alpha

Planted problems (same driver, same classify):
  bratu  u'' + lam exp(u) = 0 on [0, 1], u(0) = u(1) = 0, Chebyshev collocation (mpmath, 40 digits): fold at
         lam* = 3.513830719125161 (Bratu, Bull. Soc. Math. France 42 (1914) 113; from the closed form below), Delta =
         u(1/2) = 2 ln cosh(theta*/4) with (theta*/4) tanh(theta*/4) = 1
  pole   u'' + mu u = 1, same conditions: Delta = u(1/2) = (1 - 1/cos(sqrt(mu)/2))/mu has a simple pole at mu = pi^2,
         no fold (the control: classify must not report a fold)

    python3 negn_cont.py planted bratu|pole [--criteria bratu|pole] [--path arc|fix] [--out OUT.jsonl]
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import ddarr as Q  # noqa: E402
from negn_dd import DPS, Jac  # noqa: E402


def mpval(a, i=None):
    if i is None:
        return mp.mpf(float(a[0])) + mp.mpf(float(a[1]))
    return mp.mpf(float(a[0][i])) + mp.mpf(float(a[1][i]))


# ---- planted problems ------------------------------------------------------------------------------------------------
class Cheb:
    """Chebyshev collocation on [0, 1] with N + 1 points; unknowns u at the N - 1 interior points"""

    def __init__(self, N=24):
        self.Nc = N
        x = [(1 - mp.cos(mp.pi * j / N)) / 2 for j in range(N + 1)]
        self.x = x
        c = [2 if j in (0, N) else 1 for j in range(N + 1)]
        D = [[mp.mpf(0)] * (N + 1) for _ in range(N + 1)]
        for i in range(N + 1):
            for j in range(N + 1):
                if i != j:
                    D[i][j] = (c[i] / c[j]) * (-1) ** (i + j) / (x[i] - x[j])
            D[i][i] = -mp.fsum(D[i][j] for j in range(N + 1) if j != i)
        D = mp.matrix(D)
        self.D2 = D * D
        self.nz = N - 1
        self.delta_index = None
        # u(1/2) by barycentric interpolation (N even: 1/2 is the node j = N/2)
        self.mid = N // 2 - 1
        self.iD = self.mid  # the index negn_dd.newton reads Delta from

    def lap(self, u):
        N = self.Nc
        full = [mp.mpf(0)] + list(u) + [mp.mpf(0)]
        return [mp.fsum(self.D2[i, j] * full[j] for j in range(N + 1)) for i in range(1, N)]

    def delta(self, z):
        return mpval(z, self.mid)


class Bratu(Cheb):
    def residual(self, z, e, diag=False):
        u = [mpval(z, i) for i in range(self.nz)]
        lam = mpval(e)
        L = self.lap(u)
        F = Q.from_mp([L[i] + lam * mp.exp(u[i]) for i in range(self.nz)])
        return (F, {}) if diag else F

    @staticmethod
    def truth():
        t = mp.findroot(lambda s: s * mp.tanh(s) - 1, 1.2)
        th = 4 * t
        lam = th ** 2 / (2 * mp.cosh(th / 4) ** 2)
        return lam, 2 * mp.log(mp.cosh(th / 4))


class Pole(Cheb):
    def residual(self, z, e, diag=False):
        u = [mpval(z, i) for i in range(self.nz)]
        mu = mpval(e)
        L = self.lap(u)
        F = Q.from_mp([L[i] + mu * u[i] - 1 for i in range(self.nz)])
        return (F, {}) if diag else F

    @staticmethod
    def truth():
        return mp.pi ** 2, None


# ---- continuation ----------------------------------------------------------------------------------------------------
class Branch:
    def __init__(self, prob, jac, ES=1.0, tol=1e-28, log=print, reform=None, order=3, tau=1e-6, wtol=0.0, facc=None):
        self.prob, self.jac, self.ES, self.tol, self.log = prob, jac, ES, tol, log
        self.facc = 1e4 * tol if facc is None else facc  # a corrected point is accepted when max|F| <= facc
        self.last_J = None
        self.order = order
        self.tau, self.wtol = tau, wtol  # strong subspace s >= tau s_max; phase 2 when the weak residual is above wtol
        self.reform = reform  # optional hook: (z, e) -> new z or None, called before each step (negn_dd's kr switch)

    def full_jac(self, z, e):
        J = self.jac(z, e, with_e=True)
        J[0][:, -1] *= self.ES
        J[1][:, -1] *= self.ES
        return J

    @staticmethod
    def tangent(J, t_prev=None, sign=1.0):
        """unit tangent from the bordered system [F_z F_e; r] t = [0; 1] in double-double, r the previous tangent (or
        the e direction): an f64 null vector would carry eps s_max / s_min of the weak directions (6% at M 16)"""
        nz1 = J[0].shape[1]
        if t_prev is None:
            r = np.zeros(nz1)
            r[-1] = 1.0
        else:
            r = np.asarray(t_prev, float)
        B = (np.vstack([J[0], r[None, :]]), np.vstack([J[1], np.zeros((1, nz1))]))
        rhs = (np.zeros(nz1), np.zeros(nz1))
        rhs[0][-1] = 1.0
        tt = Q.solve(B, rhs)
        t = tt[0] + tt[1]
        t = t / np.linalg.norm(t)
        if t_prev is None and t[-1] * sign < 0:
            t = -t
        sz = np.linalg.svd(J[0][:, :-1], compute_uv=False)
        return t, float(sz[-1]), float(sz[-2]) if len(sz) > 1 else 0.0

    def resid(self, y):
        z = (y[0][:-1], y[1][:-1])
        e = Q.scale((y[0][-1], y[1][-1]), self.ES)
        return self.prob.residual(z, (np.asarray(e[0]), np.asarray(e[1])), diag=True)

    def corrector(self, y_pred, t, Jb, it_max=40):
        """from y_pred, solve [F(y); t.(y - y_pred)] = 0 in two phases (returns y, |F|, its, refreshed, ok, diag):
        1. chord steps restricted to the strong singular subspace of the bordered matrix Jb (s >= tau s_max; the step
           from Jb's f64 SVD, the residual in double-double): the weak directions (P1's high harmonics, singular values
           down to 1e-15 s_max at M 16) hold, because a full step would map the second-order error of the strong
           components into them with gain 1/s_weak;
        2. full Newton steps (double-double solve), first with Jb, then with a refreshed Jacobian.
        Phase 1 ends when a chord step cuts the strong residual by less than 2x, raises it, or leaves the residual's
        domain, and phase 2 then starts from its last point (as negn_dd.newton does) unless phase 1 ended within
        1e3 tol with no weak residual above wtol. A refreshed full step that cuts |F| by less than 10x ends phase 2 at
        its floor (AGENTS.md), and so does any such step within 1e3 tol (at a floor above tol, refreshes would only
        shrink ds through the step control). The point returned is the one of
        least max|F| that either phase reached, and it is accepted only when that is at most facc."""
        y = y_pred
        try:
            U, S, Vt = np.linalg.svd(Jb[0])
        except np.linalg.LinAlgError:
            return y, np.inf, 0, 0, False, {}
        strong = S >= self.tau * S[0]
        Us, Ss, Vs = U[:, strong], S[strong], Vt[strong].T
        Uw = U[:, ~strong]

        def G_of(yy):
            F, dg = self.resid(yy)
            dt = Q.tsum(Q.mul((t, np.zeros_like(t)), Q.sub(yy, y_pred)))
            g = np.concatenate([F[0] + F[1], [float(dt[0]) + float(dt[1])]])
            return F, dg, g
        try:
            with np.errstate(over="ignore", invalid="ignore"):
                F, dg, g = G_of(y)
        except (ValueError, FloatingPointError, ZeroDivisionError):
            return y, np.inf, 0, 0, False, {}
        if not np.all(np.isfinite(g)):
            return y, np.inf, 0, 0, False, dg
        rs = float(np.max(np.abs(Us.T @ g)))
        its = 0
        for it in range(it_max):
            if rs < self.tol:
                break
            dy = -(Vs @ ((Us.T @ g) / Ss))
            y1 = Q.add(y, (dy, np.zeros_like(dy)))
            try:
                with np.errstate(over="ignore", invalid="ignore"):
                    F1, dg1, g1 = G_of(y1)
            except (ValueError, FloatingPointError, ZeroDivisionError):
                break
            its = it + 1
            if not np.all(np.isfinite(g1)):
                break
            rs1 = float(np.max(np.abs(Us.T @ g1)))
            if rs1 > rs:  # the chord no longer contracts: the full steps take over
                break
            fall = rs / max(rs1, 1e-300)
            y, F, dg, g, rs = y1, F1, dg1, g1, rs1
            if fall < 2:
                break
        rw = float(np.max(np.abs(Uw.T @ g))) if Uw.shape[1] else 0.0
        dg = dict(dg, Fs=rs, Fw=rw)
        refreshed = 0
        self.last_J = None
        nF = float(np.max(np.abs(F[0] + F[1])))
        best = (nF, y, dict(dg, F_full=nF))
        if rw > self.wtol or rs >= 1e3 * self.tol:  # phase 2: full steps, first with Jb, refreshed at a cut < 10x
            Jb2 = Jb
            fresh = True
            rose = False
            for k in range(12):
                try:
                    if Jb2 is None:
                        Jf = self.full_jac((y[0][:-1], y[1][:-1]), self.e_of(y))
                        self.last_J = Jf
                        Jb2 = self.border(Jf, t)
                        refreshed += 1
                        fresh = True
                    G = (np.concatenate([F[0], [0.0]]), np.concatenate([F[1], [0.0]]))
                    dt = Q.tsum(Q.mul((t, np.zeros_like(t)), Q.sub(y, y_pred)))
                    G[0][-1], G[1][-1] = dt
                    y1 = Q.add(y, Q.solve(Jb2, Q.neg(G)))
                    with np.errstate(over="ignore", invalid="ignore"):
                        F1, dg1 = self.resid(y1)
                except (ValueError, FloatingPointError, ZeroDivisionError):
                    break
                nF1 = float(np.max(np.abs(F1[0] + F1[1])))
                if not np.isfinite(nF1):
                    break
                fall = nF / max(nF1, 1e-300)
                if nF1 < nF or (fresh and not rose):  # a fresh full step may rise once (weak nonlinearity)
                    rose = rose or nF1 >= nF
                    y, F, dg, nF = y1, F1, dict(dg1, Fs=rs, Fw=rw), nF1
                    if nF < best[0]:
                        best = (nF, y, dict(dg, F_full=nF))
                if nF < self.tol:
                    break
                if fall < 10:
                    if (fresh and refreshed >= 2) or nF <= 1e3 * self.tol:  # the floor: no refresh
                        break
                    Jb2 = None  # refresh
                    continue
                fresh = False
        nF, y, dg = best
        return y, nF, its, refreshed, nF <= self.facc, dg

    @staticmethod
    def predict(hist, t, ds, order=3):
        """y at s_n + ds: the polynomial in s through the last order + 1 converged points (Lagrange, on differences from
        the last point), or y_n + ds t when there is only one"""
        s_n, y_n = hist[-1]
        if len(hist) < 2 or order < 1:
            return Q.add(y_n, Q.scale((t, np.zeros_like(t)), ds))
        pts = hist[-(order + 1):]
        ss = np.array([p[0] for p in pts])
        sx = s_n + ds
        dsum = np.zeros_like(y_n[0])
        for i, (si, yi) in enumerate(pts):
            L = np.prod([(sx - sj) / (si - sj) for j, sj in enumerate(ss) if j != i])
            d = Q.sub(yi, y_n)
            dsum = dsum + L * (d[0] + d[1])
        return Q.add(y_n, (dsum, np.zeros_like(dsum)))

    def e_of(self, y):
        e = Q.scale((y[0][-1], y[1][-1]), self.ES)
        return (np.asarray(e[0]), np.asarray(e[1]))

    @staticmethod
    def border(J, t):
        return (np.vstack([J[0], t[None, :]]), np.vstack([J[1], np.zeros((1, len(t)))]))

    def run(self, z0, e0, ds, steps, sign=1.0, ds_min=1e-6, ds_max=None, e_stop=None, out=None, stop_after_fold=6,
            delta_stop=None, zoom=8):
        prob = self.prob
        y = (np.concatenate([z0[0], [float(e0[0]) / self.ES]]), np.concatenate([z0[1], [float(e0[1]) / self.ES]]))
        if abs(self.ES - 1.0) > 0:  # e/ES in dd
            ee = Q.div((np.asarray(e0[0]), np.asarray(e0[1])), Q.dd(self.ES))
            y[0][-1], y[1][-1] = ee
        recs, pts = [], []
        hist = []  # (s, y) of the converged points since the last reformulation
        t_prev = None
        s = 0.0
        level = 0
        Jf = self.full_jac((y[0][:-1], y[1][:-1]), self.e_of(y))
        for step in range(steps):
            t, smin_z, s2 = self.tangent(Jf, t_prev, sign)
            ez = self.e_of(y)
            z = (y[0][:-1], y[1][:-1])
            F, dg = self.resid(y)
            rec = dict(step=step, s=s, zoom=level, e=mp.nstr(mpval(ez), 25), e_f=float(ez[0]),
                       Delta=mp.nstr(prob.delta(z), 25), Delta_f=float(prob.delta(z)), t_e=float(t[-1]), smin_z=smin_z,
                       F=float(np.max(np.abs(F[0]))), ds=ds, kr=getattr(prob, "kr", None),
                       **getattr(self, "last_corr", {}), **{k: v for k, v in dg.items()},
                       **(prob.summary(z) if hasattr(prob, "summary") else {}))
            # a turning point: e reverses (the sign of t_e alone can flip from the O(ds) offset of the Jacobian it uses)
            lv = [float(mp.mpf(r["e"])) for r in recs if r["zoom"] == level] + [float(ez[0]) + float(ez[1])]
            fold = len(lv) >= 3 and (lv[-1] - lv[-2]) * (lv[-2] - lv[-3]) < 0
            if fold:
                rec["fold_passed"] = True
            recs.append(rec)
            self.log(json.dumps(rec))
            if out:
                out(rec, z, ez)
            pts.append((y, t, Jf, ds, s, getattr(prob, "kr", None)))
            if hist and hist[-1][0] == s:  # the point a zoom restarted from
                hist[-1] = (s, y)
            else:
                hist.append((s, y))
            if fold and zoom and level == 0 and len(pts) >= 3:
                # resolve the fold: restart two points before it with ds / zoom
                y, t_prev, Jf, ds0, s, kr = pts[-3]
                if kr is not None:
                    prob.kr = kr
                ds = ds_max = ds0 / zoom
                level = 1
                hist = [h for h in hist if h[0] <= s]
                self.log("zoom: restart at step %d (s %.6g) with ds %.3g" % (step - 2, s, ds))
                continue
            here = [r for r in recs if r["zoom"] == level]
            fi = [k for k, r in enumerate(here) if r.get("fold_passed")]
            if fi and len(here) - 1 - fi[0] >= stop_after_fold:
                self.log("stop: %d points past the fold" % stop_after_fold)
                break
            if e_stop is not None and ((sign > 0 and float(ez[0]) > e_stop) or (sign < 0 and float(ez[0]) < e_stop)):
                self.log("stop: e passed %g" % e_stop)
                break
            if delta_stop is not None and abs(float(prob.delta(z))) > delta_stop:
                self.log("stop: |Delta| above %g" % delta_stop)
                break
            # the kr switch (negn_dd at e < 0): reformulate at the converged point, then refresh the Jacobian
            if self.reform is not None:
                y_new = self.reform(y, t, ds)
                if y_new is not None:
                    y = y_new
                    Jf = self.full_jac((y[0][:-1], y[1][:-1]), self.e_of(y))
                    t, smin_z, s2 = self.tangent(Jf, t, np.sign(t[-1]))
                    hist = [(s, y)]
            t_prev = t
            while True:
                y_pred = self.predict(hist, t, ds, self.order)
                # one fresh Jacobian per attempt, at the predictor: the corrector's chord matrix, and the next tangent's
                try:
                    with np.errstate(over="ignore", invalid="ignore"):
                        Jp = self.full_jac((y_pred[0][:-1], y_pred[1][:-1]), self.e_of(y_pred))
                    ok_j = bool(np.all(np.isfinite(Jp[0])))
                except (ValueError, FloatingPointError, ZeroDivisionError):
                    ok_j = False
                if ok_j:
                    Jb = self.border(Jp, t)
                    y1, nF, its, refr, ok, dg = self.corrector(y_pred, t, Jb)
                else:
                    nF, its, ok = np.inf, 0, False
                if ok:
                    break
                self.log(json.dumps(dict(step=step, retry=True, ds=ds, F=nF, its=its)))
                ds /= 2
                if ds < ds_min:
                    self.log("stop: ds below %g" % ds_min)
                    return recs
            y = y1
            s += ds
            self.last_corr = dict(its=its, refr=refr, **{k: dg[k] for k in ("Fs", "Fw", "F_full") if k in dg})
            Jf = self.last_J if self.last_J is not None else Jp  # the newest Jacobian, O(ds) from y
            if its <= 15 and refr <= 1:  # one refresh is the usual cost of the weak directions
                ds *= 1.5
            elif its > 30 or refr >= 2:
                ds *= 0.7
            if ds_max:
                ds = min(ds, ds_max)
        return recs


# ---- classification --------------------------------------------------------------------------------------------------
def classify(recs, tail=8):
    """decide fold / pole / other from the records of one branch (see the module docstring); with a zoomed fold, from
    the finest level's records"""
    lev = max(r.get("zoom", 0) for r in recs)
    recs = [r for r in recs if r.get("zoom", 0) == lev]
    e = np.array([float(mp.mpf(r["e"])) for r in recs])
    D = np.array([float(mp.mpf(r["Delta"])) for r in recs])
    s = np.array([r.get("s", np.nan) for r in recs])
    out = dict(n=len(recs))
    ch = [i for i in range(1, len(e) - 1) if (e[i] - e[i - 1]) * (e[i + 1] - e[i]) < 0]
    if ch:
        i = ch[0]
        sel = slice(max(0, i - 4), min(len(e), i + 4))
        deg = min(4, len(e[sel]) - 2)
        # e(s) and Delta(s) are analytic through a fold: e* is the extremum of a degree-4 fit about the sign change
        s0 = s[i]
        cs = np.polyfit(s[sel] - s0, e[sel], deg)
        dcs = np.polyder(cs)
        rts = [r.real for r in np.roots(dcs) if abs(r.imag) < 1e-12 and s[sel][0] - s0 <= r.real <= s[sel][-1] - s0]
        ss = min(rts, key=abs) if rts else -cs[-2] / (2 * cs[-3])
        es = float(np.polyval(cs, ss))
        cD = np.polyfit(s[sel] - s0, D[sel], deg)
        Ds = float(np.polyval(cD, ss))
        # exponent from the first side's points closest to the fold, excluding the 2 nearest (their |e* - e| is set by
        # the fit of e*)
        side = np.arange(0, i)
        side = side[np.abs(e[side] - es) > 0][-tail:]
        x = np.log(np.abs(es - e[side]))
        yv = np.log(np.abs(D[side] - Ds))
        alpha = float(np.polyfit(x, yv, 1)[0]) if len(side) >= 3 else None
        smin = np.array([r["smin_z"] for r in recs])
        out.update(kind="fold", e_star=es, Delta_star=Ds, alpha=alpha, smin_at_fold=float(np.min(smin[sel])),
                   smin_far=float(np.max(smin)))
        return out
    # no fold: a pole if |Delta| grows; 1/Delta is analytic through a pole, so e* is the root of a quadratic in e
    # fitted to 1/Delta on the last points (the root nearest the last e)
    sel = slice(max(0, len(e) - tail), len(e))
    if np.abs(D[-1]) > 10 * np.median(np.abs(D)):
        e0 = e[-1]
        c = np.polyfit(e[sel] - e0, 1.0 / D[sel], 2 if len(e[sel]) >= 6 else 1)
        rts = [r.real for r in np.roots(c) if abs(r.imag) <= 1e-9 * max(abs(r.real), 1e-300)]
        es = float(e0 + min(rts, key=abs)) if rts else float("nan")
        x = np.log(np.abs(es - e[sel]))
        alpha = float(np.polyfit(x, np.log(np.abs(D[sel])), 1)[0])
        out.update(kind="pole", e_star=es, alpha=alpha)
        return out
    out.update(kind="other", e_last=float(e[-1]), Delta_last=float(D[-1]))
    return out


def classify_fixed(fr, tr, e_turn=None):
    """the verdict of a fixed-e march (records fr) and of the arclength turn after it (records tr, empty when there was
    none): a fold when e reverses in tr (classify on tr alone); otherwise pole or other from the march's points before
    e_turn (the turn's start) followed by the turn's, so that classify sees the whole growth of |Delta|"""
    if tr:
        cl = classify(tr)
        if cl["kind"] == "fold":
            return cl
    if e_turn is not None and tr:
        sg = np.sign(fr[-1]["e"] - fr[0]["e"]) if len(fr) > 1 else 1.0
        fr = [r for r in fr if sg * (e_turn - r["e"]) > 0]
    rs = [dict(e=r["e"], Delta=r["Delta"]) for r in fr] + [dict(e=r["e"], Delta=r["Delta"]) for r in tr
                                                          if r.get("zoom", 0) == 0]
    return classify(rs)


def fixed_march(newton_fn, predict, pts, e_stop, log, de=1e-3, de_min=1e-6, de_max=5e-3, steps=60, facc=1e-16,
                ptol=1e-3, delta_stop=1e3, on_point=None, adjust=None):
    """natural-parameter march in e toward e_stop, Newton at fixed e (no arclength).

    pts: the points already on the branch, [(e, z)] in the order of the march (the last is the start).
    predict(pts, e_t) -> (z0, Delta_pred): Newton's start at e_t. newton_fn(z0, e_t) -> (z, max|F|, hist, Delta).
    A solve is accepted when max|F| <= facc and |Delta - Delta_pred| <= ptol (1 + |Delta|): a solve that lands on
    another branch or crosses a pole fails the second. Otherwise de halves. de grows 1.25x (to de_max) after an accepted
    solve with at most 3 full steps. Stops at e_stop, after `steps` points, when de falls below de_min (a fold or a
    singularity within reach) or when |Delta| exceeds delta_stop. adjust(e_t, e_cur) may move e_t (negn_dd: off a
    centre resonance). Returns (records, why)."""
    sgn = 1.0 if e_stop > pts[-1][0] else -1.0
    e_cur, step, recs = pts[-1][0], 0, []
    while True:
        if sgn * (e_stop - e_cur) <= 1e-15:
            why = "e_stop"
            break
        if step >= steps:
            why = "steps"
            break
        if de < de_min:
            why = "de_min"
            break
        e_t = e_cur + sgn * de
        if sgn * (e_t - e_stop) > 0:
            e_t = e_stop
        if adjust is not None:
            e_t = adjust(e_t, e_cur)
        z0, d_pred = predict(pts, e_t)
        try:
            z, nF, hist, dl = newton_fn(z0, e_t)
        except (ValueError, FloatingPointError, ZeroDivisionError) as ex:  # the start left the residual's domain
            log(json.dumps(dict(fix_fail=e_t, err=str(ex)[:120])))
            z, nF, hist, dl = None, np.inf, [], np.nan
        n2 = sum(1 for h in hist if h.get("phase") == 2)
        dl_f = float(dl)
        ok = bool(np.isfinite(nF) and nF <= facc and np.isfinite(dl_f) and
                  abs(dl_f - d_pred) <= ptol * (1 + abs(dl_f)))
        if not ok:
            log(json.dumps(dict(fix_retry=e_t, F=float(nF), de=de, its=n2, Delta=dl_f, Delta_pred=float(d_pred))))
            de /= 2
            continue
        step += 1
        pts.append((e_t, z))
        last = hist[-1] if hist else {}
        rec = dict(fix=step, e=e_t, Delta=mp.nstr(mp.mpf(dl), 22), Delta_f=dl_f, F=float(nF), its=n2, de=de,
                   pred_dDelta=float(d_pred - dl_f), s_low=last.get("s_low"),
                   **{k: last[k] for k in ("tail_c", "tail_h", "tail_r", "canc_c", "canc_h", "canc_r") if k in last})
        if on_point:
            rec.update(on_point(step, z, e_t) or {})
        recs.append(rec)
        log(json.dumps(rec))
        e_cur = e_t
        if abs(dl_f) > delta_stop:
            why = "delta_stop"
            break
        if n2 <= 3:
            de = min(de * 1.25, de_max)
    log(json.dumps(dict(fix_end=e_cur, de=de, steps=step, why=why)))
    return recs, why


def poly_predict(pts, e_t, deg):
    """the polynomial in e of degree deg through the last deg + 1 points' f64 values, at e_t"""
    use = pts[-(deg + 1):]
    es = np.array([p[0] for p in use])
    Z = np.array([p[1][0] + p[1][1] for p in use])
    if len(use) == 1:
        return Z[0]
    c0, sc = es.mean(), max(es.max() - es.min(), 1e-300)
    V = np.vander((es - c0) / sc, len(use))
    coef = np.linalg.solve(V, Z)
    return (np.vander(np.array([(e_t - c0) / sc]), len(use)) @ coef)[0]


def turn(br, pts, why, sgn, ES, back=6, z_start=None, **kw):
    """after fixed_march: arclength from the point `back` before its last (so that classify has points on the first
    side), with ds a quarter of the distance in e from there to the last point; z_start replaces that point's state
    (negn_march: the state with W). Returns Branch.run's records."""
    k = min(back, len(pts))
    e_b, z_b = pts[-k]
    if z_start is not None:
        z_b = z_start
    e_l = pts[-1][0]
    ds = max(abs(e_l - e_b), 1e-12) / ES / 4
    br.log(json.dumps(dict(turn_from=e_b, fixed_end=e_l, why=why, ds=ds)))
    return br.run(z_b, _dd_e(e_b), ds=ds, sign=sgn, **kw)


def _dd_e(e):
    a = Q.from_mp(mp.mpf(e))
    return (np.asarray(a[0], float), np.asarray(a[1], float))


def planted(which, out_path=None, N=24, path="arc"):
    """path arc: Branch from lam = 1 (as before); path fix: fixed_march from lam = 1, then turn (the e < 0 march's
    path, negn_march.py fix)"""
    prob = Bratu(N) if which == "bratu" else Pole(N)
    jac = Jac(prob, 1)
    fh = open(out_path, "a") if out_path else None

    def log(sx):
        print(sx, flush=True)
        if fh:
            fh.write(sx + "\n")
            fh.flush()
    lam0 = mp.mpf(1)
    z = Q.dd(np.zeros(prob.nz))
    e0 = Q.from_mp(lam0)
    e0 = (np.asarray(e0[0]), np.asarray(e0[1]))
    # converge at lam0 by Newton
    from negn_dd import newton as _  # noqa: F401
    for _it in range(8):
        F = prob.residual(z, e0)
        J = jac(z, e0)
        z = Q.add(z, Q.solve(J, Q.neg(F)))
    br = Branch(prob, jac, ES=1.0, tol=1e-24, log=log)  # the floor of the collocation residual is about 1e-27 |u|
    t0 = time.time()
    ds_max = 0.5 if which == "bratu" else 50.0
    if path == "arc":
        recs = br.run(z, e0, ds=0.3, steps=300, sign=1.0, ds_max=ds_max, delta_stop=1e6, stop_after_fold=6)
        cl = classify(recs)
    else:
        from negn_dd import newton

        def newton_fn(z0, e_t):
            z1, nF, hist = newton(prob, jac, z0, _dd_e(e_t), it_max=12, tol=1e-24, log=lambda _s: None)
            return z1, nF, hist, prob.delta(z1)

        def predict(p, e_t):
            zp = poly_predict(p, e_t, 3)
            return Q.dd(zp), zp[prob.mid]
        pts = [(1.0, z)]
        fr, why = fixed_march(newton_fn, predict, pts, 4.0 if which == "bratu" else 12.0, log, de=0.1, de_min=1e-6,
                              de_max=0.3, steps=200, facc=1e-20, delta_stop=1e3)
        tr, e_turn = [], None
        if why == "de_min":  # a fold or a singularity within reach: turn (at a pole the march ends at delta_stop)
            e_turn = pts[-min(6, len(pts))][0]
            tr = turn(br, pts, why, 1.0, 1.0, steps=300, ds_max=ds_max, delta_stop=1e6, stop_after_fold=6)
        cl = classify_fixed(fr, tr, e_turn)
        cl["why"] = why
    truth = prob.truth()
    cl["truth_e"] = float(truth[0])
    cl["truth_Delta"] = float(truth[1]) if truth[1] is not None else None
    cl["sec"] = round(time.time() - t0, 1)
    cl["path"] = path
    log(json.dumps(dict(classify=cl)))
    return cl


def criteria(which, cl):
    """bars 1 and 2 of the #1107 amendment"""
    if which == "bratu":
        return cl["kind"] == "fold" and abs(cl["e_star"] - float(Bratu.truth()[0])) < 1e-6 and \
            cl.get("alpha") is not None and abs(cl["alpha"] - 0.5) < 0.05
    return cl["kind"] == "pole" and abs(cl["e_star"] - float(mp.pi ** 2)) < 1e-6 and abs(cl["alpha"] + 1) < 0.1


def main():
    mp.mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["planted"])
    ap.add_argument("which", choices=["bratu", "pole"])
    ap.add_argument("--criteria", choices=["bratu", "pole"], default=None,
                    help="judge by the other problem's bar (the control: must FAIL)")
    ap.add_argument("--out", default=None)
    ap.add_argument("--N", type=int, default=24)
    ap.add_argument("--path", choices=["arc", "fix"], default="arc",
                    help="arc: arclength throughout; fix: fixed-e march, then arclength to turn (negn_march.py fix)")
    a = ap.parse_args()
    cl = planted(a.which, a.out, a.N, a.path)
    ok = criteria(a.criteria or a.which, cl)
    print("PASS" if ok else "FAIL", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
