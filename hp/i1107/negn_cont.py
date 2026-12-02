#!/usr/bin/env python3
"""Pseudo-arclength continuation in double-double, with the planted problems that test it (#1107 steps 2-3).

The driver follows a branch F(z, e) = 0 in (z, e) (Keller, in Applications of Bifurcation Theory, Academic Press
1977, 359): tangent t from the null vector of [F_z, F_e], predictor y + ds t, corrector Newton on [F; t.(y - y_pred)]
in double-double, with the Jacobian (central differences, negn_dd.Jac) reused as a chord until a step cuts max|F| by
less than 10x, then refreshed; a refreshed step that cuts by less than 10x ends the corrector at its floor. Each
point records e, the functional Delta, t_e (the e-component of the tangent) and the smallest singular value of F_z.

classify() reads the records near the end of the branch and decides between
  fold   : t_e changes sign; e* from a quadratic e(s) through the points around the sign change; the exponent alpha of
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

    python3 negn_cont.py planted bratu|pole [--criteria bratu|pole] [--out OUT.jsonl]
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
from negn_dd import Jac  # noqa: E402

mp.mp.dps = 40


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
    def __init__(self, prob, jac, ES=1.0, tol=1e-28, log=print, reform=None, order=3):
        self.prob, self.jac, self.ES, self.tol, self.log = prob, jac, ES, tol, log
        self.order = order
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

    def corrector(self, y_pred, t, Jb, it_max=16):
        """Newton/chord on [F(y); t.(y - y_pred)] from y_pred, with the bordered matrix Jb; returns (y, nF, its,
        refreshed, ok, diag). A step whose residual is not finite, or larger than the predictor's, fails the corrector
        (the caller halves ds); a chord step that cuts max|F| by less than 10x refreshes Jb, and a refreshed step that
        cuts by less than 10x ends it at its floor"""
        y = y_pred
        try:
            F, dg = self.resid(y)
        except (ValueError, FloatingPointError, ZeroDivisionError):
            return y, np.inf, 0, 0, False, {}
        nF = float(np.max(np.abs(F[0] + F[1])))
        nF0 = nF
        if not np.isfinite(nF):
            return y, nF, 0, 0, False, dg
        refreshed = 0
        for it in range(it_max):
            G = (np.concatenate([F[0], [0.0]]), np.concatenate([F[1], [0.0]]))
            dt = Q.tsum(Q.mul((t, np.zeros_like(t)), Q.sub(y, y_pred)))
            G[0][-1], G[1][-1] = dt
            try:
                dy = Q.solve(Jb, Q.neg(G))
                y1 = Q.add(y, dy)
                with np.errstate(over="ignore", invalid="ignore"):
                    F1, dg1 = self.resid(y1)
                nF1 = float(np.max(np.abs(F1[0] + F1[1])))
            except (ValueError, FloatingPointError, ZeroDivisionError):
                return y, nF, it, refreshed, False, dg
            if not np.isfinite(nF1) or nF1 > nF0:
                return y, nF1, it + 1, refreshed, False, dg
            fall = nF / max(nF1, 1e-300)
            y, F, nF, dg = y1, F1, nF1, dg1
            if nF < self.tol:
                return y, nF, it + 1, refreshed, True, dg
            if fall < 10:
                if refreshed >= 2:  # the floor of a refreshed step
                    return y, nF, it + 1, refreshed, nF < 1e3 * self.tol, dg
                try:
                    Jf = self.full_jac((y[0][:-1], y[1][:-1]), self.e_of(y))
                except (ValueError, FloatingPointError, ZeroDivisionError):
                    return y, nF, it + 1, refreshed, False, dg
                Jb = self.border(Jf, t)
                refreshed += 1
        return y, nF, it_max, refreshed, False, dg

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
                       **getattr(self, "last_corr", {}), **{k: v for k, v in dg.items()})
            fold = t_prev is not None and np.sign(t[-1]) != np.sign(t_prev[-1])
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
            Jb = self.border(Jf, t)
            while True:
                y_pred = self.predict(hist, t, ds, self.order)
                y1, nF, its, refr, ok, dg = self.corrector(y_pred, t, Jb)
                if ok:
                    break
                self.log(json.dumps(dict(step=step, retry=True, ds=ds, F=nF, its=its)))
                ds /= 2
                if ds < ds_min:
                    self.log("stop: ds below %g" % ds_min)
                    return recs
            y = y1
            s += ds
            self.last_corr = dict(its=its, refr=refr)
            Jf = self.full_jac((y[0][:-1], y[1][:-1]), self.e_of(y))
            if its <= 12 and refr == 0:  # chord steps cost one residual each, a refresh 2 nz + 2
                ds *= 1.5
            elif refr > 0:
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
    te = np.array([r["t_e"] for r in recs])
    s = np.array([r["s"] for r in recs])
    out = dict(n=len(recs))
    ch = [i for i in range(1, len(te)) if np.sign(te[i]) != np.sign(te[i - 1])]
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
    # no fold: a pole if |Delta| grows; fit 1/Delta linear in e on the last points
    sel = slice(max(0, len(e) - tail), len(e))
    if np.abs(D[-1]) > 10 * np.median(np.abs(D)):
        c = np.polyfit(e[sel], 1.0 / D[sel], 1)
        es = float(-c[1] / c[0])
        x = np.log(np.abs(es - e[sel]))
        alpha = float(np.polyfit(x, np.log(np.abs(D[sel])), 1)[0])
        out.update(kind="pole", e_star=es, alpha=alpha)
        return out
    out.update(kind="other", e_last=float(e[-1]), Delta_last=float(D[-1]))
    return out


def planted(which, out_path=None, N=24):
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
    recs = br.run(z, e0, ds=0.3, steps=300, sign=1.0, ds_max=0.5 if which == "bratu" else 50.0,
                  delta_stop=1e6, stop_after_fold=6)
    cl = classify(recs)
    truth = prob.truth()
    cl["truth_e"] = float(truth[0])
    cl["truth_Delta"] = float(truth[1]) if truth[1] is not None else None
    cl["sec"] = round(time.time() - t0, 1)
    log(json.dumps(dict(classify=cl)))
    return cl


def criteria(which, cl):
    """bars 1 and 2 of the #1107 amendment"""
    if which == "bratu":
        return cl["kind"] == "fold" and abs(cl["e_star"] - float(Bratu.truth()[0])) < 1e-6 and \
            cl.get("alpha") is not None and abs(cl["alpha"] - 0.5) < 0.05
    return cl["kind"] == "pole" and abs(cl["e_star"] - float(mp.pi ** 2)) < 1e-6 and abs(cl["alpha"] + 1) < 0.1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["planted"])
    ap.add_argument("which", choices=["bratu", "pole"])
    ap.add_argument("--criteria", choices=["bratu", "pole"], default=None,
                    help="judge by the other problem's bar (the control: must FAIL)")
    ap.add_argument("--out", default=None)
    ap.add_argument("--N", type=int, default=24)
    a = ap.parse_args()
    cl = planted(a.which, a.out, a.N)
    ok = criteria(a.criteria or a.which, cl)
    print("PASS" if ok else "FAIL", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
