"""Routes to an M = 5 solution of the band join (join2_band.py's system) at x_l = 0.7 (#1128).

    python3 join2_m5.py couple --from=LOW.json [--Mh=5] --out=PREFIX [--max_steps=N --minutes=90] [--resume=CKPT.json]
        [--reverse=1] [--grow=7: corrector iterations up to which the step still grows] [--tol=] [--ks=: horizon order]
    couple --border --from=POINT.json [--D=] [--Mh=] ...: the same path follower on H(a, 1) + mu v = 0, v the unit
        residual at the point; every zero of mu = e - 1 on the curve is a solution of the join
        [--bits=180] [--mutate=coupling]        (--bits is the path's precision; the end solve is at 420)
        continuation in the coupling e from the solution LOW.json at Ml harmonics (e = 0) to the Mh system (e = 1) by
        pseudo-arclength. In harmonic coefficients, with "lo" the functions Ml holds and "hi" the rest of Mh's:
            lo rows:  (1 - e) f_Ml(a_lo) + e f_Mh(a)        hi rows:  (1 - e) B a_hi + e f_Mh(a)
        B is the hi rows' own block of the Mh Jacobian at the start (--block=id: the identity).
        Exit 0 only if Newton on the Mh system reaches max|F| < 1e-60 (--expect=POINT.json: and its Delta to 1e-40).
        --mutate=coupling flips the sign of what the hi harmonics add to the lo rows: it must exit 1.
    python3 join2_m5.py solve --from=CKPT_or_POINT.json [--from2=POINT.json] [--D=] [--Mh=] --out=PREFIX
        [--mutate=coupling] [--expect=POINT.json]
        A point solved at another D starts the step in D: its scaled unknowns, with --from2 extrapolated in 1/n.
        Newton in a on H(a, 1) + mu v = 0, with mu walked from its start value to 0 (the start is a couple --border
        checkpoint, or a point, where v is its unit residual and mu minus its size); then Newton on the join at 420
        bits, a start perturbed by 1e-6 and the scaled J's smallest singular value. Exit 0 only if max|F| < 1e-60 and
        the perturbed start returns (--expect=: and Delta agrees to 1e-40).
    python3 join2_m5.py ladder --from=A.json --from2=B.json --Ds=D1,D2,... --out=PREFIX
        solve at each D in turn from the two latest points (A is the nearer), into PREFIX_D<D>.json; stops at the first
        that does not converge.
    python3 join2_m5.py joins --from=POINT.json --out=PREFIX [--xls=0.65,0.75] [--polish=1e-100] [--mutate=delta]
        max|F| of a solved point with the join at other x_l and both series 1.5 times longer, no solve. Exit 0 if below
        1e-60 at every x_l. --mutate=delta shifts Delta by 1e-30: it must exit 1.
        --polish: first up to 3 Newton steps at x_l 0.7 to this max|F|.
    python3 join2_m5.py hold --state=STATE.npz --D=D [--M=5] [--Dl=] --out=PREFIX [--cut=1e-5 --held=8 --free=30]
        [--mutate=centre]
        start from the stored state's harmonics <= M, hold Delta at --Dl (default the state's) and take minimum-norm
        Newton steps with singular values below cut dropped, then free Delta (Newton, then Levenberg-Marquardt). Same
        exit rule.
    python3 join2_m5.py tail --from=POINT.json --out=PREFIX [--fac=1.5] [--lm=14] [--mutate=none_longer]
        max|F| at a stalled point with ks and K as stored and with fac times both, then Levenberg-Marquardt with the
        longer series. Exit 0 if the longer series change F by less than a tenth of max|F| (the tail is not the
        floor), else 1.
    python3 join2_m5.py weak --from=POINT.json --out=PREFIX [--pert=0]
        at a point: the singular values of the scaled J, F along the left singular vectors and how much of Newton's step
        the linear model covers. Exit 0 if more than 0.9 of |F| lies in the M + 1 smallest directions and the model
        holds to less than 0.1 of the step, else 1 (the control: a converged M = 3 point with --pert=1e-6 must exit 1).
    python3 join2_m5.py csv --csv=join2_m5.csv FILE.json ...
        one row per record written by the commands above or by join2_band.py. n = D - 2 and
        E = ((1 - x_l^2)/x_l^2)^(n/2): sigma_n3_over_E is sigma_min n^3/E; p_local is the p of sigma_min/E ~ n^-p
        between a converged M = 5 row and the one below it in D; Delta_minus_zero_1n is Delta less 2 pi/omega* +
        Delta_1/n of the D = infinity zero at that M.
    python3 join2_m5.py valley --csv=join2_m5_valley.csv LOG ...
        the bordered curves of couple --border logs, one row per accepted step.
    python3 join2_m5.py limit [--csv=join2_m5_limit.csv] [--terms=5] [--mutate=point] POINT.json ...
        Delta and A = |harmonic 1 of p1| sqrt(n) read at n = infinity, by polynomials in 1/n through the points of largest
        D. Exit 0 if 3 and 4 terms agree to 2e-3. --mutate=point moves the last Delta by 1e-3: it must exit 1.

The three tables here, with OUT the folder of the runs' records and logs (raw-data repository, I1128-mm5/join_M5):
    python3 join2_m5.py limit --csv=join2_m5_limit.csv OUT/raw/I1128-band-sprite/m3[a-d]_D*_M3_xl0.7.json \
        OUT/up*_D*[0-9].json OUT/s_D1??.json
    python3 join2_m5.py csv --csv=join2_m5.csv OUT/down*_D*[0-9].json OUT/s_D1??.json OUT/up*_D*[0-9].json \
        OUT/x_other.json OUT/a_m5_D300.json OUT/a_m5b_D300.json OUT/b[456]_D*[0-9].json OUT/f[23]_D*[0-9].json \
        OUT/tail[0-9]*.json
    python3 join2_m5.py valley --csv=join2_m5_valley.csv OUT/d2_D50.log OUT/f2_D50.log OUT/g4_D50.log \
        OUT/d3_D120.log OUT/f3_D120.log OUT/f5_D120.log OUT/g3_D120.log OUT/f6_D200.log OUT/f7_D200.log
"""
import csv
import json
import math
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import gmpy2
import mpmath as mp
import numpy as np
from gmpy2 import mpfr

import join2_band as jb
import join2_mp as jm


def st(x, d=12):
    return mp.nstr(jm.to_mp(x), d)


def basis(M, odd):
    """the functions M half-grid samples hold, as (k, 'c' or 's')"""
    out = []
    for k in range(1 if odd else 0, M + 1, 2):
        out.append((k, "c"))
        if 0 < k < M:
            out.append((k, "s"))
    return out


def phi(funs, M):
    """the matrix (samples x functions) of funs on theta_i = i pi/M"""
    pi = gmpy2.const_pi()
    return np.array([[gmpy2.cos(k * i * pi / M) if t == "c" else gmpy2.sin(k * i * pi / M) for k, t in funs]
                     for i in range(M)], dtype=object)


class Logger:
    def __init__(self, path):
        self.f = open(path, "a")

    def __call__(self, *a):
        t = " ".join(str(x) for x in a)
        print(t, flush=True)
        self.f.write(t + "\n")
        self.f.flush()


def extrapolate(past, s):
    """the polynomial through the points of past, (arclength, point) pairs, at arclength s"""
    out = None
    for i, (si, xi) in enumerate(past):
        w = mpfr(1)
        for k, (sk, _) in enumerate(past):
            if k != i:
                w *= (s - sk) / (si - sk)
        out = w * xi if out is None else out + w * xi
    return out


class Couple:
    """H(a, e) of the coupling continuation; a = the scaled unknowns' harmonic coefficients, ordered lo (p1, c0, m_h,
    Delta) then hi (p1, c0, m_h)"""

    def __init__(self, D, Ml, Mh, K, mut="", ks=0):
        self.ks = ks or jb.order_ks(D)
        self.Jl = jm.Join(D, Ml, xl="0.7", ks=self.ks, K=K, a=0)
        self.Jh = jm.Join(D, Mh, xl="0.7", ks=self.ks, K=K, a=0)
        self.n, self.Ml, self.Mh, self.mut = self.Jh.n, Ml, Mh, mut
        lo = {o: basis(Ml, o) for o in (True, False)}
        hi = {o: [f for f in basis(Mh, o) if f not in lo[o]] for o in (True, False)}
        parity = (True, False, True)    # p1, c0, m_h as unknowns
        rows = (True, True, False)      # p, m, c as rows
        nlo = sum(len(lo[o]) for o in parity) + 1
        nhi = sum(len(hi[o]) for o in parity)
        self.nlo, self.L = nlo, nlo + nhi
        assert nlo == 3 * Ml + 1 and self.L == 3 * Mh + 1
        # unknowns: a -> y (Mh samples), and a_lo -> y (Ml samples)
        Th, Tl = jm.zeros(self.L, self.L), jm.zeros(3 * Ml + 1, nlo)
        cl, ch = 0, nlo
        for b, o in enumerate(parity):
            for funs, col in ((lo[o], cl), (hi[o], ch)):
                Th[b * Mh:(b + 1) * Mh, col:col + len(funs)] = phi(funs, Mh)
            Tl[b * Ml:(b + 1) * Ml, cl:cl + len(lo[o])] = phi(lo[o], Ml)
            cl += len(lo[o])
            ch += len(hi[o])
        Th[3 * Mh, nlo - 1] = mpfr(1)
        Tl[3 * Ml, nlo - 1] = mpfr(1)
        self.Th, self.Tl = Th, Tl
        # rows: Mh samples -> coefficients (lo first), and Ml samples -> lo coefficients; the phase row is the
        # sin(theta) coefficient of p1 at either M
        Qh, Ql = jm.zeros(self.L, self.L), jm.zeros(nlo, 3 * Ml + 1)
        rl, rh = 0, nlo
        for b, o in enumerate(rows):
            Ph = jm.solve_mat(phi(basis(Mh, o), Mh), np.eye(Mh, dtype=object) * mpfr(1) + jm.zeros(Mh, Mh))
            Pl = jm.solve_mat(phi(basis(Ml, o), Ml), np.eye(Ml, dtype=object) * mpfr(1) + jm.zeros(Ml, Ml))
            names = basis(Mh, o)
            for f in lo[o]:
                Qh[rl, b * Mh:(b + 1) * Mh] = Ph[names.index(f)]
                Ql[rl, b * Ml:(b + 1) * Ml] = Pl[basis(Ml, o).index(f)]
                rl += 1
            for f in hi[o]:
                Qh[rh, b * Mh:(b + 1) * Mh] = Ph[names.index(f)]
                rh += 1
        Qh[nlo - 1, 3 * Mh] = mpfr(2) / Mh
        Ql[nlo - 1, 3 * Ml] = mpfr(2) / Ml
        self.Qh, self.Ql = Qh, Ql
        self.B = None   # the hi rows' linear part at e = 0
        self.v = None   # the border: H(a, e) = H(a, 1) + (e - 1) v

    def part(self, Jn, T, Q, a, jac):
        """R F and its Jacobian in coefficients for one join"""
        M = Jn.M
        R, C = jm.scale_vectors(self.n, M)
        z = jm.from_scaled(T.dot(a), self.n, M)
        F, J = Jn.rows(z, jac=jac)
        f = Q.dot(R * F)
        if not jac:
            return f, None
        Jy = (J * C[None, :]) * R[:, None]
        return f, Q.dot(Jy).dot(T)

    def eval(self, a, e, jac=True):
        """H, dH/da, dH/de"""
        if self.v is not None:
            H, Ha, _ = self.coupled(a, mpfr(1), jac)
            return H + (e - 1) * self.v, Ha, self.v
        return self.coupled(a, e, jac)

    def coupled(self, a, e, jac):
        nlo, L = self.nlo, self.L
        fh, Jh = self.part(self.Jh, self.Th, self.Qh, a, jac)
        fl, Jl = self.part(self.Jl, self.Tl, self.Ql, a[:nlo], jac)
        B = self.B if self.B is not None else np.eye(L - nlo, dtype=object) * mpfr(1) + jm.zeros(L - nlo, L - nlo)
        base = np.concatenate([fl, B.dot(a[nlo:])])
        d = fh - base
        if self.mut == "coupling":
            d[:nlo - 1] = -d[:nlo - 1]
        H = base + e * d
        if not jac:
            return H, None, None
        Jb = jm.zeros(L, L)
        Jb[:nlo, :nlo] = Jl
        Jb[nlo:, nlo:] = B
        dJ = Jh - Jb
        if self.mut == "coupling":
            dJ[:nlo - 1] = -dJ[:nlo - 1]
        return H, Jb + e * dJ, d


def final_record(Jn, z, extra, log):
    F, _ = Jn.rows(z, jac=False)
    rec = dict(D=float(Jn.D), M=Jn.M, xl="0.7", ks=Jn.ks, K=Jn.K, bits=jm.BITS, F=float(jm.maxabs(F)),
               converged=bool(jm.maxabs(F) < mpfr("1e-60")), Delta_M=st(z[3 * Jn.M], 50), z=[st(x, 80) for x in z],
               tail=float(max(Jn.last["tail"])), tailc=float(max(Jn.last["tailc"])))
    rec.update(extra)
    log("end: max|F| %.3e converged %s Delta %s tails %.1e %.1e" % (
        rec["F"], rec["converged"], rec["Delta_M"][:30], rec["tail"], rec["tailc"]))
    return rec


def verdict(rec, o, log):
    ok = rec["converged"]
    if "expect" in o:
        want = json.load(open(o["expect"]))["Delta_M"]
        with mp.workdps(60):
            diff = abs(mp.mpf(rec["Delta_M"]) - mp.mpf(want))
        log("Delta minus the known %s: %s, bar 1e-40" % (want[:20], mp.nstr(diff, 3)))
        ok = ok and diff < mp.mpf("1e-40")
    log("%s %s mutate=%s" % (o["cmd"], "PASS" if ok else "FAIL", o.get("mutate", "none")))
    return 0 if ok else 1


def couple(o):
    d = json.load(open(o["from"]))
    border = "border" in o
    D, K = float(o.get("D", d["D"])), int(o.get("K", d["K"]))
    Mh = int(o.get("Mh", d["M"] if border else 5))
    Ml = Mh - 2 if border else d["M"]
    log = Logger(o["out"] + ".log")
    bits = int(o.get("bits", 180))     # the path's precision; the end solve is at 420
    jm.setprec(bits)
    ks = int(o.get("ks", 0))    # the horizon series' order; at low D the higher harmonics need more than order_ks
    S = Couple(D, Ml, Mh, K, o.get("mutate", ""), ks)
    L, nlo = S.L, S.nlo
    log("couple D %g M %d -> %d ks %d K %d bits %d mutate %s from %s  %s" % (
        D, Ml, Mh, S.ks, K, bits, o.get("mutate", "none"), os.path.basename(o["from"]),
        time.strftime("%H:%M:%S", time.gmtime())))
    zl = np.array([mpfr(x) for x in d["z"]], dtype=object)
    a = jm.zeros(L)
    if not border:
        a[:nlo] = jm.solve_mat(S.Tl.T.dot(S.Tl), S.Tl.T.dot(jm.to_scaled(zl, S.n, Ml))[:, None])[:, 0]
    e = mpfr(0)
    if border:
        # a from the point and v the unit residual there, so the point is on the curve with e - 1 = -|residual|
        a = jm.solve_mat(S.Th, jm.to_scaled(zl, S.n, Mh)[:, None])[:, 0]
        if "resume" in o:
            S.v = np.array([mpfr(x) for x in json.load(open(o["resume"]))["v"]], dtype=object)
        else:
            r = S.coupled(a, mpfr(1), False)[0]
            size = gmpy2.sqrt(sum(x * x for x in r))
            S.v, e = r / size, 1 - size
            log("border: |H(a, 1)| %s at the start" % st(size, 4))
    elif o.get("block", "jac") == "jac":
        S.B = S.part(S.Jh, S.Th, S.Qh, a, True)[1][nlo:, nlo:].copy()
        sv, _, _ = jm.svd(S.B)
        log("hi rows' own block at the start: singular values %s .. %s" % (
            mp.nstr(sv[0], 4), mp.nstr(sv[len(sv) - 1], 4)))
    H, Ha, He = S.eval(a, e)
    log("start: max|H| %.3e" % jm.maxabs(H))

    def bordered(Ha, He, t):
        A = jm.zeros(L + 1, L + 1)
        A[:L, :L], A[:L, L], A[L, :] = Ha, He, t
        return A

    def inverse(A):
        return jm.solve_mat(A, np.eye(L + 1, dtype=object) * mpfr(1) + jm.zeros(L + 1, L + 1))

    def unit(v):
        return v / gmpy2.sqrt(sum(x * x for x in v))

    def correct(xp, along, tol):
        """Newton's chord with Broyden updates for H = 0 on the plane through xp across along"""
        H, Ha, He = S.eval(xp[:L], xp[L])
        Ai = inverse(bordered(Ha, He, along))
        x, ok, prev, its, slow, last_x, last_r = xp.copy(), False, None, 0, 0, None, None
        for its in range(16):
            if its:
                H, _, _ = S.eval(x[:L], x[L], jac=False)
            nH = jm.maxabs(H)
            if nH < tol:
                ok = True
                break
            slow = slow + 1 if prev is not None and nH > prev / 2 else 0
            if slow > 2 or (prev is not None and nH > 30 * prev):
                break
            prev = nH
            r = np.concatenate([H, [sum(along * (x - xp))]])
            if last_x is not None:      # Broyden's update of the chord's inverse
                dx, w = x - last_x, Ai.dot(r - last_r)
                Ai = Ai + np.outer(dx - w, dx.dot(Ai)) / dx.dot(w)
            last_x, last_r = x, r
            x = x - Ai.dot(r)
        return x, ok, its, nH, Ha, He, Ai

    def land(x, tau, h):
        """the path's point at e = 1: steps along the tangent of the length that would reach it, halved on failure"""
        for i in range(40):
            f = x[L] - 1
            if abs(f) < mpfr("1e-22"):
                break
            ds = -f / tau[L]
            ds = min(ds, h) if ds > 0 else max(ds, -h)
            for _ in range(8):
                y, ok, its, nH, Ha, He, _ = correct(x + ds * tau, tau, mpfr("1e-28"))
                if ok:
                    break
                ds = ds / 2
            if not ok:
                log("  landing %d: corrector stopped at |H| %.2e, ds %.1e" % (i, nH, ds))
                break
            x, tau = y, unit(inverse(bordered(Ha, He, tau)).dot(rhs))
            h = 2 * abs(ds) if abs(ds) < h / 2 else h
            log("  landing %d: e - 1 = %.2e de %.2e Delta %s |H| %.1e" % (
                i, x[L] - 1, tau[L], st(x[nlo - 1], 16), nH))
        return x[:L]

    last = jm.zeros(L + 1)
    last[L] = mpfr(1)
    rhs = jm.zeros(L + 1)
    rhs[L] = mpfr(1)
    Ai = inverse(bordered(Ha, He, last))
    tau = unit(Ai.dot(rhs))
    h, tol, hmin = mpfr(o.get("h0", "0.05")), mpfr(o.get("tol", "1e-25" if border else "1e-18")), mpfr("1e-8")
    t0, step, path, folds, sol, mutated = time.time(), 0, [], [], None, None
    budget = 60 * float(o.get("minutes", 90))
    reason = "steps"
    if "resume" in o:
        c = json.load(open(o["resume"]))
        a, tau = (np.array([mpfr(v) for v in c[k]], dtype=object) for k in ("a", "tau"))
        e, h, step, path, folds = mpfr(c["e"]), mpfr(c["h"]), c["step"], c["path"], c["folds"]
        if "h0" in o:
            h = mpfr(o["h0"])
        if int(o.get("reverse", 0)):
            tau = -tau
        log("resumed at step %d, e %s%s" % (step, st(e, 12), ", reversed" if int(o.get("reverse", 0)) else ""))
    elif int(o.get("reverse", 0)):
        tau = -tau
    past = [(mpfr(0), np.concatenate([a, [e]]))]    # (arclength, point) of the last accepted points
    while step < int(o.get("max_steps", 400)):
        if time.time() - t0 > budget:
            reason = "time"
            break
        x0 = past[-1][1]
        xp = extrapolate(past, past[-1][0] + h) if len(past) > 1 else x0 + h * tau
        along = unit(xp - x0)
        x, ok, its, nH, Ha, He, Ai = correct(xp, along, tol)
        if not ok:
            h = h / 2
            past = past[-2:]
            log("  corrector failed (|H| %.2e after %d): h -> %.2e" % (nH, its, h))
            if h < hmin:
                reason = "stalled"
                break
            continue
        a, e = x[:L], x[L]
        step += 1
        dist = gmpy2.sqrt(sum(v * v for v in x - x0))
        past = past[-2:] + [(past[-1][0] + dist, x)]
        # the Jacobian at the predicted point gives the tangent too
        tnew = unit(inverse(bordered(Ha, He, along)).dot(rhs))
        rec = dict(step=step, e=st(e, 20), de=float(tnew[L]), h=float(h), its=its, H=float(jm.maxabs(H)),
                   Delta=st(a[nlo - 1], 20), amax=float(jm.maxabs(a[nlo:])), tail=float(max(S.Jh.last["tail"])),
                   seconds=time.time() - t0)
        col = nlo - 1 if border else L     # turning points of Delta on the border's curve, of e on the coupling's
        fold = bool(tnew[col] * tau[col] < 0)
        if fold:
            sv, _, _ = jm.svd(Ha)
            rec["sigma_min"] = mp.nstr(sv[L - 1], 8)
            folds.append(rec)
            log("  TURNING POINT of %s near e - 1 = %s, Delta %s, sigma_min %s" % (
                "Delta" if border else "e", st(e - 1, 4), rec["Delta"][:14], rec["sigma_min"]))
        path.append(rec)
        log("step %d: e - 1 = %s de %.2e h %.1e its %d Delta %s |a_hi| %.3e tail %.1e  %.0f s" % (
            step, st(e - 1, 6), rec["de"], h, its, rec["Delta"][:14], rec["amax"], rec["tail"], rec["seconds"]))
        tau = tnew
        grow = int(o.get("grow", 7))
        h = h * (mpfr("1.8") if its <= 4 else mpfr("1.3") if its <= grow else mpfr("0.7") if its >= grow + 5 else 1)
        h = min(h, mpfr(o.get("hmax", "0.5")))
        json.dump(dict(a=[st(v, 100) for v in a], e=st(e, 100), tau=[st(v, 100) for v in tau], h=st(h, 20), step=step,
                       path=path, folds=folds, v=None if S.v is None else [st(x, 60) for x in S.v]),
                  open(o["out"] + "_ckpt.json", "w"))
        before = past[-2][1][L]
        if (e - 1) * (before - 1) > 0:
            continue
        # the path has crossed e = 1
        a1 = land(past[-1][1], tau, h) + mpfr(0)
        jm.setprec(420)
        if S.mut:
            B, v, S = S.B, S.v, Couple(D, Ml, Mh, K, S.mut, ks)
            S.B = None if B is None else B + mpfr(0)
            S.v = None if v is None else v + mpfr(0)
            a1 = a1 + mpfr(0)
            for _ in range(20):
                H, Ha1, _ = S.eval(a1, mpfr(1))
                if jm.maxabs(H) < mpfr("1e-70"):
                    break
                a1 = a1 - jm.solve_mat(Ha1, H[:, None])[:, 0]
            mutated = jm.maxabs(S.eval(a1, mpfr(1), jac=False)[0])
            sol, end = jm.from_scaled(S.Th.dot(a1), S.n, Mh), S.Jh
            reason = "mutated system at e = 1: max|H| %.2e" % mutated
            break
        end = jm.Join(D, Mh, xl="0.7", ks=S.ks, K=K, a=0)
        zh = jm.from_scaled(S.Th.dot(a1 + mpfr(0)), end.n, Mh)
        sol, _, _ = jm.newton(end, zh, mpfr("1e-70"), it_max=12, log=log)
        F, _ = end.rows(sol, jac=False)
        reason = "converged" if jm.maxabs(F) < mpfr("1e-60") else "crossed e = 1, Newton did not converge"
        break
    if sol is None:
        sol, end = jm.from_scaled(S.Th.dot(a), S.n, Mh), S.Jh
    log("stop: %s after %d steps, e %s, %d turning points, %.0f s" % (
        reason, step, st(e, 12), len(folds), time.time() - t0))
    rec = final_record(end, sol, dict(route="couple", Ml=Ml, e=st(e, 20), steps=step, stop=reason, folds=folds,
                                       path=path, seconds=time.time() - t0), log)
    if mutated is not None:
        rec.update(converged=bool(mutated < mpfr("1e-60")), F=float(mutated))
    json.dump(rec, open(o["out"] + ".json", "w"), indent=1)
    return verdict(rec, o, log)


def inner(S, a, mu, its, log):
    """Newton on H(a, 1) + mu v = 0 at the working precision; (a, converged, iterations, Ha)"""
    best = None
    for i in range(its):
        H, Ha, _ = S.coupled(a, mpfr(1), True)
        r = H + mu * S.v
        size = jm.maxabs(r)
        log("    mu %.3e it %d |r| %.3e Delta %s" % (mu, i, size, st(a[S.nlo - 1], 18)))
        if size < mpfr("1e-40"):
            return a, True, i, Ha
        best = size if best is None else min(best, size)
        if size > mpfr("0.1") or size > 1000 * best:    # out of Newton's basin
            break
        a = a - jm.solve_mat(Ha, r[:, None])[:, 0]
    return a, False, its, None


def walk(S, a, mu, log, save):
    """mu to 0, each step predicted along da/dmu and halved when Newton fails; (a, mu reached). save gets each point
    as a checkpoint solve --from reads"""
    a, ok, _, Ha = inner(S, a, mu, 14, log)
    if not ok:
        return a, mu
    start, step = abs(mu), -mu
    while mu != 0:
        if abs(step) > abs(mu):
            step = -mu
        pred = a - jm.solve_mat(Ha, S.v[:, None])[:, 0] * step
        at, ok, its, Ht = inner(S, pred, mu + step, 14, log)
        if not ok:
            step = step / 2
            log("  halved: mu step %.3e" % step)
            if abs(step) < start / 1000:
                break
            continue
        a, mu, Ha = at, mu + step, Ht
        ck = dict(D=float(S.Jh.D), K=S.Jh.K, a=[st(x, 60) for x in a], v=[st(x, 60) for x in S.v], e=st(1 + mu, 60))
        json.dump(ck, open(save, "w"))
        sv, _, _ = jm.svd(Ha)
        log("  at mu %.4e Delta %s sigma_min %s" % (mu, st(a[S.nlo - 1], 30), mp.nstr(sv[len(sv) - 1], 5)))
        if its <= 6:
            step = 2 * step
    return a, mu


def solve(o):
    d = json.load(open(o["from"]))
    D, K = float(o.get("D", d.get("D", 0))), int(o.get("K", d.get("K", 300)))
    log = Logger(o["out"] + ".log")
    jm.setprec(int(o.get("bits", 200)))
    ck = "a" in d
    Mh = int(o.get("Mh", (len(d["a"]) - 1) // 3 if ck else d["M"]))
    mut = o.get("mutate", "")
    S = Couple(D, Mh - 2, Mh, K, mut, int(o.get("ks", 0)))
    t0 = time.time()
    log("solve D %g M %d ks %d K %d mutate %s from %s  %s" % (
        D, Mh, S.ks, K, mut or "none", os.path.basename(o["from"]), time.strftime("%H:%M:%S", time.gmtime())))
    if ck:
        a, S.v = (np.array([mpfr(x) for x in d[k]], dtype=object) for k in ("a", "v"))
        mu = mpfr(d["e"]) - 1
    else:
        def scaled_of(p):
            n = mpfr(p["D"]) - 2
            return 1 / n, jm.to_scaled(np.array([mpfr(x) for x in p["z"]], dtype=object), n, Mh)

        x1, y = scaled_of(d)
        if "from2" in o:
            x2, y2 = scaled_of(json.load(open(o["from2"])))
            y = y + (y - y2) * ((1 / S.n - x1) / (x1 - x2))
        a = jm.solve_mat(S.Th, y[:, None])[:, 0]
        r = S.coupled(a, mpfr(1), False)[0]
        size = gmpy2.sqrt(sum(x * x for x in r))
        S.v, mu = r / size, -size
    log("  start mu %.6e Delta %s" % (mu, st(a[S.nlo - 1], 18)))
    a, mu = walk(S, a, mu, log, o["out"] + "_walk.json")
    log("  walk ends at mu %.3e after %.0f s" % (mu, time.time() - t0))
    jm.setprec(420)
    if mut:
        # the flipped system is not the join: finish on H(a, 1) itself
        S = Couple(D, Mh - 2, Mh, K, mut, int(o.get("ks", 0)))
        a = a + mpfr(0)
        for i in range(8):
            H, Ha, _ = S.coupled(a, mpfr(1), True)
            log("  flipped system it %d max|H| %.3e" % (i, jm.maxabs(H)))
            if jm.maxabs(H) < mpfr("1e-70") or jm.maxabs(H) > 1:
                break
            a = a - jm.solve_mat(Ha, H[:, None])[:, 0]
        size = jm.maxabs(S.coupled(a, mpfr(1), False)[0])
        rec = final_record(S.Jh, jm.from_scaled(S.Th.dot(a), S.n, Mh), dict(route="solve"), log)
        rec.update(converged=bool(size < mpfr("1e-60")), F=float(size))
    else:
        end = jm.Join(D, Mh, xl="0.7", ks=S.ks, K=K, a=0)
        z = jm.from_scaled(S.Th.dot(a + mpfr(0)), end.n, Mh)
        z, steps, newt = jm.newton(end, z, mpfr("1e-70"), it_max=12, log=log)
        rec = final_record(end, z, dict(route="solve", steps=steps, newton=newt, mu_reached=float(mu)), log)
        if rec["converged"]:
            R, C = jm.scale_vectors(end.n, Mh)
            sv, _, _ = jm.svd((end.rows(z)[1] * C[None, :]) * R[:, None])
            rec["sigma_min"] = mp.nstr(sv[len(sv) - 1], 12)
            rec["perturbed"] = {"1e-6": jb.perturbed(end, jm.to_scaled(z, end.n, Mh), "1e-6", mpfr("1e-70"), log)}
            p = rec["perturbed"]["1e-6"]
            n = float(end.n)
            log("  sigma_min %s, times n^3 %.6e; perturbed 1e-6 ends %.3e away after %d steps (returned %s)" % (
                rec["sigma_min"], float(rec["sigma_min"]) * n ** 3, p["dist"], p["steps"], p["returned"]))
            rec["converged"] = p["returned"]
    rec["seconds"] = time.time() - t0
    json.dump(rec, open(o["out"] + ".json", "w"), indent=1)
    return verdict(rec, o, log)


def ladder(o):
    a, b = o["from"], o["from2"]
    for D in o["Ds"].split(","):
        out = "%s_D%s" % (o["out"], D)
        rc = solve(dict(o, **{"from": a, "from2": b, "D": D, "out": out, "cmd": "solve"}))
        if rc:
            return rc
        a, b = out + ".json", a
    return 0


def hold(o):
    log = Logger(o["out"] + ".log")
    D, M = float(o["D"]), int(o.get("M", 5))
    mt, zs, _ = jm.load_state(o["state"])
    Jn = jm.Join(D, M, xl="0.7", ks=jb.order_ks(D), K=int(o.get("K", 300)), a=0)
    Jn.mut = o.get("mutate", "")
    z0 = jm.start_from_state((zs, int(mt["M"])), M)
    if "Dl" in o:
        z0[3 * M] = mpfr(o["Dl"])
    F, _ = Jn.rows(z0, jac=False)
    t0 = time.time()
    log("hold D %g M %d ks %d K %d mutate %s: state's harmonics <= %d, max|F| %.3e, held Delta %s  %s" % (
        D, M, Jn.ks, Jn.K, Jn.mut or "none", M, jm.maxabs(F), st(z0[3 * M]), time.strftime("%H:%M:%S", time.gmtime())))
    z, n1, rec1 = jm.newton_pinv(Jn, z0, mpfr("1e-70"), it_max=int(o.get("held", 8)), cut=mpfr(o.get("cut", "1e-5")),
                                 log=log, hold=(3 * M,))
    F, _ = Jn.rows(z, jac=False)
    held = float(jm.maxabs(F))
    log("Delta held: max|F| %.3e after %d steps; free now" % (held, n1))
    z, n2, rec2 = jm.newton(Jn, z, mpfr("1e-70"), it_max=int(o.get("free", 30)), log=log)
    F, _ = Jn.rows(z, jac=False)
    if jm.maxabs(F) >= mpfr("1e-60") and int(o.get("lm", 14)):
        z, n3, rec3 = jm.newton_lm(Jn, z, mpfr("1e-70"), it_max=int(o.get("lm", 14)), mu0=mpfr("1e-5"), log=log)
        F, _ = Jn.rows(z, jac=False)
        if jm.maxabs(F) < mpfr("1e-9"):
            z, n4, rec4 = jm.newton(Jn, z, mpfr("1e-70"), it_max=20, log=log)
    rec = final_record(Jn, z, dict(route="hold", held_F=held, held=rec1, newton=rec2, seconds=time.time() - t0), log)
    json.dump(rec, open(o["out"] + ".json", "w"), indent=1)
    return verdict(rec, o, log)


def joins(o):
    """the solution must join at every x_l where both series converge, with longer series: max |F| there, no solve"""
    log = Logger(o["out"] + ".log")
    d = json.load(open(o["from"]))
    D, M = d["D"], d["M"]
    z = np.array([mpfr(x) for x in d["z"]], dtype=object)
    if "polish" in o:    # the end solve stops near 1e-80, which the band can lift above 1e-60 at a smaller x_l
        end = jm.Join(D, M, xl="0.7", ks=d["ks"], K=d["K"], a=0)
        z = jm.newton(end, z, mpfr(o["polish"]), it_max=3, log=log)[0]
    if o.get("mutate") == "delta":
        z[3 * M] += mpfr("1e-30")
    out = []
    for xl in o.get("xls", "0.65,0.75").split(","):
        Jn = jm.Join(D, M, xl=xl, ks=int(round(1.5 * d["ks"])), K=int(round(1.5 * d["K"])), a=0)
        F, _ = Jn.rows(z, jac=False)
        out.append((xl, float(jm.maxabs(F))))
        log("D %g M %d x_l %s ks %d K %d: max|F| %.3e, tails %.1e %.1e" % (
            D, M, xl, Jn.ks, Jn.K, out[-1][1], max(Jn.last["tail"]), max(Jn.last["tailc"])))
    ok = all(F < 1e-60 for _, F in out)
    log("joins %s mutate=%s" % ("PASS" if ok else "FAIL", o.get("mutate", "none")))
    return 0 if ok else 1


def tail(o):
    log = Logger(o["out"] + ".log")
    d = json.load(open(o["from"]))
    D, M, ks, K = d["D"], d["M"], d["ks"], d["K"]
    fac = 1.0 if o.get("mutate") == "none_longer" else float(o.get("fac", 1.5))
    z = np.array([mpfr(x) for x in d["z"]], dtype=object)
    out = []
    for f in (1.0, fac):
        Jn = jm.Join(D, M, xl="0.7", ks=int(round(f * ks)), K=int(round(f * K)), a=0)
        F, _ = Jn.rows(z, jac=False)
        out.append((Jn, F))
        log("D %g M %d ks %d K %d: max|F| %.6e, tails %.1e %.1e" % (
            D, M, Jn.ks, Jn.K, jm.maxabs(F), max(Jn.last["tail"]), max(Jn.last["tailc"])))
    diff = jm.maxabs(out[1][1] - out[0][1])
    base = jm.maxabs(out[0][1])
    # a longer series that changes nothing at all has tested nothing
    small = bool(0 < diff < base / 10)
    log("F changes by %.3e, %.1e of max|F|" % (diff, diff / base))
    Jn = out[1][0]
    zq, n, rec = jm.newton_lm(Jn, z, mpfr("1e-70"), it_max=int(o.get("lm", 14)), mu0=mpfr("1e-5"), log=log)
    rec = final_record(Jn, zq, dict(route="tail", F_stored_ks=float(base), F_change=float(diff), lm=rec), log)
    json.dump(rec, open(o["out"] + ".json", "w"), indent=1)
    log("tail %s mutate=%s" % ("PASS: the tail is not the floor" if small else "FAIL", o.get("mutate", "none")))
    return 0 if small else 1


def weak(o):
    log = Logger(o["out"] + ".log")
    d = json.load(open(o["from"]))
    D, M = d["D"], d["M"]
    Jn = jm.Join(D, M, xl="0.7", ks=d["ks"], K=d["K"], a=0)
    z = np.array([mpfr(x) for x in d["z"]], dtype=object)
    z = z + mpfr(o.get("pert", "0"))
    F, J = Jn.rows(z)
    R, C = jm.scale_vectors(Jn.n, M)
    L = 3 * M + 1
    sv, Vt, U = jm.svd((J * C[None, :]) * R[:, None])
    Fs = [jm.to_mp(R[i] * F[i]) for i in range(L)]
    c = [mp.fsum(U[i, k] * Fs[i] for i in range(L)) for k in range(L)]
    norm = mp.sqrt(mp.fsum(x * x for x in Fs))
    log("D %g M %d pert %s: max|F| %.3e" % (D, M, o.get("pert", "0"), jm.maxabs(F)))
    for k in range(L):
        log("  sigma %2d %s  |F along u| %s  step %s" % (
            k, mp.nstr(sv[k], 4), mp.nstr(abs(c[k]), 4), mp.nstr(abs(c[k] / sv[k]), 4)))
    share = mp.sqrt(mp.fsum(c[k] ** 2 for k in range(L - M - 1, L))) / norm
    grad = mp.sqrt(mp.fsum((sv[k] * c[k]) ** 2 for k in range(L))) / (sv[0] * norm)
    dy = [-mp.fsum(Vt[k, j] * c[k] / sv[k] for k in range(L)) for j in range(L)]
    dz = np.array([jm.to_fr(dy[j]) * C[j] for j in range(L)], dtype=object)
    lin, lam, trials = 0.0, mpfr(1), []
    for _ in range(14):
        Ft, _ = Jn.rows(z + lam * dz, jac=False)
        # how far F is from the linear model (1 - lam) F, relative to the change the model predicts
        err = float(jm.maxabs(Ft - (1 - lam) * F) / (lam * jm.maxabs(F)))
        trials.append(dict(lam=float(lam), F=float(jm.maxabs(Ft)), model_error=err))
        log("  step x %.3e: max|F| %.3e, off the linear model by %.3e of the predicted change" % (
            float(lam), jm.maxabs(Ft), err))
        if err < 0.1:
            lin = float(lam)
            break
        lam /= 4
    blocked = bool(share > 0.9 and lin < 0.1)
    log("share of |F| in the %d smallest directions %s, |J^T F|/(sigma_max |F|) %s, max|Newton step| %.3e, "
        "linear up to %.1e of it" % (M + 1, mp.nstr(share, 6), mp.nstr(grad, 4), jm.maxabs(dz), lin))
    json.dump(dict(D=D, M=M, pert=o.get("pert", "0"), F=float(jm.maxabs(F)), sigma=[mp.nstr(x, 12) for x in sv],
                   along=[mp.nstr(x, 12) for x in c], weak_share=float(share), gradient=float(grad),
                   newton_max=float(jm.maxabs(dz)), linear_to=lin, trials=trials, blocked=blocked),
              open(o["out"] + ".json", "w"), indent=1)
    log("weak %s: share %.3f, linear up to %.1e of Newton's step (YES needs share > 0.9 and below 0.1)" % (
        "YES" if blocked else "NO", float(share), lin))
    return 0 if blocked else 1


# the D = infinity zero and 1/n slope of Delta at M (notes/FIRST_ORDER.md section 9)
ZERO = {3: (3.88177304249, 9.88625104871), 5: (3.81918674582, 10.4023895719)}


def table(o, files):
    cols = ["file", "route", "D", "M", "ks", "K", "converged", "max_F", "Delta", "tail_horizon", "tail_centre", "e",
            "sigma_min", "sigma_n3_over_E", "p_local", "Delta_minus_zero_1n", "perturbed_1e-6_returned"]
    rows, law = [], []
    for path in files:
        r = json.load(open(path))
        F = r.get("F", r["newton"][-1]["F_new"] if r.get("newton") else "")
        tl = r.get("tails") or [r.get("tail", ""), r.get("tailc", "")]
        M, n, conv = r["M"], r["D"] - 2, bool(r["converged"])
        sv = r.get("sigma_min") or r.get("sigma", {}).get("hp", [""])[-1]
        x2 = float(r.get("xl", "0.7")) ** 2
        E = math.exp(n / 2 * math.log((1 - x2) / x2))    # the band's size at the join point
        off = "%.6e" % (float(r["Delta_M"]) - 2 * math.pi / ZERO[M][0] - ZERO[M][1] / n) if conv and M in ZERO else ""
        row = [os.path.basename(path), r.get("route", "join2_band"), r["D"], M, r["ks"], r["K"], int(conv),
               "%.3e" % F if F != "" else "", r["Delta_M"][:30], *("%.1e" % t if t != "" else "" for t in tl),
               r.get("e", "")[:14], sv, "%.6e" % (float(sv) * n ** 3 / E) if sv and conv else "", "", off,
               r.get("perturbed", {}).get("1e-6", {}).get("returned", "")]
        rows.append(row)
        if M == 5 and conv and sv:
            law.append((n, float(sv) / E, row))
    law.sort(key=lambda t: t[0])
    for (n0, q0, _), (n1, q1, row) in zip(law, law[1:]):
        row[cols.index("p_local")] = "%.3f" % (-math.log(q1 / q0) / math.log(n1 / n0))
    rows.sort(key=lambda r: (r[cols.index("M")], -r[cols.index("converged")], float(r[cols.index("D")]), r[0]))
    with open(o["csv"], "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)
    return 0


def valley(o, files):
    """the bordered curves of couple --border logs: |mu| = e - 1 is the scaled residual's 2-norm at each point"""
    head = re.compile(r"^couple D (\S+) M \d+ -> (\d+) ")
    step = re.compile(r"^step (\d+): e - 1 = (\S+) .* Delta (\S+) \|a_hi\| \S+ tail (\S+) ")
    with open(o["csv"], "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["run", "D", "M", "step", "Delta", "mu", "tail"])
        for p in files:
            lines = open(p).read().splitlines()
            D, M = head.match(lines[0]).groups()
            for line in lines:
                m = step.match(line)
                if m:
                    k, mu, delta, tl = m.groups()
                    w.writerow([os.path.basename(p)[:-4], D, M, k, delta, mu, tl])
    return 0


def limit(o, files):
    """Delta and A = |harmonic 1 of p1| sqrt(n) of converged points of one M, read at n = infinity: the polynomial in 1/n
    through the 2, 3, 4, ... points of largest D"""
    pts = {}
    for path in files:
        r = json.load(open(path))
        if not r["converged"]:
            continue
        M, D = r["M"], mp.mpf(str(r["D"]))
        p1 = [mp.mpf(x) for x in r["z"][:M]]
        c = 2 * mp.fsum(p1[i] * mp.expjpi(mp.mpf(i) / M) for i in range(M)) / M
        pts.setdefault(M, {})[D] = {"Delta": mp.mpf(r["Delta_M"]), "A": abs(c) * mp.sqrt(D - 2)}
    if o.get("mutate") == "point":
        for q in pts.values():
            q[max(q)]["Delta"] += mp.mpf("1e-3")
    rows, spread = [], {}
    for M, q in sorted(pts.items()):
        for name in ("Delta", "A"):
            for terms in range(2, min(len(q), int(o.get("terms", 5))) + 1):
                Ds = sorted(q)[-terms:]
                V = mp.matrix(terms, terms)
                for i, D in enumerate(Ds):
                    for j in range(terms):
                        V[i, j] = (D - 2) ** -j
                c = mp.lu_solve(V, mp.matrix([q[D][name] for D in Ds]))
                rows.append([M, name, terms, " ".join(mp.nstr(D, 8) for D in Ds), mp.nstr(c[0], 9), mp.nstr(c[1], 7)])
                spread.setdefault((M, name), []).append(c[0])
                print(*rows[-1])
    if "csv" in o:
        with open(o["csv"], "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["M", "quantity", "terms", "D", "limit", "slope"])
            w.writerows(rows)
    bad = [k for k, v in spread.items() if len(v) > 2 and abs(v[2] - v[1]) > 2e-3]
    print("limit: 3 and 4 terms", "differ by more than 2e-3 for %s" % bad if bad else "agree to 2e-3")
    return int(bool(bad))


def main():
    o, pos = jm.opts(sys.argv[1:])
    if not pos:
        sys.exit("usage: see the module docstring")
    o["cmd"] = pos[0]
    jm.setprec(int(o.get("bits", 420)))
    if pos[0] == "csv":
        sys.exit(table(o, pos[1:]))
    if pos[0] == "valley":
        sys.exit(valley(o, pos[1:]))
    if pos[0] == "limit":
        sys.exit(limit(o, pos[1:]))
    sys.exit({"couple": couple, "solve": solve, "ladder": ladder, "hold": hold, "joins": joins,
              "tail": tail, "weak": weak}[pos[0]](o))


if __name__ == "__main__":
    main()
