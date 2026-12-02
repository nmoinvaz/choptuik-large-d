#!/usr/bin/env python3
"""The #1107 march at n < 0 with Delta pinned to #1098's series (notes/NEG_N.md 2.7).

From n = -124 to at least n = -72 the double-double solutions form a family of about nP dimensions along which Delta
moves freely: the centre's exclusion of x^(1-n) does not reach x_m. A free march then drifts along the family with its
predictor. Here Delta is held at #1098's series (a_0 ... a_kmax in e) and the other unknowns are solved by chord steps
in the strong singular subspace (s >= --tau s_max) of the Jacobian without Delta's column (difference step --jstep,
relative). Each point's record gives, with a Jacobian at the converged pinned state (which is also the next point's
chord Jacobian):
- F: max|F| at the end. While the family is open the pinned Delta lies on it, and F reaches the residual's floor; where
  the selection reaches x_m, F stays near rD |Delta_series - Delta_root|. This is the primary indicator;
- n_null: the full Jacobian's singular values below --null_tol s_max (the difference formula's floor);
- rD: the part of Delta's column outside the strong range of the other columns, |(1 - U_s U_s^T) J_D|, Delta's
  visibility. On the family it sits at the floor; a free solve fixes Delta to about F_floor / rD. Away from the family
  (at a predicted start) the null directions are no longer null, and rD there means nothing (pilot, NEG_N.md 2.7);
- dD_free: the Delta component of one free Newton step (the full Jacobian's strong subspace, s >= --tau_free s_max)
  from the pinned state: about Delta_root - Delta_series once rD is above the floor, and noise below it.
A point whose pinned solve stays above --facc is retried with de halved, at most twice; then the march stops
(why = pin_fail), and the free solves (negn_march.py at / fix with --jstep) take over.

    python3 negn_pin.py OUT --series real_D16x.json --src fix1 --e0 -0.01384 --e_stop -0.045 --de 2.5e-3 --tag pin
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import ddarr as Q  # noqa: E402
from negn_cont import poly_predict  # noqa: E402
from negn_dd import Jac, ProblemDD  # noqa: E402
from negn_march import all_states, dd_scalar, logger, make, save_state  # noqa: E402

mp.mp.dps = 40


def load_series(path, kmax):
    rows = json.load(open(path))["rows"]
    return [mp.mpf(r["a"]) for r in sorted(rows, key=lambda r: r["k"]) if r["k"] <= kmax]


def series(A, e):
    e = mp.mpf(e)
    return sum(a * e ** k for k, a in enumerate(A))


def jac_at(prob, jac, z, e_dd, f, a):
    """the Jacobian at z, its chord factors without Delta's column, and the diagnostics (rD, n_null, dD_free with the
    residual f at z)"""
    iD = prob.iD
    J = jac(z, e_dd)
    Jf = J[0] + J[1]
    keep = np.arange(Jf.shape[1]) != iD
    U, S, Vt = np.linalg.svd(Jf[:, keep], full_matrices=False)
    strong = S >= a.tau * S[0]
    Us, Ss, Vs = U[:, strong], S[strong], Vt[strong].T
    jD = Jf[:, iD]
    Uf, Sf, Vtf = np.linalg.svd(Jf)
    sf = Sf >= a.tau_free * Sf[0]
    dzf = -(Vtf[sf].T @ ((Uf[:, sf].T @ f) / Sf[sf]))
    info = dict(n_null=int((Sf < a.null_tol * Sf[0]).sum()), rD=float(np.linalg.norm(jD - Us @ (Us.T @ jD))),
                s_max=float(Sf[0]), s_low=[float(v) for v in Sf[-3:]], n_weak=int((~strong).sum()),
                dD_free=float(dzf[iD]))
    return (Us, Ss, Vs, keep), info


def pinned_solve(prob, jac, z, e_dd, d_pin, a, log, fac=None):
    """chord steps in the strong subspace of J without Delta's column, Delta = d_pin, from the factors fac (the last
    point's) or a fresh Jacobian; up to a.refresh fresh Jacobians. Returns z, max|F|, the diagnostics at the end and
    the end's factors"""
    iD = prob.iD
    z = (z[0].copy(), z[1].copy())
    dp = Q.from_mp(d_pin)
    z[0][iD], z[1][iD] = float(dp[0]), float(dp[1])
    F = prob.residual(z, e_dd)
    f = F[0] + F[1]
    nF = float(np.max(np.abs(f)))
    for r in range(a.refresh + 1):
        if fac is None or r > 0:
            fac = jac_at(prob, jac, z, e_dd, f, a)[0]
        Us, Ss, Vs, keep = fac
        it = 0
        for it in range(1, a.its + 1):
            if nF < a.tol:
                break
            dz = np.zeros(len(z[0]))
            dz[keep] = -(Vs @ ((Us.T @ f) / Ss))
            z1 = Q.add(z, (dz, np.zeros_like(dz)))
            try:
                with np.errstate(over="ignore", invalid="ignore"):
                    F1 = prob.residual(z1, e_dd)
            except (ValueError, FloatingPointError, ZeroDivisionError):  # the step left the residual's domain
                break
            f1 = F1[0] + F1[1]
            nF1 = float(np.max(np.abs(f1)))
            if not np.isfinite(nF1) or nF1 >= nF:
                break
            fall = nF / nF1
            z, f, nF = z1, f1, nF1
            if fall < 2:
                break
        log(json.dumps(dict(pin_chord=float(e_dd[0]), jac=r, F=nF, chord_its=it)))
        if nF < a.tol:
            break
    fac, info = jac_at(prob, jac, z, e_dd, f, a)
    return z, nF, info, fac


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--series", required=True)
    ap.add_argument("--kmax", type=int, default=13)
    ap.add_argument("--src", default="fix1")
    ap.add_argument("--e0", type=float, required=True, help="start from the src state nearest this e")
    ap.add_argument("--e_stop", type=float, required=True)
    ap.add_argument("--de", type=float, default=2.5e-3)
    ap.add_argument("--pdeg", type=int, default=1)
    ap.add_argument("--jstep", type=float, default=1e-8)
    ap.add_argument("--tau", type=float, default=1e-9)
    ap.add_argument("--tau_free", type=float, default=1e-13)
    ap.add_argument("--null_tol", type=float, default=1e-14)
    ap.add_argument("--tol", type=float, default=1e-25)
    ap.add_argument("--facc", type=float, default=1e-20)
    ap.add_argument("--its", type=int, default=30)
    ap.add_argument("--refresh", type=int, default=2)
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--tag", default="pin")
    ap.add_argument("--mutate_series", type=float, default=0.0, help="control: pin to series + this")
    a = ap.parse_args()
    prob, cfg = make(a.out, a)
    log = logger(os.path.join(a.out, a.tag + ".jsonl"))
    A = load_series(a.series, a.kmax)
    iD = prob.iD
    sgn = 1.0 if a.e_stop > a.e0 else -1.0
    st = [s for s in all_states(a.out, a.src.split(",")) if sgn * (s[0] - a.e0) <= 1e-15]
    st.sort(key=lambda s: sgn * s[0])  # in the march's direction; the last is the start
    pts = [(s[0], (s[2][0][:iD + 1].copy(), s[2][1][:iD + 1].copy())) for s in st]
    log(json.dumps(dict(pin_start=os.path.basename(st[-1][1]), e=pts[-1][0], n_src=len(pts), e_stop=a.e_stop,
                        de=a.de, pdeg=a.pdeg, jstep=a.jstep, tau=a.tau, facc=a.facc, kmax=a.kmax,
                        mutate_series=a.mutate_series)))
    jac = Jac(prob, a.procs, rel=a.jstep)
    e_cur, de, step, why, tries, fac = pts[-1][0], a.de, 0, "e_stop", 0, None
    while sgn * (a.e_stop - e_cur) > 1e-15:
        e_t = e_cur + sgn * de
        if sgn * (e_t - a.e_stop) > 0:
            e_t = a.e_stop
        e_t = ProblemDD.off_resonance(e_t, e_cur)
        zt = poly_predict(pts, e_t, min(a.pdeg, len(pts) - 1))
        e_dd = dd_scalar(e_t)
        prob.kr = None
        z0 = prob.switch_kr(Q.dd(zt), e_dd, ProblemDD.kr_for(e_t))
        d_pin = series(A, e_t) + a.mutate_series
        z, nF, info, fac_new = pinned_solve(prob, jac, z0, e_dd, d_pin, a, log, fac)
        if not nF <= a.facc:
            tries += 1
            log(json.dumps(dict(pin_retry=e_t, F=nF, de=de, tries=tries)))
            if tries > 2:
                why = "pin_fail"
                break
            de /= 2
            continue
        step += 1
        tries = 0
        fac = fac_new
        save_state(a.out, a.tag, step, 0, z, e_dd, prob.kr)
        pts.append((e_t, (z[0][:iD + 1].copy(), z[1][:iD + 1].copy())))
        log(json.dumps(dict(pin=step, e=e_t, n=1.0 / e_t, kr=prob.kr, Delta=mp.nstr(d_pin, 22), F=nF, **info)))
        e_cur = e_t
        de = a.de
    jac.close()
    log(json.dumps(dict(pin_end=e_cur, steps=step, why=why)))


if __name__ == "__main__":
    main()
