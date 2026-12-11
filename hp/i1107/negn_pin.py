#!/usr/bin/env python3
"""The #1107 march at n < 0 with Delta pinned to #1098's series (notes/NEG_N.md 2.7).

From n = -124 to at least n = -72 the double-double solutions form a family of about nP dimensions along which Delta
moves freely: the centre's exclusion of x^(1-n) does not reach x_m. A free march then drifts along the family with its
predictor. Here Delta is held at #1098's series (a_0 ... a_kmax in e) and the other unknowns are solved by chord steps
(each halved up to --halve times while it raises max|F|) in the strong singular subspace (s >= --tau s_max) of the
Jacobian without Delta's column (difference step --jstep, relative). Each point's record gives, with a Jacobian at the
converged pinned state (which is also the next point's chord Jacobian):
- F: max|F| at the end. While the family is open the pinned Delta lies on it, and F reaches the residual's floor. As
  the centre's selection starts to reach x_m, F grows with the held weak coordinates' distance from the root (from
  4e-24 at n = -61.2 to 1.2e-19 at n = -52.9 on the first run, NEG_N.md 2.7);
- rDF: Delta's gain on the residual, measured from the residual itself (gain): the pinned solve repeated at
  Delta +- --dgain with the same held weak coordinates, max|F(+) - F(-)| / (2 dgain). Its resolution is about the
  residual's floor over dgain, 1e-18, where the difference Jacobian's floor is 2e-16 to 4e-15. This is the visibility
  measure;
- rD: the same part of Delta's column read off the difference Jacobian, |(1 - U_s U_s^T) J_D|; its floor is that
  Jacobian's, so it lags rDF (it stayed at 4e-16 at n = -52.9);
- n_null: the full Jacobian's singular values below --null_tol s_max (the difference formula's floor);
- dD_free: the Delta component of one free Newton step (the full Jacobian's strong subspace, s >= --tau_free s_max)
  from the pinned state.
Delta in this march is #1098's series, an input: nothing in it is a result about Delta. Its outputs are where Delta
becomes visible and the states there.

Visibility bar: Delta is visible at a point when rDF >= --vis_bar (1e-12, where the difference Jacobian resolves the
weak directions by a factor of 1e3 or more, so that a free solve can take over). The march stops at the first visible
point (why = visible), and the free solves (negn_march.py at / fix with --jstep) take over. A point is accepted at
max|F| <= --facc (1e-10: past n = -53 the held weak coordinates leave a residual that grows with the selection). A
point whose pinned solve stays above --facc, or whose start leaves the residual's domain, is retried with de halved
(the second retry from the last state, a predictor of degree 0), at most twice; then the march stops (why =
pin_fail). Every pinned solve is a row of OUT/<tag>.csv (n, rDF, rD, max|F|, the pinned Delta, ...).

--free_try: the march goes on past the visible point. From each visible point a free chord (Delta an unknown) runs in
the strong subspace of the full Jacobian, s >= --tau_f s_max (1e-14: only the floor directions held), and the march
stops at the first point whose free chord reaches max|F| <= --free_acc (why = takeover; state <tag>-free_NNNN). At the
first visible point, n = -39.76, the residual 2.5e-13 lies along a direction with s = 1.6e-9 and the Newton step along
it, 1.5e-4, is far outside the linear model (the family's curvature); the free solves wait until it is not
(notes/NEG_N.md 2.7). Each row records the free chord's max|F| and Delta (free_F, free_Delta).

--free_at E1,E2,...: no march; at each given e a free chord (as --free_try) from the src states' polynomial prediction
(degree --pdeg) with Delta set to the series, a row per e (maxF: the start's; free_F, free_Delta: the chord's end) and
the state saved as <tag>-free_NNNN when free_F <= --free_acc. For a first converged root where the selection is strong
(x_m^(1-n) well above the double-double floor), from which the free march can start.

--pin0: before the first step, a pinned solve at the start state's own e (step 0, Delta = series there), so that the
march leaves from the series' member of the family and not from the one a free march drifted to; the march stops
(why = pin0_fail) if it is not accepted.

--check STATE --shift X: one pinned solve at a stored state with Delta = Delta(state) + X, judged by the bar; exit 0 if
visible, 1 if not. The controls: an e > 0 solve (Delta determined) must pass, and a state on the n < 0 family (Delta
free, NEG_N.md 2.7) must fail.

    python3 negn_pin.py OUT --series real_D16x.json --src fix1 --e0 -0.01384 --e_stop -0.045 --de 2.5e-3 --tag pin
    python3 negn_pin.py OUT --check OUT/pts/fix1_0004_z0.npz --shift 1e-4 --tag check
"""
import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import ddarr as Q  # noqa: E402
from negn_cont import poly_predict  # noqa: E402
from negn_dd import DPS, Jac, ProblemDD  # noqa: E402
from negn_march import all_states, dd_scalar, load_state, logger, make, save_state  # noqa: E402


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


def chord(prob, z, e_dd, f, nF, fac, a):
    """chord steps with the factors fac (Delta's column dropped), each halved up to a.halve times while it raises
    max|F|, until max|F| < a.tol or a step cuts it by less than 2x"""
    Us, Ss, Vs, keep = fac
    it = 0
    for it in range(1, a.its + 1):
        if nF < a.tol:
            break
        dz = np.zeros(len(z[0]))
        dz[keep] = -(Vs @ ((Us.T @ f) / Ss))
        nF1 = np.inf
        for h in range(a.halve + 1):  # a step that raises |F| or leaves the residual's domain is halved
            z1 = Q.add(z, (dz * 0.5 ** h, np.zeros_like(dz)))
            try:
                with np.errstate(over="ignore", invalid="ignore"):
                    F1 = prob.residual(z1, e_dd)
                f1 = F1[0] + F1[1]
                nF1 = float(np.max(np.abs(f1)))
            except (ValueError, FloatingPointError, ZeroDivisionError):
                nF1 = np.inf
            if np.isfinite(nF1) and nF1 < nF:
                break
        if not np.isfinite(nF1) or nF1 >= nF:
            break
        fall = nF / nF1
        z, f, nF = z1, f1, nF1
        if fall < 2:
            break
    return z, f, nF, it


def gain(prob, z, e_dd, fac, a):
    """Delta's gain on the residual, without the Jacobian's floor: the pinned solve is repeated at Delta +- a.dgain from
    z with the same held weak coordinates (chord steps with fac), and rDF = max|F(+) - F(-)| / (2 dgain). The strong
    part of Delta's column is absorbed by the chord, so rDF is the part the problem's weak rows feel; its resolution is
    about the residual's floor over dgain (1e-26 / 1e-8)"""
    iD = prob.iD
    fs, ns = [], []
    for sg in (1.0, -1.0):
        zz = (z[0].copy(), z[1].copy())
        d = Q.add((zz[0][iD], zz[1][iD]), Q.dd(sg * a.dgain))
        zz[0][iD], zz[1][iD] = d
        F = prob.residual(zz, e_dd)
        f = F[0] + F[1]
        zz, f, nF, _ = chord(prob, zz, e_dd, f, float(np.max(np.abs(f))), fac, a)
        fs.append(f)
        ns.append(nF)
    return float(np.max(np.abs(fs[0] - fs[1]))) / (2 * a.dgain), ns


def pinned_solve(prob, jac, z, e_dd, d_pin, a, log, fac=None):
    """chord steps in the strong subspace of J without Delta's column, Delta = d_pin, from the factors fac (the last
    point's) or a fresh Jacobian; up to a.refresh fresh Jacobians. Then the diagnostics from a Jacobian at the end, and
    Delta's gain rDF (gain). Returns z, max|F|, the diagnostics and the end's factors"""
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
        z, f, nF, it = chord(prob, z, e_dd, f, nF, fac, a)
        log(json.dumps(dict(pin_chord=float(e_dd[0]), jac=r, F=nF, chord_its=it)))
        if nF < a.tol:
            break
    fac, info = jac_at(prob, jac, z, e_dd, f, a)
    info["rDF"], info["F_pm"] = gain(prob, z, e_dd, fac, a)
    return z, nF, info, fac


def free_chord(prob, jac, z, e_dd, a, log):
    """Delta an unknown: chord steps (chord) in the strong subspace of the full Jacobian, s >= a.tau_f s_max, so that
    only the floor directions are held; up to a.refresh fresh Jacobians. Returns z, max|F|"""
    z = (z[0].copy(), z[1].copy())
    F = prob.residual(z, e_dd)
    f = F[0] + F[1]
    nF = float(np.max(np.abs(f)))
    for r in range(a.refresh + 1):
        J = jac(z, e_dd)
        U, S, Vt = np.linalg.svd(J[0] + J[1], full_matrices=False)
        strong = S >= a.tau_f * S[0]
        fac = (U[:, strong], S[strong], Vt[strong].T, np.ones(len(z[0]), bool))
        z, f, nF, it = chord(prob, z, e_dd, f, nF, fac, a)
        log(json.dumps(dict(free_chord=float(e_dd[0]), jac=r, F=nF, chord_its=it, n_held=int((~strong).sum()),
                            Delta=mp.nstr(prob.delta(z), 22))))
        if nF < a.tol:
            break
    return z, nF


CSV_COLS = ["tag", "step", "accepted", "e", "n", "kr", "Delta_in", "maxF", "rDF", "rD", "vis_bar", "visible",
            "n_null", "s_max", "s_min", "dD_free", "free_F", "free_Delta", "code"]


def csv_row(path, **kw):
    new = not os.path.exists(path)
    with open(path, "a") as fh:
        if new:
            fh.write(",".join(CSV_COLS) + "\n")
        fh.write(",".join(str(kw.get(c, "")) for c in CSV_COLS) + "\n")


def code_id():
    try:
        return subprocess.run(["git", "-C", HERE, "rev-parse", "--short=8", "HEAD"], capture_output=True, text=True,
                              timeout=20).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def row(a, step, accepted, e_t, kr, d_pin, nF, info, code):
    return dict(tag=a.tag, step=step, accepted=int(accepted), e=repr(float(e_t)), n="%.6f" % (1.0 / float(e_t)),
                kr=kr, Delta_in=mp.nstr(d_pin, 22), maxF="%.3e" % nF, rDF="%.3e" % info["rDF"],
                rD="%.3e" % info["rD"], vis_bar=a.vis_bar, visible=int(info["rDF"] >= a.vis_bar), n_null=info["n_null"],
                s_max="%.3e" % info["s_max"],
                s_min="%.3e" % info["s_low"][-1], dD_free="%.3e" % info["dD_free"], code=code)


def main():
    mp.mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--series")
    ap.add_argument("--kmax", type=int, default=13)
    ap.add_argument("--src", default="fix1")
    ap.add_argument("--e0", type=float, help="start from the src state nearest this e")
    ap.add_argument("--e_stop", type=float)
    ap.add_argument("--de", type=float, default=2.5e-3)
    ap.add_argument("--pdeg", type=int, default=1)
    ap.add_argument("--jstep", type=float, default=1e-8)
    ap.add_argument("--tau", type=float, default=1e-9)
    ap.add_argument("--tau_free", type=float, default=1e-13)
    ap.add_argument("--null_tol", type=float, default=1e-14)
    ap.add_argument("--vis_bar", type=float, default=1e-12)
    ap.add_argument("--tol", type=float, default=1e-25)
    ap.add_argument("--facc", type=float, default=1e-10)
    ap.add_argument("--dgain", type=float, default=1e-8)
    ap.add_argument("--its", type=int, default=30)
    ap.add_argument("--halve", type=int, default=6)
    ap.add_argument("--refresh", type=int, default=2)
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--tag", default="pin")
    ap.add_argument("--csv", default=None)
    ap.add_argument("--check", default=None, help="one pinned solve at this stored state, judged by the bar")
    ap.add_argument("--shift", type=float, default=0.0, help="with --check: Delta(state) + shift")
    ap.add_argument("--mutate_series", type=float, default=0.0, help="control: pin to series + this")
    ap.add_argument("--pin0", action="store_true", help="first a pinned solve at the start's own e (step 0)")
    ap.add_argument("--free_try", action="store_true", help="a free chord at each visible point; stop at takeover")
    ap.add_argument("--tau_f", type=float, default=1e-14, help="the free chord's cut, relative to s_max")
    ap.add_argument("--free_acc", type=float, default=1e-20, help="takeover: the free chord's max|F| at most this")
    ap.add_argument("--free_at", default=None, help="e1,e2,...: free chords from the src states' prediction there")
    a = ap.parse_args()
    prob, cfg = make(a.out, a)
    log = logger(os.path.join(a.out, a.tag + ".jsonl"))
    csv_path = a.csv or os.path.join(a.out, a.tag + ".csv")
    code = code_id()
    iD = prob.iD
    if a.check:
        z, e_dd, kr = load_state(a.check)
        prob.kr = kr
        jac = Jac(prob, a.procs, rel=a.jstep)
        d_pin = prob.delta(z) + a.shift
        log(json.dumps(dict(check=os.path.basename(a.check), e=float(e_dd[0]), shift=a.shift, jstep=a.jstep,
                            vis_bar=a.vis_bar, code=code)))
        z, nF, info, _ = pinned_solve(prob, jac, z, e_dd, d_pin, a, log)
        jac.close()
        vis = info["rDF"] >= a.vis_bar
        log(json.dumps(dict(check_done=os.path.basename(a.check), F=nF, visible=vis, **info)))
        csv_row(csv_path, **row(a, 0, True, e_dd[0], kr, d_pin, nF, info, code))
        print("%s: rDF %.2e (rD %.2e), bar %.0e: %s" % (os.path.basename(a.check), info["rDF"], info["rD"], a.vis_bar,
                                                       "visible (PASS)" if vis else "not visible (FAIL)"))
        sys.exit(0 if vis else 1)
    A = load_series(a.series, a.kmax)
    sgn = 1.0 if a.e_stop > a.e0 else -1.0
    st = [s for s in all_states(a.out, a.src.split(",")) if sgn * (s[0] - a.e0) <= 1e-15]
    st.sort(key=lambda s: sgn * s[0])  # in the march's direction; the last is the start
    pts = [(s[0], (s[2][0][:iD + 1].copy(), s[2][1][:iD + 1].copy())) for s in st]
    log(json.dumps(dict(pin_start=os.path.basename(st[-1][1]), e=pts[-1][0], n_src=len(pts), e_stop=a.e_stop,
                        de=a.de, pdeg=a.pdeg, jstep=a.jstep, tau=a.tau, facc=a.facc, kmax=a.kmax,
                        vis_bar=a.vis_bar, mutate_series=a.mutate_series, code=code)))
    jac = Jac(prob, a.procs, rel=a.jstep)
    if a.free_at:  # free chords at given e, from the src states' polynomial prediction with Delta = series
        for k, e_req in enumerate(float(v) for v in a.free_at.split(",")):
            e_t = ProblemDD.off_resonance(e_req, pts[-1][0])
            e_dd = dd_scalar(e_t)
            prob.kr = None
            d_pin = series(A, e_t) + a.mutate_series
            r = dict(tag=a.tag, step=k + 1, e=repr(e_t), n="%.6f" % (1.0 / e_t), Delta_in=mp.nstr(d_pin, 22), code=code)
            try:
                with np.errstate(over="ignore", invalid="ignore"):
                    z0 = prob.switch_kr(Q.dd(poly_predict(pts, e_t, min(a.pdeg, len(pts) - 1))), e_dd,
                                        ProblemDD.kr_for(e_t))
                dp = Q.from_mp(d_pin)
                z0[0][iD], z0[1][iD] = float(dp[0]), float(dp[1])
                F0 = prob.residual(z0, e_dd)
                r["maxF"] = "%.3e" % float(np.max(np.abs(F0[0] + F0[1])))
                z, nF = free_chord(prob, jac, z0, e_dd, a, log)
            except (ValueError, FloatingPointError, ZeroDivisionError) as ex:  # the start left the residual's domain
                log(json.dumps(dict(free_at_fail=e_t, err=str(ex)[:120])))
                csv_row(csv_path, **dict(r, free_F="inf"))
                continue
            dz = float(np.max(np.abs((z[0] - z0[0])[:iD + 1])))
            r.update(kr=prob.kr, free_F="%.3e" % nF, free_Delta=mp.nstr(prob.delta(z), 22),
                     accepted=int(nF <= a.free_acc))
            log(json.dumps(dict(free_at=e_t, n=1.0 / e_t, F0=r.get("maxF"), F=nF, Delta=r["free_Delta"],
                                Delta_series=r["Delta_in"], dz_max=dz)))
            csv_row(csv_path, **r)
            if nF <= a.free_acc:
                save_state(a.out, a.tag + "-free", k + 1, 0, z, e_dd, prob.kr)
        jac.close()
        return

    def accepted(step, z, e_dd, d_pin, nF, info):
        """an accepted pinned point's CSV row and stop: without --free_try the march stops at the first visible point;
        with it, a free chord (free_chord) runs from each visible point, and the march stops at the first whose chord
        reaches max|F| <= --free_acc (why = takeover; its state is saved as <tag>-free)"""
        r = row(a, step, True, e_dd[0], prob.kr, d_pin, nF, info, code)
        stop = None
        if info["rDF"] >= a.vis_bar and not a.free_try:
            stop = "visible"
        elif info["rDF"] >= a.vis_bar:
            try:
                zf, nFf = free_chord(prob, jac, z, e_dd, a, log)
            except (ValueError, FloatingPointError, ZeroDivisionError) as ex:  # a Jacobian left the residual's domain
                log(json.dumps(dict(free_fail=float(e_dd[0]), err=str(ex)[:120])))
                zf, nFf = z, float("inf")
            r.update(free_F="%.3e" % nFf, free_Delta=mp.nstr(prob.delta(zf), 22))
            if nFf <= a.free_acc:
                save_state(a.out, a.tag + "-free", step, 0, zf, e_dd, prob.kr)
                stop = "takeover"
        csv_row(csv_path, **r)
        return stop

    e_cur, de, step, why, tries, fac = pts[-1][0], a.de, 0, "e_stop", 0, None
    if a.pin0:  # the start's own e first, Delta = series: the march then leaves from the series' member of the family
        z, e_dd, prob.kr = st[-1][2], st[-1][3], st[-1][4]
        d_pin = series(A, e_cur) + a.mutate_series
        z, nF, info, fac = pinned_solve(prob, jac, z, e_dd, d_pin, a, log)
        log(json.dumps(dict(pin0=e_cur, Delta_from=mp.nstr(prob.delta(st[-1][2]), 22), Delta=mp.nstr(d_pin, 22), F=nF,
                            **info)))
        if nF > a.facc:
            csv_row(csv_path, **row(a, 0, False, e_cur, prob.kr, d_pin, nF, info, code))
            why = "pin0_fail"
        else:
            save_state(a.out, a.tag, 0, 0, z, e_dd, prob.kr)
            pts = [(e_cur, (z[0][:iD + 1].copy(), z[1][:iD + 1].copy()))]
            why = accepted(0, z, e_dd, d_pin, nF, info) or why
    while why == "e_stop" and sgn * (a.e_stop - e_cur) > 1e-15:
        e_t = e_cur + sgn * de
        if sgn * (e_t - a.e_stop) > 0:
            e_t = a.e_stop
        e_t = ProblemDD.off_resonance(e_t, e_cur)
        zt = poly_predict(pts, e_t, 0 if tries > 1 else min(a.pdeg, len(pts) - 1))  # a second retry: the last state
        e_dd = dd_scalar(e_t)
        prob.kr = None
        d_pin = series(A, e_t) + a.mutate_series
        try:
            with np.errstate(over="ignore", invalid="ignore"):
                z0 = prob.switch_kr(Q.dd(zt), e_dd, ProblemDD.kr_for(e_t))
                z, nF, info, fac_new = pinned_solve(prob, jac, z0, e_dd, d_pin, a, log, fac)
        except (ValueError, FloatingPointError, ZeroDivisionError) as ex:  # the start left the residual's domain
            log(json.dumps(dict(pin_fail_start=e_t, err=str(ex)[:120])))
            nF, info = float("inf"), None
        ok = nF <= a.facc
        if info is not None and not ok:
            csv_row(csv_path, **row(a, "", False, e_t, prob.kr, d_pin, nF, info, code))
        if not ok:
            tries += 1
            log(json.dumps(dict(pin_retry=e_t, F=nF, de=de, tries=tries, **(info or {}))))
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
        log(json.dumps(dict(pin=step, e=e_t, n=1.0 / e_t, kr=prob.kr, Delta=mp.nstr(d_pin, 22), F=nF,
                            visible=info["rDF"] >= a.vis_bar, **info)))
        stop = accepted(step, z, e_dd, d_pin, nF, info)
        e_cur = e_t
        de = a.de
        if stop:
            why = stop
            break
    jac.close()
    log(json.dumps(dict(pin_end=e_cur, steps=step, why=why)))


if __name__ == "__main__":
    main()
