#!/usr/bin/env python3
"""The #1107 march (notes/NEG_N.md 2): the branch at e > 0 from an hp state, the jump across e = 0 by extrapolation in
e, the branch at e < 0 toward Delta's singularity, and Newton solves at fixed e for the pre-registered check points.

Solver negn_dd.ProblemDD (form S in P = sqrt(n) p, double-double), driver negn_cont.Branch (pseudo-arclength in e, with
e scaled by ES = 0.01 in the arclength), verdict negn_cont.classify. Every point's state goes to OUT/pts/ and its
record to OUT/<tag>.jsonl; OUT/config.json holds M, kc, ks, xm and jP (P1's Galerkin truncation, negn_dd.py; states are
stored in the truncated layout).

    python3 negn_march.py pos  OUT --state STATE.npz --M 16 --kc 220 --ks 160 --xm 0.46875 --jP 7 --e_stop 0.008
    python3 negn_march.py seed OUT --state S1.npz,S2.npz --M 16 --jP 11 --xm 0.21875 --xh 0.6875 --nsteps 12
    python3 negn_march.py jump OUT --e -0.02 [--deg 8] [--emax 0.03] [--src remesh-pos,remesh-start]
    python3 negn_march.py neg  OUT --e_stop -0.065 [--tag neg]
    python3 negn_march.py fix  OUT --e_stop -0.065 [--de 1e-3 --de_min 1e-6 --pdeg 3 --src jump --tag fix --turn]
    python3 negn_march.py at   OUT --e -0.025 [--mutate coupling] [--from TAG]
    python3 negn_march.py jumptest OUT --e 0.008 --e_lo 0.02   # the jump's extrapolation, tested at e > 0
    python3 negn_march.py hp   OUT --state S1.npz,S2.npz [--M 16 --jP 11 ...]   # fixed-e solves from hp states
    python3 negn_march.py remesh OUT NEWOUT --M 20 --kc ... --xm ... [--jP 9] [--xh 0.6875 --nsteps 5 --kt 80]
        # resample the states to another M, or carry them to another matching (with --xh, the inward Taylor steps)

Options common to all: --procs (Jacobian workers; at most 2 on the Mac), --tol (corrector tolerance on max|F|),
--jstep (the Jacobian's difference step relative to max(|z_j|, 1e-2); at n < 0, 1e-8 lowers its floor about 20-fold, NEG_N.md 2.7).
"""
import argparse
import glob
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
from negn_cont import Branch, classify, classify_fixed, fixed_march, poly_predict, turn  # noqa: E402
from negn_dd import DPS, TWO_PI, Jac, ProblemDD, load_hp_state, newton  # noqa: E402

ES = 0.01


def dd_scalar(v):
    a = Q.from_mp(mp.mpf(v))
    return (np.asarray(a[0], float), np.asarray(a[1], float))


def save_state(out, tag, step, zoom, z, e, kr):
    os.makedirs(os.path.join(out, "pts"), exist_ok=True)
    np.savez(os.path.join(out, "pts", "%s_%04d_z%d.npz" % (tag, step, zoom)), zh=z[0], zl=z[1], eh=float(e[0]),
             el=float(e[1]), kr=-1 if kr is None else kr)


def load_state(path):
    d = np.load(path)
    kr = int(d["kr"])
    return (d["zh"].copy(), d["zl"].copy()), (np.asarray(float(d["eh"])), np.asarray(float(d["el"]))), \
        (None if kr < 0 else kr)


def all_states(out, tags=None):
    res = []
    for f in sorted(glob.glob(os.path.join(out, "pts", "*.npz"))):
        tag = os.path.basename(f).rsplit("_", 2)[0]
        if tags and tag not in tags:
            continue
        z, e, kr = load_state(f)
        res.append((float(e[0]) + float(e[1]), f, z, e, kr))
    return res


def make(out, args, cfg=None):
    path = os.path.join(out, "config.json")
    if cfg is None:
        with open(path) as fh:
            cfg = json.load(fh)
    else:
        os.makedirs(out, exist_ok=True)
        with open(path, "w") as fh:
            json.dump(cfg, fh)
    prob = ProblemDD(M=cfg["M"], kc=cfg["kc"], ks=cfg["ks"], xm=cfg["xm"], mutate=getattr(args, "mutate", None),
                     jP=cfg.get("jP"), xh=cfg.get("xh"), nsteps=cfg.get("nsteps", 1), kt=cfg.get("kt", 80))
    return prob, cfg


def logger(path):
    fh = open(path, "a")

    def log(s):
        print(s, flush=True)
        fh.write(s + "\n")
        fh.flush()
    return log


def reform_hook(prob, br):
    """before each step at e < 0: switch kr when the next point's nearest even order to 1 - n differs"""
    def hook(y, t, ds):
        e = br.e_of(y)
        e_next = float(e[0]) + ds * t[-1] * ES
        kr_new = ProblemDD.kr_for(e_next)
        if kr_new == prob.kr:
            return None
        z = (y[0][:-1], y[1][:-1])
        z2 = prob.switch_kr(z, e, kr_new)
        br.log(json.dumps(dict(kr_switch=[prob.kr, kr_new], e=float(e[0]))))
        return (np.concatenate([z2[0], [y[0][-1]]]), np.concatenate([z2[1], [y[1][-1]]]))
    return hook


def cmd_pos(a):
    ed, Ds, zf = load_hp_state(a.state, a.M)
    cfg = dict(M=a.M, kc=a.kc or 220, ks=a.ks or 160, xm=a.xm or 0.46875, jP=a.jP, source=os.path.basename(a.state),
               D=Ds)
    prob, cfg = make(a.out, a, cfg)
    prob.kr = None
    log = logger(os.path.join(a.out, "pos.jsonl"))
    jac = Jac(prob, a.procs, rel=a.jstep)
    z, nF, hist = newton(prob, jac, prob.from_full(Q.dd(zf)), ed, it_max=10, tol=a.tol, log=log)
    save_state(a.out, "start", 0, 0, z, ed, None)
    br = Branch(prob, jac, ES=ES, tol=a.tol, log=log)
    recs = br.run(z, ed, ds=a.ds, steps=a.steps, sign=-1.0, e_stop=a.e_stop, ds_max=a.ds_max, zoom=0,
                  out=lambda rec, zz, ee: save_state(a.out, "pos", rec["step"], rec["zoom"], zz, ee, prob.kr))
    jac.close()
    return recs


def cmd_hp(a):
    """Newton at fixed e from each hp state in --state (comma-separated), saved with the tag hp: points on the e > 0
    branch without continuation (OUT/config.json is made from the options when absent)"""
    if os.path.exists(os.path.join(a.out, "config.json")):
        prob, cfg = make(a.out, a)
    else:
        cfg = dict(M=a.M, kc=a.kc or 220, ks=a.ks or 160, xm=a.xm or 0.46875, jP=a.jP, source="hp states")
        prob, cfg = make(a.out, a, cfg)
    log = logger(os.path.join(a.out, "hp.jsonl"))
    prob.kr = None
    jac = Jac(prob, a.procs, rel=a.jstep)
    for path in a.state.split(","):
        ed, Ds, zf = load_hp_state(path, prob.M)
        log(json.dumps(dict(hp_state=os.path.basename(path), D=Ds)))
        z, nF, hist = newton(prob, jac, prob.from_full(Q.dd(zf)), ed, it_max=a.it, tol=a.tol, log=log)
        ok = bool(np.isfinite(nF) and nF < 1e-12)  # saved with its floor F in hp.jsonl; the fit may filter by F
        if ok:
            save_state(a.out, "hp", int(round(float(ed[0]) * 1e7)), 0, z, ed, None)
        log(json.dumps(dict(hp_done=Ds, e=float(ed[0]), F=nF, Delta=mp.nstr(prob.delta(z), 22), saved=ok)))
    jac.close()


def cmd_seed(a):
    """a march folder for e < 0 seeded with hp's states in --state, resampled to M and truncated to jP but not solved
    (tag hpraw): the points the jump's polynomial is fitted to. OUT/config.json is made from the options."""
    cfg = dict(M=a.M, kc=a.kc or 260, ks=a.ks or 200, xm=a.xm or 0.21875, jP=a.jP, xh=a.xh, nsteps=a.nsteps,
               kt=a.kt, source="hp states (resampled, unsolved)")
    prob, cfg = make(a.out, a, cfg)
    for path in a.state.split(","):
        ed, Ds, zf = load_hp_state(path, prob.M)
        save_state(a.out, "hpraw", int(round(float(ed[0]) * 1e7)), 0, prob.from_full(Q.dd(zf)), ed, None)
        print("seed D %s (e %.6g) from %s" % (Ds, float(ed[0]), os.path.basename(path)), flush=True)


def fit_extrapolate(states, e_t, deg):
    es = np.array([s[0] for s in states])
    Z = np.array([s[2][0] + s[2][1] for s in states])
    c = (es - es.mean()) / (es.max() - es.min())
    ct = (e_t - es.mean()) / (es.max() - es.min())
    deg = min(deg, len(es) - 1)
    V = np.vander(c, deg + 1)
    coef, *_ = np.linalg.lstsq(V, Z, rcond=None)
    zt = np.vander(np.array([ct]), deg + 1) @ coef
    # the change between degrees deg - 1 and deg at e_t: the extrapolation's own spread
    V1 = np.vander(c, deg)
    coef1, *_ = np.linalg.lstsq(V1, Z, rcond=None)
    zt1 = np.vander(np.array([ct]), deg) @ coef1
    return zt[0], np.abs(zt[0] - zt1[0])


def cmd_jump(a):
    prob, cfg = make(a.out, a)
    log = logger(os.path.join(a.out, "jump.jsonl"))
    tags = a.src.split(",") if a.src else ["pos", "start"]
    st = [s for s in all_states(a.out, tags) if s[0] > 0 and s[0] <= a.emax]
    if ProblemDD.res_gap(a.e) < 0.1:
        sys.exit("e %g is n %g, within 0.1 of an odd n (a centre resonance): choose another e" % (a.e, 1 / a.e))
    zt, spread = fit_extrapolate(st, a.e, a.deg)
    iD = prob.iD
    log(json.dumps(dict(jump=a.e, n_fit=len(st), e_fit=[min(s[0] for s in st), max(s[0] for s in st)], deg=a.deg,
                        Delta_extrap=float(zt[iD]), Delta_spread=float(spread[iD]),
                        max_spread=float(spread.max()))))
    e = dd_scalar(a.e)
    prob.kr = None
    z = prob.switch_kr(Q.dd(zt), e, ProblemDD.kr_for(a.e))
    jac = Jac(prob, a.procs, rel=a.jstep)
    z, nF, hist = newton(prob, jac, z, e, it_max=a.it, tol=a.tol, log=log)
    jac.close()
    save_state(a.out, "jump", 0, 0, z, e, prob.kr)
    log(json.dumps(dict(jump_done=a.e, F=nF, Delta=mp.nstr(prob.delta(z), 22), kr=prob.kr)))


def cmd_jumptest(a):
    """the jump's extrapolation on known data: fit the states with e >= e_lo, extrapolate to the state nearest e,
    and report max|dz|, dDelta and the degree spread for each degree (planted truth for the jump across e = 0)"""
    prob, cfg = make(a.out, a)
    tags = a.src.split(",") if a.src else ["pos", "start"]
    st = [s_ for s_ in all_states(a.out, tags) if s_[0] > 0]
    tgt = min(st, key=lambda s_: abs(s_[0] - a.e))
    fit = [s_ for s_ in st if s_[0] >= a.e_lo]
    zt_true = tgt[2][0] + tgt[2][1]
    iD = prob.iD
    span = max(s_[0] for s_ in fit) - min(s_[0] for s_ in fit)
    print("target e %.6f; fit %d states on e [%.6f, %.6f]; reach/span %.2f" % (
        tgt[0], len(fit), min(s_[0] for s_ in fit), max(s_[0] for s_ in fit),
        (min(s_[0] for s_ in fit) - tgt[0]) / span))
    for deg in range(2, min(16, len(fit) - 1) + 1):
        zt, spread = fit_extrapolate(fit, tgt[0], deg)
        print("  deg %2d: max|dz| %.2e  dDelta %+.2e  spread max %.2e Delta %.2e" % (
            deg, np.abs(zt - zt_true).max(), zt[iD] - zt_true[iD], spread.max(), spread[iD]))


def nearest(out, e_t, tags=None):
    st = all_states(out, tags)
    return min(st, key=lambda s: abs(s[0] - e_t))


def cmd_neg(a):
    prob, cfg = make(a.out, a)
    log = logger(os.path.join(a.out, a.tag + ".jsonl"))
    src = sorted(all_states(a.out, (a.src or "jump").split(",")), key=lambda s: s[0])
    e0, f, z, e, kr = src[0]  # the most negative e among the source states
    prob.kr = kr
    log(json.dumps(dict(start=f, e=e0, kr=kr)))
    jac = Jac(prob, a.procs, rel=a.jstep)
    br = Branch(prob, jac, ES=ES, tol=a.tol, log=log)
    br.reform = reform_hook(prob, br)
    recs = br.run(z, e, ds=a.ds, steps=a.steps, sign=-1.0, e_stop=a.e_stop, ds_max=a.ds_max, zoom=8,
                  stop_after_fold=6, delta_stop=1e3,
                  out=lambda rec, zz, ee: save_state(a.out, a.tag, rec["step"], rec["zoom"], zz, ee, prob.kr))
    jac.close()
    cl = classify(recs)
    log(json.dumps(dict(classify=cl)))


def cmd_fix(a):
    """natural-parameter march in e toward --e_stop (negn_cont.fixed_march: Newton at fixed e, no arclength). The
    predictor is the polynomial in e of degree --pdeg through the last points' unknowns without W, and W is read off
    the centre series, as in the jump. With --turn, when the march stops at de_min (a fold or a singularity within
    reach), the arclength driver takes over from six points back (negn_cont.turn) to turn a fold; the verdict is
    negn_cont.classify_fixed's (a march that stops at |Delta| above --delta_stop is judged without the turn)."""
    prob, cfg = make(a.out, a)
    log = logger(os.path.join(a.out, a.tag + ".jsonl"))
    iD = prob.iD
    src = sorted(all_states(a.out, (a.src or "jump").split(",")), key=lambda s_: s_[0])
    if a.e_stop < src[0][0]:
        src = src[::-1]  # the march goes down in e: the source points in decreasing e
    pts = [(s_[0], (s_[2][0][:iD + 1].copy(), s_[2][1][:iD + 1].copy())) for s_ in src]
    log(json.dumps(dict(fix_start=a.src or "jump", n_src=len(pts), e=pts[-1][0], de=a.de, pdeg=a.pdeg,
                        e_stop=a.e_stop, facc=a.facc)))
    jac = Jac(prob, a.procs, rel=a.jstep)

    def predict(p, e_t):
        zt = poly_predict(p, e_t, a.pdeg)
        e_dd = dd_scalar(e_t)
        prob.kr = None
        return prob.switch_kr(Q.dd(zt), e_dd, ProblemDD.kr_for(e_t)), zt[iD]

    last = {}  # the full state (with W) of the last solve, saved when the march accepts it

    def newton_fn(z0, e_t):
        z, nF, hist = newton(prob, jac, z0, dd_scalar(e_t), it_max=a.it, tol=a.tol, log=log)
        last["z"] = z
        return (z[0][:iD + 1].copy(), z[1][:iD + 1].copy()), nF, hist, prob.delta(z)

    def on_point(step, zb, e_t):
        save_state(a.out, a.tag, step, 0, last["z"], dd_scalar(e_t), prob.kr)
        return dict(n=1.0 / e_t, kr=prob.kr)
    fr, why = fixed_march(newton_fn, predict, pts, a.e_stop, log, de=a.de, de_min=a.de_min, de_max=a.de_max,
                          steps=a.steps, facc=a.facc, delta_stop=a.delta_stop, on_point=on_point,
                          adjust=ProblemDD.off_resonance)
    tr, e_b = [], None
    if a.turn and why == "de_min":
        k = min(6, len(pts))
        e_b = pts[-k][0]
        prob.kr = None
        z_b = prob.switch_kr(pts[-k][1], dd_scalar(e_b), ProblemDD.kr_for(e_b))
        z_b = newton(prob, jac, z_b, dd_scalar(e_b), it_max=a.it, tol=a.tol, log=log)[0]
        br = Branch(prob, jac, ES=ES, tol=a.tol, log=log, facc=a.facc)
        br.reform = reform_hook(prob, br)
        sgn = -1.0 if a.e_stop < pts[0][0] else 1.0
        tr = turn(br, pts, why, sgn, ES, back=k, z_start=z_b, steps=a.steps, zoom=8, stop_after_fold=6,
                  delta_stop=1e3, out=lambda rec, zz, ee: save_state(a.out, a.tag + "-turn", rec["step"],
                                                                      rec["zoom"], zz, ee, prob.kr))
    if a.turn or why == "delta_stop":
        log(json.dumps(dict(classify=dict(classify_fixed(fr, tr, e_b), why=why))))
    jac.close()


def cmd_at(a):
    prob, cfg = make(a.out, a)
    if ProblemDD.res_gap(a.e) < 0.1:
        sys.exit("e %g is n %g, within 0.1 of an odd n (a centre resonance): choose another e" % (a.e, 1 / a.e))
    log = logger(os.path.join(a.out, "at.jsonl"))
    e_s, f, z, e, kr = nearest(a.out, a.e, a.src.split(",") if a.src else None)
    prob.kr = kr
    e_t = dd_scalar(a.e)
    z = prob.switch_kr(z, e, ProblemDD.kr_for(a.e))
    log(json.dumps(dict(at=a.e, start=os.path.basename(f), e_start=e_s, kr=prob.kr, mutate=a.mutate)))
    jac = Jac(prob, a.procs, rel=a.jstep)
    z, nF, hist = newton(prob, jac, z, e_t, it_max=a.it, tol=a.tol, log=log)
    jac.close()
    tag = "at" if not a.mutate else "at-" + a.mutate
    save_state(a.out, tag, int(round(-a.e * 1e5)), 0, z, e_t, prob.kr)
    log(json.dumps(dict(at_done=a.e, F=nF, Delta=mp.nstr(prob.delta(z), 22), kr=prob.kr, mutate=a.mutate)))


def resample_half(h, sign, M_out):
    """a field on the half grid (M points) with f(th + pi) = sign f(th) -> M_out points, by trigonometric interpolation
    (harmonics |k| < min(M, M_out) kept)"""
    Min = len(h)
    full = np.concatenate([h, sign * h])
    F = np.fft.fft(full)
    Nin, Nout = 2 * Min, 2 * M_out
    G = np.zeros(Nout, complex)
    for k in range(-(min(Min, M_out) - 1), min(Min, M_out)):
        G[k % Nout] = F[k % Nin] * Nout / Nin
    return np.real(np.fft.ifft(G))[:M_out]


def cmd_remesh(a):
    src_prob, cfg = make(a.out, a)
    st = all_states(a.out, a.src.split(",") if a.src else None)
    cfg2 = dict(cfg, M=a.M, kc=a.kc or cfg["kc"], ks=a.ks or cfg["ks"], xm=a.xm or cfg["xm"],
                jP=a.jP if a.jP is not None else cfg.get("jP"), remeshed_from=a.out)
    if a.xh is not None:  # the inward Taylor steps (negn_dd.ProblemDD.step_in)
        cfg2.update(xh=a.xh, nsteps=a.nsteps, kt=a.kt)
    dst_prob, cfg2 = make(a.new, a, cfg2)
    M0 = cfg["M"]
    for e_s, f, z, e, kr in st:
        tag = os.path.basename(f).rsplit("_", 2)[0]
        zf = src_prob.to_full(z)  # P1 on M0 points
        if a.M != M0:
            v = zf[0] + zf[1]
            parts = [resample_half(v[:M0], -1, a.M), resample_half(v[M0:2 * M0], 1, a.M),
                     resample_half(v[2 * M0:3 * M0], -1, a.M), v[3 * M0:3 * M0 + 1]]
            if kr is not None:
                parts.append(resample_half(v[3 * M0 + 1:4 * M0 + 1], -1, a.M))
            zf = Q.dd(np.concatenate(parts))
        save_state(a.new, "remesh-" + tag, int(round(abs(e_s) * 1e6)), 0, dst_prob.from_full(zf), e, kr)
    print("remeshed %d states to M %d in %s" % (len(st), a.M, a.new))


def cmd_radius(a):
    """the two series' radii and tails at the state nearest e (or at an extrapolated state with --deg), for choosing xm"""
    prob, cfg = make(a.out, a)
    if a.kc:
        prob.kc = a.kc
    if a.ks:
        prob.ks = a.ks
    if a.deg and a.e is not None and a.extrap:
        st = [s_ for s_ in all_states(a.out, a.src.split(",") if a.src else ["pos", "start"]) if s_[0] > 0 and
              s_[0] <= a.emax]
        zt, spread = fit_extrapolate(st, a.e, a.deg)
        e = dd_scalar(a.e)
        prob.kr = None
        z = prob.switch_kr(Q.dd(zt), e, ProblemDD.kr_for(a.e))
        src = "extrapolated deg %d" % a.deg
    else:
        e_s, f, z, e, kr = nearest(a.out, a.e, a.src.split(",") if a.src else None)
        prob.kr = kr
        src = os.path.basename(f)
    n, eq = prob.coeffs(e)
    P1, c0, Mh, Delta, W = prob.unpack(z)
    om = Q.div(TWO_PI, Delta)
    Sc = prob.centre_series(P1, c0, om, n, eq, W)
    Sh = prob.horizon_series(Mh, om, n, eq)
    ac = np.maximum(np.abs(Sc["U"][0]).max(1), np.abs(Sc["V"][0]).max(1))
    ah = np.maximum(np.abs(Sh["p"][0]).max(1), np.abs(Sh["m"][0]).max(1))
    ks_c = [k for k in (40, 80, 120, 160, 200, 240) if k <= prob.kc]
    ks_h = [k for k in (40, 80, 120, 160, 200) if k <= prob.ks]
    print("e %.6f (%s), M %d: centre radius |a_k|^(-1/k) %s; horizon %s" % (
        float(e[0]), src, prob.M, [round(float(ac[k] ** (-1.0 / k)), 3) for k in ks_c],
        [round(float(ah[k] ** (-1.0 / k)), 3) for k in ks_h]))
    for x in (0.40625, 0.4375, 0.46875, 0.5, 0.53125, 0.5625, 0.59375, 0.625, 0.65625, 0.6875):
        Pc, Mc, Cc, tc = prob.centre_eval(Sc, x)
        Ph, Mhh, Ch, th = prob.horizon_eval(Sh, 1 - x)
        d = max(np.abs(Pc[0] - Ph[0]).max(), np.abs(Mc[0] - Mhh[0]).max(), np.abs(Cc[0] - Ch[0]).max())
        lever = ((1 - x * x) / (x * x)) ** (abs(1 / float(e[0])) / 2) if e[0] < 0 else 1.0
        print("  x %.5f tail_c %.1e tail_h %.1e canc %.1e %.1e mismatch %.2e lever %.1e" % (
            x, tc, th, prob.canc_c, prob.canc_h, d, lever))


def main():
    mp.mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["pos", "jump", "neg", "fix", "at", "remesh", "radius", "jumptest",
                                         "hp", "seed"])
    ap.add_argument("out")
    ap.add_argument("new", nargs="?")
    ap.add_argument("--state")
    ap.add_argument("--M", type=int, default=16)
    ap.add_argument("--kc", type=int, default=None)
    ap.add_argument("--ks", type=int, default=None)
    ap.add_argument("--xm", type=float, default=None)
    ap.add_argument("--jP", type=int, default=None)
    ap.add_argument("--xh", type=float, default=None)
    ap.add_argument("--nsteps", type=int, default=1)
    ap.add_argument("--kt", type=int, default=80)
    ap.add_argument("--extrap", action="store_true")
    ap.add_argument("--e", type=float)
    ap.add_argument("--e_stop", type=float)
    ap.add_argument("--e_lo", type=float, default=0.02)
    ap.add_argument("--emax", type=float, default=1.0)
    ap.add_argument("--deg", type=int, default=8)
    ap.add_argument("--ds", type=float, default=0.3)
    ap.add_argument("--ds_max", type=float, default=1.0)
    ap.add_argument("--steps", type=int, default=60)
    ap.add_argument("--it", type=int, default=10)
    ap.add_argument("--tol", type=float, default=1e-24)
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--tag", default="neg")
    ap.add_argument("--src", default=None)
    ap.add_argument("--de", type=float, default=1e-3)
    ap.add_argument("--de_min", type=float, default=1e-6)
    ap.add_argument("--de_max", type=float, default=5e-3)
    ap.add_argument("--pdeg", type=int, default=3)
    ap.add_argument("--facc", type=float, default=1e-16)
    ap.add_argument("--delta_stop", type=float, default=1e3)
    ap.add_argument("--turn", action="store_true")
    ap.add_argument("--jstep", type=float, default=1e-10, help="the Jacobian's difference step, relative")
    a = ap.parse_args()
    t0 = time.time()
    {"pos": cmd_pos, "jump": cmd_jump, "neg": cmd_neg, "at": cmd_at, "remesh": cmd_remesh, "radius": cmd_radius,
     "jumptest": cmd_jumptest, "hp": cmd_hp, "fix": cmd_fix, "seed": cmd_seed}[a.cmd](a)
    print("done in %.0f s" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
