#!/usr/bin/env python3
"""The #1107 mixed solver (notes/NEG_N.md 2.9): form S with the centre side in quad-double, matched near x = 0.45.

In double-double the roots at n < 0 form a family (NEG_N.md 2.7). The centre's exclusion of x^(1-n) acts at the
matching point with the size x_m^(1-n), 2.8e-38 at n = -55.9 and x_m = 0.21875, below the residual's rounding. Here the
centre series is summed at x_c (0.21875) and carried outward by Taylor steps to x_m2 (0.453125), all in quad-double. Its
rounding along x^(1-n) at x_c, about 1e-60, grows by (x_m2/x_c)^(1-n) to at most 1e-42 at x_m2. The horizon side stays
in double-double, summed at x_h and carried inward to x_m2 (negn_dd.py), and there the selection's size is
x_m2^(1-n), 1.8e-20 at n = -55.9. The rows are negn_dd.py's at x_m2, with the resonance row formed in quad-double.
W = x_m2^kr U_kr is scaled at the matching point, as negn_dd's W is at its x_m; the double-double runs' states, whose W
is scaled at x_c, are converted on load (a state stores the x of its scaling as wx).

The quad-double centre series and steps are negn_dd.py's own code (ProblemDD.centre_series, centre_eval and
regular_series), executed a second time as a module whose array module is qdarr.py instead of ddarr.py: the equations
have one source. The unknowns and the Jacobian (negn_dd.Jac) are negn_dd's, and the march is negn_cont's fixed_march
and turn. Newton (Chord) takes only steps that lower max|F|, and the march keeps its Jacobian across points.

    python3 negn_qd.py arith [--mutate trunc]                     # C1: qdarr against mpmath at 90 digits
    python3 negn_qd.py steps --state STATE.npz [--direct_kc 260] [--mutate qdstep]   # C2: outward steps
    python3 negn_qd.py solve OUT --state STATE.npz [--ref state | --series S.json] [--mutate ...]   # C3, C5
    python3 negn_qd.py lift OUT --state ROOT.npz [--mutate ddcentre]   # C4: the Jacobian's smallest singular values
    python3 negn_qd.py cols [OUT.npz] --state STATE.npz [--cols 0,12,...] [--jstep 1e-8]  # single columns
    python3 negn_qd.py homotopy OUT --state STATE.npz [--stages 0.28125,...] [--series S.json --equil both]
    python3 negn_qd.py chordtest --equil both                     # Chord on a planted scaled problem (control: none)
    python3 negn_qd.py chordtest --nonlinear --soc 3              # a planted curved weak direction (control: --soc 0)
    python3 negn_qd.py setup OUT --state A.npz,B.npz [geometry]  # a march folder: config.json and the start states
    python3 negn_qd.py march OUT --src start --e_stop -0.065 [--series S.json --de 2.5e-4 --turn --tag march]

Geometry options: --M 16 --jP 11 --kc 260 --ks 200 --xc 0.21875 --xm2 0.453125 --xh 0.6875 --nin 6 --nout 6 --kt 80
--kto 100 (--nin 0: the horizon series summed at x_m2 itself). Mutations (controls): trunc (qdarr rounds every result
to double-double), qdstep (the sign of the omega term in the quad-double steps only), ddcentre (the centre's values at
x_c rounded to double-double before the outward steps), series (the series' Delta shifted by --series_shift, 1e-6), step and coupling
(negn_dd.py's).
"""
import argparse
import json
import os
import shutil
import sys
import time
import types

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import ddarr as Q  # noqa: E402
import qdarr as Q4  # noqa: E402
import negn_march  # noqa: E402,F401
from negn_dd import TWO_PI, Jac, ProblemDD  # noqa: E402
from negn_march import load_state, logger  # noqa: E402

mp.mp.dps = 40


def _qd_module():
    """negn_dd.py executed with qdarr as its array module Q"""
    path = os.path.join(HERE, "negn_dd.py")
    src = open(path).read()
    if src.count("import ddarr as Q  # noqa: E402") != 1:
        raise RuntimeError("negn_dd.py's import of ddarr changed; the quad-double copy cannot be made")
    src = src.replace("import ddarr as Q  # noqa: E402", "import qdarr as Q  # noqa: E402")
    mod = types.ModuleType("negn_dd_qd")
    mod.__file__ = path
    dps = mp.mp.dps
    exec(compile(src, path, "exec"), mod.__dict__)
    mp.mp.dps = dps  # the module sets 40
    mod.col = lambda a: tuple(p[:, None] for p in a)
    mod.inv_dd = Q4.inv
    mod.horner = lambda S, x, kmax: Q4.horner(tuple(p[:kmax + 1] for p in S), x)
    return mod


QM = _qd_module()


def _dyadic(v):
    return mp.mpf(v) * 2 ** 20 == int(mp.mpf(v) * 2 ** 20)


class ProblemMix(ProblemDD):
    """negn_dd.ProblemDD with the matching at xm2: centre series at xc and outward steps in quad-double, horizon side
    in double-double (summed at xh and carried inward by nin steps, or summed at xm2 when nin = 0)"""

    def __init__(self, M=16, kc=260, ks=200, xc=0.21875, xm2=0.453125, xh=0.6875, nin=6, nout=6, kt=80, kto=100,
                 jP=None, kr=None, mutate=None):
        super().__init__(M=M, kc=kc, ks=ks, xm=xm2, kr=kr, mutate=mutate, jP=jP, xh=(xh if nin else None),
                         nsteps=max(nin, 1), kt=kt)
        self.xc, self.xm2, self.kto, self.nout = float(xc), float(xm2), int(kto), int(nout)
        ho = (xm2 - xc) / nout
        if not (_dyadic(xc) and _dyadic(ho) and xm2 > xc):
            raise ValueError("need xc and (xm2 - xc)/nout multiples of 2^-20, and xm2 > xc")
        self.onodes = [xc + i * ho for i in range(nout + 1)]
        cq = object.__new__(QM.ProblemDD)
        cq.M, cq.N, cq.kc, cq.kt, cq.kr = self.M, self.N, self.kc, self.kto, None
        cq.mutate = "step" if mutate == "qdstep" else None
        with mp.workdps(90):
            Dm = QM.diff_matrix_dd(self.N)
            self.two_pi4 = Q4.from_mp(2 * mp.pi)
        blk = lambda a, i, j: tuple(p[i:i + M, j:j + M] for p in a)  # noqa: E731
        cq.Do = Q4.sub(blk(Dm, 0, 0), blk(Dm, 0, M))
        cq.De = Q4.add(blk(Dm, 0, 0), blk(Dm, 0, M))
        cq.I = Q4.qd(np.eye(M))
        cq.one = Q4.qd(np.ones(M))
        self.cq = cq

    def wscale(self, kr):
        """W = xm2^kr U_kr, the order-kr term's size at the matching point, so that the Jacobian's step in W is a step
        of that size there. Scaled at xc, the step grew by (xm2/xc)^kr out to xm2, 2.5e23 at n = -72.3"""
        return self.xm2 ** kr

    def step_out(self, P, Mf, C, om, n, eq):
        """carry (P, M, c) in quad-double from xc outward to xm2 through self.onodes; values, tail, cancellation"""
        cq, kt = self.cq, self.kto
        tail, canc = 0.0, 1.0
        for xa, xb in zip(self.onodes[:-1], self.onodes[1:]):
            S = cq.regular_series(xa, P, Mf, C, om, n, eq)
            hh = xb - xa
            vals = [Q4.horner(tuple(p[:kt + 1] for p in S[f]), hh) for f in ("P", "M", "c")]
            pw = abs(hh) ** np.arange(kt - 3, kt + 1)
            tail = max(tail, float(max(np.max(np.abs(S[f][0][kt - 3:kt + 1] * pw[:, None])) for f in ("P", "M"))))
            hk = abs(hh) ** np.arange(kt + 1)
            for f, v in zip(("P", "M"), vals[:2]):
                canc = max(canc, float((np.abs(S[f][0][:kt + 1]).T @ hk).max() / max(np.abs(v[0]).max(), 1e-300)))
            P, Mf, C = vals
        return P, Mf, C, tail, canc

    def centre_side(self, z, e, direct_kc=None):
        """the centre's (P, M, c) at xm2 in quad-double, the resonance row (quad-double) and diagnostics; with
        direct_kc, the centre series of that order summed at xm2 itself instead of the steps (check C2). The last
        result is kept: M_h does not enter it, so the Jacobian's M_h columns reuse the unperturbed state's."""
        i0, i1 = self.nP + self.M, self.iD
        key = (np.concatenate([z[0][:i0], z[0][i1:], z[1][:i0], z[1][i1:], np.atleast_1d(e[0]), np.atleast_1d(e[1])])
               .tobytes(), self.kr, direct_kc, self.mutate)
        if getattr(self, "_ckey", None) == key:
            return self._cval
        out = self._centre_side(z, e, direct_kc)
        self._ckey, self._cval = key, out
        return out

    def _centre_side(self, z, e, direct_kc=None):
        P1, c0, Mh, Delta, _ = self.unpack(z)
        e4 = Q4.from_dd((np.asarray(e[0], float), np.asarray(e[1], float)))
        n4 = Q4.div(Q4.qd(1.0), e4)
        eq4 = e4 if self.mutate != "coupling" else tuple(np.abs(p) if i == 0 else np.sign(e4[0]) * p
                                                         for i, p in enumerate(e4))
        om4 = Q4.div(self.two_pi4, Q4.from_dd(Delta))
        W4 = None
        if self.kr is not None:
            iD, M = self.iD, self.M
            W4 = Q4.scale(Q4.from_dd((z[0][iD + 1:iD + 1 + M], z[1][iD + 1:iD + 1 + M])), 1.0 / self.wscale(self.kr))
        c04 = Q4.from_dd(c0)
        cq = self.cq
        cq.kr = self.kr
        kc0 = cq.kc
        if direct_kc:
            cq.kc = direct_kc
        try:
            Sc = cq.centre_series(Q4.from_dd(P1), c04, om4, n4, eq4, W4)
            if direct_kc:
                Pc, Mc, Cc, tail_c = cq.centre_eval(Sc, self.onodes[-1])
                tail_o, canc_o = 0.0, 1.0
            else:
                Pc, Mc, Cc, tail_c = cq.centre_eval(Sc, self.xc)
                if self.mutate == "ddcentre":
                    Pc, Mc, Cc = (Q4.from_dd(Q4.to_dd(v)) for v in (Pc, Mc, Cc))
                Pc, Mc, Cc, tail_o, canc_o = self.step_out(Pc, Mc, Cc, om4, n4, eq4)
        finally:
            cq.kc = kc0
        rW = None
        if self.kr is not None:
            krn4 = Q4.add(n4, Q4.qd(self.kr - 1.0))
            rW = Q4.scale(Q4.sub(Q4.mul(Q4.mul(c04, krn4), W4), Sc["res"]), self.wscale(self.kr))
        dg = dict(tail_c=tail_c, canc_c=cq.canc_c, tail_o=tail_o, canc_o=canc_o)
        return (Pc, Mc, Cc), rW, dg

    def residual(self, z, e, diag=False):
        n, eq = self.coeffs(e)
        P1, c0, Mh, Delta, _ = self.unpack(z)
        (Pc, Mc, Cc), rW, dgc = self.centre_side(z, e)
        Pc, Mc, Cc = (Q4.to_dd(v) for v in (Pc, Mc, Cc))
        om = Q.div(TWO_PI, Delta)
        Sh = self.horizon_series(Mh, om, n, eq)
        Ph, Mhh, Ch, tail_h = self.horizon_eval(Sh, self.uh)
        if self.xh is not None:
            Ph, Mhh, Ch = self.step_in(Ph, Mhh, Ch, om, n, eq)
        M = self.M
        h = lambda a: (a[0][:M], a[1][:M])  # noqa: E731
        rP = h(Q.sub(Pc, Ph))
        if self.jP is not None:
            rP = Q.matvec(self.BT, rP)
        rows = [rP, h(Q.sub(Mc, Mhh)), h(Q.sub(Cc, Ch))]
        ph = Q.tsum(Q.mul(P1, self.sin))
        rows.append((np.atleast_1d(ph[0]), np.atleast_1d(ph[1])))
        if rW is not None:
            rows.append(h(Q4.to_dd(rW)))
        F = (np.concatenate([r[0] for r in rows]), np.concatenate([r[1] for r in rows]))
        if diag:
            dg = dict(dgc, tail_h=tail_h, canc_h=self.canc_h)
            if self.xh is not None:
                dg.update(tail_r=self.tail_r, canc_r=self.canc_r)
            return F, dg
        return F


GEOM = dict(M=16, jP=11, kc=260, ks=200, xc=0.21875, xm2=0.453125, xh=0.6875, nin=6, nout=6, kt=80, kto=100)
WX_DD = 0.21875  # the x_m of the double-double runs, at which their states' W is scaled


def to_mix(prob, path, z, kr, wx=None):
    """z of the state at path with W rescaled to prob's scaling (wscale); the state's own scaling is its key wx, or
    for a state without it (the double-double runs') the argument wx, by default WX_DD"""
    with np.load(path) as d:
        wx0 = float(d["wx"]) if "wx" in d.files else (WX_DD if wx is None else wx)
    return rescale_w(prob, z, kr, wx0)


def rescale_w(prob, z, kr, wx0):
    """z with W scaled at wx0 -> z with W in prob's scaling (wscale)"""
    if kr is None or wx0 ** kr == prob.wscale(kr):
        return z
    iD, M = prob.iD, prob.M
    W = (z[0][iD + 1:iD + 1 + M], z[1][iD + 1:iD + 1 + M])
    U = Q.scale(W, 1.0 / wx0 ** kr)  # U_kr, read as the run that stored it read it (negn_dd.ProblemDD.unpack)
    W1 = Q.div(U, Q.dd(1.0 / prob.wscale(kr)))
    return (np.concatenate([z[0][:iD + 1], W1[0]]), np.concatenate([z[1][:iD + 1], W1[1]]))


def save_mix(out, tag, step, zoom, z, e, kr, wx):
    """negn_march.save_state's file with the x of W's scaling (wx)"""
    os.makedirs(os.path.join(out, "pts"), exist_ok=True)
    np.savez(os.path.join(out, "pts", "%s_%04d_z%d.npz" % (tag, step, zoom)), zh=z[0], zl=z[1], eh=float(e[0]),
             el=float(e[1]), kr=-1 if kr is None else kr, wx=wx)


def geom_args(ap):
    for k, v in GEOM.items():
        ap.add_argument("--" + k, type=type(v), default=v)


def make_mix(out, args, cfg=None):
    """negn_march.make for a folder whose config has xm2 (this problem); otherwise negn_march's own"""
    path = os.path.join(out, "config.json")
    if cfg is None:
        with open(path) as fh:
            cfg = json.load(fh)
    else:
        os.makedirs(out, exist_ok=True)
        with open(path, "w") as fh:
            json.dump(cfg, fh)
    if "xm2" not in cfg:
        return _make_dd(out, args, cfg)
    prob = ProblemMix(**{k: cfg[k] for k in GEOM}, mutate=getattr(args, "mutate", None))
    return prob, cfg


_make_dd = negn_march.make


def code_id():
    try:
        import subprocess
        r = subprocess.run(["git", "-C", HERE, "log", "-1", "--format=%h"], capture_output=True, text=True)
        return r.stdout.strip()
    except OSError:
        return "?"


class JacMix(Jac):
    """negn_dd.Jac with a relative step of its own for the c0 block: at n < 0 those columns' central differences are
    truncation-limited (at n = -72.3 their error falls 100x for a 10x smaller step, 2.2e-7 at 1e-8), while the other
    blocks' are rounding-limited (max|F|'s noise there is about 5e-24, I1107-dh610/step3/qd/cols/jstep_*)"""

    def __init__(self, prob, procs=1, rel=1e-10, rel_c0=None):
        super().__init__(prob, procs, rel)
        self.rel_c0 = rel_c0

    def steps(self, z, e):
        hz, he = super().steps(z, e)
        if self.rel_c0:
            i0, i1 = self.prob.nP, self.prob.nP + self.prob.M
            hz = hz.copy()
            hz[i0:i1] = self.rel_c0 * np.maximum(np.abs(z[0][i0:i1]), 1e-2)
        return hz, he


# ---- C1: the arithmetic ----------------------------------------------------------------------------------------------
def cmd_arith(a):
    Q4.TRUNC = a.mutate == "trunc"
    rng = np.random.default_rng(1)
    worst = {}
    with mp.workdps(90):
        def rnd(shape, lo=-3, hi=3):
            v = np.empty(shape, dtype=object)
            for idx in np.ndindex(*shape):
                v[idx] = mp.mpf(rng.standard_normal()) * mp.mpf(10) ** int(rng.integers(lo, hi)) * \
                    (1 + mp.mpf(rng.standard_normal()) / 2 ** 60 + mp.mpf(rng.standard_normal()) / 2 ** 130)
            return v, Q4.from_mp(v.tolist())

        def rel(q, want):
            got = Q4.to_mp(q)
            return max(abs(g - w) / abs(w) for g, w in zip(got, np.ravel(want)))
        a1, A1 = rnd((5, 16))
        b1, B1 = rnd((5, 16))
        worst["add"] = rel(Q4.add(A1, B1), a1 + b1)
        worst["sub"] = rel(Q4.sub(A1, B1), a1 - b1)
        worst["mul"] = rel(Q4.mul(A1, B1), a1 * b1)
        worst["div"] = rel(Q4.div(A1, B1), a1 / b1)
        worst["tsum"] = rel(Q4.tsum(A1), a1.sum(axis=0))
        # cancellation: b = -a (1 + d), d about 1e-20, then a product; errors relative to |a| and |a c|
        d1, D1 = rnd((5, 16), -21, -19)
        nb = -a1 * (1 + d1)
        NB = Q4.from_mp(nb.tolist())
        s1 = Q4.add(A1, NB)
        worst["cancel"] = max(abs(g - w) / abs(x) for g, w, x in zip(Q4.to_mp(s1), np.ravel(a1 + nb), np.ravel(a1)))
        worst["cancel_mul"] = max(abs(g - w) / abs(x * y) for g, w, x, y in
                                  zip(Q4.to_mp(Q4.mul(s1, B1)), np.ravel((a1 + nb) * b1), np.ravel(a1), np.ravel(b1)))
        m, Mq = rnd((16, 16), 0, 1)
        v, Vq = rnd((16,), 0, 1)
        Am, vm = mp.matrix(m.tolist()), mp.matrix(v.tolist())
        worst["matvec"] = rel(Q4.matvec(Mq, Vq), list(Am * vm))
        worst["solve"] = rel(Q4.solve(Mq, Vq), list(mp.lu_solve(Am, vm)))
        worst["inv"] = rel(Q4.inv(Mq), [x for x in (Am ** -1)])
        S, Sq = rnd((40, 4), 0, 1)
        t = mp.mpf("0.375")
        worst["horner"] = rel(Q4.horner(Sq, 0.375), [sum(S[k, j] * t ** k for k in range(40)) for j in range(4)])
    bar = 1e-60
    ok = all(float(w) <= bar for w in worst.values())
    for k, w in worst.items():
        print("%-7s worst relative error %.2e" % (k, float(w)))
    print("C1 arith (bar %.0e, mutate %s): %s" % (bar, a.mutate, "PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


# ---- C2: the outward steps -------------------------------------------------------------------------------------------
def cmd_steps(a):
    z, e, kr = load_state(a.state)
    kw = {k: getattr(a, k) for k in GEOM}
    prob = ProblemMix(**kw, kr=kr, mutate=a.mutate)
    z = to_mix(prob, a.state, z, kr, a.wx)
    t0 = time.time()
    (P, Mf, C), _, dg = prob.centre_side(z, e)
    sec = time.time() - t0
    if a.direct_kc:
        ref = prob.centre_side(z, e, direct_kc=a.direct_kc)[0]
        how = "centre series of order %d summed at xm2" % a.direct_kc
    else:
        kw2 = dict(kw, nout=2 * a.nout)
        ref = ProblemMix(**kw2, kr=kr, mutate=None if a.mutate == "qdstep" else a.mutate).centre_side(z, e)[0]
        how = "%d steps (h/2)" % (2 * a.nout)
    d = 0.0
    for x, y in zip((P, Mf, C), ref):
        if not all(np.all(np.isfinite(p)) for p in x + y):  # a diverged step: max() would drop its NaNs
            d = np.inf
            break
        diff = Q4.to_mp(Q4.sub(x, y))
        size = max(abs(v) for v in Q4.to_mp(y))
        d = max(d, float(max(abs(v) for v in diff) / size))
    ee = float(e[0]) + float(e[1])
    print(json.dumps(dict(state=os.path.basename(a.state), e=ee, n=1 / ee, kr=kr, against=how, rel_diff=d,
                          sec=round(sec, 1),
                          **dg, mutate=a.mutate)))
    ok = d <= a.bar
    print("C2 steps (bar %.0e): %s" % (a.bar, "PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


# ---- C3 / C5: a Newton solve at the state's e ------------------------------------------------------------------------
def cmd_solve(a):
    z, e, kr = load_state(a.state)
    kw = {k: getattr(a, k) for k in GEOM}
    prob, cfg = make_mix(a.out, a, dict(kw, xm2=a.xm2, source=os.path.basename(a.state)))
    prob.kr = kr
    z = to_mix(prob, a.state, z, kr, a.wx)
    log = logger(os.path.join(a.out, a.tag + ".jsonl"))
    ee = float(e[0]) + float(e[1])
    d0 = prob.delta(z)
    F0, dg0 = prob.residual(z, e, diag=True)
    log(json.dumps(dict(start=a.state, e=ee, n=1 / ee, kr=kr, Delta_start=mp.nstr(d0, 22), code=code_id(),
                        mutate=a.mutate, F_start=float(np.max(np.abs(F0[0] + F0[1]))), **dg0)))
    if a.judge_only:  # judge the stored state as it is (a root of an earlier solve)
        z1, nF, d0 = z, float(np.max(np.abs(F0[0] + F0[1]))), mp.mpf(a.ref) if a.ref not in (None, "state") else d0
    else:
        jac = JacMix(prob, a.procs, rel=a.jstep, rel_c0=a.jstep_c0)
        z1, nF, hist = Chord(prob, jac, log, tol=a.tol, tau=a.tau, refresh=a.it, equil=a.equil, soc=a.soc,
                             tau_soc=a.tau_soc, strict10=a.strict10,
                             jac_dir=os.path.join(a.out, "jac_" + a.tag) if a.save_jac else None)(z, e)
        jac.close()
        save_mix(a.out, a.tag, 0, 0, z1, e, prob.kr, prob.xm2)
    F, dg = prob.residual(z1, e, diag=True)
    d1 = prob.delta(z1)
    rec = dict(result=dict(e=ee, F=nF, Delta=mp.nstr(d1, 22), dDelta=float(d1 - d0), **dg))
    ok = (nF <= a.facc and dg["tail_h"] <= a.tail_bar and dg.get("tail_r", 0.0) <= a.tail_bar
          and dg["tail_o"] <= a.tail_o_bar)
    why = []
    if a.ref is not None:  # C3: against a double-double solve of the same state (its own Delta)
        dref = mp.mpf(a.ref) if a.ref != "state" else d0
        rec["result"]["minus_ref"] = float(d1 - dref)
        ok = ok and abs(d1 - dref) <= a.dbar
        why.append("|Delta - ref| %.2e (bar %.0e)" % (abs(float(d1 - dref)), a.dbar))
    if a.series:  # C5: against #1098's series
        from negn_pin import load_series, series
        A = load_series(a.series, 13)
        s = series(A, ee) + (mp.mpf(a.series_shift) if a.mutate == "series" else 0)
        rec["result"]["minus_series"] = float(d1 - s)
        ok = ok and abs(d1 - s) <= a.dbar
        why.append("|Delta - series| %.2e (bar %.0e)" % (abs(float(d1 - s)), a.dbar))
    log(json.dumps(rec))
    print("max|F| %.2e (bar %.0e), tails h %.1e r %.1e (bar %.0e) o %.1e (bar %.0e); %s: %s" % (
        nF, a.facc, dg["tail_h"], dg.get("tail_r", 0.0), a.tail_bar, dg["tail_o"], a.tail_o_bar, "; ".join(why),
        "PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


# ---- C4: the family lifted -------------------------------------------------------------------------------------------
def cmd_lift(a):
    z, e, kr = load_state(a.state)
    kw = {k: getattr(a, k) for k in GEOM}
    prob = ProblemMix(**kw, kr=kr, mutate=a.mutate)
    z = to_mix(prob, a.state, z, kr, a.wx)
    jac = JacMix(prob, a.procs, rel=a.jstep, rel_c0=a.jstep_c0)
    t0 = time.time()
    F, dg = prob.residual(z, e, diag=True)
    if float(np.max(np.abs(F[0] + F[1]))) > a.fbar:  # not a root of this problem: the Jacobian would say nothing
        J = (np.ones((1, 1)), np.zeros((1, 1)))
    else:
        J = jac(z, e)
    jac.close()
    s = np.linalg.svd(J[0] + J[1], compute_uv=False)
    rel = s / s[0]
    nlow = int((rel < a.floor).sum())
    ee = float(e[0]) + float(e[1])
    os.makedirs(a.out, exist_ok=True)
    rec = dict(state=os.path.basename(a.state), e=ee, n=1 / ee, kr=kr, F=float(np.max(np.abs(F[0] + F[1]))),
               s_max=float(s[0]), s_low=[float(v) for v in s[-14:]], n_below=nlow, floor=a.floor,
               sec=round(time.time() - t0),
               mutate=a.mutate, code=code_id(), jac_formed=J[0].shape[0] > 1, **dg)
    with open(os.path.join(a.out, a.tag + ".jsonl"), "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    print(json.dumps(rec))
    ok = nlow == 0 and rec["F"] <= a.fbar
    print("C4 lift: %d singular values below %.0e s_max, max|F| at the root %.1e (bar %.0e): %s" % (
        nlow, a.floor, rec["F"], a.fbar, "PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


# ---- the homotopy in the matching point ------------------------------------------------------------------------------
def stage_geom(xm2, xc, xh):
    """outward and inward step counts for a matching point xm2: steps of 1/32, or of 1/64 where 1/32 does not divide"""
    for den in (32, 64, 128):
        no, ni = (xm2 - xc) * den, (xh - xm2) * den
        if no == int(no) and ni == int(ni) and no >= 1 and ni >= 1:
            return int(no), int(ni)
    raise ValueError("no step of 1/32 to 1/128 divides x_m2 %g - x_c and x_h - x_m2" % xm2)


def cmd_homotopy(a):
    """amendment 12's fallback: the matching point moved outward from near x_c in stages (--stages, x_m2 values with
    optional :nout:nin), each solved by the Chord from the previous stage's root, from a stored state (a double-double
    one: its W is scaled at x_c). Each stage's root is OUT/pts/<tag>_<stage>_z0.npz and its record a line of
    OUT/<tag>.jsonl; the run stops at a stage whose max|F| is above --stage_bar. With --dry, only the stored state's
    max|F| at each stage's geometry, without Newton: how its mismatch grows with x_m2"""
    z, e, kr = load_state(a.state)
    with np.load(a.state) as d:
        wx = float(d["wx"]) if "wx" in d.files else (WX_DD if a.wx is None else a.wx)
    if not a.dry:
        os.makedirs(a.out, exist_ok=True)
    log = logger(os.path.join(a.out, a.tag + ".jsonl")) if not a.dry else (lambda s_: None)
    ee = float(e[0]) + float(e[1])
    A = None
    if a.series:
        from negn_pin import load_series, series
        A = load_series(a.series, 13)
    log(json.dumps(dict(homotopy=a.state, e=ee, n=1 / ee, kr=kr, stages=a.stages, equil=a.equil, tau=a.tau,
                        code=code_id(), mutate=a.mutate)))
    ok = True
    for i, st in enumerate(a.stages.split(",")):
        parts = st.split(":")
        xm2 = float(parts[0])
        nout, nin = (int(parts[1]), int(parts[2])) if len(parts) == 3 else stage_geom(xm2, a.xc, a.xh)
        kw = dict({k: getattr(a, k) for k in GEOM}, xm2=xm2, nout=nout, nin=nin)
        prob = ProblemMix(**kw, kr=kr, mutate=a.mutate)
        z = rescale_w(prob, z, kr, wx)
        wx = xm2
        t0 = time.time()
        F0, dg0 = prob.residual(z, e, diag=True)
        if a.dry:
            print(json.dumps(dict(stage=i, xm2=xm2, nout=nout, nin=nin, F=float(np.max(np.abs(F0[0] + F0[1]))),
                                  x_pow=xm2 ** (1 - 1 / ee), sec=round(time.time() - t0, 1), **dg0)), flush=True)
            continue
        jac = JacMix(prob, a.procs, rel=a.jstep, rel_c0=a.jstep_c0)
        z, nF, hist = Chord(prob, jac, log, tol=a.tol, tau=a.tau, refresh=a.it, equil=a.equil, soc=a.soc,
                            tau_soc=a.tau_soc)(z, e)
        jac.close()
        save_mix(a.out, a.tag, i, 0, z, e, kr, xm2)
        d1 = prob.delta(z)
        rec = dict(stage=i, xm2=xm2, nout=nout, nin=nin, F_start=float(np.max(np.abs(F0[0] + F0[1]))), F=nF,
                   Delta=mp.nstr(d1, 22), sec=round(time.time() - t0),
                   **{k: v for k, v in hist[-1].items() if k not in ("phase", "F")})
        if A is not None:
            rec["minus_series"] = float(d1 - series(A, ee))
        log(json.dumps(rec))
        print(json.dumps(rec), flush=True)
        if nF > a.stage_bar:
            ok = False
            break
    if a.dry:
        sys.exit(0)
    print("homotopy: %s" % ("every stage reached max|F| <= %.0e" % a.stage_bar if ok else "stopped at stage %d" % i))
    sys.exit(0 if ok else 1)


# ---- the Chord on a planted linear problem ---------------------------------------------------------------------------
def cmd_chordtest(a):
    """A z = b with A = R A0 C, rows and columns scaled over 15 decades (condition about 1e26), from z = 0: PASS if
    the Chord with --equil recovers z to 1e-10 relative; --equil none is the control (its SVD holds directions).
    --nonlinear: F = (z1 + w^2, 1e-6 (w - 1)) from (0, 0), a weakly determined direction w whose root is far along a
    curve: PASS if the Chord with --soc reaches max|F| 1e-12 at the root (-1, 1); --soc 0 (halving only) is the
    control"""
    if a.nonlinear:
        class NL:
            iD = 1

            def residual(self, z, e, diag=False):
                F = (np.array([z[0][0] + z[0][1] ** 2, 1e-6 * (z[0][1] - 1.0)]), np.zeros(2))
                return (F, {}) if diag else F

        def jnl(z, e):
            return (np.array([[1.0, 2 * z[0][1]], [0.0, 1e-6]]), np.zeros((2, 2)))
        ch = Chord(NL(), jnl, lambda s_: None, tol=1e-12, tau=a.tau, refresh=20, soc=a.soc, tau_soc=a.tau_soc,
                   strict10=a.strict10)
        z, nF, _ = ch((np.zeros(2), np.zeros(2)), (np.array(0.0), np.array(0.0)))
        ok = nF <= 1e-12 and abs(z[0][0] + 1) < 1e-9 and abs(z[0][1] - 1) < 1e-9
        print("chordtest nonlinear soc %d: max|F| %.1e at (%.9g, %.9g), root (-1, 1) (bar 1e-12): %s" % (
            a.soc, nF, z[0][0], z[0][1], "PASS" if ok else "FAIL"))
        sys.exit(0 if ok else 1)
    rng = np.random.default_rng(3)
    n = 12
    R, C = 10.0 ** rng.uniform(-6, 9, n), 10.0 ** rng.uniform(-6, 9, n)
    A = R[:, None] * rng.standard_normal((n, n)) * C[None, :]
    x = rng.standard_normal(n) / C
    b = A @ x

    class Lin:
        iD = 0

        def residual(self, z, e, diag=False):
            F = (A @ z[0] - b, np.zeros(n))
            return (F, {}) if diag else F
    ch = Chord(Lin(), lambda z, e: (A.copy(), np.zeros_like(A)), lambda s_: None, tol=0.0, tau=a.tau, equil=a.equil,
               strict10=a.strict10)
    z, nF, _ = ch((np.zeros(n), np.zeros(n)), (np.array(0.0), np.array(0.0)))
    err = float(np.max(np.abs(z[0] - x) / np.abs(x)))
    ok = err <= 1e-10
    print("chordtest equil %s: cond %.1e, held %d, relative error %.1e (bar 1e-10): %s" % (
        a.equil, np.linalg.cond(A), n - ch.fac[1].size, err, "PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


# ---- single Jacobian columns -----------------------------------------------------------------------------------------
def cmd_cols(a):
    """central differences of the residual in single unknowns, with negn_dd.Jac's steps: whether each is finite and
    its size. Default: the first of each block (P1, c0, M_h), Delta, and the first and last of W"""
    z, e, kr = load_state(a.state)
    kw = {k: getattr(a, k) for k in GEOM}
    prob = ProblemMix(**kw, kr=kr, mutate=a.mutate)
    z = to_mix(prob, a.state, z, kr, a.wx)
    iD, M, nP = prob.iD, prob.M, prob.nP
    names = {0: "P1[0]", nP: "c0[0]", nP + M: "Mh[0]", iD: "Delta"}
    if kr is not None:
        names.update({iD + 1: "W[0]", iD + M: "W[%d]" % (M - 1)})
    js = [int(j) for j in a.cols.split(",")] if a.cols else sorted(names)
    hz, _ = JacMix(prob, 1, rel=a.jstep, rel_c0=a.jstep_c0).steps(z, e)
    F0 = prob.residual(z, e)
    ee = float(e[0]) + float(e[1])
    print(json.dumps(dict(state=os.path.basename(a.state), e=ee, n=1 / ee, kr=kr, code=code_id(), mutate=a.mutate,
                          F0=float(np.max(np.abs(F0[0] + F0[1]))))))
    nbad, keep = 0, []
    for j in js:
        out = []
        for sgn in (1.0, -1.0):
            z1 = (z[0].copy(), z[1].copy())
            z1[0][j], z1[1][j] = Q.add((z1[0][j], z1[1][j]), Q.dd(sgn * hz[j]))
            with np.errstate(over="ignore", invalid="ignore"):
                F1 = prob.residual(z1, e)
            out.append(F1[0] + F1[1])
        c = (out[0] - out[1]) / (2 * hz[j])
        keep.append(c)
        fin = bool(np.all(np.isfinite(c)))
        nbad += not fin
        print(json.dumps(dict(col=j, name=names.get(j, "z[%d]" % j), z=float(z[0][j]), h=float(hz[j]), finite=fin,
                              norm=float(np.max(np.abs(c))) if fin else None,
                              n_nonfinite=int((~np.isfinite(c)).sum()))), flush=True)
    if a.out:  # the columns themselves, to compare steps
        np.savez(a.out, cols=np.array(keep).T, js=np.array(js), h=np.array([hz[j] for j in js]), jstep=a.jstep)
    print("cols: %d of %d non-finite" % (nbad, len(js)))
    sys.exit(1 if nbad else 0)


# ---- the march -------------------------------------------------------------------------------------------------------
class Chord:
    """Newton at fixed e that keeps the last Jacobian's SVD across the march's points: chord steps in its strong
    subspace (s >= tau s_max), a fresh Jacobian when a step cuts max|F| by less than `cut` (at most `refresh` per
    solve), and the stop at the floor (AGENTS.md): a full step with a fresh Jacobian that cuts max|F| by less than 10x.
    A step is taken only if it lowers max|F|; a fresh Jacobian's step is halved up to `halve` times until it does.
    equil "rows" or "both" divides J's rows (then columns) by their largest entries before the SVD, so that the strong
    subspace does not depend on the rows' and unknowns' units; jac_dir keeps every Jacobian (npz).
    strict10: any fresh Jacobian's step, damped or not, that cuts max|F| less than 10x ends the solve (AGENTS.md).
    soc > 0: a fresh Jacobian's full step that raises max|F| is followed by up to soc chord corrections in the
    subspace s >= tau_soc s_max, and taken if they bring max|F| below the start (a second-order correction, Fletcher
    1982): a step along a weakly determined, curved direction leaves the strong rows at second order, which the
    corrections remove, while halving the step cannot reach a root that far along it."""

    def __init__(self, prob, jac, log, tol=1e-26, tau=1e-14, cut=4.0, refresh=3, it_max=40, halve=6, equil="none",
                 jac_dir=None, soc=0, tau_soc=1e-10, strict10=False):
        self.soc, self.tau_soc, self.strict10 = soc, tau_soc, strict10
        self.prob, self.jac, self.log = prob, jac, log
        self.tol, self.tau, self.cut, self.refresh, self.it_max, self.halve = tol, tau, cut, refresh, it_max, halve
        self.equil, self.jac_dir, self.n_jac = equil, jac_dir, 0
        self.fac = None

    def factor(self, z, e):
        t0 = time.time()
        J = self.jac(z, e)
        if self.jac_dir:
            os.makedirs(self.jac_dir, exist_ok=True)
            np.savez(os.path.join(self.jac_dir, "jac_%02d.npz" % self.n_jac), Jh=J[0], Jl=J[1], zh=z[0], zl=z[1],
                     eh=float(e[0]), el=float(e[1]))
        self.n_jac += 1
        bad = np.where(~np.all(np.isfinite(J[0] + J[1]), axis=0))[0]
        if len(bad):  # numpy's SVD only says it did not converge
            self.log(json.dumps(dict(jac=float(e[0]), nonfinite_cols=[int(j) for j in bad])))
            raise ValueError("non-finite Jacobian columns %s" % list(bad))
        Jf = J[0] + J[1]
        r = np.ones(Jf.shape[0])
        c = np.ones(Jf.shape[1])
        if self.equil in ("rows", "both"):
            r = np.max(np.abs(Jf), axis=1)
        if self.equil == "both":
            c = np.max(np.abs(Jf / r[:, None]), axis=0)
        r[r == 0], c[c == 0] = 1.0, 1.0
        U, S, Vt = np.linalg.svd(Jf / r[:, None] / c[None, :], full_matrices=False)
        strong = S >= self.tau * S[0]
        self.fac = (U[:, strong], S[strong], Vt[strong].T, r, c)
        hard = S >= self.tau_soc * S[0]
        self.fac_soc = (U[:, hard], S[hard], Vt[hard].T, r, c)
        self.log(json.dumps(dict(jac=float(e[0]), sec=round(time.time() - t0), s_max=float(S[0]),
                                 s_low=[float(v) for v in S[-4:]], n_held=int((~strong).sum()), equil=self.equil)))

    def corrected(self, z, dz, e, nF):
        """the full step dz from z, then chord corrections in the s >= tau_soc s_max subspace while they lower max|F|;
        (z1, max|F| at z1, corrections taken, 1.0) if it ends below nF, else (z, inf, corrections tried, 1.0)"""
        U, S, V, r, c = self.fac_soc
        z1 = Q.add(z, (dz, np.zeros_like(dz)))
        nF1, k = np.inf, 0
        with np.errstate(over="ignore", invalid="ignore"):
            try:
                F1 = self.prob.residual(z1, e)
                nF1 = float(np.max(np.abs(F1[0] + F1[1])))
                for k in range(1, self.soc + 1):
                    f1 = F1[0] + F1[1]
                    d = -(V @ ((U.T @ (f1 / r)) / S)) / c
                    z2 = Q.add(z1, (d, np.zeros_like(d)))
                    F2 = self.prob.residual(z2, e)
                    nF2 = float(np.max(np.abs(F2[0] + F2[1])))
                    if not (np.isfinite(nF2) and nF2 < nF1):
                        k -= 1
                        break
                    z1, F1, nF1 = z2, F2, nF2
            except (ValueError, FloatingPointError, ZeroDivisionError):
                nF1 = np.inf
        if np.isfinite(nF1) and nF1 < nF:
            return z1, nF1, k, 1.0
        return z, np.inf, k, 1.0

    def __call__(self, z, e):
        prob = self.prob
        hist = []
        F = prob.residual(z, e)
        f = F[0] + F[1]
        nF = float(np.max(np.abs(f)))
        if not np.isfinite(nF):
            raise ValueError("non-finite residual at the start")
        fresh = self.fac is None
        if fresh:
            self.factor(z, e)
        n_ref = int(fresh)
        for it in range(self.it_max):
            if nF < self.tol:
                break
            U, S, V, r, c = self.fac
            dz = -(V @ ((U.T @ (f / r)) / S)) / c
            for h in range(self.halve + 1 if fresh else 1):  # damping only on a fresh Jacobian's step
                lam = 0.5 ** h
                z1 = Q.add(z, (lam * dz, np.zeros_like(dz)))
                with np.errstate(over="ignore", invalid="ignore"):
                    try:
                        F1 = prob.residual(z1, e)
                        nF1 = float(np.max(np.abs(F1[0] + F1[1])))
                    except (ValueError, FloatingPointError, ZeroDivisionError):
                        nF1 = np.inf
                if np.isfinite(nF1) and nF1 < nF:
                    break
            n_soc = 0
            if fresh and self.soc and not (np.isfinite(nF1) and nF1 < nF):
                z1, nF1, n_soc, lam = self.corrected(z, dz, e, nF)
            better = bool(np.isfinite(nF1) and nF1 < nF)
            fall = nF / nF1 if better and nF1 > 0 else (np.inf if better else 0.0)
            hist.append(dict(phase=2 if fresh else 1, it=it, F=nF, F1=nF1, lam=lam, dz=float(np.max(np.abs(dz))),
                             Delta=float(z1[0][prob.iD]), soc=n_soc))
            self.log(json.dumps(hist[-1]))
            if better:
                F1 = prob.residual(z1, e) if n_soc else F1
                z, f, nF = z1, F1[0] + F1[1], nF1
            if better and fall >= self.cut:  # the chord contracts: keep its Jacobian
                fresh = False
                continue
            if fresh and (not better or (lam == 1.0 and fall < 10) or (self.strict10 and fall < 10)):
                break  # no damped step lowers max|F|, or a full Newton step cuts it less than 10x: the floor
            if n_ref >= self.refresh:
                break
            self.factor(z, e)
            fresh, n_ref = True, n_ref + 1
        F, dg = prob.residual(z, e, diag=True)
        hist.append(dict(phase="end", F=nF, **dg))
        return z, nF, hist


def cmd_march(a):
    """fixed-e march (negn_cont.fixed_march) from the --src states of OUT (made by `setup`) toward --e_stop, with the
    Chord Newton above; with --turn, the arclength turn (negn_cont.turn) when the march stops at de_min. Every accepted
    point: its state in OUT/pts, its record in OUT/<tag>.jsonl and a row of OUT/<tag>.csv"""
    from negn_cont import Branch, classify_fixed, fixed_march, poly_predict, turn
    from negn_march import ES, all_states, dd_scalar, reform_hook
    prob, cfg = make_mix(a.out, a)
    log = logger(os.path.join(a.out, a.tag + ".jsonl"))
    iD = prob.iD
    src = sorted(all_states(a.out, a.src.split(",")), key=lambda s_: s_[0])
    if a.e_stop < src[0][0]:
        src = src[::-1]
    pts = [(s_[0], (s_[2][0][:iD + 1].copy(), s_[2][1][:iD + 1].copy())) for s_ in src]
    A = None
    if a.series:
        from negn_pin import load_series, series
        A = load_series(a.series, 13)
    log(json.dumps(dict(march_start=a.src, n_src=len(pts), e=pts[-1][0], de=a.de, pdeg=a.pdeg, e_stop=a.e_stop,
                        facc=a.facc, code=code_id(), cfg=cfg)))
    jac = JacMix(prob, a.procs, rel=a.jstep, rel_c0=a.jstep_c0)
    chord = Chord(prob, jac, log, tol=a.tol, tau=a.tau, equil=a.equil, soc=a.soc, tau_soc=a.tau_soc)
    last = {}

    def predict(p, e_t):
        zt = poly_predict(p, e_t, a.pdeg)
        prob.kr = None
        return prob.switch_kr(Q.dd(zt), dd_scalar(e_t), ProblemDD.kr_for(e_t)), zt[iD]

    def newton_fn(z0, e_t):
        z, nF, hist = chord(z0, dd_scalar(e_t))
        last["z"], last["dg"] = z, hist[-1]
        return (z[0][:iD + 1].copy(), z[1][:iD + 1].copy()), nF, hist, prob.delta(z)

    def on_point(step, zb, e_t):
        save_mix(a.out, a.tag, step, 0, last["z"], dd_scalar(e_t), prob.kr, prob.xm2)
        dg = last["dg"]
        d = prob.delta(last["z"])
        row = dict(tag=a.tag, step=step, e=e_t, n=1.0 / e_t, kr=prob.kr, Delta=mp.nstr(d, 22), maxF=dg["F"],
                   tail_c=dg["tail_c"], tail_o=dg["tail_o"], tail_h=dg["tail_h"], tail_r=dg.get("tail_r", 0.0),
                   code=code_id())
        if A is not None:
            row["minus_series"] = float(d - series(A, e_t))
        path = os.path.join(a.out, a.tag + ".csv")
        new = not os.path.exists(path)
        with open(path, "a") as fh:
            if new:
                fh.write(",".join(row) + "\n")
            fh.write(",".join(str(v) for v in row.values()) + "\n")
        return dict(n=1.0 / e_t, kr=prob.kr, tail_o=dg["tail_o"], minus_series=row.get("minus_series"))
    fr, why = fixed_march(newton_fn, predict, pts, a.e_stop, log, de=a.de, de_min=a.de_min, de_max=a.de_max,
                          steps=a.steps, facc=a.facc, delta_stop=a.delta_stop, on_point=on_point,
                          adjust=ProblemDD.off_resonance)
    tr, e_b = [], None
    if a.turn and why == "de_min":
        k = min(6, len(pts))
        e_b = pts[-k][0]
        prob.kr = None
        z_b = prob.switch_kr(pts[-k][1], dd_scalar(e_b), ProblemDD.kr_for(e_b))
        z_b = chord(z_b, dd_scalar(e_b))[0]
        br = Branch(prob, jac, ES=ES, tol=a.tol, log=log, facc=a.facc)
        br.reform = reform_hook(prob, br)
        sgn = -1.0 if a.e_stop < pts[0][0] else 1.0
        tr = turn(br, pts, why, sgn, ES, back=k, z_start=z_b, steps=a.steps, zoom=8, stop_after_fold=6,
                  delta_stop=1e3, out=lambda rec, zz, ee: save_mix(a.out, a.tag + "-turn", rec["step"],
                                                                    rec["zoom"], zz, ee, prob.kr, prob.xm2))
    log(json.dumps(dict(classify=dict(classify_fixed(fr, tr, e_b), why=why))))
    jac.close()


def cmd_setup(a):
    """OUT/config.json for this problem and the start states copied to OUT/pts (tag 'start')"""
    cfg = dict({k: getattr(a, k) for k in GEOM}, xm=a.xm2, source=a.state)
    os.makedirs(os.path.join(a.out, "pts"), exist_ok=True)
    with open(os.path.join(a.out, "config.json"), "w") as fh:
        json.dump(cfg, fh)
    for i, f in enumerate(a.state.split(",")):
        shutil.copy(f, os.path.join(a.out, "pts", "start_%04d_z0.npz" % i))
    print("wrote", a.out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["arith", "steps", "solve", "lift", "setup", "march", "cols", "chordtest",
                                    "homotopy"])
    ap.add_argument("out", nargs="?")
    ap.add_argument("--state")
    geom_args(ap)
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--direct_kc", type=int, default=0)
    ap.add_argument("--bar", type=float, default=1e-50)
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--jstep", type=float, default=1e-8)
    ap.add_argument("--jstep_c0", type=float, default=None, help="the c0 block's relative step (default --jstep)")
    ap.add_argument("--it", type=int, default=8, help="solve: at most this many fresh Jacobians")
    ap.add_argument("--tol", type=float, default=1e-26)
    ap.add_argument("--facc", type=float, default=1e-22)
    ap.add_argument("--tail_bar", type=float, default=1e-25)
    ap.add_argument("--tail_o_bar", type=float, default=1e-30, help="the outward steps' tail (matching floor)")
    ap.add_argument("--dbar", type=float, default=1e-8)
    ap.add_argument("--series_shift", default="1e-6", help="--mutate series: the series' Delta moved by this")
    ap.add_argument("--ref", default=None, help="C3: 'state' (the start's own Delta) or a number")
    ap.add_argument("--series", default=None)
    ap.add_argument("--floor", type=float, default=1e-18, help="lift: the double-double family sat at 2e-18 s_max")
    ap.add_argument("--wx", type=float, default=None,
                    help="the x of W's scaling in a stored state without the key wx (default 0.21875)")
    ap.add_argument("--stages", default="0.28125,0.34375,0.40625,0.453125:6:6",
                    help="homotopy: the matching points, each x_m2[:nout:nin]")
    ap.add_argument("--dry", action="store_true", help="homotopy: max|F| of the state at each stage, no Newton")
    ap.add_argument("--stage_bar", type=float, default=1e-22, help="homotopy: max|F| each stage must reach")
    ap.add_argument("--cols", default=None, help="cols: comma-separated unknowns (default: one per block)")
    ap.add_argument("--fbar", type=float, default=1e-22)
    ap.add_argument("--tag", default="solve")
    ap.add_argument("--judge_only", action="store_true", help="solve: judge the state without a Newton run")
    ap.add_argument("--src", default="start")
    ap.add_argument("--e_stop", type=float, default=-0.065)
    ap.add_argument("--de", type=float, default=2.5e-4)
    ap.add_argument("--de_min", type=float, default=1e-6)
    ap.add_argument("--de_max", type=float, default=2e-3)
    ap.add_argument("--pdeg", type=int, default=3)
    ap.add_argument("--steps", type=int, default=200)
    ap.add_argument("--delta_stop", type=float, default=1e3)
    ap.add_argument("--tau", type=float, default=1e-14)
    ap.add_argument("--equil", default="none", choices=["none", "rows", "both"],
                    help="the Jacobian's rows (and columns) scaled to unit largest entries before the SVD")
    ap.add_argument("--strict10", action="store_true", help="any fresh step cutting max|F| < 10x ends the solve")
    ap.add_argument("--soc", type=int, default=0, help="second-order corrections after a full step that raises max|F|")
    ap.add_argument("--tau_soc", type=float, default=1e-10, help="the corrections' subspace, s >= tau_soc s_max")
    ap.add_argument("--nonlinear", action="store_true", help="chordtest: the curved planted problem")
    ap.add_argument("--save_jac", action="store_true", help="solve: keep every Jacobian in OUT/jac_<tag>/")
    ap.add_argument("--turn", action="store_true")
    a = ap.parse_args()
    {"arith": cmd_arith, "steps": cmd_steps, "solve": cmd_solve, "lift": cmd_lift, "setup": cmd_setup,
     "cols": cmd_cols, "chordtest": cmd_chordtest, "homotopy": cmd_homotopy,
     "march": cmd_march}[a.cmd](a)


if __name__ == "__main__":
    main()
