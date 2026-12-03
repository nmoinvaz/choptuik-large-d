#!/usr/bin/env python3
"""#1154, PLAN_XI.md amendment 6 (c): hp's form S at M 8 on a #1098 ladder state's own layout, for Delta_8^hp against
B2's Delta_8 at the same D (b2_newton.py's nested records).

The ladder state (M 48, eight parts, form_s.py's layout) is first evaluated as stored: its form-S residual in
double-double on the ladder's system (nodes, Taylor steps, kt, kc, ks, kfreeze and Moebius horizon of its meta) is the
stop check S0, and the same residual with form_s.rs's flux mutation (FS_MUT_FLUX, 51) its control, which must fail. The
state is then truncated to M 8 (each field's trigonometric interpolant from all eight parts at 50 digits, harmonics up
to 8 kept, sampled on theta_j = pi j / 8), and hp's form S at M 8 on the same layout (kfreeze none: every harmonic up
to 7 free) is solved from it by Newton in double-double (form_s.newton_dd's step and halving), which stops at its floor:
a step that cuts max|F| by less than 10x ends the run. At the end, the Delta part of one more Newton step (est) and of
one Newton step on the system with the centre series to kc + 20, the horizon series to ks + 200 and every Taylor step
halved (form_s.disc_report's variants) are Delta_8^hp's error estimates.

    python3 hp8_delta.py run --state=LADDER.npz --record=direct_s.jsonl --out=hp8_D<D>.json [--b2=b2n_D<D>.json]
        [--M=8] [--threads=1] [--it_max=12] [--cap_h=2]
    python3 hp8_delta.py judge --dir=DIR [--b2dir=DIR]
    python3 hp8_delta.py planted [--mutate=kmax]

planted: truncate() on fields of known harmonics (odd up to 15, even up to 10) at M 48 must give their harmonics up to 8
on the M 8 lanes to 1e-30 (exit 0); its control, --mutate=kmax (harmonics up to 10 kept), must fail (exit 1).

judge reads DIR/hp8_D*.json (and b2_newton.py's DIR/b2n_D*.json) and prints amendment 6's verdict; exit 0 when every
control behaves as registered.
"""
import glob
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

MUT_FLUX = 51


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


def odd_group(nm):
    return nm in ("p1", "mh") or nm[-1] in "pm"


def truncate(z8, M0, M1, K, groups_s, keep=None):
    """the state's form-S vector at M1 lanes: each field's trigonometric interpolant (all parts, 50 digits) with
    harmonics up to M1 kept, sampled on theta_j = pi j / M1; Delta as is. Returns (hi, lo) and, per field, the largest
    |coefficient| dropped relative to the field's largest |value|."""
    dropped = {}
    with mp.workdps(50):
        tot = [mp.fsum(mp.mpf(float(np.asarray(p)[i])) for p in z8) for i in range(len(z8[0]))]
        th0 = [mp.pi * j / M0 for j in range(2 * M0)]
        th1 = [mp.pi * j / M1 for j in range(M1)]
        out = []
        for nm, sl in groups_s(M0, K).items():
            f = tot[sl.start:sl.stop]
            odd = odd_group(nm)
            full = f + [(-v if odd else v) for v in f]
            ks = range(1 if odd else 0, M0 + 1, 2)
            c = {k: mp.fsum(full[j] * mp.expj(-k * th0[j]) for j in range(2 * M0)) / (2 * M0) for k in ks}
            scale = max(abs(v) for v in f) or mp.mpf(1)
            top = M1 if keep is None else keep
            dropped[nm] = float(max((abs(c[k]) * 2 for k in c if k > top), default=0) / scale)
            for t in th1:
                out.append(mp.fsum((1 if k == 0 else 2) * mp.re(c[k] * mp.expj(k * t)) for k in c if k <= top))
        out.append(tot[-1])
        hi = np.array([float(v) for v in out])
        lo = np.array([float(v - mp.mpf(float(v))) for v in out])
    return (np.ascontiguousarray(hi), np.ascontiguousarray(lo)), dropped


def maxF(F):
    return float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max())


def delta_of(z):
    with mp.workdps(50):
        return mp.mpf(float(z[0][-1])) + mp.mpf(float(z[1][-1]))


def newton_floor(s, z, it_max, halvings, cap_s, t_start, log):
    """form_s.newton_dd's step and halving, ended by the floor rule: a step that cuts max|F| by less than 10x (or no
    accepted step) ends the run; also ends at it_max steps or past cap_s seconds of wall time"""
    from hpkernel.driver import dd_add
    zh, zl = z
    nF = maxF(s.residual_s([zh, zl], 0))
    hist = [dict(it=0, F=nF, Delta=mp.nstr(delta_of((zh, zl)), 34), s=0.0)]
    log("    start: max|F| %.3e, Delta %s" % (nF, hist[0]["Delta"]))
    stop = "it_max"
    for it in range(it_max):
        if time.time() - t_start > cap_s:
            stop = "time cap"
            break
        t0 = time.time()
        d, _, pmin, pmax = s.newton_s([zh, zl], 0)
        dh, dl = np.asarray(d[0]), np.asarray(d[1])
        lam, acc, nt = 1.0, False, float("nan")
        for _ in range(halvings + 1):
            th, tl = (np.ascontiguousarray(v) for v in dd_add(zh, zl, lam * dh, lam * dl))
            try:
                nt = maxF(s.residual_s([th, tl], 0))
            except BaseException as e:  # a trial whose slaving LU is not finite (pyo3's PanicException)
                if isinstance(e, KeyboardInterrupt):
                    raise
                nt = float("nan")
            if np.isfinite(nt) and nt < nF:
                acc = True
                break
            lam *= 0.5
        rec = dict(it=it + 1, F=nt if acc else nF, cut=(nt / nF) if acc else 1.0, dz=float(np.abs(dh).max()),
                   dDelta=float(dh[-1]), lam=lam if acc else 0.0, pmin=pmin, pmax=pmax, s=round(time.time() - t0, 1))
        if acc:
            zh, zl = th, tl
            rec["Delta"] = mp.nstr(delta_of((zh, zl)), 34)
        hist.append(rec)
        log("    it %d: max|F| %.3e -> %.3e (cut %.1e, lam %g), |dz| %.2e, dDelta %+.3e, pivots %.1e..%.1e, %.1f s" % (
            it + 1, nF, rec["F"], rec["cut"], rec["lam"], rec["dz"], rec["dDelta"], pmin, pmax, rec["s"]))
        if not acc:
            stop = "no accepted step"
            break
        if rec["cut"] > 0.1:
            stop = "floor (step cut max|F| by less than 10x)"
            nF = nt
            break
        nF = nt
    return (zh, zl), nF, hist, stop


def cmd_run(argv):
    import form_s as FS
    from octo_corrector import delta_digits, load_o
    o = opts(argv)
    M1, thr = int(o.get("M", "8")), int(o.get("threads", "1"))
    cap_s = float(o.get("cap_h", "2")) * 3600
    t_start = time.time()
    lines = []

    def log(msg):
        print(msg, flush=True)
        lines.append(msg)

    z8, meta = load_o(o["state"])
    rec = [json.loads(x) for x in open(o["record"]) if x.strip()][-1]
    M0, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
        dlad = mp.mpf(rec["Delta"])
        dst = mp.mpf(delta_digits(z8, 40))
    if abs(dst - dlad) > mp.mpf("1e-30"):
        raise SystemExit("the state's Delta %s is not its record's %s" % (dst, rec["Delta"]))
    kw = dict(kt=int(meta.get("kt", 36)), kc=int(meta["kc"]), ks=int(meta["ks"]), threads=thr)
    mob, segs = float(meta.get("hmob", 0.0) or 0.0), meta["segs"]
    log("hp8_delta: D %s, ladder state %s (M %d, nodes %s, kc %d, ks %d, kt %d, kfreeze %s, Moebius a %g, %d Taylor "
        "steps), Delta_ladder %s" % (meta["D_str"], os.path.basename(o["state"]), M0, nodes, kw["kc"], kw["ks"], kw["kt"],
                                     meta.get("kfreeze"), mob, sum(len(g) - 1 for g in segs), rec["Delta"]))
    out = dict(D=float(D), D_str=meta["D_str"], state=os.path.basename(o["state"]), M0=M0, M=M1, nodes=nodes, mob=mob,
               kfreeze0=meta.get("kfreeze"), Delta_ladder=rec["Delta"], **{k: kw[k] for k in ("kt", "kc", "ks")})
    # S0: the ladder state on the ladder's own system, as stored (double-double), and its control
    s0 = FS.make_solver_s(D, M0, nodes, kfreeze=meta.get("kfreeze"), segs=segs, mob=mob, **kw)
    zdd = [np.ascontiguousarray(z8[0]), np.ascontiguousarray(z8[1])]
    t0 = time.time()
    F0 = s0.residual_s(zdd, 0)
    out["S0_F"] = maxF(F0)
    out["S0_blocks"] = FS.blocks_s(F0, M0, K)
    out["S0_ctrl_F"] = maxF(s0.residual_s(zdd, MUT_FLUX))
    log("  S0 (bar 1e-20): the stored state's residual on the ladder's system, M %d, double-double: max|F| %.3e "
        "(blocks %s); control, flux mutation (must exceed 1e-12): %.3e; %.1f s" % (
            M0, out["S0_F"], " ".join("%.1e" % b for b in out["S0_blocks"]), out["S0_ctrl_F"], time.time() - t0))
    del s0
    # the start: the state truncated to M1, on the same layout with every harmonic free
    z, dropped = truncate(z8, M0, M1, K, FS.groups_s)
    out["dropped_rel_max"] = max(dropped.values())
    out["dropped"] = dropped
    s = FS.make_solver_s(D, M1, nodes, kfreeze=None, segs=segs, mob=mob, **kw)
    log("  start: the state truncated to M %d (harmonics above %d dropped, at most %.2e of a field, %s)" % (
        M1, M1, out["dropped_rel_max"], max(dropped, key=dropped.get)))
    zf, nF, hist, stop = newton_floor(s, z, int(o.get("it_max", "12")), 8, cap_s, t_start, log)
    out.update(hist=hist, stop=stop, F_final=nF, steps=len(hist) - 1)
    # Delta_8^hp and its estimates: the pending Newton step's Delta part, and the discretization variants' (one Newton
    # step each from the final state; the variant's own effect is its Delta part less est)
    d, _, _, _ = s.newton_s([zf[0], zf[1]], 0)
    with mp.workdps(50):
        dhp = delta_of(zf)
        est = mp.mpf(float(d[0][-1])) + mp.mpf(float(d[1][-1]))
    out["Delta8_hp"] = mp.nstr(dhp, 34)
    out["est"] = float(est)
    fine = [[g[0]] + [v for a, b in zip(g[:-1], g[1:]) for v in (0.5 * (a + b), b)] for g in segs]
    disc = {}
    for nm, kv, sg in (("kc+20", dict(kw, kc=kw["kc"] + 20), segs), ("ks+200", dict(kw, ks=kw["ks"] + 200), segs),
                       ("steps halved", kw, fine)):
        t0 = time.time()
        sv = FS.make_solver_s(D, M1, nodes, kfreeze=None, segs=sg, mob=mob, **kv)
        dv, _, _, _ = sv.newton_s([zf[0], zf[1]], 0)
        dd = float(mp.mpf(float(dv[0][-1])) + mp.mpf(float(dv[1][-1])) - est)
        disc[nm] = dict(dDelta=dd, F=maxF(sv.residual_s([zf[0], zf[1]], 0)), s=round(time.time() - t0, 1))
        del sv
    out["disc"] = disc
    with mp.workdps(50):
        out["rel_ladder"] = float(dhp / dlad - 1)
    log("  %s after %d steps: max|F| %.3e; Delta_8^hp %s; est (pending step) %+.2e; discretization %s; "
        "Delta_8^hp/Delta_ladder - 1 = %+.4e" % (
            stop, out["steps"], nF, out["Delta8_hp"], out["est"],
            ", ".join("%s %+.1e" % (k, v["dDelta"]) for k, v in disc.items()), out["rel_ladder"]))
    if o.get("b2"):
        A = json.load(open(o["b2"]))["A"]
        with mp.workdps(50):
            out["Delta8_B2"] = A["final"]["Delta"]
            out["rel_B2"] = float(mp.mpf(A["final"]["Delta"]) / dhp - 1)
        log("  Delta_8^B2 %s (%s): Delta_8^B2/Delta_8^hp - 1 = %+.3e" % (
            mp.nstr(mp.mpf(A["final"]["Delta"]), 34), os.path.basename(o["b2"]), out["rel_B2"]))
    out["wall_s"] = round(time.time() - t_start, 1)
    out["log"] = lines
    with open(o["out"], "w") as fh:
        json.dump(out, fh, indent=1)
    log("  wrote %s (%.0f s)" % (o["out"], out["wall_s"]))
    return 0


def cmd_judge(argv):
    o = opts(argv)
    recs = {int(round(r["D"])): r for r in (json.load(open(p)) for p in glob.glob(os.path.join(o["dir"], "hp8_D*.json")))}
    b2 = {}
    for p in glob.glob(os.path.join(o.get("b2dir", o["dir"]), "b2n_D*.json")):
        A = json.load(open(p))["A"]
        b2[int(round(float(A["D"])))] = A
    ok = True
    verdicts = {}
    for D in sorted(recs):
        r = recs[D]
        s0 = r["S0_F"] <= 1e-20
        ctl = r["S0_ctrl_F"] > 1e-12
        ok &= ctl
        with mp.workdps(50):
            dhp = mp.mpf(r["Delta8_hp"])
            errs = [abs(r["est"])] + [abs(v["dDelta"]) for v in r["disc"].values()]
            good = r["stop"].startswith("floor") and max(errs) / float(dhp) <= 1e-12
            rel = float(mp.mpf(b2[D]["final"]["Delta"]) / dhp - 1) if D in b2 else None
        v = None if rel is None else ("truncation" if abs(rel) <= 1e-8 else "differ" if abs(rel) >= 1e-6 else "undecided")
        verdicts[D] = v if (s0 and good) else "not judged"
        print("D %d: S0 max|F| %.2e (%s), control %.2e (%s); M %d solve: %s, %d steps, max|F| %.2e, est %+.1e, "
              "discretization %s (%s at 1e-12 of Delta)" % (
                  D, r["S0_F"], "passes" if s0 else "FAILS", r["S0_ctrl_F"], "fires" if ctl else "DOES NOT FIRE", r["M"],
                  r["stop"], r["steps"], r["F_final"], r["est"],
                  ", ".join("%s %+.1e" % (k, x["dDelta"]) for k, x in r["disc"].items()), "within" if good else "NOT within"))
        print("    Delta_8^hp %s; Delta_8^hp/Delta_ladder - 1 = %+.4e" % (r["Delta8_hp"], r["rel_ladder"]))
        if rel is not None:
            print("    Delta_8^B2/Delta_8^hp - 1 = %+.3e: %s (truncation at most 1e-8, differ at least 1e-6)" % (rel, verdicts[D]))
            print("    B2's Delta_8/Delta_ladder - 1 = %+.4e" % float(mp.mpf(b2[D]["final"]["Delta"]) / mp.mpf(r["Delta_ladder"]) - 1))
    vs = set(verdicts.values())
    overall = ("not judged" if "not judged" in vs or None in vs else "differ" if "differ" in vs
               else "truncation" if vs == {"truncation"} else "undecided")
    print("(c): %s" % {"truncation": "the offset is M 8's truncation, shared by both formulations",
                       "differ": "the formulations differ at M 8; the offset is not truncation alone",
                       "undecided": "undecided", "not judged": "NOT JUDGED (a stop check or an estimate fails)"}[overall])
    if 1000 in recs and 4000 in b2:
        with mp.workdps(50):
            c = float(abs(mp.mpf(recs[1000]["Delta8_hp"]) / mp.mpf(b2[4000]["final"]["Delta"]) - 1))
        fire = c > 1e-3
        ok &= fire
        print("control, Delta_8^hp at D 1000 against Delta_8^B2 at D 4000: %.2e (%s; must fire, bar 1e-3)" % (
            c, "fires" if fire else "DOES NOT FIRE"))
    if overall == "truncation":
        print("(3): Delta_8^hp/Delta_ladder - 1 = " + ", ".join("%+.4e at D %d" % (recs[D]["rel_ladder"], D) for D in sorted(recs))
              + " (B2's: " + ", ".join("%+.4e" % float(mp.mpf(b2[D]["final"]["Delta"]) / mp.mpf(b2[D]["Delta_ladder"]) - 1)
                                       for D in sorted(recs) if D in b2) + ")")
    print("controls: %s" % ("as registered" if ok else "A CONTROL MISBEHAVES"))
    return 0 if ok else 1


def cmd_planted(argv):
    o = opts(argv)
    M0, M1 = 48, 8
    odd = {1: (0.7, 0.2), 3: (0.1, -0.05), 7: (0.01, 0.02), 9: (1e-5, 3e-6), 15: (2e-7, 0)}
    even = {0: (1.0, 0), 2: (0.05, 0.01), 8: (0.003, 0.004), 10: (2e-6, 1e-6)}

    def f(cs, t, kmax=99):
        return mp.fsum(a * mp.cos(k * t) + b * mp.sin(k * t) for k, (a, b) in cs.items() if k <= kmax)
    with mp.workdps(50):
        vals = [f(odd, mp.pi * j / M0) for j in range(M0)] + [f(even, mp.pi * j / M0) for j in range(M0)] + [mp.mpf("1.65")]
        hi = np.array([float(v) for v in vals])
        parts = [hi, np.array([float(v - mp.mpf(float(v))) for v in vals])] + [np.zeros(len(vals))] * 6
        (zh, zl), dropped = truncate(parts, M0, M1, 0, lambda M, K: dict(p1=slice(0, M), c0=slice(M, 2 * M)),
                                     keep=10 if o.get("mutate") == "kmax" else None)
        want = [f(odd, mp.pi * j / M1, 8) for j in range(M1)] + [f(even, mp.pi * j / M1, 8) for j in range(M1)] \
            + [mp.mpf("1.65")]
        err = float(max(abs(mp.mpf(float(a)) + mp.mpf(float(b)) - w) for a, b, w in zip(zh, zl, want)))
    ok = err <= 1e-30
    print("planted truncate (M 48 to 8%s): max error %.2e (bar 1e-30): %s; dropped %s" % (
        ", control: harmonics up to 10 kept" if o.get("mutate") == "kmax" else "", err, "PASS" if ok else "FAIL",
        {k: "%.2e" % v for k, v in dropped.items()}))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(dict(run=cmd_run, judge=cmd_judge, planted=cmd_planted)[sys.argv[1]](sys.argv[2:]))
