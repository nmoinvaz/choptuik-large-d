#!/usr/bin/env python3
"""cascade_dd.py: tune a start near a DSS solution in double-double with flow_cascade (#1331; notes/CASCADE.md).

Run from the repository's root as `python3 solver/newmath/cascade_dd.py CMD ...`.  CASCADE_DD_BIN is the flow_cascade binary (default
solver/newmath/flow_cascade/target/release/flow_cascade), CASCADE_DD_OUT the folder for runs (default ./cascade_dd_out).  One thread per run.

  modes STATE OUT.npz --h=H [--nkeep=4]      eigen-decomposition of the half-period matrix STATE.mono that `flow_cascade modes` wrote: multipliers,
                                   right and left eigenvectors of the growing, extra and slowest decaying modes (real ones only)
  visit REC [--after=T] [--h1=1.7227262011139106] [--amp=1.54629] [--tol=0.03]
                                   the extrema of H at the center in a run's .rec after the clock T: exit 0 when two successive extrema
                                   are about H1 apart and about AMP high, as solution 1's are (a visit to solution 1), else exit 3
  check DIR [--mutate=swap]        the readout controls on the files of DIR: s1.rec (solution 1, undisturbed) must show a visit,
                                   s2_lo.rec and s2_hi.rec (the ends of the last bracket of solution 2) must not; --mutate=swap
                                   reads the files the other way round, so that it must exit 1
  tune STATE MODES.npz --vec=I,J,.. --x=X0,Y0,.. [--eps=K:A,..] [--theta=2e-2] [--it=12]
                                   Newton steps on the starting amplitudes along the modes I, J, ...: a run stops at the first half period
                                   where the distance to the solution exceeds theta; the left eigenvectors give each mode's amplitude there,
                                   and dividing by (-multiplier)^n gives the amplitude at the start that is still to be removed
"""
import json
import math
import os
import subprocess
import sys
from decimal import Decimal, getcontext

import numpy as np

getcontext().prec = 40
HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("CASCADE_DD_BIN", os.path.join(HERE, "flow_cascade/target/release/flow_cascade"))
OUT = os.environ.get("CASCADE_DD_OUT", "cascade_dd_out")


def opt(args, name, default=None):
    for a in args:
        if a.startswith("--" + name + "="):
            return a.split("=", 1)[1]
    return default


def cmd_modes(args):
    state, out = args[0], args[1]
    h = float(opt(args, "h"))
    b = np.fromfile(state + ".mono")
    m = int(round((len(b) // 2) ** 0.5))
    mat = b[: m * m].reshape(m, m) + b[m * m :].reshape(m, m)
    w, v = np.linalg.eig(mat)
    o = np.argsort(-abs(w))
    w, v = w[o], v[:, o]
    wl, vl = np.linalg.eig(mat.T)
    ol = np.argsort(-abs(wl))
    wl, vl = wl[ol], vl[:, ol]
    keep = [k for k in range(16) if abs(w[k].imag) < 1e-9 * abs(w[k]) and abs(abs(w[k]) - 1) > 1e-6][: int(opt(args, "nkeep", "4"))]
    vr = np.array([v[:, k].real / np.abs(v[:, k].real).max() for k in keep])
    vlk = []
    for i, k in enumerate(keep):
        kl = int(np.argmin(abs(wl - w[k])))
        vlk.append(vl[:, kl].real / (vl[:, kl].real @ vr[i]))
    vlk = np.array(vlk)
    gram = vlk @ vr.T
    err = float(abs(gram - np.eye(len(keep))).max())
    rate = np.log(abs(w[keep])) / h
    np.savez(out, mult=w[keep].real, rate=rate, v=vr, l=vlk, gram_err=err)
    for i, k in enumerate(keep):
        print(f"mode {i}: multiplier {w[k].real:+.6e} rate {rate[i]:+.6f}")
    print(f"left and right vectors biorthogonal to {err:.2e}")
    return 0 if err < 1e-6 else 1


def start_files(z, idx, tag):
    z_v = np.ascontiguousarray(z["v"][idx])
    z_l = np.ascontiguousarray(z["l"][idx])
    z_v.tofile(os.path.join(OUT, tag + ".vec"))
    z_l.tofile(os.path.join(OUT, tag + ".lvec"))
    return os.path.join(OUT, tag + ".vec"), os.path.join(OUT, tag + ".lvec")


def run_once(state, vec, lvec, coef, theta, smax, tag, extra=(), nmin=1):
    cmd = [BIN, "run", state, f"vec={vec}", "coef=" + ",".join(str(c) for c in coef), f"smax={smax}", f"out={OUT}/{tag}", *extra]
    if lvec:
        cmd += [f"lvec={lvec}", f"theta={theta}", f"nmin={nmin}"]
    env = dict(os.environ, RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    p = subprocess.run(["nice", "-n", "10"] + cmd, capture_output=True, text=True, env=env)
    end = [ln for ln in p.stdout.splitlines() if ln.startswith("END")]
    res = {"rc": p.returncode, "end": end[-1] if end else "", "stderr": p.stderr[-300:]}
    if end:
        f = end[-1].split()
        res.update(outcome=f[1], s=float(f[3]), minf=float(f[7]))
        if "c" in f:
            res["c"] = [float(x) for x in f[f.index("c") + 1].split(",")]
    return res


def cmd_tune(args):
    state, mz = args[0], args[1]
    z = np.load(mz)
    idx = [int(x) for x in opt(args, "vec").split(",")]
    x = [Decimal(s) for s in opt(args, "x").split(",")]
    eps = {int(a.split(":")[0]): Decimal(a.split(":")[1]) for a in opt(args, "eps", "").split(",") if a}
    theta = float(opt(args, "theta", "2e-2"))
    its = int(opt(args, "it", "12"))
    thmin = float(opt(args, "thmin", "1e-14"))
    h = float(opt(args, "h"))
    tag0 = opt(args, "tag", "t")
    os.makedirs(OUT, exist_ok=True)
    allidx = idx + sorted(eps)
    vec, lvec = start_files(z, allidx, tag0)
    rows = []
    nmin = 1
    for it in range(its):
        coef = x + [eps[k] for k in sorted(eps)]
        r = run_once(state, vec, lvec, coef, theta, 60, f"{tag0}{it}", nmin=nmin)
        if "c" not in r or len(r["c"]) < len(idx):
            print("no label", r)
            return 1
        n = round(r["s"] / h)
        a = [r["c"][i] / (-z["mult"][idx[i]]) ** n for i in range(len(idx))]
        print(f"it {it} n {n} s {r['s']:.4f} a " + " ".join(f"{v:+.3e}" for v in a) + " x " + " ".join(f"{v:.30e}" for v in x), flush=True)
        rows.append(dict(it=it, n=n, s=r["s"], a=a, x=[str(v) for v in x]))
        x = [x[i] - Decimal(a[i]) for i in range(len(idx))]
        am = max(max(abs(v) for v in a), 1e-36)
        theta = max(thmin, min(theta, 0.03 * math.sqrt(am)))
        nmin = min(max(1, math.ceil(math.log(1e-9 / am) / math.log(2183))), 14)
    json.dump(rows, open(os.path.join(OUT, tag0 + ".json"), "w"))
    return 0


def collapse_class(r):
    """H: a horizon, or a blow-up of the cone series after f = |grad r|^2 fell below 0.4; D: the structure dispersed; U: neither."""
    if r.get("outcome") == "horizon":
        return "H"
    if r.get("outcome") == "dispersal":
        return "D"
    if r.get("outcome") == "blowup" and r["minf"] < 0.4:
        return "H"
    return "U"


def cmd_bisect(args):
    """bisect STATE MODES.npz --vec=I,J,.. --base=X,B,E1,E2 --lo=A --hi=B [--rounds=40] [--procs=5] [--tag=T] [--refine=K] [--smax=40]
    the first amplitude of --base is the one bisected, between --lo and --hi; each round runs --procs interior points and keeps the
    sub-interval where the class changes"""
    state, mz = args[0], args[1]
    z = np.load(mz)
    idx = [int(v) for v in opt(args, "vec").split(",")]
    base = [Decimal(v) for v in opt(args, "base").split(",")]
    lo, hi = Decimal(opt(args, "lo")), Decimal(opt(args, "hi"))
    rounds = int(opt(args, "rounds", "40"))
    procs = int(opt(args, "procs", "5"))
    tag = opt(args, "tag", "b")
    smax = opt(args, "smax", "40")
    extra = tuple(f"refine={opt(args, 'refine')}" for _ in [0] if opt(args, "refine")) + tuple(f"mutate={opt(args, 'mutate')}" for _ in [0] if opt(args, "mutate"))
    os.makedirs(OUT, exist_ok=True)
    vec, _ = start_files(z, idx, tag)
    from concurrent.futures import ThreadPoolExecutor

    def probe(k, xv):
        coef = [xv] + base[1:]
        return run_once(state, vec, None, coef, 0, smax, f"{tag}_{k}", extra)

    with ThreadPoolExecutor(procs) as ex:
        xs = [lo, hi]
        cls = [collapse_class(r) for r in ex.map(lambda t: probe(*t), [("lo", lo), ("hi", hi)])]
        print("ends", cls, flush=True)
        if cls[0] == cls[1] or "U" in cls:
            print("the ends do not bracket", cls)
            return 1
        log = open(os.path.join(OUT, tag + ".csv"), "w")
        log.write("round,lo,hi,class_lo,class_hi,s_lo,s_hi\n")
        for rd in range(rounds):
            pts = [lo + (hi - lo) * Decimal(i) / Decimal(procs + 1) for i in range(1, procs + 1)]
            res = list(ex.map(lambda t: probe(*t), [(f"{rd}_{i}", p) for i, p in enumerate(pts)]))
            cl = [collapse_class(r) for r in res]
            allx = [lo] + pts + [hi]
            allc = [cls[0]] + cl + [cls[1]]
            alls = [None] + [r.get("s") for r in res] + [None]
            j = next(i for i in range(len(allc) - 1) if allc[i] != allc[i + 1])
            lo, hi = allx[j], allx[j + 1]
            cls = [allc[j], allc[j + 1]]
            log.write(f"{rd},{lo},{hi},{cls[0]},{cls[1]},{alls[j]},{alls[j + 1]}\n")
            log.flush()
            print(f"round {rd} width {float(hi - lo):.3e} lo {lo:.25e} {cls[0]} s {alls[j]} hi {cls[1]} s {alls[j + 1]}", flush=True)
            if hi - lo < Decimal("1e-36") * max(abs(lo), Decimal("1e-9")):
                break
    return 0


def extrema(path, after=0.0):
    a = np.loadtxt(path, usecols=(0, 2, 3))
    t, h, mf = a.T
    k = [i for i in range(1, len(t) - 1) if t[i] >= after and (h[i] - h[i - 1]) * (h[i + 1] - h[i]) < 0]
    return [(t[i], h[i], mf[i]) for i in k]


def cmd_visit(args):
    ex = extrema(args[0], float(opt(args, "after", "0")))
    h1, amp, tol = float(opt(args, "h1", "1.7227262011139106")), float(opt(args, "amp", "1.54629")), float(opt(args, "tol", "0.03"))
    prev = None
    found = False
    for t, h, mf in ex:
        gap = "" if prev is None else f" gap {t - prev[0]:.4f}"
        print(f"{t:9.4f} H0 {h:+.5f} min_f {mf:.4f}{gap}")
        if prev is not None and abs(t - prev[0] - h1) < tol * h1 and abs(abs(h) - amp) < tol * amp and abs(abs(prev[1]) - amp) < tol * amp:
            found = True
        prev = (t, h)
    print("visit" if found else "no visit")
    return 0 if found else 3


def cmd_check(args):
    d = args[0]
    files = dict(s1="s1.rec", lo="s2_lo.rec", hi="s2_hi.rec")
    if opt(args, "mutate") == "swap":
        files = dict(s1="s2_lo.rec", lo="s1.rec", hi="s1.rec")
    want = dict(s1=0, lo=3, hi=3)
    after = dict(s1="2", lo="17", hi="17")
    bad = 0
    for k, f in files.items():
        import contextlib
        import io

        with contextlib.redirect_stdout(io.StringIO()):
            rc = cmd_visit([os.path.join(d, f), f"--after={after[k]}"])
        print(f"{k}: {f} visit exit {rc}, wanted {want[k]}")
        bad += rc != want[k]
    return 1 if bad else 0


def main():
    c = sys.argv[1] if len(sys.argv) > 1 else ""
    if c == "modes":
        return cmd_modes(sys.argv[2:])
    if c == "bisect":
        return cmd_bisect(sys.argv[2:])
    if c == "visit":
        return cmd_visit(sys.argv[2:])
    if c == "check":
        return cmd_check(sys.argv[2:])
    if c == "tune":
        return cmd_tune(sys.argv[2:])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
