#!/usr/bin/env python3
"""The unstable growth rate lam = 1/gamma at large D, from form S's stored states (form_s.py, #1098).

lam is the root of det M(lam), M form S's exact Jacobian for perturbations ~ e^{lam tau} with Delta held fixed
(Solver.mode_det_s; hp/gamma_dd.py does the same with form A up to D 61). B's slaving solves carry the rate too. The
determinant is taken in double-double (parts 2) or quad-double (parts 4) at the state's leading parts, and the root by
the secant method on det M / (its size at the bracket's end).

    python3 form_s_gamma.py check STATE.npz [--threads=4] [--mutate=slave]
        a form-A state (hp/scan_hp.py, D <= 61): lam from form A's det M and from form S's on the same solution, and the
        exact rates 0 (the phase) and lam_g (the slicing's, hp/lam_gauge.py) as zeros of form S's det M
    python3 form_s_gamma.py run OUT.jsonl STATE.npz [...] [--parts=4] [--threads=4] [--kfreeze=K] [--dlam=1e-3]
        [--zero=1|only|lin] [--dkt=K] [--a=A --b=B | --start=LAM] [--mutate=slave]
        form-S states: one record per state; --zero=1 also finds det M's zero at the exact rate 0 (only: nothing else; lin: from two values), and
        --dkt=K takes K more orders in the segments' Taylor series than the state's solve did. The search starts at
        2 + A/n + B/n^2, n = D - 2, the record's forecast

--mutate=slave leaves the rate out of the slaving solves (form_s::FS_MUT_SLAVE_RATE) and must fail `check`.
"""
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from form_s import a_to_s, make_solver_s, newton_dd, opts  # noqa: E402
from gamma_formula import gamma_formula  # noqa: E402

FS_MUT_SLAVE_RATE = 59


def hilo(x):
    h = float(x)
    return h, float(mp.mpf(x) - mp.mpf(h))


def det_s(s, z, lam, mutate=0):
    """(sign, ln|det M(lam)|) of form S at the state z (2 or 4 parts)"""
    h, l = hilo(lam)
    sg, la, lo, hi = s.mode_det_s(z, h, l, mutate)
    return sg, la, lo / hi


def root(f, a, b, tol=1e-22, it_max=14, log=print):
    """the zero of the real f by the secant method from a, b, f returning (sign, ln|f|): (lam, last step, evaluations). Below
    1e-12 a step that is not 10 times smaller than the one before is rounding, and ends it"""
    a, b = mp.mpf(a), mp.mpf(b)
    fa, fb = f(a), f(b)
    n, last = 2, math.inf
    while n < it_max:
        # f(a)/f(b), from the logarithms
        r = fa[0] * fb[0] * mp.exp(mp.mpf(fa[1]) - mp.mpf(fb[1])) if fb[1] > -math.inf else mp.inf
        c = b - (b - a) / (1 - r)
        step = c - b
        log(f"    lam {mp.nstr(b, 24)}  ln|det| {fb[1]:.6f} sign {fb[0]:+.0f}  step {float(step):+.2e}")
        if abs(step) < tol * abs(c) or abs(step) > 0.5 or (abs(step) < 1e-12 and abs(step) > last / 10):
            return c, float(step), n
        last = abs(step)
        a, fa, b = b, fb, c
        fb = f(b)
        n += 1
    return b, float(step), n


def lam_start(D):
    """1/gamma from the README's formula, which holds past D 61 to its leading 1/n terms"""
    return mp.mpf(1) / mp.mpf(gamma_formula(float(D)))


def lam_gauge(D, M):
    """the stored slicing rate at D (hp/data/lam_gauge.csv), at the largest M there"""
    import csv
    best = None
    with open(os.path.join(HERE, "data", "lam_gauge.csv")) as fh:
        for r in csv.DictReader(ln for ln in fh if not ln.startswith("#")):
            if abs(float(r["D"]) - D) < 1e-6 and int(r["M"]) == M:
                best = mp.mpf(r["lam_g"])
    return best


def cmd_check(argv):
    from hpkernel.driver import load, make_solver
    pos, o = opts(argv, dict(threads="4", mutate="none", plan_tol="1e-32", tol="1e-9"))
    mut = FS_MUT_SLAVE_RATE if o["mutate"] == "slave" else 0
    bad = 0
    for path in pos:
        zh, zl, meta = load(path)
        M, nodes, D = int(meta["M"]), list(meta["nodes"]), float(meta["D"])
        kw = dict(kt=meta.get("kt", 36), kc=meta.get("kc", 40), ks=meta.get("ks", 120), threads=int(o["threads"]),
                  kfreeze=13 if D >= 35 else None)
        sa = make_solver(D, M, nodes=nodes, **kw)
        segs = sa.plan(zh, zl, float(o["plan_tol"]), 0.05)
        sa.set_segs(segs)
        s = make_solver_s(D, M, nodes, segs=segs, **kw)
        zs, conv, _ = newton_dd(s, a_to_s([zh, zl], M, len(nodes)), 1e-27, 6, verbose=False)
        z = [np.ascontiguousarray(p) for p in zs[:2]]
        l0 = lam_start(D)
        t0 = time.time()
        la, da, na = root(lambda l: sa.mode_det(zh, zl, *hilo(l))[:2], l0, l0 * (1 + mp.mpf("1e-4")), tol=1e-14, log=lambda *_: None)
        t1 = time.time()
        ls, ds, ns = root(lambda l: det_s(s, z, l, mut)[:2], l0, l0 * (1 + mp.mpf("1e-4")), tol=1e-14, log=lambda *_: None)
        t2 = time.time()
        d = float(abs(ls - la))
        ok = d <= float(o["tol"])
        bad += not ok
        print(f"{os.path.basename(path)}: D {D} M {M}: lam form A {mp.nstr(la, 17)} ({na} dets, {t1 - t0:.1f} s), form S "
              f"{mp.nstr(ls, 17)} ({ns} dets, {t2 - t1:.1f} s), difference {d:.1e} ({'ok' if ok else 'BAD'})", flush=True)
        g = lam_gauge(D, M)
        for name, l in (("0", mp.mpf(0)), ("lam_g", g)):
            if l is None:
                print(f"  exact rate {name}: no stored value at D {D}, M {M}")
                continue
            r, dr, n = root(lambda v: det_s(s, z, v, mut)[:2], l + mp.mpf("1e-3"), l + mp.mpf("2e-3"), tol=1e-14, log=lambda *_: None)
            e = float(abs(r - l))
            ok = e <= float(o["tol"])
            bad += not ok
            print(f"  exact rate {name}: {mp.nstr(l, 14)}, det M's zero is off by {e:.1e} ({'ok' if ok else 'BAD'})", flush=True)
    print(f"check: {'pass' if not bad else 'FAIL'} (mutate {o['mutate']})")
    return 1 if bad else 0


def cmd_run(argv):
    from octo_corrector import load_o
    pos, o = opts(argv, dict(threads="4", mutate="none", parts="4", kfreeze="state", dlam="1e-3", tol="1e-22", zero="0", dkt="0", a="3.0324", b="-34.3", start=""))
    out, paths = pos[0], pos[1:]
    mut = FS_MUT_SLAVE_RATE if o["mutate"] == "slave" else 0
    np_ = int(o["parts"])
    for path in paths:
        z8, meta = load_o(path)
        M, nodes = int(meta["M"]), list(meta["nodes"])
        Ds = mp.mpf(meta.get("D_str", repr(meta["D"])))
        kf = meta.get("kfreeze") if o["kfreeze"] == "state" else None if o["kfreeze"] == "none" else int(o["kfreeze"])
        s = make_solver_s(Ds, M, nodes, kt=meta["kt"] + int(o["dkt"]), kc=meta["kc"], ks=meta["ks"], threads=int(o["threads"]), kfreeze=kf,
                          segs=meta["segs"], mob=float(meta.get("hmob", 0.0)))
        z = [np.ascontiguousarray(p) for p in z8[:np_]]
        n = float(Ds) - 2
        l0 = mp.mpf(2) + mp.mpf(o["a"]) / n + mp.mpf(o["b"]) / n ** 2
        if o["start"]:
            l0 = mp.mpf(o["start"])
        rows, t0 = [], time.time()

        def f(l):
            t = time.time()
            sg, la, piv = det_s(s, z, l, mut)
            rows.append(dict(lam=mp.nstr(l, 30), sign=sg, lndet=la, pivots=piv, sec=round(time.time() - t, 1)))
            return sg, la
        print(f"{os.path.basename(path)}: D {mp.nstr(Ds, 12)} M {M} ks {meta['ks']} kfreeze {kf} parts {np_}, start lam "
              f"{mp.nstr(l0, 12)}", flush=True)
        l, step = l0, math.nan
        if o["zero"] != "only":
            l, step, _ = root(f, l0, l0 + mp.mpf(o["dlam"]) / n, tol=float(o["tol"]))
        zero, zstep = None, None
        if o["zero"] == "lin":
            # det M is linear over 1e-12: its zero from the values at 0 and 1e-12
            h = mp.mpf("1e-12")
            (s0, v0), (s1, v1) = f(mp.mpf(0)), f(h)
            r0 = s0 * s1 * mp.exp(mp.mpf(v0) - mp.mpf(v1))
            zero, zstep = r0 * h / (r0 - 1), 0.0
            print(f"  exact rate 0: det M's zero is off by {float(abs(zero)):.1e} (two dets)", flush=True)
        elif o["zero"] != "0":
            zero, zstep, _ = root(f, mp.mpf("1e-3") / n, mp.mpf("2e-3") / n, tol=1e-30)
            print(f"  exact rate 0: det M's zero is off by {float(abs(zero)):.1e} (last step {zstep:.1e})", flush=True)
        rec = dict(D=mp.nstr(Ds, 50), M=M, ks=meta["ks"], kfreeze=kf, parts=np_, kt=meta["kt"] + int(o["dkt"]), hmob=meta.get("hmob", 0.0), lam=mp.nstr(l, 30),
                   gamma=mp.nstr(1 / l, 30), last_step=step, forecast=mp.nstr(l0, 15), Delta=mp.nstr(sum(map(mp.mpf, (float(p[-1]) for p in z8))), 30),
                   zero_off=None if zero is None else float(abs(zero)), dets=rows, seconds=round(time.time() - t0, 1), state=os.path.basename(path), mutate=o["mutate"])
        print(f"  lam {rec['lam']}, gamma {mp.nstr(1 / l, 20)}, last step {step:.1e}, off the forecast by {float(l - l0):+.2e} "
              f"[{rec['seconds']} s, {len(rows)} dets]", flush=True)
        with open(out, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
    return 0


def main():
    if len(sys.argv) < 3 or sys.argv[1] not in ("check", "run"):
        sys.exit(__doc__)
    with mp.workdps(60):
        return dict(check=cmd_check, run=cmd_run)[sys.argv[1]](sys.argv[2:])


if __name__ == "__main__":
    sys.exit(main())
