#!/usr/bin/env python3
"""The second echoing solution below D 250: its form-S states as form-A double-double states, their real growth rates,
the argument-principle count of det M(lambda) around the expected zeros 0, lam_g and the real rate, and the table (#1326).

    python3 second_low.py convert STATE_S.npz OUT.npz [--kc=N] [--ks=N]
        a form-S state (octo-double, hp/form_s.py) as form A's vector in double-double (form_s.form_a_dd), saved in
        hp/modecount_common.py's layout (nodes and kt of the state; kc and ks as given, else the state's)
    python3 second_low.py refit STATE_A.npz OUT.npz [--u=MIN(0.075, 7.5/(D-2))] [--kf=13]
        nodes added toward the horizon until its u-series converges at the last node (the Moebius horizon of form S
        converges where the plain u-series of the layout of form A does not). The new node's state is the series'
        value in float64, which errs by about 1e-16 e^((D-2) u): at D 250 and u 0.075 that leaves |F| 5e-8 and the
        re-solve moves Delta by 1.2e-7 (u 0.03: 4e-13 and 1e-12), so u shrinks with D
    python3 second_low.py rates STATE.npz [--lo=0.2 --hi=6.6 --n=12] [--lams=a,b,c] [--kf=13|none] [--threads=1]
        sign and ln|det M| at real lambda (hpkernel's mode_det), and the root in every interval where the sign changes
        (hp/gamma_dd.py find_lam in the bracket). lam_g = 1 + <c1> is printed beside them
    python3 second_low.py count STATE.npz --lam=L1 [--also=Z,Z] [--M=N] [--kf=13|none] [--threads=1] [--data=DIR]
            [--tag=NAME] [--a1= --a2= --aR= --aL= --aLL= --h0= --tol= --Im2= --alias=] --allow_unraw
        modecount_wind.count with the expected zeros 0, lam_g, L1 (the real growth rate) and the real values of --also
        (each with its copies 2 i k omega). Boxes and outputs are modecount_wind.py's; wind(g) above 0 in a box is a
        zero that is not expected, and a box with wind(g) = 0 holds exactly its expected ones
    python3 second_low.py csv OUT.csv POINTS.json
        hp/data/second_solution_low.csv from the records of the walk and the counts (a list of dicts)

--mutate=nolam (count): leaves the real rate out of the expected zeros; the box that holds it must then count 1 more.
"""
import csv
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "modecount_cx", "build"))


def parse(argv):
    args = [a for a in argv if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in argv if a.startswith("--"))
    return args, opts


def cmd_convert(argv):
    import mpmath as mp
    from form_s import form_a_dd
    from hpkernel.driver import save
    from octo_corrector import load_o
    (path, out), o = parse(argv)
    z8, meta = load_o(path)
    zh, zl = form_a_dd(z8, meta)
    with mp.workdps(60):
        D = float(mp.mpf(meta["D_str"]))
    m = dict(D=D, D_str=meta["D_str"], M=int(meta["M"]), nodes=list(meta["nodes"]), kt=int(meta.get("kt", 36)),
             kc=int(o.get("kc", meta["kc"])), ks=int(o.get("ks", meta["ks"])), form="A", kfreeze=meta.get("kfreeze"),
             source=f"second_low.py convert {os.path.basename(path)}")
    save(out, np.ascontiguousarray(zh), np.ascontiguousarray(zl), m)
    print(f"D {meta['D_str']}: Delta {float(zh[-1]) + float(zl[-1]):.15f}, kc {m['kc']}, ks {m['ks']}; saved {out}")


def cmd_refit(argv):
    """a form-A state with one node added at horizon distance u = --u, its state from the horizon series, which
    must converge there (add_node halves the last node's distance and would place a node outside the radius)"""
    from hpkernel.driver import load, save
    from modecount_common import _series_at, build_solver, series_tail
    (path, out), o = parse(argv)
    zh, zl, meta = load(path)
    kf = None if o.get("kf") == "none" else int(o.get("kf", 13))
    M, nodes = meta["M"], list(meta["nodes"])
    K, u = len(nodes), float(o.get("u", min(0.075, 7.5 / (meta["D"] - 2))))
    s = build_solver(meta, zh, zl, M, kf, 1)
    t = series_tail(s, zh, zl, meta, 1)
    print(f"  nodes {nodes}: horizon series tail {t['tail']:.1e}, ratio {t['ratio']:.3f} at u = {t['x']:g}")
    zh, zl = np.asarray(zh), np.asarray(zl)
    v = _series_at(s, zh, zl, 1, u)
    k0 = 2 * M + 4 * M * K
    zh, zl = np.concatenate([zh[:k0], v, zh[k0:]]), np.concatenate([zl[:k0], np.zeros_like(v), zl[k0:]])
    meta = dict(meta, nodes=nodes + [1.0 - u], nodes_added=[1.0 - u], source=meta.get("source", "") + " + refit")
    zh, zl = np.ascontiguousarray(zh), np.ascontiguousarray(zl)
    s = build_solver(meta, zh, zl, M, kf, 1)
    t = series_tail(s, zh, zl, meta, 1)
    print(f"  nodes {meta['nodes']}: horizon series tail {t['tail']:.1e}, ratio {t['ratio']:.3f} at u = {t['x']:g}")
    save(out, zh, zl, meta)
    print(f"saved {out}")


def kf_of(o, D):
    if "kf" not in o:
        return "default"
    return None if o["kf"] == "none" else int(o["kf"])


def cmd_rates(argv):
    from gamma_dd import find_lam
    from modecount_common import setup
    (path,), o = parse(argv)
    st = setup(path, M=int(o["M"]) if "M" in o else None, threads=int(o.get("threads", 1)), kf=kf_of(o, None),
               fmax=float(o.get("fmax", 1e-20)))
    lams = [float(x) for x in o["lams"].split(",")] if "lams" in o else \
        list(np.linspace(float(o.get("lo", 0.2)), float(o.get("hi", 6.6)), int(o.get("n", 12))))
    print(f"D {st.D}, M {st.M}, kfreeze {st.kf}, |F| {st.F:.1e}, Delta {st.Delta:.12f}, lam_g {st.lam_g:.10f}", flush=True)
    rows = []
    for lam in lams:
        t = time.time()
        sg, la, pmin, pmax = st.s.mode_det(st.zh, st.zl, float(lam), 0.0)
        rows.append((lam, sg, la))
        print(f"  lam {lam:.6f}  sign {sg:+.0f}  ln|det| {la:.4f}  ({time.time() - t:.1f} s)", flush=True)
    for (a, sa, _), (b, sb, _) in zip(rows[:-1], rows[1:]):
        if sa != sb:
            r, nz, nev = find_lam(st.s, st.zh, st.zl, 0.5 * (a + b), bracket=(a, b), xtol=1e-13)
            print(f"  sign change in ({a:.4f}, {b:.4f}): root {r:.12f}  ({nev} determinants)", flush=True)


def cmd_count(argv):
    from gamma_dd import gamma_formula  # noqa: F401
    import modecount_wind as W
    from modecount_common import horizon_poles, setup
    from raw_out import require_raw
    (path,), o = parse(argv)
    data = o.get("data", W.DATA)
    logs = []

    def log(m):
        print(m, flush=True)
        logs.append(m)
    st = setup(path, M=int(o["M"]) if "M" in o else None, threads=int(o.get("threads", 1)), kf=kf_of(o, None), log=log,
               fmax=float(o.get("fmax", 1e-15)))
    tag = o.get("tag", f"D{st.D:.4f}_M{st.M}")
    logf = os.path.join(data, f"modecount_{tag}.log")
    res = o.get("res", os.path.join(data, "modecount_results.jsonl"))
    require_raw(logf, res)
    lf = open(logf, "a")
    for m in logs:
        lf.write(m + "\n")

    def log2(m):
        print(m, flush=True)
        lf.write(m + "\n")
        lf.flush()
    lam1 = float(o["lam"])
    expected = [0.0, st.lam_g] + ([] if o.get("mutate") == "nolam" else [lam1]) + \
        [float(x) for x in o.get("also", "").split(",") if x]
    log2(f"=== {time.strftime('%Y-%m-%d %H:%M:%S')}  {os.path.basename(path)}: D {st.D}, M {st.M}, kfreeze {st.kf}, |F| "
         f"{st.F:.1e}; Delta {st.Delta:.12f}, omega {st.omega:.6f}; lam_g {st.lam_g:.10f}; real rate {lam1}; "
         f"expected zeros {expected}")
    poles = [p for _, p in horizon_poles(st)]
    info = dict(D=st.D, M=st.M, kfreeze=st.kf, F=st.F, state=os.path.basename(path), solver="dd (hp + modecount_cx)",
                Delta=st.Delta, omega=st.omega, lam_g=st.lam_g, lam_f=lam1)
    W.count(lambda re, im: st.det(re, im), info, poles, dict(o, data=data), log2, tag, res, expected=expected)


def cmd_csv(argv):
    (out, pts), _ = parse(argv)
    cols = ["D", "Delta", "F", "M", "growing", "real_rates", "complex_rates", "lam_g", "source"]
    rows = json.load(open(pts))
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "") for c in cols])
    print(f"{len(rows)} rows -> {out}")


def main():
    cmds = dict(convert=cmd_convert, refit=cmd_refit, rates=cmd_rates, count=cmd_count, csv=cmd_csv)
    if len(sys.argv) < 2 or sys.argv[1] not in cmds:
        raise SystemExit(__doc__)
    cmds[sys.argv[1]](sys.argv[2:])


if __name__ == "__main__":
    main()
