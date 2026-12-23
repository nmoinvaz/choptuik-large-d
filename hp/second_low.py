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
    python3 second_low.py rates STATE.npz [--lo=0.2 --hi=6.6 --n=12] [--lams=a,b,c] [--kf=13|none] [--threads=1] [--ball=PREC]
        sign and ln|det M| at real lambda (hpkernel's mode_det), and the root in every interval where the sign changes
        (hp/gamma_dd.py find_lam in the bracket). lam_g = 1 + <c1> is printed beside them. --ball=PREC takes the sign and
        ln|det| of the exact determinant of the double-double matrix (python-flint at PREC bits) and prints the
        brackets only
    python3 second_low.py count STATE.npz --lam=L1 [--also=Z,Z] [--M=N] [--kf=13|none] [--threads=1] [--data=DIR]
            [--tag=NAME] [--a1= --a2= --aR= --aL= --aLL= --h0= --tol= --Im2= --alias=] [--procs=N] [--ball=PREC | --octo=PREC] [--boxes=B0,B1a,..] --allow_unraw
        modecount_wind.count with the expected zeros 0, lam_g, L1 (the real growth rate) and the real values of --also
        (each with its copies 2 i k omega). Boxes and outputs are modecount_wind.py's; wind(g) above 0 in a box is a
        zero that is not expected, and a box with wind(g) = 0 holds exactly its expected ones
    python3 second_low.py precision STATE.npz --pts="RE,IM;RE,IM" [--ulp] [--prec=320] [--ulp_tol=1e-6] [--out=FILE.json]
        det M at the points as the double-double LU, the exact determinant of the double-double matrix and of the
        octo-double matrix (the reference), and the last rounded to double-double; the phase errors against the
        reference. With --ulp the reference is also taken one ulp of Re lambda up and must move by less than --ulp_tol
        rad (exit 1 if not); --mutate=double (reference from the first part only) must fail it
    python3 second_low.py locate STATE.npz --circles="RE,IM,R;RE,IM,R" --tag=NAME --data=DIR [--octo=PREC | --ball=PREC]
            [--procs=N] [--kf=13] [--tol=1.5] [--n0=16] --allow_unraw
        modecount_circle's winding of det M on each circle and, where it is 1, the zero inside with its error estimate
    python3 second_low.py grid STATE.npz --re=LO,HI,N --im=LO,HI,N --tag=NAME --data=DIR [--procs=N] [--octo|--ball=PREC]
            [--kf=13] --allow_unraw
        the winding of det M's phase round every cell of an N x N grid (zeros minus poles in it), the cells with
        winding != 0, and the total against the winding round the rectangle; exit 1 on an unresolved cell (a phase step
        above pi/2) or a mismatch. --mutate=skip drops the last column's cells' last step: it must exit 1
    python3 second_low.py compare STATE.npz CACHE.jsonl [--max=0.1] [--stride=N] [--out=FILE.json]
        the double-double LU's phase at every point of an octo-double count's cache against the octo value there; exit 1
        when the largest error exceeds --max (the count in double-double would not have been valid). --mutate=shift
        compares with the next point's value instead (the control)
    python3 second_low.py csv OUT.csv POINTS.json
        hp/data/second_solution_low_modes.csv from the records of the walk and the counts (a list of dicts); as written:
        python3 second_low.py csv data/second_solution_low_modes.csv data/second_solution_low_modes.json

--procs=N (count): N worker processes evaluate the determinants the count will ask for, in rounds, before it runs (see
prefetch); the count's result is the sequential one, since it then reads every value from its cache.

--octo=PREC (count): det M is the exact determinant, at PREC bits, of the matrix assembled in octo-double from the
double-double state (10 to 12 minutes a point at D 250); the tag gets _octo<PREC>.
--ball=PREC (count): det M is the exact determinant of the double-double matrix at PREC bits (python-flint), not the
double-double LU's, whose rounding turns the phase by up to 3 rad at D 250; the tag gets _ball<PREC>. --boxes= counts
only these boxes of modecount_wind.py (and follows only their edges).

--mutate=nolam (count): leaves the real rate out of the expected zeros; the box that holds it must then count 1 more.
--mutate=nanleak, --mutate=perturb (count with --procs): the controls of prefetch's two checks, both must exit 1.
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


def boxes_of(o):
    return o["boxes"].split(",") if "boxes" in o else None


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
    ball = int(o.get("ball", 0))
    for lam in lams:
        t = time.time()
        if ball:
            from modecount_qdet import ball_det_real
            h, l = st.s.mode_matrix(st.zh, st.zl, float(lam), 0.0)
            sg, la, rad = ball_det_real(np.asarray(h), np.asarray(l), ball)
        else:
            sg, la, pmin, pmax = st.s.mode_det(st.zh, st.zl, float(lam), 0.0)
        rows.append((lam, sg, la))
        print(f"  lam {lam:.6f}  sign {sg:+.0f}  ln|det| {la:.4f}  ({time.time() - t:.1f} s)", flush=True)
    for (a, sa, _), (b, sb, _) in zip(rows[:-1], rows[1:]):
        if sa != sb and ball:
            print(f"  sign change in ({a:.4f}, {b:.4f})", flush=True)
        elif sa != sb:
            r, nz, nev = find_lam(st.s, st.zh, st.zl, 0.5 * (a + b), bracket=(a, b), xtol=1e-13)
            print(f"  sign change in ({a:.4f}, {b:.4f}): root {r:.12f}  ({nev} determinants)", flush=True)


def octo_matrix(st, re, im, parts=8):
    """the complex mode matrix at lambda = re + i im in octo-double (hpkernel's mode_matrix_o) on the state's double-double
    value: (real parts, imaginary parts), eight arrays of n x n each; parts < 8 drops the last ones (the control)"""
    z8 = [st.zh, st.zl] + [np.zeros_like(st.zh)] * 6
    r, i = st.s.mode_matrix_o(z8, (float(re), 0.0), (float(im), 0.0), 0)
    return [np.asarray(p) for p in r][:parts], [np.asarray(p) for p in i][:parts]


def ball_octo(R, I, prec):
    """(ln|det|, arg, radius of ln|det|, radius of arg) of the matrix whose entries are the exact sums of the parts"""
    from flint import acb, acb_mat, ctx
    ctx.prec = prec
    n = R[0].shape[0]
    A = None
    for Rk, Ik in zip(R, I):
        if not (np.any(Rk != 0) or np.any(Ik != 0)):
            continue
        Ak = acb_mat([[acb(float(Rk[i, j]), float(Ik[i, j])) for j in range(n)] for i in range(n)])
        A = Ak if A is None else A + Ak
    lg = A.det().log()
    return float(lg.real.mid()), float(lg.imag.mid()), float(lg.real.rad()), float(lg.imag.rad())


def make_det(st, ball, octo=0):
    """det M at complex lambda as (ln|det|, arg, pmin, pmax): the double-double LU's (hpkernel's mode_det), or with
    ball = PREC the exact determinant of the double-double matrix from python-flint's ball LU at PREC bits (the
    LU's rounding changes the phase by up to 3 rad at D 250, modecount_qdet.py), or with octo = PREC the exact
    determinant at PREC bits of the matrix assembled in octo-double (the double-double matrix's own rounding turns the
    phase by up to 3 rad there too); pmin then holds the ball's radius"""
    if octo:
        def det(re, im):
            b = ball_octo(*octo_matrix(st, re, im), octo)
            return b[0], b[1], b[3], float("nan")
        return det
    if not ball:
        return lambda re, im: tuple(st.det(re, im))
    from modecount_qdet import ball_det

    def det(re, im):
        b = ball_det(*[np.ascontiguousarray(x) for x in st.c.mode_matrix(st.zh, st.zl, float(re), float(im))], ball)
        return b[0], b[1], b[3], float("nan")
    return det


_PF = {}


def _pf_init(path, kf, fmax, ball, octo):
    try:
        import ctypes
        ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
    except (AttributeError, OSError):
        pass
    from modecount_common import setup
    _PF["det"] = make_det(setup(path, threads=1, kf=kf, log=lambda m: None, fmax=fmax), ball, octo)


def _pf_eval(pt):
    t = time.time()
    return pt, tuple(_PF["det"](*pt)), round(time.time() - t, 2)


def prefetch(polished, kf, fmax, ball, octo, info, poles, expected, o, tag, data, procs, log):
    """Fill the evaluation cache of a count with PROCS worker processes before the count runs. Rounds of the count run
    on a scratch copy of the cache, where a missing determinant is NaN (a NaN step triggers no bisection); the points
    it asked for are evaluated in parallel and appended to the real cache; the loop ends when a round asks for none.
    The real count that follows then finds every point in its cache, so its result is the sequential count's.
    --mutate=nanleak appends the scratch cache instead (the cache check must fail), --mutate=perturb moves the
    second worker's copy of the first point (the worker-against-worker check must fail)."""
    import json
    import multiprocessing
    import shutil
    import modecount_wind as W
    ctag = o.get("cache", tag)
    stag = ctag + "_spec"
    cache = os.path.join(data, f"modecount_{ctag}_evals.jsonl")
    scache = os.path.join(data, f"modecount_{stag}_evals.jsonl")
    sres = os.path.join(data, f"modecount_{stag}_results.jsonl")
    nan = float("nan")
    checked = False
    t0 = time.time()
    with multiprocessing.get_context("spawn").Pool(procs, _pf_init, (polished, kf, fmax, ball, octo)) as pool:
        for rnd in range(1, 400):
            if os.path.exists(cache):
                shutil.copyfile(cache, scache)
            elif os.path.exists(scache):
                os.remove(scache)
            misses = []

            def det_fn(re, im):
                misses.append((re, im))
                return nan, nan, nan, nan
            err = None
            try:
                W.count(det_fn, info, poles, dict(o, data=data, cache=stag), lambda m: None, stag, sres, expected=expected,
                        boxes_only=boxes_of(o))
            except Exception as e:  # noqa: BLE001 (a NaN in the real-axis fit stops the first rounds)
                err = e
            pts = sorted(set(misses))
            if not pts:
                if err is not None:
                    raise err
                break
            if o.get("mutate") == "nanleak":
                with open(cache, "a") as f:
                    f.write(open(scache).read())
                continue
            first = []
            if not checked:
                checked = True
                d = 1e-9 if o.get("mutate") == "perturb" else 0.0
                first = [pool.apply_async(_pf_eval, (pts[0],)), pool.apply_async(_pf_eval, ((pts[0][0] + d, pts[0][1]),))]
            with open(cache, "a") as f:
                for pt, r, sec in pool.imap_unordered(_pf_eval, pts[1:] if first else pts, 1):
                    f.write(json.dumps(dict(re=pt[0], im=pt[1], lnabs=r[0], arg=r[1], pmin=r[2], pmax=r[3], sec=sec)) + "\n")
                    f.flush()
            if first:
                (pt, r1, sec), (_, r2, _) = first[0].get(), first[1].get()
                with open(cache, "a") as f:
                    f.write(json.dumps(dict(re=pt[0], im=pt[1], lnabs=r1[0], arg=r1[1], pmin=r1[2], pmax=r1[3], sec=sec)) + "\n")
                if [None if math.isnan(x) else x for x in r1] != [None if math.isnan(x) else x for x in r2]:
                    raise SystemExit(f"two workers' determinants at {pt} differ: {r1} against {r2}")
                log(f"  prefetch: two workers agree bit for bit at {pt}")
            log(f"  prefetch round {rnd}: {len(pts)} determinants, {time.time() - t0:.0f} s since the start")
    bad = [r for r in map(json.loads, open(cache)) if not all(math.isfinite(r[k]) for k in ("lnabs", "arg"))]
    if bad:
        raise SystemExit(f"{len(bad)} cached determinants are not finite, e.g. {bad[0]}")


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
    ball, octo = int(o.get("ball", 0)), int(o.get("octo", 0))
    tag = o.get("tag", f"D{st.D:.4f}_M{st.M}") + (f"_ball{ball}" if ball else "") + (f"_octo{octo}" if octo else "")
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
    det = make_det(st, ball, octo)
    procs = int(o.get("procs", 1))
    if procs > 1:
        from hpkernel.driver import save
        polished = os.path.join(data, f"modecount_{tag}_state.npz")
        save(polished, st.zh, st.zl, st.meta)
        prefetch(polished, kf_of(o, None), float(o.get("fmax", 1e-15)), ball, octo, info, poles, expected, o, tag, data, procs,
                 log2)
    W.count(det, info, poles, dict(o, data=data), log2, tag, res, expected=expected, boxes_only=boxes_of(o))


def cmd_precision(argv):
    """det M at the given points four ways: the double-double LU's, the exact determinant of the double-double matrix,
    the exact determinant of the octo-double matrix (the reference), and the exact determinant of the octo-double
    matrix rounded to double-double (parts 0 and 1: the control, which must show the rounding's phase error). Exits 1
    when the octo reference moves by more than --ulp_tol (default 1e-6 rad) in phase for one ulp of Re lambda (--ulp):
    it is smooth to 1e-16 times the slope if it is accurate. --mutate=double builds the reference from the first part
    only (double precision), which must make --ulp fail."""
    import json
    from modecount_common import setup
    from modecount_qdet import ball_det
    (path,), o = parse(argv)
    st = setup(path, threads=1, kf=kf_of(o, None), fmax=float(o.get("fmax", 1e-20)), log=lambda m: None)
    prec = int(o.get("prec", 320))
    parts = 1 if o.get("mutate") == "double" else 8
    wrap = lambda a: math.remainder(a, 2 * math.pi)  # noqa: E731
    recs, bad = [], False
    for spec in o["pts"].split(";"):
        re, im = (float(x) for x in spec.split(","))
        dd = st.det(re, im)
        b = ball_det(*[np.ascontiguousarray(x) for x in st.c.mode_matrix(st.zh, st.zl, re, im)], prec)
        R, I = octo_matrix(st, re, im, parts)
        oc = ball_octo(R, I, prec)
        rd = ball_octo(R[:2], I[:2], prec)
        r = dict(lam=[re, im], dd_lu=dict(lndet=dd[0], arg=dd[1]), dd_ball=dict(lndet=b[0], arg=b[1]),
                 octo=dict(lndet=oc[0], arg=oc[1], rad_arg=oc[3]), octo_rounded=dict(lndet=rd[0], arg=rd[1]),
                 err_lu=wrap(dd[1] - oc[1]), err_ddmatrix=wrap(b[1] - oc[1]), err_rounded=wrap(rd[1] - oc[1]))
        if "ulp" in o:
            re2 = float(np.nextafter(re, np.inf))
            R2, I2 = octo_matrix(st, re2, im, parts)
            o2 = ball_octo(R2, I2, prec)
            r["ulp"] = dict(darg=wrap(o2[1] - oc[1]), dlndet=o2[0] - oc[0])
        bad = bad or ("ulp" in r and abs(r["ulp"]["darg"]) > float(o.get("ulp_tol", 1e-6)))
        recs.append(r)
        print(f"lambda {re} {im:+}i: octo ln|det| {oc[0]:.9f} arg {oc[1]:+.9f} (ball radius {oc[3]:.0e}); phase errors against it: "
              f"double-double LU {r['err_lu']:+.2e}, double-double matrix {r['err_ddmatrix']:+.2e}, octo rounded to "
              f"double-double {r['err_rounded']:+.2e}" + (f"; one ulp up in Re: d arg {r['ulp']['darg']:+.1e}" if "ulp" in r else ""),
              flush=True)
    if "out" in o:
        json.dump(dict(state=os.path.basename(path), D=st.D, F=st.F, prec=prec, points=recs), open(o["out"], "w"), indent=1)
    if bad:
        print("FAIL: the octo-double reference is not smooth at one ulp of Re lambda")
        raise SystemExit(1)


def cmd_locate(argv):
    """modecount_circle.circle (winding of det M on a circle and, for winding 1, the zero inside with its error estimate)
    on each circle RE,IM,R, the determinants taken by --procs workers in rounds as count's prefetch does (a missing
    determinant is NaN in a round that only collects the points it asks for), then one real run on the cache"""
    import json
    import multiprocessing
    import modecount_circle as C
    from modecount_common import setup
    from hpkernel.driver import save
    from raw_out import require_raw
    (path,), o = parse(argv)
    data = o["data"]
    ball, octo, procs = int(o.get("ball", 0)), int(o.get("octo", 0)), int(o.get("procs", 1))
    st = setup(path, threads=1, kf=kf_of(o, None), fmax=float(o.get("fmax", 1e-20)), log=print)
    tag = o["tag"] + (f"_ball{ball}" if ball else "") + (f"_octo{octo}" if octo else "")
    cache = os.path.join(data, f"modecount_{tag}_evals.jsonl")
    res = os.path.join(data, f"modecount_{tag}_circles.jsonl")
    require_raw(cache, res)
    polished = os.path.join(data, f"modecount_{tag}_state.npz")
    save(polished, st.zh, st.zl, st.meta)
    tol, n0 = float(o.get("tol", 1.5)), int(o.get("n0", 16))
    nan = float("nan")

    def load():
        d = {}
        if os.path.exists(cache):
            for line in open(cache):
                r = json.loads(line)
                d[(r["re"], r["im"])] = r
        return d

    def runner(d, misses):
        def det(lam):
            r = d.get((float(lam.real), float(lam.imag)))
            if r is None:
                if misses is None:
                    raise RuntimeError(f"{lam} is not in the cache")
                misses.append((float(lam.real), float(lam.imag)))
                return nan, nan
            return r["lnabs"], r["arg"]
        return det
    with multiprocessing.get_context("spawn").Pool(procs, _pf_init, (polished, kf_of(o, None), float(o.get("fmax", 1e-20)),
                                                                     ball, octo)) as pool:
        for spec in o["circles"].split(";"):
            cr, ci, R = (float(x) for x in spec.split(","))
            t0 = time.time()
            for rnd in range(1, 200):
                misses = []
                try:
                    C.circle(runner(load(), misses), complex(cr, ci), R, tol, n0, o.get("mutate"), engine="py")
                except Exception as e:  # noqa: BLE001 (NaN steps in the first rounds)
                    err = e
                else:
                    err = None
                pts = sorted(set(misses))
                if not pts:
                    if err is not None:
                        raise err
                    break
                with open(cache, "a") as f:
                    for pt, r, sec in pool.imap_unordered(_pf_eval, pts, 1):
                        f.write(json.dumps(dict(re=pt[0], im=pt[1], lnabs=r[0], arg=r[1], pmin=r[2], pmax=r[3], sec=sec)) + "\n")
                        f.flush()
                print(f"  circle ({cr}, {ci}) R {R}: round {rnd}, {len(pts)} determinants, {time.time() - t0:.0f} s", flush=True)
            rec = C.circle(runner(load(), None), complex(cr, ci), R, tol, n0, o.get("mutate"), engine="py")
            rec = dict(D=st.D, M=st.M, kfreeze=st.kf, F=st.F, tag=tag, **rec, time=time.strftime("%Y-%m-%d %H:%M:%S"))
            with open(res, "a") as f:
                f.write(json.dumps(rec) + "\n")
            pos = ""
            if "zeros" in rec:
                pos = "; zeros " + ", ".join(f"{a:.9f} {b:+.9f}i (estimate {e:.1e})" for (a, b), e in zip(rec["zeros"], rec["zeros_est"]))
            print(f"  circle |lam - ({cr:.6f} {ci:+.6f}i)| = {R}: winding of det M {rec['winding']:+.6f}, {rec['points']} points, max step "
                  f"{rec['max_step']:.3f} rad, resolved {rec['resolved']}{pos}", flush=True)


def cmd_grid(argv):
    """winding of det M's phase around every cell of a grid (zeros minus poles in the cell): det M on the grid's nodes by
    --procs workers, then the sum of the wrapped phase steps round each cell over 2 pi. A cell whose four steps are
    all below pi/2 has an exact winding; a cell with a step above --tol (pi/2) is flagged as unresolved. Prints the
    cells with winding != 0 and the total. --mutate=skip leaves out the nodes' last column from the sum (the total
    must then differ from the sum over the boundary of the rectangle, which grid also forms: exit 1 on a mismatch)"""
    import json
    import multiprocessing
    from modecount_common import setup
    from hpkernel.driver import save
    from raw_out import require_raw
    (path,), o = parse(argv)
    data = o["data"]
    ball, octo, procs = int(o.get("ball", 0)), int(o.get("octo", 0)), int(o.get("procs", 1))
    st = setup(path, threads=1, kf=kf_of(o, None), fmax=float(o.get("fmax", 1e-20)), log=print)
    tag = o["tag"] + (f"_ball{ball}" if ball else "") + (f"_octo{octo}" if octo else "")
    cache = os.path.join(data, f"modecount_{tag}_evals.jsonl")
    require_raw(cache)
    polished = os.path.join(data, f"modecount_{tag}_state.npz")
    save(polished, st.zh, st.zl, st.meta)
    r0, r1, nr = (float(x) for x in o["re"].split(","))
    i0, i1, ni = (float(x) for x in o["im"].split(","))
    nr, ni = int(nr), int(ni)
    res_ = np.linspace(r0, r1, nr + 1)
    ims_ = np.linspace(i0, i1, ni + 1)
    have = {}
    if os.path.exists(cache):
        for line in open(cache):
            r = json.loads(line)
            have[(r["re"], r["im"])] = r
    pts = [(float(a), float(b)) for a in res_ for b in ims_ if (float(a), float(b)) not in have]
    with multiprocessing.get_context("spawn").Pool(procs, _pf_init, (polished, kf_of(o, None), float(o.get("fmax", 1e-20)),
                                                                     ball, octo)) as pool, open(cache, "a") as f:
        for pt, r, sec in pool.imap_unordered(_pf_eval, pts, 1):
            have[pt] = dict(re=pt[0], im=pt[1], lnabs=r[0], arg=r[1])
            f.write(json.dumps(dict(re=pt[0], im=pt[1], lnabs=r[0], arg=r[1], pmin=r[2], pmax=r[3], sec=sec)) + "\n")
            f.flush()
    wrap = lambda a: math.remainder(a, 2 * math.pi)  # noqa: E731
    tol = float(o.get("tol", math.pi / 2))
    ph = lambda a, b: have[(float(a), float(b))]["arg"]  # noqa: E731
    total, bad, cells = 0, 0, []
    for i in range(nr):
        for j in range(ni):
            c = [(res_[i], ims_[j]), (res_[i + 1], ims_[j]), (res_[i + 1], ims_[j + 1]), (res_[i], ims_[j + 1])]
            steps = [wrap(ph(*c[(k + 1) % 4]) - ph(*c[k])) for k in range(4)]
            if o.get("mutate") == "skip" and i == nr - 1:
                steps = steps[:3]
            w = sum(steps) / (2 * math.pi)
            wi = round(w)
            if max(abs(x) for x in steps) > tol or abs(w - wi) > 1e-6:
                bad += 1
                cells.append((i, j, w, "UNRESOLVED"))
            elif wi:
                cells.append((i, j, wi, ""))
            total += wi
    edge = [(res_[i], ims_[0]) for i in range(nr)] + [(res_[nr], ims_[j]) for j in range(ni)] + \
           [(res_[i], ims_[ni]) for i in range(nr, 0, -1)] + [(res_[0], ims_[j]) for j in range(ni, 0, -1)]
    rim = sum(wrap(ph(*edge[(k + 1) % len(edge)]) - ph(*edge[k])) for k in range(len(edge))) / (2 * math.pi)
    for i, j, w, flag in cells:
        print(f"  cell Re ({res_[i]:.4f}, {res_[i + 1]:.4f}) Im ({ims_[j]:.4f}, {ims_[j + 1]:.4f}): winding {w} {flag}")
    print(f"{nr * ni} cells, {bad} unresolved, sum of the cells' windings {total}, winding round the rectangle {rim:+.6f}")
    if bad or abs(rim - total) > 1e-6:
        raise SystemExit(1)


def cmd_compare(argv):
    """the double-double LU's phase of det M at every point of an octo-double count's cache (--octo, the evaluation
    cache of a count: <data>/modecount_<tag>_evals.jsonl), against the octo-double value stored there. Prints the
    largest phase error and where, and exits 1 when it exceeds --max (0.1 rad): a count in double-double would not
    have been valid. --mutate=shift pairs each point with the next one's stored value (the control: the errors must
    then exceed --max wherever the phase moves by that much between neighbours)"""
    import json
    from modecount_common import setup
    (path, cache), o = parse(argv)
    st = setup(path, threads=1, kf=kf_of(o, None), fmax=float(o.get("fmax", 1e-20)), log=lambda m: None)
    recs = sorted((json.loads(x) for x in open(cache)), key=lambda r: (r["im"], r["re"]))
    recs = [r for r in recs if math.isfinite(r["arg"])]
    if "stride" in o:
        recs = recs[::int(o["stride"])]
    errs = []
    for i, r in enumerate(recs):
        ref = recs[(i + 1) % len(recs)] if o.get("mutate") == "shift" else r
        dd = st.det(r["re"], r["im"])
        errs.append((math.remainder(dd[1] - ref["arg"], 2 * math.pi), dd[0] - ref["lnabs"], r["re"], r["im"]))
        print(f"  lambda {r['re']:.6f} {r['im']:+.6f}i: double-double LU phase error {errs[-1][0]:+.3e} rad, d ln|det| {errs[-1][1]:+.2e}",
              flush=True)
    worst = max(errs, key=lambda e: abs(e[0]))
    print(f"{len(errs)} points; largest phase error {worst[0]:+.3e} rad at {worst[2]:.6f} {worst[3]:+.6f}i; "
          f"{sum(abs(e[0]) > float(o.get('max', 0.1)) for e in errs)} above {o.get('max', 0.1)} rad")
    if "out" in o:
        json.dump([dict(re=e[2], im=e[3], dphase=e[0], dlndet=e[1]) for e in errs], open(o["out"], "w"), indent=1)
    if abs(worst[0]) > float(o.get("max", 0.1)):
        raise SystemExit(1)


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
    cmds = dict(convert=cmd_convert, refit=cmd_refit, rates=cmd_rates, count=cmd_count, precision=cmd_precision,
                compare=cmd_compare, locate=cmd_locate, grid=cmd_grid, csv=cmd_csv)
    if len(sys.argv) < 2 or sys.argv[1] not in cmds:
        raise SystemExit(__doc__)
    cmds[sys.argv[1]](sys.argv[2:])


if __name__ == "__main__":
    main()
