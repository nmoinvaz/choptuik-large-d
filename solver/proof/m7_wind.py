#!/usr/bin/env python3
"""Winding count of the H-tuned outer residual r1 of the M-harmonic inner problem on an (A, w/w_inf) grid (#1272), in
the multiprecision numerics of m7_zero_mp.py (certify_M.numerics_point: Taylor order 30, 256 bits, local tolerance
1e-32; Newton steps at 768 bits). Numerics, not a certificate.

At a fixed (A, w/w_inf) the harmonics B3..CM are tuned by Newton steps on the inner conditions (rows 2..M of g) with
(A, w) held, nested as hier.py's levels: an H step (all harmonics), then H5 steps (B5..CM, with B3, C3 held) while
the H5 step is above --h5_rel times the H step (default 1e-3), and always after an H step above --h_lin (default
1e-6), then the next H step. Plain H steps from a state whose harmonics 5 and 7 are off leave the linear range at
M = 7 (#1272 step 5): harmonics 5 and 7 turn a move of B3, C3 into large second-order residuals. Tuned when the H step is at most
--tol (default 1e-14) and r1 differs from the previous evaluation's by at most --agree (default 1e-3) of |r1|. The
rows from harmonic 5 up have gains near 1e5, so |g| right after a step can rise while the step contracts; the
criterion is the step and r1, not |g|. Then
    r1 = g_o + Dg_oH sH        (the outer conditions, rows 0 and 1, with the last H step's linear change added)
is the value of the outer residual on the tuned manifold to second order in sH. Its winding around each grid cell and
around the box counts the zeros of the full system inside (with sign), as the M = 5 count of #1272 did
(raw I1272-mac/m5: grid5.py, gridM.py, bilin.py).

    python3 m7_wind.py tune --A=a --w=w (--p=p0,..,p7 | --from=rec.json [--it=K]) --out=pt.json [--log=pt.log]
                       [--M=7] [--rho=0.12] [--tol=1e-14] [--agree=1e-3] [--h_lin=1e-6] [--h5_rel=1e-3]
                       [--max_evals=14] [--prec=256]
                       [--num_tol=1e-32] [--num_rate=2.0]
        the tuning at one (A, w). --from takes the start from a tuned record (this script's --out, or a
        m7_zero_mp.py run record at iteration --it): its harmonics plus its last H step, moved along its tilt
        C = -Dg_HH^-1 Dg_Ho by the change of (A, w) (first-order predictor); if a tuned record of the point on the
        far side of it, at 2 (A, w)_from - (A, w), lies beside it, also by half of (C_from - C_far) (dA, dw) (second
        order along the line; --quad=0 turns it off). Writes --out after every evaluation.
    python3 m7_wind.py grid --tag=T --dir=D --A=a0,step,na --w=w0,step,nw --seed=I,J:rec.json[:K] [--procs=8]
                       [--procs_file=F] [tune options]
        breadth-first continuation from grid point (I, J), tuned from rec.json: each new point from its solved
        Chebyshev neighbour nearest in index space (ties: same row, then lower index). Each point is a tune run in its
        own process under nice -n 10 (D/T_pts/iI_jJ.json, .log); --procs_file, if it exists, holds a number of
        processes that replaces --procs while the grid runs. Resumable: points with a converged record are kept.
        A point that ends unconverged is retried once, from another solved neighbour (D/T_pts/iI_jJ_try2.json).
        Writes D/T_grid.jsonl (one line per finished point, the last line of a point counts).
    python3 m7_wind.py read --grid=D/T_grid.jsonl [--box=i0,i1,j0,j1] [--mutate=offset] [--zero=A,w]
        the winding of r1's phase around every cell and the box, the largest phase step between neighbours, the zero
        of the bilinear interpolant in each winding cell, and the verdict by the rules of #1272's registration:
        ONE (|box| = 1, exactly one cell winds), NONE (box 0, no cell winds), else UNDECIDED; UNDECIDED too if a
        point is missing or not converged, a phase step exceeds --max_step (default 160 deg), or a point's tuned
        harmonics moved more than --max_move (default 1e-4) from its predicted start. --zero=A,w: the
        stored zero, reported with its distance from the bilinear zero in cells. --mutate=offset drops the columns
        up to and including the one left of the winding cell, so that the box no longer holds it (the control:
        must give box 0 and NONE). Exit 0 always (the verdict is printed).
    python3 m7_wind.py noise --grid=D/T_grid.jsonl --rerun=D/T_noise_iI_jJ.json [--rerun=...]
        r1 of a point against its re-solve (another start and/or another precision): |dr1| / |r1|, and |dr1| /
        (smallest |r1(nbr) - r1(pt)| over its four neighbours), against the bars --bar_cell (1e-3) and --bar_rel
        (1e-3). --mutate=noise adds 1e-2 |r1| to the re-solve's r1: must FAIL. Exit 1 on FAIL.
"""
import cmath
import json
import math
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def opts_of(argv):
    o = {}
    for a in argv:
        if a.startswith("--"):
            k, v = (a[2:].split("=", 1) + [True])[:2]
            if k == "rerun":
                o.setdefault(k, []).append(v)
            else:
                o[k] = v
    return o


# ---------------------------------------------------------------- tuning at fixed (A, w)

def _mp():
    import m7_zero_mp as MZ
    return MZ


def setup(o):
    """M, the path (rho = xi1), and the integration's precision and tolerance (numerics_point reads them at call
    time); returns (MZ, CM, path)"""
    MZ = _mp()
    CM = MZ.CM
    MZ.M = int(o.get("M", 7))
    if "prec" in o:
        CM.PREC = int(o["prec"])
    if "num_tol" in o:
        CM.NUM_TOL = float(o["num_tol"])
    if "num_rate" in o:
        CM.CL.NUM_RATE = float(o["num_rate"])
    path = MZ.set_path(o, "0.12")
    return MZ, CM, path


def lin_parts(CM, g, Dg, sH, M):
    """r1 = g_o + Dg_oH sH and the tilt C = -Dg_HH^-1 Dg_Ho, at KPREC"""
    from flint import arb, arb_mat, ctx
    ctx.prec = CM.KPREC
    m = M + 1
    H = list(range(2, m))
    r1 = [arb(g[i]) + sum((arb(Dg[i][j]) * sH[j] for j in H), arb(0)) for i in (0, 1)]
    DHH = arb_mat([[arb(Dg[i][j]) for j in H] for i in H])
    DHo = arb_mat([[arb(Dg[i][j]) for j in (0, 1)] for i in H])
    X = DHH.solve(DHo)
    C = [[-X[k, c] for c in (0, 1)] for k in range(len(H))]
    return r1, C


def start_from(o, CM, M, A, w):
    """the start p (strings): --p, or --from's tuned harmonics + its last H step + C (dA, dw)"""
    from flint import arb, ctx
    if "p" in o:
        p = o["p"].split(",")
        if len(p) != M + 1:
            raise SystemExit(f"--p has {len(p)} values; M = {M} takes {M + 1}")
        return [A, w] + p[2:], {"p": o["p"]}
    with open(o["from"]) as fh:
        d = json.load(fh)
    if "history" in d and "Dg" in d["history"][0] and "kind" not in d:      # a m7_zero_mp.py run record
        h = d["history"][int(o.get("it", d.get("zero_it", len(d["history"]) - 1)))]
        pin, sH = h["p_in"], [arb(x) for x in h["H_step_vec"]]
        g = [arb(arb(x).mid()) for x in h["g"]]
        Dg = [[arb(arb(x).mid()) for x in r] for r in h["Dg"]]
        _, C = lin_parts(CM, g, Dg, sH, M)
        src = {"from": o["from"], "it": h["it"]}
    else:                                                                   # a tune record of this script
        pin, sH = d["p_final"], [arb(x) for x in d["sH"]]
        C = [[arb(x) for x in r] for r in d["C"]]
        src = {"from": o["from"]}
    ctx.prec = CM.KPREC
    p = [arb(x) for x in pin]
    dA, dw = arb(A) - p[0], arb(w) - p[1]
    C2 = None
    if "C" in d and o.get("quad", "1") != "0":
        # second order along the line: the tuned record on the far side of --from, at (A, w)_from - (dA, dw), if
        # there is one beside --from; then x'' (dA, dw) = (C_from - C_far) (dA, dw) and the start gains half of it
        A2, w2 = float(p[0].mid()) - float(dA.mid()), float(p[1].mid()) - float(dw.mid())
        dirn = os.path.dirname(os.path.abspath(o["from"]))
        for f in sorted(os.listdir(dirn)):
            if not f.endswith(".json") or os.path.join(dirn, f) == os.path.abspath(o["from"]):
                continue
            try:
                with open(os.path.join(dirn, f)) as fh:
                    e = json.load(fh)
            except (OSError, ValueError):
                continue
            if e.get("kind") == "m7_wind tune" and e.get("status") == "converged" and \
                    abs(float(e["A"]) - A2) < 1e-9 and abs(float(e["w"]) - w2) < 1e-9:
                C2 = [[arb(x) for x in r] for r in e["C"]]
                src["quad"] = os.path.join(dirn, f)
                break
    out = [A, w]
    corr = 0.0
    for k in range(M - 1):
        v = p[2 + k] + sH[2 + k] + C[k][0] * dA + C[k][1] * dw
        if C2 is not None:
            c = ((C[k][0] - C2[k][0]) * dA + (C[k][1] - C2[k][1]) * dw) / 2
            corr = max(corr, abs(float(c.mid())))
            v += c
        out.append(v.mid().str(60, radius=False))
    src.update({"from_A": pin[0][:20], "from_w": pin[1][:20], "dA": float(dA.mid()), "dw": float(dw.mid())})
    if C2 is not None:
        src["quad_corr"] = corr
    return out, src


def tune(o):
    MZ, CM, path = setup(o)
    from flint import arb, ctx
    M = MZ.M
    A, w = str(o["A"]), str(o["w"])
    out, log = o["out"], o.get("log")
    tol, h5_rel = float(o.get("tol", 1e-14)), float(o.get("h5_rel", 1e-3))
    h_lin, agree = float(o.get("h_lin", 1e-6)), float(o.get("agree", 1e-3))
    max_evals = int(o.get("max_evals", 14))
    pstr, src = start_from(o, CM, M, A, w)
    head = MZ.header(path, False)
    head.update({"kind": "m7_wind tune", "A": A, "w": w, "tol": tol, "h5_rel": h5_rel, "h_lin": h_lin, "agree": agree,
                 "num_tol": CM.NUM_TOL, "num_rate": CM.CL.NUM_RATE,
                 "start": src, "p_start": list(pstr)})
    MZ.logline(log, f"m7_wind tune M {M}: A {A}, w/w_inf {w}; rho {path[2]}, xi1 {path[3]}, prec {CM.PREC}, num_tol "
                    f"{CM.NUM_TOL:g}; start {json.dumps(src)}; {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC")
    hist, t0, prev, status = [], time.time(), None, "max_evals"
    last = None
    for k in range(max_evals):
        e = MZ.evaluate(pstr, log, False)
        g, Dg, sH = e["g"], e["Dg"], e["sH"]
        s5 = MZ.upper_step(g, Dg)
        hs, h5 = MZ.amax(sH, 2), MZ.amax(s5, 4)
        r1, C = lin_parts(CM, g, Dg, sH, M)
        rec = {"k": k, "g_max": MZ.amax(g), "g_outer": MZ.amax(g, 0, 2), "g_inner": MZ.amax(g, 2),
               "g_upper": MZ.amax(g, 4), "H_step": hs, "H5_step": h5,
               "r1": [x.mid().str(25, radius=False) for x in r1], "g_o": [x.str(20, radius=False) for x in g[:2]],
               "full_step": [x.mid().str(30, radius=False) for x in e["sF"]], "steps": e["steps"], "sec": e["sec"]}
        rec["full_step_Aw"] = MZ.amax(e["sF"], 0, 2)
        if hist:
            z0 = complex(float(hist[-1]["r1"][0]), float(hist[-1]["r1"][1]))
            z1 = complex(float(rec["r1"][0]), float(rec["r1"][1]))
            rec["r1_change"] = abs(z1 - z0) / abs(z1)
        if hs <= tol and rec.get("r1_change", 1.0) <= agree:
            mode, status = "done", "converged"
        elif h5 > h5_rel * hs or (prev == "H" and last > h_lin):
            mode = "H5"
        else:
            mode = "H"
        rec["mode"] = mode
        hist.append(rec)
        chg = f" (change {rec['r1_change']:.1e})" if "r1_change" in rec else ""
        MZ.logline(log, f"k {k}: |g| {rec['g_max']:.3e} (outer {rec['g_outer']:.2e}, from 5 up {rec['g_upper']:.2e}); "
                        f"H step {hs:.2e}, H5 step {h5:.2e}, full step in (A, w) {rec['full_step_Aw']:.2e}; r1 {float(r1[0].mid()):+.6e} {float(r1[1].mid()):+.6e}{chg}; "
                        f"steps {e['steps']}, {e['sec']:.0f} s -> {mode}")
        d = dict(head)
        d.update({"status": status if mode == "done" else "running", "evals": k + 1, "sec": time.time() - t0,
                  "history": hist, "p_last": list(pstr),
                  "r1": rec["r1"], "H_step": hs, "sH": [x.str(30, radius=False) for x in sH],
                  "C": [[x.mid().str(30, radius=False) for x in r] for r in C],
                  "g": [x.str(25, radius=False) for x in g]})
        if mode == "done":
            ctx.prec = CM.KPREC
            p = CM.exact_p(pstr)
            ctx.prec = CM.KPREC
            d["p_final"] = list(pstr)
            d["p_tuned"] = [(p[i] + sH[i]).mid().str(60, radius=False) for i in range(M + 1)]
        else:
            d["p_final"] = list(pstr)
        save(out, d)
        if mode == "done":
            break
        step = sH if mode == "H" else s5
        if mode == "H":
            last = hs
        ctx.prec = CM.KPREC
        p = CM.exact_p(pstr)
        ctx.prec = CM.KPREC
        pstr = [A, w] + [(p[i] + step[i]).mid().str(60, radius=False) for i in range(2, M + 1)]
        prev = mode
    else:
        d["status"] = "max_evals"
        save(out, d)
    MZ.logline(log, f"m7_wind tune: {d['status']} after {len(hist)} evaluations, {time.time() - t0:.0f} s; r1 "
                    f"{d['r1'][0]} {d['r1'][1]}")
    return 0 if d["status"] == "converged" else 1


def save(out, d):
    tmp = out + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(d, fh, indent=1)
    os.replace(tmp, out)


# ---------------------------------------------------------------- the grid

def axis(spec):
    a0, st, n = spec.split(",")
    from decimal import Decimal
    return [str(Decimal(a0) + Decimal(st) * k) for k in range(int(n))]


TUNE_KEYS = ("M", "rho", "tol", "agree", "h_lin", "h5_rel", "max_evals", "prec", "num_tol", "num_rate")


def grid(o):
    tag, D = o["tag"], o["dir"]
    As, Ws = axis(o["A"]), axis(o["w"])
    na, nw = len(As), len(Ws)
    procs = int(o.get("procs", 8))
    sd = o["seed"].split(":")
    i0, j0 = (int(x) for x in sd[0].split(","))
    seed_rec, seed_it = sd[1], (sd[2] if len(sd) > 2 else None)
    pdir = os.path.join(D, f"{tag}_pts")
    os.makedirs(pdir, exist_ok=True)
    jl = os.path.join(D, f"{tag}_grid.jsonl")
    extra = [f"--{k}={o[k]}" for k in TUNE_KEYS if k in o]
    good = {}
    if os.path.exists(jl):
        for line in open(jl):
            r = json.loads(line)
            if r.get("status") == "converged":
                good[(r["i"], r["j"])] = r["file"]
    tried = set(good)

    def nbrs(p):
        return [(p[0] + a, p[1] + b) for a in (-1, 0, 1) for b in (-1, 0, 1)
                if (a or b) and 0 <= p[0] + a < na and 0 <= p[1] + b < nw]

    used = {}                       # point -> the starts already tried (a failed point is retried once)

    def source(p):
        if p == (i0, j0) and p not in good and "seed" not in used.get(p, ()):
            return seed_rec, seed_it, "seed"
        c = [q for q in nbrs(p) if q in good and f"{q[0]},{q[1]}" not in used.get(p, ())]
        if not c:
            return None
        q = min(c, key=lambda q: ((q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2, q[1] != p[1], q))
        return good[q], None, f"{q[0]},{q[1]}"

    queue = [(i0, j0)] if (i0, j0) not in good else []
    for p in list(good):
        queue += [q for q in nbrs(p) if q not in tried and q not in queue]
    running = {}
    log = os.path.join(D, f"{tag}_grid.log")

    def note(msg):
        line = f"{time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} {msg}"
        print(line, flush=True)
        with open(log, "a") as fh:
            fh.write(line + "\n")
    note(f"grid {tag}: A {As[0]}..{As[-1]} ({na}), w {Ws[0]}..{Ws[-1]} ({nw}); seed ({i0},{j0}) from {o['seed']}; "
         f"{len(good)} points already converged; procs {procs}; {' '.join(extra)}")
    pfile = o.get("procs_file")
    while queue or running:
        if pfile and os.path.exists(pfile):
            try:
                with open(pfile) as fh:
                    n = int(fh.read().strip())
                if n != procs:
                    note(f"procs {procs} -> {n} ({pfile})")
                    procs = n
            except (OSError, ValueError):
                pass
        while queue and len(running) < procs:
            p = queue.pop(0)
            s = source(p)
            if s is None:
                continue
            tried.add(p)
            used.setdefault(p, set()).add(s[2])
            f = os.path.join(pdir, f"i{p[0]}_j{p[1]}" + ("" if len(used[p]) == 1 else f"_try{len(used[p])}") + ".json")
            cmd = ["nice", "-n", "10", sys.executable, "-u", os.path.abspath(__file__), "tune", f"--A={As[p[0]]}",
                   f"--w={Ws[p[1]]}", f"--from={s[0]}", f"--out={f}", f"--log={f[:-5]}.log"] + \
                  ([f"--it={s[1]}"] if s[1] is not None else []) + extra
            fh = open(f[:-5] + ".stdout", "w")
            running[p] = (subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT), fh, s[2], time.time(), f)
            note(f"start ({p[0]},{p[1]}) A {As[p[0]]} w {Ws[p[1]]} from {s[2]}")
        done = []
        for p, (pr, fh, frm, ts, f) in running.items():
            if pr.poll() is not None:
                done.append(p)
        if not done:
            time.sleep(5)
            continue
        for p in done:
            pr, fh, frm, ts, f = running.pop(p)
            fh.close()
            try:
                with open(f) as fr:
                    d = json.load(fr)
            except (OSError, ValueError):
                d = {"status": "no record"}
            rec = {"i": p[0], "j": p[1], "A": As[p[0]], "w": Ws[p[1]], "status": d.get("status"), "from": frm,
                   "file": f, "evals": d.get("evals"), "sec": round(time.time() - ts, 1), "r1": d.get("r1"),
                   "H_step": d.get("H_step"), "rc": pr.returncode}
            with open(jl, "a") as fj:
                fj.write(json.dumps(rec) + "\n")
            note(f"done ({p[0]},{p[1]}) {rec['status']} evals {rec['evals']} {rec['sec']} s r1 {rec['r1']}")
            if rec["status"] == "converged":
                good[p] = f
                for q in nbrs(p):
                    if q not in tried and q not in queue:
                        queue.append(q)
            elif len(used[p]) < 2 and source(p) is not None:
                queue.append(p)
    note(f"grid {tag}: {len(good)} of {na * nw} points converged")
    return 0


# ---------------------------------------------------------------- the count

def dphi(z1, z2):
    return (cmath.phase(z2) - cmath.phase(z1) + math.pi) % (2 * math.pi) - math.pi


def load_grid(path):
    pts = {}
    for line in open(path):
        r = json.loads(line)
        pts[(r["i"], r["j"])] = r
    return pts


def r1_of(r):
    return complex(float(r["r1"][0]), float(r["r1"][1]))


def read(o):
    pts = load_grid(o["grid"])
    max_step = float(o.get("max_step", 160.0))
    na, nw = max(p[0] for p in pts) + 1, max(p[1] for p in pts) + 1
    i0, i1, j0, j1 = (int(x) for x in o["box"].split(",")) if "box" in o else (0, na - 1, 0, nw - 1)
    bad = [p for p in pts if pts[p]["status"] != "converged"]
    missing = [(i, j) for i in range(na) for j in range(nw) if (i, j) not in pts]
    print(f"{o['grid']}: {len(pts)} points, {len(bad)} not converged {sorted(bad)}, {len(missing)} missing "
          f"{missing}")
    val = {p: r1_of(r) for p, r in pts.items() if r["status"] == "converged"}

    def cells_in(i0, i1, j0, j1):
        out = []
        for i in range(i0, i1):
            for j in range(j0, j1):
                c = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
                if all(k in val for k in c):
                    st = [dphi(val[c[k]], val[c[(k + 1) % 4]]) for k in range(4)]
                    out.append(((i, j), round(sum(st) / (2 * math.pi)), max(abs(s) for s in st)))
                else:
                    out.append(((i, j), None, None))
        return out

    def box(i0, i1, j0, j1):
        ring = [(i, j0) for i in range(i0, i1 + 1)] + [(i1, j) for j in range(j0 + 1, j1 + 1)] + \
               [(i, j1) for i in range(i1 - 1, i0 - 1, -1)] + [(i0, j) for j in range(j1 - 1, j0, -1)]
        if not all(k in val for k in ring):
            return None, None
        st = [dphi(val[ring[k]], val[ring[(k + 1) % len(ring)]]) for k in range(len(ring))]
        return round(sum(st) / (2 * math.pi)), max(abs(s) for s in st)

    def bilinear(i, j):
        c = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
        r00, r10, r11, r01 = (val[k] for k in c)
        s = t = 0.5
        for _ in range(100):
            f = (1 - s) * (1 - t) * r00 + s * (1 - t) * r10 + s * t * r11 + (1 - s) * t * r01
            fs = -(1 - t) * r00 + (1 - t) * r10 + t * r11 - t * r01
            ft = -(1 - s) * r00 - s * r10 + s * r11 + (1 - s) * r01
            den = fs.real * ft.imag - fs.imag * ft.real
            ds = -(f.real * ft.imag - f.imag * ft.real) / den
            dt = -(fs.real * f.imag - fs.imag * f.real) / den
            s, t = s + ds, t + dt
            if abs(ds) + abs(dt) < 1e-14:
                break
        A0, A1 = float(pts[c[0]]["A"]), float(pts[c[1]]["A"])
        w0, w1 = float(pts[c[0]]["w"]), float(pts[c[3]]["w"])
        return s, t, A0 + s * (A1 - A0), w0 + t * (w1 - w0), A1 - A0, w1 - w0

    cells = cells_in(i0, i1, j0, j1)
    wind = [c for c in cells if c[1]]
    if o.get("mutate") == "offset":
        if len(wind) != 1:
            print(f"--mutate=offset: needs exactly one winding cell, found {len(wind)}")
            return 0
        i0 = wind[0][0][0] + 1
        print(f"[mutated: offset, box from column {i0}, so the winding cell {wind[0][0]} is outside]")
        cells = cells_in(i0, i1, j0, j1)
        wind = [c for c in cells if c[1]]
    col = {i: r["A"] for (i, j), r in pts.items()}
    row = {j: r["w"] for (i, j), r in pts.items()}
    print(f"box i {i0}-{i1} (A {col.get(i0, '?')}-{col.get(i1, '?')}), j {j0}-{j1} "
          f"(w {row.get(j0, '?')}-{row.get(j1, '?')})")
    # phase steps between all neighbours in the box
    big, where = 0.0, None
    for i in range(i0, i1 + 1):
        for j in range(j0, j1 + 1):
            for q in ((i + 1, j), (i, j + 1)):
                if q[0] <= i1 and q[1] <= j1 and (i, j) in val and q in val:
                    s = abs(dphi(val[(i, j)], val[q]))
                    if s > big:
                        big, where = s, ((i, j), q)
    wb, bstep = box(i0, i1, j0, j1)
    for (c, n, st) in cells:
        if n:
            print(f"   cell {c} A {col[c[0]]}, w {row[c[1]]}: winding {n:+d}, largest step {math.degrees(st):.1f} deg")
    print(f"   cells {len(cells)} ({sum(1 for c in cells if c[1] is None)} incomplete), winding cells {len(wind)}, "
          f"sum {sum(c[1] or 0 for c in cells):+d}")
    print(f"   box winding {wb if wb is None else f'{wb:+d}'}; largest phase step {math.degrees(big):.1f} deg "
          f"between {where} (bar {max_step:g})")
    for (c, n, st) in wind:
        s, t, Az, wz, dA, dw = bilinear(*c)
        line = f"   bilinear zero of cell {c}: s {s:.4f}, t {t:.4f} -> A {Az:.7f}, w/w_inf {wz:.7f}"
        if "zero" in o:
            za, zw = (float(x) for x in o["zero"].split(","))
            line += (f"; stored zero ({za}, {zw}): off by {Az - za:+.2e}, {wz - zw:+.2e} = "
                     f"{abs(Az - za) / dA:.2f}, {abs(wz - zw) / dw:.2f} cells")
        print(line)
    # how far each point's tuned harmonics moved from its predicted start (a move far beyond the predictor's error
    # would mean another branch of the inner conditions)
    moves = {}
    for p, r in pts.items():
        try:
            with open(r["file"]) as fh:
                d = json.load(fh)
            moves[p] = max(abs(float(a) - float(b)) for a, b in zip(d["p_tuned"][2:], d["p_start"][2:]))
        except (OSError, KeyError, ValueError, TypeError):
            pass
    max_move = float(o.get("max_move", 1e-4))
    jump = {p: m for p, m in moves.items() if m > max_move}
    if moves:
        pm = max(moves, key=moves.get)
        print(f"   tuned harmonics against the predicted start: largest move {moves[pm]:.2e} at {pm} (bar {max_move:g}); "
              f"{len(moves)} of {len(pts)} records read")
    incomplete = bad or missing or any(c[1] is None for c in cells) or wb is None
    if incomplete:
        v = "UNDECIDED (incomplete grid)"
    elif jump:
        v = f"UNDECIDED (tuned harmonics moved more than {max_move:g} from the start at {sorted(jump)})"
    elif math.degrees(big) > max_step:
        v = f"UNDECIDED (a phase step above {max_step:g} deg: under-resolved)"
    elif abs(wb) == 1 and len(wind) == 1:
        v = "ONE"
    elif wb == 0 and not wind:
        v = "NONE"
    else:
        v = "UNDECIDED (windings do not fit ONE or NONE)"
    print(f"VERDICT {v}")
    return 0


def noise(o):
    pts = load_grid(o["grid"])
    bc, br = float(o.get("bar_cell", 1e-3)), float(o.get("bar_rel", 1e-3))
    ok = True
    for f in o["rerun"]:
        with open(f) as fh:
            d = json.load(fh)
        A, w = d["A"], d["w"]
        p = [q for q, r in pts.items() if r["A"] == A and r["w"] == w]
        if not p or d.get("status") != "converged" or pts[p[0]]["status"] != "converged":
            print(f"{f}: no converged grid point or re-solve at A {A}, w {w}: FAIL")
            ok = False
            continue
        p = p[0]
        z0, z1 = r1_of(pts[p]), complex(float(d["r1"][0]), float(d["r1"][1]))
        if o.get("mutate") == "noise":
            z1 += 1e-2 * abs(z0)
        dz = abs(z1 - z0)
        nb = [abs(r1_of(pts[q]) - z0) for q in ((p[0] + 1, p[1]), (p[0] - 1, p[1]), (p[0], p[1] + 1), (p[0], p[1] - 1))
              if q in pts and pts[q]["status"] == "converged"]
        rc, rr = dz / min(nb), dz / abs(z0)
        good = rc <= bc and rr <= br
        ok &= good
        print(f"{p} A {A} w {w}: r1 {z0:.6e}, re-solve {z1:.6e} (prec {d['prec']}, num_tol {d['num_tol']:g}, start "
              f"{d['start'].get('from')}); |dr1| {dz:.2e}; / smallest cell change {min(nb):.2e} = {rc:.2e} (bar {bc:g}); "
              f"/ |r1| = {rr:.2e} (bar {br:g}); phase {math.degrees(abs(dphi(z0, z1))):.3g} deg: "
              f"{'PASS' if good else 'FAIL'}" + (" [mutated: noise]" if o.get("mutate") == "noise" else ""))
    print(f"NOISE {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def main():
    argv = sys.argv[1:]
    if not argv or argv[0] not in ("tune", "grid", "read", "noise"):
        print(__doc__)
        return 2
    return {"tune": tune, "grid": grid, "read": read, "noise": noise}[argv[0]](opts_of(argv[1:]))


if __name__ == "__main__":
    sys.exit(main())
