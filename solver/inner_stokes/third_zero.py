#!/usr/bin/env python3
"""Search for a third zero of the selection rule (#1326): m7_wind.py's tune, grid and read with the Taylor order of the
integrator and the precision under the caller's control, plus the count's bookkeeping (see the subcommands).

m7_wind's numerics default to 256 bits, Taylor order 30 and local tolerance 1e-32 (the M = 7 certificate's). At M = 3
the raw jumps are 1e-11 to 1e-13 of the field, so far less is needed; the point of this wrapper is to set those at will
(--prec, --num_tol, --num_n) and to measure that r1 does not change.

    python3 third_zero.py tune|grid|read|noise ...      as m7_wind.py (same options), plus --num_n=N (Taylor order)
    python3 third_zero.py limit_check --from=tuned.json --p=A,w --dir=D [--mutate=nolimit] [tune options]
        one point through points with --cpu_limit=20: it must be recorded "no value" with a step size and a place, and a
        second run must not try it again. --mutate=nolimit leaves the limit out: must exit 1.
    python3 third_zero.py zero --M=3 --rho=R --p=A,w,B3,C3 --out=f.json --log=f.log [--prec= --num_tol= --num_n=]
        m7_zero_mp.py run (Newton on the full system at radius R) with the integrator's settings of the options
    python3 third_zero.py locate --start=A,w --from=tuned.json --dir=D [--hA= --hw= --cap= --tol= --iters= --J=a,b,c,d]
                            [tune options]
        Newton on r1 of the tuned manifold with finite-difference Jacobians (tune runs at fixed (A, w)), or --J (the
        row-major Jacobian of another M), then Broyden
    python3 third_zero.py cells --grid=D/T_grid.jsonl [--grid=...] --A=a0,dA,n --w=w0,dw,n --csv=points.csv
                            --cells=cells.csv [--need=list.txt] [--depth=3] [--clear=60] [--zero_max=170]
                            [--max_move=1e-3] [--plant=A0,w0 | --drop=thirds] [--expect=n]
                            [--mutate=noplant|blind|noneed|noquote]
    python3 third_zero.py verdict --zero=r12.json --zero2=r10.json --m3=A,w --m5=A,w
                                  [--mutate=step|radius|ratio|shift|same|untuned]
        #1027's rule on an M = 7 zero solved at two radii (records of m7_zero_mp.py run): full step <= 1e-8, the radii
        within 1e-6, |F7/F5| <= 0.2 and a shift from M 5 to 7 smaller than from M 3 to 5. Exit 0 confirmed, 1 not, 3
        undecided, 4 untuned (a record's inner Newton step above 1e-20); each mutation must lose "confirmed"
    python3 third_zero.py points --grid=D/T_grid.jsonl [--grid=...] --list=list.txt --out=D/T_grid.jsonl --dir=D/pts
                            [--seed=S_grid.jsonl] [--cpu_limit=s] [--reach=r] [--stones=h] [--procs=4]
                            [--procs_file=F] [--ordered] [tune options]
        (--reach: a point waits until a valued point is within r of it, distances in units of --sa and --sw. --stones:
        after a try with no usable value the midpoint to its start is listed too, and the point waits for it, while
        that distance is above h. Points still waiting when nothing runs are left without a value and printed.)
        (--seed grids are starts only: a listed point they hold is computed too. A point whose tune uses more than
        --cpu_limit seconds of CPU is stopped and recorded as "no value" with the arc's last step; CPU seconds, so a
        suspended process does not count. It is not tried again.)
        (--procs_file, if it exists, holds a number that replaces --procs while the run goes on)
        tunes the points of the list (A,w per line) each from the nearest valued point; appends records to --out
        r1's phase on every cell of the grids (several grids may overlap: the later one's point wins), one CSV row per
        point (A, w, evals, seconds, r1, phase) and per cell: winding W of r1's phase around its boundary and the largest
        phase step s between corners, and the class
          CLEAR       W = 0 and s <= --clear degrees: no zero, and no pair of opposite sign, that a phase step of that
                      size can hide
          ZERO        W != 0 and s < --zero_max: a zero of sign W inside (to be located by Newton)
          REFINE      s above those bars: the cell needs a finer grid
          INCOMPLETE  a corner is missing, not converged, or its tuned harmonics moved more than --max_move from the
                      predicted start (another branch of the inner conditions is possible)
        --plant=A0,w0 multiplies r1 by (A - A0) + 2i (w - w0), which adds one zero of sign +1: it must be counted, in
        the cell holding it, and nowhere else (--expect=n: exit 1 unless n ZERO cells result). --mutate=noplant
        leaves the plant out of the planted run's check: must FAIL. A point whose record can't be read is not valued
        (a record path from another machine is looked up beside the grid); --mutate=blind values it anyway, as if its
        harmonics had not moved. --drop=thirds
        removes every third point (by index): the count must report INCOMPLETE cells (exit 1 if none). A REFINE cell
        asks in --need for each midpoint without a value; --mutate=noneed asks only when all five are without one.
        --cells quotes its reasons; --mutate=noquote writes them raw. Both mutations are for third_zero_checks.sh.
        Exit 0 otherwise; the summary is printed.
"""
import cmath
import csv
import math
import os
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PROOF = os.path.join(HERE, "..", "proof")
sys.path.insert(0, os.path.normpath(PROOF))
import m7_wind as W  # noqa: E402

NICE = [] if os.name == "nt" else ["nice", "-n", "10"]
LOW = getattr(subprocess, "BELOW_NORMAL_PRIORITY_CLASS", 0)
GAVE_UP = 75                                    # the exit code of a tune stopped by --cpu_limit


def watch_cpu(limit):
    def run():
        while time.process_time() <= limit:
            time.sleep(1)
        os._exit(GAVE_UP)
    threading.Thread(target=run, daemon=True).start()


def last_step(log):
    """the arc's last logged step (one line per 50 steps) and the evaluations finished before it"""
    last, evals = None, 0
    try:
        with open(log) as fh:
            for line in fh:
                w = line.split()
                if w[:1] == ["numerics"]:
                    last = {"leg": w[1], "t": float(w[3]), "h": float(w[5]), "steps": int(w[7])}
                elif w[:1] == ["k"]:
                    evals += 1
    except OSError:
        pass
    return last, evals


def local_record(f, grid):
    """the record a grid line names; if that path does not exist (the grid was made elsewhere), the file of the same
    last two or three path parts beside the grid or one folder up"""
    if os.path.exists(f):
        return f
    parts = f.replace("\\", "/").split("/")
    g = os.path.dirname(os.path.abspath(grid))
    for n in (3, 2):
        for base in (g, os.path.dirname(g)):
            c = os.path.join(base, *parts[-n:])
            if os.path.exists(c):
                return c
    return f


def read_points(gs, o, drop=False):
    """every point of the grids' jsonl files: {(A, w): record}, the later record of a point winning; and the points'
    values {(A, w): r1} with the reason why a point has none"""
    import json
    import math
    max_move = float(o.get("max_move", 1e-3))
    key = {}
    for g in gs:
        for line in open(g):
            r = json.loads(line)
            key[(round(float(r["A"]), 9), round(float(r["w"]), 9))] = r
    plant = tuple(float(x) for x in o["plant"].split(",")) if "plant" in o else None
    for g in gs:
        for r in key.values():
            r["file"] = local_record(r.get("file", ""), g)
    val, why = {}, {}
    for n, (k, r) in enumerate(sorted(key.items())):
        if drop and n % 3 == 1:
            why[k] = "dropped"
            continue
        if r["status"] != "converged":
            why[k] = "not converged"
            continue
        try:
            with open(r["file"]) as fh:
                d = json.load(fh)
            mv = max(abs(float(a) - float(b)) for a, b in zip(d["p_tuned"][2:], d["p_start"][2:]))
        except (OSError, KeyError, ValueError, TypeError):
            if o.get("mutate") != "blind":
                why[k] = "record unreadable"
                continue
            mv = 0.0
        if mv > max_move:
            why[k] = f"harmonics moved {mv:.1e}"
            continue
        z = W.r1_of(r)
        if plant and o.get("mutate") != "noplant":
            z *= complex(k[0] - plant[0], 2 * (k[1] - plant[1]))
        val[k] = z
    return key, val, why


def classify(val, a0, a1, w0, w1, clear, zmax):
    """(winding, largest step in degrees, class) of the cell whose corners are keys of val, or (None, None, None)"""
    import math
    c = [(a0, w0), (a1, w0), (a1, w1), (a0, w1)]
    if not all(k in val for k in c):
        return None, None, None
    st = [W.dphi(val[c[k]], val[c[(k + 1) % 4]]) for k in range(4)]
    wd = round(sum(st) / (2 * math.pi))
    s = math.degrees(max(abs(x) for x in st))
    return wd, s, ("ZERO" if wd and s < zmax else "CLEAR" if not wd and s <= clear else "REFINE")


def cells(argv):
    """the quadtree count: base cells from --A=a0,dA,n --w=w0,dw,n, each split in four while it is REFINE and its
    midpoints are valued, to --depth levels"""
    gs = [a.split("=", 1)[1] for a in argv if a.startswith("--grid=")]
    o = W.opts_of([a for a in argv if not a.startswith("--grid=")])
    clear, zmax, depth = float(o.get("clear", 60)), float(o.get("zero_max", 170)), int(o.get("depth", 3))
    key, val, why = read_points(gs, o, "drop" in o)
    a0, da, na = o["A"].split(",")
    w0, dw, nw = o["w"].split(",")
    a0, da, na, w0, dw, nw = float(a0), float(da), int(na), float(w0), float(dw), int(nw)
    R = lambda x: round(x, 9)                                    # noqa: E731
    leaves, need = [], set()

    def walk(x0, x1, y0, y1, lev):
        wd, s, cl = classify(val, R(x0), R(x1), R(y0), R(y1), clear, zmax)
        if cl is None:
            bad = [f"({k[0]}, {k[1]}): {why.get(k, 'missing')}" for k in
                   ((R(x0), R(y0)), (R(x1), R(y0)), (R(x1), R(y1)), (R(x0), R(y1))) if k not in val]
            leaves.append((x0, x1, y0, y1, lev, "", "", "INCOMPLETE", "; ".join(bad)))
            return
        if cl == "REFINE" and lev < depth:
            xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
            mids = [(R(xm), R(y0)), (R(x1), R(ym)), (R(xm), R(y1)), (R(x0), R(ym)), (R(xm), R(ym))]
            if not any(k in val for k in mids):
                need.update(k for k in mids if k not in val)
                leaves.append((x0, x1, y0, y1, lev, wd, round(s, 1), "REFINE", "no midpoint valued"))
                return
            if o.get("mutate") != "noneed":
                need.update(k for k in mids if k not in val)
            for (p0, p1) in ((x0, xm), (xm, x1)):
                for (q0, q1) in ((y0, ym), (ym, y1)):
                    walk(p0, p1, q0, q1, lev + 1)
            return
        leaves.append((x0, x1, y0, y1, lev, wd, round(s, 1), cl, "" if cl != "REFINE" else "depth limit"))

    for i in range(na - 1):
        for j in range(nw - 1):
            walk(a0 + i * da, a0 + (i + 1) * da, w0 + j * dw, w0 + (j + 1) * dw, 0)
    tally = {}
    for r in leaves:
        tally[r[7]] = tally.get(r[7], 0) + 1
    if "csv" in o:
        with open(o["csv"], "w") as fh:
            fh.write("A,w_over_winf,status,evals,seconds,r1_re,r1_im,phase_deg,note\n")
            for k, r in sorted(key.items()):
                z = val.get(k)
                fh.write(f"{k[0]},{k[1]},{r['status']},{r['evals']},{r['sec']},{'' if z is None else z.real:},"
                         f"{'' if z is None else z.imag:},{'' if z is None else round(math.degrees(cmath.phase(z)), 2)},"
                         f"{why.get(k, '')}\n")
    if "cells" in o:
        with open(o["cells"], "w") as fh:
            out = csv.writer(fh, lineterminator="\n")
            out.writerow("A0,A1,w0,w1,level,winding,max_step_deg,class,reason".split(","))
            for r in leaves:
                row = [round(x, 9) if isinstance(x, float) else x for x in r]
                if o.get("mutate") == "noquote":
                    fh.write(",".join(map(str, row)) + "\n")
                else:
                    out.writerow(row)
    if "need" in o:
        with open(o["need"], "w") as fh:
            for k in sorted(need):
                fh.write(f"{k[0]},{k[1]}\n")
    zc = [r for r in leaves if r[7] == "ZERO"]
    print(f"{len(key)} points, {len(val)} valued, {len(leaves)} leaf cells: {tally}; {len(need)} midpoints to compute")
    for r in zc:
        print(f"   ZERO cell A {r[0]:.4f}-{r[1]:.4f}, w {r[2]:.4f}-{r[3]:.4f} (level {r[4]}): winding {r[5]:+d}, "
              f"largest step {r[6]} deg")
    if "verbose" in o:
        for r in leaves:
            if r[7] not in ("CLEAR", "ZERO"):
                print(f"   {r[7]} A {r[0]:.4f}-{r[1]:.4f}, w {r[2]:.4f}-{r[3]:.4f} (level {r[4]}) {r[8] or r[6]}")
    rc = 0
    if "expect" in o and len(zc) != int(o["expect"]):
        print(f"FAIL: expected {o['expect']} ZERO cells, found {len(zc)}")
        rc = 1
    if "drop" in o and not tally.get("INCOMPLETE"):
        print("FAIL: points were dropped and no cell reports INCOMPLETE")
        rc = 1
    return rc


def points(argv):
    """tune the points of --list (lines A,w) from the nearest valued point of the --grid files (the records of a point
    that is not valid are not used as a start), --procs at a time; each result appended to --out (a grid jsonl)"""
    import json
    gs = [a.split("=", 1)[1] for a in argv if a.startswith("--grid=")]
    seeds = [a.split("=", 1)[1] for a in argv if a.startswith("--seed=")]
    o = W.opts_of([a for a in argv if not a.startswith(("--grid=", "--seed="))])
    key, val, why = read_points([g for g in gs if os.path.exists(g)], o)
    todo = [tuple(round(float(x), 9) for x in line.split(",")) for line in open(o["list"]) if line.strip()]
    todo = [k for k in todo if k not in val and key.get(k, {}).get("status") != "no value"]
    procs = int(o.get("procs", 4))
    scale = (float(o.get("sa", 0.1)), float(o.get("sw", 0.05)))
    extra = [f"--{k}={o[k]}" for k in W.TUNE_KEYS + ("num_n",) if k in o]
    pdir = o["dir"]
    os.makedirs(pdir, exist_ok=True)
    good = {k: key[k]["file"] for k in val}
    skey, sval, _ = read_points(seeds, o)
    for k in sval:
        good.setdefault(k, skey[k]["file"])
    limit = [f"--cpu_limit={o['cpu_limit']}"] if "cpu_limit" in o else []
    running, tried, n = {}, {}, 0

    def dist(q, k):
        return math.hypot((q[0] - k[0]) / scale[0], (q[1] - k[1]) / scale[1])
    reach, stones = float(o.get("reach", math.inf)), float(o.get("stones", math.inf))
    wait, dead = {}, set()                       # point -> the stone it waits for; points that have failed

    def src(k):
        if k in wait and (wait[k] in pend or wait[k] in running):
            return None
        c = [q for q in good if q not in tried.get(k, ()) and dist(q, k) <= reach + 1e-6]
        return min(c, key=lambda q: dist(q, k)) if c else None
    pend = list(todo)
    print(f"{len(pend)} points to tune, procs {procs}", flush=True)
    pfile = o.get("procs_file")
    while pend or running:
        if pfile:
            try:
                with open(pfile) as fh:
                    procs = max(1, int(fh.read()))
            except (OSError, ValueError):
                pass
        while pend and len(running) < procs:
            ready = [(k, q) for k, q in ((k, src(k)) for k in pend) if q is not None]
            if not ready:
                break
            k, q = ready[0] if "ordered" in o else min(ready, key=lambda kq: dist(kq[1], kq[0]))
            pend.remove(k)
            tried.setdefault(k, set()).add(q)
            n += 1
            f = os.path.join(pdir, f"p{k[0]:.6f}_{k[1]:.6f}_{len(tried[k])}.json")
            cmd = NICE + [sys.executable, "-u", os.path.abspath(__file__), "tune", f"--A={k[0]!r}",
                          f"--w={k[1]!r}", f"--from={good[q]}", f"--out={f}", f"--log={f[:-5]}.log"] + extra + limit
            for old in (f, f[:-5] + ".log"):          # left by an interrupted run
                if os.path.exists(old):
                    os.remove(old)
            fh = open(f[:-5] + ".stdout", "w")
            running[k] = (subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, creationflags=LOW), fh, q,
                          time.time(), f)
        if pend and not running:
            break
        done = [k for k, v in running.items() if v[0].poll() is not None]
        if not done:
            time.sleep(3)
            continue
        for k in done:
            pr, fh, q, ts, f = running.pop(k)
            fh.close()
            try:
                with open(f) as fr:
                    d = json.load(fr)
            except (OSError, ValueError):
                d = {"status": "no record"}
            rec = {"i": f"p{n}", "j": 0, "A": repr(k[0]), "w": repr(k[1]), "status": d.get("status"), "from": f"{q[0]},{q[1]}",
                   "file": f, "evals": d.get("evals"), "sec": round(time.time() - ts, 1), "r1": d.get("r1"),
                   "H_step": d.get("H_step"), "rc": pr.returncode}
            if pr.returncode == GAVE_UP:
                step, evals = last_step(f[:-5] + ".log")
                rec.update(status="no value", evals=evals, r1=None, H_step=None, last_step=step)
            with open(o["out"], "a") as fo:
                fo.write(json.dumps(rec) + "\n")
            ok = rec["status"] == "converged"
            if ok:
                try:
                    mv = max(abs(float(a) - float(b)) for a, b in zip(d["p_tuned"][2:], d["p_start"][2:]))
                except (KeyError, ValueError, TypeError):
                    mv = 0.0
                ok = mv <= float(o.get("max_move", 1e-3))
            print(f"{time.strftime('%H:%M:%S', time.gmtime())} {k} from {q}: {rec['status']} evals {rec['evals']} "
                  f"{rec['sec']} s{'' if ok else ' (not usable)'}"
                  f"{' last step ' + str(rec['last_step']) if 'last_step' in rec else ''}", flush=True)
            if ok:
                good[k] = f
                continue
            dead.add(k)
            m = (round((k[0] + q[0]) / 2, 9), round((k[1] + q[1]) / 2, 9))
            if rec["status"] == "no value":
                continue
            if "stones" in o and dist(q, k) > stones and len(tried[k]) < 6:
                wait[k] = m
                if m not in good and m not in dead and m not in pend and m not in running \
                        and key.get(m, {}).get("status") != "no value":
                    pend.append(m)
                pend.append(k)
            elif "stones" not in o and len(tried[k]) < 2:
                pend.append(k)
    if pend:
        print(f"{len(pend)} points left without a value, none in reach: {sorted(pend)[:8]}", flush=True)
    return 0


def locate(argv):
    """Newton's method in (A, w) on r1 of the tuned manifold: forward differences (--h, default 2e-3 in A and 1e-3 in w)
    from fixed-(A, w) tune runs, three at a time, then Broyden updates; stops when the step is under --tol (1e-6).
    Exit 1, "NOT LOCATED", if --iters run out first."""
    import json
    o = W.opts_of(argv)
    A, w = (float(x) for x in o["start"].split(","))
    hA, hw = float(o.get("hA", 2e-3)), float(o.get("hw", 1e-3))
    extra = [f"--{k}={o[k]}" for k in W.TUNE_KEYS + ("num_n",) if k in o]
    D = o["dir"]
    os.makedirs(D, exist_ok=True)
    src = [o["from"]]
    n = [0]
    logf = open(os.path.join(D, "locate.jsonl"), "a")

    def evalpts(pl):
        procs = []
        for (a, b) in pl:
            n[0] += 1
            f = os.path.join(D, f"e{n[0]}.json")
            cmd = NICE + [sys.executable, "-u", os.path.abspath(__file__), "tune", f"--A={a!r}", f"--w={b!r}",
                          f"--from={src[-1]}", f"--out={f}", f"--log={f[:-5]}.log"] + extra
            procs.append((subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT,
                                           creationflags=LOW), f, a, b))
        out = []
        for pr, f, a, b in procs:
            pr.wait()
            d = json.load(open(f))
            z = complex(float(d["r1"][0]), float(d["r1"][1]))
            logf.write(json.dumps({"A": a, "w": b, "status": d["status"], "r1": d["r1"], "file": f}) + "\n")
            logf.flush()
            if d["status"] != "converged":
                raise SystemExit(f"tune at ({a}, {b}) did not converge")
            out.append((z, f))
        src.append(out[0][1])
        return out

    if "J" in o:                                # a Jacobian to start from (d r1 / d (A, w), row-major), no differences
        j = [float(x) for x in o["J"].split(",")]
        J = [[j[0], j[1]], [j[2], j[3]]]
        z0 = evalpts([(A, w)])[0][0]
        print(f"start (A, w) = ({A}, {w}): r1 = {z0:.6e}; |r1| {abs(z0):.3e}", flush=True)
    else:
        z0, z1, z2 = [x[0] for x in evalpts([(A, w), (A + hA, w), (A, w + hw)])]
        J = [[(z1.real - z0.real) / hA, (z2.real - z0.real) / hw],
             [(z1.imag - z0.imag) / hA, (z2.imag - z0.imag) / hw]]
    z, zn, done = z0, z0, False
    for it in range(int(o.get("iters", 6))):
        det = J[0][0] * J[1][1] - J[0][1] * J[1][0]
        dA = -(J[1][1] * z.real - J[0][1] * z.imag) / det
        dw = -(-J[1][0] * z.real + J[0][0] * z.imag) / det
        cap = float(o.get("cap", 0.02))
        sc = min(1.0, cap / max(abs(dA), abs(dw) * 2))
        dA, dw = dA * sc, dw * sc
        A, w = A + dA, w + dw
        zn, f = evalpts([(A, w)])[0]
        print(f"it {it}: step ({dA:+.3e}, {dw:+.3e}) -> (A, w) = ({A:.9f}, {w:.9f}); |r1| {abs(zn):.3e} (was {abs(z):.3e})",
              flush=True)
        if max(abs(dA), abs(dw)) < float(o.get("tol", 1e-6)):
            done = True
            break
        # Broyden
        df = (zn.real - z.real, zn.imag - z.imag)
        q = dA * dA + dw * dw
        for r in (0, 1):
            e = df[r] - (J[r][0] * dA + J[r][1] * dw)
            J[r][0] += e * dA / q
            J[r][1] += e * dw / q
        z = zn
    print(f"{'LOCATED' if done else 'NOT LOCATED (iterations used up)'} A {A:.9f} w/w_inf {w:.9f}, |r1| {abs(zn):.3e}, "
          f"Jacobian {J}")
    return 0 if done else 1


def limit_check(argv):
    import json
    o = W.opts_of(argv)
    D = o["dir"]
    os.makedirs(D, exist_ok=True)
    out, lst = os.path.join(D, "limit_grid.jsonl"), os.path.join(D, "limit_list.txt")
    if os.path.exists(out):
        os.remove(out)
    with open(o["from"]) as fh:
        d = json.load(fh)
    seed = os.path.join(D, "limit_seed.jsonl")
    with open(seed, "w") as fh:
        fh.write(json.dumps({"A": d["A"], "w": d["w"], "status": d["status"], "r1": d["r1"],
                             "file": os.path.abspath(o["from"])}) + "\n")
    with open(lst, "w") as fh:
        fh.write(o["p"] + "\n")
    extra = [f"--{k}={o[k]}" for k in W.TUNE_KEYS + ("num_n",) if k in o]
    if o.get("mutate") != "nolimit":
        extra.append("--cpu_limit=20")
    run = [f"--seed={seed}", f"--grid={out}", f"--list={lst}", f"--out={out}", f"--dir={os.path.join(D, 'limit_pts')}",
           "--procs=1"] + extra
    points(run)
    points(run)
    with open(out) as fh:
        recs = [json.loads(line) for line in fh]
    s = recs[0].get("last_step") or {}
    ok = len(recs) == 1 and recs[0]["status"] == "no value" and s.get("h", 0) > 0 and s.get("leg") is not None
    note = f" [mutated: {o['mutate']}]" if "mutate" in o else ""
    print(f"limit_check: {len(recs)} record(s), status {recs[0]['status']!r}, rc {recs[0]['rc']}, last step {s or None}: "
          f"{'PASS' if ok else 'FAIL'}{note}")
    return 0 if ok else 1


def verdict(argv):
    """#1027's rule on an M = 7 zero solved at two radii (--zero, --zero2: m7_zero_mp.py's records), against the M = 3
    and M = 5 zeros --m3=A,w and --m5=A,w. The radii are compared at point plus full step. Exit 0 confirmed, 1 not
    confirmed, 3 undecided. A record whose zero has an inner Newton step above 1e-20 exits 4: its harmonics are not
    tuned, so its full step can be falsely small. --csv=FILE with --name=Z writes the zero's two rows there
    (data/third_zero_zeros.csv)."""
    import json
    from decimal import Decimal
    o = W.opts_of(argv)
    mut = o.get("mutate")
    z, ps, step, ends = [], [], [], []
    for f in (o["zero"], o["zero2"]):
        with open(f) as fh:
            d = json.load(fh)
        assert d["M"] == 7, f"{f} holds an M = {d['M']} zero"
        h = d["history"][d["zero_it"]]
        inner = h["H_step"] + (1e-10 if mut == "untuned" else 0)
        if inner > 1e-20:
            print(f"UNTUNED: {f}: inner Newton step {inner:.1e} above 1e-20")
            return 4
        ps.append([float(x) for x in d["zero"]])
        step.append(max(d["zero_full_step_outer"], d["zero_full_step_inner"]))
        z.append((ps[-1][0], ps[-1][1], d["path"][2]))
        ends.append([Decimal(x) for x in h["p_out"][:2]])       # the zero of the linearization: point plus full step
    if mut == "step":
        step[0] += 2e-8
    if mut == "radius":
        ends[1] = [ends[1][0], ends[1][1] + Decimal("2e-6")]
    if mut == "same":
        z[1] = (z[1][0], z[1][1], z[0][2])
    m3, m5 = ([float(x) for x in o[k].split(",")] for k in ("m3", "m5"))
    A, w = z[0][0], z[0][1]
    if mut == "shift":
        A += 0.2
    ratio = abs(complex(*ps[0][6:8])) / abs(complex(*ps[0][4:6])) * (3 if mut == "ratio" else 1)
    r53 = abs(complex(*ps[0][4:6])) / abs(complex(*ps[0][2:4]))
    s35 = math.hypot(m5[0] - m3[0], m5[1] - m3[1])
    s57 = math.hypot(A - m5[0], w - m5[1])
    apart = float(max(abs(a - b) for a, b in zip(*ends)))
    for (a, b, rho), st in zip(z, step):
        print(f"M = 7, radius {rho}: A {a:.10f}, w/w_inf {b:.10f}, full step {st:.1e} (bar 1e-8)")
    print(f"the radii's zeros (point plus full step) differ by {apart:.1e} in (A, w/w_inf) (bar 1e-6)")
    print(f"|F5/F3| {r53:.4f}, |F7/F5| {ratio:.4f} (confirmed up to 0.2, undecided below 0.3)")
    print(f"shift M 3 to 5 {s35:.4f}, M 5 to 7 {s57:.4f} (dA {A - m5[0]:+.6f}, dw {w - m5[1]:+.6f}; must be smaller)")
    delta = [1.6438937454 / x for x in (m5[1], z[0][1])]
    print(f"Delta* = 2 pi/omega*: {delta[1]:.6f} at M = 7, {delta[0]:.6f} at M = 5, change {delta[1] - delta[0]:+.6f}")
    if z[0][2] == z[1][2]:
        print(f"both records are at radius {z[0][2]}: two radii are needed")
    if z[0][2] == z[1][2] or max(step) > 1e-8 or apart > 1e-6:
        v = "UNDECIDED"
    elif ratio >= 0.3 or s57 >= s35:
        v = "NOT CONFIRMED"
    else:
        v = "CONFIRMED" if ratio <= 0.2 else "UNDECIDED"
    print(v)
    if "csv" in o and not mut:
        head = ("zero,xi1,A,w_over_winf,A_plus_step,w_plus_step,full_step,F5_over_F3,F7_over_F5,shift_M3_M5,shift_M5_M7,"
                "delta_star,verdict")
        rows = []
        if os.path.exists(o["csv"]):
            with open(o["csv"]) as fh:
                rows = [r for r in fh.read().splitlines()[1:] if r.split(",")[0] != o["name"]]
        rows += [f"{o['name']},{rho},{a:.10f},{b:.10f},{e[0]:.14f},{e[1]:.14f},{st:.2e},{r53:.5f},{ratio:.5f},"
                 f"{s35:.5f},{s57:.5f},{delta[1]:.6f},{v}" for (a, b, rho), e, st in zip(z, ends, step)]
        with open(o["csv"], "w") as fh:
            fh.write("\n".join([head] + sorted(rows)) + "\n")
    return {"CONFIRMED": 0, "NOT CONFIRMED": 1, "UNDECIDED": 3}[v]


def main():
    argv = sys.argv[1:]
    if argv and argv[0] == "zero":
        # Newton on the full system at one radius: m7_zero_mp.py run, with --prec, --num_tol, --num_n set here
        import certify_M as CM
        o = W.opts_of(argv[1:])
        CM.PREC = int(o.get("prec", CM.PREC))
        CM.NUM_TOL = float(o.get("num_tol", CM.NUM_TOL))
        CM.NUM_N = int(o.get("num_n", CM.NUM_N))
        import m7_zero_mp as MZ
        sys.argv = [sys.argv[0], "run"] + [a for a in argv[1:] if a.split("=")[0] not in ("--prec", "--num_tol", "--num_n")]
        return MZ.main()
    if argv and argv[0] in ("cells", "points", "locate", "verdict", "limit_check"):
        return {"cells": cells, "points": points, "locate": locate, "verdict": verdict,
                "limit_check": limit_check}[argv[0]](argv[1:])
    o = W.opts_of(argv[1:]) if argv else {}
    if argv and argv[0] == "tune" and "cpu_limit" in o:
        watch_cpu(float(o["cpu_limit"]))
    if "num_n" in o:
        import certify_M as CM
        CM.NUM_N = int(o["num_n"])
    if argv and argv[0] == "grid":
        # the grid's workers are this script's tune, so that they get the same --num_n
        W.TUNE_KEYS = W.TUNE_KEYS + ("num_n",)
        W.__file__ = os.path.abspath(__file__)
    return W.main()


if __name__ == "__main__":
    sys.exit(main())
