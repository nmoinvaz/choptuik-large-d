#!/usr/bin/env python3
"""Tune points of r1's grid from a high-order predictor of the harmonics (#1326). third_zero.py points starts each point
from its nearest valued neighbor moved along the tilt (error about 2e-5 in B3 at a step 0.1 in A, w/w_inf 2.65), and an
untuned start grows the inner solution by e^(c w): D reaches 1e5 at w/w_inf 3.05, the first evaluation is not accurate
and Newton diverges. B3/A^3 and C3/A^3 are smooth in x = A^2 at fixed w (a 5-node polynomial predicts the sixth to
1e-11 relative) and slowly varying in w (6 nodes at A fixed: 1e-5), so each start is predicted from the valued points
and then tuned by third_zero.py tune --p. The records are those of third_zero.py points (gap_count.py reads them).

    python3 hf_points.py run --seed=G [--seed=G ...] --grid=out_grid.jsonl --list=list.txt --dir=pts [--procs=5]
                             [--cpu_limit=360] [--num_rate=200] [tune options]
        every point of the list is started once its predictor has its nodes (adjacent ones, 0.1 away, first; a start
        from farther nodes only when nothing else is ready and nothing runs): the (up to 4) valued points of its w
        nearest in A (Hermite polynomial in A^2 through B3/A^3, C3/A^3 and their A-derivatives, the tilt of the
        records), else the (up to 5) valued points of its A nearest in w (the same in w through log(B3/A^3),
        log(C3/A^3)). Seeds are starts only. A point that ends after --cpu_limit seconds of CPU is recorded as
        "no value" with the arc's last step. A list point that no predictor reaches is reported and left.
    python3 hf_points.py selftest --seed=GRID [--mutate=predictor]
        the predictors on the stored row of 15 points (no tune): the held-out point's B3, C3 against the bars
        (relative) printed. --mutate=predictor moves one node by 1e-3: must exit 1.
        GRID is seed3/g_grid.jsonl of the run's raw folder, with its "file" paths pointed at seed3/pts/.
"""
import json
import math
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import third_zero as T  # noqa: E402
import mpmath as mp  # noqa: E402

mp.mp.dps = 60


def hermite(nodes, x):
    """value at x of the polynomial of degree 2n - 1 with the values and derivatives of nodes (x_i, y_i, y'_i)"""
    n = len(nodes)
    m = 2 * n
    M, rhs = mp.matrix(m, m), mp.matrix(m, 1)
    for i, (xi, yi, ypi) in enumerate(nodes):
        for j in range(m):
            M[2 * i, j] = xi ** j
            M[2 * i + 1, j] = j * xi ** (j - 1) if j else 0
        rhs[2 * i], rhs[2 * i + 1] = yi, ypi
    c = mp.lu_solve(M, rhs)
    return sum(c[j] * x ** j for j in range(m))


def predict(pool, A, w, nmax=4, nmax_w=5):
    """(B3, C3, kind) predicted at (A, w) from pool {(A, w): (B3, C3, dB3/dA, dC3/dA, dB3/dw, dC3/dw)}, or None.
    A: Hermite interpolation of B3/A^3, C3/A^3 in x = A^2 through the (at most nmax) valued points of the same w nearest
    in A, within 0.6. w: the same of log(B3/A^3), log(C3/A^3) in w through the (at most nmax_w) points of the same A within
    0.7. A is used when 3 or more nodes lie within 0.4, else w when 3 or more nodes lie within 0.5, else whichever
    exists. The kind ends in "far" when the nearest node is not the adjacent grid point (0.1 away) or fewer than 3 nodes."""
    Af, wf = float(A), float(w)
    A, w = mp.mpf(A), mp.mpf(w)
    same_w = [(k[0], v) for k, v in pool.items() if abs(k[1] - wf) < 1e-9 and k[0] > 0 and abs(k[0] - Af) <= 0.6]
    same_a = [(k[1], v) for k, v in pool.items() if abs(k[0] - Af) < 1e-9 and abs(k[1] - wf) <= 0.7]
    nearA = sorted(same_w, key=lambda t: abs(t[0] - Af))[:nmax]
    nearW = sorted(same_a, key=lambda t: abs(t[0] - wf))[:nmax_w]
    goodA = len([1 for a, _ in nearA if abs(a - Af) <= 0.4]) >= 3
    goodW = len([1 for x, _ in nearW if abs(x - wf) <= 0.5]) >= 3 and abs(nearW[0][0] - wf) <= 0.25
    use = "A" if goodA or (nearA and not goodW) else "w" if nearW else None
    if use == "A":
        res = []
        for i in (0, 1):
            nodes = []
            for a, v in nearA:
                a = mp.mpf(a)
                y = v[i] / a ** 3
                dydA = v[2 + i] / a ** 3 - 3 * v[i] / a ** 4
                nodes.append((a ** 2, y, dydA / (2 * a)))
            res.append(hermite(nodes, A ** 2) * A ** 3)
        far = abs(nearA[0][0] - Af) > 0.1001 or len(nearA) < 3
        return res[0], res[1], f"A{len(nearA)}" + ("far" if far else "")
    if use == "w":
        res = []
        for i in (0, 1):
            nodes = [(mp.mpf(x), mp.log(v[i] / A ** 3), v[4 + i] / v[i]) for x, v in nearW]
            res.append(mp.e ** hermite(nodes, w) * A ** 3)
        far = len(nearW) < 3 or abs(nearW[0][0] - wf) > 0.1001
        return res[0], res[1], f"w{len(nearW)}" + ("far" if far else "")
    return None


def pool_of(grids, o):
    key, val, _ = T.read_points([g for g in grids if os.path.exists(g)], {"max_move": o.get("max_move", "0.05")})
    pool = {}
    for k in val:
        try:
            with open(key[k]["file"]) as fh:
                d = json.load(fh)
            pool[k] = pool_entry(d)
        except (OSError, KeyError, ValueError):
            pass
    return pool, key


def pool_entry(d):
    return (mp.mpf(d["p_tuned"][2]), mp.mpf(d["p_tuned"][3]), mp.mpf(d["C"][0][0]), mp.mpf(d["C"][1][0]),
            mp.mpf(d["C"][0][1]), mp.mpf(d["C"][1][1]))


def run(argv):
    seeds = [a.split("=", 1)[1] for a in argv if a.startswith("--seed=")]
    o = T.W.opts_of([a for a in argv if not a.startswith("--seed=")])
    out, pdir, procs = o["grid"], o["dir"], int(o.get("procs", 5))
    os.makedirs(pdir, exist_ok=True)
    open(out, "a").close()
    pool, key = pool_of(seeds + [out], o)
    todo = [tuple(round(float(x), 9) for x in line.split(",")) for line in open(o["list"]) if line.strip()]
    todo = sorted({k for k in todo if k not in pool and key.get(k, {}).get("status") != "no value"},
                  key=lambda k: (k[1], k[0]))
    extra = [f"--{k}={o[k]}" for k in T.W.TUNE_KEYS + ("num_n",) if k in o and k != "max_move"]
    extra += ["--max_evals=" + o.get("max_evals", "14")]
    limit = [f"--cpu_limit={o['cpu_limit']}"] if "cpu_limit" in o else []
    running, n = {}, 0
    print(f"{len(todo)} points to tune, procs {procs}", flush=True)
    while todo or running:
        started = False
        while todo and len(running) < procs:
            pick = None
            for k in todo:                  # a start from the adjacent grid points first
                p = predict(pool, *k)
                if p and not p[2].endswith("far"):
                    pick = (k, p)
                    break
            if pick is None and not running:  # nothing adjacent is ready and nothing is running: take the best far start
                for k in todo:
                    p = predict(pool, *k)
                    if p:
                        pick = (k, p)
                        break
            if pick is None:
                break
            k, (b3, c3, kind) = pick
            todo.remove(k)
            n += 1
            f = os.path.join(pdir, f"p{k[0]:.6f}_{k[1]:.6f}_1.json")
            for old in (f, f[:-5] + ".log"):
                if os.path.exists(old):
                    os.remove(old)
            ps = ",".join([repr(k[0]), repr(k[1]), mp.nstr(b3, 40), mp.nstr(c3, 40)])
            cmd = T.NICE + [sys.executable, "-u", os.path.join(HERE, "third_zero.py"), "tune", f"--A={k[0]!r}",
                            f"--w={k[1]!r}", f"--p={ps}", f"--out={f}", f"--log={f[:-5]}.log"] + extra + limit
            fh = open(f[:-5] + ".stdout", "w")
            running[k] = (subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT), fh, kind, time.time(), f)
            started = True
        done = [k for k, v in running.items() if v[0].poll() is not None]
        if not done:
            if not running and not started:
                print(f"no predictor reaches {len(todo)} points: {todo[:5]}", flush=True)
                return 1
            time.sleep(3)
            continue
        for k in done:
            pr, fh, kind, ts, f = running.pop(k)
            fh.close()
            try:
                with open(f) as fr:
                    d = json.load(fr)
            except (OSError, ValueError):
                d = {"status": "no record"}
            rec = {"i": f"p{n}", "j": 0, "A": repr(k[0]), "w": repr(k[1]), "status": d.get("status"),
                   "from": f"predictor {kind}", "file": f, "evals": d.get("evals"), "sec": round(time.time() - ts, 1),
                   "r1": d.get("r1"), "H_step": d.get("H_step"), "rc": pr.returncode}
            if pr.returncode == T.GAVE_UP:
                step, evals = T.last_step(f[:-5] + ".log")
                rec.update(status="no value", evals=evals, r1=None, H_step=None, last_step=step)
            with open(out, "a") as fo:
                fo.write(json.dumps(rec) + "\n")
            if rec["status"] == "converged":
                pool[k] = pool_entry(d)
            print(f"{time.strftime('%H:%M:%S', time.gmtime())} {k} predictor {kind}: {rec['status']} evals "
                  f"{rec['evals']} {rec['sec']} s" + (f" last step {rec['last_step']}" if "last_step" in rec else ""),
                  flush=True)
    return 0


def selftest(argv):
    o = T.W.opts_of(argv)
    pool, _ = pool_of([o["seed"]], {})
    ok = True
    for w in (1.55, 2.55):
        for ns, tgt, bar in (((0.25,), 0.35, 1e-5), ((0.25, 0.35), 0.45, 1e-8), ((0.65, 0.75, 0.85), 0.55, 1e-8),
                             ((0.25, 0.35, 0.45), 0.65, 1e-8), ((1.25, 1.35, 1.45), 1.65, 1e-8)):
            nodes = {k: pool[k] for k in pool if k[1] == w and k[0] in ns}
            if o.get("mutate") == "predictor":
                k0 = min(nodes, key=lambda k: abs(k[0] - tgt))
                nodes[k0] = (nodes[k0][0] * (1 + mp.mpf("1e-3")),) + nodes[k0][1:]
            held = pool[(tgt, w)]
            b, c, kind = predict(nodes, tgt, w)
            e = max(abs(b - held[0]) / held[0], abs(c - held[1]) / held[1])
            good = e < bar
            ok &= good
            print(f"A at w {w}, nodes {ns} -> A {tgt}: relative error {mp.nstr(e, 3)} ({kind}, bar {bar:g}): "
                  f"{'PASS' if good else 'FAIL'}")
    for A in (0.75, 1.25):
        for w in (2.05, 2.55):
            rows = (round(w - 0.3, 3), round(w - 0.2, 3), round(w - 0.1, 3))
            nodes = {k: v for k, v in pool.items() if k[0] == A and k[1] in rows}
            if o.get("mutate") == "predictor":
                k0 = max(nodes, key=lambda k: k[1])
                nodes[k0] = (nodes[k0][0] * (1 + mp.mpf("1e-3")),) + nodes[k0][1:]
            held = pool[(A, w)]
            b, c, kind = predict(nodes, A, w)
            e = max(abs(b - held[0]) / held[0], abs(c - held[1]) / held[1])
            good = e < 1e-4
            ok &= good
            print(f"w at A {A}, w {w} from the 3 rows below: relative error {mp.nstr(e, 3)} ({kind}, bar 1e-4): "
                  f"{'PASS' if good else 'FAIL'}")
    print(f"SELFTEST {'PASS' if ok else 'FAIL'}" + (" [mutated: predictor]" if o.get("mutate") else ""))
    return 0 if ok else 1


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "run":
        return run(sys.argv[2:])
    if len(sys.argv) > 1 and sys.argv[1] == "selftest":
        return selftest(sys.argv[2:])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
