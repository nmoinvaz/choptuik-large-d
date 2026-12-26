#!/usr/bin/env python3
"""ladder_nodes.py: the nodes of the period's polynomial in x = 1/(D - 2) for solutions 7 and 8, by the fast ladder_newton_n (#1326).

    ladder_nodes.py own SOLUTION D DELTA [--ref=CSV]
        the solution of the table whose curve is nearest to DELTA at D; exit 1 when it is not SOLUTION
    ladder_nodes.py path DIR SOLUTION DSTOP --from=A.npz,B.npz,... [--dx=0.004] [--tol=0.003]
        walk in x from the states --from (at least 4, one M, J and a) down to D = DSTOP; each point starts from the cubic through the 4 nearest
        states in x, and is taken only when its Delta is within 0.05 of the nearest two states' difference of the cubic's value and own() passes;
        a miss halves the step (down to 1e-4). States go to DIR/s<S>_D<D>_M<M>_J<J>.npz, one line per point to DIR/path.csv
    ladder_nodes.py nodes DIR SOLUTION J M D... --pool=A.npz,B.npz,... [--dJ=30] [--a2=A2] [--quick=D,D] [--qerr=E]
        each D is solved at M - 8 and M with the same J and a, from the cubic through the 4 pool states nearest in x, then at (M, J + dJ) from
        the M state with omega moved by 1e-4, which the solve must undo. Row of DIR/rows.csv: solution,D,Delta,form,M,J,a,error,J_step,
        constraint,seconds; error is the largest of the M step, the J step and the a step (--a2: one more solve at that a). A row whose
        Delta is nearer another solution's curve is not written and the run exits 1.
        a D in --quick gets one solve at M and J, and --qerr in the error column (J_step blank).
    ladder_nodes.py rows ROWS.csv... --write=CSV
        the rows of every file, the largest M kept at each (solution, D), sorted by D with infinity last
    ladder_nodes.py check CSV [--ref=CSV] [--mutate=curve|error|cols]
        columns, a finite Delta, error not below J_step, constraint below 1e-9, D of at most 6 digits, and own() at every row; exit 1 when one
        fails. The controls each must exit 1: curve moves one Delta onto the nearest other solution's curve, error sets one error below
        its J step, cols drops a column.
Stops at the first D that does not solve."""
import csv
import os
import sys

import numpy as np

import ladder_n as L
import ladder_series as S

TOL = 0.003
REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "hp", "data", "solutions_all_D.csv")


def curves(path=None):
    """{solution: [(e, Delta)]} of the table, sorted by e"""
    c = {}
    for r in csv.DictReader(open(path or REF)):
        if r["D"] != "inf" and r["Delta"]: c.setdefault(int(r["solution"]), {})[1 / (float(r["D"]) - 2)] = float(r["Delta"])
    return {k: sorted(v.items()) for k, v in c.items()}


def at(curve, e):
    """Delta of a curve at e by the line through its two neighbors, None outside its points"""
    for (e0, d0), (e1, d1) in zip(curve, curve[1:]):
        if e0 <= e <= e1: return d0 + (d1 - d0) * (e - e0) / (e1 - e0)


def own(sol, D, delta, path=None):
    """(ok, nearest solution, {solution: Delta of its curve at D}); not ok when another curve is nearer to delta, or, where the solution's own
    curve does not reach D, when another curve is within TOL"""
    e = 1 / (float(D) - 2); v = {k: at(c, e) for k, c in curves(path).items()}; v = {k: x for k, x in v.items() if x is not None}
    if not v: return True, None, v
    near = min(v, key=lambda k: abs(v[k] - delta))
    ok = near == sol if sol in v else all(abs(x - delta) > TOL for k, x in v.items() if k != sol)
    return ok, near, v


def guess(files, D, dst):
    """the polynomial in e through the (at most 4) states nearest to D, written as a state; returns the cubic's Delta and the Deltas of the 4"""
    E = 0.0 if D == "inf" else 1 / (float(D) - 2); Z = sorted((np.load(p) for p in files), key=lambda z: abs(float(z["e"]) - E))[:4]
    e = [float(z["e"]) for z in Z]
    c = [np.prod([(E - e[j]) / (e[i] - e[j]) for j in range(len(e)) if j != i]) for i in range(len(e))]
    np.savez(dst, M=Z[0]["M"], J=Z[0]["J"], a=Z[0]["a"], e=E, x=sum(ci * z["x"] for ci, z in zip(c, Z)))
    ds = [S.ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])).report(z["x"])["Delta"] for z in Z]
    return sum(ci * d for ci, d in zip(c, ds)), ds


def solve(src, dst, D, M, J, shift=0.0, a=None):
    inp = dst[:-4] + ".in"; L.start(src, inp, M, J, a=a)
    if shift:
        lines = open(inp).read().split("\n"); lines[1] = repr(float(lines[1]) + shift); open(inp, "w").write("\n".join(lines))
    rc, line, sec = L.solve(inp, dst, D, S.EXE, int(os.environ.get("LADDER_THREADS", 4))); print(f"   D {D} M {M} J {J}: {line}  {sec:.0f} s, exit {rc}", flush=True)
    if rc: return None
    s, x, r = L.residual(dst); h = s.report(x); return h["Delta"], r, sec, s.a


def path(d, sol, Dstop, start, dx, ref):
    pool = list(start); z = np.load(pool[0]); M, J = int(z["M"]), int(z["J"])
    e = max(float(np.load(p)["e"]) for p in pool); E1 = 1 / (float(Dstop) - 2)
    while e < E1 - 1e-12:
        step = dx
        while True:
            en = min(e + step, E1); D = f"{1 / en + 2:.6g}"; en = 1 / (float(D) - 2)
            g, ds = guess(pool, D, f"{d}/guess.npz"); dst = f"{d}/s{sol}_D{D}_M{M}_J{J}.npz"; new = solve(f"{d}/guess.npz", dst, D, M, J)
            if new:
                miss = abs(new[0] - g); ok, near, v = own(sol, D, new[0], ref)
                if (len(ds) < 4 or miss < 0.05 * max(abs(ds[0] - ds[1]), 1e-6)) and ok: break
                print(f"   D {D}: Delta {new[0]:.9f} guess {g:.9f} nearest {near}, step {step:.1e} halved", flush=True)
            else: print(f"   D {D}: no solve, step {step:.1e} halved", flush=True)
            step /= 2
            if step < 1e-4: print(f"solution {sol}: stopped at D {D}", flush=True); sys.exit(1)
        with open(f"{d}/path.csv", "a") as f: f.write(f"{sol},{D},{new[0]:.12f},{M},{J},{new[3]:.10g},{miss:.1e},{new[1]:.1e},{new[2]:.0f}\n")
        print(f"solution {sol} D {D}: Delta {new[0]:.12f}  guess miss {miss:.1e}  nearest {near}", flush=True); pool.append(dst); e = en


HEAD = ["solution", "D", "Delta", "form", "M", "J", "a", "error", "J_step", "constraint", "seconds"]


def collect(files, dst):
    best = {}
    for f in files:
        for r in csv.reader(open(f)):
            if (r[0], r[1]) not in best or int(r[4]) >= int(best[r[0], r[1]][4]): best[r[0], r[1]] = r
    out = [best[k] for k in sorted(best, key=lambda k: (int(k[0]), float("inf") if k[1] == "inf" else float(k[1])))]
    with open(dst, "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([HEAD] + out)
    return len(out)


def check(path, ref, mutate=""):
    rows = list(csv.reader(open(path))); head, rows = rows[0], rows[1:]; bad = []
    if mutate == "cols": head = head[:-1]; rows = [r[:-1] for r in rows]
    if mutate == "error": rows[0][7] = "1e-30"; rows[0][8] = "1e-9"
    if mutate == "curve":
        r = rows[0]; e = 1 / (float(r[1]) - 2); v = {k: x for k, x in ((k, at(c, e)) for k, c in curves(ref).items()) if x is not None and k != int(r[0])}
        r[2] = f"{v[min(v, key=lambda k: abs(v[k] - float(r[2])))]:.12f}"
    if head != HEAD: bad.append(f"columns {head}")
    for r in rows:
        if len(r) != len(HEAD): bad.append(f"D {r[1]}: {len(r)} fields"); continue
        sol, D, delta, _, M, J, a, err, js, con, sec = r
        if not np.isfinite(float(delta)): bad.append(f"D {D}: Delta {delta}")
        if js and float(err) < float(js): bad.append(f"D {D}: error {err} below J step {js}")
        if float(con) >= 1e-9: bad.append(f"D {D}: constraint {con}")
        if D != "inf" and len(D.replace(".", "").lstrip("0")) > 6: bad.append(f"D {D}: more than 6 digits")
        ok, near, v = own(int(sol), D, float(delta), ref)
        if not ok: bad.append(f"D {D}: Delta {delta} is nearest to solution {near}")
    print(f"{path}: {len(rows)} rows, " + ("ok" if not bad else f"{len(bad)} failures"), *bad, sep="\n  " if bad else "")
    return not bad


def nodes(d, sol, J, M, Ds, pool, dJ, a2, ref, quick=(), qerr=""):
    lo = M - 8
    for D in Ds:
        out = {}; g, _ = guess(pool, D, f"{d}/guess_D{D}.npz")
        if D in quick:
            dst = f"{d}/s{sol}_D{D}_M{M}_J{J}.npz"; q = solve(f"{d}/guess_D{D}.npz", dst, D, M, J)
            if q is None: print(f"solution {sol}: stopped at D {D}, M {M}", flush=True); sys.exit(1)
            ok, near, v = own(sol, D, q[0], ref)
            if not ok: print(f"solution {sol} D {D}: Delta {q[0]:.9f} is nearest to solution {near}, curves {v}; not written", flush=True); sys.exit(1)
            with open(f"{d}/rows.csv", "a") as f: f.write(f"{sol},{D},{q[0]:.12f},series,{M},{J},{q[3]:.10g},{qerr},,{q[1]:.1e},{q[2]:.0f}\n")
            print(f"solution {sol} D {D}: Delta {q[0]:.12f}  guess {g:.9f}  one solve, error column {qerr or 'blank'}  nearest {near}", flush=True); continue
        for m in (lo, M):
            dst = f"{d}/s{sol}_D{D}_M{m}_J{J}.npz"; out[m] = solve(f"{d}/guess_D{D}.npz", dst, D, m, J)
            if out[m] is None: print(f"solution {sol}: stopped at D {D}, M {m}", flush=True); sys.exit(1)
        dst = f"{d}/s{sol}_D{D}_M{M}_J{J + dJ}.npz"; jn = solve(f"{d}/s{sol}_D{D}_M{M}_J{J}.npz", dst, D, M, J + dJ, 1e-4)
        if jn is None: print(f"solution {sol}: J step stopped at D {D}", flush=True); sys.exit(1)
        ms, js = abs(out[M][0] - out[lo][0]), abs(jn[0] - out[M][0]); asp = 0.0
        if a2:
            an = solve(f"{d}/s{sol}_D{D}_M{M}_J{J}.npz", f"{d}/s{sol}_D{D}_M{M}_J{J}_a{a2}.npz", D, M, J, 1e-4, a2)
            if an is None: print(f"solution {sol}: a step stopped at D {D}", flush=True); sys.exit(1)
            asp = abs(an[0] - out[M][0])
        ok, near, v = own(sol, D, out[M][0], ref)
        if not ok: print(f"solution {sol} D {D}: Delta {out[M][0]:.9f} is nearest to solution {near}, curves {v}; not written", flush=True); sys.exit(1)
        with open(f"{d}/rows.csv", "a") as f: f.write(f"{sol},{D},{out[M][0]:.12f},series,{M},{J},{out[M][3]:.10g},{max(ms, js, asp):.1e},{js:.1e},{out[M][1]:.1e},{out[M][2]:.0f}\n")
        print(f"solution {sol} D {D}: Delta {out[M][0]:.12f}  guess {g:.9f}  M step {ms:.1e}  J step {js:.1e}  a step {asp:.1e}  nearest {near}", flush=True)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    S.EXE = kw.get("exe", S.EXE); ref = kw.get("ref"); TOL = float(kw.get("tol", TOL))
    if a[0] == "own":
        ok, near, v = own(int(a[1]), a[2], float(a[3]), ref); print(f"solution {a[1]} D {a[2]} Delta {a[3]}: nearest {near}, curves " + ", ".join(f"{k}: {x:.6f}" for k, x in sorted(v.items())))
        sys.exit(0 if ok else 1)
    if a[0] == "rows": print(collect(a[1:], kw["write"]), "rows written"); sys.exit(0)
    if a[0] == "check": sys.exit(0 if check(a[1], ref, kw.get("mutate", "")) else 1)
    os.makedirs(a[1], exist_ok=True)
    if a[0] == "path": path(a[1], int(a[2]), a[3], kw["from"].split(","), float(kw.get("dx", 0.004)), ref)
    if a[0] == "nodes": nodes(a[1], int(a[2]), int(a[3]), int(a[4]), a[5:], kw["pool"].split(","), int(kw.get("dJ", 30)), float(kw["a2"]) if "a2" in kw else None, ref, set(kw.get("quick", "").split(",")) - {""}, kw.get("qerr", ""))
