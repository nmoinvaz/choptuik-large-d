#!/usr/bin/env python3
"""series_low.py: solutions of D = infinity followed to low D with the center series, ladder_newton_n.cpp (#1326).

    series_low.py walk OUT SOL D... --seed=DIR      solve at each D in turn (D as written is the D solved, at most six digits)
        [--a=0.08] [--J=170] [--aim=1e-8] [--M=41] [--dJ=0.15] [--da=0.001]
    series_low.py jcheck OUT D... [--frac=0.15] [--base=J]   each point again at J2 = the next multiple of 10 at or above J * (1 + frac), from its last state
                                                       (--base: from the state at that J, J2 over the base); adds OUT/jcheck.jsonl
    series_low.py table OUT... --write=CSV          the points that count, from each OUT/walk.jsonl; exit 1 if a check fails
        [--main=CSV] [--rows=CSV] [--mutate=jump|main|step|J15|grid|order|state|grow|quintic]

At each D three solves: (M - 8, J), (M, J) and (M, J + dJ), dJ = 40 or --dJ times J if larger, M = --M (41), at a = --a (0.08), the last two started from the one before.  J starts at --J (170, and is not below it later) and goes up by 40 when the last J step is
above --aim (1e-8).  The first solve starts from the polynomial in x = 1/(D - 2) through the (M - 8, J) states of the four nearest points; the first points
start from the M 17 states in --seed.  A point is not taken when its omega or first coefficient miss the prediction by more than 0.4%, or a solve fails;
the step in x is then halved.  --da raises a by that much per unit of D downward from the last point (or the first D).  OUT/threads, if present, gives the solver's threads at each solve.

A point counts in the table when (1) the M step and the J step each move Delta by less than 1e-6 (and so does the step to a second J of at least 10 * floor(1.15 J / 10): the walk's own J step (second J = its J, base = J - dJ), else OUT/jcheck.jsonl's step (J2 over its base)), (2) the cubic in x through the four nearest other
points of its solution meets its Delta to 1e-3 (at the two ends the check is one-sided and the limit 1e-2); at D 13 and below, not at an end, the quintic through the six nearest meets it to 1e-6 (both misses are printed; --mutate=quintic moves D 12 by 3e-6), and (3) where --main has a solved value of
this solution at the same D, the two agree to 1e-5.  The sizes of the largest coefficient at 0.7 J and at J are printed, and GROWS flags a row where the size at J is above 1e-2 and above a tenth of that at 0.7 J; it rejects nothing, since the high-D rows' coefficients grow while their steps are small.  Columns are those of hp/data/points_series.csv: Delta at (M, J + 40), error the larger of
the two steps, constraint the largest residual of conv_v.py's equations on that state over the powers below 30 (code that shares nothing with the
solver; above those float64 cancellation swamps it; limit 1e-8), seconds of the last solve.  --rows writes the same points as the rows of kind low of solver/inner_conv/data/nodes_five.csv
(solution, D, kind, Delta, M, J, a, M_step, J_step, seconds).

Solution 5's tables hp/data/points_series_s5low.csv and data/nodes_five.csv (rows of kind low) are written from solver/inner_conv by
    python3 series_low.py table OUT/walk OUT/walk49 OUT/walk14 OUT/walk17 OUT/walk12 OUT/walk18 OUT/walk19 OUT/walk21 OUT/walk125 --write=../../hp/data/points_series_s5low.csv --rows=data/nodes_five.csv --main=../../hp/data/solutions_all_D.csv
where OUT is the raw folder I1326-s5low-dh610 (a later directory's point replaces an earlier one at the same D, and the table exits if the later one has the lower J)."""
import csv
import glob
import json
import math
import os
import re
import subprocess
import sys
import time
from decimal import Decimal
from fractions import Fraction

import numpy as np

import ladder_n as L
from conv_v import ConvV, revar

HEAD = ["solution", "D", "Delta", "form", "M", "J", "a", "error", "J_step", "constraint", "seconds"]


def x_of(D):
    return 1 / (float(D) - 2)


def interp(x, nodes):
    """the polynomial through the (x, value) nodes at x, in exact rationals"""
    x, s = Fraction(x), Fraction(0)
    for u, v in nodes:
        t = Fraction(v)
        for b, _ in nodes:
            if b != u: t *= (x - Fraction(b)) / (Fraction(u) - Fraction(b))
        s += t
    return s


def D_of(x):
    return f"{2 + 1 / x:.6g}"


def load(path, M, J, a):
    """a state as (w, Y, Z) at this M, J and a"""
    M0, J0, a0, w, Y, Z = L.read(path)
    if a != a0: Y, Z = revar(Y, a0, a, J), revar(Z, a0, a, J)
    return w, L.fit(Y, M, J), L.fit(Z, M, J)


def predict(known, x, M, J, a):
    """the polynomial in x through the four states of known [(x, path)] nearest to x"""
    near = sorted(known, key=lambda k: abs(k[0] - x))[:4]
    X = [k[0] for k in near]
    states = [load(p, M, J, a) for _, p in near]
    c = [np.prod([(x - X[j]) / (X[i] - X[j]) for j in range(len(X)) if j != i]) for i in range(len(X))]
    return tuple(sum(ci * s[n] for ci, s in zip(c, states)) for n in range(3))


def solve(out, sol, D, M, J, a, guess):
    """returns (state path, record) or (None, record)"""
    dst = f"{out}/states/s{sol}_D{D}_M{M}_J{J}.txt"
    L.write(dst + ".in", M, J, a, guess[0], guess[1], guess[2])
    threads = "2"
    if os.path.exists(f"{out}/threads"):
        with open(f"{out}/threads") as f: threads = f.read().strip()
    exe = os.path.join(out, "bin", "ladder_newton_e")
    t = time.time()
    r = subprocess.run(["nice", "-n", "12", exe, dst + ".in", dst + ".part", str(Decimal(D) - 2), "0", threads, "20", "1e-6"], capture_output=True, text=True)
    sec = time.time() - t
    os.remove(dst + ".in")
    with open(f"{out}/solver.log", "a") as f: f.write(f"== solution {sol} D {D} M {M} J {J} a {a:g} threads {threads}: exit {r.returncode}, {sec:.0f} s\n{r.stdout}{r.stderr}")
    rec = dict(M=M, J=J, seconds=round(sec, 1), steps=len(re.findall(r"^it ", r.stdout, re.M)), exit=r.returncode)
    if r.returncode: return None, rec
    with open(dst + ".part") as f: head = f.read(4000).split()
    if not math.isfinite(float(head[3])) or "nan" in r.stdout:
        rec["exit"] = 2
        return None, rec
    os.replace(dst + ".part", dst)
    _, _, _, w, Y, _ = L.read(dst)
    rec.update(omega=head[3], Delta=2 * math.pi / w, A=abs(complex(Y[0, 0])))
    return dst, rec


def walk(out, sol, Ds, seed, a, J, aim, Mtop=41, jfrac=0.0, da=0.0):
    os.makedirs(f"{out}/states", exist_ok=True)
    log = f"{out}/walk.jsonl"
    J0 = J
    hist = {0: []}                                                     # the states solved at (M - 8, J): [(x, state path)]
    done = []
    if os.path.exists(log):
        with open(log) as f: done = [r for r in map(json.loads, f) if r["solution"] == sol]
    for r in done:
        hist[0].append((x_of(r["D"]), f"{out}/states/{r['states'][0]}"))
        J = r["J"] - (0 if abs(r["J_step"]) > aim else r.get("dJ", 40))
    J = max(J, J0)
    a_ref, D_ref = (done[-1]["a"], float(done[-1]["D"])) if done else (a, float(Ds[0]))
    seeds = []
    for p in glob.glob(f"{seed}/s{sol}_D*_M17_*.txt"):
        m = re.search(r"_D([0-9.]+)_M", p)
        if m: seeds.append((x_of(m[1]), p))
    todo = list(Ds)
    while todo:
        D = todo.pop(0)
        x = x_of(D)
        if any(r["D"] == D for r in done): continue
        a = round(a_ref + da * (D_ref - float(D)), 5)
        states, recs = [], []
        dJ = max(40, 10 * round(jfrac * J / 10))
        for n, (M, Jn) in enumerate(((Mtop - 8, J), (Mtop, J), (Mtop, J + dJ))):
            if n: guess = load(states[-1], M, Jn, a)                        # the state just solved is far closer than any prediction
            elif len(hist[0]) >= 3: guess = guess0 = predict(hist[0], x, M, Jn, a)
            else: guess = guess0 = predict(hist[0] + [s for s in seeds if all(abs(s[0] - o[0]) > 1e-9 for o in hist[0])], x, M, Jn, a)
            path, rec = solve(out, sol, D, M, Jn, a, guess)
            recs.append(rec)
            if path is None: break
            states.append(path)
        miss = None
        if len(states) == 3:
            w, A = float(recs[0]["omega"]), recs[0]["A"]
            miss = max(abs(w - guess0[0]) / w, abs(A - abs(guess0[1][0, 0])) / A)
        tol = 0.004 if len(hist[0]) > 2 else 0.01
        if miss is None or not miss <= tol:
            why = f"no solve, exit {recs[-1]['exit']}" if miss is None else f"{miss:.1e} from the prediction"
            print(f"solution {sol} D {D}: not taken, {why}", flush=True)
            for p in states: os.replace(p, p + ".rejected")
            if not hist[0]: return
            below = min(hist[0], key=lambda k: abs(k[0] - x))[0]
            mid = (below + x) / 2
            if abs(mid - below) < 2e-4: print(f"solution {sol}: stopped before D {D}", flush=True); return
            todo = [D_of(mid), D] + todo
            continue
        d33, d41, d = (r["Delta"] for r in recs)
        Ms, Js = d41 - d33, d - d41
        if abs(Js) >= 1e-6 and J + dJ <= 330:                            # the point again at a larger J
            print(f"solution {sol} D {D}: J step {Js:+.1e} at J {J + dJ}, again", flush=True)
            J += dJ
            todo = [D] + todo
            continue
        rec = dict(solution=sol, D=D, Delta=f"{d:.12f}", M_step=Ms, J_step=Js, M=Mtop, J=J + dJ, dJ=dJ, a=a, miss=miss, states=[os.path.basename(p) for p in states],
                   solves=recs, utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()))
        with open(log, "a") as f: f.write(json.dumps(rec) + "\n")
        print(f"solution {sol} D {D}: Delta {d:.12f}  M step {Ms:+.1e}  J step {Js:+.1e} over {dJ}  J {J + dJ}  miss {miss:.1e}  "
              f"{'/'.join(str(r['steps']) for r in recs)} steps  {'/'.join(format(r['seconds'], '.0f') for r in recs)} s", flush=True)
        hist[0].append((x, states[0]))
        done.append(rec)
        J = J + dJ if abs(Js) > aim else J


def jcheck(out, Ds, frac, base=None):
    """for each point of OUT/walk.jsonl at these D: Delta again at J * (1 + frac) from the point's last state; appends OUT/jcheck.jsonl"""
    with open(f"{out}/walk.jsonl") as f: recs = {r["D"]: r for r in map(json.loads, f)}
    for D in Ds:
        r = recs[D]
        b = base or r["J"]
        J2 = 10 * math.ceil(Fraction(b) * (1 + Fraction(frac).limit_denominator(1000)) / 10)
        last = f"{out}/states/{r['states'][2]}" if base is None else f"{out}/states/s5_D{D}_M{r['M']}_J{base}.txt"
        ref = float(r["Delta"]) if base is None else next(v["Delta"] for v in r["solves"] if v["M"] == r["M"] and v["J"] == base)
        path, rec = solve(out, r["solution"], D, r["M"], J2, r["a"], load(last, r["M"], J2, r["a"]))
        if path is None: print(f"D {D}: no solve at J {J2}", flush=True); continue
        step = rec["Delta"] - ref
        with open(f"{out}/jcheck.jsonl", "a") as f: f.write(json.dumps(dict(solution=r["solution"], D=D, J=r["J"], base=b, J2=J2, J2_step=step, seconds=rec["seconds"])) + "\n")
        print(f"solution {r['solution']} D {D}: J {b} to {J2}: {step:+.1e}  {rec['seconds']:.0f} s", flush=True)


def constraint(rec, mutate):
    """the largest residual of conv_v.py's equations on the point's last state, over the powers below 30: at higher powers float64 cancels"""
    M, J, a, w, Y, Z = L.read(rec["last"])
    if mutate == "state": Y[3, 0] *= 1 + 1e-6
    s = ConvV(M, 30, a, x_of(rec["D"]))
    r = s.res(s.pack(L.turn(Y[:31], np.pi / 2), L.turn(Z[:31], np.pi / 2), w))[:-1]
    return float(np.abs(r).reshape(2, 31, s.K, 2)[:, :30].max())


def tail_sizes(rec, mutate):
    """the largest coefficient at power J and at 0.7 J; the table flags a row whose size at J is above 1e-2 and above a tenth of the size at 0.7 J (what counts is the coefficient times |v|^k where it is used, and there |v| is small, so the flag rejects nothing)"""
    M, J, a, w, Y, Z = L.read(rec["last"])
    if mutate == "grow": Y[J] *= 1e6
    top = lambda j: float(max(np.abs(Y[j]).max(), np.abs(Z[j]).max()))
    return top(J), top(int(0.7 * J))


def table(outs, write, main, mutate, rows_csv=None):
    if mutate == "order": outs = outs + [o for o in outs if o.endswith("walk14")]
    pts, jc = {}, {}
    for out in outs:
        with open(f"{out}/walk.jsonl") as f:
            for r in map(json.loads, f):
                k = r["solution"], r["D"]
                if k in pts and r["J"] < pts[k]["J"]: sys.exit(f"{out} replaces D {r['D']} at J {pts[k]['J']} by J {r['J']}: list it before the directory with the higher J")
                pts[k] = dict(r, last=f"{out}/states/{r['states'][2]}")
        if os.path.exists(f"{out}/jcheck.jsonl"):
            with open(f"{out}/jcheck.jsonl") as f:
                for j in map(json.loads, f): jc[j["solution"], j["D"], j["J"]] = j
    for (sol, D, J), j in jc.items():
        if (sol, D) in pts and pts[sol, D]["J"] == J:
            pts[sol, D].update(J2_step=j["J2_step"], J2=j["J2"], base=j.get("base", J))
    pts = sorted(pts.values(), key=lambda r: (r["solution"], -float(r["D"])))
    ref = {}
    if main:
        with open(main) as f:
            for r in csv.DictReader(f):
                if r["grade"] == "solved" and r["D"] != "inf": ref.setdefault((int(r["solution"]), Decimal(r["D"])), []).append(float(r["Delta"]))
    values = {(r["solution"], r["D"]): float(r["Delta"]) for r in pts}
    if mutate:
        r = pts[len(pts) // 2]
        k = (r["solution"], r["D"])
        if mutate == "jump": values[k] += 1e-2
        if mutate == "step": r["J_step"] = 2e-6
        if mutate == "quintic": values[5, next(r["D"] for r in pts if float(r["D"]) == 12)] += 3e-6
        if mutate == "J15": r["J2_step"] = 2e-6; r.setdefault("base", r["J"] - r.get("dJ", 40)); r.setdefault("J2", r["J"])
        if mutate == "main":
            k = next((r["solution"], r["D"]) for r in pts if (r["solution"], Decimal(r["D"])) in ref)
            values[k] += 3e-5
    rows, nrows, failed, compared, ngrow = [], [], [], 0, 0
    for r in pts:
        sol, D, x = r["solution"], r["D"], x_of(r["D"])
        bad = []
        if not (abs(r["M_step"]) < 1e-6 and abs(r["J_step"]) < 1e-6): bad.append("step")
        if "J2_step" in r: j15, base, J2 = abs(r["J2_step"]), r["base"], r["J2"]
        else: j15, base, J2 = abs(r["J_step"]), r["J"] - r.get("dJ", 40), r["J"]
        need = 10 * math.floor(Fraction(115, 100) * base / 10)
        if mutate == "grid" and J2 == need: J2 -= 10
        if not (j15 < 1e-6 and J2 >= need): bad.append("J15")
        others = [(x_of(o["D"]), values[sol, o["D"]]) for o in pts if o["solution"] == sol and o["D"] != D
                  and abs(o["M_step"]) < 1e-6 and abs(o["J_step"]) < 1e-6]
        near = sorted(others, key=lambda o: abs(o[0] - x))[:6]
        inside = min(o[0] for o in others) < x < max(o[0] for o in others)
        cont = float(Fraction(values[sol, D]) - interp(x, near[:4]))
        if len(near) < 4 or not abs(cont) < (1e-3 if inside else 1e-2): bad.append("continuation")
        cont5 = float(Fraction(values[sol, D]) - interp(x, near)) if len(near) == 6 else float("nan")
        if inside and float(D) <= 13 and not abs(cont5) < 1e-6: bad.append("quintic")
        agree = ""
        if (sol, Decimal(D)) in ref:
            compared += 1
            diff = min((values[sol, D] - v for v in ref[sol, Decimal(D)]), key=abs)
            agree = f"  main {diff:+.1e}"
            if not abs(diff) < 1e-5: bad.append("main")
        res = constraint(r, mutate)
        if not res < 1e-8: bad.append("constraint")
        sJ, s07 = tail_sizes(r, mutate)
        grows = sJ > 1e-2 and sJ > s07 / 10
        ngrow += grows
        print(f"solution {sol} D {D}: Delta {values[sol, D]:.12f}  M {r['M_step']:+.1e}  J {r['J_step']:+.1e}  leave-one-out cubic {cont:+.1e} quintic {cont5:+.1e}{'' if inside else ' (end)'}{agree}"
              f"  constraint {res:.1e}  J {base} to {J2} ({100 * (J2 - base) / base:.2f}%), size at 0.7 J {s07:.1e}, at J {sJ:.1e}{'  GROWS' if grows else ''}{'  FAILS ' + ','.join(bad) if bad else ''}", flush=True)
        if bad: failed.append((sol, D, bad))
        else:
            rows.append([sol, D, f"{values[sol, D]:.12f}", "series", r["M"], r["J"], f"{r['a']:g}", f"{max(abs(r['M_step']), abs(r['J_step'])):.1e}",
                         f"{abs(r['J_step']):.1e}", f"{res:.1e}", f"{r['solves'][2]['seconds']:.0f}"])
            nrows.append([sol, D, "low", f"{values[sol, D]:.12f}", r["M"], r["J"], f"{r['a']:g}", f"{abs(r['M_step']):.1e}", f"{abs(r['J_step']):.1e}",
                          f"{r['solves'][2]['seconds']:.0f}"])
    if write:
        with open(write, "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([HEAD] + rows)
    if rows_csv:
        with open(rows_csv, "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", "D", "kind", "Delta", "M", "J", "a", "M_step", "J_step", "seconds"]] + nrows)
    print(f"{len(rows)} points count, {len(failed)} fail, {compared} compared with main, {ngrow} with growing coefficients (printed, not a failure)")
    return failed


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if args[0] == "walk":
        out = os.path.abspath(args[1])
        walk(out, int(args[2]), args[3:], kw["seed"], float(kw.get("a", 0.08)), int(kw.get("J", 170)), float(kw.get("aim", 1e-8)), int(kw.get("M", 41)), float(kw.get("dJ", 0)), float(kw.get("da", 0)))
    elif args[0] == "jcheck":
        jcheck(os.path.abspath(args[1]), args[2:], float(kw.get("frac", 0.15)), int(kw["base"]) if "base" in kw else None)
    elif args[0] == "table":
        sys.exit(1 if table(args[1:], kw.get("write"), kw.get("main"), kw.get("mutate"), kw.get("rows")) else 0)
    else:
        sys.exit(__doc__)
