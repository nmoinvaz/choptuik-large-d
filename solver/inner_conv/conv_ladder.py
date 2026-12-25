#!/usr/bin/env python3
"""conv_ladder.py: solutions 3 to 7 by the convergent series, at several D and at D = infinity (#361, #1326).

    conv_ladder.py run STATE.npz RAW.csv --solution=N --ladder=M:J,M:J,... [--states=DIR]
        lifts the state along the ladder, one Newton solve each (repeated up to 4 times while |R| is not accepted and falls: newton returns once its step in omega is small), and appends one row per solve to RAW.csv (a point is written only when |R| < 1e-10, tested here)
    conv_ladder.py merge OUT.csv RAW.csv [RAW.csv ...]
        one raw file from several, in the order given: data/conv_ladder_raw.csv
    conv_ladder.py full OUT.csv --high=ladder_high_D.csv [--add=FILE.csv]
        the full solves each point is compared with: from hp/data/ladder_high_D.csv, the row of the largest kf of each
        solution and D, the last one in the file; with --add (columns solution,D,Delta,source) the values that are not in it
    conv_ladder.py table RAW.csv[,RAW.csv...] FULL.csv OUT.csv [--mutate=swap]
        data/conv_ladder.csv: for each solution and D the last three solves of its ladder, (M1, J0), (M2, J0), (M2, J1): change by M = Delta(M2, J0) - Delta(M1, J0),
        change by J = Delta(M2, J1) - Delta(M2, J0), difference from the full solve = Delta(M2, J1) - Delta_full. The changes are estimates from the ladder, not enclosures.
    conv_ladder.py check [--mutate=swap|full]
        the table on a planted ladder with known changes; exit 1 when a column is wrong. --mutate=swap: the two changes exchanged. --mutate=full: the full value shifted

The files of data/, in the order they are made, from solver/inner_conv (the run files raw*.csv are the output of `run`; a point of a D takes the last three rows of that D, so the later file wins):
    python3 conv_ladder.py merge data/conv_ladder_raw.csv raw3.csv raw4.csv raw5a.csv raw5b.csv raw5c.csv raw6.csv raw7.csv
    python3 conv_ladder.py full data/conv_ladder_full.csv --high=../../hp/data/ladder_high_D.csv --add=data/conv_ladder_full_add.csv
    python3 conv_ladder.py table data/conv_ladder_raw.csv data/conv_ladder_full.csv data/conv_ladder.csv
(ladder_high_D.csv is in hp/data; conv_ladder_full_add.csv is typed by hand, each row names its source.
raw3.csv to raw5c.csv are in the raw-data folder I361-ladder-dh610, raw6.csv and raw7.csv in I1326-series-win2, whose README gives the start of solution 7.)
Uses numpy and conv_v.py; no 80-bit longdouble."""
import csv
import os
import sys
import time

RAW = ["solution", "D", "M", "J", "a", "R", "Delta", "A", "w_over_winf", "seconds", "R_ulp_floor"]
OUT = ["solution", "D", "M", "J", "a", "R", "R_ulp_floor", "Delta", "A", "w_over_winf", "change_M", "change_J", "diff_full", "full_source"]


def run(state, raw, solution, ladder, states=None):
    import numpy as np
    from conv_v import ConvV, newton
    from conv_walk import accepted, ulp_floor
    z = np.load(state); t = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); x = z["x"]; D = "inf" if t.e == 0 else f"{2 + 1 / t.e:.10g}"
    new = not os.path.exists(raw); f = open(raw, "a", newline=""); wr = csv.writer(f)
    if new: wr.writerow(RAW)
    for M, J in ((int(p), int(q)) for p, q in (v.split(":") for v in ladder.split(","))):
        t0 = time.time(); q = ConvV(M, J, t.a, t.e); x, r, st = newton(q, q.lift(t, x), it=25); r = np.linalg.norm(q.res(x)); h = q.report(x); t = q
        fl = ulp_floor(q, x)
        for _ in range(4):
            if accepted(r, fl, 1e-10, 10.0): break
            y = newton(q, x, it=25)[0]; ry = np.linalg.norm(q.res(y))
            if ry < r: x, r = y, ry; h = q.report(x); fl = ulp_floor(q, x)
        print(f"sol {solution} D {D} M {M} J {J}: |R| {r:.1e} (floor {fl:.1e}) Delta {h['Delta']:.12f} A {h['A']:.9f} w/w_inf {h['w']:.9f}  {time.time() - t0:.0f} s", flush=True)
        if not accepted(r, fl, 1e-10, 10.0): sys.exit(f"|R| above 1e-10 and above 10 times the ulp floor {fl:.1e}: nothing written for this point")
        wr.writerow([solution, D, M, J, t.a, f"{r:.1e}", f"{h['Delta']:.14f}", f"{h['A']:.12f}", f"{h['w']:.12f}", f"{time.time() - t0:.0f}", f"{fl:.1e}"]); f.flush()
        if states: os.makedirs(states, exist_ok=True); np.savez(os.path.join(states, f"s{solution}_D{D}_M{M}_J{J}.npz"), M=M, J=J, a=t.a, e=t.e, x=x, D=D)
    f.close()


def merge(out, paths):
    """the rows of the raw files, in the order given, under one header (the files made before the column R_ulp_floor have it empty)"""
    wr = csv.DictWriter(open(out, "w", newline=""), RAW, extrasaction="raise", restval="")
    wr.writeheader()
    for p in paths:
        for r in csv.DictReader(open(p)): wr.writerow(r)


def full(out, high, add):
    names = {"third": "3", "fourth": "4", "fifth": "5", "second": "2", "first": "1"}; best = {}
    for r in csv.DictReader(open(high)):
        k = (names[r["solution"]], r["D"]); kf = int(r["kf"])
        if k not in best or kf >= best[k][0]: best[k] = (kf, r["Delta"], f"ladder_high_D.csv: {r['solution']} D {r['D']} M {r['M']} kf {kf}")
    rows = [(s, d, v[1], v[2]) for (s, d), v in best.items()]
    if add: rows += [(r["solution"], r["D"], r["Delta"], r["source"]) for r in csv.DictReader(open(add))]
    wr = csv.writer(open(out, "w", newline="")); wr.writerow(["solution", "D", "Delta", "source"])
    for r in sorted(rows, key=lambda r: (r[0], float("inf") if r[1] == "inf" else float(r[1]))): wr.writerow(r)


def table(raw, fullcsv, out, mutate=None):
    from mpmath import mp, mpf
    mp.dps = 30; fl = {(r["solution"], r["D"]): r for r in csv.DictReader(open(fullcsv))}; groups = {}
    for path in raw.split(","):
        for r in csv.DictReader(open(path)): groups.setdefault((r["solution"], r["D"]), []).append(r)
    wr = csv.writer(open(out, "w", newline="")); wr.writerow(OUT)
    for (s, D), g in groups.items():
        if len(g) < 3: raise SystemExit(f"solution {s} D {D}: fewer than 3 solves")
        a, b, c = g[-3:]
        if not (int(a["M"]) < int(b["M"]) == int(c["M"]) and int(a["J"]) == int(b["J"]) < int(c["J"])): raise SystemExit(f"solution {s} D {D}: the last three are not (M1, J0), (M2, J0), (M2, J1)")
        if any(float(r["R"]) > max(1e-10, 10 * float(r.get("R_ulp_floor") or 0)) for r in (a, b, c)): raise SystemExit(f"solution {s} D {D}: |R| above 1e-10 and above 10 times the ulp floor")
        d = [mpf(r["Delta"]) for r in (a, b, c)]; cm, cj = d[1] - d[0], d[2] - d[1]
        if mutate == "swap": cm, cj = cj, cm
        f = fl.get((s, D)); df = d[2] - mpf(f["Delta"]) * (1 + (mpf("1e-6") if mutate == "full" else 0)) if f else None
        wr.writerow([s, D, c["M"], c["J"], c["a"], c["R"], c.get("R_ulp_floor", ""), c["Delta"], c["A"], c["w_over_winf"], mp.nstr(cm, 3), mp.nstr(cj, 3), mp.nstr(df, 3) if f else "", f["source"] if f else ""])


def check(mutate):
    import tempfile
    d = tempfile.mkdtemp(); raw, fl, out = (os.path.join(d, n) for n in ("raw.csv", "full.csv", "out.csv"))
    with open(raw, "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(RAW)
        for M, J, v in ((13, 80, "1.00000000000000"), (17, 80, "1.00000100000000"), (17, 120, "1.00000100300000")): wr.writerow([3, "46", M, J, 0.05, "1.0e-14", v, "4.2", "0.88", 1, "1.0e-15"])
    with open(fl, "w", newline="") as f: wr = csv.writer(f); wr.writerow(["solution", "D", "Delta", "source"]); wr.writerow([3, "46", "1.00000100200000", "planted"])
    table(raw, fl, out, mutate); r = next(csv.DictReader(open(out))); bad = 0
    for col, want in (("change_M", 1e-6), ("change_J", 3e-9), ("diff_full", 1e-9)):
        got = float(r[col]); ok = abs(got - want) < 1e-3 * want; bad += not ok; print("ok  " if ok else "FAIL", f"{col} {got:.3e} (planted {want:.0e})")
    return bad


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if a[0] == "run": run(a[1], a[2], kw["solution"], kw["ladder"], kw.get("states"))
    elif a[0] == "merge": merge(a[1], a[2:])
    elif a[0] == "full": full(a[1], kw["high"], kw.get("add"))
    elif a[0] == "table": table(a[1], a[2], a[3], kw.get("mutate"))
    elif a[0] == "check": bad = check(kw.get("mutate")); print("PASS" if not bad else f"{bad} FAILED"); sys.exit(1 if bad else 0)
    else: sys.exit(__doc__)
