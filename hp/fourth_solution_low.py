#!/usr/bin/env python3
"""Delta of the fourth echoing solution below D 46 (#1326), from the states in the raw-data folder I1326-fourth-macm3.

    python3 fourth_solution_low.py ham RAW/I1326-fourth-macm3 [--threads=2] [--mutate=swap]
    python3 fourth_solution_low.py table RAW/I1326-fourth-macm3 --csv=data/fourth_solution_low.csv
    python3 fourth_solution_low.py table RAW/I1326-fourth-macm3 --check=data/fourth_solution_low.csv [--mutate=bump]

`ham` needs the hp build (hpkernel); it writes <state>.ham.json beside each form-S state on 48 points or more: form A's
segment residual in double-double with a slaved. `table` needs mpmath only.
Its control --mutate=swap swaps two terms in a's slaving, writes nothing and must fail (exit 1, some residual above
1e-6).

A solve on another D's quotients (<state>_lag) is not a row.

Raw layout: s/<run>/<state>.npz with <state>.npz.jsonl (ladder_reduce.py's state and record; the record alone for a solve
that only gives an error) and the run's walk.jsonl (fourth_low_walk.py's, for the seconds), and rt/<walk>/walk.csv
(rtshoot's) for RT. A run named top<N> holds p1 up to harmonic N (ladder_reduce.py --top=N), any other run up to 23. The
table has one row per D and form, the solve with the highest harmonic of p1, then the most t points M, then the most free
harmonics kf. kc is the length of the series from the center, node the first matching point, ks the length of the
horizon series.

error, for Gundlach's form at a D solved to harmonic 33, is the cut term |Delta held to harmonic 33 - Delta held to
23| (48 points) there, plus the grid term |Delta on 64 points - Delta on 48| where 64 were solved. At any other D it
is the grid term |Delta on 48 points - Delta on 32| plus the cut term, each at the nearest D in 1/(D-2) where it was
measured; that grid term overstates the error of a row solved on 48 points. For RT, error is |Delta - Delta of the
next smaller M at the same D|. These are changes under refinement, not bounds. constraint is ham.json's largest value
(Gundlach) or walk.csv's constraint (RT). seconds is the walk's time for that point (Gundlach) or walk.csv's (RT),
empty for a state made outside a walk. grade is "start" for Gundlach's form on 32 points, which serves as a starting
state only, "follows its seed" for an RT row whose left-out directions keep the seed's Delta (walk.csv's column
grade), which checks the equations and is no second value, and "value" otherwise.

For another solution in the same raw layout: --solution=N names it, --cols=8 writes the first eight columns, --line=Delta
tests the rows' own Delta in place of the 32-point values, --error=largest takes the error of largest() in place of the one
below, --also=S.npz,... adds another solver's states to largest()'s checks and no row, and --bump sets the size of --mutate=bump.

`table` exits 1 when a D's value (on 32 points for Gundlach's form, so that one grid is compared) is farther than
--bar (1e-7) from the polynomial in 1/(D-2) through its neighbours' (the ends are not checked), when the two forms
differ by more than --overlap (1e-9) at a shared D whose RT row is a value, or, with --check, when the rebuilt rows
differ from the file. --mutate=bump adds 1e-6 to the middle row and must fail.
"""
import csv
import glob
import io
import json
import os
import sys

from mpmath import mp

COLS = ["solution", "D", "Delta", "form", "M", "error", "constraint", "seconds", "kf", "kc", "node", "ks", "grade"]


def lines(path):
    with open(path) as f:
        return [json.loads(x) for x in f if x.strip()]


def meta_of(path):
    import numpy as np
    with np.load(path) as d:
        return json.loads(str(d["meta"]))


def states(raw):
    """(state's path, its record, its meta) for every solve of Gundlach's form; meta is None where only the record is kept"""
    for jsonl in sorted(glob.glob(os.path.join(raw, "s", "*", "*.npz.jsonl"))):
        if ".failed" in os.path.basename(jsonl) or "_lag" in os.path.basename(jsonl):
            continue
        path = jsonl[:-6]
        rec, meta = lines(jsonl)[-1], meta_of(path) if os.path.exists(path) else None
        if (meta is None or meta.get("solved")) and rec.get("mutate", "none") == "none":
            yield path, rec, meta


def gundlach(raw):
    for path, rec, meta in states(raw):
        walk, seconds = os.path.join(os.path.dirname(path), "walk.jsonl"), rec.get("seconds")
        if os.path.exists(walk):
            for r in lines(walk):
                if r["passed"] and mp.mpf(r["D"]) == mp.mpf(rec["D"]) and r["M"] == rec["M"]:
                    seconds = r["seconds"]
        ham, constraint = path[:-4] + ".ham.json", ""
        if os.path.exists(ham):
            with open(ham) as f:
                constraint = f"{json.load(f)['worst']:.1e}"
        run = os.path.basename(os.path.dirname(path))
        yield dict(D=mp.mpf(rec["D"]), form="Gundlach", M=int(rec["M"]), kf=int(rec["kf"]), Delta=mp.mpf(rec["Delta"]),
                   top=int(run[3:]) if run.startswith("top") else 23,
                   constraint=constraint, seconds=seconds, kc=None if meta is None else int(meta["kc"]),
                   node=None if meta is None else meta["nodes"][0], ks=int(rec["ks"]))


def rt(raw):
    for path in sorted(glob.glob(os.path.join(raw, "rt", "*", "walk.csv"))):
        with open(path) as f:
            for r in csv.DictReader(f):
                M = int(r["M"])
                yield dict(D=mp.mpf(r["D"]), form="RT", M=M, kf=M, top=0, Delta=mp.mpf(r["Delta"]),
                           constraint=f"{float(r['constraint']):.1e}", seconds=float(r["seconds"]), kc=r["kc"], node="",
                           ks=r["ks"], grade=r["grade"])


def table(raw):
    solves = {}
    for p in [*gundlach(raw), *rt(raw)]:
        solves.setdefault((p["D"], p["form"]), {})[p["top"], p["M"], p["kf"]] = p
    rows, grid, fine, cut = [], {}, {}, {}
    for key in sorted(solves, key=lambda k: (-k[0], k[1])):
        by = [solves[key][k] for k in sorted(solves[key])]
        best = dict(by[-1])
        if best["kc"] is None:
            raise SystemExit(f"D {mp.nstr(key[0], 17)}: the state of the M {best['M']} kf {best['kf']} solve is missing")
        low = [p for p in by if p["M"] < 48]
        best["walk"] = best["Delta"] if best["form"] == "RT" else low[-1]["Delta"] if low else None
        best["error"] = f"{float(abs(best['Delta'] - by[-2]['Delta'])):.1e}" if best["form"] == "RT" and len(by) > 1 else ""
        rows.append(best)
        on = {p["M"]: p["Delta"] for p in by if p["top"] == 23}
        if best["form"] == "Gundlach" and 48 in on:
            if low:
                grid[key[0]] = abs(on[48] - low[-1]["Delta"])
            if 64 in on:
                fine[key[0]] = abs(on[64] - on[48])
            if best["top"] > 23:
                cut[key[0]] = abs(best["Delta"] - on[48])
    for p in rows:
        if p["form"] == "Gundlach":
            def near(terms):
                return terms[min(terms, key=lambda D: abs(1 / (D - 2) - 1 / (p["D"] - 2)))] if terms else None
            g, c = near(grid), near(cut)
            if p["D"] in cut:
                p["error"] = f"{float(cut[p['D']] + fine.get(p['D'], 0)):.1e}"
            else:
                p["error"] = "" if g is None or c is None else f"{float(g + c):.1e}"
    return rows


def alone(path):
    """(D, M, kf, Delta) of a state without a record"""
    import numpy as np
    with np.load(path) as d:
        m = json.loads(str(d["meta"]))
        return mp.mpf(m.get("D_str") or m["D"]), int(m["M"]), int(m["kfreeze"]), mp.fsum(float(d[k][-1]) for k in d.files if k != "meta")


def largest(raw, rows, also=()):
    """Each row's error for --error=largest: the larger of two changes of Delta, each at the row's D where it was measured there and
    at the nearest D in 1/(D-2) otherwise: between the numbers of free harmonics solved on the row's grid, and between that grid
    and the next finer one, or for the finest grid from the next coarser one at its D. A row with neither check has none."""
    solved = {}
    for path, rec, meta in states(raw):
        if meta is not None:
            solved.setdefault(mp.mpf(rec["D"]), {})[int(rec["M"]), int(rec["kf"])] = mp.mpf(rec["Delta"])
    for D, M, kf, Delta in map(alone, also):                        # another solver's states: they check rows and make none
        solved.setdefault(D, {})[M, kf] = Delta
    freed, finer = {}, {}                                           # (M, D): the change of Delta
    for D, by in solved.items():
        for M in {m for m, _ in by}:
            values = [v for (m, _), v in by.items() if m == M]
            if len(values) > 1:
                freed[M, D] = max(values) - min(values)
        on = {M: by[M, max(k for m, k in by if m == M)] for M in {m for m, _ in by}}
        for a, b in zip(sorted(on), sorted(on)[1:]):
            finer[a, D] = abs(on[b] - on[a])
    for p in rows:
        by, D, M, kf = solved[p["D"]], p["D"], p["M"], p["kf"]

        def near(terms):
            at = [d for m, d in terms if m == M]
            return terms[M, min(at, key=lambda d: abs(1 / (d - 2) - 1 / (D - 2)))] if at else None
        terms, below = [near(freed), near(finer)], [m for m, _ in by if m < M]
        if terms[1] is None and below:
            terms[1] = abs(by[M, kf] - by[max(below), max(k for m, k in by if m == max(below))])
        terms = [t for t in terms if t is not None]
        p["error"] = f"{float(max(terms)):.1e}" if terms else ""


def cells(p, solution="4", cols=len(COLS)):
    seconds = "" if p["seconds"] is None else f"{p['seconds']:.0f}"
    return [solution, mp.nstr(p["D"], 17), mp.nstr(p["Delta"], 20), p["form"], str(p["M"]), p["error"], p["constraint"], seconds,
            str(p["kf"]), str(p["kc"]), str(p["node"]), str(p["ks"]), p.get("grade") or ("start" if p["M"] < 48 else "value")][:cols]


def out_of_line(rows, bar, line="walk"):
    """Rows farther than bar from the polynomial in 1/(D-2) through up to three rows on each side. line: the value tested, "walk"
    (one grid) or "Delta" (the row's own)."""
    bad = []
    for form in ("Gundlach", "RT"):
        r = sorted((p for p in rows if p["form"] == form and p[line] is not None), key=lambda p: p["D"])
        for i in range(1, len(r) - 1):
            near = r[max(i - 3, 0):i] + r[i + 1:i + 4]
            x = [1 / (p["D"] - 2) for p in near]
            at = 1 / (r[i]["D"] - 2)
            fit = mp.fsum(p[line] * mp.fprod((at - x[k]) / (x[j] - x[k]) for k in range(len(x)) if k != j)
                          for j, p in enumerate(near))
            if len(near) >= 4 and abs(fit - r[i][line]) > bar:
                bad.append((form, mp.nstr(r[i]["D"], 17), float(r[i][line] - fit)))
    return bad


def forms_differ(rows, bar):
    other = {p["D"]: p["Delta"] for p in rows if p["form"] == "RT" and p["grade"] == "value"}
    return [(mp.nstr(p["D"], 17), float(p["Delta"] - other[p["D"]])) for p in rows
            if p["form"] == "Gundlach" and p["D"] in other and abs(p["Delta"] - other[p["D"]]) > bar]


def ham(raw, threads, swap=False):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from form_s import ham_check
    from octo_corrector import load_o
    for path, rec, meta in states(raw):
        out = path[:-4] + ".ham.json"
        if meta is None or (os.path.exists(out) and not swap) or int(rec["M"]) < 48:
            continue
        z8, meta = load_o(path)
        hc = ham_check(z8, meta, threads=threads, swap=swap)
        worst = max(max(r.values()) for r in hc.values())
        if swap:
            print(f"{os.path.basename(path)}: largest residual {worst:.1e}, {'FAIL' if worst > 1e-6 else 'PASS'}", flush=True)
            if worst > 1e-6:
                return 1
            continue
        with open(out, "w") as f:
            json.dump(dict(blocks={str(b): r for b, r in hc.items()}, worst=worst), f)
        print(f"{os.path.basename(path)}: {out}", flush=True)
    return 0


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    mp.dps = 40
    cmd, raw = pos
    if cmd == "ham":
        return ham(raw, int(opt.get("threads", 2)), opt.get("mutate") == "swap")
    rows = table(raw)
    solution, cols, line = opt.get("solution", "4"), int(opt.get("cols", len(COLS))), opt.get("line", "walk")
    if opt.get("error") == "largest":
        largest(raw, rows, [p for p in opt.get("also", "").split(",") if p])
    if opt.get("drop"):
        gone = {mp.mpf(d) for d in opt["drop"].split(",")}
        rows = [p for p in rows if p["D"] not in gone]
    if opt.get("misses"):
        with open(opt["misses"]) as f:
            miss = {mp.mpf(r["D"]): abs(float(r["miss"])) for r in csv.DictReader(f)}
        for p in rows:
            if miss.get(p["D"], 0) > float(p["error"] or 0):
                p["error"] = f"{miss[p['D']]:.1e}"
    if not rows:
        raise SystemExit(f"{raw}: no solved points")
    if opt.get("mutate") == "bump":
        mid = sorted((p for p in rows if p["form"] == rows[0]["form"]), key=lambda p: p["D"])
        mid[len(mid) // 2]["Delta"] += mp.mpf(opt.get("bump", "1e-6"))
        if mid[len(mid) // 2]["walk"] is not None:
            mid[len(mid) // 2]["walk"] += mp.mpf(opt.get("bump", "1e-6"))
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerows([COLS[:cols], *(cells(p, solution, cols) for p in rows)])
    fail = 0
    for form, D, miss in out_of_line(rows, mp.mpf(opt.get("bar", "1e-7")), line):
        print(f"out of line: {form} D {D} is {miss:+.1e} from its neighbours")
        fail = 1
    for D, diff in forms_differ(rows, mp.mpf(opt.get("overlap", "1e-9"))):
        print(f"forms differ at D {D} by {diff:+.1e}")
        fail = 1
    if "csv" in opt and not fail:
        with open(opt["csv"], "w") as f:
            f.write(buf.getvalue())
    if "check" in opt:
        with open(opt["check"]) as f:
            want = f.read()
        if want != buf.getvalue():
            print(f"{opt['check']} differs from the rows rebuilt from {raw}")
            fail = 1
    print(f"{len(rows)} rows, {'FAIL' if fail else 'PASS'}")
    return fail


if __name__ == "__main__":
    sys.exit(main())
