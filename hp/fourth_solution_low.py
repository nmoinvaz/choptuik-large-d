#!/usr/bin/env python3
"""Delta of the fourth echoing solution below D 46 (#1326), from the states in the raw-data folder I1326-fourth-macm3.

    python3 fourth_solution_low.py ham RAW/I1326-fourth-macm3 [--threads=2] [--mutate=swap]
    python3 fourth_solution_low.py table RAW/I1326-fourth-macm3 --csv=data/fourth_solution_low.csv
    python3 fourth_solution_low.py table RAW/I1326-fourth-macm3 --check=data/fourth_solution_low.csv [--mutate=bump|jump|tail]

`ham` needs the hp build (hpkernel); it writes <state>.ham.json beside each form-S state on 48 points or more: form A's
segment residual in double-double with a slaved. `table` needs mpmath only.
Its control --mutate=swap swaps two terms in a's slaving, writes nothing and must fail (exit 1, some residual above
1e-6).

A solve on another D's quotients (<state>_lag) is not a row.

Raw layout: s/<run>/<state>.npz with <state>.npz.jsonl (ladder_reduce.py's state and record; the record alone for a solve
that only gives an error) and the run's walk.jsonl (fourth_low_walk.py's, for the seconds), and rt/<walk>/walk.csv
(rtshoot's) for RT. A run named top<N> holds p1 up to harmonic N (ladder_reduce.py --top=N), any other run up to 23. The
table has one row per D and form, the solve with the highest harmonic of p1, then the most t points M, then the most free
harmonics kf. A D solved in Gundlach's form on more than one M from 48 up has a row for each. kc is the length of the series from the center, node the first matching point, ks the length of the
horizon series.

error is a change under refinement, not a bound. For Gundlach's form:
- on 64 points or more: |Delta on 80 points - Delta on 64| at the highest D, not above the row's, where 80 were solved;
  without one, |Delta on 64 - Delta on 48| where both were solved at the row's D, else empty. One D's step serves the D
  above it because tail grows down D, which `table` checks on 64 points.
- on 48 points: |Delta on 64 - Delta on 48| at the highest D, not above the row's, where both were solved; it serves
  the D above it for the same reason.
- below that D, solved to harmonic 33: the cut term |Delta held to harmonic 33 - Delta held to 23| (48 points) there.
- elsewhere: the grid term |Delta on 48 points - Delta on 32| plus the cut term, each at the nearest D in 1/(D-2)
  where it was measured. That grid term overstates the error of a row solved on 48 points.
For RT, error is |Delta - Delta of the next smaller M at the same D|.

constraint is ham.json's largest value (Gundlach) or walk.csv's constraint (RT). seconds is the walk's time for that
point (Gundlach) or walk.csv's (RT), empty for a state made outside a walk. grade is "start" for Gundlach's form on 32
points, which serves as a starting state only, "follows its seed" for an RT row whose left-out directions keep the
seed's Delta (walk.csv's column grade), which checks the equations and is no second value, and "value" otherwise. tail,
for Gundlach's form, is the largest harmonic of c0 and of the nodes' p, m and c from 3M/4 up over the largest of that
field: the grid's resolution. p1's harmonics above the free ones are held by a law, so they say nothing about it.

`table` exits 1:
- when a D's value is farther than --bar (1e-7) from the polynomial in 1/(D-2) through its neighbours' (the ends are
  not checked). Gundlach's form on 32 points is one such set, so that one grid is compared. Its values on 48 points or
  more, the largest M at each D, are another. That set is sparse, so its bar is --sparse (1e-5): interpolation alone
  misses by 2e-6 there, and it catches only a jump;
- when the two forms differ by more than --overlap (1e-9) at a shared D whose RT row is a value;
- when tail falls with D on 48 points or on 64;
- with --check, when the rebuilt rows differ from the file.
--mutate=bump adds 1e-6 to the middle row, --mutate=jump adds 1e-4 to the second lowest value of the sparse set, and
--mutate=tail multiplies the highest D's tail on 48 points by 1e6. Each must fail.
"""
import csv
import glob
import io
import json
import os
import sys

from mpmath import mp

COLS = ["solution", "D", "Delta", "form", "M", "error", "constraint", "seconds", "kf", "kc", "node", "ks", "grade", "tail"]


def lines(path):
    with open(path) as f:
        return [json.loads(x) for x in f if x.strip()]


def meta_of(path):
    import numpy as np
    with np.load(path) as d:
        return json.loads(str(d["meta"]))


def tail(path):
    """the largest harmonic from 3M/4 up over the largest, of c0 and the nodes' p, m, c, each in the parity of its field"""
    import numpy as np
    with np.load(path) as d:
        meta = json.loads(str(d["meta"]))
        z = sum(np.asarray(d[k]) for k in ("z3", "z2", "zl", "zh") if k in d)
    M, K = int(meta["M"]), len(meta["nodes"])
    th = np.pi * np.arange(M) / M

    def one(v):
        out = []
        for first in (0, 1):        # the field's parity is the one whose tail is small
            size = {n: abs(complex(v @ np.cos(n * th), v @ np.sin(n * th))) for n in range(first, M, 2)}
            out.append(max(s for n, s in size.items() if n >= 3 * M / 4) / max(size.values()))
        return min(out)

    fields = [z[M:2 * M]] + [z[2 * M + M * i:2 * M + M * (i + 1)] for i in range(3 * K)]
    return max(map(one, fields))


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
        walk, seconds = os.path.join(os.path.dirname(path), "walk.jsonl"), None
        if os.path.exists(walk):
            for r in lines(walk):
                if r["passed"] and mp.mpf(r["D"]) == mp.mpf(rec["D"]) and (r["M"], int(str(r["kf"]).split(",")[-1])) == (rec["M"], rec["kf"]):
                    seconds = r["seconds"]
        ham, constraint = path[:-4] + ".ham.json", ""
        if os.path.exists(ham):
            with open(ham) as f:
                constraint = f"{json.load(f)['worst']:.1e}"
        run = os.path.basename(os.path.dirname(path))
        yield dict(D=mp.mpf(rec["D"]), form="Gundlach", M=int(rec["M"]), kf=int(rec["kf"]), Delta=mp.mpf(rec["Delta"]),
                   top=int(run[3:]) if run.startswith("top") else 23,
                   constraint=constraint, seconds=seconds, kc=None if meta is None else int(meta["kc"]),
                   tail=None if meta is None else tail(path),
                   node=None if meta is None else meta["nodes"][0], ks=int(rec["ks"]))


def rt(raw):
    for path in sorted(glob.glob(os.path.join(raw, "rt", "*", "walk.csv"))):
        with open(path) as f:
            for r in csv.DictReader(f):
                M = int(r["M"])
                yield dict(D=mp.mpf(r["D"]), form="RT", M=M, kf=M, top=0, Delta=mp.mpf(r["Delta"]),
                           constraint=f"{float(r['constraint']):.1e}", seconds=float(r["seconds"]), kc=r["kc"], node="", tail=None,
                           ks=r["ks"], grade=r["grade"])


def table(raw):
    solves = {}
    for p in [*gundlach(raw), *rt(raw)]:
        solves.setdefault((p["D"], p["form"]), {})[p["top"], p["M"], p["kf"]] = p
    rows, grid, fine, cut, finer = [], {}, {}, {}, {}
    for key in sorted(solves, key=lambda k: (-k[0], k[1])):
        by = [solves[key][k] for k in sorted(solves[key])]
        best = dict(by[-1])
        low = [p for p in by if p["M"] < 48]
        high = {p["M"]: p for p in by if p["M"] >= 48}
        own = [dict(high[M]) for M in sorted(high)] if best["form"] == "Gundlach" and high else [best]
        for p in own:
            if p["kc"] is None:
                raise SystemExit(f"D {mp.nstr(key[0], 17)}: the state of the M {p['M']} kf {p['kf']} solve is missing")
            p["walk"] = p["Delta"] if p["form"] == "RT" else None
            p["best"] = None
            p["error"] = f"{float(abs(p['Delta'] - by[-2]['Delta'])):.1e}" if p["form"] == "RT" and len(by) > 1 else ""
        if best["form"] == "Gundlach":
            own[-1]["walk"] = low[-1]["Delta"] if low else None
            own[-1]["best"] = own[-1]["Delta"] if high else None
        rows.extend(own)
        on = {p["M"]: p["Delta"] for p in by if p["top"] == 23}
        if best["form"] == "Gundlach" and 48 in on:
            if low:
                grid[key[0]] = abs(on[48] - low[-1]["Delta"])
            if any(p["top"] > 23 and p["M"] == 48 for p in by):
                cut[key[0]] = abs(next(p["Delta"] for p in reversed(by) if p["top"] > 23 and p["M"] == 48) - on[48])
        if 48 in high and 64 in high:
            fine[key[0]] = abs(high[64]["Delta"] - high[48]["Delta"])
        if 64 in high and 80 in high:
            finer[key[0]] = abs(high[80]["Delta"] - high[64]["Delta"])
    for p in rows:
        if p["form"] == "Gundlach":
            def near(terms):
                return terms[min(terms, key=lambda D: abs(1 / (D - 2) - 1 / (p["D"] - 2)))] if terms else None
            g, c = near(grid), near(cut)
            below = [D for D in finer if D <= p["D"]]
            if p["M"] >= 64:
                step = finer[max(below)] if below else fine.get(p["D"])
                p["error"] = "" if step is None else f"{float(step):.1e}"
            elif p["M"] == 48 and any(D <= p["D"] for D in fine):
                p["error"] = f"{float(fine[max(D for D in fine if D <= p['D'])]):.1e}"
            elif p["D"] in cut:
                p["error"] = f"{float(cut[p['D']]):.1e}"
            else:
                p["error"] = "" if g is None or c is None else f"{float(g + c):.1e}"
    return rows


def cells(p):
    seconds = "" if p["seconds"] is None else f"{p['seconds']:.0f}"
    return ["4", mp.nstr(p["D"], 17), mp.nstr(p["Delta"], 20), p["form"], str(p["M"]), p["error"], p["constraint"], seconds,
            str(p["kf"]), str(p["kc"]), str(p["node"]), str(p["ks"]), p.get("grade") or ("start" if p["M"] < 48 else "value"),
            "" if p["tail"] is None else f"{p['tail']:.1e}"]


def out_of_line(rows, bar, sparse):
    """Rows farther than bar from the polynomial in 1/(D-2) through up to three rows on each side."""
    bad = []
    for form, value, limit in (("Gundlach", "walk", bar), ("Gundlach", "best", sparse), ("RT", "walk", bar)):
        r = sorted((p for p in rows if p["form"] == form and p[value] is not None), key=lambda p: p["D"])
        for i in range(1, len(r) - 1):
            near = r[max(i - 3, 0):i] + r[i + 1:i + 4]
            x = [1 / (p["D"] - 2) for p in near]
            at = 1 / (r[i]["D"] - 2)
            fit = mp.fsum(p[value] * mp.fprod((at - x[k]) / (x[j] - x[k]) for k in range(len(x)) if k != j)
                          for j, p in enumerate(near))
            if len(near) >= 4 and abs(fit - r[i][value]) > limit:
                bad.append((form, mp.nstr(r[i]["D"], 17), float(r[i][value] - fit)))
    return bad


def tail_falls(rows):
    """(M, D, tail) of each row on 48 or 64 points whose tail is below that of the next row above it on the same grid"""
    out = []
    for M in (48, 64):
        r = sorted((p for p in rows if p["form"] == "Gundlach" and p["M"] == M and p["tail"] is not None), key=lambda p: -p["D"])
        out += [(M, mp.nstr(q["D"], 17), q["tail"]) for p, q in zip(r, r[1:]) if q["tail"] < p["tail"]]
    return out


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
    if not rows:
        raise SystemExit(f"{raw}: no solved points")
    if opt.get("mutate") == "bump":
        mid = sorted((p for p in rows if p["form"] == rows[0]["form"]), key=lambda p: p["D"])
        mid[len(mid) // 2]["Delta"] += mp.mpf("1e-6")
        for value in ("walk", "best"):
            if mid[len(mid) // 2][value] is not None:
                mid[len(mid) // 2][value] += mp.mpf("1e-6")
    if opt.get("mutate") == "jump":
        low = sorted((p for p in rows if p["form"] == "Gundlach" and p["best"] is not None), key=lambda p: p["D"])[1]
        low["best"] += mp.mpf("1e-4")
        low["Delta"] += mp.mpf("1e-4")
    if opt.get("mutate") == "tail":
        max((p for p in rows if p["form"] == "Gundlach" and p["M"] == 48), key=lambda p: p["D"])["tail"] *= 1e6
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerows([COLS, *map(cells, rows)])
    fail = 0
    for form, D, miss in out_of_line(rows, mp.mpf(opt.get("bar", "1e-7")), mp.mpf(opt.get("sparse", "1e-5"))):
        print(f"out of line: {form} D {D} is {miss:+.1e} from its neighbours")
        fail = 1
    for M, D, value in tail_falls(rows):
        print(f"tail falls at D {D} on {M} points ({value:.1e}): one D's step does not serve those above")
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
