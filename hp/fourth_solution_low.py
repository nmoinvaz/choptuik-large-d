#!/usr/bin/env python3
"""Delta of the fourth echoing solution below D 46 (#1326), from the states in the raw-data folder I1326-fourth-macm3.

    python3 fourth_solution_low.py ham RAW/I1326-fourth-macm3 [--threads=2] [--mutate=swap]
    python3 fourth_solution_low.py table RAW/I1326-fourth-macm3 --csv=data/fourth_solution_low.csv
    python3 fourth_solution_low.py table RAW/I1326-fourth-macm3 --check=data/fourth_solution_low.csv [--mutate=bump|jump|tail|series|tied]

`ham` needs the hp build (hpkernel); it writes <state>.ham.json beside each form-S state on 48 points or more: form A's
segment residual in double-double with a slaved, and, as "series", horizon_ks_check.py's test of both series (kc and
kc + 90 terms at the center, ks and ks + 150 at the horizon). `table` needs mpmath only.
Its control --mutate=swap swaps two terms in a's slaving, writes nothing and must fail (exit 1, some residual above
1e-6).

A solve on another D's quotients (<state>_lag) is not a row. From D 30 down the grid rows miss the series solver, which has every harmonic free (data/points_series_s4low.csv, made by
solver/inner_conv/series_low.py table on branch wip/i1326-s4-low; --series=PATH for another file). Their grid holds p1's
harmonics above the free ones by a law taken from another state. Such a row's error is |its Delta - the series Delta| at
its D, in place of the terms below, and its grade is "tied tail"; one with no series value fails the run.
--mutate=tied adds 1e-6 to the series values and must fail with --check.

A state on 48 points or more without a passing "series"
entry is an error: a series that has not converged gives a wrong Delta at a residual that looks solved.

Raw layout: s/<run>/<state>.npz with <state>.npz.jsonl (ladder_reduce.py's or sixth_grid.py's state and record; the record alone for a solve
that only gives an error) and the run's walk.jsonl (fourth_low_walk.py's, for the seconds), and rt/<walk>/walk.csv
(rtshoot's) for RT. A run whose name starts top<N> holds p1 up to harmonic N (ladder_reduce.py --top=N), any other run up to 23. The
table has one row per D and form, the solve with the highest harmonic of p1, then the most t points M, then the most free
harmonics kf. A D solved in Gundlach's form on more than one M from 48 up has a row for each. kc is the length of the series from the center, node the first matching point, last the last one, ks the length of the
horizon series.

last_free is |p1's harmonic kf| over |its first| and fall |harmonic kf| over |harmonic kf - 2|, for Gundlach's form: how
the last free harmonic falls.

A D solved on 48 points with its last node below 0.75 and again at 0.75 or more, on the same harmonics, has one 48-point
row. The first solve stays if the two differ by less than its stated error, which is |Delta on 64 - its Delta| at the
highest D, not above its own, where both were solved; otherwise the second replaces it.

error is a change under refinement, not a bound. In the terms below a step is taken at the highest D, not above the
row's, where it was measured: it serves the D above because tail grows down D, which `table` checks. For Gundlach's form:
- on 64 points or more: |Delta on 80 points - Delta on 64|, and without one |Delta on 64 - Delta on 48 with the last
  node at 0.75 or more|, else empty;
- on 48 points, last node at 0.75 or more: |Delta on 64 - its Delta|, empty below every D solved on both;
- on 48 points, last node below 0.75: |its Delta - Delta with the last node at 0.75 or more|, and without one
  |Delta on 64 - its Delta|;
- below those D, solved to harmonic 33: the cut term |Delta held to harmonic 33 - Delta held to 23| (48 points) there.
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
--mutate=tail multiplies the highest D's tail on 48 points (last node below 0.75) by 1e6, and --mutate=series marks the
first checked state's series as not converged. Each must fail.
"""
import csv
import glob
import io
import json
import os
import re
import subprocess
import sys

from mpmath import mp

COLS = ["solution", "D", "Delta", "form", "M", "error", "constraint", "seconds", "kf", "kc", "node", "ks", "grade", "tail", "last", "last_free", "fall"]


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


def ratio(rec, under):
    """the record's last free harmonic of p1, kf, over harmonic under"""
    h, kf = rec.get("h", {}), str(int(rec["kf"]))
    return h[kf] / h[str(under)] if kf in h and str(under) in h else None


def gundlach(raw, bad_series):
    for path, rec, meta in states(raw):
        walk, seconds = os.path.join(os.path.dirname(path), "walk.jsonl"), None
        if os.path.exists(walk):
            for r in lines(walk):
                if r["passed"] and mp.mpf(r["D"]) == mp.mpf(rec["D"]) and (r["M"], int(str(r["kf"]).split(",")[-1])) == (rec["M"], rec["kf"]):
                    seconds = r["seconds"]
        ham, constraint = path[:-4] + ".ham.json", ""
        checked = {}
        if os.path.exists(ham):
            with open(ham) as f:
                checked = json.load(f)
            constraint = f"{checked['worst']:.1e}"
        if int(rec["M"]) >= 48 and not checked.get("series", {}).get("ok"):
            bad_series.append(os.path.relpath(path, raw))
        run = os.path.basename(os.path.dirname(path))
        yield dict(D=mp.mpf(rec["D"]), form="Gundlach", M=int(rec["M"]), kf=int(rec["kf"]), Delta=mp.mpf(rec["Delta"]),
                   top=int(re.match(r"top(\d+)", run)[1]) if run.startswith("top") else 23,
                   last=None if meta is None else meta["nodes"][-1],
                   constraint=constraint, seconds=seconds, kc=None if meta is None else int(meta["kc"]),
                   tail=None if meta is None else tail(path), last_free=ratio(rec, 1), fall=ratio(rec, int(rec["kf"]) - 2),
                   node=None if meta is None else meta["nodes"][0], ks=int(rec["ks"]))


def rt(raw):
    for path in sorted(glob.glob(os.path.join(raw, "rt", "*", "walk.csv"))):
        with open(path) as f:
            for r in csv.DictReader(f):
                M = int(r["M"])
                yield dict(D=mp.mpf(r["D"]), form="RT", M=M, kf=M, top=0, Delta=mp.mpf(r["Delta"]),
                           constraint=f"{float(r['constraint']):.1e}", seconds=float(r["seconds"]), kc=r["kc"], node="", last="", tail=None,
                           ks=r["ks"], grade=r["grade"])


def late(p):
    """whether the last node is at 0.75 or more, where 48 points hold the value to 3e-12 at D 30"""
    return p["last"] is not None and p["last"] >= 0.75


def below(terms, D):
    """the term at the highest D not above this one, or None"""
    at = [d for d in terms if d <= D]
    return terms[max(at)] if at else None


def series_values(path, shift=0):
    with open(path) as f:
        return {mp.mpf(r["D"]): mp.mpf(r["Delta"]) + shift for r in csv.DictReader(f) if r["solution"] == "4"}


def tie(rows, series):
    """the grid rows from D 30 down: error is the miss against the series solver; returns those it has no value for"""
    missing = []
    for p in rows:
        if p["form"] != "Gundlach" or p["D"] > 30:
            continue
        p["grade"] = "tied tail"
        if p["D"] in series:
            p["error"] = f"{float(abs(p['Delta'] - series[p['D']])):.1e}"
        else:
            p["error"] = ""
            missing.append(mp.nstr(p["D"], 17))
    return missing


def table(raw, bad_series):
    solves = {}
    for p in [*gundlach(raw, bad_series), *rt(raw)]:
        solves.setdefault((p["D"], p["form"]), {})[p["top"], p["M"], p["kf"], p.get("last") or 0] = p
    grid, fine, gap, off, cut, finer, pair = {}, {}, {}, {}, {}, {}, {}
    for key, found in solves.items():
        if key[1] != "Gundlach":
            continue
        by, D = [found[k] for k in sorted(found)], key[0]
        high = {p["M"]: p for p in by if p["M"] >= 64}
        a, b = ([p for p in by if p["M"] == 48 and late(p) == side] for side in (False, True))
        a, b = a[-1] if a else None, b[-1] if b else None
        pair[D] = a, b
        if a and b:
            off[D] = abs(a["Delta"] - b["Delta"])
        if 64 in high and b:
            fine[D] = abs(high[64]["Delta"] - b["Delta"])
        if 64 in high and a:
            gap[D] = abs(high[64]["Delta"] - a["Delta"])
        if 64 in high and 80 in high:
            finer[D] = abs(high[80]["Delta"] - high[64]["Delta"])
        on = {p["M"]: p["Delta"] for p in by if p["top"] == 23 and not (p["M"] == 48 and late(p))}
        if 48 in on:
            if any(p["M"] < 48 for p in by):
                grid[D] = abs(on[48] - [p for p in by if p["M"] < 48][-1]["Delta"])
            if a and a["top"] > 23:
                cut[D] = abs(a["Delta"] - on[48])
    rows = []
    for key in sorted(solves, key=lambda k: (-k[0], k[1])):
        by, D = [solves[key][k] for k in sorted(solves[key])], key[0]
        best = dict(by[-1])
        low = [p for p in by if p["M"] < 48]
        high = {p["M"]: p for p in by if p["M"] >= 48}
        if best["form"] == "Gundlach":
            a, b = pair[D]
            stated = below(gap, D)
            keep = a and b and stated is not None and float(f"{float(off[D]):.1e}") < float(f"{float(stated):.1e}")
            if a or b:
                high[48] = a if a and (not b or keep) else b
        own = [dict(high[M]) for M in sorted(high)] if best["form"] == "Gundlach" and high else [best]
        for p in own:
            if p["kc"] is None:
                raise SystemExit(f"D {mp.nstr(D, 17)}: the state of the M {p['M']} kf {p['kf']} solve is missing")
            p["walk"] = p["Delta"] if p["form"] == "RT" else None
            p["best"] = None
            p["error"] = f"{float(abs(p['Delta'] - by[-2]['Delta'])):.1e}" if p["form"] == "RT" and len(by) > 1 else ""
        if best["form"] == "Gundlach":
            own[-1]["walk"] = low[-1]["Delta"] if low else None
            own[-1]["best"] = own[-1]["Delta"] if high else None
        rows.extend(own)
    for p in rows:
        if p["form"] != "Gundlach":
            continue
        D = p["D"]

        def near(terms):
            return terms[min(terms, key=lambda d: abs(1 / (d - 2) - 1 / (D - 2)))] if terms else None

        if p["M"] >= 64:
            step = below(finer, D)
            step = below(fine, D) if step is None else step
        elif p["M"] == 48 and late(p):
            step = below(fine, D)
        elif p["M"] == 48:
            step = below(off, D)
            step = below(gap, D) if step is None else step
        else:
            step = None
        g, c = near(grid), near(cut)
        if step is not None:
            p["error"] = f"{float(step):.1e}"
        elif p["M"] == 48 and late(p):
            p["error"] = ""                                             # below every D solved on 64 points
        elif p["M"] < 64 and D in cut:
            p["error"] = f"{float(cut[D]):.1e}"
        else:
            p["error"] = "" if p["M"] >= 64 or g is None or c is None else f"{float(g + c):.1e}"
    return rows


def cells(p):
    seconds = "" if p["seconds"] is None else f"{p['seconds']:.0f}"
    return ["4", mp.nstr(p["D"], 17), mp.nstr(p["Delta"], 20), p["form"], str(p["M"]), p["error"], p["constraint"], seconds,
            str(p["kf"]), str(p["kc"]), str(p["node"]), str(p["ks"]), p.get("grade") or ("start" if p["M"] < 48 else "value"),
            "" if p["tail"] is None else f"{p['tail']:.1e}", str(p["last"]),
            *("" if p.get(k) is None else f"{p[k]:.3g}" for k in ("last_free", "fall"))]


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
    """(M, D, tail) of each row whose tail is below that of the next row above it on the same grid and side of last node 0.75"""
    out = []
    for M, side in ((48, False), (48, True), (64, True)):
        r = sorted((p for p in rows if p["form"] == "Gundlach" and p["M"] == M and late(p) == side and p["tail"] is not None),
                   key=lambda p: -p["D"])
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
        if meta is None or int(rec["M"]) < 48:
            continue
        found = {}
        if os.path.exists(out) and not swap:
            with open(out) as f:
                found = json.load(f)
            if "series" in found:
                continue
        z8, meta = load_o(path)
        hc = ham_check(z8, meta, threads=threads, swap=swap)
        worst = max(max(r.values()) for r in hc.values())
        if swap:
            print(f"{os.path.basename(path)}: largest residual {worst:.1e}, {'FAIL' if worst > 1e-6 else 'PASS'}", flush=True)
            if worst > 1e-6:
                return 1
            continue
        kc, ks = int(meta["kc"]), int(rec["ks"])
        check = subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "horizon_ks_check.py"),
                                path, f"--kc={kc}", f"--kc2={kc + 90}", f"--ks={ks},{ks + 150}", f"--threads={threads}"],
                               capture_output=True, text=True)
        answer = [x for x in check.stdout.split("\n") if x.startswith("{")]
        if not answer:
            raise SystemExit(f"{path}: horizon_ks_check.py gave no result\n{check.stderr}")
        with open(out, "w") as f:
            json.dump(dict(blocks={str(b): r for b, r in hc.items()}, worst=worst, series=json.loads(answer[-1])), f)
        print(f"{os.path.basename(path)}: {out}", flush=True)
    return 0


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    mp.dps = 40
    cmd, raw = pos
    if cmd == "ham":
        return ham(raw, int(opt.get("threads", 2)), opt.get("mutate") == "swap")
    bad_series = []
    rows = table(raw, bad_series)
    if opt.get("mutate") == "series":
        bad_series.append("(--mutate=series)")
    if not rows:
        raise SystemExit(f"{raw}: no solved points")
    here = os.path.dirname(os.path.abspath(__file__))
    series = series_values(opt.get("series", os.path.join(here, "data", "points_series_s4low.csv")),
                           mp.mpf("1e-6") if opt.get("mutate") == "tied" else 0)
    untied = tie(rows, series)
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
        max((p for p in rows if p["form"] == "Gundlach" and p["M"] == 48 and not late(p)), key=lambda p: p["D"])["tail"] *= 1e6
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerows([COLS, *map(cells, rows)])
    fail = 0
    for D in untied:
        print(f"no series value at D {D} for its grid row")
        fail = 1
    for path in bad_series:
        print(f"no passing series check for {path}: run `ham`, or keep this state out of s/")
        fail = 1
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
