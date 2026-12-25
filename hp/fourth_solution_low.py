#!/usr/bin/env python3
"""Delta of the fourth echoing solution below D 46 (#1326), from the solve logs in the raw-data folder I1326-fourth-macm3.

    python3 fourth_solution_low.py ham RAW/I1326-fourth-macm3 [--threads=2]
    python3 fourth_solution_low.py table RAW/I1326-fourth-macm3 --csv=data/fourth_solution_low.csv
    python3 fourth_solution_low.py table RAW/I1326-fourth-macm3 --check=data/fourth_solution_low.csv [--mutate=bump]

`ham` needs the hp build (hpkernel); it writes ham.json beside each form-S state: form A's segment residual in
double-double with a slaved. `table` needs mpmath only.

Raw layout: s/<point>/{jump.log, jump_s.jsonl, jump_s_D*.npz, ham.json} for form S (Gundlach), one folder per solve, and
rt/<walk>/walk.csv (rtshoot's) for RT. The table has one row per D and form, the solve with the most t points M and then
the most free harmonics. error is |Delta - Delta of the next smaller (M, harmonics) solve at the same D|: a truncation
change, not a bound, and empty where there is only one solve. constraint is ham.json's largest value (Gundlach) or
walk.csv's constraint (RT). seconds sums the Newton steps (Gundlach) or is walk.csv's (RT).

`table` exits 1 when a row is farther than --bar (1e-7) from the polynomial in 1/(D-2) through its nearest rows (end rows
are not checked), when the two forms differ by more than --overlap (1e-9) at a shared D, or, with --check, when the
rebuilt rows differ from the file. --mutate=bump adds 1e-6 to the middle row and must fail.
"""
import csv
import glob
import io
import json
import os
import sys

from mpmath import mp

COLS = ["solution", "D", "Delta", "form", "M", "error", "constraint", "seconds"]


def lines(path):
    with open(path) as f:
        return [json.loads(x) for x in f if x.strip()]


def state_path(folder):
    found = glob.glob(os.path.join(folder, "jump_s_D*.npz"))
    return found[0] if len(found) == 1 else None


def meta_of(path):
    import numpy as np
    with np.load(path) as d:
        return json.loads(str(d["meta"]))


def gundlach(raw):
    for folder in sorted(glob.glob(os.path.join(raw, "s", "*"))):
        path = state_path(folder)
        if path is None:
            continue
        meta = meta_of(path)
        if not meta.get("solved"):
            continue
        steps = [r for r in lines(os.path.join(folder, "jump_s.jsonl")) if "it" in r]
        ham = os.path.join(folder, "ham.json")
        constraint = ""
        if os.path.exists(ham):
            with open(ham) as f:
                constraint = f"{json.load(f)['worst']:.1e}"
        D = mp.mpf(meta.get("D_str") or repr(meta["D"]))
        yield dict(D=D, form="Gundlach", M=int(meta["M"]), kf=int(meta["kfreeze"]), Delta=mp.mpf(steps[-1]["Delta"]),
                   constraint=constraint, seconds=sum(r["s"] for r in steps))


def rt(raw):
    for path in sorted(glob.glob(os.path.join(raw, "rt", "*", "walk.csv"))):
        with open(path) as f:
            for r in csv.DictReader(f):
                M = int(r["M"])
                yield dict(D=mp.mpf(r["D"]), form="RT", M=M, kf=M, Delta=mp.mpf(r["Delta"]),
                           constraint=f"{float(r['constraint']):.1e}", seconds=float(r["seconds"]))


def table(raw):
    solves = {}
    for p in [*gundlach(raw), *rt(raw)]:
        solves.setdefault((p["D"], p["form"]), {})[p["M"], p["kf"]] = p
    rows = []
    for key in sorted(solves, key=lambda k: (-k[0], k[1])):
        by = [solves[key][k] for k in sorted(solves[key])]
        best = dict(by[-1])
        best["error"] = f"{float(abs(best['Delta'] - by[-2]['Delta'])):.1e}" if len(by) > 1 else ""
        rows.append(best)
    return rows


def cells(p):
    return ["4", mp.nstr(p["D"], 17), mp.nstr(p["Delta"], 20), p["form"], str(p["M"]), p["error"], p["constraint"],
            f"{p['seconds']:.0f}"]


def out_of_line(rows, bar):
    """Rows farther than bar from the polynomial in 1/(D-2) through up to three rows on each side."""
    bad = []
    for form in ("Gundlach", "RT"):
        r = sorted((p for p in rows if p["form"] == form), key=lambda p: p["D"])
        for i in range(1, len(r) - 1):
            near = r[max(i - 3, 0):i] + r[i + 1:i + 4]
            x = [1 / (p["D"] - 2) for p in near]
            at = 1 / (r[i]["D"] - 2)
            fit = mp.fsum(p["Delta"] * mp.fprod((at - x[k]) / (x[j] - x[k]) for k in range(len(x)) if k != j)
                          for j, p in enumerate(near))
            if len(near) >= 4 and abs(fit - r[i]["Delta"]) > bar:
                bad.append((form, mp.nstr(r[i]["D"], 17), float(r[i]["Delta"] - fit)))
    return bad


def forms_differ(rows, bar):
    other = {p["D"]: p["Delta"] for p in rows if p["form"] == "RT"}
    return [(mp.nstr(p["D"], 17), float(p["Delta"] - other[p["D"]])) for p in rows
            if p["form"] == "Gundlach" and p["D"] in other and abs(p["Delta"] - other[p["D"]]) > bar]


def ham(raw, threads):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from form_s import ham_check
    from octo_corrector import load_o
    for folder in sorted(glob.glob(os.path.join(raw, "s", "*"))):
        path, out = state_path(folder), os.path.join(folder, "ham.json")
        if path is None or os.path.exists(out):
            continue
        z8, meta = load_o(path)
        if not meta.get("solved"):
            continue
        hc = ham_check(z8, meta, threads=threads)
        with open(out, "w") as f:
            json.dump(dict(blocks={str(b): r for b, r in hc.items()}, worst=max(max(r.values()) for r in hc.values())), f)
        print(f"{os.path.basename(folder)}: {out}", flush=True)


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    mp.dps = 40
    cmd, raw = pos
    if cmd == "ham":
        ham(raw, int(opt.get("threads", 2)))
        return 0
    rows = table(raw)
    if not rows:
        raise SystemExit(f"{raw}: no solved points")
    if opt.get("mutate") == "bump":
        mid = sorted((p for p in rows if p["form"] == rows[0]["form"]), key=lambda p: p["D"])
        mid[len(mid) // 2]["Delta"] += mp.mpf("1e-6")
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerows([COLS, *map(cells, rows)])
    fail = 0
    for form, D, miss in out_of_line(rows, mp.mpf(opt.get("bar", "1e-7"))):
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
