#!/usr/bin/env python3
"""Were the walls other solutions? Every stored record of Delta at 44 <= D <= 82 against the echoing solutions (#1326).

    python3 wall_check.py RAW [--repo=..] [--dmin=44] [--dmax=82] [--edges=44,50,55,60,65,68,72,74,78,82]
            [--tol=1e-6] [--out=data/wall_check.csv] [--rev=origin/main] [--plant]
    python3 wall_check.py --selftest                  exit 0; a made folder, with and without --plant

RAW is a clone of the raw-data repository. --rev reads its files at that commit out of git, whatever is checked out. --repo is a clone of this one, whose hp and solver folders are read too.
Every .jsonl line and every .csv row with a D and a Delta (keys delta, delta_new, delta1, dl, period, delta_hi, any case,
nested at any depth) and 0.5 < Delta < 6 is a record. Files over 60 MB and paths that match --skip (the studies of these
solutions themselves, I1326 I361 I1328, and the solution tables) are left out. The references are data/solutions_all_D.csv's
rows with best = 1 and 40 < D < 90 that are resolved, at the record's D from the cubic in 1/D through the four nearest stored D (none outside
a solution's stored range).

One row per band [lo, hi) of --edges, the last band closed at --dmax, in --out:
  records, files             records in the band, and the files they come from
  off_first                  records farther than --tol from the first solution's Delta
  farthest, farthest_D, farthest_file   the largest distance from the first solution, and where
  nearest_other_any, ..._solution       the smallest distance of any record to another solution's Delta
  nearest_other_off, ..._solution       the same for the records counted in off_first
  candidates                 records off the first by more than --tol and within --tol of another solution
Near a crossing of two periods a record on the first solution is close to another's Delta: that is nearest_other_any,
and no candidate. A candidate is a record that left the first solution and sits on another. The exit code is 1 when
there is one, and 0 when there is none. Exit 2: a usage error.

--plant adds one record of the second solution, at the D in range where it is farthest from the first, to the input;
it must then be reported, with exit 1. --selftest makes a small folder of records on the first solution, a spoiled one
and a plant, and checks exit 0 without --plant and 1 with it.
"""
import bisect
import collections
import csv
import io
import json
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = os.path.join(HERE, "data", "solutions_all_D.csv")
NAMES = ["first", "second", "third", "fourth", "fifth", "sixth", "seventh", "eighth", "ninth", "tenth", "eleventh", "twelfth"]
KEYS = ("delta", "delta_new", "delta1", "dl", "period", "delta_hi")
D_KEYS = ("d",)
SKIP = r"I1326|I361|I1328|rt/data/|data/ladder_|second_sol|third_sol|fourth_sol|fifth_sol|sixth_|solutions_|data/grid_1326|data/series_ref_1326|data/points_|data/all_D_|inner_conv/data/|wall_check"
BIG = 60e6
COLS = ["D_lo", "D_hi", "records", "files", "off_first", "farthest", "farthest_D", "farthest_file", "nearest_other_any",
        "nearest_other_any_solution", "nearest_other_off", "nearest_other_off_solution", "candidates"]


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def references(table=TABLE):
    """solution -> sorted [(D, Delta)] of the best rows with 40 < D < 90"""
    s = collections.defaultdict(dict)
    with open(table, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["best"] == "1" and r["grade"] != "not resolved" and r["D"] != "inf" and 40 < float(r["D"]) < 90:
                s[NAMES[int(r["solution"]) - 1]][float(r["D"])] = float(r["Delta"])
    return {k: sorted(v.items()) for k, v in s.items()}


def at(ref, k, D):
    """Delta of solution k at D, or None outside its stored range"""
    v = ref[k]
    xs = [a for a, _ in v]
    i = bisect.bisect_left(xs, D)
    if i < len(xs) and abs(xs[i] - D) < 1e-9:
        return v[i][1]
    if i == 0 or i == len(xs) or len(xs) < 4:
        return None
    j = max(0, min(len(xs) - 4, i - 2))
    p = v[j:j + 4]
    tot = 0.0
    for a, (xa, ya) in enumerate(p):
        w = ya
        for b, (xb, _) in enumerate(p):
            if a != b:
                w *= (1 / D - 1 / xb) / (1 / xa - 1 / xb)
        tot += w
    return tot


def records_of(o, name, lo, hi, out):
    """append (D, Delta, name) for every dict in o with a D in [lo, hi] and a Delta key"""
    if isinstance(o, dict):
        low = {str(k).lower(): v for k, v in o.items()}
        D = next((num(low[k]) for k in D_KEYS if k in low), None)
        if D is not None and lo <= D <= hi:
            for k in KEYS:
                if k in low:
                    v = low[k]
                    x = num(v[0] if isinstance(v, (list, tuple)) and v else v)
                    if x is not None and 0.5 < x < 6:
                        out.append((D, x, name))
        for v in o.values():
            if isinstance(v, (dict, list)):
                records_of(v, name, lo, hi, out)
    elif isinstance(o, list):
        for v in o:
            if isinstance(v, (dict, list)):
                records_of(v, name, lo, hi, out)


def read_lines(fh, name, lo, hi, out):
    if name.endswith(".csv"):
        for r in csv.DictReader(l for l in fh if l[:1] != "#"):
            records_of({k: v for k, v in r.items() if k}, name, lo, hi, out)
        return
    for line in fh:
        if '"D"' in line or '"d"' in line:
            try:
                records_of(json.loads(line), name, lo, hi, out)
            except ValueError:
                pass


def read_file(path, name, lo, hi, out):
    try:
        with open(path, errors="replace", newline="") as fh:
            read_lines(fh, name, lo, hi, out)
    except OSError:
        pass


def gather_rev(repo, rev, lo, hi, skip):
    """the records of every .jsonl and .csv file of the commit rev of repo, read by git cat-file"""
    out, nfiles, rx = [], 0, re.compile(skip)
    tree = subprocess.run(["git", "-C", repo, "ls-tree", "-r", "-z", rev], capture_output=True, check=True).stdout.decode()
    entries = [e.split("\t", 1) for e in tree.split("\0") if e]
    want = [(m.split()[2], f) for m, f in entries if f.endswith((".jsonl", ".csv")) and not rx.search(f)]
    with subprocess.Popen(["git", "-C", repo, "cat-file", "--batch"], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as git:
        for blob, f in want:
            git.stdin.write(blob.encode() + b"\n")
            git.stdin.flush()
            size = int(git.stdout.readline().split()[2])
            data = git.stdout.read(size + 1)[:-1]
            if size > BIG:
                continue
            nfiles += 1
            read_lines(io.StringIO(data.decode(errors="replace"), newline=""), f, lo, hi, out)
        git.stdin.close()
    return out, nfiles


def gather(roots, lo, hi, skip):
    """roots: [(folder to walk, folder that names are relative to)]"""
    out, nfiles = [], 0
    rx = re.compile(skip)
    for root, base in roots:
        for dp, dn, fn in os.walk(root):
            dn[:] = [d for d in dn if d != ".git"]
            for f in sorted(fn):
                if not f.endswith((".jsonl", ".csv")):
                    continue
                p = os.path.join(dp, f)
                rel = os.path.relpath(p, base)
                if rx.search(rel) or os.path.getsize(p) > BIG:
                    continue
                nfiles += 1
                read_file(p, rel, lo, hi, out)
    return out, nfiles


def plant(ref, lo, hi):
    """a record of the second solution at the D in range where it is farthest from the first"""
    best = None
    for D, x in ref["second"]:
        a = at(ref, "first", D)
        if a is not None and lo <= D <= hi and (best is None or abs(x - a) > best[0]):
            best = (abs(x - a), D, x)
    if best is None:
        raise SystemExit("--plant: the second solution has no stored D in range")
    return (best[1], best[2], "<planted: second solution>")


def band_rows(rec, ref, edges, tol):
    rows, cand = [], []
    for i in range(len(edges) - 1):
        lo, hi = edges[i], edges[i + 1]
        last = i == len(edges) - 2
        inb = [r for r in rec if lo <= r[0] < hi or (last and r[0] == hi)]
        far, off, nearest, nearest_off, ncand = (0.0, None, None, None, 0)
        n_off = 0
        files = {r[2] for r in inb}
        for D, x, f in inb:
            a = at(ref, "first", D)
            if a is None:
                continue
            g = abs(x - a)
            if g > far or off is None:
                far, off = g, (D, f)
            others = sorted((abs(x - y), k) for k in ref if k != "first" for y in [at(ref, k, D)] if y is not None)
            near = others[0] if others else None
            if near and (nearest is None or near[0] < nearest[0]):
                nearest = near
            if g > tol:
                n_off += 1
                if near and (nearest_off is None or near[0] < nearest_off[0]):
                    nearest_off = near
                if near and near[0] <= tol:
                    ncand += 1
                    cand.append((D, x, f, g, near))
        rows.append({"D_lo": lo, "D_hi": hi, "records": len(inb), "files": len(files), "off_first": n_off,
                     "farthest": f"{far:.1e}" if off else "", "farthest_D": f"{off[0]:.4f}" if off else "",
                     "farthest_file": off[1] if off else "",
                     "nearest_other_any": f"{nearest[0]:.1e}" if nearest else "",
                     "nearest_other_any_solution": nearest[1] if nearest else "",
                     "nearest_other_off": f"{nearest_off[0]:.1e}" if nearest_off else "",
                     "nearest_other_off_solution": nearest_off[1] if nearest_off else "", "candidates": ncand})
    return rows, cand


def run(roots, lo, hi, edges, tol, planted, out_csv, skip=SKIP, table=TABLE, quiet=False, rev=None):
    ref = references(table)
    rec, nfiles = gather(roots[1:] if rev else roots, lo, hi, skip)
    if rev:
        more, k = gather_rev(roots[0][0], rev, lo, hi, skip)
        rec, nfiles = rec + more, nfiles + k
    if planted:
        rec.append(plant(ref, lo, hi))
    rows, cand = band_rows(rec, ref, edges, tol)
    if out_csv:
        with open(out_csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, COLS)
            w.writeheader()
            w.writerows(rows)
    if not quiet:
        print(f"{nfiles} files read, {len(rec)} records with {lo} <= D <= {hi}")
        for r in rows:
            print(r["D_lo"], r["D_hi"], r["records"], "records", r["files"], "files", "off", r["off_first"],
                  "farthest", r["farthest"], "at D", r["farthest_D"], r["farthest_file"],
                  "nearest to any other", r["nearest_other_any"])
        for D, x, f, g, near in cand:
            print(f"CANDIDATE D {D:.4f} Delta {x:.12f} off the first by {g:.1e}, within {near[0]:.1e} of the {near[1]} solution: {f}")
        print("candidates:", len(cand))
    return 1 if cand else 0


def selftest():
    ref = references()
    with tempfile.TemporaryDirectory() as d:
        os.makedirs(os.path.join(d, "raw", "T1-test"))
        with open(os.path.join(d, "raw", "T1-test", "a.jsonl"), "w") as fh:
            for D in (46.0, 52.5, 60.25, 71.0, 80.5):
                fh.write(json.dumps({"D": D, "Delta": at(ref, "first", D) if at(ref, "first", D) else 1.7}) + "\n")
            fh.write(json.dumps({"step": {"D": 66.5, "delta": at(ref, "first", 66.5) + 3e-3}}) + "\n")
        with open(os.path.join(d, "raw", "T1-test", "b.csv"), "w") as fh:
            fh.write("D,Delta,res\n57.5,%r,1e-30\n" % at(ref, "first", 57.5))
        code = []
        for planted in (False, True):
            code.append(run([(os.path.join(d, "raw"), os.path.join(d, "raw"))], 44, 82, [44, 50, 60, 70, 82], 1e-6, planted,
                            os.path.join(d, "o.csv"), quiet=True))
        print("selftest: exit without --plant", code[0], "with --plant", code[1])
        return 0 if code == [0, 1] else 1


def main(argv):
    if "--selftest" in argv:
        return selftest()
    opt = {"--repo": None, "--dmin": "44", "--dmax": "82", "--edges": "44,50,55,60,65,68,72,74,78,82", "--tol": "1e-6",
           "--out": os.path.join(HERE, "data", "wall_check.csv"), "--skip": SKIP, "--rev": None}
    args = []
    planted = False
    for a in argv:
        if a == "--plant":
            planted = True
        elif a.startswith("--") and "=" in a and a.split("=")[0] in opt:
            opt[a.split("=")[0]] = a.split("=", 1)[1]
        elif a.startswith("--"):
            print(f"unknown option {a}", file=sys.stderr)
            return 2
        else:
            args.append(a)
    if len(args) != 1:
        print(__doc__, file=sys.stderr)
        return 2
    roots = [(args[0], args[0])] + ([(os.path.join(opt["--repo"], d), opt["--repo"]) for d in ("hp", "solver")] if opt["--repo"] else [])
    for r, _ in roots:
        if not os.path.isdir(r):
            print(f"{r} is not a folder", file=sys.stderr)
            return 2
    edges = [float(x) for x in opt["--edges"].split(",")]
    return run(roots, float(opt["--dmin"]), float(opt["--dmax"]), edges, float(opt["--tol"]), planted, opt["--out"],
               opt["--skip"], rev=opt["--rev"])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
