#!/usr/bin/env python3
"""The test at the light cone, row by row, for the periods of the log-radius collocation (hp/data/points_log_*.csv).

    log_ratio.py write RAW2DIR RATIODIR [--ref=origin/main]   hp/data/points_log_ratio.csv
    log_ratio.py check [--mutate=ratio]                       the table against itself and points_log_*.csv; --mutate=ratio must exit 1

The ratio is the last coefficients at the cone over the weakest singular value of the last factors (solver/inner_conv/log_colloc.py, `ratio`); above 1 the
program warns.  RAW2DIR is a clone of the raw-data repository choptuik-large-d-raw2, RATIODIR the folder I1326-ratio-mm5 of choptuik-large-d-raw3.

Column `from`, where the row's ratio comes from: record (the record of the row's own solve), stored (the row's stored state, factored again), table (only the
rounded numbers in the row), again (no state of the row's layout is stored: another solve by this program, its points in ratio_N), none.  For a row
that fails or has no ratio of its own, the second_* columns give another program's period at that D and the again_* columns another solve by this one
(again_cone: the points of its piece at the cone); each difference is the other period less the row's."""
import csv, glob, json, os, re, subprocess, sys
from decimal import Decimal

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
data = f"{root}/hp/data"
TABLE = f"{data}/points_log_ratio.csv"
COLUMNS = ("solution,D,M,N,period,period_error,cone_tail,weakest,ratio,passes,from,ratio_N,folder,file,commit,"
           "second,second_period,second_difference,second_source,again_M,again_N,again_cone,again_ratio,again_period,again_difference,again_source").split(",")


def sources():
    return sorted(p for p in glob.glob(f"{data}/points_log_*.csv") if p != TABLE)


def rows():
    return [dict(r, table="hp/data/" + os.path.basename(p)) for p in sources() for r in csv.DictReader(open(p))]


def git(repo, *a):
    return subprocess.run(["git", "-C", repo, *a], capture_output=True, text=True, check=True).stdout


def same(a, b):
    return Decimal(str(a)) == Decimal(str(b))


def close(a, b, tol=1e-11):
    return abs(float(a) - float(b)) < tol


def records(repo, ref):
    """every point record of the raw repository that has a ratio, with its file"""
    out = []
    for name in git(repo, "grep", "-l", "tail_ratio", ref, "--", "*.jsonl").split():
        path = name.split(":", 1)[1]
        for line in git(repo, "show", f"{ref}:{path}").splitlines():
            r = json.loads(line) if line.startswith("{") else {}
            if r.get("tail_ratio") and r.get("cone_tail") and "Delta" in r and "D" in r:
                out.append(dict(r, path=path))
    return out


def commit(repo, path, ref="HEAD"):
    return git(repo, "log", "-1", "--format=%h", ref, "--", path).strip()


def own(row, recs):
    """the records of the row's own solve: same D, M, N and period, and the row's rounded ratio, or where the row has none its time; solves with a
    changed map (the state's name ends in _gam...) are not the row's"""
    m = [r for r in recs if same(r["D"], row["D"]) and str(r.get("M")) == row["M"] and str(r.get("N")) == row["N"] and close(r["Delta"], row["Delta"])
         and "_gam" not in r.get("state", "") and (f"{r['tail_ratio']:.0e}" == row["tail_ratio"] if row["tail_ratio"] else r.get("utc") == row["utc"])]
    return sorted(m, key=lambda r: (r.get("utc") != row["utc"], r["path"]))


def others(row, ratio_dir, every, flows):
    """another program's period at the row's D, the best first"""
    sol, D, out = row["solution"], row["D"], []
    for log in sorted(glob.glob(f"{ratio_dir}/s{sol}_{D}/logs/s{sol}_{D}_G2.log")):
        found = re.findall(r"^SOLVED D \S+ period (\S+)", open(log).read(), re.M)
        if found:
            out.append(("flow (this run)", f"{float(found[-1]):.13f}", os.path.relpath(log, os.path.dirname(ratio_dir))))
    held = lambda name: [(name, r["Delta"], r["source"]) for r in every if r["solution"] == sol and same(r["D"], D) and r["method"] == name]
    out += held("flow")
    out += [("flow", period, source) for s, d, period, source, how in flows if s == sol and same(d, D) and how != "no"]
    for name in ("RT", "Gundlach", "series"):
        out += held(name)
    return out


def flow_tables():
    """the flow periods that hp/data/solutions_all_D.csv may not hold"""
    out = []
    for name, flag in (("flow_check.csv", "counted"), ("flow67_periods.csv", None)):
        path = f"{root}/solver/newmath/{name}"
        for r in csv.DictReader(open(path)):
            if not (r.get("period") or r.get("h_a_up")):
                continue
            period = r.get("period") or 2 * Decimal(r["h_a_up"])
            out.append((r["solution"], r["D"], f"{Decimal(period):.13f}", f"solver/newmath/{name}", r.get(flag, "")))
    return out


def write(raw2, ratio_dir, ref):
    recs = records(raw2, ref)
    every = list(csv.DictReader(open(f"{data}/solutions_all_D.csv")))
    flows = flow_tables()
    jobs = json.load(open(f"{ratio_dir}/stored/jobs.json"))
    steps = {r["state"]: r for r in map(json.loads, open(f"{ratio_dir}/stored/step.jsonl"))}
    ratio_repo, folder = os.path.dirname(ratio_dir), os.path.basename(ratio_dir)
    resolves = []
    for path in sorted(glob.glob(f"{ratio_dir}/s[0-9]*/r.jsonl")):
        resolves += [dict(json.loads(l), path=os.path.relpath(path, ratio_repo), sol=os.path.basename(os.path.dirname(path)).split("_")[0][1:]) for l in open(path)]
    out = []
    for row in rows():
        t = dict.fromkeys(COLUMNS, "")
        t.update({k: row[k] for k in ("solution", "D", "M", "N")}, period=row["Delta"], period_error=row["error"])
        mine = own(row, recs)
        job = [j for j in jobs if (j["solution"], j["D"], j["M"]) == (row["solution"], row["D"], row["M"])]
        step = job and steps.get(os.path.basename(job[0]["path"]))
        # this program's other solves: this run's, then those of the earlier cone check; one that passes first, then the most harmonics
        again = [r for r in resolves if r["sol"] == row["solution"] and same(r["D"], row["D"])]
        again += [r for r in recs if same(r["D"], row["D"]) and r["path"].startswith("I1326-conecheck-macm3/r2/")
                  and r["path"].endswith(f"s{row['solution']}_D{row['D']}_base.jsonl") and (str(r["N"]) != row["N"] or not mine)]
        again = sorted(again, key=lambda r: (r["tail_ratio"] > 1, -r["M"]))
        got = None
        if mine:
            got, t["from"], t["ratio_N"] = mine[0], "record", row["N"]
            t["folder"], t["file"] = got["path"].split("/", 1)
            t["commit"] = commit(raw2, got["path"], ref)
        elif step:
            assert close(step["before"], row["Delta"], max(1e-11, float(row["error"] or 0))), (row["solution"], row["D"], "the stored state has period", step["before"])
            got, t["from"], t["ratio_N"] = step, "stored", str(step["N"])
            t["folder"], t["file"], t["commit"] = folder, "stored/step.jsonl", commit(ratio_repo, f"{folder}/stored/step.jsonl")
        elif row["tail_ratio"]:
            got = {k: float(row[k]) for k in ("cone_tail", "weakest", "tail_ratio")}
            t["from"], t["ratio_N"] = "table", row["N"]
            t["folder"], t["file"], t["commit"] = "", row["table"], git(root, "log", "-1", "--format=%h", "--", row["table"]).strip()
        elif again:
            got, t["from"], t["ratio_N"] = again[0], "again", str(again[0]["N"])
            t["folder"], t["file"] = got["path"].split("/", 1)
            t["commit"] = commit(raw2, got["path"], ref) if got["path"].startswith("I1326-conecheck") else commit(ratio_repo, got["path"])
        else:
            t["from"] = "none"
        if got:
            r = got["tail_ratio"]
            if t["from"] == "table":
                t.update(cone_tail=row["cone_tail"], weakest=row["weakest"], ratio=row["tail_ratio"], passes="yes" if r < 1 else "no" if r > 1 else "unknown")
            else:
                t.update(cone_tail=f"{got['cone_tail']:.3e}", weakest=f"{got['weakest']:.3e}", ratio=f"{r:.3e}", passes="yes" if r < 1 else "no")
        if t["passes"] != "yes" or t["from"] in ("again", "stored"):
            for name, period, source in others(row, ratio_dir, every, flows)[:1]:
                t.update(second=name, second_period=period, second_difference=f"{Decimal(period) - Decimal(row['Delta']):+.2e}", second_source=source)
            for r in again[:1]:
                t.update(again_M=str(r["M"]), again_N=str(r["N"]), again_cone=str(r["degrees"]).split("+")[-1], again_ratio=f"{r['tail_ratio']:.3e}",
                         again_period=f"{Decimal(str(r['Delta'])):.13f}", again_difference=f"{Decimal(str(r['Delta'])) - Decimal(row['Delta']):+.2e}",
                         again_source=r["path"])
        out.append(t)
    with open(TABLE, "w") as f:
        w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(f"wrote {len(out)} rows to {os.path.relpath(TABLE, root)}")


def digit(text):
    """the interval that a number written with this many digits stands for"""
    d = Decimal(text)
    half = Decimal(5).scaleb(d.as_tuple().exponent - 1)
    return float(d - half), float(d + half)


def check(mutate):
    table = list(csv.DictReader(open(TABLE)))
    bad = []
    if mutate == "ratio":
        table[0]["ratio"] = f"{10 * float(table[0]['ratio']):.3e}"
    src = {(r["solution"], r["D"], r["M"], r["N"]): r for r in rows()}
    have = [(t["solution"], t["D"], t["M"], t["N"]) for t in table]
    if sorted(have) != sorted(src) or len(have) != len(set(have)):
        bad.append(f"rows: the table has {len(have)}, points_log_*.csv {len(src)}")
    for t, key in zip(table, have):
        name = f"solution {t['solution']} D {t['D']}"
        row = src.get(key)
        if row and t["period"] != row["Delta"]:
            bad.append(f"{name}: period {t['period']}, the row has {row['Delta']}")
        if not t["ratio"]:
            if t["from"] != "none" or t["passes"]:
                bad.append(f"{name}: no ratio but from {t['from']}, passes {t['passes']}")
            continue
        (a, b), (c, d), (e, f) = digit(t["cone_tail"]), digit(t["weakest"]), digit(t["ratio"])
        if a / d > f or b / c < e:
            bad.append(f"{name}: ratio {t['ratio']} is not cone_tail/weakest = {float(t['cone_tail']) / float(t['weakest']):.3e}")
        r = float(t["ratio"])
        want = "yes" if r < 1 else "no" if r > 1 else "unknown"
        if t["passes"] != want:
            bad.append(f"{name}: ratio {t['ratio']} but passes {t['passes']}")
        # the row's own rounded numbers, where the ratio is that of the row's layout
        if row and row["tail_ratio"] and t["from"] in ("record", "table"):
            lo, hi = digit(row["tail_ratio"])
            if e > hi or f < lo:
                bad.append(f"{name}: ratio {t['ratio']}, the row has {row['tail_ratio']}")
    for line in bad[:20]:
        print("FAIL", line)
    count = lambda rs: ", ".join(f"{sum(t['passes'] == k for t in rs)} {label}" for k, label in
                                 (("yes", "pass"), ("no", "fail"), ("unknown", "ratio 1 to one digit"), ("", "no ratio")))
    every = [r for r in csv.DictReader(open(f"{data}/solutions_all_D.csv")) if r["method"] == "pieces" and r["best"] == "1" and r["grade"] == "solved"]
    best = [t for t in table if any(r["solution"] == t["solution"] and same(r["D"], t["D"]) and close(r["Delta"], t["period"]) for r in every)]
    print(f"all {len(table)} rows of points_log_*.csv: {count(table)}")
    print(f"the {len(best)} of {len(every)} solved rows of solutions_all_D.csv that have pieces as best: {count(best)}")
    failing = [t for t in best if t["passes"] != "yes"]
    held = [t for t in failing if t["again_ratio"] and float(t["again_ratio"]) < 1]
    print(f"  of the {len(failing)} that do not pass on their own solve, {len(held)} pass in another solve by this program")
    for t in failing:
        print(f"  solution {t['solution']} D {t['D']}: ratio {t['ratio'] or 'none'}; " +
              (f"{t['second']} {t['second_difference']}; " if t["second"] else "no second program; ") +
              (f"again M {t['again_M']} N {t['again_N']} ratio {t['again_ratio']}, {t['again_difference']}" if t["again_M"] else "not solved again"))
    print("FAIL" if bad else "ok", f"{len(bad)} problems")
    return not bad


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if a[:1] == ["write"] and len(a) == 3:
        write(os.path.abspath(a[1]), os.path.abspath(a[2]), kw.get("ref", "origin/main"))
    elif a == ["check"]:
        sys.exit(not check(kw.get("mutate")))
    else:
        sys.exit(__doc__)
