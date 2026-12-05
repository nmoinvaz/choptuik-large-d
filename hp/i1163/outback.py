#!/usr/bin/env python3
"""#1163 step 2: does the out-and-back at outer 0 (equal step, flipped dDelta, a floor at outer 0) appear in the h13 tail
logs of the ladder points D 622-8000?

    python3 -I outback.py LOGDIR OUT.csv [--far=DIR] [--mutate=none|flip]

--far (default LOGDIR) holds the far points' tails, `I1098-mm5/ladder/D50000/tail`, `.../D20000/tail` and `.../D20000/tail_nk`.

LOGDIR holds copies of the raw-data repository's files at their paths (`I1098-mac-a/ladder_records/D<D>/tail*_
release_ls.jsonl`, `I1098-*/ladder/D<D>*/tail*/release_ls.jsonl`). A run is the harm 13 records from an outer 0 on, in file
order; one with outer 0 and outer 1, each with dh and dDelta_full, is tested:

    S2a  |dh1/dh0 - 1| <= 1e-3
    S2b  dDelta0 * dDelta1 < 0 and |dDelta1/dDelta0| in [0.9, 1.1]
    S2c  outer 0's last trial has inner_floor, or F_new0 >= 1e-45 while F_new1 <= 1e-6 F_new0

Controls (must fail S2a): outer 1 and 2 of the D 50000 tail, and outer 0 of the D 20000 `tail` against outer 1 of the D
50000 tail.
--mutate flip: dDelta1's sign flipped in the pattern test, which must turn the D 50000 pair's S2b into a failure
(exit 1; exit 0 without it, exit 2 if a control passes).

Several files are copies of one run (a machine's folder and the raw folders that mirror it): `distinct` counts the runs
with a different (D, dh0, dh1, dDelta0, dDelta1, F0).
"""
import csv
import glob
import math
import json
import os
import re
import sys


def opt(name, default=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{name}="):
            return a.split("=", 1)[1]
    return default


def records(path):
    out = []
    for line in open(path):
        line = line.strip()
        if line:
            try:
                out.append(json.loads(line))
            except ValueError:
                pass
    return out


def runs_of(recs):
    """the harm 13 records split into runs at each outer 0"""
    runs, cur = [], None
    for r in recs:
        if r.get("harm") != 13 or "outer" not in r:
            continue
        if r["outer"] == 0:
            cur = [r]
            runs.append(cur)
        elif cur is not None:
            cur.append(r)
    return runs


def fnew(r):
    return r.get("F_new", r.get("F"))


def floor0(r):
    t = r.get("trials") or []
    return bool(t and t[-1].get("inner_floor"))


def test(r0, r1, flip=False):
    """S2a, S2b, S2c for the pair of records (outer k, outer k+1)"""
    dh0, dh1 = r0["dh"], r1["dh"]
    d0, d1 = r0["dDelta_full"], r1["dDelta_full"] * (-1 if flip else 1)
    a = dh0 > 0 and abs(dh1 / dh0 - 1) <= 1e-3
    b = d0 * d1 < 0 and d0 != 0 and 0.9 <= abs(d1 / d0) <= 1.1
    f0, f1 = fnew(r0), fnew(r1)
    c = floor0(r0) or (f0 is not None and f1 is not None and f0 >= 1e-45 and f1 <= 1e-6 * f0)
    return a, b, bool(c)


def ok_pair(r0, r1):
    return all(k in r and r[k] is not None for r in (r0, r1) for k in ("dh", "dDelta_full"))


def dnum(path):
    m = re.search(r"/D(\d+)", path)
    return int(m.group(1)) if m else None


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    logdir, out = sys.argv[1], sys.argv[2]
    far = opt("far", logdir)
    flip = opt("mutate") == "flip"
    files = sorted(set(glob.glob(os.path.join(logdir, "I1098-mac-a/ladder_records/D*/tail*_release_ls.jsonl"))
                       + glob.glob(os.path.join(logdir, "I1098-*/ladder/D*/tail*/release_ls.jsonl"))))
    rows, skipped, seen = [], [], set()
    for f in files:
        rel = os.path.relpath(f, logdir)
        D = dnum(rel)
        if D is None or not 622 <= D <= 8000:
            continue
        recs = records(f)
        runs = runs_of(recs)
        if not runs:
            hs = sorted({r["harm"] for r in recs if "harm" in r})
            skipped.append((rel, D, f"no harm 13 record from an outer 0 (harmonics in the file: {' '.join(map(str, hs))})"))
            continue
        for i, run in enumerate(runs):
            if len(run) < 2:
                skipped.append((rel, D, f"run {i}: only outer 0"))
                continue
            r0, r1 = run[0], run[1]
            if r1.get("outer") != 1 or not ok_pair(r0, r1):
                skipped.append((rel, D, f"run {i}: outer 0 and 1 not both with a step"))
                continue
            a, b, c = test(r0, r1, flip)
            key = (D, r0["dh"], r1["dh"], r0["dDelta_full"], r1["dDelta_full"], r0["F"])
            first = key not in seen
            seen.add(key)
            rows.append(dict(file=rel, D=D, run=i, n_records=len(run), distinct=first, dh0=r0["dh"], dh1=r1["dh"],
                             orders_fell=math.log10(r0["F"] / fnew(r0)) if r0["F"] and fnew(r0) else "",
                             dh_ratio=r1["dh"] / r0["dh"] if r0["dh"] else "", dDelta0=r0["dDelta_full"],
                             dDelta1=r1["dDelta_full"],
                             dDelta_ratio=r1["dDelta_full"] / r0["dDelta_full"] if r0["dDelta_full"] else "",
                             F0=r0["F"], Fnew0=fnew(r0), Fnew1=fnew(r1), inner_floor0=floor0(r0), s0=r0.get("s", ""),
                             S2a=a, S2b=b, S2c=c, pattern=a and b and c))
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else ["file"])
        w.writeheader()
        w.writerows(rows)
    sk = os.path.splitext(out)[0] + "_skipped.csv"
    with open(sk, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["file", "D", "reason"])
        w.writerows(skipped)
    n = len(rows)
    print(f"{n} runs tested in {len(set(r['file'] for r in rows))} files, {len(skipped)} skipped (listed in {os.path.basename(sk)})")
    print(f"S2a {sum(r['S2a'] for r in rows)}, S2b {sum(r['S2b'] for r in rows)}, S2c {sum(r['S2c'] for r in rows)}, "
          f"pattern (all three) {sum(r['pattern'] for r in rows)} of {n}")
    dr = [r for r in rows if r["distinct"]]
    print(f"distinct runs {len(dr)} at D {sorted(set(r['D'] for r in dr))}: S2a {sum(r['S2a'] for r in dr)}, "
          f"S2b {sum(r['S2b'] for r in dr)}, S2c {sum(r['S2c'] for r in dr)}, pattern {sum(r['pattern'] for r in dr)}")
    a8 = [r for r in dr if r["S2a"]]
    print(f"distinct runs with S2a: D {[r['D'] for r in a8]}, F fell {min(r['orders_fell'] for r in a8):.1f} to "
          f"{max(r['orders_fell'] for r in a8):.1f} orders between the start and after outer 0")
    print(f"runs whose last record is outer 1 (the final check, no F_new): {sum(r['n_records'] == 2 for r in rows)} of {n}; "
          f"S2c passes: {[(r['D'], r['n_records']) for r in rows if r['S2c']]}")
    print(f"max |dDelta1/dDelta0| over the 27: {max(abs(r['dDelta_ratio']) for r in rows):.3e}; "
          f"dDelta0 of the distinct runs: {min(abs(r['dDelta0']) for r in dr):.1e} to {max(abs(r['dDelta0']) for r in dr):.1e}")
    for k in ("skipped",):
        print(f"{len(skipped)} skipped: " + "; ".join(f"D {d} {os.path.basename(os.path.dirname(f)) if 'ladder_records' not in f else os.path.basename(f)[:9]}: {why}" for f, d, why in skipped))
    rc = 0
    # the far points' own logs: the pattern's reference pairs, and the controls
    if far:
        def h13(p):
            return [r for r in records(os.path.join(far, p)) if r.get("harm") == 13]
        t50 = h13("I1098-mm5/ladder/D50000/tail/release_ls.jsonl")
        t20 = h13("I1098-mm5/ladder/D20000/tail/release_ls.jsonl")
        tnk = h13("I1098-mm5/ladder/D20000/tail_nk/release_ls.jsonl")
        real = test(t50[0], t50[1], flip)
        ref20 = test(t20[0], tnk[0], flip)
        ca = test(t50[1], t50[2])
        cb = test(t20[0], t50[1])
        tag = " (dDelta1 sign flipped)" if flip else ""
        print(f"reference D 50000 tail outer 0 / outer 1{tag}: S2a {real[0]}, S2b {real[1]}, S2c {real[2]}")
        print(f"reference D 20000 tail outer 0 / tail_nk outer 0{tag}: S2a {ref20[0]}, S2b {ref20[1]}, S2c {ref20[2]}")
        print(f"control (i) D 50000 outer 1/2: S2a {ca[0]} (must be False): {'ok' if not ca[0] else 'VOID'}")
        print(f"control (ii) D 20000 outer 0 / D 50000 outer 1: S2a {cb[0]} (must be False): {'ok' if not cb[0] else 'VOID'}")
        if ca[0] or cb[0]:
            rc = 2
        elif not all(real) or not all(ref20):
            rc = 1
            print("the reference pairs do not all pass S2a, S2b and S2c" + (": the mutation fires" if flip else ": test void"))
        ref = os.path.splitext(out)[0] + "_ref.csv"
        with open(ref, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["pair", "D", "dh0", "dh1", "dDelta0", "dDelta1", "dDelta_ratio", "F0", "Fnew0", "inner_floor0", "S2a", "S2b", "S2c"])
            for name, D, a, b in (("D50000 tail outer 0 / outer 1", 50000, t50[0], t50[1]),
                                  ("D20000 tail outer 0 / tail_nk outer 0", 20000, t20[0], tnk[0])):
                x = test(a, b, flip)
                w.writerow([name, D, a["dh"], b["dh"], a["dDelta_full"], b["dDelta_full"], b["dDelta_full"] / a["dDelta_full"],
                            a["F"], fnew(a), floor0(a), *x])
    return rc


if __name__ == "__main__":
    sys.exit(main())
