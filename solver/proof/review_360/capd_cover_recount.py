#!/usr/bin/env python3
"""Recount of the covering verdicts of Theorem A(7) (#360, item 6) with its own readers: exact fractions, nothing from
capd_flow/, flow_io.py, review_189/stored.py or the certificate.

    capd_cover_recount.py <cover raw dir (out_cover)> <stored dir (I360-win2/m7_cert015/cover/lemma6b1_runs_M7_cert015)>
            [--expect=613,601,12] [--sample=20] [--seed=1] [--mutate=stored|rule]

Every stop of capd_flow's logs (ray<n> against ray.json "starts"[n], arc<J>_<k> against row J's inputs, disc k, "Y0" and
"w"; the c components carry the stored kappa = 100) is judged: overlap in all 51 components, and no log radius more
than 2 times the stored one (agree), else overlap only; a component without overlap is disjoint. The totals are then
compared with the rows/*.jsonl verdicts of the run and with --expect (stops, agree, only overlap). The sample prints
every component of that many random stops (the worst ones by ratio and by separation).
--mutate=stored shifts the stored Re P_1 of one stop by 10 times its radius (the stop must go disjoint);
--mutate=rule uses the factor 1.5 (the totals must differ from --expect). Each must exit 3.
Exit 0 if the totals equal --expect, no stop is disjoint and every verdict equals the jsonl's, 3 otherwise.
"""
import glob
import json
import os
import random
import re
import sys
from fractions import Fraction

NC = 25
KAPPA = 100


def opt(k, d=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{k}="):
            return a.split("=", 1)[1]
    return d


def dec_ball(s):
    """'[mid +/- rad]' -> (mid, rad), exact"""
    body = s.strip().strip("[]")
    m, _, r = body.partition("+/-")
    return Fraction(m.strip()), Fraction(r.strip() or "0")


def man_ball(p):
    (mm, me), (rm, re_) = p
    return Fraction(int(mm)) * Fraction(2) ** int(me), Fraction(int(rm)) * Fraction(2) ** int(re_)


def read_log(fn):
    box = {}
    for ln in open(fn):
        t = ln.split()
        if len(t) == 5 and t[0] == "BOX" and t[1] != "start":
            lo, hi = Fraction(t[3]), Fraction(t[4])
            box.setdefault(t[1], {})[int(t[2])] = ((lo + hi) / 2, (hi - lo) / 2)
    return box


def stored_ray(ray, n):
    src = ray["starts"][n][:NC + 1]
    out = []
    for k in range(NC):
        for part in (0, 1):
            out.append(dec_ball(src[k][part]))
    out.append(dec_ball(src[NC][0]))
    return out


def stored_disc(row, k):
    d = row["discs"][k]
    return [man_ball(p) for pair in d["Y0"] for p in pair] + [man_ball(d["w"][0])]


def unscale(ref):
    out = []
    for i, (m, r) in enumerate(ref):
        k = i // 2
        q = Fraction(1, KAPPA) if (i < 2 * NC and k >= 16) else Fraction(1)
        out.append((m * q, r * q))
    return out


def judge(mine, ref, factor):
    """(verdict, worst ratio, worst separation, list of per-component rows)"""
    rows, disjoint, over = [], 0, False
    wr = ws = 0.0
    for i in range(51):
        (m1, r1), (m2, r2) = mine[i], ref[i]
        sep = abs(m1 - m2)
        if sep > r1 + r2:
            disjoint += 1
        ratio = float("inf") if (r2 == 0 and r1 > 0) else (float(r1 / r2) if r1 > 0 else 0.0)
        if r1 > factor * r2:
            over = True
        wr = max(wr, ratio)
        if r1 + r2 > 0:
            ws = max(ws, float(sep / (r1 + r2)))
        rows.append((i, float(m1), float(r1), float(r2), ratio, float(sep / (r1 + r2)) if r1 + r2 else 0.0))
    return ("disjoint" if disjoint else "only" if over else "agree"), wr, ws, rows


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    cover, stored = args
    mut = opt("mutate", "none")
    factor = Fraction("1.5") if mut == "rule" else Fraction(2)
    expect = [int(v) for v in opt("expect", "613,601,12").split(",")]
    ray = json.load(open(f"{stored}/ray.json"))
    rowsj = {}
    stops = []
    for fn in sorted(glob.glob(f"{cover}/logs/*.log")):
        name = os.path.basename(fn)[:-4]
        if name.startswith("control"):
            continue
        for tag, box in read_log(fn).items():
            mine = [box[i] for i in range(51)]
            m = re.fullmatch(r"ray(\d+)|arc(\d+)_(\d+)", tag)
            if m[1]:
                ref, group = stored_ray(ray, m[1]), "ray"
            else:
                j, k = int(m[2]), int(m[3])
                if j not in rowsj:
                    rowsj[j] = json.load(open(f"{stored}/row_{j:02d}_inputs.json"))
                ref, group = stored_disc(rowsj[j], k), ("rows 0-10" if j <= 10 else "rows 11-21")
            ref = unscale(ref)
            if mut == "stored" and tag == "arc3_2":
                i = 8
                ref[i] = (ref[i][0] + 10 * ref[i][1] + 10 * mine[i][1], ref[i][1])
            stops.append((name, tag, group) + judge(mine, ref, factor))
    jl = {}
    for fn in glob.glob(f"{cover}/rows/*.jsonl"):
        if os.path.basename(fn).startswith("control"):
            continue
        for ln in open(fn):
            r = json.loads(ln)
            jl[r["tag"]] = r
    tally = {}
    for name, tag, group, v, wr, ws, _ in stops:
        t = tally.setdefault(group, dict(n=0, agree=0, only=0, disjoint=0, ratio=0.0))
        t["n"] += 1
        t[v] += 1
        t["ratio"] = max(t["ratio"], wr)
    print(f"{'group':12s} {'stops':>5s} {'agree':>5s} {'only':>5s} {'disjoint':>8s} {'largest ratio':>14s}")
    tot = dict(n=0, agree=0, only=0, disjoint=0, ratio=0.0)
    for g in ("ray", "rows 0-10", "rows 11-21"):
        t = tally[g]
        print(f"{g:12s} {t['n']:5d} {t['agree']:5d} {t['only']:5d} {t['disjoint']:8d} {t['ratio']:14.3f}")
        for k in tot:
            tot[k] = max(tot[k], t[k]) if k == "ratio" else tot[k] + t[k]
    print(f"{'all':12s} {tot['n']:5d} {tot['agree']:5d} {tot['only']:5d} {tot['disjoint']:8d} {tot['ratio']:14.3f}")
    diff = []
    for name, tag, group, v, wr, ws, _ in stops:
        r = jl.get(tag)
        theirs = {"agree": "agree", "only": "overlap only", "disjoint": "miss"}[v]
        if r is None:
            diff.append(f"{tag}: no jsonl line")
            continue
        rv = r["verdict"]
        wr_j = max(p["worst_ratio"] for p in r["parts"])
        if rv != theirs or abs(wr_j - wr) > 1e-6 * max(1.0, wr):
            diff.append(f"{tag}: mine {theirs} {wr:.6g}, jsonl {rv} {wr_j:.6g}")
    nj = len(jl)
    print(f"jsonl lines (no controls): {nj}; stops in logs: {len(stops)}; verdict or ratio differs from the jsonl in "
          f"{len(diff)}")
    for d in diff[:10]:
        print("  ", d)
    rng = random.Random(int(opt("seed", "1")))
    print(f"\nsample of {opt('sample', '20')} stops, all 51 components against the stored enclosure:")
    print(f"{'log':8s} {'stop':9s} {'verdict':8s} {'overlap':>7s} {'worst ratio':>12s} {'worst |dmid|/(r+r)':>19s}")
    for name, tag, group, v, wr, ws, rows in rng.sample(stops, int(opt("sample", "20"))):
        ov = sum(1 for r in rows if r[5] <= 1)
        print(f"{name:8s} {tag:9s} {v:8s} {ov:3d}/51   {wr:12.4f} {ws:19.2e}")
    ok = ([tot["n"], tot["agree"], tot["only"]] == expect and not tot["disjoint"] and not diff)
    print(f"\nCOVERING RECOUNT{'' if mut == 'none' else ' [mutation ' + mut + ']'}: expected {expect}, got "
          f"[{tot['n']}, {tot['agree']}, {tot['only']}], disjoint {tot['disjoint']}: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
