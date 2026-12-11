#!/usr/bin/env python3
"""#1162 step 4: what a far point's tail does, and how far its start is from its answer.

    python3 -I work.py --raw=../../../choptuik-large-d-raw-i1162 [--out=work] [--mutate=drop]

Checks W1-W4 are those posted on #1162 before the run (comment 7371370268). Tails: the h13 release_ls of D 10000, 20000
(I1098-mac-a/ladder_records) and D 32000, 50000 (I1162-mac/states/D*_tail). Writes <out>_tails.csv (one row per outer step),
<out>_start.csv (the start's distance from the released state, one row per D and block), <out>_vs_fit.csv (that distance beside
step 3's error of the extrapolated state), <out>_stages.csv (seconds). Exit 0 if W1 holds and W2's control fires in every block;
W3 and W4 are findings. --mutate=drop removes D 32000's outer 1 record from the jsonl before W1 compares it with the log.
"""
import csv
import json
import os
import re
import sys

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as cm  # noqa: E402
import fit  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
LADDER = os.path.join("I1098-mac-a", "ladder_records")
TAILS = os.path.join("I1162-mac", "states")
CLOSE = re.compile(r"^  h(\d+) outer (\d+): target \|F\| .* \(([0-9.]+) s\)$")
TARGET = re.compile(r"^    h(\d+) outer (\d+): target \|F\| [^ ]+, harmonic-\d+ step [^ ]+ \(([0-9.]+) s\)$")
EQUAL = 1e-5  # W1's equal-step bound, relative
CROSS = 10  # W2's control: the wrong state must be at least this many times farther

# tail name -> dict(jsonl files in outer order (outer numbers renumbered per file), start, released, log)
TAIL_SPEC = [
    dict(D="10000.0", jsonl=[(os.path.join(LADDER, "D10000", "tail_release_ls.jsonl"), 0)],
         start=os.path.join(LADDER, "D10000", "start.npz"),
         released=os.path.join(LADDER, "D10000", "release_ls_h23_D10000.0000.npz"), log=None, note="released = h23"),
    dict(D="20000.0", jsonl=[(os.path.join(LADDER, "D20000", "tail_release_ls.jsonl"), 0),
                             (os.path.join(LADDER, "D20000", "tail_nk_release_ls.jsonl"), 1)],
         start=os.path.join(LADDER, "D20000", "start.npz"),
         released=os.path.join(LADDER, "D20000", "release_ls_h23_D20000.0000.npz"), log=None,
         note="released = h23; outer 0 from tail_release_ls.jsonl, the rest from tail_nk_release_ls.jsonl (outer numbers +1)"),
    dict(D="32000.0", jsonl=[(os.path.join(TAILS, "D32000_tail", "release_ls.jsonl"), 0)],
         start=os.path.join(TAILS, "D32000_tail", "h13_M48.npz"),
         released=os.path.join(TAILS, "D32000_tail", "release_ls_h13_D32000.0000.npz"),
         log=os.path.join(TAILS, "D32000_tail", "rls.log"), note="start = h13_M48.npz, before the held-harmonic patch"),
    dict(D="50000.0", jsonl=[(os.path.join(TAILS, "D50000_tail", "release_ls.jsonl"), 0)],
         start=os.path.join(TAILS, "D50000_tail", "h13_M48.npz"),
         released=os.path.join(TAILS, "D50000_tail", "release_ls_h13_D50000.0000.npz"),
         log=os.path.join(TAILS, "D50000_tail", "rls.log"), note="start = h13_M48.npz, before the held-harmonic patch"),
]
FITS = [("50000.0", "issue", 2), ("50000.0", "issue", 1), ("32000.0", "issue", 1)]


def opt(name, default=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{name}="):
            return a.split("=", 1)[1]
    return default


def read_jsonl(path, shift):
    out = []
    for line in open(path):
        r = json.loads(line)
        out.append(dict(harm=r["harm"], outer=r["outer"] + (shift if r["harm"] == 13 else 0), F=r["F"], dh=r["dh"],
                        dDelta=r["dDelta_full"], s=r.get("s"), utc=r.get("utc"), Delta=r.get("Delta")))
    return out


def read_log(path):
    close, target = {}, {}
    for line in open(path):
        line = line.rstrip("\n")
        m = CLOSE.match(line)
        if m:
            close[(int(m.group(1)), int(m.group(2)))] = float(m.group(3))
        m = TARGET.match(line)
        if m:
            target[(int(m.group(1)), int(m.group(2)))] = float(m.group(3))
    return close, target


def load_state(raw, rel, D_str):
    s = dict(path=os.path.join(raw, rel), D_str=D_str, h=17, n=mp.mpf(D_str) - 2)
    parts, meta, z = cm.read(s)
    M, K = int(meta["M"]), len(meta["nodes"])
    s.update(meta=meta, M=M, K=K, z=z, y=cm.scale(z, s["n"], M, K), parts=parts)
    return s


def maxabs(v):
    return max(abs(x) for x in v)


def dist(a, b, names, g):
    """name -> (max |a - b|, that over b's block maximum), a the start and b the released state"""
    out = {}
    for name in names:
        T, V = fit.values(b, name, g), fit.values(a, name, g)
        e = maxabs([x - t for x, t in zip(V, T)])
        out[name] = (e, e / maxabs(T))
    return out


def fnum(x, d=6):
    return mp.nstr(x, d) if isinstance(x, mp.mpf) else f"{x:.{d}g}"


def main():
    mp.mp.dps = cm.DPS
    raw = opt("raw")
    out = opt("out", "work")
    mutate = opt("mutate")
    if raw is None:
        raise SystemExit(__doc__)
    bad = False

    # W1: outer steps and seconds, jsonl against the log
    tail_rows, w1 = [], []
    pattern = []
    stage_rows = []
    for sp in TAIL_SPEC:
        recs = []
        for rel, shift in sp["jsonl"]:
            recs += read_jsonl(os.path.join(raw, rel), shift)
        if mutate == "drop" and sp["D"] == "32000.0":
            recs = [r for r in recs if not (r["harm"] == 13 and r["outer"] == 1)]
        close, target = read_log(os.path.join(raw, sp["log"])) if sp["log"] else ({}, {})
        for i, r in enumerate(recs):
            nxt = recs[i + 1] if i + 1 < len(recs) and recs[i + 1]["harm"] == r["harm"] else None
            row = dict(D=sp["D"][:-2], harm=r["harm"], outer=r["outer"], F=fnum(r["F"], 4),
                       F_after=fnum(nxt["F"], 4) if nxt and r["s"] is not None else "",
                       F_ratio=fnum(nxt["F"] / r["F"], 3) if nxt and r["s"] is not None else "",
                       dh=fnum(r["dh"], 8), dDelta=fnum(r["dDelta"], 5), s=r["s"] if r["s"] is not None else "",
                       log_s="", agree="", step_or_check="step" if r["s"] is not None else "check")
            if sp["log"]:
                key = (r["harm"], r["outer"])
                if r["s"] is not None:
                    ls = close.get(key)
                    row["log_s"] = ls if ls is not None else ""
                    ok = ls is not None and abs(ls - r["s"]) <= 1
                else:
                    ls = target.get(key)
                    row["log_s"] = ls if ls is not None else ""
                    ok = ls is not None
                row["agree"] = int(ok)
                w1.append(ok)
            tail_rows.append(row)
        if sp["log"]:
            n_jsonl = sum(1 for r in recs if r["s"] is not None)
            n_log = sum(1 for k in close)
            w1.append(n_jsonl == n_log)
            pattern.append((sp["D"][:-2], n_jsonl, n_log))
        h13 = [r for r in recs if r["harm"] == 13]
        if len(h13) >= 2:
            a, b = h13[0], h13[1]
            rel = abs(b["dh"] / a["dh"] - 1)
            flip = a["dDelta"] * b["dDelta"] < 0
            stage_rows.append(dict(D=sp["D"][:-2], what="outer 0 and 1", dh0=fnum(a["dh"], 8), dh1=fnum(b["dh"], 8),
                                   rel_diff=fnum(rel, 3), dDelta0=fnum(a["dDelta"], 5), dDelta1=fnum(b["dDelta"], 5),
                                   equal_and_flipped=int(rel <= EQUAL and flip)))
        for h in sorted({r["harm"] for r in recs}):
            hr = [r for r in recs if r["harm"] == h]
            steps = [r["s"] for r in hr if r["s"] is not None]
            chk = [r for r in hr if r["s"] is None]
            cs = target.get((h, chk[0]["outer"])) if chk and sp["log"] else None
            sp.setdefault("stage", []).append(dict(harm=h, n=len(steps), steps_s=sum(steps), check_s=cs,
                                                   released=bool(chk) and abs(chk[0]["dh"]) < 1e-30))
    print("W1: outer steps and seconds, release_ls.jsonl against rls.log")
    for D, nj, nl in pattern:
        print(f"  D {D}: {nj} timed steps in the jsonl, {nl} closing lines in the log")
    nok, nall = sum(w1), len(w1)
    print(f"  {nok} of {nall} comparisons agree (seconds within 1 s; check seconds present; step counts equal)")
    eq = [r for r in stage_rows if "equal_and_flipped" in r]
    for r in eq:
        print(f"  D {r['D']}: outer 0 step {r['dh0']}, outer 1 step {r['dh1']}, relative difference {r['rel_diff']}, "
              f"dDelta {r['dDelta0']} then {r['dDelta1']}: equal and flipped {'yes' if r['equal_and_flipped'] else 'NO'}")
    if nok != nall:
        bad = True
        print("  W1 FAIL")

    # W2: the start's distance from its released state
    states = {}
    for sp in TAIL_SPEC:
        states[sp["D"]] = (load_state(raw, sp["start"], sp["D"]), load_state(raw, sp["released"], sp["D"]))
    allS = [x for pair in states.values() for x in pair]
    fit.add_harmonics(allS)
    M, K = allS[0]["M"], allS[0]["K"]
    g = fit.block_slices(M, K)
    names = fit.block_names(M, K, 17, with_x=True)
    start_rows, dd = [], {}
    for sp in TAIL_SPEC:
        a, b = states[sp["D"]]
        dd[sp["D"]] = dist(a, b, names, g)
    cross = {}
    for D, (a, _) in states.items():
        for D2, (_, b2) in states.items():
            if D2 != D:
                cross[(D, D2)] = dist(a, b2, names, g)
    ctrl_ok, ctrl_min = True, {}
    for sp in TAIL_SPEC:
        D = sp["D"]
        for name in names:
            e, er = dd[D][name]
            ratios = [cross[(D, D2)][name][0] / e for (D1, D2) in cross if D1 == D and e > 0]
            r = min(ratios) if ratios else None
            judged = not (name.startswith("p1_k") and int(name[4:]) >= 13) and e > 0
            fired = None if not judged else (r >= CROSS)
            if judged:
                ctrl_min.setdefault(name, []).append(r)
                if not fired:
                    ctrl_ok = False
            note = ""
            if name.startswith("p1_k") and int(name[4:]) >= 13:
                note = "start's harmonics 13-21 are patched values (D 10000, 20000) or M 32's (D 32000, 50000): not the tail's start" \
                    if D in ("32000.0", "50000.0") else "start's harmonics 13-21 are patched values; released state is h23"
            if e == 0:
                note = "identical in start and released state: not judged"
            start_rows.append(dict(D=D[:-2], block=name, err_abs=fnum(e, 6), err_rel=fnum(er, 6),
                                   control_min_ratio=fnum(r, 4) if r is not None else "",
                                   control_fired="" if fired is None else int(fired), note=note))
    print("\nW2: start to released state, block's largest absolute and relative error (judged: k <= 11 and the other blocks)")
    print(f"{'block':>7s} " + " ".join(f"{'D ' + sp['D'][:-2]:>10s}" for sp in TAIL_SPEC) + "    control min ratio")
    for name in names:
        cells, cm_ = [], []
        for sp in TAIL_SPEC:
            row = next(r for r in start_rows if r["D"] == sp["D"][:-2] and r["block"] == name)
            cells.append(f"{float(row['err_rel']):10.2e}")
            if row["control_min_ratio"]:
                cm_.append(float(row["control_min_ratio"]))
        print(f"{name:>7s} " + " ".join(cells) + (f"    {min(cm_):.3g}" if cm_ else "    -"))
    print(f"  control (the start against another tail's released state) at least {CROSS}x farther in every judged block: "
          f"{'yes' if ctrl_ok else 'NO'}")
    if not ctrl_ok:
        bad = True

    # W3 and W4: the extrapolated state's error beside the start's distance
    he = {(r["target"], r["set"], int(r["deg"]), r["block"]): r for r in csv.DictReader(open(os.path.join(HERE, "heldout.csv")))}
    hp1 = {(r["target"], r["set"], int(r["deg"]), int(r["harmonic"])): r
           for r in csv.DictReader(open(os.path.join(HERE, "heldout_p1.csv")))}
    fit_rows = []
    print("\nW3: extrapolated state's error against the start's distance, same measure")
    for tD, variant, deg in FITS:
        better, worse, notpred = [], [], []
        for name in names:
            if name.startswith("p1_k"):
                k = int(name[4:])
                r = hp1.get((tD, variant, deg, k))
            else:
                r = he.get((tD, variant, deg, name))
            if r is None or not r.get("err_rel"):
                notpred.append(name)
                continue
            e_fit = float(r["err_rel"])
            row = next(x for x in start_rows if x["D"] == tD[:-2] and x["block"] == name)
            e_st = float(row["err_rel"])
            judged = not (name.startswith("p1_k") and int(name[4:]) >= 13) and e_st > 0
            fit_rows.append(dict(target=tD[:-2], set=variant, deg=deg, block=name, start_rel=row["err_rel"],
                                 fit_rel=r["err_rel"], start_over_fit=fnum(e_st / e_fit, 4) if e_fit > 0 else "",
                                 fit_closer=int(e_fit < e_st) if judged else "",
                                 judged=int(judged)))
            if judged:
                (better if e_fit < e_st else worse).append((name, e_st / e_fit))
        facs = [f for _, f in better + worse]
        print(f"  D {tD[:-2]} {variant} degree {deg}: prediction closer in {len(better)} of {len(better) + len(worse)} judged blocks; "
              f"start/prediction error from {min(facs):.2e} to {max(facs):.2e}; no prediction: {' '.join(notpred) or '-'}")
        if worse:
            print("     start closer in: " + " ".join(f"{n} ({f:.1e})" for n, f in worse))
    print("\nW4: rule: closer in every judged block -> no more outer steps than the tail")
    for tD, variant, deg in FITS:
        rs = [r for r in fit_rows if r["target"] == tD[:-2] and r["set"] == variant and r["deg"] == deg and r["judged"]]
        ok = all(r["fit_closer"] for r in rs)
        print(f"  D {tD[:-2]} {variant} degree {deg}: {'rule met' if ok else 'rule not met: gives no answer'} "
              f"({sum(r['fit_closer'] for r in rs)} of {len(rs)} judged blocks closer)")

    # stage seconds
    print("\ntail seconds (finished outer steps; the release check where the log gives it)")
    stages = []
    for sp in TAIL_SPEC:
        for st in sp["stage"]:
            tot = st["steps_s"] + (st["check_s"] or 0)
            stages.append(dict(D=sp["D"][:-2], harm=st["harm"], steps=st["n"], steps_s=fnum(st["steps_s"], 7),
                               check_s="" if st["check_s"] is None else fnum(st["check_s"], 7),
                               total_h=fnum(tot / 3600, 4), released=int(st["released"])))
            print(f"  D {sp['D'][:-2]:>6s} h{st['harm']:<2d}: {st['n']} steps {st['steps_s']:9.0f} s, check "
                  f"{('%.0f s' % st['check_s']) if st['check_s'] is not None else 'not logged'}, "
                  f"{tot / 3600:.1f} h{'' if st['check_s'] is not None else ' (steps only)'}")
    sec = list(csv.DictReader(open(os.path.join(os.path.dirname(HERE), "data", "ladder_seconds.csv"))))
    print("\nstages before the M 48 tail, from hp/data/ladder_seconds.csv (D 4628-8000; no such seconds for D 10000 and up)")
    pre = []
    for r in sec:
        if int(r["D"]) >= 4628:
            tot = int(r["seconds"])
            pre.append(dict(D=r["D"], total_h=fnum(tot / 3600, 4), jump_h13_share=fnum((int(r["jump_s"]) + int(r["h13_s"])) / tot, 3),
                            tail_share=fnum(int(r["tail_s"]) / tot, 3), kstar_share=fnum(int(r["kstar_s"]) / tot, 3)))
            print(f"  D {r['D']:>5s}: {tot / 3600:5.1f} h; jump + M 32 releases {int(r['jump_s']) + int(r['h13_s']):6d} s "
                  f"({(int(r['jump_s']) + int(r['h13_s'])) / tot:.0%}), tail {int(r['tail_s']):6d} s ({int(r['tail_s']) / tot:.0%}), "
                  f"k* {int(r['kstar_s']):6d} s ({int(r['kstar_s']) / tot:.0%})")

    def write(path, rows, cols):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, cols)
            w.writeheader()
            w.writerows([{c: r.get(c, "") for c in cols} for r in rows])

    write(f"{out}_tails.csv", tail_rows, ["D", "harm", "outer", "step_or_check", "F", "F_after", "F_ratio", "dh", "dDelta", "s", "log_s", "agree"])
    write(f"{out}_start.csv", start_rows, ["D", "block", "err_abs", "err_rel", "control_min_ratio", "control_fired", "note"])
    write(f"{out}_vs_fit.csv", fit_rows, ["target", "set", "deg", "block", "start_rel", "fit_rel", "start_over_fit", "fit_closer", "judged"])
    write(f"{out}_stages.csv", [dict(r, kind="tail") for r in stages] + [dict(r, kind="pre-tail share") for r in pre] +
          [dict(r, kind="outer 0 and 1") for r in stage_rows],
          ["kind", "D", "harm", "steps", "steps_s", "check_s", "total_h", "released", "jump_h13_share", "tail_share", "kstar_share",
           "what", "dh0", "dh1", "rel_diff", "dDelta0", "dDelta1", "equal_and_flipped"])
    print("\nverdict:", "FAIL" if bad else "W1 holds and W2's control fires in every judged block; W3 and W4 are findings")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
