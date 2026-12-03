#!/usr/bin/env python3
"""#1163 step 3: the outers a far point started at P would skip, by the rule posted with step 2's criteria, and the stored
seconds they cost.

    python3 -I step3.py LOGDIR OUT.csv STEPS.csv [STEPS.csv ...]
    python3 -I step3.py --selftest

LOGDIR holds the far points' tails at `I1098-mm5/ladder/D20000/{tail,tail_nk}/release_ls.jsonl` and `.../D50000/tail/...`
(the raw-data repository's files). STEPS.csv are step_table.py's `_steps.csv` of stages B and C.

Rule, per D, with r = P's dh13 / T's dh13: (i) |r - 1| <= 1% and dDelta of T's sign: the outers stay, saving 0; (ii) r <=
1/100: the T-sized outers (dh within 1e-3 of T's) fall away and their stored seconds are saved; (iii) otherwise: no
estimate. Case (ii)'s saving charges P's own outer 0 nothing, so it is an upper bound. The lower figure charges that outer
at the multiple of its NK.step that T's first stored outer cost: (stored s of outer 0 / T's step s) x P's step s. That
multiple is an assumption, since the stored outer may include a preconditioner formation.
--selftest runs the rule on planted rows: P = T must give (i) with saving 0, P = 0.5 T no estimate, P = 1e-3 T case (ii);
exit 2 if one is wrong.
"""
import csv
import json
import os
import sys

STORED = {20000: [("tail", "I1098-mm5/ladder/D20000/tail/release_ls.jsonl"),
                  ("tail_nk", "I1098-mm5/ladder/D20000/tail_nk/release_ls.jsonl")],
          50000: [("tail", "I1098-mm5/ladder/D50000/tail/release_ls.jsonl")]}


def outers(path):
    out = []
    for line in open(path):
        line = line.strip()
        if line:
            r = json.loads(line)
            if r.get("harm") == 13 and r.get("outer") is not None:
                out.append(r)
    return out


def rule(rP, rT, bar=0.01):
    """case of the posted rule from P's and T's (dh13, dDelta)"""
    r = rP[0] / rT[0]
    if abs(r - 1) <= bar and rP[1] * rT[1] > 0:
        return "i", r
    if r <= 1 / 100:
        return "ii", r
    return "iii", r


def estimate(stored, T, P):
    """stored: [(run, record)] in order; T, P: dicts dh, dDelta, step_s"""
    case, r = rule((P["dh"], P["dDelta"]), (T["dh"], T["dDelta"]))
    total = sum(x["s"] for _, x in stored if x.get("s"))
    tsized = [(n, x) for n, x in stored if x.get("s") and abs(x["dh"] / T["dh"] - 1) <= 1e-3]
    upper = sum(x["s"] for _, x in tsized) if case == "ii" else 0.0
    mult = tsized[0][1]["s"] / T["step_s"] if tsized else None
    p0 = mult * P["step_s"] if (mult and case == "ii") else None
    lower = upper - p0 if p0 is not None else None
    return dict(case=case, ratio=r, total=total, n_tsized=len(tsized), saving_upper=upper, mult=mult, p_outer0=p0,
                saving_lower=lower)


def selftest():
    st = [("a", dict(dh=1.0, dDelta=-1.0, s=100.0)), ("b", dict(dh=1.0, dDelta=1.0, s=90.0)),
          ("c", dict(dh=1e-7, dDelta=1e-9, s=60.0))]
    T = dict(dh=1.0, dDelta=-1.0, step_s=30.0)
    ok = True
    for f, want in ((1.0, "i"), (0.5, "iii"), (1e-3, "ii")):
        P = dict(dh=f, dDelta=-1.0, step_s=20.0)
        e = estimate(st, T, P)
        good = e["case"] == want and (e["saving_upper"] == (190.0 if want == "ii" else 0.0))
        ok &= good
        print(f"planted P = {f} T: case {e['case']} (want {want}), saving {e['saving_upper']}, " + ("ok" if good else "WRONG"))
    P = dict(dh=1.0, dDelta=1.0, step_s=20.0)
    e = estimate(st, T, P)
    good = e["case"] != "i"
    ok &= good
    print(f"planted P = T with dDelta flipped: case {e['case']} (must not be i), " + ("ok" if good else "WRONG"))
    return 0 if ok else 2


def main():
    if "--selftest" in sys.argv:
        return selftest()
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    logdir, out = sys.argv[1], sys.argv[2]
    rows = {r["state"]: r for p in sys.argv[3:] for r in csv.DictReader(open(p))}
    res = []
    for D, files in STORED.items():
        T, P = rows.get(f"T{D}"), rows.get(f"P{D}")
        if not (T and P):
            continue
        stored = [(n, x) for n, f in files for x in outers(os.path.join(logdir, f))]
        # a final check has no seconds; keep the steps taken
        mk = lambda r: dict(dh=float(r["dh13"]), dDelta=float(r["dDelta"]), step_s=float(r["step_s"]))
        e = estimate(stored, mk(T), mk(P))
        e["D"] = D
        e["stored_outers"] = "; ".join(f"{n} {x['outer']}: {x['s']}" for n, x in stored if x.get("s"))
        res.append(e)
    keys = ["D", "case", "ratio", "total", "n_tsized", "saving_upper", "mult", "p_outer0", "saving_lower", "stored_outers"]
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows({k: e[k] for k in keys} for e in res)
    print("| D | case | P/T dh13 | stored s | T-sized outers | saving, rule (upper) | multiple | P outer 0 s | saving, P outer 0 charged |")
    print("|---|---|---|---|---|---|---|---|---|")
    for e in res:
        f = lambda v, fmt: "" if v is None else format(v, fmt)
        print(f"| {e['D']} | {e['case']} | {e['ratio']:.4g} | {e['total']:.1f} | {e['n_tsized']} | {e['saving_upper']:.1f} "
              f"({e['saving_upper'] / e['total']:.0%}) | {f(e['mult'], '.3f')} | {f(e['p_outer0'], '.0f')} | "
              f"{f(e['saving_lower'], '.0f')} ({f(e['saving_lower'] / e['total'] if e['saving_lower'] is not None else None, '.0%')}) |")
    return 0


if __name__ == "__main__":
    sys.exit(main())
