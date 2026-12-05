#!/usr/bin/env python3
"""Checks of a ladder point's record (#1098), recomputed from the release logs and the record's own fields. Standard
library only. Written apart from ladder_record.py; the two share the definition of err_tail and nothing else.

    ladder_record_check.py check RECORD.jsonl --logs=L1,L2 --kstar_json=K.json [--err_tail_max=2e-26]
    ladder_record_check.py compare A.jsonl B.jsonl [--ignore=key,key]

check: the record's state is release_ls_h<kst>_D*.npz, kst the harmonic in its name. Against the logs (in the order run):
  err_tail below the bar; err_tail recomputed (the pending dDelta of each harmonic released after its own steps once, each
  run of harmonics released at once once at its largest, a harmonic above kst by its first record in the last log that has
  one, plus the geometric remainder from the last two harmonics with a change); F_final the F of kst's last record;
  Delta the last accepted step's at or below kst; err_resid the k* stage's bound_after; err_sum the sum of the terms.
  Exit 1 when one fails.
compare: every key of the two records that differs, exit 1 when any does."""
import json
import re
import sys

TERMS = ("err_resid", "err_tail", "err_xcheck_horizon", "err_xcheck_M", "err_xcheck_machine", "err_xcheck_kernel",
         "err_steps", "err_ks", "err_kc", "err_kt", "err_arith")


def args():
    kw = {}
    for a in sys.argv[2:]:
        if a.startswith("--") and "=" in a:
            k, v = a[2:].split("=", 1)
            kw[k] = v
    return kw, [a for a in sys.argv[2:] if not a.startswith("--")]


def lines(path):
    with open(path) as fh:
        return [json.loads(x) for x in fh if x.strip()]


def close(a, b, rel):
    return abs(a - b) <= rel * max(abs(a), abs(b))


def check(rec, logs, kj, bar):
    m = re.match(r"release_ls_h(\d+)_", rec["state"])
    kst = int(m.group(1))
    out = []

    def add(name, ok, text):
        out.append((name, ok, text))

    add("err_tail bar", rec["err_tail"] < bar, f"err_tail {rec['err_tail']:.4e} against {bar:.1e}")

    # pending terms, harmonic by harmonic, in the order of the harmonics
    below, above, stepped = {}, {}, set()
    for recs in logs:
        first = set()
        for r in recs:
            k = r["harm"]
            if k > kst:
                if k not in first:
                    first.add(k)
                    above[k] = abs(r["dDelta_full"])
                continue
            if r.get("accepted") and "Delta" in r:
                stepped.add(k)
            if r.get("done"):
                below[k] = abs(r.get("dDelta_full") or 0.0)
    # a harmonic above kst in an earlier log only is replaced by the last log's record; one the last log lacks keeps its own
    pend = {**below, **above}
    terms, run = [], []
    for k in sorted(pend):
        if k in stepped:
            if run:
                terms.append(max(run))
                run = []
            terms.append(pend[k])
        else:
            run.append(pend[k])
    if run:
        terms.append(max(run))
    pend_sum = sum(terms)
    ch = [(int(k[1:]), v["change"]) for k, v in rec["per_harmonic"].items() if v["change"] != 0.0]
    rem = 0.0
    if len(ch) >= 2 and abs(ch[-1][1]) < abs(ch[-2][1]):
        c1, c2 = abs(ch[-2][1]), abs(ch[-1][1])
        rem = c2 * (c2 / c1) / (1 - c2 / c1)
    add("err_tail recomputed", close(rec["err_tail"], pend_sum + rem, 1e-9),
        f"record {rec['err_tail']:.6e}, logs {pend_sum + rem:.6e} = pending {pend_sum:.4e} + remainder {rem:.4e}"
        + (f" (above h{kst}: " + ", ".join(f"h{k} {v:.3e}" for k, v in sorted(above.items())) + ")" if above else ""))

    own = [r for recs in logs for r in recs if r["harm"] == kst]
    last = own[-1]
    F = last.get("F_new", last.get("F")) if not last.get("done") else last["F"]
    add("F_final", rec["F_final"] == F, f"record {rec['F_final']:.6e}, h{kst}'s last record {F:.6e}")
    acc = [r["Delta"] for recs in logs for r in recs if r.get("accepted") and "Delta" in r and r["harm"] <= kst]
    add("Delta", rec["Delta"] == acc[-1], f"record {rec['Delta']}, last accepted step {acc[-1]}")
    if kj.get("reconv"):
        add("err_resid", rec["err_resid"] == kj["bound_after"], f"record {rec['err_resid']:.6e}, kstar.json {kj['bound_after']:.6e}")
    have = [rec[t] for t in TERMS if rec.get(t) is not None]
    add("err_sum", close(rec["err_sum"], sum(have), 1e-12), f"record {rec['err_sum']:.6e}, {len(have)} terms sum {sum(have):.6e}")
    return out


def main():
    mode = sys.argv[1]
    kw, pos = args()
    if mode == "compare":
        a, b = (lines(p)[-1] for p in pos[:2])
        ig = set(kw.get("ignore", "").split(","))
        keys = sorted((set(a) | set(b)) - ig)
        bad = [k for k in keys if a.get(k, "<absent>") != b.get(k, "<absent>")]
        for k in bad:
            print(f"DIFFERS {k}: {str(a.get(k, '<absent>'))[:90]} | {str(b.get(k, '<absent>'))[:90]}")
        print(f"compare: {len(keys)} keys, {len(bad)} differ" + (f" ({len(ig - {''})} ignored)" if ig - {""} else ""))
        return 1 if bad else 0
    rec = lines(pos[0])[-1]
    logs = [lines(p) for p in kw["logs"].split(",")]
    kj = json.load(open(kw["kstar_json"]))
    res = check(rec, logs, kj, float(kw.get("err_tail_max", "2e-26")))
    for name, ok, text in res:
        print(f"{'pass' if ok else 'FAIL'}  {name}: {text}")
    n = sum(not ok for _, ok, _ in res)
    print(f"check: {len(res)} checks, {n} failed")
    return 1 if n else 0


if __name__ == "__main__":
    sys.exit(main())
