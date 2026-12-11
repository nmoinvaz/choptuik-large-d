#!/usr/bin/env python3
"""Which far-point harmonics were moved by a Newton step, and which are the patch's own values (#1161).

A stage hK that ends with no accepted step leaves c_K at its held value, the degree-3 fit in 1/n through D 4628, 5555,
6666, 8000 that patch_held2.py wrote. Two tests, sharing only the state files, must agree on every row:
  steps  the stage's release_ls.jsonl has an accepted step (D 32000's h13 is the last stage released so far there);
  patch  |state - patch| / |state| of the (a, b) vector, in sqrt(n) units, is above 1e-25.

    python3 moved_flags.py CSV_K23 CSV_MAIN STATE_D32000_H13 OUT.csv --jsonl=10000:PATH --jsonl=20000:PATH ... [--mutate=perturb]

CSV_K23 is harmonics_vs_D.py's output for the 22 ladder records with --kmax=23; CSV_MAIN supplies D 50000 (k <= 17). The
control --mutate=perturb moves D 10000's held c_15 by 1e-12 of itself; the patch test must then call it moved and the
two tests must disagree, so the run exits 1."""
import csv
import json
import sys

import mpmath as mp

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import harmonics_vs_D as H  # noqa: E402

DPS = 60   # set in main(), so that an import leaves the caller's precision alone
SRC = (4628, 5555, 6666, 8000)
KS = (13, 15, 17, 19, 21)
FAR = (10000, 20000, 32000, 50000)
with mp.workdps(DPS):
    BAR = mp.mpf("1e-25")


def cubic(rows, k, Dt):
    xs = [1 / (mp.mpf(D) - 2) for D in SRC]
    xt = 1 / (mp.mpf(Dt) - 2)
    out = []
    for j in (0, 1):
        v = 0
        for i, D in enumerate(SRC):
            t = rows[(D, k)][j]
            for m in range(len(SRC)):
                if m != i:
                    t *= (xt - xs[m]) / (xs[i] - xs[m])
            v += t
        out.append(v)
    return out


def rel(p, q):
    return mp.sqrt((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2) / mp.sqrt(q[0] ** 2 + q[1] ** 2)


def stepped(path):
    """harm -> an accepted step was taken"""
    out = {}
    for line in open(path):
        if line.strip():
            r = json.loads(line.replace("NaN", "null"))
            out[r["harm"]] = out.get(r["harm"], False) or bool(r.get("accepted"))
    return out


def main():
    mp.mp.dps = DPS
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    csv_k23, csv_main, st32, out = a[:4]
    logs = {int(x.split("=", 1)[1].split(":", 1)[0]): x.split(":", 1)[1] for x in sys.argv[1:] if x.startswith("--jsonl=")}
    mutate = "--mutate=perturb" in sys.argv
    rows = {}
    for f in (csv_k23, csv_main):
        for r in csv.DictReader(open(f)):
            rows.setdefault((int(float(r["D"])), int(r["k"])), (mp.mpf(r["a_k_sqrt_n"]), mp.mpf(r["b_k_sqrt_n"])))
    parts, meta = H.load(st32)
    n = mp.mpf(meta["D_str"]) - 2
    c = H.coeffs(parts, int(meta["M"]), list(KS))
    for k in KS:
        rows[(32000, k)] = (c[k][0] * mp.sqrt(n), c[k][1] * mp.sqrt(n))
    if mutate:
        rows[(10000, 15)] = tuple(x * (1 + mp.mpf("1e-12")) for x in rows[(10000, 15)])
    steps = {D: stepped(p) for D, p in logs.items()}
    bad = 0
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["D", "k", "stage_took_step", "patch_err_rel", "moved_by_patch_test", "tests_agree"])
        for D in FAR:
            for k in KS:
                if (D, k) not in rows:
                    continue
                e = rel(cubic(rows, k, D), rows[(D, k)])
                by_patch = e > BAR
                by_log = steps.get(D, {}).get(k)
                agree = by_log is None or by_log == by_patch
                bad += not agree
                w.writerow([D, k, "" if by_log is None else int(by_log), mp.nstr(e, 6), int(by_patch), int(agree)])
                print(f"D {D:>6} k {k:>2}  step {str(by_log):<5}  |patch-state|/|state| {mp.nstr(e, 4):>10}  "
                      f"{'moved' if by_patch else 'held '}  {'agree' if agree else 'DISAGREE'}")
    print(f"{bad} disagreement(s)")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
