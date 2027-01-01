#!/usr/bin/env python3
"""aim_fit.py: the approach of a tuned collapse at D 12 to solution 1, from the zeros of solver/matter/data/aim_tune_zeros.csv
(#1331; notes/DECAY_SOLUTION1.md).

    aim_fit.py fit ZEROS.csv [--out=aim_fit.csv --h=1.19456 --rate=RATE --runs=REGEX --floor=1e-5]
    aim_fit.py check [--mutate=floor|ratio]      (planted series through the same code; exit 1 on a miss)

Consecutive zeros of the run lie one half period h = -ln(gap_ratio) apart in -ln T.  A deviation that is a sum of decaying modes
has, per zero, the multiplier exp(rate h) of its slowest mode once the others have died.  The column change_from_last_zero (the
size of the field's change between zeros) is fitted by ln|c_k| = a + k ln m over every window of 4 to 8 consecutive zeros in which
every c_k exceeds FLOOR and before the growing mode takes over (the window ends at the zero where the lo_hi_difference reaches
1e-8 of its last value).  Reported per run and end: the median m over windows and the range of m over windows.  That range is a
spread over fit choices, not an error bar; the tuned bracket fixes when the growing mode takes over, and the floor is where
the runs stop resolving the change (about 1e-6 at J 80).  rate = ln m / h is compared with the slowest settled decaying rate.
data/aim_fit_s1.csv is `aim_fit.py fit solver/matter/data/aim_tune_zeros.csv --rate=-0.976 --runs='^s1_' --out=data/aim_fit_s1.csv`.
check plants c_k = 0.01 m^k + 1e-7 with m = 0.33 and requires the recovered m within 3%; --mutate=floor plants a floor of 1e-4,
--mutate=ratio plants m = 0.5: each must exit 1."""
import csv
import math
import re
import statistics
import sys

FLOOR = 1e-5
MIN_LEN, MAX_LEN = 4, 8


def windows(c, floor):
    """(first, last, m) of every window of MIN_LEN to MAX_LEN consecutive points of c that all exceed floor."""
    out = []
    n = len(c)
    for a in range(n):
        for b in range(a + MIN_LEN - 1, min(n, a + MAX_LEN)):
            seg = c[a:b + 1]
            if min(seg) <= floor:
                break
            ks = range(len(seg))
            ys = [math.log(v) for v in seg]
            kb, yb = sum(ks) / len(seg), sum(ys) / len(seg)
            slope = sum((k - kb) * (y - yb) for k, y in zip(ks, ys)) / sum((k - kb) ** 2 for k in ks)
            out.append((a, b, math.exp(slope)))
    return out


def fit_series(c, floor):
    w = windows(c, floor)
    if not w:
        return None
    ms = [m for _, _, m in w]
    return statistics.median(ms), min(ms), max(ms), len(w)


def read(path, runs):
    by = {}
    for r in csv.DictReader(open(path, newline="")):
        if runs and not re.search(runs, r["run"]):
            continue
        by.setdefault((r["run"], r["end"]), []).append(r)
    return by


def series(rows):
    """(zero, change_from_last_zero) from the zero after the largest change up to where the growing mode takes over."""
    pts = []
    for r in sorted(rows, key=lambda r: int(r["zero"])):
        try:
            v, d = abs(float(r["change_from_last_zero"])), float(r["lo_hi_difference"])
        except ValueError:
            continue
        if not (math.isnan(v) or math.isnan(d)):
            pts.append((int(r["zero"]), v, d))
    if not pts:
        return [], []
    dmax = max(d for _, _, d in pts)
    end = next((i for i, p in enumerate(pts) if p[2] > 1e-8 * dmax), len(pts))
    peak = max(range(end), key=lambda i: pts[i][1]) if end else 0
    return [k for k, _, _ in pts[peak + 1:end]], [v for _, v, _ in pts[peak + 1:end]]


def fit(path, out, h, rate, runs, floor):
    rows = []
    for (run, end), rs in sorted(read(path, runs).items()):
        ks, c = series(rs)
        f = fit_series(c, floor) if len(c) >= MIN_LEN else None
        if f:
            rows.append(dict(run=run, end=end, first=ks[0], last=ks[-1], m=f[0], mlo=f[1], mhi=f[2], windows=f[3]))
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["run", "end", "first_zero", "last_zero", "m_median", "m_min", "m_max", "windows", "rate_median", "rate_min", "rate_max"])
        for r in rows:
            w.writerow([r["run"], r["end"], r["first"], r["last"], f"{r['m']:.4f}", f"{r['mlo']:.4f}", f"{r['mhi']:.4f}", r["windows"],
                        f"{math.log(r['m']) / h:.4f}", f"{math.log(r['mlo']) / h:.4f}", f"{math.log(r['mhi']) / h:.4f}"])
            print(f"{r['run']:<22} {r['end']} zeros {r['first']}-{r['last']}: m {r['m']:.3f} [{r['mlo']:.3f}, {r['mhi']:.3f}] "
                  f"rate {math.log(r['m']) / h:.3f} over {r['windows']} windows")
    if rate is not None:
        print(f"settled rate {rate} gives m = {math.exp(rate * h):.4f} per half period (h = {h})")
    return rows


def check(mutate):
    m = 0.5 if mutate == "ratio" else 0.33
    floor = 1e-4 if mutate == "floor" else 1e-7
    c = [0.01 * m ** k + floor for k in range(14)]
    f = fit_series(c, FLOOR)
    want = 0.33
    ok = f is not None and abs(f[0] - want) <= 0.03 * want
    print(f"aim_fit check: planted {want}, recovered {f[0] if f else None}", "passed" if ok else "FAILED")
    return 0 if ok else 1


def main(argv):
    kw = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    args = [a for a in argv if not a.startswith("--")]
    if len(args) == 2 and args[0] == "fit":
        h = float(kw.get("h", 1.19456))
        fit(args[1], kw.get("out", "aim_fit.csv"), h, float(kw["rate"]) if "rate" in kw else None, kw.get("runs"), float(kw.get("floor", FLOOR)))
    elif args == ["check"]:
        return check(kw.get("mutate", ""))
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
