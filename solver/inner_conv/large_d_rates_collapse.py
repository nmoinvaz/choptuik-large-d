"""Do the squared swings of the lowest pairs of solutions k = 2, 3, ... fall on one curve in s = k/(D - 2) as k grows? Reads
data/large_d_rates_curves.csv and large_d_rates_meet.csv (large_d_rates.py curves, meet). For each s on the grid, the
differences d_k = sq_k - sq_(k+1) of neighbouring solutions and the exponent p of d_k ~ k^-p from the last two of them; and the
zero of each curve, s*_k = k/(D_meet - 2), its steps, and Aitken's delta-squared limit of the last three and of every three in a row.

  large_d_rates_collapse.py            write data/large_d_rates_collapse.csv and print it
  large_d_rates_collapse.py --check    the stored file equals a recomputation; exit 1 if not
  --mutate=swap                        swaps two solutions' curves: --check must exit 1
"""
import csv, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "data"); OUT = os.path.join(DATA, "large_d_rates_collapse.csv")
MUT = next((a.split("=")[1] for a in sys.argv if a.startswith("--mutate=")), "")


def table():
    sq = {}
    for r in csv.DictReader(open(os.path.join(DATA, "large_d_rates_curves.csv"))): sq[int(r["solution"]), round(float(r["s"]), 4)] = float(r["sq"])
    if MUT == "swap":
        for s in {s for (_, s) in sq}: sq[2, s], sq[3, s] = sq[3, s], sq[2, s]
    ks = sorted({k for (k, _) in sq}); out = [["kind", "s_or_k", *[f"k{k}" for k in ks], "exponent_last_two_steps", "limit_estimate"]]
    for s in sorted({s for (_, s) in sq}):
        if abs(s / 0.02 - round(s / 0.02)) > 1e-6: continue
        v = [sq[k, s] for k in ks]; d = [v[i] - v[i + 1] for i in range(len(v) - 1)]
        m = [(ks[i] + ks[i + 1]) / 2 for i in range(len(d))]
        p = math.log(d[-2] / d[-1]) / math.log(m[-1] / m[-2]) if len(d) > 1 and d[-1] * d[-2] > 0 else float("nan")
        lim = v[-1] - d[-1] * d[-1] / (d[-2] - d[-1]) if len(d) > 1 and d[-2] != d[-1] else float("nan")
        out.append(["sq", f"{s:.2f}", *[f"{x:+.6f}" for x in v], f"{p:.2f}", f"{lim:+.6f}"])
    z = {int(r["solution"]): int(r["solution"]) / (float(r["meeting_D"]) - 2) for r in csv.DictReader(open(os.path.join(DATA, "large_d_rates_meet.csv")))}
    if MUT == "swap": z[2], z[3] = z[3], z[2]
    zk = sorted(z)
    if len(zk) > 2:
        a, b, c = (z[k] for k in zk[-3:]); lim = c - (c - b) ** 2 / ((c - b) - (b - a)) if (c - b) != (b - a) else float("nan")
        out.append(["zero_s_star", "-", *[f"{z[k]:.5f}" for k in zk], "-", f"{lim:.5f}"])
        tri = [(lambda a, b, c: c - (c - b) ** 2 / ((c - b) - (b - a)))(*(z[k] for k in zk[i - 2:i + 1])) for i in range(2, len(zk))]
        out.append(["zero_aitken", "-", *["-", "-"] + [f"{x:.5f}" for x in tri], "-", "-"])
        out.append(["zero_steps", "-", *["-"] + [f"{z[zk[i + 1]] - z[zk[i]]:+.5f}" for i in range(len(zk) - 1)], "-", "-"])
    return out, zk


if __name__ == "__main__":
    T, zk = table()
    if "--check" in sys.argv:
        old = list(csv.reader(open(OUT))); new = [[str(x) for x in r] for r in T]
        bad = [i for i, (a, b) in enumerate(zip(old, new)) if a != b] + ([-1] if len(old) != len(new) else [])
        print("FAIL: stored rows differ from the recomputation at rows", bad) if bad else print("PASS: large_d_rates_collapse.csv reproduces")
        sys.exit(1 if bad else 0)
    csv.writer(open(OUT, "w", newline=""), lineterminator="\n").writerows(T)
    for r in T: print(*r, sep="  ")
    print("zero rows list solutions", zk)
