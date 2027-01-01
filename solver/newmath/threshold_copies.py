#!/usr/bin/env python3
"""threshold_copies.py: Choptuik's solution at D = 4 and two copies of it, one with a little more field and one with a little less, run forward with the full equations (notes/FLOW_PERIOD.md, #1331).

    threshold_copies.py run STATE.txt [--eps=1e-5] [--turns=3.6]     threshold_copies.csv: the largest 2 m / r^(D - 3) in the past light cone of each against tau, the largest difference
                                                                     of the field from that of a run that starts without a bump, and the field at the center
    threshold_copies.py --check [--mutate=rate|swap|center]          the difference grows by e^(lambda Delta / 2) in half a period, lambda = 1/gamma from hp/data/gamma_all.csv; the copy with
                                                                     more field ends near 1 and the other near 0; the field at the center keeps to that of solution 1 within 1 % for three
                                                                     quarters of a period, and its peak is the one of family_fields.csv; exit 1 on a miss

STATE.txt is a solution file of flow_period (solution 1, D = 4, raw I1326-flow-mm5), and the evolution is that of family_referee.py.  A copy starts with eps times a bump of width 0.15 at
xi = 0.4 added to the field, whose own size is about 1.5.  The program's own error grows as the bump does and is 6e-5 after a quarter of a period, so a copy is compared with the run without
a bump, in which the same error grows, and not with the stored solution."""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; OUT = HERE / "threshold_copies.csv"
KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a); ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def run():
    import numpy as np
    sys.path.insert(0, str(HERE)); keep, sys.argv = sys.argv, ["family_referee.py"]
    import family_referee as r
    sys.argv = keep; np.seterr(all="ignore")
    o = r.Saved(ARGS[1]); G = o.grids(16); dt = o.h / o.S; rows = []; eps = float(KW.get("eps", "1e-5"))

    def gravity(g, U):
        e = np.exp(2 * g.C @ (g.X * (g.DB @ U) ** 2)); return float((1 - (g.B @ e) / e).max())
    plain = {}
    for name, e in (("plain", 0.0), ("solution", 0.0), ("more", eps), ("less", -eps)):
        H = o(0, G[0].X) + e * np.exp(-((G[0].X - 0.4) / 0.15) ** 2)
        for step in range(int(float(KW.get("turns", "3.6")) * o.S) + 1):
            j = step % o.S; g = G[j]; ref = (-1) ** (step // o.S) * o(j, g.X)
            if name == "solution": H = ref
            if not np.isfinite(H).all() or abs(H).max() > 40: break
            if name == "plain": plain[step] = H.copy()
            elif name == "solution" or step in plain: rows.append((name, f"{step * dt:.5f}", f"{gravity(g, H):.6f}", "0" if name == "solution" else f"{abs(H - plain[step]).max():.3e}", f"{float(H[int(np.argmin(abs(g.X)))]):.6f}"))
            if name != "solution": H = g.at(g.evolve(H[:, None], dt), G[(j + 1) % o.S].X)[:, 0]
    with open(OUT, "w", newline="") as h: w = csv.writer(h, lineterminator="\n"); w.writerow(["copy", "tau", "gravity", "difference", "center"]); w.writerows(rows)
    print(len(rows), "rows, half period", o.h)


def check():
    mut = KW.get("mutate", ""); R = {}; root = HERE.parents[1]
    for q in csv.DictReader(open(OUT, newline="")): R.setdefault(q["copy"], []).append((float(q["tau"]), float(q["gravity"]), float(q["difference"]), float(q["center"])))
    if mut == "swap": R["more"], R["less"] = R["less"], R["more"]
    half = next(float(q["Delta"]) for q in csv.DictReader(open(root / "hp/data/solutions_all_D.csv", newline="")) if q["solution"] == "1" and q["D"] == "4" and q["best"] == "1") / 2
    lam = 1 / next(float(q["gamma"]) for q in csv.DictReader(open(root / "hp/data/gamma_all.csv", newline="")) if float(q["D"]) == 4) * (1.1 if mut == "rate" else 1); bad = 0
    for name in ("more", "less"):
        at = lambda t: min(R[name], key=lambda q: abs(q[0] - t))[2]; grow = at(2 * half) / at(half); ok = abs(math.log(grow) / (lam * half) - 1) < 0.05; end = R[name][-1][1]; ok &= end > 0.8 if name == "more" else end < 0.01; bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {name}: the difference grows {grow:.1f} times in half a period, e^(lambda Delta/2) = {math.exp(lam * half):.1f}; the largest 2m/r ends at {end:.3f} (tau {R[name][-1][0]:.2f})")
    top = max(float(q["field"]) for q in csv.DictReader(open(HERE / "family_fields.csv", newline="")) if q["solution"] == "1"); own = {q[0]: q[3] * (1.02 if mut == "center" else 1) for q in R["solution"]}
    far = max(abs(q[3] - own[q[0]]) for n in ("more", "less") for q in R[n] if q[0] <= 1.5 * half) / top; peak = max(own.values()) / top - 1; rest = R["less"][-1][3]; ok = far < 0.01 and abs(peak) < 2e-3 and abs(rest) < 0.1; bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} the field at the center: the copies keep to solution 1 within {100 * far:.2f} % of its peak for three quarters of a period; the peak is {peak:+.1e} from that of family_fields.csv; less field ends at {rest:.3f}")
    sys.exit(bool(bad))


if __name__ == "__main__":
    if "--check" in sys.argv: check()
    elif ARGS[:1] == ["run"]: run()
    else: sys.exit(__doc__)
