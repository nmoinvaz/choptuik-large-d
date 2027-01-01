#!/usr/bin/env python3
"""center_rate.py: how fast the field at the center changes between two reversals, solutions 1 to 6 at D = 4, and the rule for the end of the light rings on solutions 5 and 6 (notes/CORE_RINGS.md, section 7; #1335).

    center_rate.py [--write] [--check] [--mutate=norm|half|slope]   F = sqrt2 |d phi/d ln T| of solution_harmonics.csv over half a period: the two peaks, the least rate between them, the mean,
                                                                    and h s at D = 4, h the half period and s the steepest slope of sqrt V in the steady core of the mean rate (core_rings.py).
                                                                    --check: the mean of solution 1 to 4 against core_rings_slopes.csv where D = 4 is stored, the least rate above
                                                                    sqrt(8/(10 - D)) for all six, and center_rate.csv current; exit 1 on a miss"""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), ""); ARGV, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, str(HERE))
import core_rings as C  # noqa: E402
import numpy as np  # noqa: E402

N, CRITICAL = 4000, math.sqrt(8 / 6)


def rates():
    q = [r for r in csv.DictReader(l for l in open(HERE / "solution_harmonics.csv") if l[0] != "#")]
    for k in "123456":
        c = [(int(r["n"]), float(r["cos_part"]), float(r["sin_part"])) for r in q if r["solution"] == k and r["function"] == "center"]; P = float(next(r["period"] for r in q if r["solution"] == k)); w = 2 * math.pi / P
        s = np.arange(N) * P / 2 / N; F = (1 if MUT == "norm" else math.sqrt(2)) * sum(n * w * (b * np.cos(n * w * s) - a * np.sin(n * w * s)) for n, a, b in c)
        z = int(np.argmin(np.abs(F))); G = np.abs(np.roll(F, -z)); top = [i for i in range(1, N - 1) if G[i] > G[i - 1] and G[i] >= G[i + 1]]; low = top[0] + int(np.argmin(G[top[0]:top[-1] + 1])); mean = float(G.mean())
        l, _, _, _, slope = C.core(mean, 4.0, 8.0); steep = float(np.where(l > -2.5, slope, -np.inf).max())
        yield dict(solution=k, half_period=f"{P / 2:.6f}", first_peak=f"{G[top[0]]:.4f}", least_rate=f"{G[low]:.4f}", least_at=f"{low / N:.3f}", second_peak=f"{G[top[-1]]:.4f}", mean_rate=f"{mean:.4f}", h_s=f"{P / (4 if MUT == 'half' else 2) * steep * (0.9 if MUT == 'slope' else 1):.3f}")


def main():
    R = list(rates()); text = ",".join(R[0]) + "\n" + "".join(",".join(r.values()) + "\n" for r in R); print(text, end="")
    if "--write" in ARGV: (HERE / "center_rate.csv").write_text(text)
    if "--check" not in ARGV and not MUT: return 0
    old = {r["solution"]: r for r in csv.DictReader(open(HERE / "core_rings_slopes.csv")) if float(r["D"]) == 4}; bad = 0
    far = max(max(abs(float(r["mean_rate"]) / float(old[r["solution"]]["mean_rate"]) - 1), abs(float(r["h_s"]) / (float(old[r["solution"]]["half_period"]) * float(old[r["solution"]]["core_slope"])) - 1)) for r in R if r["solution"] in old)
    for name, ok in ((f"mean rate and h s of solutions {' '.join(sorted(old))} against core_rings_slopes.csv: {far:.1e}", bool(old) and far < 2e-3), ("the least rate stays above %.4f" % CRITICAL, all(float(r["least_rate"]) > CRITICAL for r in R)), ("center_rate.csv is current", (HERE / "center_rate.csv").read_text() == text)):
        bad += not ok; print("ok  " if ok else "FAIL", name)
    print("PASS" if not bad else "FAIL"); return bool(bad)


if __name__ == "__main__":
    sys.exit(main())
