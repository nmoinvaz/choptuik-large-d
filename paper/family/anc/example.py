"""python3 example.py [--mutate=even|cone|radius|period]: print and check the six solutions; exit 1 on a miss."""
import csv, sys
from pathlib import Path
import numpy as np
MUT = "".join(a[9:] for a in sys.argv[1:] if a.startswith("--mutate="))  # each value spoils the data and must fail
PERIOD = (3.4454524022, 7.6963085225, 11.3249723454, 15.0115190519, 18.6881664279, 22.3917254830)  # paper's table
INVERSE_A = (1.63, 2.95, 4.30, 5.70, 7.10, 8.50)  # the same table; a is the rate at which light rays leave the cone
series, period = {}, {}
text = Path(__file__).with_name("solution_harmonics.csv").read_text().splitlines()
for q in csv.DictReader(line for line in text if line[0] != "#"):
    k, name = int(q["solution"]), q["function"]
    scale = {"cone": 1.01, "radius": 0.3}[name] if name == MUT else 1
    period[k] = float(q["period"]) * (1.000001 if MUT == "period" else 1)
    series.setdefault((k, name), []).append((int(q["n"]), scale * float(q["cos_part"]), scale * float(q["sin_part"])))
if MUT == "even": series[1, "center"].append((2, 1e-6, 0.0))

def f(k, name, s, derivative=False):  # the series at s = -ln T, or its derivative in s
    n, a, b = np.array(series[k, name]).T
    w = 2 * np.pi * n / period[k]; x = np.outer(s, w)
    return np.cos(x) @ (w * b) - np.sin(x) @ (w * a) if derivative else np.cos(x) @ a + np.sin(x) @ b
bad = [] if len(period) == 6 else ["FAIL: not six solutions"]
for k, D in sorted(period.items()):
    s, fine = np.arange(512) * D / 1024, np.linspace(0, D, 100000)  # half a period (radius, p, mu repeat); extremes
    R, slope = f(k, "radius", s), f(k, "radius", s) - f(k, "radius", s, True)  # r_c / T and dr_c/dT
    dL = -slope / R  # d ln r_c / ds
    p = f(k, "cone", s, True) / dL  # d phi / d ln r along the cone
    ik = 4j * np.pi / D * np.fft.fftfreq(512, 1 / 512)  # next line: d/ds on half a period, as a matrix
    dds = np.fft.ifft(ik[:, None] * np.fft.fft(np.eye(512), axis=0), axis=0).real
    mu = np.linalg.solve(dds + np.diag((1 + 2 * p**2) * dL), 2 * p**2 * dL)  # mu = 2m/r from the field equation
    a = np.mean(-dL * (1 - 2 * mu) / (1 - mu))
    odd = max(np.abs(f(k, n, s + D / 2) + g * f(k, n, s)).max() for n, g in (("center", 1), ("cone", 1), ("radius", -1)))
    slopes, T = f(k, "radius", fine) - f(k, "radius", fine, True), np.exp(-np.array([0, D / 4, D / 2]))
    print(f"solution {k}: period {D:.10f}, largest |phi| at the center {np.abs(f(k, 'center', fine)).max():.6f}")
    print("    cone radius " + ", ".join(f"{r:.6g} at T = {t:.6g}" for t, r in zip(T, T * f(k, "radius", -np.log(T)))))
    print(f"    dr_c/dT {slopes.min():.4f} to {slopes.max():.2f}, largest 2m/r on cone {mu.max():.5f}, 1/a {1 / a:.5f}")
    checks = {"period as in the paper": abs(D - PERIOD[k - 1]) < 1e-9, "sign change after half a period": odd < 1e-9,
              "dr_c/dT >= 1/2": slopes.min() >= 0.5, "1/a as in the paper": abs(1 / a - INVERSE_A[k - 1]) < 0.0051}
    bad += [f"FAIL solution {k}: {what}" for what, ok in checks.items() if not ok]
print("\n".join(bad) or "all checks passed")
sys.exit(bool(bad))
