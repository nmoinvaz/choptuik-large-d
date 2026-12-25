"""How fast the harmonics of t fall in solved states of the RT shooting solver, against D, and the number of points a lower D
needs.

    python3 solver/rt/rt_shoot_harmonics.py rates STATE.rts ... [--csv=solver/rt/data/rt_harmonics.csv]     (measure)
    python3 solver/rt/rt_shoot_harmonics.py fit [--csv=...] [--D=3.004,3.002,3.001] [--window=3,3.1] [--mutate=swap]

rates: a_m is the largest modulus of harmonic m over all fields and all xi of the state (m + 1/2 counts as m for the
antiperiodic ones). A row of the CSV with the same D and M is replaced, the others are kept. A line through log a_m, m = 8 to 24 (to 3 M / 8 when M < 64), leaving out values below 1e-15, gives
a_m = A e^(-r m); rms is its scatter in log a_m.

fit: from the rows with M >= 64 and D in the window (the largest M at each D), r as a power of D - 3 (log r a line in log(D - 3)) and as its logarithm (r a line in log(D - 3)), both
through all rows. The test: each row is left out in turn and predicted by the rest; for the lowest D that is an extrapolation,
as the forecast is. The error of Delta from the rows with M < 64 against the largest M at their D: it is C (A e^(-r M / 2))^2,
and the forecast uses the largest C and the largest A. The forecast is an extrapolation in D, not a bound. A law that misses
the lowest D by more than 5% is marked rejected; exit 1 when both are (--mutate=swap exchanges the rates of the lowest and the
highest D and must fail).

A law fitted at D 3.05 to 4 was 2.8% low at D 3.02 and 6.2% low at D 3.0051, so the window is near the D asked for. From the
rows down to D 3.0051 the power gave 0.613, 0.606 and 0.600 at D 3.003, 3.00276 and 3.00251, where the states then solved have
0.6147, 0.6085 and 0.6019; the logarithm gave 0.598, 0.590 and 0.581.
"""
import csv
import os
import sys
import numpy as np
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
CSV = os.path.join(HERE, "data", "rt_harmonics.csv")


def spectrum(h, z):
    from rt_shoot import ODD
    M, K = h["M"], len(h["nodes"])
    ph = np.exp(-1j * np.pi * np.arange(M) / M)
    k = np.fft.fftfreq(M, 1 / M)
    a = np.zeros(M // 2 + 1)
    for f, odd in zip(z.sum(axis=0)[:-1].reshape(-1, M), [False, False, True] + ODD * K + [False] * 3 + [True]):
        np.maximum.at(a, np.abs(k + (0.5 if odd else 0)).astype(int), np.abs(np.fft.fft(f * (ph if odd else 1))) / M)
    return a


def rates(paths, out):
    import mpmath as mp
    from rt_shoot import read
    from rt_shoot_table import state
    rows = []
    for p in paths:
        h, z = read(p)
        a = spectrum(h, z)
        m = np.arange(8, 25 if h["M"] >= 64 else 3 * h["M"] // 8 + 1)
        m = m[a[m] > 1e-15]
        c = np.polyfit(m, np.log(a[m]), 1)
        with mp.workdps(50):
            _, M, _, _, v = state(p)
            delta = mp.nstr(4 * mp.pi * v[-1] + 2 * mp.pi * mp.fsum(v[M:2 * M]) / M, 32)
        rows.append(dict(D=repr(h["D"]), M=M, Delta=delta, rate=f"{-c[0]:.4f}", amplitude=f"{np.exp(c[1]):.3f}",
                         rms=f"{np.std(np.log(a[m]) - np.polyval(c, m)):.4f}", harmonics=f"{m[0]}-{m[-1]}",
                         a16=f"{a[16]:.2e}"))
    new = {(float(r["D"]), int(r["M"])) for r in rows}
    if os.path.exists(out):
        with open(out) as f:
            rows += [r for r in csv.DictReader(f) if (float(r["D"]), int(r["M"])) not in new]
    rows.sort(key=lambda r: (float(r["D"]), int(r["M"])))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{out}: {len(rows)} rows")


LAWS = {"power": (np.log, np.exp), "logarithm": (lambda r: r, lambda r: r)}


def law(name, D, r):
    to, back = LAWS[name]
    c = np.polyfit(np.log(D - 3), to(r), 1)
    return lambda d: back(np.polyval(c, np.log(np.asarray(d) - 3)))


def fit(path, ds, window, mutate):
    rows = list(csv.DictReader(open(path)))
    top = [r for r in rows if int(r["M"]) >= 64 and window[0] <= float(r["D"]) <= window[1]
           and int(r["M"]) == max(int(q["M"]) for q in rows if q["D"] == r["D"])]
    D, r, A = (np.array([float(v[k]) for v in top]) for k in ("D", "rate", "amplitude"))
    if mutate == "swap":
        i, j = D.argmin(), D.argmax()
        r[i], r[j] = r[j], r[i]
    C = []
    for v in rows:
        best = max((w for w in rows if w["D"] == v["D"]), key=lambda w: int(w["M"]))
        if int(v["M"]) < int(best["M"]):
            tail = float(best["amplitude"]) * np.exp(-float(best["rate"]) * int(v["M"]) / 2)
            e = abs(float(Decimal(v["Delta"]) - Decimal(best["Delta"])))
            C.append(e / tail ** 2)
            print(f"D {v['D']:6s} M {v['M']}: Delta minus that of M {best['M']} {e:.1e}, A e^(-r M/2) {tail:.1e}, C {C[-1]:.0f}")
    print("\nleft out   measured " + " ".join(f"{n:>10s}" for n in LAWS))
    bad = []
    for i in np.argsort(D):
        keep = np.arange(len(D)) != i
        p = {n: float(law(n, D[keep], r[keep])(D[i])) for n in LAWS}
        print(f"{D[i]:<10g} {r[i]:.4f}   " + " ".join(f"{v:10.4f}" for v in p.values()))
        if i == D.argmin():
            bad = [n for n, v in p.items() if abs(v / r[i] - 1) > 0.05]
    print("\nforecast (extrapolated), the error of Delta at M\nD        law          rate   " + " ".join(f"{m:>8d}" for m in (48, 64, 96, 128)))
    for d in ds:
        for n in LAWS:
            v = float(law(n, D, r)(d))
            print(f"{d:<8g} {n:10s} {v:6.3f}   " + " ".join(f"{max(C) * (A.max() * np.exp(-v * m / 2)) ** 2:8.0e}" for m in (48, 64, 96, 128))
                  + ("   rejected" if n in bad else ""))
    if len(bad) == len(LAWS):
        sys.exit("FAIL: every law misses the lowest D by more than 5%")


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    if pos[:1] == ["rates"] and len(pos) > 1:
        rates(pos[1:], kw.get("csv", CSV))
    elif pos == ["fit"] and kw.get("mutate") in (None, "swap"):
        fit(kw.get("csv", CSV), [float(v) for v in kw.get("D", "3.004,3.002,3.001").split(",")],
            [float(v) for v in kw.get("window", "3,3.1").split(",")], kw.get("mutate"))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
