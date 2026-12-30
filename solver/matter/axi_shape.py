"""The distortion of a near-critical axisymmetric evolution in similarity variables, from the snapshots of
solver/matter/axi_collapse (#1335).

    python3 axi_shape.py profile SNAP USTAR OUT.csv [--x 0.1,0.2,0.4]
    python3 axi_shape.py rate PROFILE.csv FIELD TAU_LO TAU_HI [--delta 3.445452402]
    python3 axi_shape.py selftest [--mutate=sign|delta]

`profile` interpolates every angular coefficient at the radii r = x (u* - u) and writes one row per snapshot and x,
with tau = -ln(u* - u).  `rate` fits the recurrence of a mode e^(lambda tau) times a part that repeats after half
an echo, v(tau + D) = a v(tau) + b v(tau - D) with D = Delta / 2, over all x at once, and prints kappa and omega of
lambda = kappa + i omega.  The part changes sign after D for the psi fields and keeps it for the f fields.
`selftest` plants kappa = -0.02 and omega = 0.54 under noise, once with each sign, and must get them back;
--mutate=sign fits each with the other sign and --mutate=delta takes a period 10 % off, and both must fail.
"""
import csv
import math
import sys

import numpy as np

DELTA = 3.445452402


def snapshots(path):
    data = np.fromfile(path, dtype="<f8")
    i = 0
    while i + 4 <= len(data):
        u, m, nl, nf = data[i], int(data[i + 1]), int(data[i + 2]), int(data[i + 3])
        i += 4
        if i + m * (1 + nl + nf) > len(data):
            return
        r = data[i:i + m]
        psi = data[i + m:i + m * (1 + nl)].reshape(m, nl)
        f = data[i + m * (1 + nl):i + m * (1 + nl + nf)].reshape(m, nf)
        i += m * (1 + nl + nf)
        yield u, r, psi, f


def at(r, v, x):
    """6-point Lagrange interpolation of the columns of v at x."""
    k = int(np.searchsorted(r, x))
    s = min(max(k - 3, 0), len(r) - 6)
    out = 0
    for j in range(6):
        w = 1.0
        for m in range(6):
            if m != j:
                w *= (x - r[s + m]) / (r[s + j] - r[s + m])
        out = out + w * v[s + j]
    return out


def profile(argv):
    path, ustar, out = argv[0], float(argv[1]), argv[2]
    xs = [float(v) for v in (argv[argv.index("--x") + 1] if "--x" in argv else "0.1,0.2,0.4").split(",")]
    rows, head = [], None
    for u, r, psi, f in snapshots(path):
        if u >= ustar:
            break
        names = [f"psi{2 * k}" for k in range(psi.shape[1])] + [f"f{2 * k + 2}" for k in range(f.shape[1])]
        head = ["tau", "x"] + names
        for x in xs:
            radius = x * (ustar - u)
            if radius > r[-1]:
                continue
            values = list(at(r, psi, radius)) + (list(at(r, f, radius)) if f.shape[1] else [])
            rows.append([f"{-math.log(ustar - u):.6f}", f"{x:g}"] + [f"{v:.9e}" for v in values])
    with open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)
    print(f"{len(rows)} rows")
    return 0


def recurrence(series, lo, hi, half, sign):
    """series: list of (tau, v) per x.  Least squares for v(t + h) = a v(t) + b v(t - h); returns kappa, omega, the
    relative residual and the two roots."""
    rows, rhs = [], []
    for tau, v in series:
        order = np.argsort(tau)
        tau, v = tau[order], v[order]
        for t in np.arange(lo + half, hi - half, 0.05):
            w = [float(np.interp(s, tau, v)) for s in (t - half, t, t + half)]
            # weigh every time alike however the mode has decayed
            size = float(np.max(np.abs(v[(tau >= t - half) & (tau <= t + half)]))) or 1.0
            rows.append([w[1] / size, w[0] / size])
            rhs.append(w[2] / size)
    rows, rhs = np.array(rows), np.array(rhs)
    a, b = np.linalg.lstsq(rows, rhs, rcond=None)[0]
    residual = float(np.linalg.norm(rows @ np.array([a, b]) - rhs) / np.linalg.norm(rhs))
    roots = np.roots([1.0, -a, -b])
    z = sign * roots[np.argmax(roots.imag)]
    return math.log(abs(z)) / half, abs(np.angle(z)) / half, residual, roots


def rate(argv):
    path, field, lo, hi = argv[0], argv[1], float(argv[2]), float(argv[3])
    delta = float(argv[argv.index("--delta") + 1]) if "--delta" in argv else DELTA
    with open(path, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    series = []
    for x in sorted({r["x"] for r in rows}):
        pick = [r for r in rows if r["x"] == x]
        series.append((np.array([float(r["tau"]) for r in pick]), np.array([float(r[field]) for r in pick])))
    kappa, omega, residual, roots = recurrence(series, lo, hi, delta / 2, -1.0 if field.startswith("psi") else 1.0)
    print(f"{field} tau {lo} to {hi}: kappa {kappa:+.4f} omega {omega:.4f} residual {residual:.2e} "
          f"roots {roots[0]:.4f} {roots[1]:.4f}")
    return 0


def selftest(mutate):
    rng = np.random.default_rng(1)
    kappa, omega, half = -0.02, 0.54, DELTA / 2
    failed = 0
    for sign in (-1.0, 1.0):
        series = []
        for x in (0.1, 0.2, 0.4):
            tau = np.arange(2.0, 12.0, 0.05)
            # g(tau + half) = sign * g(tau)
            first = 1.0 if sign < 0 else 2.0
            g = np.cos(first * math.pi * tau / half + x) + 0.3 * np.sin((first + 2) * math.pi * tau / half)
            v = x * x * np.exp(kappa * tau) * np.cos(omega * tau + 0.7) * g
            series.append((tau, v * (1 + 1e-4 * rng.standard_normal(len(tau)))))
        use = half * (1.1 if mutate == "delta" else 1.0)
        fit = -sign if mutate == "sign" else sign
        k, w, residual, _ = recurrence(series, 2.0, 12.0, use, fit)
        ok = abs(k - kappa) < 0.01 and abs(w - omega) < 0.02
        failed += not ok
        print(f"{'ok  ' if ok else 'FAIL'} planted kappa {kappa} omega {omega}, sign {sign:+.0f}: got {k:+.4f} "
              f"{w:.4f}, residual {residual:.1e}")
    return 1 if failed else 0


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "selftest":
        mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
        assert mutate in ("", "sign", "delta"), mutate
        return selftest(mutate)
    if len(sys.argv) > 1 and sys.argv[1] == "profile":
        return profile(sys.argv[2:])
    if len(sys.argv) > 1 and sys.argv[1] == "rate":
        return rate(sys.argv[2:])
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
