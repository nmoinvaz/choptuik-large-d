"""The surface plots of psi2 and f2 in paper II against a near-critical run of solver/matter/axi_collapse (#1335).

    python3 axi_surface.py PSI2.pdf F2.pdf PROFILE.csv EPS [--mutate=norm|shift]

PSI2.pdf and F2.pdf are figs2/eps075_psi2.pdf and figs2/eps075_f2.pdf in the source of arXiv:2404.15839, and
PROFILE.csv is what axi_families.py wrote for the eps = 0.75 family.  The plots draw eps^-1 e^(0.03 tau) times the
field over xi = r / (u* - u) <= 1 and tau as polylines.  Every line of constant tau starts at xi = 0, where the field
vanishes, so the box and ticks of the plot give its tau, and xi and the value of each of its points.  Over
-1 <= tau <= 2, where the run is still on the critical solution, the best factor between their values and mine must be
1 for psi2 and 1/3 for f2 within 15 %, in three ranges of xi: the paper expands f = sum f_l P_l''(y)
(arXiv:2404.15105), P_2'' = 3, and the f2 here multiplies 1.  --mutate=norm drops the 1/3 and --mutate=shift moves
their tau by 0.4; both must fail.
"""
import csv
import math
import re
import sys
import zlib

import numpy as np

# the box of the plot in the units of the figure: its corners and the ticks of the value axis
X_LEFT, X_PER_TAU, TAU_LEFT, X_PER_XI = 77.5, 188.5 / 16, 14.0, 16.5
Y_ZERO, Y_PER_TAU, Y_PER_XI, Y_PER_VALUE = 111.75, 4.398 / 16, 50.551, 243.0


def lines_of(path):
    with open(path, "rb") as fh:
        data = fh.read()
    body = b""
    for m in re.finditer(rb"stream\r?\n(.*?)endstream", data, re.S):
        try:
            body = max(body, zlib.decompressobj().decompress(m.group(1)), key=len)
        except zlib.error:
            pass
    out = []
    for m in re.finditer(r"((?:-?[\d.]+\s+-?[\d.]+\s+[ml]\s+)+)S", body.decode("latin1")):
        out.append(np.array(re.findall(r"(-?[\d.]+)\s+(-?[\d.]+)\s+[ml]", m.group(1)), float))
    return out


def surface(path):
    """(tau, xi, value) of every line of constant tau."""
    out = []
    for p in lines_of(path):
        x, y = p[:, 0], p[:, 1]
        start = Y_ZERO + (x[0] - X_LEFT) * Y_PER_TAU / X_PER_TAU
        if len(p) < 20 or abs(y[0] - start) > 0.25:
            continue
        tau = TAU_LEFT - (x[0] - X_LEFT) / X_PER_TAU
        xi = (x - x[0]) / X_PER_XI
        if xi.max() > 1.05 or np.any(np.diff(xi) <= 0):
            continue
        out.append((tau, xi, (Y_ZERO + (TAU_LEFT - tau) * Y_PER_TAU - Y_PER_XI * xi - y) / Y_PER_VALUE))
    return sorted(out, key=lambda a: a[0])


def run_of(path, field, eps):
    with open(path, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    mine = {}
    for r in rows:
        mine.setdefault(float(r["tau"]), {})[float(r["x"])] = float(r[field])
    taus = np.array(sorted(mine))
    xs = np.array(sorted({float(r["x"]) for r in rows}))
    table = np.array([[mine[s].get(x, np.nan) for x in xs] for s in taus])

    def value(tau, xi):
        at = np.array([np.interp(tau, taus, table[:, j]) for j in range(len(xs))])
        return (np.interp(xi, np.concatenate([[0], xs]), np.concatenate([[0], at]))
                * math.exp(0.03 * tau) / eps)

    return value


def main():
    mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
    assert mutate in ("", "norm", "shift"), mutate
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(argv) != 4:
        sys.exit(__doc__)
    profile, eps = argv[2], float(argv[3])
    failed = 0
    for path, field, factor in ((argv[0], "psi2", 1.0), (argv[1], "f2", 1.0 if mutate == "norm" else 1 / 3)):
        theirs, value = surface(path), run_of(profile, field, eps)
        if len(theirs) < 100:
            print(f"FAIL {field}: only {len(theirs)} lines of constant tau read from {path}")
            return 1
        for lo, hi in ((0.1, 0.35), (0.35, 0.65), (0.65, 1.0)):
            a, b = [], []
            for tau, xi, z in theirs:
                if -1.0 <= tau <= 2.0:
                    mine = value(tau + (0.4 if mutate == "shift" else 0.0), xi)
                    use = (xi > lo) & (xi <= hi) & np.isfinite(mine)
                    a += list(z[use])
                    b += list(mine[use])
            a, b = np.array(a), np.array(b)
            k = float(a @ b / (b @ b))
            ok = len(a) > 100 and abs(k / factor - 1) < 0.15
            failed += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {field}, xi {lo} to {hi}: {len(a)} points, theirs = {k:.3f} x mine "
                  f"(expected {factor:.3f}), correlation {np.corrcoef(a, b)[0, 1]:.3f}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
