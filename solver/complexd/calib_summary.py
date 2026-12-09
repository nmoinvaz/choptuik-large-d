"""
Summary of the real-axis calibration (#1232, criteria.md A22, A26, I1232-dh370): cost per solve at N 48 and N 64, N 64 against N 48 off
the saved points (N 48 by cubic interpolation, with its control), the N for 1e-4 extrapolated to Re D 3.0 and 2.5, the A22 rate criterion
with its controls, and the stop rule.

usage: calib_summary.py RAWDIR DELTA_ALL.csv [--mutate invert]
RAWDIR is the I1232-dh370 folder. Reads march/march_A_B_real_N48r.jsonl, march/march_A_B_real_N64r.jsonl, the states of branch_err.py.
"""
import argparse, csv, json, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from branch_err import files, delta                       # noqa: E402


def rows(raw, tag):
    return [json.loads(l) for l in open(os.path.join(raw, "march", f"march_A_B_real_{tag}.jsonl"))]


def cubic(xs, ys, x):
    """Lagrange interpolation through the points (xs, ys), evaluated at x"""
    s = 0.0
    for i, xi in enumerate(xs):
        t = ys[i]
        for j, xj in enumerate(xs):
            if j != i:
                t *= (x - xj) / (xi - xj)
        s += t
    return s


def within3(r, rref, invert):
    ok = rref / 3 <= r <= rref * 3
    return (not ok) if invert else ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("raw")
    ap.add_argument("csv")
    ap.add_argument("--mutate", default=None, choices=[None, "invert"])
    a = ap.parse_args()
    inv = a.mutate == "invert"
    dd = {float(r["D"]): float(r["Delta_q0"]) for r in csv.DictReader(open(a.csv)) if r["kind"] == "dd"}

    r48, r64 = rows(a.raw, "N48r"), rows(a.raw, "N64r")
    print("cost per solve (march rows; the refine seconds are in the logs)")
    for name, rr in (("N48", r48), ("N64", r64)):
        ok = [r for r in rr if r["ok"]]
        bad = [r for r in rr if not r["ok"]]
        print(f"  {name}: {len(ok)} ok, {len(bad)} failed; ok seconds min/median/max {min(r['seconds'] for r in ok):.0f}/"
              f"{np.median([r['seconds'] for r in ok]):.0f}/{max(r['seconds'] for r in ok):.0f}; s per iteration (ok) "
              f"{np.median([r['seconds'] / r['iters'] for r in ok]):.1f}; failed seconds {[round(r['seconds']) for r in bad]}")

    print("N 64 against N 48 at the N 64 march points: N 48 = cubic through its four nearest converged points")
    p48 = sorted((r["D_re"], r["Delta_re"]) for r in r48 if r["ok"])
    p48.append((3.75, delta(files(a.raw, 3.75)[1]).real))
    p48.sort()
    p64 = sorted((r["D_re"], r["Delta_re"]) for r in r64 if r["ok"])
    # control: the same interpolation of the N 64 points reproduces one of them (3.684082 from its four neighbours)
    near = sorted(p64, key=lambda p: abs(p[0] - 3.684082))
    D0, v0 = near[0]
    nb = near[1:5]
    ci = cubic([p[0] for p in nb], [p[1] for p in nb], D0)
    ctl = abs(ci - v0)
    print(f"  control (N 64 cubic from four neighbours vs the solve at 3.684082): {ctl:.2e}  (must be well below the N 64 - N 48 change)")
    for D, v in p64:
        if D > 3.7:
            continue
        near = sorted(p48, key=lambda p: abs(p[0] - D))[:4]
        i48 = cubic([p[0] for p in near], [p[1] for p in near], D)
        print(f"  D {D:.6f}  N64 {v:.12f}  N48 interp {i48:.12f}  N64-N48 {v - i48:+.3e}")

    print("A22 rate criterion r = |D48 - D64| / |D32 - D48|; controls")
    rr = {}
    for D in (5.0, 4.0, 3.75):
        n32, n48, n64 = files(a.raw, D)
        v = [delta(p).real for p in (n32, n48, n64)]
        rr[D] = abs(v[1] - v[2]) / abs(v[0] - v[1])
        e = [abs(x - dd[D]) for x in v]
        print(f"  D {D:g}: e32 {e[0]:.2e} e48 {e[1]:.2e} e64 {e[2]:.2e}  r {rr[D]:.3e}")
    print(f"  (a) r(4.0) within a factor 3 of r(3.75) [r(3.5) needs N 64 at 3.5, not reached]: ratio {rr[3.75] / rr[4.0]:.2f} -> "
          f"{'PASS' if within3(rr[4.0], rr[3.75], inv) else 'FAIL'}{' (mutation invert)' if inv else ''}")
    print(f"  (a') r(5) within a factor 3 of r(4.0): ratio {rr[4.0] / rr[5.0]:.2f} -> "
          f"{'PASS' if within3(rr[5.0], rr[4.0], inv) else 'FAIL'}{' (mutation invert)' if inv else ''}")

    print("N for e = 1e-4 from the (48, 64) pair: e = A exp(-b N)")
    Ns = {}
    for D in (4.0, 3.75):
        n32, n48, n64 = files(a.raw, D)
        e48, e64 = (abs(delta(p).real - dd[D]) for p in (n48, n64))
        b = math.log(e48 / e64) / 16
        Ns[D] = 64 + math.log(e64 / 1e-4) / b
        print(f"  D {D:g}: b {b:.3f}  N(1e-4) {Ns[D]:.1f}")
    n32, n48, _ = files(a.raw, 3.5)
    e32, e48 = (abs(delta(p).real - dd[3.5]) for p in (n32, n48))
    b = math.log(e32 / e48) / 16
    N35 = 48 + math.log(e48 / 1e-4) / b
    print(f"  D 3.5 from the (32, 48) pair only: b {b:.3f}  N(1e-4) {N35:.1f} (the same pair gives "
          + ", ".join(f"{D:g}: {48 + math.log(abs(delta(files(a.raw, D)[1]).real - dd[D]) / 1e-4) / (math.log(abs(delta(files(a.raw, D)[0]).real - dd[D]) / abs(delta(files(a.raw, D)[1]).real - dd[D])) / 16):.1f}" for D in (4.0, 3.75))
          + " where the (48, 64) pair gives 54.7, 65.7)")
    xs = np.array([4.0, 3.75])
    lin = np.polyfit(xs, [Ns[4.0], Ns[3.75]], 1)
    lg = np.polyfit(xs, np.log([Ns[4.0], Ns[3.75]]), 1)
    for X in (3.5, 3.0, 2.5):
        print(f"  extrapolated to Re D {X:g}: linear {np.polyval(lin, X):.0f}, log-linear {math.exp(np.polyval(lg, X)):.0f}")
    print("  (two points: the spread of the two forms is the only error estimate; it is not an enclosure)")


if __name__ == "__main__":
    main()
