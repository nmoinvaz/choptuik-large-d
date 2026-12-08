"""
Resolution change along a Re leg at fixed Im D. The two marches (A at the finer N, B at the coarser) step to different Re D, so
B's Delta is interpolated to A's Re D by the cubic through B's four nearest converged points on the leg. The interpolation
is a control of its own: the same rule applied to B's own points with the point left out (leave one out) gives its error
over the range, printed first (at the two ends of the leg the cubic extrapolates from one side, so the error there is the
larger one); a row is printed only where the error at B's nearest point is below --tol_interp.

All Delta are single solves of a floor-limited problem (about 1e-7 at N 48), so A - B is an estimator of the resolution
change, not a bound, and the interpolation adds its leave-one-out error.

usage: python3 leg_compare.py A.jsonl B.jsonl --kind re20 [--im 1] [--every 1] [--tol_interp 1e-6]
"""
import argparse, json
import numpy as np


def load(path, kind, im):
    d, f = {}, {}
    for l in open(path):
        r = json.loads(l)
        if r["ok"] and r["kind"] == kind and r["D_im"] == im:
            d[r["D_re"]] = complex(r["Delta_re"], r["Delta_im"])
            f[r["D_re"]] = complex(float(r["Delta_f_re"]), float(r["Delta_f_im"]))
    return d, f


def cubic(xs, ys, x):
    near = np.argsort(np.abs(xs - x))[:4]
    c = np.polyfit(xs[near] - x, ys[near], 3)
    return c[-1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--kind", required=True)
    ap.add_argument("--im", type=float, default=1.0)
    ap.add_argument("--every", type=int, default=1)
    ap.add_argument("--tol_interp", type=float, default=1e-6)
    a = ap.parse_args()
    (A, FA), (B, _) = load(a.a, a.kind, a.im), load(a.b, a.kind, a.im)
    xb = np.array(sorted(B))
    yb = np.array([B[x] for x in xb])
    loo = []
    for i in range(len(xb)):
        m = np.ones(len(xb), bool)
        m[i] = False
        loo.append((xb[i], abs(cubic(xb[m], yb[m], xb[i]) - yb[i])))
    print(f"leave-one-out error of the cubic on B's {len(loo)} points: max {max(e for _, e in loo):.2e} "
          f"at Re D {max(loo, key=lambda t: t[1])[0]:.5f}, median {np.median([e for _, e in loo]):.2e}")
    print("| Re D | A - Delta_f | B (cubic) - Delta_f | A - B | interp. error (leave-one-out, nearest B point) |")
    print("|---|---|---|---|---|")
    k = 0
    for x in sorted(A):
        if not (xb[0] <= x <= xb[-1]):
            continue
        i = int(np.argmin(np.abs(xb - x)))
        e = min((e for xx, e in loo if abs(xx - xb[i]) < 1e-12), default=float("nan"))
        if not e < a.tol_interp:
            continue
        k += 1
        if (k - 1) % a.every:
            continue
        yB = cubic(xb, yb, x)
        c = A[x] - yB
        da, db = A[x] - FA[x], yB - FA[x]
        print(f"| {x:.10g} | {da.real:+.3e}{da.imag:+.3e}i | {db.real:+.3e}{db.imag:+.3e}i | {c.real:+.3e}{c.imag:+.3e}i | {e:.1e} |")


if __name__ == "__main__":
    main()
