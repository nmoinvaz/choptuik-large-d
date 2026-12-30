"""Delta of a cone-data orbit (cone_orbit.py): Delta = 2 T - 2 int_0^T W(sigma, 0) dsigma over the half period T
(Hernanz, Eq. for Delta in Sec. 2; checked here against the stored Delta of hp/data/delta_all.csv and, at D = 4, against
his enclosure of 3.4454524022278213).

    python3 cone_delta.py ORBIT.npz [--h 0.0015] [--csv hp/data/delta_all.csv] [--tol 1e-7] [--mutate=NAME]

W(sigma, 0) is read at s = 0 from the polynomial W of the state, at every Lawson-RK4 step of every window, and integrated
by composite Simpson over the steps (an even number per window). The error is that of the steps: T carries the Lawson-RK4
error of the flow (T moves with h as h^3.5, 5e-12 at h = 0.0015, D 4) and so does the integral; the check allows --tol.
Exits 1 when |Delta - stored| > tol. --mutate=sign flips the sign of the integral, --mutate=twice drops the factor 2 of T,
--mutate=centre reads W at s = 0.1 instead of 0; each must exit 1.
"""
import argparse
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "hp"))
import scipy.linalg as sla
from cone_core import Cone, bary_rows


def window_samples(C, x, T, h, row):
    """W(sigma, s0) at the ns + 1 step points of one window of length T (ns even) and the step."""
    n1 = C.n1
    ns = max(2, int(np.ceil(T / h)))
    ns += ns % 2
    dt = T / ns
    Eh, E1 = C.E(dt / 2), C.E(dt)
    E2 = sla.block_diag(Eh, Eh)
    E3 = sla.block_diag(E1, E1)
    Nf = lambda y: (lambda a: np.r_[a[0].v, a[1].v])(C.N(y[:n1], y[n1:]))
    out = [row @ x[n1:]]
    for _ in range(ns):
        k1 = Nf(x)
        y2 = E2 @ (x + dt / 2 * k1)
        k2 = Nf(y2)
        y3 = E2 @ x + dt / 2 * k2
        k3 = Nf(y3)
        y4 = E3 @ x + dt * (E2 @ k3)
        k4 = Nf(y4)
        x = E3 @ x + dt / 6 * (E3 @ k1 + 2 * E2 @ (k2 + k3) + k4)
        out.append(row @ x[n1:])
    return np.array(out), dt


def delta_of(C, X, T, h, s0=0.0):
    G = X.shape[0]
    row = bary_rows(C.s, np.array([s0]))[0]
    tot = 0.0
    for j in range(G):
        w, dt = window_samples(C, X[j], T / G, h, row)
        tot += dt / 3 * (w[0] + w[-1] + 4 * w[1:-1:2].sum() + 2 * w[2:-1:2].sum())
    return tot


def stored(csv_path, D):
    import csv
    import dd_parts
    best = None
    with open(csv_path) as f:
        for r in csv.DictReader(f):
            if abs(float(r["D"]) - D) < 1e-9 and r["err"]:
                if best is None or float(r["err"]) < float(best["err"]):
                    best = r
    if best is None:
        return None, None
    return float(dd_parts.total(best)), best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit")
    ap.add_argument("--h", type=float, default=0.0015)
    ap.add_argument("--csv", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "hp", "data",
                                                    "delta_all.csv"))
    ap.add_argument("--tol", type=float, default=1e-7)
    ap.add_argument("--mutate")
    ap.add_argument("--out")
    a = ap.parse_args()
    d = np.load(a.orbit)
    D, n = float(d["D"]), int(d["n"])
    C = Cone(D, n, float(d["sa"]), float(d["sb"]))
    X, T = d["X"], float(d["T"])
    I = delta_of(C, X, T, a.h, 0.1 if a.mutate == "centre" else 0.0)
    if a.mutate == "sign":
        I = -I
    Delta = (T if a.mutate == "twice" else 2 * T) - 2 * I
    ref, row = stored(a.csv, D)
    if D == 4.0:
        ref4 = 3.4454524022278213
        print(f"D 4: Delta {Delta:.15f}  Hernanz Prop. 22 enclosure centre {ref4:.16f}  diff {Delta - ref4:+.2e}")
        ref = ref4 if ref is None else ref
    if ref is None:
        print(f"D {D}: Delta {Delta:.15f}  (no stored row)")
        if a.out:
            open(a.out, "a").write(f"{D!r},{n},{a.h},{T!r},{Delta!r},,\n")
        return
    diff = Delta - ref
    print(f"D {D}  n {n}  h {a.h}  T {T:.15f}  Delta {Delta:.15f}  stored {ref:.15f}  diff {diff:+.2e}")
    if a.out:
        open(a.out, "a").write(f"{D!r},{n},{a.h},{T!r},{Delta!r},{ref!r},{diff!r}\n")
    if abs(diff) > a.tol:
        print(f"FAIL: |Delta - stored| = {abs(diff):.2e} above {a.tol:g}")
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
