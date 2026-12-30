"""Half period T of the D = 4 cone-data orbit against the step h of the Lawson-RK4 flow (cone_orbit.py), and the limit h -> 0
from the two smallest steps assuming the error falls like h^p with p fitted on the three steps.

    python3 cone_T_h.py H1=ORBIT1.npz H2=ORBIT2.npz H3=ORBIT3.npz [--ref 1.0575045656374633] [--mutate=power]

The three orbits are of the same n and G and differ in h only. p is the solution of (T1 - T2) / (T2 - T3) = (h1^p - h2^p) /
(h2^p - h3^p) by bisection, T* = T3 - (T2 - T3) / ((h2 / h3)^p - 1). The result is an extrapolation of the step error (a fit
choice), not an enclosure. --ref is the stored T of the hp solution (hp/data); exits 1 when |T* - ref| > 2e-11.
--mutate=power uses p = 2 and must exit 1.
"""
import argparse
import sys
import numpy as np


def limit(hs, Ts, mutate=None):
    (h1, h2, h3), (T1, T2, T3) = hs, Ts
    q = (T1 - T2) / (T2 - T3)
    lo, hi = 0.5, 10.0
    for _ in range(200):
        p = 0.5 * (lo + hi)
        if (h1 ** p - h2 ** p) / (h2 ** p - h3 ** p) > q:
            hi = p
        else:
            lo = p
    if mutate == "power":
        p = 2.0
    return p, T3 - (T2 - T3) / ((h2 / h3) ** p - 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbits", nargs=3)
    ap.add_argument("--ref", type=float, default=1.0575045656374633)
    ap.add_argument("--mutate")
    a = ap.parse_args()
    hs, Ts = [], []
    for s in a.orbits:
        h, f = s.split("=")
        hs.append(float(h))
        Ts.append(float(np.load(f)["T"]))
    for h, T in zip(hs, Ts):
        print(f"h {h:g}  T {T:.15f}  T - ref {T - a.ref:+.2e}")
    p, Tl = limit(hs, Ts, a.mutate)
    print(f"p {p:.3f}  T* {Tl:.15f}  T* - ref {Tl - a.ref:+.2e}")
    if abs(Tl - a.ref) > 2e-11:
        print("FAIL: the extrapolated T is more than 2e-11 from the stored one")
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
