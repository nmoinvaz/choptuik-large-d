"""omega_3^+ of a start for `rtshoot`, against the value the constraint gives it at each node (#1326).

    python3 solver/rt/rt_omega3.py STATE.rts [--bar=1e-6] [--mutate=bump]

With omega_1's xi-derivative eliminated, the constraint has no xi-derivative left and is linear in omega_3^+, so the other
unknowns of the node give omega_3^+ without a solve. A converter that makes omega_3 from a derivative (rt_shoot_map.py) shows
its error here before any Newton step. Printed for each node: the largest difference, where in t it is, and the smallest
factor it was divided by. Exit 1 when a difference exceeds the bar. --mutate=bump adds a bump of 1e-4 in t to omega_3^+ of
the middle node, and must exit 1.
"""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt_shoot import read


def dt(f):
    N = len(f)
    k = np.fft.fftfreq(N, 1 / N)
    k[N // 2] = 0
    return np.real(np.fft.ifft(1j * k * np.fft.fft(f)))


def from_constraint(D, mu, x, F):
    """omega_3^+ from the other unknowns F = (w, s2, d2, s3, d3, s4, d4) of the node at xi = x, and the factor"""
    w, s2, d2, s3, d3, s4, d4 = F
    m3, n3, n2 = (s3 - d3) / 2, D - 3, D - 2
    quad = 2 * n3 * (w * w + d2 * d2) - 4 * n2 * w * s2 - 2 * (s4 * s4 + d4 * d4)
    rhs = -dt(w) + n3 * mu * w + x / 8 * quad + m3 * (w - d2) * (1 + x) / 2 + (w * d2 + s4 * d4) / 2
    fac = (w + d2) * (1 - x) / 2
    return rhs / fac, fac


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    if len(pos) != 1 or set(kw) - {"bar", "mutate"} or kw.get("mutate", "bump") != "bump":
        sys.exit(__doc__)
    bar = float(kw.get("bar", 1e-6))
    h, z = read(pos[0])
    M, X, z = h["M"], h["nodes"], z[0]
    worst = 0.0
    for i, x in enumerate(X):
        o = 3 * M + 7 * i * M
        F = z[o:o + 7 * M].reshape(7, M).copy()
        if "mutate" in kw and i == len(X) // 2:
            b = 1e-4 * np.exp(-((np.arange(M) / M - 0.5) / 0.05) ** 2)
            F[3] += b
            F[4] += b
        new, fac = from_constraint(h["D"], z[-1], x, F)
        e = abs(new - (F[3] + F[4]) / 2)
        worst = max(worst, e.max())
        print(f"  xi {x}: largest difference {e.max():.1e} at t/2pi {e.argmax() / M:.2f}, smallest factor {abs(fac).min():.1e}")
    print(f"{pos[0]}: D {h['D']} M {M}: omega_3^+ minus the constraint's {worst:.1e}, bar {bar:.0e}: {'ok' if worst <= bar else 'TOO LARGE'}")
    return int(worst > bar)


if __name__ == "__main__":
    sys.exit(main())
