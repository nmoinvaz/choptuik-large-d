#!/usr/bin/env python3
"""aim_tune_d4_referee.py: the field equations along a D = 4 border run, by the evolution of solver/newmath/family_referee.py (#1331).

    aim_tune_d4_referee.py END.npz [--from=1 --to=N] [--N=12,16,20] [--xc=0.3] [--out=CSV] [--mutate=source]

data/aim_tune_d4_referee.csv is written by
    aim_tune_d4_referee.py DIR/n_m2e3_J160/lo.npz --from=1 --to=10 --out=data/aim_tune_d4_referee.csv
with DIR the folder of the double-double borders in the raw data.

END.npz is one end of a border run of aim_tune_d4.py (lo.npz or hi.npz).  From the run's state at a zero of the central d phi/dr the
second program evolves h = d(r phi)/dr on outgoing cones (Christodoulou 1986) inside one ingoing ray, X = r / R(u), until its own next
zero, and the two states there are compared, as are the times u between the zeros.  The two programs share the starting state and
nothing else: other unknown (h against phi), other grid (Chebyshev domains in r / R against one domain in r / edge), other time
variable (-ln R against the run's own).  No end point enters.  Exit 1 unless, at the finest N, every step's profile misses by less
than 1e-2 of its largest value and its time by less than 1e-3.  --mutate=source multiplies the second program's source term by 1.001.
--referee=DIR is the folder of family_referee.py, by default solver/newmath."""
import math
import os
import sys

import numpy as np

import one_strength as OS

HERE = os.path.dirname(os.path.abspath(__file__))
PROFILE, TIME = 1e-2, 1e-3
CSV = "aim_tune_d4_referee.csv"


def step(R, g, H, R0, source):
    """evolve h on the grid g, from a zero of h'(0), to the next one.  Returns h there, the elapsed -ln R and the elapsed u"""
    def slope(h):
        return float(g.D[0] @ h)

    def gm1(h):
        e = np.exp(2 * g.C @ (g.X * (g.DB @ h)**2))
        return float((g.B @ e)[-1])

    def advance(h, dt):
        return g.evolve(h[:, None], dt, source)[:, 0]

    dt, t, u, sign = 0.02, 0.0, 0.0, 0.0
    while t < 8:
        mid = advance(H, dt / 2)
        new = advance(mid, dt / 2)
        s = slope(new)
        if sign and s * sign < 0:
            a, fa, b, fb = 0.0, slope(H), dt, s
            for _ in range(20):
                c = b - fb * (b - a) / (fb - fa)
                hc = advance(H, c)
                a, fa, b, fb = b, fb, c, slope(hc)
                if abs(b - a) < 1e-12 or fb == fa:
                    break
            u += 2 * R0 * sum(w * math.exp(-(t + p * b)) / gm1(advance(H, p * b) if p else H) for p, w in ((0, 1 / 6), (0.5, 2 / 3), (1, 1 / 6))) * b
            return advance(H, b), t + b, u
        # du = -2 dR / gm(1), R = R0 exp(-t), by Simpson over the piece
        u += 2 * R0 * dt * (math.exp(-t) / gm1(H) + 4 * math.exp(-t - dt / 2) / gm1(mid) + math.exp(-t - dt) / gm1(new)) / 6
        if not sign and t > 0.2:
            sign = math.copysign(1.0, s)
        H, t = new, t + dt
    raise RuntimeError("no next zero")


def main(argv):
    kw = dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))
    unknown = set(kw) - {"from", "to", "N", "xc", "out", "mutate", "referee"}
    files = [a for a in argv if not a.startswith("--")]
    if unknown or len(files) != 1:
        print(__doc__)
        return 2
    sys.path.insert(0, kw.get("referee", os.path.join(HERE, "..", "newmath")))
    import family_referee as R
    z = np.load(files[0])
    S, s, u = z["S"], z["s"], z["u"]
    J = S.shape[1] - 1
    ours = OS.Grid(J)
    source = 1.001 if kw.get("mutate") == "source" else 1.0
    first, last = int(kw.get("from", 1)), int(kw.get("to", len(u) - 1))
    orders = [int(v) for v in kw.get("N", "12,16,20").split(",")]
    rows, bad = ["run,zero,N,ray_x,elapsed_ln_R,u_gap,u_gap_second,time_miss,profile_miss"], 0
    for k in range(first - 1, last):
        xc = float(kw.get("xc", 0.3))
        G0, G1 = (v + ours.x * (ours.D @ v) for v in (S[k], S[k + 1]))          # h = d(x F)/dx of each state
        R0 = xc * s[k]
        X = np.r_[0, np.geomspace(1e-6, 1, 2000)]
        h0 = OS.bary(ours.x, ours.w, xc * X) @ G0
        core = 1 / np.abs(np.gradient(h0, X)).max()
        for N in orders:
            g = R.Grid(min(0.5 * core, 0.1), 2.0, N, 0.5, N + 4)
            H, t, du = step(R, g, OS.bary(ours.x, ours.w, xc * g.X) @ G0, R0, source)
            x1 = g.X * R0 * math.exp(-t) / s[k + 1]
            m = x1 <= 1
            H = H - H[0]
            H *= np.sign((g.D @ g.D)[0] @ H)                            # the run's states are all turned to positive curvature
            theirs, mine = H[m], OS.bary(ours.x, ours.w, x1[m]) @ G1
            miss = float(np.abs(theirs - (mine - mine[0])).max() / np.abs(mine - mine[0]).max())
            off = du / (u[k + 1] - u[k]) - 1
            name = os.path.basename(os.path.dirname(os.path.abspath(files[0])))
            rows.append(f"{name},{k + 1},{N},{xc},{t:.6f},{u[k + 1] - u[k]:.9e},{du:.9e},{off:.3e},{miss:.3e}")
            print(f"zero {k + 1} to {k + 2}, N {N}: -ln R grows by {t:.5f}, u gap {u[k + 1] - u[k]:.6e} against {du:.6e} ({off:+.1e}), "
                  f"profile miss {miss:.1e} over X <= {g.X[m].max():.2f}", flush=True)
        if not (miss < PROFILE and abs(off) < TIME):
            bad += 1
    if "out" in kw:
        with open(kw["out"], "w", encoding="utf-8", newline="\n") as h:
            h.write("\n".join(rows) + "\n")
    print(f"{last - first + 1} steps, {bad} past the bars (profile {PROFILE}, time {TIME})")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
