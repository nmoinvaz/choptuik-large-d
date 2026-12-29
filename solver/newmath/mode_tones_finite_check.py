#!/usr/bin/env python3
"""mode_tones_finite_check.py: a second program for the l = 0 test-field tones at finite D (#1326; notes/MODE_TONES_FINITE_D.md section 8).

mode_tones_finite.py expands in powers of v = u/(u + a) and takes float64 eigenvalues. Here chi and Q are values at Chebyshev points in v, from the center to just past the light cone, with
Fourier harmonics in the echo phase, and one rate comes from shifted inverse iteration at 256 bits (python-flint). Shared: the equation, and mode_finite.py's reader of the state (c's series).
    (lam + w d_th + 2 theta) chi = c Q,   (lam + w d_th + 2 theta + 1) Q = (1 + e (2 theta + 1)) 2 c chi_u,   theta = u d/du,   L = 2 + lam - i w for one
family (avg), L = 2 + lam on the odd families (full).
The start vector is smooth: a random one excites the solutions |u - u_cone|^p, which every lam has.

    mode_tones_finite_check.py avg --states=DIR [--mutate=e0|c1]        the averaged pair (c -> its echo mean) of solutions 2, 3, 4 at the lowest D of mode_tones_finite_table.csv, and L = 2
                                                                        for the constant field; exit 1 when a mean or sq is off by more than 1e-3; seconds
    mode_tones_finite_check.py full STATE GUESS_MEAN GUESS_IM [--N=56 --K=4 --harm=6 --past=1.03 --it=6 --prec=256 --csv=FILE]
                                                                        the pair on the 2K families 1 - 2K .. 2K - 1 of mode_tones_finite.py's stack, c's harmonics up to --harm, from the guess
                                                                        L = GUESS_MEAN + i GUESS_IM; minutes
    mode_tones_finite_check.py copies 2|3|4 --states=DIR [--J=90 --K=3,4,6,9,12 --harm=6 --csv=FILE]
                                                                        mode_tones_finite.py's own stack for 2K families: the pair nearest the table's
mode_tones_finite_check.csv holds the rows of copies and full; change is the last step of the iteration (chebyshev) or the change from the row before (powers).
Numerical evidence (rounded 256-bit arithmetic, no enclosure)."""
import csv
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "inner_conv"))
KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")
assert MUT in (None, "e0", "c1"), MUT
import mode_finite as MF  # noqa: E402
from flint import acb, acb_mat, arb, ctx  # noqa: E402

T0 = time.time()
PAIRS = {2: "s2_D18.058_M33_J200_a0.08.txt", 3: "s3_D24.4812_M33_J200_a0.08.txt", 4: "s4_D30.5369_M41_J200_a0.07.txt"}


def cheb(n, v1, a):
    """the points v and the matrices theta = v (1 - v) d/dv and d/du = (1 - v)^2 / a d/dv"""
    x = [(arb.pi() * j / n).cos() for j in range(n + 1)]
    w = [(2 if j in (0, n) else 1) * (-1) ** j for j in range(n + 1)]
    d = [[arb(0)] * (n + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        for j in range(n + 1):
            if i != j:
                d[i][j] = arb(w[i]) / w[j] / (x[i] - x[j])
        d[i][i] = -sum(d[i], arb(0))
    v = [(y + 1) / 2 * v1 for y in x]
    th = [[d[i][j] * 2 / v1 * v[i] * (1 - v[i]) for j in range(n + 1)] for i in range(n + 1)]
    du = [[d[i][j] * 2 / v1 * (1 - v[i]) ** 2 / a for j in range(n + 1)] for i in range(n + 1)]
    return v, acb_mat(th), acb_mat(du)


def rate(path, mean, im, N=80, K=0, past=1.3, it=7, harm=99):
    """L of the state's tone nearest the guess mean + i im, and the last change; K = 0: c replaced by its echo mean"""
    st = MF.State(path)
    C, L0, J = st.series(st.J)["c"], st.L, st.J
    if K == 0:
        C = np.where(np.arange(C.shape[1])[None, :] == L0, C, 0)
    if MUT == "c1":
        C = np.zeros_like(C)
        C[0, L0] = 1
    e = arb(0) if MUT == "e0" else 1 / (arb(float(st.D)) - 2)
    a, w = arb(st.a), arb(st.w)
    F = np.exp(1j * np.outer(np.arange(-L0, L0 + 1), np.arange(64) * np.pi / 32))
    vs = np.linspace(0, .985, 600)
    cone = next(v for v in vs[1:] if v / (1 - v) * st.a * (st.D - 2) > np.max((np.power(v, np.arange(J + 1)) @ C @ F).real ** 2))
    v, th, du = cheb(N, arb(float(min(cone * past, .97))), a)
    n = N + 1
    one = acb_mat(n, n)
    for i in range(n):
        one[i, i] = 1
    R = one * (1 + e) + th * (2 * e)
    fam = [0] if K == 0 else list(range(1 - 2 * K, 2 * K, 2))
    m = len(fam)
    ch, low = {}, {}
    for h in sorted({p - q for p in fam for q in fam if abs(p - q) <= min(L0, harm)}):
        ch[h] = []
        for z in v:
            r = acb(0)
            for k in range(J, -1, -1):
                r = r * z + acb(float(C[k, L0 + h].real), float(C[k, L0 + h].imag))
            ch[h].append(r)
        low[h] = R * acb_mat([[ch[h][i] * du[i, j] for j in range(n)] for i in range(n)]) * 2
    S = 2 * m * n
    sg = acb(mean - 2, im)
    Z = [[acb(0)] * S for _ in range(S)]
    for p in range(m):
        dg = acb(0, 1) * w * fam[p] + sg
        for i in range(n):
            for j in range(n):
                Z[p * n + i][p * n + j] -= 2 * th[i, j]
                Z[(m + p) * n + i][(m + p) * n + j] -= 2 * th[i, j]
            Z[p * n + i][p * n + i] -= dg
            Z[(m + p) * n + i][(m + p) * n + i] -= dg + 1
        for q in range(m):
            h = fam[p] - fam[q]
            if h in low:
                for i in range(n):
                    Z[p * n + i][(m + q) * n + i] += ch[h][i]
                    for j in range(n):
                        Z[(m + p) * n + i][q * n + j] += low[h][i, j]
    Z = acb_mat(Z)
    g = np.random.default_rng(1).normal(size=4 * m)
    b = acb_mat(S, 1, [acb(float(g[i // n])) * (1 + v[i % n] * float(g[2 * m + i // n])) for i in range(S)])
    out = []
    for _ in range(it):
        y = acb_mat(S, 1, [z.mid() for z in Z.solve(b, algorithm="approx").entries()])
        k = max(range(S), key=lambda i: float(abs(y[i, 0])))
        lam = 2 + sg + b[k, 0] / y[k, 0]
        b = acb_mat(S, 1, [z.mid() for z in (y * (1 / y[k, 0])).entries()])
        out.append(complex(float(lam.real), float(lam.imag)))
        if K:
            print(f"[{time.time() - T0:5.0f} s] size {S}, L {out[-1]:.8f}", flush=True)
    return out[-1], abs(out[-1] - out[-2]), st.w, st.D


def avg_cmd():
    d = os.path.expanduser(KW["states"])
    rows = {(int(r["solution"]), round(float(r["D"]), 2)): r for r in csv.DictReader(open(os.path.join(HERE, "mode_tones_finite_table.csv")))}
    bad = 0
    for k, name in PAIRS.items():
        w = float(open(os.path.join(d, name)).read(400).split()[3])
        r = rows[k, round(float(name.split("_")[1][1:]), 2)]
        m0, s0 = float(r["mean_avg"]), float(r["sq_avg"])
        z, dz, w, D = rate(os.path.join(d, name), round(m0, 1), round(w + s0 ** .5, 1))
        dm, ds = z.real - m0, (z.imag - w) ** 2 - s0
        ok = abs(dm) < 1e-3 and abs(ds) < 1e-3 and dz < 1e-4
        bad += not ok
        print(f"solution {k} D {D:g}: mean {z.real:.6f} (table {m0:.6f}, {dm:+.1e}), sq {(z.imag - w) ** 2:.6f} (table {s0:.6f}, {ds:+.1e}), last step {dz:.0e} {'PASS' if ok else 'FAIL'}")
    z = rate(os.path.join(d, PAIRS[3]), 2.05, .1, it=9)[0]
    ok = abs(z - 2) < 1e-6
    bad += not ok
    print(f"constant field: L {z:.9f} against 2 {'PASS' if ok else 'FAIL'}")
    print(f"{bad} of 4 fail")
    return int(bad > 0)


def full_cmd():
    N, K, past = int(KW.get("N", 56)), int(KW.get("K", 4)), float(KW.get("past", 1.03))
    z, dz, w, D = rate(ARGS[1], float(ARGS[2]), float(ARGS[3]), N, K, past, int(KW.get("it", 6)), int(KW.get("harm", 99)))
    write(os.path.basename(ARGS[1])[1], D, "chebyshev", N, K, KW.get("harm", "all"), z, dz)
    return 0


def write(sol, D, program, size, K, harm, z, change):
    row = dict(solution=sol, D=f"{D:g}", program=program, size=size, K=K, harm=harm, mean=f"{z.real:.6f}", sq=f"{z.imag ** 2:.6f}", change=f"{change:.0e}")
    print(row, flush=True)
    if "csv" in KW:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as f:
            o = csv.DictWriter(f, row, lineterminator="\n")
            if new:
                o.writeheader()
            o.writerow(row)


def copies_cmd():
    import mode_tones_finite as TF
    d, k, J = os.path.expanduser(KW["states"]), int(ARGS[1]), int(KW.get("J", 90))
    r = [r for r in csv.DictReader(open(os.path.join(HERE, "mode_tones_finite_table.csv"))) if r["solution"] == str(k) and f"_D{r['D']}_" in PAIRS[k]][0]
    z = complex(float(r["mean_stack"]), float(r["sq_stack"]) ** .5)
    bg = TF.Bg(os.path.join(d, PAIRS[k]), J)
    last = z
    for K in map(int, KW.get("K", "3,4,6,9,12").split(",")):
        h = int(KW.get("harm", 6))
        L = TF.stack(bg, K, h // 2)
        y = L[np.argmin(abs(L - z))]
        write(k, bg.st.D, "powers", J, K, h, y, abs(y - last))
        last = y
    return 0


if __name__ == "__main__":
    ctx.prec = int(KW.get("prec", 256))
    sys.exit(dict(avg=avg_cmd, full=full_cmd, copies=copies_cmd)[ARGS[0]]())
