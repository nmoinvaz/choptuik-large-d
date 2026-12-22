"""Read the records of complex_amp.py circles: S_1 from the late-order series of each tuned point, closure, symmetry, sup |S_1|,
Cauchy coefficients against the stored sigma_k, tail bounds (#363, proof/P5_scope.md 7).

    python3 complex_amp_circles.py M=3 R=2,5,10,15,20 DIR [--procs=N]
DIR holds, per R, circle_M3_R<R>_N128.jsonl (the full circle from x = R, `complex_amp.py circle`) or circleL_M3_R<R>_N128.jsonl
(`circle_left`: from x = -R through the upper half to x = R; the lower half is the mirror image S(conj x) = conj S(x)).
Writes ../../data/complex_amp_circles.csv (one row per circle) and prints the rows.

S_1(x) is the late-order value R_inf/(d_0 K) of complex_amp_late.py (the amplitude series' own normalization), the median over
fits (j0, P) at J = 1500; its spread is the largest deviation of a fit from the median (a fit-choice spread, not a bound). The
finite-xi_1 jump T of complex_amp.py is not S_1 and is not used here.
"""
import os
import sys
import json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import complex_amp as C        # noqa: E402
import complex_amp_late as L   # noqa: E402

X0 = 7.397
J = 1500


def S_late(args):
    M, wf, x, v = args
    A = np.sqrt(complex(x))
    return L.S1_late(C.Fh_make(A, v, M), M, wf, J=J)


def recs_of(path, R, left):
    recs = [json.loads(l) for l in open(path)]
    if left:
        sel = [r for r in recs if abs(abs(complex(*r["x"])) - R) < 1e-9]
        return sel                                     # phi = pi, then the upper half down to 0
    k0 = next(i for i, r in enumerate(recs) if abs(r["x"][0] - R) < 1e-9 and abs(r["x"][1]) < 1e-12 and abs(r["t"] - R) < 1e-9)
    return recs[k0:]                                   # the real-axis end point, then phi = 2 pi k/N


def vof(r):
    return {int(k): (complex(*p[0]), complex(*p[1])) for k, p in r["v"].items()}


def row_of(R, M, S, spread, u3, N=128):
    """S: values at phi_j = 2 pi j/N, j = 0..N-1 (the full circle); u3: (F_3/A, F_-3/A) at phi = 0 reached from above, or None"""
    x = R * np.exp(2j * np.pi * np.arange(N) / N)
    sig = C.sigma_series()
    ax = np.abs(S)
    kmax = int(ax.argmax())
    row = dict(R=R, M=M, sup_S=float(ax.max()), argmax_phi=float(2 * np.pi * kmax / N), sup_S_64=float(np.abs(S[::2]).max()),
               fit_spread_max=float(spread), S_at_R_imag_over_abs=float(abs(S[0].imag) / abs(S[0])))
    pad = np.concatenate([np.fft.fft(S)[:N // 2], np.zeros(N * 7, complex), np.fft.fft(S)[N // 2:]])
    row["sup_S_interp8"] = float(np.abs(np.fft.ifft(pad) * 8).max())
    ck = [np.mean(S * x ** (-k)) for k in range(0, 23)]
    ck64 = [np.mean(S[::2] * x[::2] ** (-k)) for k in range(0, 23)]
    for k in range(0, 13):
        row[f"c{k}_rel_to_sigma"] = float(abs(ck[k] - sig[k]) / abs(sig[k]))
    row["c12_minus_sigma12_abs"] = float(abs(ck[12] - sig[12]))
    row["c12_N64_minus_N128_abs"] = float(abs(ck64[12] - ck[12]))
    M_ = row["sup_S"]
    for K in (12, 22):
        row[f"tail_S_K{K}"] = float(M_ * (X0 / R) ** (K + 1) / (1 - X0 / R)) if R > X0 else ""
    best = None
    for kr in np.arange(0.0, 2.01, 0.05):
        for ki in np.arange(-0.2, 1.21, 0.05):
            mg = np.abs(S * np.exp(-(kr + 1j * ki) * x)).max()
            if best is None or mg < best[0]:
                best = (mg, kr, ki)
    row["kbar_re"], row["kbar_im"], row["sup_G"] = round(float(best[1]), 3), round(float(best[2]), 3), float(best[0])
    for K in (12, 22):
        row[f"tail_G_K{K}"] = float(best[0] * (X0 / R) ** (K + 1) / (1 - X0 / R)) if R > X0 else ""
    return row, ck


def main():
    M = 3
    Rs = (2, 5, 10, 15, 20)
    d = sys.argv[-1]
    for a in sys.argv[1:]:
        if a.startswith("R="):
            Rs = [float(t) for t in a[2:].split(",")]
        if a.startswith("M="):
            M = int(a[2:])
    procs = next((int(a.split("=")[1]) for a in sys.argv if a.startswith("--procs=")), 1)
    import multiprocessing as mpc
    rows = []
    for R in Rs:
        for left in (False, True):
            path = os.path.join(d, f"circle{'L' if left else ''}_M{M}_R{R:g}_N128.jsonl")
            if not os.path.exists(path):
                continue
            recs = recs_of(path, R, left)
            N = 128
            need = N // 2 + 1 if left else N + 1
            if len(recs) < need:
                print(f"R={R:g} {'left' if left else 'right'}: {len(recs)} of {need} points, no row")
                continue
            with mpc.get_context("spawn").Pool(procs) as pool:
                out = pool.map(S_late, [(M, 1.0, complex(*r["x"]), vof(r)) for r in recs], chunksize=2)
            Sv = np.array([o[0] for o in out])
            spread = max(o[1] for o in out)
            if left:                                    # recs: phi = pi - 2 pi k/N, k = 0..N/2  ->  j = N/2 - k
                S = np.zeros(N, complex)
                for k, s in enumerate(Sv):
                    j = N // 2 - k
                    S[j] = s
                    if 0 < j < N // 2:
                        S[N - j] = np.conj(s)
                closure = abs(Sv[-1].imag) / abs(Sv[-1])
            else:                                       # recs: phi = 0, then 2 pi k/N, k = 1..N
                S = Sv[:N]
                closure = abs(Sv[-1] - Sv[0]) / abs(Sv[0])
            row, ck = row_of(R, M, S, spread, None, N)
            row["kind"] = "left-upper-half+mirror" if left else "full"
            row["closure_S"] = float(closure)
            if not left:
                refl = max(abs(S[k] - np.conj(S[N - k])) / abs(S[k]) for k in range(1, N // 2))
                row["reflection_S"] = float(refl)
            rows.append(row)
            np.save(os.path.join(d, f"S_late_M{M}_R{R:g}{'L' if left else ''}.npy"), S)
            print(json.dumps(row))
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    out = os.path.join(HERE, "..", "..", "data", "complex_amp_circles.csv")
    with open(out, "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(str(r.get(k, "")) for k in keys) + "\n")


if __name__ == "__main__":
    main()
