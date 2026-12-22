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
    """(S_1, spread_1, S_{-1}, spread_{-1}): S_{-1}(x) = conj S_1(conj x) (the real-analytic partner), so S_1 at the mirror
    point is conj S_{-1}(x). Note S_1(conj x) is NOT conj S_1(x): the sigma_k are complex."""
    M, wf, x, v = args
    A = np.sqrt(complex(x))
    Fh = C.Fh_make(A, v, M)
    a = L.S1_late(Fh, M, wf, J=J)
    b = L.S1_late(Fh, M, wf, J=J, sgn=-1)
    return a[0], a[1], b[0], b[1]


def on_grid(t, N=128):
    m = t / (2 * np.pi / N)
    return abs(m - round(m)) < 1e-7


def pick(path, R, left, N):
    """records at phi_k = 2 pi k/N, k = 0..N/2 (phi ascending), and k = N/2+1..N when present; None if the upper half is
    incomplete. Halved steps leave extra records between grid points; they are skipped."""
    recs = [json.loads(l) for l in open(path)]
    by = {}
    if left:               # x = -R (end of the negative axis, phi = pi), then the upper half down to phi = 0
        end = next((i for i, r in enumerate(recs) if abs(r["x"][0] + R) < 1e-9 and abs(r["x"][1]) < 1e-12), None)
        if end is None:
            return None
        by[N // 2] = recs[end]
        for r in recs[end + 1:]:
            if abs(abs(complex(*r["x"])) - R) < 1e-9 and on_grid(r["t"], N):
                by[int(round(r["t"] / (2 * np.pi / N)))] = r
    else:
        k0 = next((i for i, r in enumerate(recs) if abs(r["x"][0] - R) < 1e-9 and abs(r["x"][1]) < 1e-12 and abs(r["t"] - R) < 1e-9), None)
        if k0 is None:
            return None
        by[0] = recs[k0]
        for r in recs[k0 + 1:]:
            if on_grid(r["t"], N) and r["t"] > 1e-9:
                by[int(round(r["t"] / (2 * np.pi / N)))] = r
    if not all(k in by for k in range(N // 2 + 1)):
        return None
    full = (not left) and all(k in by for k in range(1, N + 1))
    return [by[k] for k in range(N + 1 if full else N // 2 + 1)], full


def vof(r):
    return {int(k): (complex(*p[0]), complex(*p[1])) for k, p in r["v"].items()}


def row_of(R, M, S, spread, u3, N=128):
    """S: values at phi_j = 2 pi j/N, j = 0..N-1 (the full circle); u3: (F_3/A, F_-3/A) at phi = 0 reached from above, or None"""
    x = R * np.exp(2j * np.pi * np.arange(N) / N)
    sig = C.sigma_series()
    ax = np.abs(S)
    kmax = int(ax.argmax())
    row = dict(R=R, M=M, sup_S=float(ax.max()), argmax_phi=float(2 * np.pi * kmax / N), sup_S_64=float(np.abs(S[::2]).max()),
               S_at_R_imag_over_abs=float(abs(S[0].imag) / abs(S[0])))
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
            path = next((q for q in (os.path.join(d, f"circle{'L' if left else ''}_M{M}_R{R:g}_N{n}.jsonl") for n in (128, 64))
                         if os.path.exists(q)), None)
            if path is None:
                continue
            got = None
            for N in (128, 64):
                got = pick(path, R, left, N)
                if got:
                    break
            if not got:
                print(f"R={R:g} {'left' if left else 'right'}: upper half incomplete on the 128 and 64 grids, no row")
                continue
            use, full = got
            if left:
                use = use      # phi ascending already: by[k] for k = 0..N/2
            with mpc.get_context("spawn").Pool(procs) as pool:
                out = pool.map(S_late, [(M, 1.0, complex(*r["x"]), vof(r)) for r in use], chunksize=2)

            def clean(vals, sps):
                vals = np.array(vals)
                rel = np.array(sps) / np.abs(vals)
                bad = rel > max(10 * np.median(rel), 1e-3)
                if bad.any():                  # an outlier fit: replaced by the linear interpolation of its neighbours (flagged)
                    good = np.nonzero(~bad)[0]
                    idx = np.arange(len(vals))
                    vals = np.interp(idx, good, vals.real[good]) + 1j * np.interp(idx, good, vals.imag[good])
                return vals, int(bad.sum()), float(np.median(np.array(sps)[~bad]))
            Sv, nbad, spread = clean([o[0] for o in out], [o[1] for o in out])
            Smv, nbad2, _ = clean([o[2] for o in out], [o[3] for o in out])
            nbad += nbad2
            # upper half in phi = 0..pi: Sup[j] at phi = 2 pi j/N (right-entry records start at phi = 0, left-entry at pi)
            Sup = Sv[:N // 2 + 1]
            Smu = Smv[:N // 2 + 1]
            vup = [vof(r) for r in use][:N // 2 + 1]
            S = np.zeros(N, complex)
            for j in range(N // 2 + 1):
                S[j] = Sup[j]
                if 0 < j < N // 2:
                    S[N - j] = np.conj(Smu[j])
            row, ck = row_of(R, M, S, spread, None, N)
            row["kind"] = ("left entry, " if left else "right entry, ") + ("full circle" if full else "upper half + mirror") + f", N {N}"
            row["outlier_fits_replaced"] = nbad
            row["fit_spread_median"] = spread
            # closure: the half-circle continuation is single-valued if, at the two real points, the real-analytic partner
            # relations hold: S_1 = conj S_{-1} and F_{-3} = conj F_3
            row["closure_S1_at_pi"] = float(abs(Sup[N // 2] - np.conj(Smu[N // 2])) / abs(Sup[N // 2]))
            def uF(j):          # u = F_3/A, F_-3/A: even in A, equal to conj of each other at a real x
                A = np.sqrt(complex(*use[j]["x"]))
                return vup[j][3][0] / A, vup[j][3][1] / A
            row["closure_F3_at_pi"] = float(abs(uF(N // 2)[1] - np.conj(uF(N // 2)[0])) / abs(uF(N // 2)[0]))
            row["closure_S1_at_0"] = float(abs(Sup[0] - np.conj(Smu[0])) / abs(Sup[0]))
            row["closure_F3_at_0"] = float(abs(uF(0)[1] - np.conj(uF(0)[0])) / abs(uF(0)[0]))
            if full:
                row["closure_S_full_loop"] = float(abs(Sv[-1] - Sv[0]) / abs(Sv[0]))
                low = Sv[N // 2:N + 1]                  # direct lower half, phi = pi .. 2 pi, against the mirror of the upper half
                refl = max(abs(Sv[N - k] - np.conj(Smv[k])) / abs(Sv[N - k]) for k in range(1, N // 2))
                row["reflection_S1_vs_Sm1_direct"] = float(refl)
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
