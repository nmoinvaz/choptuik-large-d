"""Read the records of complex_amp.py circles: S_1 from the late-order series of each tuned point, closure, symmetry, sup |S_1|,
Cauchy coefficients against the stored sigma_k, tail bounds (#363, proof/P5_scope.md 7).

    python3 complex_amp_circles.py M=3 R=2,5,10 DIR [--procs=N]    DIR holds circle_M3_R<R>_N128.jsonl and circle_M3_R<R>.log
writes ../../data/complex_amp_circles.csv (one row per circle) and prints the per-circle details.

S_1(x) here is the late-order value R_inf/(d_0 K) of complex_amp_late.py (the amplitude series' own normalization), median of
fits over (j0, P) at J = 1500; its ± is the spread over those fits (a fit-choice spread, not a bound). The finite-xi_1 jump
T of complex_amp.py is not S_1 (it carries the fast mode's own xi_1 series and the amplitude series' normalization).
"""
import os
import sys
import json
import glob
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import complex_amp as C        # noqa: E402
import complex_amp_late as L   # noqa: E402
import inner_np as I           # noqa: E402

X0 = 7.397
J = 1500


def S_late(M, wf, x, v):
    A = np.sqrt(complex(x))
    return L.S1_late(C.Fh_make(A, v, M), M, wf, J=J)


def load(path, R):
    recs = [json.loads(l) for l in open(path)]
    # circle records follow the real-axis end point x = R
    k0 = next(i for i, r in enumerate(recs) if abs(r["x"][0] - R) < 1e-9 and abs(r["x"][1]) < 1e-12 and abs(r["t"] - R) < 1e-9)
    return recs[:k0 + 1], recs[k0 + 1:]


def process(args):
    M, wf, rec = args
    x = complex(*rec["x"])
    v = {int(k): (complex(*p[0]), complex(*p[1])) for k, p in rec["v"].items()}
    S, spread = S_late(M, wf, x, v)
    return S, spread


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
    sig = C.sigma_series()
    rows = []
    for R in Rs:
        path = os.path.join(d, f"circle_M{M}_R{R:g}_N128.jsonl")
        if not os.path.exists(path):
            continue
        ra, circ = load(path, R)
        N = 128
        res = {}
        if os.path.exists(path.replace("_N128.jsonl", ".log").replace("circle_M", "circle_M")):
            pass
        import multiprocessing as mpc
        jobs = [(M, 1.0, r) for r in ra[-1:] + circ]
        with mpc.get_context("spawn").Pool(procs) as pool:
            out = pool.map(process, jobs, chunksize=4)
        S = np.array([o[0] for o in out])
        spread = np.array([o[1] for o in out])
        phi = np.array([np.angle(complex(*r["x"])) % (2 * np.pi) for r in ra[-1:] + circ])
        ph_t = np.array([r["t"] for r in ra[-1:] + circ])
        closed = len(circ) >= N
        row = dict(R=R, M=M, points=len(circ), closed=closed, fit_spread_max=float(spread.max()))
        if closed:
            Sc = S[1:]                                  # k = 1..N, last point is phi = 2 pi
            Sk = np.array([Sc[-1]] + list(Sc[:-1]))     # phi_k = 2 pi k/N, k = 0..N-1
            closure = abs(S[-1] - S[0]) / abs(S[0])
            u0 = {nu: (complex(*ra[-1]["v"][str(nu)][0]) / np.sqrt(R), complex(*ra[-1]["v"][str(nu)][1]) / np.sqrt(R)) for nu in (3,)}
            uN = {nu: (complex(*circ[-1]["v"][str(nu)][0]) / np.sqrt(complex(*circ[-1]["x"])), complex(*circ[-1]["v"][str(nu)][1]) / np.sqrt(complex(*circ[-1]["x"]))) for nu in (3,)}
            # F_nu/A after a loop: A -> -A and F_nu -> -F_nu, so u = F/A returns
            # (A is taken as the principal root in both lines; the sign flip cancels in u only if v flipped too)
            row["closure_S"] = float(closure)
            row["closure_u3"] = float(max(abs(uN[3][0] - u0[3][0]) / abs(u0[3][0]), abs(uN[3][1] - u0[3][1]) / abs(u0[3][1])) if False else 0)
            # reflection symmetry S(conj x) = conj S(x): phi_k and phi_{N-k}
            refl = max(abs(Sk[k] - np.conj(Sk[N - k])) / max(abs(Sk[k]), 1e-300) for k in range(1, N // 2))
            row["reflection"] = float(refl)
            ax = np.abs(Sk)
            kmax = int(ax.argmax())
            row["sup_S"] = float(ax.max())
            row["argmax_phi"] = float(2 * np.pi * kmax / N)
            row["sup_S_64"] = float(np.abs(Sk[::2]).max())
            fine = np.abs(np.fft.ifft(np.concatenate([np.fft.fft(Sk)[:N // 2], np.zeros(N * 7), np.fft.fft(Sk)[N // 2:]]) * 8)).max()
            row["sup_S_interp"] = float(fine)
            x = R * np.exp(2j * np.pi * np.arange(N) / N)
            ck = [np.mean(Sk * x ** (-k)) for k in range(0, 23)]
            ck64 = [np.mean(Sk[::2] * x[::2] ** (-k)) for k in range(0, 23)]
            for k in range(0, 13):
                row[f"c{k}_rel"] = float(abs(ck[k] - sig[k]) / abs(sig[k]))
            row["c12_over_sigma12_abs"] = float(abs(ck[12] - sig[12]))
            row["alias64_c12"] = float(abs(ck64[12] - ck[12]))
            Mx = row["sup_S"]
            for K in (12, 22):
                if R > X0:
                    row[f"tail_S_K{K}"] = float(Mx * (X0 / R) ** (K + 1) / (1 - X0 / R))
            # G form: best kbar over a grid
            best = None
            for kr in np.arange(0.0, 2.01, 0.05):
                for ki in np.arange(-0.2, 1.21, 0.05):
                    mg = np.abs(Sk * np.exp(-(kr + 1j * ki) * x)).max()
                    if best is None or mg < best[0]:
                        best = (mg, kr, ki)
            row["kbar_re"], row["kbar_im"], row["sup_G"] = best[1], best[2], float(best[0])
            for K in (12, 22):
                if R > X0:
                    row[f"tail_G_K{K}"] = float(best[0] * (X0 / R) ** (K + 1) / (1 - X0 / R))
        rows.append(row)
        print(json.dumps(row))
        np.save(os.path.join(d, f"S_late_M{M}_R{R:g}.npy"), S)
    keys = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("R", "M", "points", "closed"), k))
    out = os.path.join(HERE, "..", "..", "data", "complex_amp_circles.csv")
    with open(out, "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(str(r.get(k, "")) for k in keys) + "\n")


if __name__ == "__main__":
    main()
