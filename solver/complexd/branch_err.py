"""
Error of the real branch against N (#1232, criteria.md A22, I1232-dh370): e_N(D) = |Delta_N - Delta_dd| for N 32, 48, 64 on the real axis,
against the stored dd values of hp/data/delta_all.csv, the spectral fit e = A exp(-b N) from each pair, the N for the target error, and
r = |Delta_48 - Delta_64| / |Delta_32 - Delta_48| (the convergence-rate classifier of A22).

usage: branch_err.py RAWDIR DELTA_ALL.csv [--D 5,4.5,4,3.75,3.5] [--target 1e-4]
RAWDIR is the I1232-dh370 folder (march/pts_A_B_real, pts_A_B_real_N48, br_diag_*, br64_*, roots_real, ctl64_real, inputs/).
"""
import argparse, csv, glob, math, os
import numpy as np


def delta(path):
    return complex(np.load(path)["z"][-1])


def first(*pats):
    for p in pats:
        g = sorted(glob.glob(p))
        if g:
            return g[0]
    return None


def files(raw, D):
    s6, g = f"{D:.6f}", f"{D:g}"
    m = os.path.join(raw, "march")
    n32 = first(f"{m}/pts_A_B_real/D{s6}_+0.000000.npz", f"{raw}/inputs/march_N32_real_to{g}_D{g}_+0.npz")
    n48 = first(f"{m}/pts_A_B_real_N48r/D{s6}_+0.000000.npz", f"{m}/pts_A_B_real_N48/D{s6}_+0.000000.npz", f"{m}/br_diag_{s6}/refine_c_N48_D{g}_+0.npz",
                f"{m}/roots_real/refine_c_N48_D{g}_+0.npz")
    n64 = first(f"{m}/br64_{s6}/refine_c_N64_D{g}_+0.npz", f"{m}/ctl64_real/refine_c_N64_D{g}_+0.npz")
    return n32, n48, n64


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("raw")
    ap.add_argument("csv")
    ap.add_argument("--D", default="5,4.5,4,3.75,3.5")
    ap.add_argument("--target", type=float, default=1e-4)
    a = ap.parse_args()
    dd = {float(r["D"]): float(r["Delta_q0"]) for r in csv.DictReader(open(a.csv)) if r["kind"] == "dd"}
    print(f"{'D':>6} {'e32':>10} {'e48':>10} {'e64':>10} {'b(32,48)':>9} {'b(48,64)':>9} {'N(1e-4)':>8} {'r':>9}")
    for D in [float(x) for x in a.D.split(",")]:
        ref = dd[D]
        f = files(a.raw, D)
        v = [delta(p) if p else None for p in f]
        e = [abs(x - ref) if x is not None else None for x in v]
        b1 = math.log(e[0] / e[1]) / 16 if e[1] else float("nan")
        b2 = math.log(e[1] / e[2]) / 16 if e[2] else float("nan")
        b = b2 if e[2] else b1
        last, Nl = (e[2], 64) if e[2] else (e[1], 48)
        Nt = Nl + math.log(last / a.target) / b if last and b > 0 else float("nan")
        r = abs(v[1] - v[2]) / abs(v[0] - v[1]) if v[2] is not None else float("nan")
        fm = lambda x: f"{x:10.2e}" if x is not None else f"{'-':>10}"
        print(f"{D:>6g} {fm(e[0])} {fm(e[1])} {fm(e[2])} {b1:9.3f} {b2:9.3f} {Nt:8.1f} {r:9.2e}")


if __name__ == "__main__":
    main()
