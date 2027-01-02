"""The closing number 4 S^2 K2 eps of the second run's S (float64 sweep or double-double), from the tables of the matrix step. Every
input is read from a file: S from the per-block CSV of `cone_matrix.py ssum --csv` (columns S_float, rounding_margin, S_rows), L, rho,
eps, c_D, c_conv from data/exist2_matrix_close.csv, b from the command line. K2 = 2 L / rho + 2 (c_D + b c_conv) L (cone_matrix.py t_part).

    python3 closing_estimate.py data/exist2_matrix_S_run2_float64.csv --b 1.5356e4 [--kappa 0.217 --transport 1.56e3]
        S, S_rows and 4 S^2 K2 eps for S_float, S_float + margin, S_rows, S_rows + margin; with --kappa and --transport each S is
        replaced by (S + transport) / (1 - kappa) (notes/SECOND_EXISTENCE_D4_matrix.md section 10)
    python3 closing_estimate.py ... --mutate=halved    S halved: the closing numbers must then differ from the unmutated ones (exit 1)
"""
import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def read_close(path):
    d = {}
    with open(path) as f:
        for row in csv.DictReader(f):
            d[row["entry"]] = row["value"]
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--b", type=float, required=True)
    ap.add_argument("--kappa", type=float)
    ap.add_argument("--transport", type=float)
    ap.add_argument("--close", default=os.path.join(HERE, "data", "exist2_matrix_close.csv"))
    ap.add_argument("--mutate")
    a = ap.parse_args()
    c = read_close(a.close)
    L, rho, eps = float(c["L"]), float(c["rho"]), float(c["eps"])
    cD, cc = (float(x) for x in c["c_D, c_conv"].split(","))
    K2 = 2 * L / rho + 2 * (cD + a.b * cc) * L
    with open(a.csv) as f:
        rows = list(csv.DictReader(f))
    S = [float(r["S_float"]) for r in rows]
    M = [float(r["rounding_margin"]) for r in rows]
    R = [float(r["S_rows"]) for r in rows]
    if a.mutate == "halved":
        S, M, R = ([x / 2 for x in v] for v in (S, M, R))
    cs = {
        "S_float": max(S),
        "S_float + margin": max(s + m for s, m in zip(S, M)),
        "S_rows": max(R),
        "S_rows + margin": max(r + m for r, m in zip(R, M)),
    }
    print(f"K2 = {K2:.4e} (b = {a.b:g}), eps = {eps:.4e}; worst block of S_float {S.index(max(S))}, of S_rows {R.index(max(R))}")
    out = {}
    for k, v in cs.items():
        w = v if a.kappa is None else (v + a.transport) / (1 - a.kappa)
        out[k] = 4 * w * w * K2 * eps
        print(f"{k:18s} {v:.4e}  used {w:.4e}  4 S^2 K2 eps {out[k]:.4f}")
    if a.mutate:
        ref = 4 * max(float(r["S_float"]) for r in rows) ** 2 * K2 * eps
        if a.kappa is None and abs(out["S_float"] - ref) > 1e-3 * ref:
            print("FAIL (control): the mutation changed the closing number")
            sys.exit(1)


if __name__ == "__main__":
    main()
