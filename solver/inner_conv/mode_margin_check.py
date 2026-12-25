#!/usr/bin/env python3
"""mode_margin_check.py: how large a change of the modes' monodromy the count of growing modes tolerates, in several weights (#361, proof/A_all_modes_tail_review.md).

    mode_margin_check.py CENTER.json [--J=80] [--N=60] [--T=1,0.9,0.8] [--out=FILE.csv] [--mutate=small]

The matrices are mode_second.py's (lam_nu); the monodromy is made here, by fourth-order Magnus steps, and shares no code with review_mode_tail.py.  The three
closed-form modes are split off.  For each T the coefficients of power j are taken times T^-j, which changes no eigenvalue but changes every norm.  The table gives
the smallest 2-norm of a change of the quotient that puts a multiplier on the line Re lambda = -0.1.  That change is then planted into the whole monodromy: at 0.5
times its size the count must stay, at 1.5 or -1.5 times it must move.  --mutate=small plants 0.5 in place of 1.5 (exit 1).  Float64: an estimate, not a bound.
data/mode_margin.csv: --J=48 and --J=80 with the default weights, --out=solver/inner_conv/data/mode_margin.csv --add=1 for the second.  Needs numpy, scipy."""
import csv
import os
import sys

import numpy as np
from scipy.linalg import expm, qr

ARGS = sys.argv[1:]; kw = dict(a[2:].split("=", 1) for a in ARGS if a.startswith("--")); path = next((a for a in ARGS if not a.startswith("--")), None)
sys.argv = ["mode_second.py", path or "", "none"]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mode_second as ms  # noqa: E402


def matrices(F, J, N):
    """the harmonics of the system's matrix in the scaled coordinates (h, k / s), and its diagonal"""
    Lam = ms.lam_nu(F, J, N); n = J + 1; s = np.concatenate([np.ones(n), np.sqrt(2 * (np.arange(n) + 1) / F["rho"])]); C = np.zeros((2 * N + 1, 2 * n, 2 * n), complex)
    for r in range(2):
        for c in range(2): C[:, r * n:(r + 1) * n, c * n:(c + 1) * n] = np.moveaxis(Lam[r, c], -1, 0)
    return C * s[None, None, :] / s[None, :, None], np.concatenate([2.0 * np.arange(n) + 1, 2.0 * np.arange(n) + 2]), s


def monodromy(C, D, om, K):
    """over half a period in theta: K Magnus steps of order 4"""
    nus = np.arange(len(C)) - len(C) // 2; h = np.pi / K; M = np.eye(len(D), dtype=complex); g = np.sqrt(3) / 6
    A = lambda th: (np.tensordot(np.exp(1j * nus * th), C, axes=(0, 0)) - np.diag(D)) / om
    for k in range(K):
        a, b = A((k + 0.5 - g) * h), A((k + 0.5 + g) * h); M = expm(h / 2 * (a + b) + np.sqrt(3) / 12 * h * h * (b @ a - a @ b)) @ M
    return M


def nearest(Mq):
    """min over |z| = 1 of the smallest singular value of z - Mq: value, angle and the change that reaches it"""
    I = np.eye(len(Mq)); f = lambda t: np.linalg.svd(np.exp(1j * t) * I - Mq, compute_uv=False)[-1]; ts = np.linspace(0, 2 * np.pi, 361); t = ts[int(np.argmin([f(x) for x in ts]))]
    for step in (2e-3, 2e-4, 2e-5):
        g = t + np.linspace(-10, 10, 21) * step; t = g[int(np.argmin([f(x) for x in g]))]
    U, S, V = np.linalg.svd(np.exp(1j * t) * I - Mq); return S[-1], t, S[-1] * np.outer(U[:, -1], V[-1])


def main():
    if not path: print(__doc__); return 2
    J, N = int(kw.get("J", 80)), int(kw.get("N", 60)); F = ms.fld(path); C, D, s = matrices(F, J, N); M1, M2 = (monodromy(C, D, F["om"], K) for K in (400, 800))
    M = M2 + (M2 - M1) / 15; R, share = ms.sel_vectors(F, J, s); sc = np.exp(0.1 * np.pi / F["om"]); j = np.concatenate([np.arange(J + 1.0)] * 2); rows = []; ok = True
    print(f"J = {J}, |nu| <= {N}: |M| = {np.linalg.norm(M, 2):.4f}; 400 against 800 steps {np.linalg.norm(M1 - M2, 2):.1e}; closed forms' share beyond J {share:.1e}", flush=True)
    count = lambda X: int((np.abs(np.linalg.eigvals(X)) > 1).sum())
    for T in map(float, kw.get("T", "1,0.95,0.9,0.85,0.8").split(",")):
        w = T ** -j; X = sc * M * w[:, None] / w[None, :]; Q = qr(R * w[:, None])[0][:, 3:]; d, t, E = nearest(Q.conj().T @ X @ Q); big = 0.5 if kw.get("mutate") == "small" else 1.5
        c = [count(X + a * Q @ E @ Q.conj().T) for a in (0, 0.5, big, -big)]; good = c[0] == c[1] and (c[2] != c[0] or c[3] != c[0]); ok &= good
        print(f"  T = {T}: smallest change {d:.3e} (|M| {np.linalg.norm(X, 2):.3g}); multipliers outside with 0, 0.5, {big}, -{big} times it: {c}  {'ok' if good else 'FAIL'}", flush=True)
        rows.append([J, N, T, f"{d:.4e}", f"{np.linalg.norm(X, 2):.6g}", *c])
    if "out" in kw:
        new = kw.get("add") != "1"
        with open(kw["out"], "w" if new else "a", newline="") as f:
            o = csv.writer(f, lineterminator="\n")
            if new: o.writerow(["J", "N", "weight_T", "smallest_change", "norm_M", "count_0", "count_half", "count_plus", "count_minus"])
            o.writerows(rows)
    print("PASS" if ok else "FAIL"); return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
