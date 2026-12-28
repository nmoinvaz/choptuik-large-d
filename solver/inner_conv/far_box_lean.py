#!/usr/bin/env python3
"""far_box_lean.py: the certified bound of a tall dense matrix's 2-norm in a fraction of the memory of far_weighted_block.op_upper (#89, proof/A_far_box.md 5.9).

    far_box_lean.py check [--mutate=norestore|nogram|noc]    planted matrices: the bound equals fb.op_upper's to the bit, covers the true norm, and the ladder's
                                                            failing rungs are exercised; exit 1 when a check fails
    far_box_lean.py peak --m=ROWS --n=COLS [--lean=1|0]      peak resident memory of the old and the lean routine on a random matrix of that shape

op_upper(M) forms the Gram matrix H, its real embedding, and for every rung of its ladder the matrices t I - Hs, c I, B = A - c I and the Cholesky factor: six or more
(2m)^2 float64 matrices at once, besides M and its conjugate. The lean routine makes the same float operations in the same order and so returns the same number: the
M goes once H exists, H is symmetrized into the embedding in strips, and the ladder keeps one working
matrix that is rebuilt from the embedding after every failed Cholesky and factored in place. Peak: M and H, then the embedding, the working matrix and H."""
import os
import sys

import numpy as np
import scipy.linalg as sla
import scipy.linalg.blas as blas
import scipy.linalg.lapack as lapack

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
_argv = sys.argv; sys.argv = sys.argv[:1]
import far_weighted_block as fb  # noqa: E402
sys.argv = _argv
DELTAS = (1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1, 1.0)


def gram(M):
    """H = M^H M (rows >= columns) or M M^H as op_upper forms it; the conjugate copy of M is a second M in memory for the length of the product (zgemm with the conjugate flag
    on M itself differs in the last bits: 4e-14 on a 300 x 120 case, so the same bits ask for the same expression)"""
    return (M.conj().T @ M) if M.shape[0] >= M.shape[1] else (M @ M.conj().T)


def embed(H, strip=2048):
    """real_embed((H + H^H) / 2) as one float64 matrix, filled in strips"""
    m = H.shape[0]; Hs = np.empty((2 * m, 2 * m))
    for i0 in range(0, m, strip):
        i1 = min(m, i0 + strip); S = (H[i0:i1] + H.conj().T[i0:i1]) / 2
        Hs[i0:i1, :m] = S.real; Hs[i0:i1, m:] = -S.imag; Hs[m + i0:m + i1, :m] = S.imag; Hs[m + i0:m + i1, m:] = S.real
    return Hs


def pd_in_place(Wk, mutate=None):
    """fb.verified_pd of the symmetric matrix Wk, which is destroyed: its Cholesky factor is formed in place"""
    n = Wk.shape[0]; tr = float(np.trace(Wk))
    if tr <= 0 or n * fb.gam(n + 1) > 0.25: return False
    c = fb.gam(n + 1) * tr / (1 - n * fb.gam(n + 1)) * 1.01 + 2 * fb.U * float(np.linalg.norm(Wk)) * 1.01 + 1e-300
    if mutate == "gram": c = 0.0
    di = np.arange(n); Wk[di, di] = Wk[di, di] - c
    _, info = lapack.dpotrf(Wk.T, lower=1, overwrite_a=1, clean=0)
    return info == 0


def op_upper_lean(make, mutate=None, deltas=DELTAS):
    """(bound + wround, float norm, rung) of the matrix make() returns, as fb.op_upper(M)[0] + fb.wround(M); the caller keeps no reference to M. The bound equals the old one when the
    Cholesky verdicts agree (the Gram product is the old expression)"""
    M = np.asarray(make(), complex); wr = fb.wround(M); k = max(M.shape); fro2 = float((np.abs(M) ** 2).sum()); H = gram(M); del M
    egram = 2 * fb.gam(k + 4) * fro2 * (1 if mutate != "nogram" else 0); lam = float(np.linalg.eigvalsh(H)[-1]); m = H.shape[0]
    Hs = embed(H); del H; n = 2 * m; di = np.arange(n); dg = Hs[di, di].copy(); Wk = np.empty_like(Hs)
    for d in deltas:
        t = lam * (1 + d) if mutate != "nogram" else lam * (1 - 1e-3)
        if mutate != "norestore" or d == deltas[0]: np.negative(Hs, out=Wk)
        Wk[di, di] = t - dg
        if pd_in_place(Wk, "gram" if mutate == "noc" else None): return float(np.sqrt(t * (1 + 1e-14) + egram) * fb.MARG) + wr, float(np.sqrt(lam)), d
    return float("inf"), float(np.sqrt(lam)), None


def check():
    rng = np.random.default_rng(7); bad = 0
    def ok(c, msg):
        nonlocal bad; print(("  ok   " if c else "  FAIL ") + msg); bad += not c
    for (r, c, cond) in ((300, 120, 1.0), (257, 90, 1e-3), (80, 200, 1.0), (400, 160, 1e6)):
        M = rng.standard_normal((r, c)) + 1j * rng.standard_normal((r, c)); M = M * (np.logspace(0, -np.log10(cond), c) if cond > 1 else 1)
        for dl in (DELTAS, (1e-16, 1e-15) + DELTAS):
            ub, fl = fb.op_upper(M, deltas=dl); old = ub + fb.wround(M); new, fl2, rung = op_upper_lean(lambda: M.copy(), MUTATE, dl)
            true = float(np.linalg.norm(M, 2)); fr = f"{r}x{c} cond {cond:g} rungs {dl[:2]}"
            ok(new == old, f"{fr}: lean {new!r} = old {old!r}, rung {rung}") if MUTATE is None else ok(new == old and new >= true, f"{fr}: lean {new!r} old {old!r} true {true!r}")
            ok(new >= true, f"{fr}: bound {new:.12g} >= the 2-norm {true:.12g}")
    print("check passed" if not bad else f"check FAILED ({bad})"); return 1 if bad else 0


def peak():
    import resource
    m, n = int(KW["m"]), int(KW["n"]); rng = np.random.default_rng(1)
    def make():
        A = np.empty((m, n), complex); A.real = rng.standard_normal((m, n)); A.imag = rng.standard_normal((m, n)); return A * 1e-3
    import time
    t0 = time.time()
    if KW.get("lean", "1") == "1": r = op_upper_lean(make)
    else: M = make(); r = (fb.op_upper(M)[0] + fb.wround(M),); del M
    print(f"lean={KW.get('lean', '1')} shape {m}x{n}: {r[0]!r} in {time.time() - t0:.0f} s, peak {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2.0 ** 30 if sys.platform == "darwin" else 2.0 ** 20):.2f} GiB")
    return 0


if __name__ == "__main__":
    cmd = POS[0] if POS else "check"
    sys.exit({"check": check, "peak": peak}[cmd]())
