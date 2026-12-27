#!/usr/bin/env python3
"""far_box_rate.py: the rate of the section's product against a real dgemm, at the thread count of the environment (#89 step 2a)

    OPENBLAS_NUM_THREADS=T far_box_rate.py [--reps=3 --n=24 --nc=948 --nra=216 --nrb=217 --sq=3000 --regroup=1]
        prints one JSON line: dgemm GFlop/s (2 m n k), the section's Matrices.mul GFlop/s (8 m n k per complex product) and, with --regroup=1, the same product as one real product per power
"""
import json
import os
import sys
import time

import numpy as np

KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
_argv = sys.argv; sys.argv = sys.argv[:1]
import nk_point as nk  # noqa: E402
sys.argv = _argv


class Stub:
    dt = complex; lo = 0
    toep = nk.Matrices.toep; mul = nk.Matrices.mul


def spread(x): return dict(best=min(x), mean=float(np.mean(x)), worst=max(x))


def main():
    reps = int(KW.get("reps", 3)); n = int(KW.get("n", 24)); nc = int(KW.get("nc", 948)); nra = int(KW.get("nra", 216)); nrb = int(KW.get("nrb", 217)); sq = int(KW.get("sq", 3000))
    rng = np.random.default_rng(1); out = dict(threads=os.environ.get("OPENBLAS_NUM_THREADS"), n=n, nc=nc, nra=nra, nrb=nrb, sq=sq)
    A = rng.standard_normal((sq, sq)); B = rng.standard_normal((sq, sq)); A @ B; r = []
    for _ in range(reps): t = time.perf_counter(); A @ B; r.append(2.0 * sq ** 3 / (time.perf_counter() - t) / 1e9)
    out["dgemm_gflops"] = spread(r)
    s = Stub(); s.N1 = n - 2; h = (nra + nrb) // 2 + 2; s.f = {"W": rng.standard_normal((n, 2 * h + 1)) + 1j * rng.standard_normal((n, 2 * h + 1))}
    ra = np.arange(-nra + 1, nra, 2)[:nra]; rb = np.arange(-nrb + 1, nrb, 2)[:nrb] if False else np.arange(-(nrb // 2) * 2, (nrb // 2) * 2 + 1, 2)[:nrb]
    X = rng.standard_normal((n, len(rb), nc)) + 1j * rng.standard_normal((n, len(rb), nc)); flop = 8.0 * len(ra) * len(rb) * nc * sum(n - d for d in range(n)); s.mul("W", ra, rb, X); r = []
    for _ in range(reps): t = time.perf_counter(); s.mul("W", ra, rb, X); r.append(flop / (time.perf_counter() - t) / 1e9)
    out["section_mul_gflops"] = spread(r)
    if KW.get("regroup", "1") == "1":
        T = s.toep("W", ra, rb); r = []
        def reg():
            o = np.zeros((n, len(ra), nc), complex)
            for d, t in enumerate(T[:n]):
                m = n - d; Y = X[:m].transpose(1, 0, 2).reshape(len(rb), m * nc); o[d:] += (t @ Y).reshape(len(ra), m, nc).transpose(1, 0, 2)
            return o
        reg(); [r.append(0.0) for _ in range(0)]
        for _ in range(reps): t = time.perf_counter(); reg(); r.append(flop / (time.perf_counter() - t) / 1e9)
        out["regrouped_gflops"] = spread(r)
    print(json.dumps(out)); return 0


sys.exit(main())
