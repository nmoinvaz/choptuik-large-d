"""The first-order map of the held re-solve (issue #1023, notes/RT_FORMULATION.md 14.1 and 14.1.1): from k runs of
rt_held.py with all k rows of P held (k = 4 in 14.1), each from c moved along a different direction, the k x k map A
from the held offset o = P (z_s - c) to the unfolding unknowns lam, A = Lam O^-1, and its gains, the singular values
of R^T A (the 2-norm of F = -R^T lam per unit 2-norm of o, R the rows r_i of the unfolding).

    python3 solver/rt/rt_held_map.py RAW_ROOT RUNS.jsonl P.npz TAG1,..,TAGk [--floor TAG0]
        [--predict RUNS2.jsonl:TAGa,TAGb,..]
    python3 solver/rt/rt_held_map.py --selftest [--mutate=transpose]

RAW_ROOT is the raw-data checkout the runs were started from (their start and ref paths are relative to it). o is
formed in arb at 192 bits from the stored double-double states; lam is the runs' recorded lam. --floor TAG0 also prints
the noise level of A's gains, TAG0's max|lam| times max|r_i|_2 over the smallest |o|_2. The 4 x 4 algebra is mpmath
at 50 digits. --predict applies the map to other runs (held on the same P with the same unfolding): from each run's
own offset o it prints Phi_pred = max|R^T A o| against the run's Phi.

--selftest plants A with gains 1e-33, 1e-35, 1e-37 and 1e-39 in random bases, forms Lam = A O rounded to f64 as the
runs record it, and must recover the gains to 1e-6. Its control --mutate=transpose uses O^T and must fail.
"""
import os
import sys
import json
import argparse

import numpy as np
import mpmath as mp
import flint

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rt_mpsolve as mps            # noqa: E402
from rt_held import unfold_vector   # noqa: E402


def gains(Lam, O, R, transpose=False):
    """the singular values of R^T A, A = Lam O^-1, largest first; Lam and O are k x k (columns per run), R is k x L"""
    mp.mp.dps = 50
    k = len(R)
    Om = mp.matrix([[mp.mpf(float(v)) for v in row] for row in (O.T if transpose else O)])
    Lm = mp.matrix([[mp.mpf(float(v)) for v in row] for row in Lam])
    A = Lm * Om ** -1
    RR = mp.matrix(k, k)
    for i in range(k):
        for j in range(i, k):
            RR[i, j] = RR[j, i] = mp.fsum(mp.mpf(float(a)) * mp.mpf(float(b)) for a, b in zip(R[i], R[j]))
    Gm = A.T * RR * A
    ev = mp.eigsy(Gm)[0]
    return sorted((mp.sqrt(max(v, 0)) for v in ev), reverse=True), A


def selftest(mutate=None):
    rng = np.random.default_rng(10231)
    L = 2000
    R = unfold_vector(L, k=4)
    s_true = [1e-33, 1e-35, 1e-37, 1e-39]
    # A with R^T A = W diag(s) V^T: A = (R R^T)^-1 R W diag(s) V^T, W orthonormal in R's row space
    Qr = np.linalg.qr(R.T)[0]
    W = Qr @ np.linalg.qr(rng.normal(size=(4, 4)))[0]
    V = np.linalg.qr(rng.normal(size=(4, 4)))[0]
    mp.mp.dps = 50
    Rm = mp.matrix([[mp.mpf(float(v)) for v in row] for row in R])
    RW = mp.matrix([[mp.fsum(mp.mpf(float(R[i, l])) * mp.mpf(float(W[l, j])) for l in range(L)) for j in range(4)]
                    for i in range(4)])
    RR = Rm * Rm.T
    S = mp.diag([mp.mpf(v) for v in s_true])
    A = RR ** -1 * RW * S * mp.matrix(V.T.tolist())
    O = 1e-17 * rng.normal(size=(4, 4))
    Lam = np.array((A * mp.matrix(O.tolist())).tolist(), dtype=float)
    g, _ = gains(Lam, O, R, transpose=(mutate == "transpose"))
    rel = max(abs(float(gi) / s - 1) for gi, s in zip(g, s_true))
    ok = rel <= 1e-6
    print(f"selftest{' --mutate=' + mutate if mutate else ''}: planted gains {s_true}, recovered "
          f"{[f'{float(v):.6e}' for v in g]}, max relative error {rel:.1e} (<= 1e-6): {'PASS' if ok else 'FAIL'}")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("raw_root", nargs="?")
    ap.add_argument("runs", nargs="?")
    ap.add_argument("P", nargs="?")
    ap.add_argument("tags", nargs="?")
    ap.add_argument("--floor", default=None)
    ap.add_argument("--predict", default=None, help="RUNS2.jsonl:TAGa,TAGb: Phi of other runs from this map")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--mutate", default=None, choices=["transpose"])
    a = ap.parse_args()

    def offset(r):
        d, c = np.load(os.path.join(a.raw_root, r["start"])), np.load(os.path.join(a.raw_root, r["ref"]))
        dz = mps.from_dd(d["zh"], d["zl"]) - mps.from_dd(c["zh"], c["zl"])
        return np.array([float((mps.obj(p) * dz).sum().mid()) for p in P])

    if a.selftest:
        return 0 if selftest(a.mutate) else 1
    flint.ctx.prec = 192
    recs = {}
    for line in open(a.runs):
        r = json.loads(line)
        recs[r["tag"]] = r
    tags = a.tags.split(",")
    P = np.load(a.P)["q"]
    k = len(P)
    assert len(tags) == k, f"{len(tags)} runs for {k} held rows"
    O, Lam = np.zeros((k, k)), np.zeros((k, k))
    for j, t in enumerate(tags):
        r = recs[t]
        O[:, j] = offset(r)
        Lam[:, j] = r["lam"]
        print(f"  {t}: start {r['start']}, o {np.array2string(O[:, j], precision=6)}, |o|_2 "
              f"{np.linalg.norm(O[:, j]):.6e}, lam {np.array2string(Lam[:, j], precision=6)}, Phi {r['phi']:.6e}")
    L, seed = recs[tags[0]]["L"], recs[tags[0]].get("unfold_seed", 1023)
    assert all(recs[t].get("unfold_seed", 1023) == seed for t in tags), "the runs used different unfolding rows"
    R = unfold_vector(L, seed=seed, k=k)
    g, A = gains(Lam, O, R)
    print("gains of R^T A (2-norm of F per unit 2-norm of the held offset): "
          + ", ".join(f"{float(v):.4e}" for v in g))
    mp.mp.dps = 50
    sA = mp.svd_r(A, compute_uv=False)
    print("singular values of A (lam per unit offset): " + ", ".join(f"{float(v):.4e}" for v in sA))
    if a.predict:
        path, ptags = a.predict.split(":")
        recs2 = {}
        for line in open(path):
            r = json.loads(line)
            recs2[r["tag"]] = r
        for t in ptags.split(","):
            r = recs2[t]
            assert r.get("unfold_seed", 1023) == seed and os.path.basename(r["q"]) == os.path.basename(a.P), t
            o = offset(r)
            lam = A * mp.matrix([mp.mpf(float(v)) for v in o])
            F = sum(float(lam[i]) * R[i] for i in range(k))
            pred = float(np.abs(F).max())
            print(f"predict {t}: |o|_2 {np.linalg.norm(o):.6e}, Phi {r['phi']:.6e}, Phi_pred {pred:.6e}, "
                  f"ratio {r['phi'] / pred:.6f}")
    if a.floor:
        r0 = recs[a.floor]
        assert r0.get("unfold_seed", 1023) == seed, "the floor run used different unfolding rows"
        noise = max(abs(v) for v in r0["lam"]) * max(np.linalg.norm(R, axis=1)) / min(np.linalg.norm(O, axis=0))
        print(f"noise of the gains from {a.floor}: max|lam| {max(abs(v) for v in r0['lam']):.2e} x max|r_i|_2 "
              f"{max(np.linalg.norm(R, axis=1)):.1f} / min|o|_2 {min(np.linalg.norm(O, axis=0)):.3e} = {noise:.1e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
