#!/usr/bin/env python3
"""The near-null directions of the tilted solve's f64 Jacobian J at a state: the p smallest singular values of J and
their right vectors (unknowns) and left vectors (equations), by subspace inverse iteration on J^T J with one LU of J.
Each vector is mapped onto its blocks of M samples (the centre's two fields, four fields per node, the end's two, as
lowD_dd.fill_tail orders them, and Delta) and, per block, onto bands of k/M of the field's harmonics (odd fields odd
k, even fields even k; the bands of p1_bands.py).

    python3 i1153/nullvec.py STATE.npz OUT.json [--p 4] [--its 6] [--threads 8] [--mutate=none|plant|plant_left]

The chart and plan are pilot.py's for a tilted state (its stored segs, h, h'), so J is the Jacobian of the walk's
Newton calls (jac f64). Dense: 8 n^2 bytes for J and as much for its LU (2.3 GB each at M 384 with 11 nodes); the
script raises HP_DENSE_M_MAX to the state's M. Control --mutate=plant: J is replaced by J (I - v0 v0^T), singular
along a planted unit vector v0 (node 2's third field, harmonics k/M 0.85-0.95), and the first right vector must be v0
(|cos| > 1 - 1e-8) with sigma_1 at the rounding floor (below 1e3 eps max|pivot|); the script exits 1 when the
control's vector is not found. A state with |F| above 1e-6 is refused (J away from a solution), unless --allow_far.

The step: the Newton step dz = -J^-1 F at the state, by the same LU, split into its part in the span of the p right
vectors and the rest, with each vector's coefficient -(u_i . F) / sigma_i beside the step's own (x_i . dz). The plant
control also needs more than 0.999 of |dz|^2 in that span; --mutate=plant_left splits the step on the left vectors
instead and must fail.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))

EDGES = [(0, .5), (.5, .8), (.8, .9), (.9, .95), (.95, 1.0001)]


def layout(K):
    """(name, parity) of each block of M unknowns, in the order of the state vector"""
    names = [("centre f0", "odd"), ("centre f1", "even")]
    for i in range(K):
        names += [(f"node {i} f{j}", par) for j, par in enumerate(["odd", "odd", "even", "even"])]
    return names + [("end f0", "odd"), ("end f1", "even")]


def spectrum(f, parity):
    """(k, |c_k|) of a field on the half grid: odd k for an antiperiodic field, even k for a periodic one"""
    M = len(f)
    c = np.abs(np.fft.rfft(np.r_[f, -f] if parity == "odd" else np.r_[f, f])) / M
    k = np.arange(len(c))
    keep = (k % 2 == 1) if parity == "odd" else (k % 2 == 0)
    return k[keep], c[keep]


def bands(f, parity):
    """the fraction of the field's harmonic energy in each band of k/M"""
    M = len(f)
    k, c = spectrum(f, parity)
    e = c ** 2
    tot = e.sum()
    r = k / M
    return [float(e[(r >= a) & (r < b)].sum() / tot) if tot > 0 else 0.0 for a, b in EDGES]


def describe(v, M, names, top=6):
    """the blocks holding most of the unit vector v, with each one's band fractions"""
    nb = len(names)
    share = [float(np.sum(v[j * M:(j + 1) * M] ** 2)) for j in range(nb)]
    out = []
    for j in np.argsort(share)[::-1][:top]:
        out.append(dict(block=names[j][0], share=share[j], bands=bands(v[j * M:(j + 1) * M], names[j][1])))
    return dict(delta=float(v[-1] ** 2), blocks=out,
                band_total=[float(sum(share[j] * bands(v[j * M:(j + 1) * M], names[j][1])[i] for j in range(nb)))
                            for i in range(len(EDGES))])


def planted(n, M, names):
    """a unit vector on node 2's third field (even), harmonics with k/M in 0.85-0.95"""
    j = next(i for i, (nm, _) in enumerate(names) if nm == "node 2 f2")
    x = np.pi * np.arange(M) / M
    f = sum(np.cos(k * x) for k in range(0, M) if k % 2 == 0 and .85 <= k / M < .95)
    v = np.zeros(n)
    v[j * M:(j + 1) * M] = f
    return v / np.linalg.norm(v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("out")
    ap.add_argument("--p", type=int, default=4)
    ap.add_argument("--its", type=int, default=6)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--mutate", default="none", choices=["none", "plant", "plant_left"])
    ap.add_argument("--allow_far", action="store_true", help="a state far from a solution (tests only)")
    a = ap.parse_args()
    from hpkernel.driver import load
    zh, zl, meta = load(a.state)
    M, K = int(meta["M"]), len(meta["nodes"])
    os.environ["HP_DENSE_M_MAX"] = str(max(M, int(os.environ.get("HP_DENSE_M_MAX", "0") or 0)))
    import scipy.linalg as sl
    from i1153.pilot import Chart, start_state
    names = layout(K)
    zh, zl, meta, segs_t, iv = start_state(zh, zl, meta)
    n = len(zh)
    if n != len(names) * M + 1:
        sys.exit(f"{a.state}: {n} unknowns, not {len(names)} blocks of M {M} plus Delta")
    t0 = time.time()
    ch = Chart(zh, zl, meta, a.threads, 1.45e-3, 5.5, 0, 1e-30, 0.05, segs_t, iv, log=lambda m: print(m, flush=True))
    F = ch.F(zh, zl)
    if not F <= 1e-6 and not a.allow_far:
        sys.exit(f"{a.state}: |F| {F:.3e} on its chart is above 1e-6: not a solution there")
    J = np.asarray(ch.s.jacobian_f64(zh, zl))
    t_jac = time.time() - t0
    print(f"{os.path.basename(a.state)}: D {meta['D']} M {M} K {K} n {n}; |F| {F:.3e}; J in {t_jac:.0f} s", flush=True)
    v0 = None
    if a.mutate.startswith("plant"):
        v0 = planted(n, M, names)
        J -= np.outer(J @ v0, v0)
    t1 = time.time()
    lu = sl.lu_factor(J, overwrite_a=False, check_finite=True)
    piv = np.abs(np.diag(lu[0]))
    t_lu = time.time() - t1
    print(f"LU in {t_lu:.0f} s; |pivots| {piv.min():.3e} .. {piv.max():.3e}", flush=True)
    rng = np.random.default_rng(a.seed)
    V, _ = np.linalg.qr(rng.standard_normal((n, a.p)))
    hist = []
    for it in range(a.its):
        W = sl.lu_solve(lu, V, trans=1)          # J^T W = V
        W = sl.lu_solve(lu, W, trans=0)          # J X = W, so X = (J^T J)^-1 V
        V, _ = np.linalg.qr(W)
        U, s, Wt = np.linalg.svd(J @ V, full_matrices=False)
        hist.append([float(x) for x in s[::-1]])
        print(f"iteration {it + 1}: sigma " + ", ".join(f"{x:.3e}" for x in s[::-1]), flush=True)
    # Ritz vectors: right x_i = V w_i, left u_i = J x_i / sigma_i, smallest first
    order = np.argsort(s)
    rights = V @ Wt.T[:, order]
    lefts = U[:, order]
    sig = s[order]
    res = []
    for i in range(a.p):
        x, u = rights[:, i], lefts[:, i]
        res.append(dict(sigma=float(sig[i]), resid=float(np.linalg.norm(J @ x - sig[i] * u)),
                        right=describe(x, M, names), left=describe(u, M, names)))
    fh, fl = ch.s.residual(zh, zl)
    f = np.asarray(fh) + np.asarray(fl)
    dz = -sl.lu_solve(lu, f)
    X = lefts if a.mutate == "plant_left" else rights
    along = X.T @ dz
    part = X @ along
    coef = -(lefts.T @ f) / sig                 # dz's coefficient on x_i, from J = sum sigma_i u_i x_i^T
    nz = float(np.linalg.norm(dz))
    step = dict(max_dz=float(np.abs(dz).max()), norm_dz=nz, share=float(np.linalg.norm(part) ** 2 / nz ** 2),
                max_rest=float(np.abs(dz - part).max()), max_part=float(np.abs(part).max()),
                max_each=[float(abs(along[i]) * np.abs(X[:, i]).max()) for i in range(a.p)],
                dz_delta=float(dz[-1]), part_delta=float(part[-1]),
                along=[float(x) for x in along], coef=[float(x) for x in coef],
                rest=describe((dz - part) / max(np.linalg.norm(dz - part), 1e-300), M, names))
    print(f"step: max|dz| {step['max_dz']:.3e}, |dz| {nz:.3e}, {step['share']:.6f} of |dz|^2 along the {a.p} vectors, "
          f"max|rest| {step['max_rest']:.3e}", flush=True)
    for i in range(a.p):
        print(f"  x_{i + 1} . dz {along[i]:+.3e}, -(u_{i + 1} . F) / sigma_{i + 1} {coef[i]:+.3e}")
    rec = dict(state=os.path.basename(a.state), D=meta["D"], M=M, K=K, n=n, F=F, mutate=a.mutate, p=a.p, its=a.its,
               piv_min=float(piv.min()), piv_max=float(piv.max()), t_jac=t_jac, t_lu=t_lu, sigma_history=hist,
               vectors=res, bands=[f"{x:g}-{min(y, 1):g}" for x, y in EDGES], step=step)
    ok = True
    if v0 is not None:
        cos = abs(float(rights[:, 0] @ v0))
        rec["plant_cos"] = cos
        ok = cos > 1 - 1e-8 and sig[0] < 1e3 * np.finfo(float).eps * piv.max() and step["share"] > 0.999
        print(f"plant: |cos(v1, v0)| {cos:.12f}, sigma_1 / sigma_2 {sig[0] / sig[1]:.2e}, step share {step['share']:.6f}: "
              f"{'found' if ok else 'NOT FOUND'}")
    with open(a.out, "w") as fh:
        json.dump(rec, fh, indent=1)
    for i, r in enumerate(res):
        print(f"\nsigma_{i + 1} {r['sigma']:.3e} (residual {r['resid']:.1e})")
        for side in ("right", "left"):
            d = r[side]
            print(f"  {side}: Delta {d['delta']:.1e}; bands " + ", ".join(f"{b} {x:.2f}" for b, x in zip(rec["bands"], d["band_total"])))
            for b in d["blocks"][:4]:
                print(f"    {b['block']:12s} {b['share']:.3f}  " + " ".join(f"{x:.2f}" for x in b["bands"]))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
