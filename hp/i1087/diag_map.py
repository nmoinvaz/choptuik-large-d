#!/usr/bin/env python3
"""#1087: where the chain's form-A state fails form S's held system (the control's start residual, 6.8e-13 at the
chain's base with its own u horizon, ks and plan). Prints the residual per block and per row group:
  form A, kfreeze 3, the state's ks and plan (Solver.residual_o): every block, the held rows carrying h itself;
  form S, the same, the state mapped by a_to_s (a, a_h dropped), with and without the held offset (form_s.HeldS);
and for the largest form-S rows their index, block and field (p, m, c of the block's node, or p1/c0 at the centre);
then the full (unfrozen) p mismatch at the horizon junction in both forms by odd harmonic, and the m, c and a mismatches.
--ks LIST instead prints, for each horizon order in LIST, the full junction mismatch of both forms (p harmonics 1, 3,
5, max m, max c): an order the series has converged at leaves them unchanged.

    cd hp && python3 i1087/diag_map.py STATE.npz [--threads 1] [--ks 200,250,293,350]
"""
import os
import sys

HP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HP)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402


def ks_scan(z8, m, kss, thr):
    """the full (unfrozen) junction mismatch of the state in form A and, mapped by a_to_s, in form S, at each horizon
    order ks (the state's plan, kt, kc): a series truncated at the state's own ks moves its value with ks"""
    from form_s import a_to_s, make_solver_s
    from hpkernel.driver import make_solver
    from pinning import band_coeffs
    M, nodes = int(m["M"]), list(m["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(m["D_str"])
    segs = [list(map(float, g)) for g in m["segs"]]
    zS = a_to_s([np.asarray(p) for p in z8], M, K)
    print(f"state ks {m['ks']}, nodes {nodes}; junction mismatch per ks: p harmonics 1, 3, 5 | max m | max c "
          "(form A; form S)", flush=True)
    for ks in kss:
        kw = dict(kt=int(m["kt"]), kc=int(m["kc"]), ks=ks, threads=thr)
        out = []
        for form in ("A", "S"):
            if form == "A":
                so = make_solver(D, M, nodes=nodes, kfreeze=None, **kw)
                so.set_segs(segs)
                G, nb, z = so.residual_o([np.ascontiguousarray(p) for p in z8]), 4 * M, None
            else:
                so = make_solver_s(D, M, nodes, kfreeze=None, segs=segs, mob=0.0, **kw)
                G, nb = so.residual_s([np.ascontiguousarray(p) for p in zS]), 3 * M
            g = [np.asarray(q)[K * nb:K * nb + M] for q in G]
            co = band_coeffs(g[0], g[1], M, [1, 3, 5], exact=True, rest=g[2:])
            hs = [float(mp.sqrt(a ** 2 + b ** 2)) for a, b in co]
            mm = np.abs(np.asarray(G[0])[K * nb + M:K * nb + 2 * M]).max()
            cc = np.abs(np.asarray(G[0])[K * nb + 2 * M:K * nb + 3 * M]).max()
            out.append(f"{form}: {hs[0]:.3e} {hs[1]:.3e} {hs[2]:.3e} | {mm:.3e} | {cc:.3e}")
        print(f"  ks {ks:4d}  " + "   ".join(out), flush=True)
    return 0


def main(argv):
    from form_s import HeldS, a_to_s, blocks_s, held_field, make_solver_s
    from hpkernel.driver import make_solver
    from octo_corrector import load_o
    path = argv[0]
    thr = int(argv[argv.index("--threads") + 1]) if "--threads" in argv else 1
    z8, m = load_o(path)
    if "--ks" in argv:
        return ks_scan(z8, m, [int(x) for x in argv[argv.index("--ks") + 1].split(",")], thr)
    M, nodes = int(m["M"]), list(m["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(m["D_str"])
    segs = [list(map(float, g)) for g in m["segs"]]
    kw = dict(kt=int(m["kt"]), kc=int(m["kc"]), ks=int(m["ks"]), threads=thr)
    sa = make_solver(D, M, nodes=nodes, kfreeze=3, **kw)
    sa.set_segs(segs)
    FA = sa.residual_o([np.ascontiguousarray(p) for p in z8])
    vA = np.asarray(FA[0]) + np.asarray(FA[1])
    nb = 4 * M
    print(f"form A (kfreeze 3, ks {kw['ks']}, stored plan): size {len(vA)}; per block of {nb} rows: "
          + " ".join(f"{np.abs(vA[b * nb:(b + 1) * nb]).max():.2e}" for b in range((len(vA) - 1) // nb))
          + f"; phase row {abs(vA[-1]):.2e}", flush=True)
    for b in range((len(vA) - 1) // nb):
        blk = vA[b * nb:(b + 1) * nb]
        print(f"   A block {b}: by M-row group " + " ".join(f"{np.abs(blk[g * M:(g + 1) * M]).max():.2e}" for g in range(4)),
              flush=True)
    zS = a_to_s([np.asarray(p) for p in z8], M, K)
    s = make_solver_s(D, M, nodes, kfreeze=3, segs=segs, mob=0.0, **kw)
    FS = s.residual_s([np.ascontiguousarray(p) for p in zS])
    vS = np.asarray(FS[0]) + np.asarray(FS[1])
    print("form S without the held offset: blocks " + " ".join(f"{x:.2e}" for x in blocks_s(FS, M, K)), flush=True)
    sh = HeldS(s, M, K, held_field(z8, M))
    FH = sh.residual_s([np.ascontiguousarray(p) for p in zS])
    vH = np.asarray(FH[0]) + np.asarray(FH[1])
    print("form S with the held offset:    blocks " + " ".join(f"{x:.2e}" for x in blocks_s(FH, M, K)), flush=True)
    nbS = 3 * M
    for b in range(K + 1):
        blk = vH[b * nbS:(b + 1) * nbS]
        print(f"   S block {b}: by M-row group " + " ".join(f"{np.abs(blk[g * M:(g + 1) * M]).max():.2e}" for g in range(3)),
              flush=True)
    idx = np.argsort(-np.abs(vH))[:8]
    for i in idx:
        b, r = divmod(int(i), nbS)
        print(f"   row {i}: block {b}, group {r // M}, entry {r % M}: {vH[i]:+.3e}", flush=True)
    # the full p mismatch at the horizon junction (no frozen rows) in each form, by odd harmonic: the held system leaves
    # its harmonics >= 5 free, a jump of p that form A (a integrated) and form S (a eliminated) need not read alike
    from pinning import band_coeffs
    ks_all = list(range(1, 2 * M, 2))
    fa = make_solver(D, M, nodes=nodes, kfreeze=None, **kw)
    fa.set_segs(segs)
    GA = fa.residual_o([np.ascontiguousarray(p) for p in z8])
    gA = [np.asarray(q)[(K) * nb:(K) * nb + M] for q in GA]
    fs = make_solver_s(D, M, nodes, kfreeze=None, segs=segs, mob=0.0, **kw)
    GS = fs.residual_s([np.ascontiguousarray(p) for p in zS])
    gS = [np.asarray(q)[K * nbS:K * nbS + M] for q in GS]
    cA = band_coeffs(gA[0], gA[1], M, ks_all, exact=True, rest=gA[2:])
    cS = band_coeffs(gS[0], gS[1], M, ks_all, exact=True, rest=gS[2:])
    cH = band_coeffs(vH[K * nbS:K * nbS + M], np.zeros(M), M, ks_all)
    print("p mismatch at the junction by harmonic k: |form A|, |form S|, |S - A|; form S held row |row|", flush=True)
    for k, a, s_, h in zip(ks_all, cA, cS, cH):
        na = float(mp.sqrt(a[0] ** 2 + a[1] ** 2))
        ns = float(mp.sqrt(s_[0] ** 2 + s_[1] ** 2))
        nd = float(mp.sqrt((s_[0] - a[0]) ** 2 + (s_[1] - a[1]) ** 2))
        print(f"   k {k:2d}: {na:.3e}  {ns:.3e}  {nd:.3e}   {np.hypot(*h):.3e}", flush=True)
    for g, name in ((1, "m"), (2, "c")):
        dA = np.asarray(GA[0])[K * nb + g * M:K * nb + (g + 1) * M]
        dS = np.asarray(GS[0])[K * nbS + g * M:K * nbS + (g + 1) * M]
        print(f"{name} mismatch at the junction: form A {np.abs(dA).max():.3e}, form S {np.abs(dS).max():.3e}", flush=True)
    dA = np.asarray(GA[0])[K * nb + 3 * M:K * nb + 4 * M]
    print(f"a mismatch at the junction (form A only): {np.abs(dA).max():.3e}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
