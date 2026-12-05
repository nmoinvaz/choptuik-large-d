#!/usr/bin/env python3
"""Solves the held system at a state whose p1 harmonics were reset by patch_hats.py, so that the next harmonic's release
starts from a held solution, as one that follows its predecessor's release does (#1161).

patch_hats.py moves p1's samples and nothing else: the state's target residual rises from 1e-57 to the size of the shift
(1.1e-18 for D 50000's h15 hat), so release_ls's first outer step would be a full step at once, and its pending dDelta
would be the old value's, not the hat's. This script runs release_ls's inner solve for harmonic K at the state's own
held values and nothing more: the system with harmonics up to K - 2 free and K..kmax held at the values in the state,
by the Newton-Krylov loop (form_s_nk.NK.newton) release_ls uses, from the state's preconditioner. The held values are
not moved. The result is saved with its preconditioner beside it, which release_ls --harm K, ... finds by default.

    python3 hats_reconverge.py HP STATE OUT.npz K [--kmax=23] [--threads=5] [--tol=1e-48] [--it_in=6] [--halvings=6]
                               [--nk_pc=PATH] [--nk_log=PATH]

Exits 1 when the solve does not converge or the held harmonics moved by more than 1e-40, and writes nothing then."""
import os
import sys
import time


def main(argv):
    pos = [a for a in argv if not a.startswith("--")]
    flags = dict((a[2:].split("=", 1) + ["1"])[:2] for a in argv if a.startswith("--"))
    hp, path, out, k = pos[0], pos[1], pos[2], int(pos[3])
    sys.path.insert(0, hp)
    import numpy as np
    import mpmath as mp
    from form_s import HeldS, make_solver_s
    from form_s_nk import NK
    from octo_corrector import delta_digits, load_o, save_o
    from pinning import band_coeffs, band_field

    kmax, tol = int(flags.get("kmax", 23)), float(flags.get("tol", "1e-48"))
    z8, meta = load_o(path)
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    kw = dict(kt=meta.get("kt", 36), kc=meta["kc"], ks=meta["ks"], threads=int(flags.get("threads", 5)),
              segs=meta["segs"], mob=meta.get("hmob", 0.0))
    held_in = list(range(k, kmax + 1, 2))
    pcp = flags.get("nk_pc", "auto")
    if pcp == "auto":
        pcp = path[:-4] + "_pc.npz" if os.path.exists(path[:-4] + "_pc.npz") else ""
    nk = NK(flags.get("nk_log", out[:-4] + "_nk.jsonl"), meta, hexp=210, central=False, max_products=25, pc_path=pcp)

    def held(z):
        return band_coeffs(np.asarray(z[0])[:M], np.asarray(z[1])[:M], M, held_in, exact=True,
                           rest=[np.asarray(p)[:M] for p in z[2:]])
    co = held(z8)
    s_in = HeldS(make_solver_s(D, M, nodes, kfreeze=k - 2, **kw), M, K, band_field(co, held_in, M, parts=8))
    print(f"hats_reconverge from {os.path.basename(path)}: D {float(D):.6g}, held {held_in}, Delta {delta_digits(z8, 40)}",
          flush=True)
    t0 = time.time()
    zt, conv, recs = nk.newton(s_in, z8, tol, int(flags.get("it_in", 6)), int(flags.get("halvings", 6)), k - 2,
                               f"hats h{k} held re-converge")
    floor = bool(recs and recs[-1].get("floor"))
    got = held(zt)
    moved = max(max(abs(g[0] - c[0]), abs(g[1] - c[1])) for g, c in zip(got, co))
    last = recs[-1].get("F_new", recs[-1].get("F")) if recs else float("nan")
    print(f"hats_reconverge: {'converged' if conv else 'floor' if floor else 'NOT converged'} in {len(recs)} steps, |F| "
          f"{last:.3e} ({time.time() - t0:.0f} s), held harmonics moved {mp.nstr(moved, 3)} (bar 1e-40), Delta "
          f"{delta_digits(zt, 40)}", flush=True)
    if not ((conv or floor) and moved <= mp.mpf("1e-40")):
        print("FAIL: no held solution; nothing written")
        return 1
    m = dict(meta)
    m["reconverged"] = f"held {held_in} at the state's values, from {os.path.basename(path)}"
    save_o(out, zt, m)
    nk.saved = False
    nk.save_beside(out)
    print(f"saved {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
