#!/usr/bin/env python3
"""The target residual release_ls reads at the start of harmonic k's first outer step, at a saved state: max |F| of the
system with harmonics up to k free and k+2..kmax held at the state's own values (form_s.cmd_release_ls's nr). A stage
whose state is a held solution starts at 1e-57 (D 50000's h15, 4.9e-57); a state whose p1 harmonics were reset without the
other unknowns following starts near the size of the reset.

    python3 hats_resid.py HP STATE K [--kmax=23] [--threads=5]

Prints "target |F| <value>" and nothing else on stdout."""
import sys


def main(argv):
    pos = [a for a in argv if not a.startswith("--")]
    flags = dict((a[2:].split("=", 1) + ["1"])[:2] for a in argv if a.startswith("--"))
    hp, path, k = pos[0], pos[1], int(pos[2])
    sys.path.insert(0, hp)
    import numpy as np
    import mpmath as mp
    from form_s import HeldS, make_solver_s
    from octo_corrector import load_o
    from pinning import band_coeffs, band_field

    kmax = int(flags.get("kmax", 23))
    z8, meta = load_o(path)
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    kw = dict(kt=meta.get("kt", 36), kc=meta["kc"], ks=meta["ks"], threads=int(flags.get("threads", 5)),
              segs=meta["segs"], mob=meta.get("hmob", 0.0))
    held_in = list(range(k, kmax + 1, 2))
    held_tg = list(range(k + 2, kmax + 1, 2))
    s0 = make_solver_s(D, M, nodes, kfreeze=k, **kw)
    co = band_coeffs(np.asarray(z8[0])[:M], np.asarray(z8[1])[:M], M, held_in, exact=True,
                     rest=[np.asarray(p)[:M] for p in z8[2:]])
    s = HeldS(s0, M, K, band_field(co[1:], held_tg, M, parts=8)) if held_tg else s0
    F = s.residual_s([np.ascontiguousarray(z8[q]) for q in range(8)])
    print(f"target |F| {float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max()):.6e}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
