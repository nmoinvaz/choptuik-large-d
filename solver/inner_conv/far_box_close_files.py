#!/usr/bin/env python3
"""far_box_close_files.py: far_box_close.py box on centre files that already exist (#89, proof/A_far_box.md 5.13)

    far_box_close_files.py box --dir=DIR [--prefix=r] --ea= --eb= --N= [the options of far_box_close.py box, --start= and --tmp= as there]
    far_box_close_files.py check [--mutate=wrong_e]      the piece reads the files and refuses a file at another e; exit 1 when a check fails

far_box_close.py box makes its own centre at each node by Newton from --start. Here the piece reads DIR/<prefix><k>.npz (prefix r, the refined files; c for the unrefined) instead (k = 0 at the top, far_box_centre.py's numbering: the node i of
the piece, ascending in e, is the file N - 1 - i), so the closing, the nodes' jobs (far_box_job.py, which read the same files) and the box polynomial use one set of centres. A file
whose e is not the node's double is refused. Run from solver/inner_conv."""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")); POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate") if KW.get("mutate") == "wrong_e" else None
PREFIX = KW.get("prefix", "r")
sys.argv = [a for a in sys.argv if not a.startswith(("--dir=", "--prefix=")) and a != "--mutate=wrong_e"]
import far_box_plan as bp  # noqa: E402


class FilePiece(bp.Piece):
    def run(s, sink):
        for i, e in enumerate(s.es):
            k = s.N - 1 - i; f = os.path.join(KW["dir"], f"{PREFIX}{k}.npz"); z = np.load(f); ez = float(z["e"]) + (1e-12 if MUTATE == "wrong_e" else 0.0)
            if ez != float(e): raise SystemExit(f"{f}: e {ez!r} is not node {k}'s {float(e)!r}")
            sink("node", i, f, float(e), float("nan"), 0.0)


def check():
    import tempfile
    d = tempfile.mkdtemp(); KW["dir"] = d; ea, eb, N = 1 / 173, 1 / 98, 5; es = bp.cheb_nodes_in(ea, eb, N)[0]; bad = []
    for i, e in enumerate(es): np.savez(os.path.join(d, f"r{N - 1 - i}.npz"), M=3, J=2, rho=0.05, e=e, x=np.zeros(3))
    got = []; FilePiece(ea, eb, N, 2, 1, 2, 3, "", d).run(lambda kind, i, f, e, r, dt: got.append((i, os.path.basename(f), e)))
    ok = [g[1] for g in got] == [f"r{N - 1 - i}.npz" for i in range(N)] and [g[2] for g in got] == [float(e) for e in es]
    print(("ok   " if ok else "FAIL ") + "the node i reads r<N-1-i>.npz at its own e", got[:2]); bad += [] if ok else [1]
    try: FilePiece(ea, eb, N, 2, 1, 2, 3, "", d).run(lambda *a: None); print("ok   a file at the node's e is accepted")
    except SystemExit as ex: print("FAIL", ex); bad.append(1)
    np.savez(os.path.join(d, "r2.npz"), M=3, J=2, rho=0.05, e=es[2] * (1 + 1e-12), x=np.zeros(3))
    try: FilePiece(ea, eb, N, 2, 1, 2, 3, "", d).run(lambda *a: None); print("FAIL a file at another e is accepted"); bad.append(1)
    except SystemExit as ex: print("ok   a file at another e is refused:", str(ex)[-60:])
    print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    if POS and POS[0] == "check": sys.exit(check())
    if POS and POS[0] == "box":
        import far_box_close as cl
        bp.Piece = FilePiece; sys.exit(cl.box())
    print(__doc__); sys.exit(2)
