#!/usr/bin/env python3
"""Move a form-S state's first matching node nearer the center (#1326, #1328): its center series stops converging there.

    python3 fourth_low_node.py OUTDIR STATE.npz [STATE.npz ...] [--x 0.1] [--threads 1] [--bar 1e-15]
                               [--mutate drop|sign] [--allow_unraw]

form_s.py regrid adds the node x, with the values of the series from the center; this drops the old first node and joins
the two Taylor paths. Each state goes to OUTDIR/<name>. The series radius of the fourth solution falls with D (0.157 at
D 22 by horizon_ks_check.py --kc2, against a first node at 0.15). It exits 1 unless the first node is x, every block of
the new state's residual but the horizon's is at most --bar, and the horizon's is that of the old state. The horizon rows
of the harmonics held by ratios are not imposed, so that block is not small. --mutate=drop drops the new node instead, so
the old one stays first; --mutate=sign gives the new node its value's negative. Each must exit 1.
"""
import argparse
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "solver", "proof")]

import mpmath as mp  # noqa: E402

from form_s import blocks_s, make_solver_s  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("outdir")
    ap.add_argument("states", nargs="+")
    ap.add_argument("--x", type=float, default=0.1)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--bar", type=float, default=1e-15)
    ap.add_argument("--mutate", default="none", choices=["none", "drop", "sign"])
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    require_raw(os.path.join(a.outdir, "regrid.jsonl"), allow=a.allow_unraw)
    os.makedirs(os.path.join(a.outdir, "added"), exist_ok=True)
    def blocks(z, meta, segs):
        M, nodes = int(meta["M"]), list(meta["nodes"])
        with mp.workdps(60):
            D = mp.mpf(meta["D_str"])
        solver = make_solver_s(D, M, nodes, segs=segs, mob=float(meta.get("hmob", 0.0) or 0.0), kt=int(meta.get("kt", 36)),
                               kc=int(meta["kc"]), ks=int(meta["ks"]), threads=a.threads, kfreeze=meta.get("kfreeze", 13))
        return blocks_s(solver.residual_s(z), M, len(nodes))

    bad = 0
    for path in a.states:
        name, added = os.path.basename(path), os.path.join(a.outdir, "added")
        subprocess.run([sys.executable, os.path.join(HERE, "form_s.py"), "regrid", path, added, "--x", str(a.x), "--threads",
                        str(a.threads), "--allow_unraw", *(["--mutate", "sign"] if a.mutate == "sign" else [])],
                       stdout=subprocess.DEVNULL)         # its own verdict counts the held harmonics' horizon rows
        z0, meta0 = load_o(path)
        z, meta = load_o(os.path.join(added, f"{name[:-4]}_x{a.x:g}.npz"))
        M, nodes, segs = int(meta["M"]), list(meta["nodes"]), list(meta["segs"])
        i = 0 if a.mutate == "drop" else 1
        at = 2 * M + 3 * M * i
        z = [np.ascontiguousarray(np.delete(np.asarray(q), np.s_[at:at + 3 * M])) for q in z]
        del nodes[i]
        segs = segs[1:] if i == 0 else [list(segs[0]) + list(segs[1])[1:], *segs[2:]]
        meta = dict(meta, nodes=nodes, segs=segs, source="fourth_low_node.py")
        old, new = blocks(z0, meta0, meta0["segs"]), blocks(z, meta, segs)
        rest = max(new[:-2] + new[-1:])
        ok = bool(nodes[0] == a.x and rest <= a.bar and abs(new[-2] - old[-2]) <= 1e-6 * old[-2])
        meta.update(F=rest, solved=bool(meta0.get("solved")) and ok)
        save_o(os.path.join(a.outdir, name), z, meta)
        bad += not ok
        print(f"{name}: nodes {' '.join(f'{x:g}' for x in nodes)}, rows but the horizon's {rest:.1e} (bar {a.bar:.0e}), "
              f"horizon {old[-2]:.3e} -> {new[-2]:.3e}: {'PASS' if ok else 'FAIL'}", flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
