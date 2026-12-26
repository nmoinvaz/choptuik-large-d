#!/usr/bin/env python3
"""nk_box_norms.py: the ten norms (nk_point.Norms, the far bound) of a box certificate's nodes formed again and compared bit for bit with the stored ones,
to run a box's control on the machine that made its samples (#361).

    nk_box_norms.py POLYDIR SAMPLEDIR [--box=4] [--code=DIR] [--nodes=5,6] [--mutate=ulp]

POLYDIR holds poly.json and SAMPLEDIR the run's s<N>_<i>.npz; X.npy is not read. --code=DIR: nk_box.py, nk_point.py, nk_fixed.py and what they import, as
the run had them (default: this file's directory); nk_box_numbers.py beside this file gives the columnless bounds, and the run's own nk_fixed.py forms every
norm. --nodes: default all. Exit 0 when the ten norms of every node asked are the stored ones bit for bit, 1 otherwise. --mutate=ulp moves the first stored
norm of the first node by one unit in the last place and must exit 1. Needs python-flint and numpy."""
import contextlib
import io
import os
import platform
import sys
import time

ARGS = sys.argv[1:]
sys.argv = sys.argv[:1]                                  # nk_point.py reads its options from argv when it is imported
OPT = dict(v[2:].split("=", 1) for v in ARGS if v.startswith("--"))
POS = [v for v in ARGS if not v.startswith("--")]
HERE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(OPT.get("code", HERE_DIR)))
sys.path.append(HERE_DIR)

import flint  # noqa: E402
import numpy as np  # noqa: E402

import nk_box  # noqa: E402
import nk_fixed  # noqa: E402
import nk_point  # noqa: E402

RUN_NORMS = nk_fixed.moduli, nk_fixed.Fld.norm
import nk_box_numbers as B  # noqa: E402

nk_fixed.moduli, nk_fixed.Fld.norm = RUN_NORMS


def main():
    if len(POS) != 2 or set(OPT) - {"box", "code", "nodes", "mutate"} or OPT.get("mutate", "ulp") != "ulp": sys.exit(__doc__)
    poly, samples = POS
    s, b = B.box_of(int(OPT.get("box", 4)), poly, with_x=False)
    nk_point.Point.bounds = B.bounds
    nk_box.Box.ellipse = lambda *a: (np.nan, np.nan)
    nk_box.Box.tag = lambda box: ["no seal"]
    N = b["N"]
    nodes = [int(v) for v in OPT["nodes"].split(",")] if "nodes" in OPT else list(range(N))
    print(f"python {platform.python_version()}, python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}, numpy {np.__version__}, {platform.system()} {platform.machine()}")
    print("code from", os.path.dirname(os.path.abspath(nk_point.__file__)), flush=True)
    equal, total, good, worst = 0, 0, 0, 0.0
    for at, i in enumerate(nodes):
        t0 = time.time()
        v = np.load(f"{samples}/s{N}_{i}.npz")
        want = v["n"].copy()
        assert int(v["N"]) == N and int(v["i"]) == i, f"node {i}: the sample is of another node"
        if OPT.get("mutate") and at == 0: want[0] = np.nextafter(want[0], np.inf)
        B.CAUGHT.clear()
        B.ctx.prec = B.PREC
        with contextlib.redirect_stdout(io.StringIO()): s.sample(N, i)          # its lines are of the columnless run, not of the box
        ulps = (B.CAUGHT["res"]["n"] - want) / np.spacing(want)
        same = int((ulps == 0).sum())
        k = int(np.abs(ulps).argmax())
        equal, total, good, worst = equal + same, total + len(want), good + (same == len(want)), max(worst, float(np.abs(ulps).max()))
        print(f"node {i}: {same} of {len(want)} bit equal; largest difference {ulps[k]:+.0f} ulp ({B.NAMES[k]}); {time.time() - t0:.0f} s", flush=True)
    ok = equal == total
    print(f"{'PASS' if ok else 'FAIL'}: {good} of {len(nodes)} nodes and {equal} of {total} norms bit equal to the stored ones; largest difference {worst:.0f} ulp")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
