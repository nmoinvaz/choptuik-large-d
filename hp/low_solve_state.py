#!/usr/bin/env python3
"""Low-D echoing solutions (#1326): the form-A state of a converted state re-solved at kf (modecount_common.setup:
Newton, then Levenberg-Marquardt) and saved, so that rates, count and precision start from |F| below fmax.

    python3 hp/low_solve_state.py STATE_A.npz OUT.npz [--kf=11] [--fmax=1e-20]

OUT.npz keeps the state's layout with its residual F in the metadata. Exit 1 when |F| stays above fmax (setup raises).
--mutate=fmax uses fmax 1e-40, which the arithmetic cannot reach: the exit status must be 1.
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import modecount_common as mc  # noqa: E402
from hpkernel.driver import save  # noqa: E402


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    path, out = args
    kf = int(o.get("kf", 11))
    fmax = 1e-40 if o.get("mutate") == "fmax" else float(o.get("fmax", 1e-20))
    t = time.time()
    st = mc.setup(path, kf=kf, fmax=fmax)
    save(out, st.zh, st.zl, dict(st.meta, F=st.F))
    print(f"D {st.D} kf {kf}: Delta {st.Delta:.15f} |F| {st.F:.1e}; saved {out} ({time.time() - t:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
