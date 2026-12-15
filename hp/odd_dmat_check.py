"""hpkernel.driver.dmat_odd, formed once per diagonal, against the entry-by-entry sum of the same formula, bit for bit
in both parts (signed zeros included) at M 8, 48, 160, 320 and 384, with this checkout's driver over the installed
extension.

    cd hp && python3 odd_dmat_check.py [--mutate]

--mutate flips one low bit of the result and must fail. Exit 1 on failure."""
import argparse
from pathlib import Path
import time

import hpkernel
import mpmath as mp
import numpy as np

# Exercise this checkout's driver with the installed extension.
hpkernel.__path__.insert(0, str(Path(__file__).resolve().parent / "python" / "hpkernel"))
from hpkernel.driver import dd_from_mp, dmat_odd  # noqa: E402


def dense(m, dps):
    with mp.workdps(dps):
        entries = []
        for i in range(m):
            for j in range(m):
                v = mp.mpf(0)
                for jj, sign in ((j, 1), (j + m, -1)):
                    if jj != i:
                        d = (i - jj) * mp.pi / (2 * m)
                        v += sign * mp.mpf(0.5) * (-1) ** (i - jj) * mp.cot(d)
                entries.append(v)
        return dd_from_mp(entries)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    for m, dps in [(8, 80), (48, 40), (160, 40), (320, 40), (384, 40)]:
        start = time.perf_counter()
        ref = dense(m, dps)
        mid = time.perf_counter()
        got = dmat_odd(m, dps)
        end = time.perf_counter()
        if args.mutate:
            got[1].view(np.uint64)[0, 0] ^= np.uint64(1)
        for name, a, b in zip(("hi", "lo"), ref, got):
            if b.shape != (m, m) or not b.flags.c_contiguous or a.tobytes() != b.tobytes():
                raise SystemExit(f"M={m} {name} mismatch")
        print(f"M={m} dps={dps} dense {mid-start:.5f}s diagonals {end-mid:.5f}s bits match", flush=True)


if __name__ == "__main__":
    main()
