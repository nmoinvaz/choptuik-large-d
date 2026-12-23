"""Compare the driver's cached grid with direct sums, including signed zeros.

    cd hp && python3 grid_setup_check.py [--mutate] [--bench]

The control changes one low bit in a matrix and must exit 1. --bench times
the first and seven subsequent Form S constructions before running the checks.
"""
import argparse
from pathlib import Path
from statistics import median
import time

import hpkernel
import mpmath as mp
import numpy as np

hpkernel.__path__.insert(0, str(Path(__file__).resolve().parent / "python" / "hpkernel"))
import hpkernel.driver as driver  # noqa: E402
import form_s  # noqa: E402


def dense(m, kf, dps):
    with mp.workdps(dps):
        th = [mp.pi * 2 * i / (2 * m) for i in range(m)]
        proj = [sum(4 * mp.cos(k * (x - y)) / (2 * m) for k in range(1, kf + 1, 2))
                for x in th for y in th]
        phase = driver.dd_from_mp([mp.sin(mp.pi * j / m) for j in range(m)])
        projector = driver.dd_from_mp(proj)
    with mp.workdps(40):
        matrices = [driver.dd_from_mp(entries(m, sign)) for sign in (-1, 1)]
    with mp.workdps(dps):
        corr = [np.array([float(v - mp.mpf(h) - mp.mpf(l))
                          for v, h, l in zip(entries(m, sign), hi, lo)])
                for sign, (hi, lo) in zip((-1, 1), matrices)]
    return (*phase, *projector, *matrices[0], *matrices[1], *corr)


def entries(m, sign):
    for i in range(m):
        for j in range(m):
            v = mp.mpf(0)
            for col, factor in ((j, 1), (j + m, sign)):
                if col != i:
                    v += factor * mp.mpf(0.5) * (-1) ** (i - col) * mp.cot((i - col) * mp.pi / (2 * m))
            yield v


def check(m, kf, dps, mutate):
    expected = dense(m, kf, dps)
    for repeat in range(2):
        phase = driver.phase_weights(m, dps)
        odd, even = driver.dmat_odd(m), form_s.dmat_even(m)
        got = (*phase, *driver.plow_odd(m, kf, dps), *odd, *even, *form_s.dmat_corr(m, dps))
        if mutate:
            even[1].view(np.uint64)[0, 0] ^= np.uint64(1)
        for i, (ref, arr) in enumerate(zip(expected, got)):
            shape = (m,) if i < 2 else (m, m)
            if arr.shape != shape or not arr.flags.c_contiguous or arr.tobytes() != ref.tobytes():
                raise SystemExit(f"FAIL M={m} dps={dps} array={i} repeat={repeat}")
        # Writing to the public arrays must leave the cached diagonals and phase row intact.
        for part in (*phase, *odd, *even):
            part.fill(np.nan)
    print(f"PASS M={m} kfreeze={kf} dps={dps}", flush=True)


def bench():
    for m, kf in [(32, 13), (48, 21), (80, 13), (128, None)]:
        times = []
        for i in range(8):
            start = time.perf_counter()
            solver = form_s.make_solver_s(50 + 0.01 * i, m, [0.1, 0.5], threads=1, kfreeze=kf)
            times.append((time.perf_counter() - start) * 1000)
            del solver
        print(f"M={m} kfreeze={kf} first {times[0]:.3f} ms repeat median {median(times[1:]):.3f} ms", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    parser.add_argument("--bench", action="store_true")
    args = parser.parse_args()
    if args.bench:
        bench()
    for case in [(8, 3, 40), (8, 3, 80), (32, 13, 80), (48, 21, 80)]:
        check(*case, args.mutate)
