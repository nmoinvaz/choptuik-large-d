#!/usr/bin/env python3
"""border_check.py: what separates the two ends of a stage 2 bracket in aim_flow.py, a timer or a jump.

  border_check.py DIR TAG:QMAX:EXPECT [TAG:QMAX:EXPECT ...] [--csv=OUT.csv] [--mutate=swap|qmax]

DIR holds TAG_end_lo.rec and TAG_end_hi.rec (`flow_cascade run ... out=`, columns: clock, rho, H(0), min f, core, grid, p).
A run ends as "dispersal" when the field is quiet (nothing above |p X| = 0.25 inside the cone, f above 0.8) for QMAX of
clock, and as "horizon" when min f falls below 0.05. Each bracket is read as:
  same     the two ends agree in clock and in H(0) to 1e-12 on every row of the lower end (it ends first);
  timer    the lower end stops by the quiet timer (quiet clock within 0.01 of QMAX) while the upper end has a feature
           inside the cone (core below 1) at that clock: one trajectory, cut at different moments of its own late growth;
  jump     the ends differ on a row before the lower end's quiet clock starts, and the lower end is quiet at its end with
           f above 0.99 while the upper one reaches a horizon.
EXPECT is `timer` or `jump`; exit 0 when every tag reads as expected, 1 otherwise.
`--mutate=swap` exchanges the ends of every bracket, `--mutate=qmax` reads the timer with QMAX plus 1.
"""
import csv
import sys

import numpy as np


def opt(args, name, default=None):
    for a in args:
        if a.startswith("--" + name + "="):
            return a.split("=", 1)[1]
    return default


def quiet_start(r):
    q = (r[:, 4] >= 1.0) & (r[:, 3] > 0.8)
    j = len(r) - 1
    while j > 0 and q[j]:
        j -= 1
    return r[j + 1, 0] if q[-1] else None


def read(dirn, tag, mutate):
    lo = np.loadtxt(f"{dirn}/{tag}_end_lo.rec", usecols=(0, 2, 3, 4))
    hi = np.loadtxt(f"{dirn}/{tag}_end_hi.rec", usecols=(0, 2, 3, 4))
    if mutate == "swap":
        lo, hi = hi, lo
    return np.column_stack([lo[:, 0], np.zeros(len(lo)), lo[:, 1], lo[:, 2], lo[:, 3]]), \
        np.column_stack([hi[:, 0], np.zeros(len(hi)), hi[:, 1], hi[:, 2], hi[:, 3]])


def main():
    args = sys.argv[1:]
    specs = [a for a in args if not a.startswith("--")]
    if len(specs) < 2:
        print(__doc__)
        return 2
    dirn, specs = specs[0], specs[1:]
    mutate = opt(args, "mutate")
    rows, bad = [], 0
    print(f"{'tag':9s} {'lo end':>8s} {'quiet since':>11s} {'timer':>6s} {'2m/r at lo end':>14s} {'hi end':>8s} {'hi last 2m/r':>12s} "
          f"{'hi core at lo end':>17s} {'first row apart':>15s} {'max|dH| before':>14s}  reading")
    for sp in specs:
        tag, qmax, expect = sp.split(":")
        qmax = float(qmax) + (1.0 if mutate == "qmax" else 0.0)
        lo, hi = read(dirn, tag, mutate)
        n = min(len(lo), len(hi))
        apart = np.where((lo[:n, 0] != hi[:n, 0]) | (np.abs(lo[:n, 2] - hi[:n, 2]) > 1e-12))[0]
        first = int(apart[0]) if len(apart) else None
        qs = quiet_start(lo)
        timer_len = lo[-1, 0] - qs if qs is not None else 0.0
        k = int(np.searchsorted(hi[:, 0], lo[-1, 0]))
        core_hi = hi[min(k, len(hi) - 1), 4]
        maxd = float(np.abs(lo[:n, 2] - hi[:n, 2])[: first if first is not None else n].max()) if (first or n) else 0.0
        timer = first is None and abs(timer_len - qmax) < 0.01 and core_hi < 1.0
        jump = first is not None and qs is not None and lo[first, 0] < qs and lo[-1, 3] > 0.99 and hi[-1, 3] < 0.05
        reading = "timer" if timer else "jump" if jump else "neither"
        ok = reading == expect
        bad += not ok
        print(f"{tag:9s} {lo[-1, 0]:8.4f} {qs if qs is not None else float('nan'):11.4f} {timer_len:6.3f} {1 - lo[-1, 3]:14.4f} "
              f"{hi[-1, 0]:8.4f} {1 - hi[-1, 3]:12.4f} {core_hi:17.4f} {('%.4f' % lo[first, 0]) if first is not None else 'none':>15s} "
              f"{maxd:14.2e}  {reading}{'' if ok else '  (expected ' + expect + ')'}")
        rows.append((tag, f"{lo[-1, 0]:.6f}", f"{qs:.6f}" if qs is not None else "", f"{timer_len:.4f}", f"{1 - lo[-1, 3]:.5f}",
                     f"{hi[-1, 0]:.6f}", f"{1 - hi[-1, 3]:.5f}", f"{core_hi:.4f}", f"{lo[first, 0]:.6f}" if first is not None else "",
                     f"{maxd:.3e}", reading))
    out = opt(args, "csv")
    if out:
        with open(out, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["tag", "lo_end_clock", "quiet_since", "quiet_length", "lo_last_2m_over_r", "hi_end_clock",
                        "hi_last_2m_over_r", "hi_core_at_lo_end", "first_row_apart_clock", "max_dH_before", "reading"])
            w.writerows(rows)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
