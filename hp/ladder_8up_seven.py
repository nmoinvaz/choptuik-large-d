#!/usr/bin/env python3
"""Two direct starts for the seventh solution on M 48 at one D, and Newton's first steps from them (#1326).

    python3 ladder_8up_seven.py SEVEN_M32.npz SIX_M48.npz FIVE_M48.npz TIES.json OUT_DIR [--it=4] [--kf=5] [--threads=4]

SEVEN_M32 is a solved state of 7 on M 32 at D, SIX_M48 and FIVE_M48 solved states of 6 and 5 on M 48 there, and TIES.json the
ties of 6 (ladder_8up_ties.py's "ties"), which tie the tail of both starts.

    padded  7's M 32 state resampled to M 48
    index   z6 + a (z6 - z5), a the least-squares fit to the padded state in the weighted unknowns

Newton on the whole tied system takes --it steps from each. A start that is solved is written to OUT_DIR/<start>.npz and the
run exits 0; where neither is, it exits 1.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from form_s import resample_s, scale_s  # noqa: E402
from ladder_reduce import C, with_tail  # noqa: E402
from ladder_8up_march import solve  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402

mp.mp.dps = 70


def four(z):
    return [np.asarray(p) for p in z[:4]]


def main(argv):
    o = dict(it="4", kf="5", threads="4")
    o.update(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    seven, six, five, ties, out = [a for a in argv if not a.startswith("--")]
    os.makedirs(out, exist_ok=True)
    (z7, m7), (z6, m6), (z5, m5) = load_o(seven), load_o(six), load_o(five)
    M, K, kf, D = int(m6["M"]), len(m6["nodes"]), int(o["kf"]), m6["D_str"]
    if list(m7["nodes"]) != list(m6["nodes"]) or list(m5["nodes"]) != list(m6["nodes"]):
        raise SystemExit("the three states are not on the same nodes")
    if any(abs(float(m["D_str"]) - float(D)) > 1e-9 for m in (m5, m7)):
        raise SystemExit("the three states are not at one D")
    meta = dict(m6, hmob=0.0, kfreeze=kf)
    q = {int(n): mp.mpc(mp.mpf(v[0]), mp.mpf(v[1])) for n, v in json.load(open(ties))["ties"].items()}
    padded = four(resample_s(z7, int(m7["M"]), M, K))
    z6, z5 = four(z6), four(z5)
    zero = np.zeros(len(z6[0]))
    w = scale_s(zero + 1.0, float(D), M, K) - scale_s(zero, float(D), M, K)
    step = sum(z6[::-1]) - sum(z5[::-1])
    want = sum(padded[::-1]) - sum(z6[::-1])
    a = float((w * want) @ (w * step) / ((w * step) @ (w * step)))
    index = [z6[i] + a * (z6[i] - z5[i]) for i in range(4)]
    print(f"index: a = {a:.6f}, its largest weighted distance from the padded state {np.abs(w * (sum(index[::-1]) - sum(padded[::-1]))).max():.2e}, "
          f"that of 6 from 5 {np.abs(w * step).max():.2e}")
    th = np.pi * np.arange(M) / M
    solved = False
    for name, z in (("padded", padded), ("index", index)):
        z, _ = with_tail([C(np.array(p)) for p in z], M, kf, 23, ratios={str(n): [float(v.real), float(v.imag)] for n, v in q.items()})
        p1 = sum(np.asarray(p)[:M] for p in z[::-1])
        h = [abs(2 / M * complex(p1 @ np.cos(n * th), p1 @ np.sin(n * th))) for n in (1, 3)]
        print(f"{name}: A {h[0] * np.sqrt(float(D) - 2):.4f}, h3/h1 {h[1] / h[0]:.5f}, Delta {float(sum(np.asarray(p)[-1] for p in z[::-1])):.10f}", flush=True)
        state, nF, n, _, first = solve(dict(meta), D, [np.asarray(p) for p in z], kf, int(o["threads"]), int(o["it"]), ties=q)
        if state is None:
            print(f"{name}: not solved after {n} steps, first weighted step {first:.2e}", flush=True)
            continue
        solved = True
        save_o(os.path.join(out, name + ".npz"), state + [zero] * 4, dict(meta, F=nF))
        print(f"{name}: SOLVED, |F| {nF:.1e}, first {first:.2e}")
    return 0 if solved else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
