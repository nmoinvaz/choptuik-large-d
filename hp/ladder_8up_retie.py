#!/usr/bin/env python3
"""Tie a solved state's tail to its own ratios, those ladder_reduce.py's rule takes from the free harmonics (#1326).

    python3 ladder_8up_retie.py SOLVED.npz OUT_DIR [--kf=5] [--threads=2] [--rounds=6] [--moved=1e-10] [--miss=1e-7]
                                [--h0=1e-6] [--h1=1e-3] [--grow=4] [--to=TIES.json]
                                [--xs=X,...] [--detour=K] [--it=16]
    python3 ladder_8up_retie.py --check STATE.npz [--kf=5]

A march's states keep the tail ratios of its first state. Here each round marches from the ties the state has to those the rule
(with_tail) takes from it, ties (1 - x) old + x new for x from 0 to 1, the predictor built up as in ladder_8up_march.py, and the
next round takes the rule's ratios from the state reached. It ends, exit 0, when a round moves Delta by --moved or less, and
writes OUT_DIR/own.npz. --to marches once, to the ties ladder_8up_ties.py wrote, and writes OUT_DIR/at_ties.npz. --xs gives the x to try first; --detour bends the way by i K x (1 - x) times the change.
Each solved x of round 1 is kept in OUT_DIR, and a new run starts from them. --check exits 0 where the state's tail is within 1e-6 of the rule's ratios, else 1.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from form_s import scale_s  # noqa: E402
from ladder_reduce import C, with_tail  # noqa: E402
from ladder_8up_full import delta  # noqa: E402
from ladder_8up_march import longest, predict, solve  # noqa: E402
from ladder_8up_same import own_tail  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402


def both(z, M, kf):
    """the tail ratios the state has and those the rule takes from its harmonics to kf"""
    z = [C(np.array(p)) for p in z]
    _, has = own_tail(z, M, kf, 23)
    _, rule = with_tail(z, M, kf, 23)
    return {n: v for n, v in has.items() if n > kf}, {n: mp.mpc(v) for n, v in rule.items()}


def main(argv):
    o = dict(kf="5", threads="2", rounds="6", moved="1e-10", miss="1e-7", h0="1e-6", h1="1e-3", grow="4", to="", xs="", detour="0", it="16")
    o.update(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    files = [a for a in argv if not a.startswith("--")]
    z8, meta = load_o(files[0])
    M, K, kf = int(meta["M"]), len(meta["nodes"]), int(o["kf"])
    z = [np.asarray(p) for p in z8[:4]]
    has, rule = both(z, M, kf)
    apart = max(float(abs(rule[n] - has[n])) for n in has)
    if "--check" in argv:
        print(f"D {meta['D_str']}: the tail's ratios are {apart:.1e} from the rule's: {'ok' if apart <= 1e-6 else 'NOT its own'}")
        return 0 if apart <= 1e-6 else 1
    out = files[1]
    os.makedirs(out, exist_ok=True)
    D, zero = meta["D_str"], np.zeros(3 * M * (K + 1) + 1)
    w = scale_s(zero + 1.0, float(D), M, K) - scale_s(zero, float(D), M, K)
    old_Delta = delta(z)
    print(f"D {D}, M {M}, from {files[0]}: Delta {mp.nstr(old_Delta, 34)}, ratios {apart:.1e} from the rule's", flush=True)
    for turn in range(1, int(o["rounds"]) + 1):
        has, rule = both(z, M, kf)
        if o["to"]:
            rule = {int(n): mp.mpc(mp.mpf(v[0]), mp.mpf(v[1])) for n, v in json.load(open(o["to"]))["ties"].items()}
        known, x, last, retry = [(mp.mpf(0), z)], mp.mpf(0), None, None
        kept = sorted((mp.mpf(n[1:-4]), n) for n in os.listdir(out) if turn == 1 and n.startswith("x") and n.endswith(".npz"))
        for at_x, name in kept:
            known.append((at_x, [np.asarray(p) for p in load_o(os.path.join(out, name))[0][:4]]))
        if kept:
            x, last = known[-1][0], known[-1][0] - known[-2][0]
        ahead = [mp.mpf(v) for v in o["xs"].split(",") if v]
        while x < 1:
            t0 = time.time()
            if retry is not None:
                h = retry
            elif any(v > x for v in ahead):
                h = min(v for v in ahead if v > x) - x
            elif len(known) == 1:
                h = mp.mpf(1) if turn > 1 else mp.mpf(o["h0"])
            elif len(known) == 2:
                h = mp.mpf(o["h1"])
            else:
                h = longest(known, x, w, float(o["miss"]), mp.mpf(o["grow"]) * last)
            to = min(mp.mpf(1), mp.mpf(mp.nstr(x + h, 14)))
            h = to - x
            bend = mp.mpc(0, mp.mpf(o["detour"])) * to * (1 - to)
            ties = {n: (1 - to) * has[n] + to * rule[n] + bend * (rule[n] - has[n]) for n in has}
            start = predict(known[-6:], to)
            state, nF, n, need, first = solve(dict(meta), D, start, kf, int(o["threads"]), int(o["it"]), ties=ties)
            if state is None:
                print(f"  round {turn} x {mp.nstr(to, 8)}: NOT SOLVED after {n} steps, first {first:.1e}, {time.time() - t0:.0f} s", flush=True)
                retry = h / 2
                if retry < mp.mpf("1e-10"):
                    print("STOP: no step of 1e-10 or more", flush=True)
                    return 1
                continue
            known.append((to, state))
            if turn == 1:
                save_o(os.path.join(out, f"x{mp.nstr(to, 12)}.npz"), state + [np.zeros(len(z[0]))] * 4, dict(meta, F=nF))
            x, last, retry = to, h, None
            print(f"  round {turn} x {mp.nstr(to, 8)}: Delta {mp.nstr(delta(state), 34)}, |F| {nF:.1e}, {n} steps, first {first:.1e}, "
                  f"{time.time() - t0:.0f} s", flush=True)
        z = known[-1][1]
        moved, old_Delta = delta(z) - old_Delta, delta(z)
        save_o(os.path.join(out, f"round{turn}.npz"), z + [np.zeros(len(z[0]))] * 4, dict(meta, F=nF))
        print(f"round {turn}: Delta {mp.nstr(old_Delta, 34)}, moved {mp.nstr(moved, 3)}", flush=True)
        if o["to"]:
            save_o(os.path.join(out, "at_ties.npz"), z + [np.zeros(len(z[0]))] * 4, dict(meta, F=nF))
            return 0
        if abs(moved) <= mp.mpf(o["moved"]):
            save_o(os.path.join(out, "own.npz"), z + [np.zeros(len(z[0]))] * 4, dict(meta, F=nF))
            print(f"OWN D {D}: Delta {mp.nstr(old_Delta, 34)}, |F| {nF:.1e}", flush=True)
            return 0
    print(f"STOP: Delta still moves after {o['rounds']} rounds", flush=True)
    return 1


if __name__ == "__main__":
    mp.mp.dps = 70
    sys.exit(main(sys.argv[1:]))
