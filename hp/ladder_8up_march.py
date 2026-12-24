#!/usr/bin/env python3
"""March one solution up in D with no harmonic held, from solved states on one grid (#1326).

    python3 ladder_8up_march.py OUT_DIR SEED.npz SEED.npz [...] --to=74 [--step=0.25] [--kf=5] [--threads=2] [--solves=N]

The horizon series' length ks is the last seed's.

Each D starts from the polynomial in D through the last states, of degree 1 to 5, and takes Newton on the whole tied system
with the rule of ladder_8up_double.py. The tail's ties are the start's own ratios. A D is solved at a floor of 1e-31 or less
within 8 steps. The step in D doubles while the first Newton step is under 1e-6 and six states are there, halves after a solve
of more than 4 steps, and halves to retry a D that is not solved; under 1e-3 the march ends.
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from ladder_reduce import C  # noqa: E402
from ladder_solve import setup  # noqa: E402
from ladder_8up_same import own_tail  # noqa: E402
from ladder_8up_double import KEPT, at  # noqa: E402
from ladder_8up_full import Full, delta  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402

mp.mp.dps = 70


def predict(known, D):
    """the state at D of the polynomial through known [(D, parts)], as four parts"""
    weight = [mp.fprod((D - b) / (a - b) for b, _ in known if b != a) for a, _ in known]
    out = [np.zeros(len(known[0][1][0])) for _ in range(4)]
    for i in range(len(out[0])):
        v = mp.fsum(w * mp.fsum(mp.mpf(float(p[i])) for p in z) for w, (_, z) in zip(weight, known))
        for part in out:
            part[i] = float(v)
            v -= mp.mpf(float(part[i]))
    return out


def solve(meta, D, start, kf, threads):
    """(state, Delta, |F|, steps, first Newton step) at D from start, the state None where it is not solved"""
    M = int(meta["M"])
    z, q = own_tail([C(p) for p in start], M, kf, 23)
    c = setup(meta, D, kf, int(meta["ks"]), threads, z[0])
    c.tie_tail({n: v for n, v in q.items() if n > kf})
    full, steps = Full(c), []
    KEPT.clear()

    def watch(z, nF, zn, top, big, ordinary):
        steps.append(big)
        if abs(delta(zn) - delta(start)) > 0.01:
            return "stop"
        return "floor" if ordinary and big <= 1e-12 and top > 0.5 * nF else None

    full.watch = watch
    got = at(full, z, (np.zeros(0), np.zeros(0)), np.zeros(0), 0.0, it_max=8, show=True)
    first = steps[0] if steps else 0.0
    if got is None or got[4] > 1e-31 or (steps and steps[-1] > 1e-12):
        return None, None, None, len(steps), first
    return [np.asarray(p) for p in got[0]], delta(got[0]), got[4], len(steps), first


def main(argv):
    o = dict(step="0.25", kf="5", threads="2", solves="1000")
    o.update(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    out, *seeds = [a for a in argv if not a.startswith("--")]
    os.makedirs(out, exist_ok=True)
    known, meta = [], None
    for path in seeds:
        z, m = load_o(path)
        if meta is not None and (m["M"], list(m["nodes"]), m["hmob"]) != (meta["M"], list(meta["nodes"]), meta["hmob"]):
            raise SystemExit(f"{path} is on another grid")
        meta = m
        known.append((mp.mpf(m["D_str"]), [np.asarray(p) for p in z[:4]]))
    known.sort(key=lambda k: k[0])
    D, step, to = known[-1][0], mp.mpf(o["step"]), mp.mpf(o["to"])
    for _ in range(int(o["solves"])):
        if D >= to:
            return 0
        next_D = min(to, D + step)
        name = mp.nstr(next_D, 12)
        t0 = time.time()
        start = predict(known[-6:], next_D)
        print(f"D {name} (step {mp.nstr(step, 4)}, degree {min(len(known), 6) - 1}): starts at Delta {mp.nstr(delta(start), 14)}", flush=True)
        at_D = dict(meta, D=float(next_D), D_str=name)
        z, Delta, nF, n, first = solve(at_D, name, start, int(o["kf"]), int(o["threads"]))
        took = time.time() - t0
        if z is None:
            print(f"  NOT SOLVED after {n} steps, first step {first:.1e}, {took:.0f} s", flush=True)
            step /= 2
            if step < mp.mpf("1e-3"):
                print(f"STOP: no step of 1e-3 or more from D {mp.nstr(D, 12)}", flush=True)
                return 1
            continue
        path = os.path.join(out, f"D{name}.npz")
        save_o(path, z + [np.zeros(len(z[0]))] * 4, dict(at_D, F=nF))
        print(f"SOLVED D {name}, M {meta['M']}, kf {o['kf']}: Delta {mp.nstr(Delta, 34)}, |F| {nF:.1e}, {n} steps, first "
              f"{first:.1e}, Delta - start {mp.nstr(Delta - delta(start), 3)}, {took:.0f} s, {path}", flush=True)
        known.append((next_D, z))
        D = next_D
        if n > 4:
            step /= 2
        elif first < 1e-6 and len(known) >= 6:
            step *= 2
    return 0 if D >= to else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
