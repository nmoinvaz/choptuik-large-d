#!/usr/bin/env python3
"""March one solution up in D from solved states on one grid, the predictor built up from the first one (#1326).

    python3 ladder_8up_march.py OUT_DIR SEED.npz [...] --to=74 [--miss=1e-7] [--h0=1e-6] [--h1=1e-3] [--kf=5] [--threads=2]
                                [--it=16] [--stop_over=N] [--first=STEP] [--keep=0.23] [--grow=4]
                                [--deg=5] [--hmax=STEP] [--ties=PATH.json] [--own=APART]
                                [--solves=N]

Each D starts from the polynomial in D through the last solved states, of degree up to --deg, and takes Newton on the whole tied
system with the rule of ladder_8up_double.py. The tail's ties are the start's own ratios, which a polynomial of states with the
same ratios keeps, or, with --ties, the polynomial in 1/D through the ties it gives at some D: {"D": {harmonic: [re, im]}}. The horizon series' length ks is the last seed's.

The first step is --h0 from one state (a constant start), the second --h1 along the secant. After that the step is the longest,
up to --grow times the last, for which the predictions of degree k and k - 1 differ by --miss or less in the weighted unknowns.
A D is solved, and Newton ends, at |F| 1e-31 or less within --it steps. One of 6 steps or fewer lets the step grow, 7 or 8 keep it, and more halve
it, though not below --keep. One not solved is retried at half the step; under 1e-10 the march ends. With --stop_over, a solved start of degree 3 or more that needed over
that many steps ends it with exit 3. A solve whose first step is 1e-6 or more, or whose
fourth or later step is not 2 times shorter than the one before, is given up. With --own, a solved state whose tail ratios
are over APART from ladder_reduce.py's rule is tied to its own (ladder_8up_ties.py) and solved again before it is used; short of
--to Newton then ends at 1e-26, and at --to the state is tied to 1e-11. Exit 0 where --to is reached.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from ladder_reduce import C  # noqa: E402
from form_s import scale_s  # noqa: E402
from ladder_solve import setup  # noqa: E402
from ladder_8up_same import own_tail  # noqa: E402
from ladder_8up_double import KEPT, at  # noqa: E402
from ladder_8up_full import Full, delta  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402


def values(known, D):
    """the entries at D of the polynomial through known [(D, parts)]"""
    weight = [mp.fprod((D - b) / (a - b) for b, _ in known if b != a) for a, _ in known]
    return [mp.fsum(w * mp.fsum(mp.mpf(float(p[i])) for p in z) for w, (_, z) in zip(weight, known))
            for i in range(len(known[0][1][0]))]


def predict(known, D):
    """values(known, D) as four parts"""
    v = values(known, D)
    out = [np.zeros(len(v)) for _ in range(4)]
    for part in out:
        for i, x in enumerate(v):
            part[i] = float(x)
            v[i] = x - mp.mpf(float(part[i]))
    return out


def miss(known, D, w):
    """how far the predictions at D of degree k and k - 1 are apart, the largest weighted entry"""
    a, b = values(known[-6:], D), values(known[-6:][1:], D)
    return max(float(abs(x - y)) * v for x, y, v in zip(a, b, w))


def longest(known, D, w, tol, top):
    """the longest step from D, at most top, that keeps miss under tol"""
    if miss(known, D + top, w) <= tol:
        return top
    low, high = mp.mpf("1e-10"), top
    for _ in range(12):
        mid = mp.sqrt(low * high)
        low, high = (mid, high) if miss(known, D + mid, w) <= tol else (low, mid)
    return low


def solve(meta, D, start, kf, threads, it, ties=None, tol=1e-31):
    """(state or None, |F|, steps, steps until |F| was 1e-31, first Newton step) at D from start, with the tail tied by ties
    {harmonic: ratio to the one below} or else by the start's own ratios"""
    M = int(meta["M"])
    z, q = own_tail([C(p) for p in start], M, kf, 23)
    q = q if ties is None else ties
    c = setup(meta, D, kf, int(meta["ks"]), threads, z[0])
    c.tie_tail({n: v for n, v in q.items() if n > kf})
    full, steps, sizes = Full(c), [], []
    KEPT.clear()

    def watch(z, nF, zn, top, big, ordinary):
        steps.append(big)
        sizes.append(nF)
        if abs(delta(zn) - delta(start)) > 0.01 or steps[0] >= 1e-6 or (len(steps) > 3 and big > max(steps[-2] / 2, 1e-20)):
            return "stop"
        if big <= 1e-12 and nF <= tol and (nF <= 1e-40 or (ordinary and top > 0.5 * nF)):
            return "floor"
        return None

    full.watch = watch
    got = at(full, z, (np.zeros(0), np.zeros(0)), np.zeros(0), tol, it_max=it, show=True)
    first = steps[0] if steps else 0.0
    if got is None or got[4] > tol or (steps and steps[-1] > (1e-12 if tol <= 1e-31 else 1e-7)):
        return None, None, len(steps), None, first
    need = next((i for i, v in enumerate(sizes) if v <= 1e-31), len(steps))
    return [np.asarray(p) for p in got[0]], got[4], len(steps), need, first


def ties_at(table, D):
    """the ties at D: the polynomial in 1/D through table's {D: {harmonic: [re, im]}}"""
    x = {d: 1 / mp.mpf(d) for d in table}
    w = {d: mp.fprod((1 / D - x[e]) / (x[d] - x[e]) for e in table if e != d) for d in table}
    return {int(n): mp.fsum(w[d] * mp.mpc(mp.mpf(table[d][n][0]), mp.mpf(table[d][n][1])) for d in table) for n in next(iter(table.values()))}


def main(argv):
    o = dict(miss="1e-7", h0="1e-6", h1="1e-3", kf="5", threads="2", it="16", stop_over="0", first="", keep="0.23", grow="4", deg="5", hmax="1000", ties="", own="", solves="1000")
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
    D, to, M, K = known[-1][0], mp.mpf(o["to"]), int(meta["M"]), len(meta["nodes"])
    zero = np.zeros(3 * M * (K + 1) + 1)
    last = known[-1][0] - known[-2][0] if len(known) > 1 else None
    retry, cap = mp.mpf(o["first"]) if o["first"] else None, None
    table = json.load(open(o["ties"])) if o["ties"] else None
    for _ in range(int(o["solves"])):
        if D >= to:
            return 0
        t0 = time.time()
        if retry is not None:
            h = retry
        elif len(known) == 1:
            h = mp.mpf(o["h0"])
        elif len(known) == 2:
            h = mp.mpf(o["h1"])
        else:
            w = scale_s(zero + 1.0, float(D), M, K) - scale_s(zero, float(D), M, K)
            h = longest(known[-int(o["deg"]) - 1:], D, w, float(o["miss"]), mp.mpf(o["grow"]) * last)
        if cap is not None:
            h = min(h, cap)
        h = min(h, mp.mpf(o["hmax"]))
        name = mp.nstr(min(to, D + h), 14)
        next_D = mp.mpf(name)
        h = next_D - D
        nodes = known[-int(o["deg"]) - 1:]
        start = predict(nodes, next_D)
        k = len(nodes) - 1
        print(f"D {name} (step {mp.nstr(h, 3)}, degree {k}): starts at Delta {mp.nstr(delta(start), 14)}", flush=True)
        at_D = dict(meta, D=float(next_D), D_str=name)
        z, nF, n, need, first = solve(at_D, name, start, int(o["kf"]), int(o["threads"]), int(o["it"]),
                                      ties=ties_at(table, next_D) if table else None,
                                      tol=1e-26 if o["own"] and next_D < to else 1e-31)
        took = time.time() - t0
        if z is None:
            print(f"  NOT SOLVED after {n} steps, first step {first:.1e}, {took:.0f} s", flush=True)
            retry = h / 2
            if retry < mp.mpf("1e-10"):
                print(f"STOP: no step of 1e-10 or more from D {mp.nstr(D, 14)}", flush=True)
                return 1
            continue
        for _ in range(3 if o["own"] else 0):
            from ladder_8up_retie import both
            from ladder_8up_ties import meet
            has, rule = both(z, M, int(o["kf"]))
            apart = max(float(abs(rule[n] - has[n])) for n in has)
            if apart <= (float(o["own"]) if next_D < to else min(float(o["own"]), 1e-11)):
                break
            _, pred, ties, _ = meet(z, at_D, int(o["kf"]), int(o["threads"]), "", "")
            z2, nF2, n2, _, first2 = solve(at_D, name, pred, int(o["kf"]), int(o["threads"]), int(o["it"]), ties=ties)
            if z2 is None:
                print(f"  re-tie NOT SOLVED after {n2} steps, first step {first2:.1e}, from ties {apart:.1e} off", flush=True)
                z = None
                break
            z, nF = z2, nF2
        if z is None:
            retry = h / 2
            continue
        if o["own"]:
            has, rule = both(z, M, int(o["kf"]))
            print(f"  own ties: {max(float(abs(rule[n] - has[n])) for n in has):.1e} from the rule's", flush=True)
        path = os.path.join(out, f"D{name}.npz")
        save_o(path, z + [np.zeros(len(z[0]))] * 4, dict(at_D, F=nF))
        print(f"SOLVED D {name}, M {M}, kf {o['kf']}: Delta {mp.nstr(delta(z), 34)}, |F| {nF:.1e}, {n} steps ({need} to 1e-31), "
              f"first {first:.1e}, predicted Delta {mp.nstr(delta(start), 34)}, {took:.0f} s, {path}", flush=True)
        known.append((next_D, z))
        D, last, retry = next_D, h, None
        cap = max(h / 2, mp.mpf(o["keep"])) if n > 8 else h if n > 6 else None
        if k >= 3 and 0 < int(o["stop_over"]) < n:
            print(f"STOP: a start of degree {k} needed {n} steps at D {name}", flush=True)
            return 3
    return 0 if D >= to else 1


if __name__ == "__main__":
    mp.mp.dps = 70
    sys.exit(main(sys.argv[1:]))
