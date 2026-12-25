#!/usr/bin/env python3
"""Tests of the rule of ladder_8up_double.py (#1326). Each exits 1 if its expectation fails; the --mutate run of each must.

    python3 ladder_8up_double_test.py planted SIZE FIRST.npz RATIOS.json STEPS.npz [--mutate=smooth]
    python3 ladder_8up_double_test.py roots START.npz RATIOS.json OUT_DIR
    python3 ladder_8up_double_test.py sign FIRST.npz RATIOS.json STEPS.npz ROOT_P.npz ROOT_M.npz SIZE [--mutate=flip]
    python3 ladder_8up_double_test.py same STATE.npz KF SHIFT [--mutate=two]

planted moves the converged FIRST by SIZE along the slow direction, the step dh3 of STEPS: plain Newton must gain a factor of 4
a step, and the rule must converge in under the steps plain Newton needs. roots solves from START to both roots and compares
them. sign solves each root to |F| 1e-36 or
below (written beside it as _deep.npz), then moves it by SIZE with its side kept: the rule must come back to that root, not to
the other. same runs plain
Newton and the rule from STATE resampled to M 48 (SHIFT 0) or as it is at t = SHIFT: the rule must take no more steps. The
files of planted, roots and sign for the seventh solution at D 74 are in I1326-win2-ladder/grid of the raw-data repository.
There sign exits 1: the planted start ends as far from the kept root as from the other, so the test does not decide which side
is kept. Further directions are nearly double.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from ladder_reduce import C, Reduced, approach, move, resample_s, with_tail  # noqa: E402
from ladder_solve import setup  # noqa: E402
from ladder_8up_same import own_tail  # noqa: E402
from ladder_8up_double import KEPT, at  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402

mp.mp.dps = 60
Reduced.at = at


def build(path, ratios=None, M=48, kf=5):
    """the tied system at the state of path, and its state; the tail from RATIOS or else the state's own"""
    z8, meta = load_o(path)
    if M != int(meta["M"]):
        z8, meta = resample_s(z8, int(meta["M"]), M, len(meta["nodes"])), dict(meta, M=M, hmob=0.0)
    z = [C(np.array(p)) for p in z8[:4]]
    if ratios:
        z, q = with_tail(z, M, 5, 23, json.load(open(ratios))[f"{float(meta['D']):g}"], None)
    else:
        z, q = own_tail(z, M, kf, 23)
    c = setup(meta, meta["D_str"], kf, 500, 1, z[0])
    c.tie_tail({n: v for n, v in q.items() if n > kf})
    return c, z, meta


def tol(r):
    return min(1e-31, 1e-13 / float(r.gv.max()))


def whole(z):
    return [np.asarray(q) for q in z]


def minus(a, b):
    return sum(np.asarray(a[q]) - np.asarray(b[q]) for q in range(3, -1, -1))


def slow(c, r, path):
    """the slow direction, its largest weighted entry 1"""
    v = np.zeros(c.L)
    v[:c.L - 1] = np.load(path)["dh3"]
    return v / np.abs(r.w * v).max()


def planted(size, state, ratios, steps, mutate):
    c, z, meta = build(state, ratios)
    r = Reduced(c, z, None, 6)
    v = slow(c, r, steps)
    if mutate == "smooth":                          # harmonic 2 of c0: no part along the slow direction
        v = np.zeros(c.L)
        v[c.M:2 * c.M] = np.cos(2 * np.pi * np.arange(c.M) / c.M)
        v /= np.abs(r.w * v).max()
    start = move(z, size * v, np.zeros(c.L))
    s, t = (np.zeros(6), np.zeros(6)), np.zeros(6)
    seen, keep = [], r.F

    def watch(z_, s_):
        f = keep(z_, s_)
        seen.append(float(np.abs(np.asarray(f[0])).max()))
        return f

    print(f"plain Newton from {size:g}, {mutate}", flush=True)
    r.rule, r.F = False, watch
    r.at(start, s, t, tol(r), it_max=6, show=True)
    ratios4 = [b / a for a, b in zip(seen[1:6], seen[2:7])]
    print("the rule from the same state", flush=True)
    r.rule = True
    got = r.at(start, s, t, tol(r), it_max=45, show=True)
    need = np.log2(size / 5e-22)                    # the halvings from size to the roots' distance
    ok = len(ratios4) == 5 and all(abs(q - 0.25) <= 0.01 for q in ratios4) and got is not None and got[3] < need
    print(f"planted {size:g}, {mutate}: plain Newton's |F| ratios " + " ".join(f"{q:.3f}" for q in ratios4) + "; the rule "
          + (f"converged in {got[3]} steps, |F| {got[4]:.1e}" if got else "did not converge")
          + f"; plain needs over {need:.0f}: {'ok' if ok else 'FAIL'}", flush=True)
    return 0 if ok else 1


def roots(state, ratios, out):
    c, z, meta = build(state, ratios)
    z, _, _ = approach(c, z, None, 6, 1e-10, False)
    r = Reduced(c, z, None, 6)
    got = {}
    for side in (1, -1):
        r.side = side
        print(f"side {side}", flush=True)
        got[side] = r.at(z, (np.zeros(6), np.zeros(6)), np.zeros(6), tol(r), show=True)
        if got[side] is None:
            print(f"side {side}: no point", flush=True)
            return 1
        save_o(os.path.join(out, f"root_{'p' if side > 0 else 'm'}.npz"), whole(got[side][0]) + [np.zeros(c.L)] * 4, meta)
    delta = [mp.fsum(mp.mpf(float(np.asarray(got[s][0][q])[-1])) for q in range(4)) for s in (1, -1)]
    apart = np.abs(r.w * minus(got[1][0], got[-1][0])[:c.L]).max()
    print(f"Delta {mp.nstr(delta[0], 34)} and {mp.nstr(delta[1], 34)}, difference {mp.nstr(delta[0] - delta[1], 3)}, "
          f"largest weighted entry of the states' difference {apart:.1e}", flush=True)
    return 0 if abs(delta[0] - delta[1]) < mp.mpf("1e-15") else 1


def sign(state, ratios, steps, root_p, root_m, size, mutate):
    c, z, meta = build(state, ratios)
    r = Reduced(c, z, None, 6)
    both = [whole(load_o(p)[0][:4]) for p in (root_p, root_m)]
    diff = minus(both[0], both[1])
    v = slow(c, r, steps)
    u = r.w * v / np.linalg.norm(r.w * v)
    wd = r.w * diff[:c.L]
    print(f"the two roots differ by {np.abs(wd).max():.2e} (largest weighted entry), {wd @ u / np.linalg.norm(wd):.4f} along the slow "
          "direction", flush=True)
    sides = [float(np.sign(wd @ u)) * (1 if i == 0 else -1) for i in range(2)]        # of each root, from midway between the two
    for i, (name, path) in enumerate((("root p", root_p), ("root m", root_m))):
        KEPT.clear()
        KEPT.append((u, sides[i]))
        got = r.at([C(np.array(q)) for q in both[i]], (np.zeros(6), np.zeros(6)), np.zeros(6), 1e-45, show=True)
        if got is None or got[4] > 1e-36:
            print(f"{name}: not solved to 1e-36: FAIL", flush=True)
            return 1
        both[i] = whole(got[0])
        save_o(path.replace("_deep.npz", ".npz")[:-4] + "_deep.npz", both[i] + [np.zeros(c.L)] * 4, meta)
        print(f"{name} solved: {got[3]} steps, |F| {got[4]:.1e}", flush=True)
    wd = r.w * minus(both[0], both[1])[:c.L]
    print(f"solved, the two roots differ by {np.abs(wd).max():.2e}", flush=True)
    ok = bool(np.abs(wd).max() > 0)
    for i, name in enumerate(("root p", "root m")):
        side = sides[i]
        KEPT.clear()
        KEPT.append((u, -side if mutate == "flip" else side))
        r.z0 = [C(np.array(q)) for q in both[i]]
        got = r.at(move(r.z0, size * v, np.zeros(c.L)), (np.zeros(6), np.zeros(6)), np.zeros(6), tol(r), show=True)
        if got is None:
            print(f"{name}: no point: FAIL", flush=True)
            return 1
        d = [np.abs(r.w * minus(got[0], both[j])[:c.L]).max() for j in (i, 1 - i)]
        ok = ok and d[0] < 0.1 * d[1]
        print(f"{name}: {got[3]} steps, |F| {got[4]:.1e}, from the kept root {d[0]:.1e}, from the other {d[1]:.1e}", flush=True)
    print(f"sign kept, {mutate}: {'ok' if ok else 'FAIL'}", flush=True)
    return 0 if ok else 1


def same(state, kf, shift, mutate):
    meta = load_o(state)[1]
    c, z, meta = build(state, None, 48 if shift == 0 else int(meta["M"]), kf)
    z, _, _ = approach(c, z, None, kf + 1, 1e-10, False)
    r = Reduced(c, z, None, kf + 1)
    s, t = (np.zeros(kf + 1), np.zeros(kf + 1)), np.full(kf + 1, shift)
    start = move(z, (r.V @ t) / r.w, np.zeros(c.L))
    got = {}
    for name, rule in (("plain", False), ("rule", True)):
        r.rule = rule
        r.factor0 = 2.0 if rule and mutate == "two" else 1.0
        KEPT.clear()
        print(name, flush=True)
        got[name] = r.at(start, s, t, tol(r), show=True)
    n = {k: (g[3] if g else None) for k, g in got.items()}
    ok = n["rule"] is not None and (n["plain"] is None or n["rule"] <= n["plain"])
    print(f"M {c.M}, shift {shift:g}: plain Newton {n['plain']} steps, the rule {n['rule']}: {'ok' if ok else 'FAIL'}", flush=True)
    return 0 if ok else 1


def main(argv):
    mutate = next((a.split("=")[1] for a in argv if a.startswith("--mutate=")), "none")
    mode, a = argv[0], [x for x in argv[1:] if not x.startswith("--")]
    if mode == "planted":
        return planted(float(a[0]), a[1], a[2], a[3], mutate)
    if mode == "roots":
        return roots(*a)
    if mode == "sign":
        return sign(a[0], a[1], a[2], a[3], a[4], float(a[5]), mutate)
    if mode == "same":
        return same(a[0], int(a[1]), float(a[2]), mutate)
    raise SystemExit("unknown mode " + mode)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
