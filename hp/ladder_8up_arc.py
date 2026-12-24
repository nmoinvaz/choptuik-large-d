#!/usr/bin/env python3
"""A zero of ladder_reduce's s(t) past folds, by pseudo-arclength along s(t) = lam s(start) from lam = 1 to 0 (#1326).

    python3 ladder_8up_arc.py START.npz OUT.npz --D=74 --kf=5 --quot=R.json [--ks=500] [--threads=2] [--h=0.3] [--hmax=1]
                              [--steps=200] [--amax=0.6]

ladder_reduce's stage is Newton on s(t), which walks away where ds/dt turns singular on the way (a fold of the path). Here t and
lam are both unknowns, so the path goes round a fold. The tail is the start's, as in ladder_reduce with --tail=5 --quot. The
directions are taken again where |t| passes 2, and the path starts again at lam = 1 from there. det is the sign of det ds/dt: a
change is a fold passed. lam <= 0 is a zero, finished by Newton, and OUT.npz is written as ladder_reduce writes a state.
Exit 1 when lam turns back past 3, A leaves the start's by more than --amax, the step falls below 1e-4, or the steps run out.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from ladder_reduce import C, Reduced, move, with_tail  # noqa: E402
from ladder_solve import finish, newton, setup  # noqa: E402
from octo_corrector import load_o  # noqa: E402


def main(argv):
    o = dict(D="74", kf="5", quot="", ks="500", threads="2", h="0.3", hmax="1", steps="200", amax="0.6")
    pos = []
    for a in argv:
        if a.startswith("--"):
            key, v = a[2:].split("=", 1)
            if key not in o:
                raise SystemExit(f"unknown option --{key}")
            o[key] = v
        else:
            pos.append(a)
    mp.mp.dps = 60
    z8, meta = load_o(pos[0])
    kf, D, t0 = int(o["kf"]), o["D"], time.time()
    M, k = int(meta["M"]), kf + 1
    z, q = with_tail([C(np.array(v)) for v in z8[:4]], M, 5, 23, None, json.load(open(o["quot"]))["quotients"])

    def system(zh):
        c = setup(meta, D, kf, int(o["ks"]), int(o["threads"]), zh)
        c.tie_tail({n: v for n, v in q.items() if n > kf})
        return c

    c = system(z[0])
    z, nF, ok = newton(c, z, None, 1e-10, 30, say="near")
    if not ok:
        raise SystemExit(f"STOP: no near-solution from this start, |F| {nF:.1e}")
    c = system(z[0])
    zero = np.zeros(c.L)

    def take(z):
        """the directions at z and the point there, taken again while the first gain grows tenfold"""
        r = Reduced(c, z, None, k)
        while True:
            got = r.at(z, (np.zeros(k), np.zeros(k)), np.zeros(k), min(1e-31, 1e-13 / float(r.gv.max())))
            if got is None:
                raise SystemExit("STOP: no point at new directions")
            z = got[0]
            c.plan(z[0], 1e-38)
            old, r = r.gv[0], Reduced(c, z, None, k)
            if r.gv[0] <= 10.0 * old:
                got = r.at(z, (np.zeros(k), np.zeros(k)), np.zeros(k), min(1e-31, 1e-13 / float(r.gv.max())))
                if got is None:
                    raise SystemExit("STOP: no point at new directions")
                return r, got

    r, (z, s, S, _, nF) = take(z)
    A0 = abs(c.amp(z)[1])
    print(f"D {D}, kf {kf}: Delta {z[0][-1]:.10f}, A {A0:.6f}; gains " + " ".join(f"{g:.0e}" for g in r.gv) + f", {time.time() - t0:.0f} s",
          flush=True)
    s0, t, lam, total, tau, h = s[0].copy(), np.zeros(k), 1.0, 1.0, None, float(o["h"])
    for n in range(int(o["steps"])):
        R = 1.0 / np.abs(S).max(axis=1)
        v = np.linalg.svd(np.column_stack([S * R[:, None], -s0 * R]))[2][-1]
        if v[-1] > 0 if tau is None else v @ tau < 0:
            v = -v
        while True:
            tp, lp = t + h * v[:k], lam + h * v[k]
            zc, sc, tc, lc, done = move(z, (r.V @ (tp - t)) / r.w, zero), s, tp, lp, False
            for cit in range(6):
                got = r.at(zc, sc, tc, min(1e-31, 1e-7 / float(r.gv.max())))     # a point good to 1e-7 in t is enough on the way
                if got is None:
                    break
                zc, sc, Sc, _, nF = got
                R = 1.0 / np.abs(Sc).max(axis=1)
                g = np.append(R * (sc[0] - lc * s0), v[:k] @ (tc - tp) + v[k] * (lc - lp))
                d = np.linalg.solve(np.vstack([np.column_stack([Sc * R[:, None], -s0 * R]), v]), -g)
                if np.abs(d).max() < max(1e-3, 0.15 * h):
                    done = True
                    break
                if np.abs(d).max() > h:
                    break
                tc, lc, zc = tc + d[:k], lc + d[k], move(zc, (r.V @ d[:k]) / r.w, zero)
            if done:
                break
            h *= 0.5
            if h < 1e-4:
                print(f"STOP: the step fell below 1e-4 at lam {total * lam:.4f}", flush=True)
                return 1
        z, s, S, t, lam, tau = zc, sc, Sc, tc, lc, v
        R = 1.0 / np.abs(S).max(axis=1)
        sv = np.linalg.svd(S * R[:, None], compute_uv=False)
        a = c.amp(z)
        print(f"  {n:3d}: lam {total * lam:+.5f}, |t| {np.abs(t).max():.3f}, step {h:.3g}, det {int(np.sign(np.linalg.det(S * R[:, None]))):+d}, "
              f"smin/smax {sv[-1] / sv[0]:.1e}, Delta {z[0][-1]:.10f}, A {abs(a[1]):.6f}, h3/h1 {abs(a[3] / a[1]):.4f}, {time.time() - t0:.0f} s",
              flush=True)
        if lam <= 0:
            for it in range(20):
                dt = -np.linalg.solve(S * R[:, None], s[0] * R)
                big = float(np.abs(dt).max())
                print(f"  zero {it}: next step {big:.1e}, Delta {z[0][-1]:.13f}, A {abs(c.amp(z)[1]):.7f}", flush=True)
                if big < 1e-9:
                    finish(c, z, max(nF, float(np.abs(s[0]).max())), meta, pos[1], dict(start=os.path.basename(pos[0]), method="arc", tail=5))
                    return 0
                t = t + min(1.0, 0.1 / big) * dt
                z = move(z, (r.V @ (min(1.0, 0.1 / big) * dt)) / r.w, zero)
                got = r.at(z, s, t, min(1e-31, 1e-13 / float(r.gv.max())))
                if got is None:
                    print("STOP: no point near the zero", flush=True)
                    return 1
                z, s, S, _, nF = got
                R = 1.0 / np.abs(S).max(axis=1)
            print("STOP: Newton at lam 0 does not converge", flush=True)
            return 1
        if total * lam > 3 or abs(abs(a[1]) - A0) > float(o["amax"]):
            print(f"STOP: lam {total * lam:.3f}, A {abs(a[1]):.4f} from {A0:.4f}", flush=True)
            return 1
        if cit == 0:
            h = min(1.5 * h, float(o["hmax"]))
        if np.abs(t).max() > 2.0:
            was = (r.V @ tau[:k]) / r.w
            total *= lam
            r, (z, s, S, _, nF) = take(z)
            tau = np.append(r.V.T @ (r.w * was), tau[k])
            tau /= np.linalg.norm(tau)
            s0, t, lam = s[0].copy(), np.zeros(k), 1.0
            print(f"  directions taken again; gains " + " ".join(f"{g:.0e}" for g in r.gv), flush=True)
    print("STOP: the step cap", flush=True)
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
