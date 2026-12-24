#!/usr/bin/env python3
"""ladder_8up_same.py with a Newton iteration for a pair of roots much closer than the distance to them (#1326). Same arguments.

At M 48 one direction of the high harmonics near the horizon sees x^2 = a with a tiny a: from far off, Newton halves x and |F|
falls by 4. When a step is half the last one and |F| a quarter, this takes Schroeder's step for a double root, twice Newton's
(E. Schroeder, Math. Ann. 2 (1870) 317, unverified). That lands where the two roots meet, where Newton's step goes all the way
back, so from there it moves along that step by sqrt(|F| now / |F| before) of the distance before. Both sides are roots and |F|
does not tell them apart: the side keeps the sign, along the first such step of the run, that the first point had, and the first
point takes the side with the smaller top harmonics of m near the horizon. Where those do not differ either, the iteration
gives no point. Once a step is below 1e-15 none is damped, since |F| is not monotone between the two roots. Far from them it is
Reduced.at's damped iteration. ladder_reduce.py is not edited.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import ladder_reduce  # noqa: E402
from ladder_reduce import C, move  # noqa: E402
from ladder_8up_same import own_tail  # noqa: E402

KEPT = {}                                           # "v": the direction the sign is read along, "sign": the side of the first point


def top_size(c, z):
    """the size of the three highest harmonics of m at the last two nodes, from all of z's parts"""
    M, K = c.M, c.K
    with mp.workdps(60):
        out = mp.mpf(0)
        for b in (K - 2, K - 1):
            v = [mp.fsum(mp.mpf(float(np.asarray(q)[2 * M + 3 * M * b + M + i])) for q in z) for i in range(M)]
            for n in (M - 1, M - 3, M - 5):
                out += abs(mp.fsum(x * mp.expjpi(mp.mpf(n * i) / M) for i, x in enumerate(v)) * 2 / M) ** 2
        return mp.sqrt(out)


def at(self, z, s, t, tol, it_max=80, show=False):
    """Reduced.at with the same arguments and result. self.rule False is Reduced.at's iteration alone; self.side 1 or -1 takes that side
    where the roots meet, 0 the kept one"""
    from multidouble import DDLu
    L, k = self.L, self.k
    rule, side = getattr(self, "rule", True), getattr(self, "side", 0)

    def size(d):
        return float(np.linalg.norm(self.w * np.asarray(d[0])[:L]))

    def gap(z):
        g = self.along(z) - t
        return np.where(np.abs(g) <= 1e-16 * np.maximum(1.0, np.abs(t)), 0.0, g)

    def take(z, s, dh, dl, q):
        new = s[0] + q * dh[L:]
        low = (s[0] - new) + q * dh[L:] + s[1] + q * dl[L:]
        hi = new + low
        zn, sn = move(z, q * dh[:L], q * dl[:L]), (hi, (new - (hi - (hi - new))) + (low - (hi - new)))
        fn = self.F(zn, sn)
        top = float(np.abs(np.asarray(fn[0])).max())
        return zn, sn, fn, top if np.isfinite(top) else np.inf

    def signed(z, s, dh, dl, q):
        """q with the sign that keeps the side, or None"""
        u = self.w * dh[:L]
        u = u / np.linalg.norm(u)
        if "v" not in KEPT:
            sizes = [top_size(self.c, take(z, s, dh, dl, v)[0]) for v in (q, -q)]
            if abs(sizes[0] - sizes[1]) <= mp.mpf("1e-25") * (sizes[0] + sizes[1]):
                print("      no side: the two have the same top harmonics", flush=True)
                return None
            v = q if sizes[0] < sizes[1] else -q
            KEPT.update(v=u, sign=np.sign(v))
            return v
        along = float(u @ KEPT["v"])
        if abs(along) < 0.5:
            print(f"      no side: the step is {along:.2f} along the first one", flush=True)
            return None
        return KEPT["sign"] * np.sign(along) * q

    f, last, doubled = self.F(z, s), None, False
    for it in range(it_max):
        nF, g = float(np.abs(np.asarray(f[0])).max()), gap(z)
        if not np.isfinite(nF):
            return None
        if nF <= tol and np.abs(g).max() <= 1e-12:
            return z, s, self.slope(z), it, nF
        lu = DDLu(*self.border(z))
        step = lambda f, g: lu.solve(C(-np.append(np.asarray(f[0]), g)), C(-np.append(np.asarray(f[1]), 0 * g)))  # noqa: E731
        dh, dl = (np.asarray(p) for p in step(f, g))
        big = float(np.abs(self.w * dh[:L]).max())
        if not np.isfinite(big) or big > 50.0:
            return None
        ratio = float(dh[:L] @ last[0] / (last[0] @ last[0])) if last else 0.0
        how = ""
        if doubled:
            q = 2.0 * last[2] * float(np.sqrt(nF / last[1])) / big
            q, how = (side * q if side else signed(z, s, dh, dl, q)), ", from where the roots meet"
            if q is None:
                return None
        elif rule and last and abs(ratio - 0.5) <= 0.005 and abs(nF / last[1] - 0.25) <= 0.0025:
            q, how = 2.0, ", twice Newton's"
        else:
            q = getattr(self, "factor0", 1.0) * min(1.0, 0.3 / big) if big > 0 else 1.0
        zn, sn, fn, top = take(z, s, dh, dl, q)
        if not how and (big > 1e-15 or not rule):
            d0 = size((dh, dl))
            for _ in range(12):
                theta = size(step(fn, gap(zn))) / d0 if top < np.inf else np.inf
                if theta <= 1.0 - 0.25 * q:
                    break
                q *= 0.5
                zn, sn, fn, top = take(z, s, dh, dl, q)
            else:
                self.stalled = z, s
                return (z, s, self.slope(z), it, nF) if big <= 1e-20 else None
        if show:
            print(f"      it {it}: |F| {nF:.1e}, step {big:.1e} times {q:.3g}, then |F| {top:.1e}{how}", flush=True)
        if big <= 1e-25 and top >= nF:
            return z, s, self.slope(z), it, nF
        last, doubled = (dh[:L], nF, big), how == ", twice Newton's"
        z, s, f = zn, sn, fn
    self.stalled = z, s
    return None


if __name__ == "__main__":
    ladder_reduce.Reduced.at = at
    ladder_reduce.with_tail = own_tail
    sys.exit(ladder_reduce.main(sys.argv[1:]))
