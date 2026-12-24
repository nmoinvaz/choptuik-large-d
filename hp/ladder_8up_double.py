#!/usr/bin/env python3
"""ladder_8up_same.py with a Newton iteration for a pair of roots much closer than the distance to them (#1326). Same arguments.

At M 48 one direction of the high harmonics near the horizon sees x^2 = a with a tiny a: from far off, Newton halves x and |F|
falls by 4. When a step is half the last one and |F| a quarter, this takes Schroeder's step for a double root, twice Newton's
(E. Schroeder, Math. Ann. 2 (1870) 317, unverified). That lands where the two roots meet, where Newton's step goes all the way
back, so from there it moves along that step by sqrt(|F| now / |F| before) of the distance before. Where the next step does not
go back, the two roots are not the matter and it is an ordinary one. Both sides are roots and |F| does not tell them apart: the
side keeps the sign, along the first such step in this direction, that was taken then, and that first one takes the side with the
smaller top harmonics. Where those do not differ either, the iteration gives no point. Each converged point is written to
OUT.npz.last.npz, with the signs in OUT.npz.sides.npz, from which a run goes on. Once a step is below 1e-15 none is damped, since |F| is not monotone between the two roots. Far from them it is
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
from octo_corrector import load_o, save_o  # noqa: E402

KEPT = []                                           # (direction the sign is read along, sign) of each pair of roots met
SAVE = {}                                           # "path", "meta": where the converged points go


def top_size(c, z):
    """the size of the three highest harmonics of every block of z, from all of its parts"""
    M, K = c.M, c.K
    blocks = [(0, True), (M, False)] + [(2 * M + 3 * M * b + M * f, f < 2) for b in range(K) for f in range(3)]       # (offset, odd)
    with mp.workdps(60):
        out = mp.mpf(0)
        for o, odd in blocks:
            v = [mp.fsum(mp.mpf(float(np.asarray(q)[o + i])) for q in z) for i in range(M)]
            for n in range(M - 1 if odd else M - 2, M - 7, -2):
                out += abs(mp.fsum(x * mp.expjpi(mp.mpf(n * i) / M) for i, x in enumerate(v)) * 2 / M) ** 2
        return mp.sqrt(out)


def at(self, z, s, t, tol, it_max=80, show=False):
    """Reduced.at with the same arguments and result. self.rule False is Reduced.at's iteration alone; self.side 1 or -1 takes that side
    where the roots meet, 0 the kept one. self.watch(z, |F|, next, |F| after, step, ordinary) is called before each step is taken:
    "floor" ends at the better of the two states, "stop" gives no point"""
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
        for v, sign in KEPT:
            along = float(u @ v)
            if abs(along) >= 0.5:
                return sign * np.sign(along) * q
        sizes = [top_size(self.c, take(z, s, dh, dl, b)[0]) for b in (q, -q)]
        if abs(sizes[0] - sizes[1]) <= mp.mpf("1e-45") * (sizes[0] + sizes[1]):
            print("      no side: the two have the same top harmonics", flush=True)
            return None
        b = q if sizes[0] < sizes[1] else -q
        KEPT.append((u, float(np.sign(b))))
        print(f"      side of pair {len(KEPT)}: the one with the smaller top harmonics", flush=True)
        return b

    def done(z, s, it, nF):
        if "path" in SAVE:
            save_o(SAVE["path"] + ".last.npz", [np.asarray(p) for p in z] + [np.zeros(L)] * 4, SAVE["meta"])
            np.savez(SAVE["path"] + ".sides.npz", v=np.array([v for v, _ in KEPT]), sign=np.array([g for _, g in KEPT]))
        return z, s, self.slope(z), it, nF

    f, last, doubled = self.F(z, s), None, False
    for it in range(it_max):
        nF, g = float(np.abs(np.asarray(f[0])).max()), gap(z)
        if not np.isfinite(nF):
            return None
        if nF <= tol and np.abs(g).max(initial=0.0) <= 1e-12:
            return done(z, s, it, nF)
        lu = DDLu(*self.border(z))
        step = lambda f, g: lu.solve(C(-np.append(np.asarray(f[0]), g)), C(-np.append(np.asarray(f[1]), 0 * g)))  # noqa: E731
        dh, dl = (np.asarray(p) for p in step(f, g))
        big = float(np.abs(self.w * dh[:L]).max())
        if not np.isfinite(big) or big > 50.0:
            return None
        ratio = float(dh[:L] @ last[0] / (last[0] @ last[0])) if last else 0.0
        how = ""
        if doubled and dh[:L] @ last[0] < -0.9 * np.linalg.norm(dh[:L]) * np.linalg.norm(last[0]):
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
                return done(z, s, it, nF) if big <= 1e-20 else None
        if show:
            print(f"      it {it}: |F| {nF:.1e}, step {big:.1e} times {q:.3g}, then |F| {top:.1e}{how}", flush=True)
        if big <= 1e-25 and top >= nF:
            return done(z, s, it, nF)
        watch = getattr(self, "watch", None)
        verdict = watch(z, nF, zn, top, big, not how) if watch else None
        if verdict == "floor":
            return done(zn, sn, it + 1, top) if top < nF else done(z, s, it, nF)
        if verdict == "stop":
            return None
        last, doubled = (dh[:L], nF, big), how == ", twice Newton's"
        z, s, f = zn, sn, fn
    self.stalled = z, s
    return None


if __name__ == "__main__":
    ladder_reduce.Reduced.at = at
    ladder_reduce.with_tail = own_tail
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    files = [a for a in sys.argv[1:] if not a.startswith("--")]
    meta = load_o(files[0])[1]
    SAVE.update(path=files[1], meta=dict(meta, M=int(opts.get("M") or meta["M"]), D=float(opts.get("D") or meta["D"]),
                                         D_str=opts.get("D") or meta["D_str"]))
    if os.path.exists(files[0].replace(".last.npz", ".sides.npz")) and files[0].endswith(".last.npz"):
        kept = np.load(files[0].replace(".last.npz", ".sides.npz"))
        KEPT.extend((v, float(g)) for v, g in zip(kept["v"], kept["sign"]))
    sys.exit(ladder_reduce.main(sys.argv[1:]))
