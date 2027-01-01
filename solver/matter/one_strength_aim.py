#!/usr/bin/env python3
"""one_strength_aim.py fix NAME P LO HI --cone=FILE --in=DIR [one_strength.py options] [--procs=3 --tol=1e-15]: one bisection of
the end point instead of the strength (#1331; notes/WHICH_SOLUTION.md 12.9).  The data are fixed (strength P, a string, not tuned);
the edge follows the cone's template aimed at u* + ushift (aim = 2: not aimed anew), and ushift is bisected between LO and HI,
which must end on different sides (collapse +1, fade -1, with --final=1).
one_strength_aim.py selftest [--mutate=offset]: a planted threshold in ushift is found to its width; with --mutate=offset the
probes read the side at a threshold 1e-12 away and the bracket must not hold it (exit 1)."""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import one_strength as OS


def probe(v):
    name, p, cfg, cone = v
    r = OS.job((name, p, cfg, cone, False))[1]
    return r


def fix(kw, A):
    cfg = OS.configure(kw)
    cfg.update(aim=2, final=1)
    cone = OS.load_cone(kw["cone"])
    name, p, lo, hi = A[1], A[2], float(A[3]), float(A[4])
    W = int(kw.get("procs", 3))
    t0 = time.time()

    def ev(us, ex):
        return [r for r in ex.map(probe, [(name, p, dict(cfg, ushift=float(u), early=0), cone) for u in us])]

    with ProcessPoolExecutor(W) as ex:
        L, H = ev([lo, hi], ex)
        sl, sh = OS.side(L, cfg), OS.side(H, cfg)
        print(f"lo {lo!r} side {sl}: {OS.say(L)}\nhi {hi!r} side {sh}: {OS.say(H)}", flush=True)
        if sl * sh != -1:
            print("fix: the ends are not on sides -1 and +1")
            return 1
        try:
            lo, hi = OS.bisect(ex, name, lo, hi, sl, cfg, cone, float(kw.get("tol", "1e-15")), W,
                               evaluate=lambda us: ev(us, ex))
        except (OS.ZeroSide, OS.BadEnds) as e:
            print(f"fix: stopped, {e.__class__.__name__}: {e}")
            return 1
    print(f"fix: ushift {lo!r} width {hi - lo:.1e} [{time.time() - t0:.0f} s]")
    return 0


def selftest(kw):
    th, off = 1.2345678901234e-4, 1e-12 if kw.get("mutate") == "offset" else 0.0

    def ev(us):
        return [dict(why="collapse" if u > th + off else "fade") for u in us]

    lo, hi = -1e-3, 1e-3
    sl = OS.side(ev([lo])[0], dict(final=1))
    try:
        a, b = OS.bisect(None, "x", lo, hi, sl, dict(final=1), None, 1e-15, 3, evaluate=ev)
    except OS.BadEnds:
        a, b = lo, hi
    ok = a <= th <= b and b - a <= 1e-15
    print(f"planted threshold {th!r}: bracket {a!r} {b!r} {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def main(argv):
    kw, A = OS.args(argv)
    if A[0] == "fix":
        return fix(kw, A)
    if A[0] == "selftest":
        return selftest(kw)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
