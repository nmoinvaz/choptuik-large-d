#!/usr/bin/env python3
"""lemma6b1_cover_M.py at M = 3 with another lemma S radius (proof/A_lemmas_M.md 7.2).

At the excited M = 3 zeros lemma S does not close at rp = 0.1, the radius of CONF[3]. This sets CONF[3] and
START_R0[3] the way CONF[5] has them (G0's radius g0 = 1/(rp^2 sin 0.4) rounded up, the first row at g0 + 3) and
runs lemma6b1_cover_M.py's own command. Every other option goes through unchanged.

    python3 lemma6b1_cover_M3_rp.py --rp=0.08 --r0=0.07 <command> --M=3 --x=<p^> --h=1e-11 --tag=_exc2 ...

--rp is lemma S's radius (R+ = rp^2) and --r0 the radius of the old sector lemma that starts the C^1 ray run
(rO^2 >= R+ sin 0.4). --discs=lo:r:n,... replaces the disc radius and order by row radius (the first entry with
|u| >= lo is used, the last one has lo 0), for zeros whose y+ has nearer singularities than the default's. Without
--rp it is lemma6b1_cover_M.py itself.
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lemma6b1_cover_M as C  # noqa: E402
import la  # noqa: E402
from flint import arb  # noqa: E402


def configure(rp, r0):
    need = 1 / (arb(rp) ** 2 * la.sin(arb("0.4")))
    g0 = math.ceil(float(need.upper()))
    C.CONF[3] = dict(rho0=g0 + 3, u_in=25, u_out=260, g0=str(g0), rp=rp)
    C.START_R0[3] = r0
    return g0


def set_discs(spec):
    table = [tuple(int(v) for v in e.split(":")) for e in spec.split(",")]
    base = C.disc_params

    def disc_params(M, rho):
        if M != 3:
            return base(M, rho)
        for lo, r, n in table:
            if rho >= lo:
                return r, n
        return table[-1][1:]
    C.disc_params = disc_params


def main():
    keys = ("--rp=", "--r0=", "--discs=")
    opts = {a.split("=", 1)[0][2:]: a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith(keys)}
    sys.argv = [a for a in sys.argv if not a.startswith(keys)]
    if "discs" in opts:
        set_discs(opts["discs"])
    if "rp" in opts:
        g0 = configure(opts["rp"], opts.get("r0", opts["rp"]))
        print(f"M = 3 at rp = {opts['rp']}: g0 = {g0}, first row |u| = {g0 + 3}, start radius r0 = {C.START_R0[3]}",
              flush=True)
    C.main()


if __name__ == "__main__":
    main()
