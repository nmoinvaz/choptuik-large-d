#!/usr/bin/env python3
"""Newton on the whole tied system, no direction held, with the rule of ladder_8up_double.py (#1326).

    python3 ladder_8up_full.py START.npz OUT.npz --ref=DELTA [--band=1e-7] [--M=48] [--kf=5] [--threads=2] [--it=8] [--mutate=ref]

The stop rule: at most --it steps, and none that takes Delta out of the band around --ref. The floor is reached when an ordinary
step of 1e-12 or less no longer halves |F|. The state is written to OUT.npz only at a floor of 1e-31 or less inside the band;
else it exits 1. --mutate=ref moves --ref by 10 bands, which must exit 1.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from ladder_reduce import C, resample_s  # noqa: E402
from ladder_solve import setup  # noqa: E402
from form_s import scale_s  # noqa: E402
from ladder_8up_same import own_tail  # noqa: E402
from ladder_8up_double import SAVE, at  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402


class Full:
    """what at() asks of a Reduced, with no held direction"""
    k = 0

    def __init__(self, c):
        self.c, self.L = c, c.L
        o = np.zeros(c.L)
        self.w = scale_s(o + 1.0, c.D, c.M, c.K) - scale_s(o, c.D, c.M, c.K)

    def F(self, z, s):
        return self.c.F(z)

    def border(self, z):
        J = self.c.J(z)
        return C(J[0]), C(J[1])

    def along(self, z):
        return np.zeros(0)

    def slope(self, z):
        return None


def delta(z):
    return mp.fsum(mp.mpf(float(np.asarray(p)[-1])) for p in z)


def main(argv):
    o = dict(M="48", kf="5", threads="2", it="8", band="1e-7", mutate="")
    o.update(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    path, out = [a for a in argv if not a.startswith("--")]
    band = mp.mpf(o["band"])
    ref = mp.mpf(o["ref"]) + (10 * band if o["mutate"] == "ref" else 0)
    M, kf = int(o["M"]), int(o["kf"])
    z8, meta = load_o(path)
    if M != int(meta["M"]):
        z8, meta = resample_s(z8, int(meta["M"]), M, len(meta["nodes"])), dict(meta, M=M, hmob=0.0)
    z, q = own_tail([C(np.array(p)) for p in z8[:4]], M, kf, 23)
    c = setup(meta, meta["D_str"], kf, 500, int(o["threads"]), z[0])
    c.tie_tail({n: v for n, v in q.items() if n > kf})
    SAVE.update(path=out, meta=meta)
    print(f"D {meta['D_str']}, M {M}, from {os.path.basename(path)}: Delta {mp.nstr(delta(z), 20)}, band {mp.nstr(band, 1)} "
          f"around {mp.nstr(ref, 20)}", flush=True)
    full, last = Full(c), [None]

    def watch(z, nF, zn, top, big, ordinary):
        last[0] = big
        print(f"      to Delta {mp.nstr(delta(zn), 20)}", flush=True)
        if abs(delta(zn) - ref) > band:
            print("      that step leaves the band", flush=True)
            return "stop"
        return "floor" if ordinary and big <= 1e-12 and top > 0.5 * nF else None

    full.watch = watch
    got = at(full, z, (np.zeros(0), np.zeros(0)), np.zeros(0), 0.0, it_max=int(o["it"]), show=True)
    if got is None:
        print("not solved: no floor within the rule", flush=True)
        return 1
    z, nF = got[0], got[4]
    if nF > 1e-31 or last[0] is None or last[0] > 1e-12 or abs(delta(z) - ref) > band:
        print(f"not solved: |F| {nF:.1e}, last step {last[0]}, Delta {mp.nstr(delta(z), 20)}", flush=True)
        return 1
    save_o(out, [np.asarray(p) for p in z] + [np.zeros(c.L)] * 4, meta)
    print(f"SOLVED D {meta['D_str']}, M {M}: Delta {mp.nstr(delta(z), 34)}, |F| {nF:.1e}, last step {last[0]:.1e}", flush=True)
    return 0


if __name__ == "__main__":
    mp.mp.dps = 60
    sys.exit(main(sys.argv[1:]))
