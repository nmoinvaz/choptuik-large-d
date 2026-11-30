"""#1126: is the band E^1 A_1 of a converged state's exact-2 pi series the shift that hp's double-double 2 pi makes?

hp forms omega = 2 pi/Delta with multidouble's DD::TWO_PI = 2 pi (1 + eps) in every lane (profile_s.TWO_PI_DD). A
series formed with exact 2 pi at Delta' = Delta (1 - eps) has hp's omega, so if the state's band at the last node comes
from 2 pi alone, the Delta shift that cancels it (band1_dir.py's delta*) is -eps Delta. This compares the two.

Pass criterion, set after band1_dir.py's run and before this comparison: |delta*/(-eps Delta) - 1| <= 1e-3.
--mutate=f64 uses 2 pi rounded to one double in place of DD::TWO_PI and must FAIL.

    python3 dd2pi_shift.py STATE.npz DIR.json [--mutate=f64]

DIR.json is band1_dir.py --out. Exit status 1 when the criterion fails.
"""
import json
import sys

import mpmath as mp

from profile_s import TWO_PI_DD, load_state, opts


def main():
    o, pos = opts(sys.argv[1:])
    mp.mp.dps = 60
    _, _, Dl = load_state(pos[0])
    Dl = mp.mpf(Dl)
    rec = json.load(open(pos[1]))
    ds = mp.mpf(rec["delta_star_mean"])
    tp = mp.mpf(TWO_PI_DD[0]) if o.get("mutate") == "f64" else mp.mpf(TWO_PI_DD[0]) + mp.mpf(TWO_PI_DD[1])
    eps = (tp - 2 * mp.pi) / (2 * mp.pi)
    pred = -eps * Dl
    q = ds / pred
    ok = abs(q - 1) <= mp.mpf("1e-3")
    print("Delta %s; 2 pi used: %s, eps %s; -eps Delta %s; delta* %s (field spread %.3g); ratio %s: %s" % (
        mp.nstr(Dl, 20), "f64" if o.get("mutate") == "f64" else "DD::TWO_PI", mp.nstr(eps, 12), mp.nstr(pred, 12),
        mp.nstr(ds, 12), rec["spread"], mp.nstr(q, 12), "PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
