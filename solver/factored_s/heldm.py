"""#1126: A_0's join mismatch with a state's last node, by theta harmonic, in p, m and c, and its direction dm/dp.

hp imposes m's and c's join rows at every harmonic and replaces p's above kfreeze by pins on p1 (form_s.rs
project_rows, form_s.py HeldS). Where the node's held harmonics are off the regular solution, A_0 (which has no band)
misses them along a direction this script reads: the slow vector (U = 0, dm/dp = -1 + O(1/n)) or the fast vector
(dm/dp = (1 - x_l)/(1 + x_l) at c = 1).

Criterion, fixed before the run on D 1e4: every harmonic above kfreeze with |dp| > 1e3 x its own c-row floor reads the
slow vector, |dm/dp + 1| <= 0.01. --plant=fast adds 1e-20 (dp, dm) along the fast vector to the node at those
harmonics and must FAIL; --plant=slow adds it along the slow vector and must PASS.

    python3 heldm.py STATE.npz COEF.npz [--plant=fast|slow]   (from solver/factored_s; COEF.npz from band0_s.py)

Exit status 1 when the criterion fails.
"""
import sys

import mpmath as mp
import numpy as np

from join_s import load_z, series_at
from profile_s import opts

mp.mp.dps = 60


def harm(v):
    M = len(v)
    th = [i * mp.pi / M for i in range(M)]
    return {k: mp.fsum(v[i] * mp.expj(-k * th[i]) for i in range(M)) / M for k in range(1, M, 2)}


def main():
    o, pos = opts(sys.argv[1:])
    plant = o.get("plant", "")
    mt, z = load_z(pos[0])
    M, K = int(mt["M"]), len(mt["nodes"])
    kf = int(mt.get("kfreeze") or M)
    xl = mp.mpf(float(mt["nodes"][-1]))
    c = np.load(pos[1], allow_pickle=True)
    tl = (1 - xl * xl) / (1 + mp.mpf(float(c["a"])) * xl * xl)
    p, m, cc = series_at(c, tl, xl)
    on = 2 * M + 3 * M * (K - 1)
    zn = [mp.mpf(q) for q in z[on:on + 3 * M]]
    fast = (1 - xl) / (1 + xl)
    if plant:
        # node minus a planted vector at each frozen harmonic: the mismatch gains +amp (dp, r dm) there
        r = fast if plant == "fast" else mp.mpf(-1)
        amp = mp.mpf("1e-20")
        for i in range(M):
            th = i * mp.pi / M
            w = sum(2 * mp.cos(k * th) for k in range(kf + 2, M, 2))
            zn[i] -= amp * w
            zn[M + i] -= amp * r * w
    F = [x - y for x, y in zip(p + m + cc, zn)]
    hp_, hm, hc = harm(F[:M]), harm(F[M:2 * M]), harm(F[2 * M:])
    floor = max(abs(v) for v in hc.values())
    print("D %s M %d kfreeze %d held %s x_l %s; fast m/p %.6f, slow -1; plant %s; c-row floor %.2e" % (
        mt["D"], M, kf, mt.get("held"), mp.nstr(xl, 8), float(fast), plant or "none", float(floor)))
    ok, n = True, 0
    for k in range(1, M, 2):
        rr = hm[k] / hp_[k] if abs(hp_[k]) > 0 else mp.nan
        tested = k > kf and abs(hp_[k]) > 1000 * floor
        good = abs(rr + 1) <= mp.mpf("0.01") if tested else True
        n += tested
        ok &= good
        print("k %2d  |dp| %.2e  |dm| %.2e  dm/dp %s%s" % (k, float(abs(hp_[k])), float(abs(hm[k])), mp.nstr(rr, 6),
              ("  slow" if good else "  NOT slow") if tested else ""))
    print("max |F| m rows %.3e, p rows %.3e, c rows %.3e" % (float(max(abs(q) for q in F[M:2 * M])),
          float(max(abs(q) for q in F[:M])), float(max(abs(q) for q in F[2 * M:]))))
    ok &= n > 0
    print("%d frozen harmonics tested: %s" % (n, "PASS (slow vector)" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
