"""#1126: is a converged state's band E^1 A_1 at the last node a shift of Delta?

band0_s.py --dDelta shows the band's size at x_l moving linearly with Delta's offset (D 250: 4.0 decades from 1e-16 to
1e-20 in every field). This asks the signed question. For each field (U, V, X, c) the band vector is
v = (sum_(k=N)^K y_k t_l^k)_theta, from coefficient files (band0_s.py --coef) of the state at Delta (v_0) and at
Delta +- h (v_+, v_-). With w = (v_+ - v_-)/(2h), delta* = -<v_0, w>/<w, w> is the shift of Delta that best cancels
v_0, and r = |v_0 + delta* w|/|v_0| is the part of v_0 that no Delta shift removes.

Pass criteria, fixed before the runs:
  - linearity: L = |v_+ + v_- - 2 v_0|/|v_+ - v_-| <= 1e-3 in every field, or the run fails;
  - "the band is a Delta shift": r <= 0.1 in every field and the four delta* within 10% of their mean. Otherwise the
    band has a part that Delta's offset does not explain (an offset of the horizon data Q_0(theta), or a property of
    the solution itself); this is reported, not a failure of the run;
  - --planted: synthetic coefficients, band 0 below N and v_0 = delta_p w; delta* must equal -delta_p to 1e-20
    relative and r must be at most 1e-20. --mutate=perp adds to v_0 a part orthogonal to w of v_0's size, which
    must make the planted check FAIL.

    python3 band1_dir.py --planted [--mutate=perp]
    python3 band1_dir.py STATE.npz --c0 C0.npz --cp CP.npz --cm CM.npz --h H [--dps P] [--out OUT.json]

Exit status 1 when linearity fails or the planted check fails.
"""
import json
import sys

import mpmath as mp
import numpy as np

from profile_s import opts

FIELDS = ("U", "V", "X", "c")


def band(coef, nm, N, tl):
    ys = coef[nm]
    out = [mp.mpf(0)] * ys.shape[1]
    tp = tl ** N
    for k in range(N, ys.shape[0]):
        out = [out[i] + mp.mpf(ys[k][i]) * tp for i in range(len(out))]
        tp *= tl
    return out


def dot(a, b):
    return mp.fsum(x * y for x, y in zip(a, b))


def analyse(c0, cp, cm, h, N, tl, perp=False):
    res, ok_lin = {}, True
    for nm in FIELDS:
        v0, vp, vm = band(c0, nm, N, tl), band(cp, nm, N, tl), band(cm, nm, N, tl)
        w = [(a - b) / (2 * h) for a, b in zip(vp, vm)]
        L = mp.sqrt(dot(*[[a + b - 2 * c for a, b, c in zip(vp, vm, v0)]] * 2)) / mp.sqrt(
            dot(*[[a - b for a, b in zip(vp, vm)]] * 2))
        if perp:
            # v_0 plus a part orthogonal to w of v_0's size
            g = [mp.mpf(i % 3) - 1 for i in range(len(w))]
            g = [x - dot(g, w) / dot(w, w) * y for x, y in zip(g, w)]
            v0 = [x + mp.sqrt(dot(v0, v0) / dot(g, g)) * y for x, y in zip(v0, g)]
        nv0 = mp.sqrt(dot(v0, v0))
        ds = -dot(v0, w) / dot(w, w)
        r = mp.sqrt(dot(*[[a + ds * b for a, b in zip(v0, w)]] * 2)) / nv0
        ok_lin &= L <= mp.mpf("1e-3")
        res[nm] = dict(v0=float(mp.log10(nv0)), w=float(mp.log10(mp.sqrt(dot(w, w)))), L=float(L), delta_star=ds,
                       r=float(r))
    ds = [res[nm]["delta_star"] for nm in FIELDS]
    mean = mp.fsum(ds) / len(ds)
    spread = max(abs(d - mean) for d in ds) / abs(mean)
    shift = all(res[nm]["r"] <= 0.1 for nm in FIELDS) and spread <= mp.mpf("0.1")
    return res, ok_lin, shift, mean, spread


def planted(perp):
    mp.mp.dps = 60
    N, K, M, tl = 10, 30, 8, mp.mpf("0.4")
    dp, h = mp.mpf("3e-12"), mp.mpf("1e-9")
    # band 0 below N only, as A_0's orders >= N are negligible in the states (rho^N <= 1e-58 at D 250)
    base = {nm: [[mp.mpf(j + 1) / (k + 2) ** 2 * mp.mpf("0.3") ** k * (q + 1) * (k < N) for j in range(M)]
                 for k in range(K + 1)] for q, nm in enumerate(FIELDS)}
    wv = {nm: [[(mp.mpf(1) + mp.sin(k + j + q) / 3) * (k >= N) for j in range(M)] for k in range(K + 1)]
          for q, nm in enumerate(FIELDS)}

    def at(d):
        return {nm: np.array([[mp.nstr(base[nm][k][j] + d * wv[nm][k][j], 60) for j in range(M)]
                              for k in range(K + 1)]) for nm in FIELDS}

    res, ok_lin, shift, mean, spread = analyse(at(dp), at(dp + h), at(dp - h), h, N, tl, perp)
    rel = abs(mean + dp) / dp
    rmax = max(res[nm]["r"] for nm in FIELDS)
    good = ok_lin and rel <= mp.mpf("1e-20") and rmax <= 1e-20 and shift
    print("planted delta_p %s: delta* %s (rel err %.1e), max r %.1e, L max %.1e, verdict %s: %s" % (
        mp.nstr(dp, 3), mp.nstr(mean, 12), float(rel), rmax, max(res[nm]["L"] for nm in FIELDS),
        "a Delta shift" if shift else "not a Delta shift", "PASS" if good else "FAIL"))
    return good


def main():
    o, pos = opts(sys.argv[1:])
    if "planted" in o:
        sys.exit(0 if planted(o.get("mutate") == "perp") else 1)
    mp.mp.dps = int(o.get("dps", "80"))
    d = np.load(pos[0], allow_pickle=True)
    mt = json.loads(str(d["meta"]))
    N = int((float(mt["D"]) - 2) // 2)
    c0, cp, cm = (np.load(o[k], allow_pickle=True) for k in ("c0", "cp", "cm"))
    a = mp.mpf(float(c0["a"]))
    zl = mp.mpf(float(mt["nodes"][-1])) ** 2
    tl = (1 - zl) / (1 + a * zl)
    h = mp.mpf(o["h"])
    res, ok_lin, shift, mean, spread = analyse(c0, cp, cm, h, N, tl)
    print("state %s D %g N %d a %g K %d t_l %.6f h %s" % (pos[0], mt["D"], N, float(a), c0["U"].shape[0] - 1, float(tl),
                                                           o["h"]))
    for nm in FIELDS:
        q = res[nm]
        print("  %-2s |v_0| 1e%.2f  |w| 1e%.2f  L %.1e  delta* %s  r %.2e" % (nm, q["v0"], q["w"], q["L"],
                                                                              mp.nstr(q["delta_star"], 6), q["r"]))
    print("linearity %s; delta* mean %s, spread %.2e; the band at the state %s" % (
        "PASS" if ok_lin else "FAIL", mp.nstr(mean, 6), float(spread),
        "IS a Delta shift (r <= 0.1, spread <= 10%)" if shift else "is NOT only a Delta shift"))
    if "out" in o:
        with open(o["out"], "w") as f:
            json.dump(dict(state=pos[0], D=mt["D"], N=N, a=float(a), h=o["h"], linear=bool(ok_lin), shift=bool(shift),
                           delta_star_mean=mp.nstr(mean, 12), spread=float(spread),
                           fields={nm: dict(res[nm], delta_star=mp.nstr(res[nm]["delta_star"], 12)) for nm in FIELDS}),
                      f)
    sys.exit(0 if ok_lin else 1)


if __name__ == "__main__":
    main()
