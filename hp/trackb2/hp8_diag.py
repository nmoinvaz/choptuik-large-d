#!/usr/bin/env python3
"""#1154 amendment 6 (c), the stall of hp8_delta.py's M 8 solve taken apart: is it the precision or the Jacobian?

From the ladder state truncated to M 8 (hp8_delta.truncate), --steps full double-double Newton steps (hp8_delta's
run takes the same ones), then at that state:
  - the Newton step in double-double and in quad-double (newton_s on 2 and 4 parts): if they agree to many digits, the
    step is not limited by the precision;
  - max|F| along the quad-double step at lam = 1, 1/2, ..., 1/64 (points in double-double, residual in quad-double): a residual that grows like lam^2 |dz|^2 past
    some lam is the nonlinearity of the near-null direction, not rounding;
  - the exact Jacobian's singular values (its double-double parts summed in float64, numpy SVD) at the start and after
    each step, and the weakest right singular
    vector's weight per field group, and per harmonic in p1.
Optionally (--S0_od=1) the stored M 48 state's residual on the ladder's system in octo-double, the ladder's own check.

    python3 hp8_diag.py --state=LADDER.npz [--steps=2] [--S0_od=0] [--threads=1]
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import hp8_delta as H  # noqa: E402


def main():
    import form_s as FS
    from hpkernel.driver import dd_add
    from octo_corrector import load_o
    o = H.opts(sys.argv[1:])
    z8, meta = load_o(o["state"])
    M0, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    kw = dict(kt=int(meta.get("kt", 36)), kc=int(meta["kc"]), ks=int(meta["ks"]), threads=int(o.get("threads", "1")))
    mob, segs = float(meta.get("hmob", 0.0) or 0.0), meta["segs"]
    if o.get("S0_od", "0") == "1":
        t0 = time.time()
        s0 = FS.make_solver_s(D, M0, nodes, kfreeze=meta.get("kfreeze"), segs=segs, mob=mob, **kw)
        F = s0.residual_s([np.ascontiguousarray(z8[q]) for q in range(8)], 0)
        print("S0 in octo-double: max|F| %.3e (blocks %s), %.0f s" % (H.maxF(F), " ".join(
            "%.1e" % b for b in FS.blocks_s(F, M0, K)), time.time() - t0), flush=True)
        del s0
    M = 8
    (zh, zl), _ = H.truncate(z8, M0, M, K, FS.groups_s)
    s = FS.make_solver_s(D, M, nodes, kfreeze=None, segs=segs, mob=mob, **kw)
    path = [(zh, zl)]
    for it in range(int(o.get("steps", "2"))):
        d, _, _, _ = s.newton_s([zh, zl], 0)
        zh, zl = (np.ascontiguousarray(v) for v in dd_add(zh, zl, np.asarray(d[0]), np.asarray(d[1])))
        print("step %d: max|F| %.3e" % (it + 1, H.maxF(s.residual_s([zh, zl], 0))), flush=True)
        path.append((zh, zl))
    z4 = [zh, zl, np.zeros(len(zh)), np.zeros(len(zh))]
    d2, _, p2a, p2b = s.newton_s([zh, zl], 0)
    d4, _, p4a, p4b = s.newton_s(z4, 0)
    v2 = np.asarray(d2[0]) + np.asarray(d2[1])
    v4 = np.asarray(d4[0]) + np.asarray(d4[1])
    print("Newton step at this state: |dz| %.3e (dd), %.3e (qd); max|dz_dd - dz_qd| / |dz| %.2e; Delta part %+.6e "
          "(dd), %+.6e (qd); pivots dd %.1e..%.1e, qd %.1e..%.1e" % (
              np.abs(v2).max(), np.abs(v4).max(), np.abs(v2 - v4).max() / np.abs(v4).max(), v2[-1], v4[-1],
              p2a, p2b, p4a, p4b), flush=True)
    F0 = H.maxF(s.residual_s(z4, 0))
    zero = np.zeros(len(zh))
    for k in range(7):
        lam = 0.5 ** k
        th, tl = (np.ascontiguousarray(v) for v in dd_add(zh, zl, lam * np.asarray(d4[0]), lam * np.asarray(d4[1])))
        Ft = H.maxF(s.residual_s([th, tl, zero, zero], 0))
        print("  lam 1/%d: max|F| %.3e (from %.3e), ratio %.2e" % (2 ** k, Ft, F0, Ft / F0), flush=True)
    def svd(z):
        J = s.jacobian_s(list(z), 0)
        return np.linalg.svd(np.asarray(J[0]) + np.asarray(J[1]))
    for k, zk in enumerate(path):
        sk = svd(zk)[1]
        print("singular values after %d steps: largest %.3e; smallest %s" % (k, sk[0], " ".join(
            "%.2e" % x for x in sk[-4:])), flush=True)
    U, sv, Vt = svd((zh, zl))
    g = FS.groups_s(M, K)
    for r in (1, 2):
        v = Vt[-r]
        w = {nm: float(np.linalg.norm(v[sl])) for nm, sl in g.items()}
        w["Delta"] = float(abs(v[-1]))
        top = sorted(w.items(), key=lambda kv: -kv[1])[:6]
        th = np.pi * np.arange(M) / M
        print("  weakest %d (sv %.2e): by group %s" % (r, sv[-r], ", ".join("%s %.2f" % kv for kv in top)))
        for nm, _ in top[:3]:
            if nm == "Delta":
                continue
            f = v[g[nm]]
            hs = range(1, M, 2) if H.odd_group(nm) else range(0, M + 1, 2)
            hw = {h: float(abs(np.sum(f * np.exp(-1j * h * th))) / M) for h in hs}
            print("    %s by harmonic: %s" % (nm, ", ".join("h%d %.3f" % kv for kv in hw.items())))
    return 0


if __name__ == "__main__":
    sys.exit(main())
