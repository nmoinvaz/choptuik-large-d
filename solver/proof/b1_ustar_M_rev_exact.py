#!/usr/bin/env python3
"""Review of item (M) (#366): a finite-amplitude test of the crude Groenwall bound of b1_ustar_M_rev.py on one ray, with the exact model.

The exact M = 1 outer system of b1_ustar_M_routes.py (b5_system.Model.f_eps, the b-mode slaved to first order, n = e^{--n}) is
integrated in mpmath along the ray z = rho e^{i theta} from rho = s0 to g(theta) = u* e^{-c theta} twice: from the inner series at
s0 e^{i theta} and from the same start plus a perturbation of weighted size N0. The perturbation is the worst one of the linear flow of
the inner (eps = 0) variational equation (b1_ustar_M_rev.planted_amplification's matrix, double precision, rates written from B5_inner.md
Lemma 2): all seven components at their weights c_P rho, rho, c_C rho with the phases that line up the largest row at the end. N0 is chosen
so that the linear flow predicts N_end = --final (a fraction of the half ball, whose radius is 1 in N), at most 1e-3 at the arc. The test
passes when the exact N_end is within 5 % of the prediction (the nonlinear terms of the exact system and the eps-parts are then small at that size) and below e^{G}
N0 of b1_ustar_M_rev.json (when that record is present).

    python3 b1_ustar_M_rev_exact.py --chain=C --theta=0 [--final=0.3] [--n=70] [--dps=40] [--out=record.json] [--mutate=stiff]
Exit 0 when the test passes, 1 otherwise. --mutate=stiff: the stiff term Phi/(2z^2) of the linear flow with the wrong sign (the predicted
amplification is then e^{40} too small, the exact N_end is far above the prediction, or the integration breaks down: exit 1). One ray takes about 3 minutes.
Needs python-flint 0.9.0, mpmath, numpy, scipy. No 80-bit longdouble. Run under nice -n 10.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
sys.argv = [sys.argv[0], "run", f"--dps={OPTS.get('dps', '40')}"]       # b1_ustar_M_routes parses argv at import
import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
import b1_ustar_M_routes as R  # noqa: E402
import b1_ustar_M_rev as V  # noqa: E402
import b5_bounds as BB  # noqa: E402

mp.mp.dps = int(OPTS.get("dps", "40"))


def main():
    ch = OPTS.get("chain", "C")
    theta = float(OPTS.get("theta", "0"))
    final = float(OPTS.get("final", "0.3"))
    lnn = float(OPTS.get("n", "70"))
    p = V.load(f"b1_ustar_{ch}_b5_path.json")
    u = mp.mpf(p["path"]["ustar"])
    c = mp.mpf(p["path"]["c"])
    s0 = mp.mpf("0.0089") * mp.cos(mp.mpf("0.3"))
    th = mp.mpf(theta)
    g = u * mp.exp(-c * th)
    cP, cC = float(V.CP.mid()), float(V.CC.mid())
    rep = BB.inner_rep(p["rp"], 12, "2e-6", "1e-6")
    w, P, Q, Cc = V.np_series(rep)
    e = np.exp(1j * theta)

    def A(rho):
        M, y = V.numeric_jacobian(w, P, Q, Cc, rho * e)
        if MUT == "stiff":                                    # the stiff term 1/(2z^2) of the Phi rows with the wrong sign
            z = rho * e
            M[2, 2] -= 1 / (z * z)
            M[3, 3] -= 1 / (z * z)
        return M
    sol = solve_ivp(lambda r, v: (e * (A(r) @ v.reshape(7, 7))).ravel(), (float(s0), float(g)), np.eye(7, dtype=complex).ravel(),
                    method="DOP853", rtol=1e-9, atol=1e-14)
    Phi = sol.y[:, -1].reshape(7, 7)
    om = lambda r: np.array([cP * r, cP * r, r, r, cC * r, cC * r, cC * r])
    a0, a1 = om(float(s0)), om(float(g))
    rows = [sum(abs(Phi[i, j]) * a0[j] for j in range(7)) / a1[i] for i in range(7)]
    i_star = int(np.argmax(rows))
    AN = rows[i_star]
    N0 = min(final / AN, 1e-3)                                # a small start: at most 1e-3 of the half ball at the arc
    pred = N0 * AN                                            # the linear flow's N_end (--final when the ray amplifies enough)
    delta = [N0 * a0[j] * np.exp(-1j * np.angle(Phi[i_star, j])) for j in range(7)]
    print(f"chain {ch}, theta {theta}: linear amplification ln A_N = {math.log(AN):.3f}, N0 = {N0:.3e}", flush=True)
    sysm = R.System(lnn)
    zs = s0 * mp.exp(1j * th)
    y0 = sysm.series_state(zs)

    def integrate(y):
        zf, dzf = R.make_leg("ray", theta=th, ra=s0, rb=g)
        nst = R.nsteps(zf, 0.25)
        f = lambda s, yy: [v * dzf(s) for v in sysm.rates(zf(s), yy)]
        H = mp.mpf(1) / nst
        for i in range(nst):
            y, err = R.bs_step(f, mp.mpf(i) * H, y, H)
        return y
    t0 = time.time()
    try:
        yb = integrate(list(y0))
        yp = integrate([a + mp.mpc(d) for a, d in zip(y0, delta)])
    except (ZeroDivisionError, ValueError, OverflowError) as ex:          # the exact flow left the field's domain: the prediction was wrong
        print(f"FAIL: the exact integration broke down ({type(ex).__name__}: {ex})")
        return 1
    dY = [complex(b - a) for a, b in zip(yb, yp)]
    rho = float(g)
    Nend = max(abs(dY[0]) / (cP * rho), abs(dY[1]) / (cP * rho), abs(dY[2]) / rho, abs(dY[3]) / rho, abs(dY[4]) / (cC * rho),
               abs(dY[5]) / (cC * rho), abs(dY[6]) / (cC * rho))
    ok = abs(Nend / pred - 1) < 0.05
    # the bound e^G of the record, when present
    bound = None
    rec = os.path.join(HERE, "b1_ustar_M_rev.json")
    if os.path.exists(rec):
        d = json.load(open(rec))
        row = next((r for r in d["rows"] if r["chain"] == ch), None)
        if row is not None:
            i = min(len(row["slices"]) - 1, int(theta / (math.pi / 2 + 0.3) * len(row["slices"])))
            bound = row["slices"][i][1]
            ok = ok and (Nend / N0 <= math.exp(bound))
    print(f"exact N_end = {Nend:.6g} against the linear prediction {pred:.6g} (ratio {Nend / pred:.7f}); measured amplification "
          f"ln = {math.log(Nend / N0):.3f}" + (f" <= G = {bound:.3f}" if bound is not None else "") + f"  [{time.time() - t0:.0f} s]: "
          + ("pass" if ok else "FAIL"))
    if "out" in OPTS:
        json.dump(dict(chain=ch, theta=theta, final=final, lnn=lnn, ln_AN=math.log(AN), N0=N0, N_end=Nend, pred=pred, ratio=Nend / pred, G=bound,
                       ok=bool(ok), mutate=MUT, dps=mp.mp.dps), open(OPTS["out"], "w"), indent=1)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
