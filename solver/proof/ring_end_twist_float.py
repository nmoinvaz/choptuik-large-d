#!/usr/bin/env python3
"""Float64 check of the twist coefficient of ring_end_cert.py `twist` (#1335, claim 5): numerical evidence, not a proof.

    ring_end_twist_float.py SAMPLE.npz --z=X,Y [--rk4=400] [--iters=800] [--amps=2e-3,4e-3,8e-3] [--json=OUT] [--mutate=sign]

Shares with the certificate only the stored field.  The half echo is the float64 RK4 map of solver/newmath/light_rays.py (its own field
code and its own Jacobian).  The fixed point z* is polished in that map; its Jacobian gives the eigenvector v and the left vector l with
l.v = 1; an orbit z_k then has w_k = l.(z_k - z*) and the angle per iterate arg(w_{k+1} / w_k).  The mean angle less the angle of the
ring, over the mean of |w|^2, tends to Im d of the certificate as the amplitude goes to 0, and a straight line in |w|^2 gives it at 0:
the printed value is the Richardson step (4 s(A) - s(2A)) / 3 of the two smallest amplitudes.  `--mutate=sign` flips the sign of the
quadratic term of the orbit's start (a different orbit, same ring): the value must not change, so it is a check of the amplitude
convention and not of the map.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "newmath"))
import ring_end as RE

KW, ARGS = RE.KW, RE.ARGS


def main():
    L = RE.load_rays()
    b, _ = RE.state_for(L, ARGS[0])
    n = int(KW.get("rk4", 400))
    z0 = np.array([float(v) for v in KW["z"].split(",")]).reshape(2, 1)
    for _ in range(40):
        zT, Phi, _, _, _, _ = L.rk4(b, 0.0, b.Delta / 2, z0, n, xlim=(b.XLO, 1.0))
        r = (zT - z0)[:, 0]
        if np.abs(r).max() < 1e-14:
            break
        z0 = z0 - np.linalg.solve(Phi[:, :, 0] - np.eye(2), r).reshape(2, 1)
    J = Phi[:, :, 0]
    tr, det = J[0, 0] + J[1, 1], np.linalg.det(J)
    th = np.arccos(tr / 2)
    mu = complex(np.cos(th), np.sin(th))
    v = np.array([J[0, 1], mu - J[0, 0]])
    ell = np.array([J[1, 0], mu - J[0, 0]])
    ell = ell / (ell @ v)
    amps = [float(a) for a in KW.get("amps", "2e-3,4e-3,8e-3").split(",")]
    iters = int(KW.get("iters", 800))
    z = np.stack([(z0[:, 0] + 2 * np.real(a * v)) for a in amps], axis=1)
    sgn = -1.0 if KW.get("mutate") == "sign" else 1.0
    z = z0 + sgn * (z - z0)
    w_prev = ell @ (z - z0)
    ang, w2 = np.zeros(len(amps)), np.zeros(len(amps))
    for k in range(iters):
        z, _, _, alive, _, _ = L.rk4(b, 0.0, b.Delta / 2, z, n, xlim=(b.XLO, 1.0))
        w = ell @ (z - z0)
        ang += np.angle(w / w_prev)
        w2 += np.abs(w) ** 2
        w_prev = w
    s = (ang / iters - th) / (w2 / iters)
    print("trace %.9f det %.9f rotation number %.9f" % (tr, det, th / 2 / np.pi))
    for a, v_ in zip(amps, s):
        print("amplitude %.1e  (angle - theta) / <|w|^2> = %.3f" % (a, v_))
    rich = (4 * s[0] - s[1]) / 3
    print("Richardson from the two smallest amplitudes: %.3f" % rich)
    if "json" in KW:
        json.dump(dict(sample=os.path.basename(ARGS[0]), z=[float(z0[0, 0]), float(z0[1, 0])], rk4=n, iters=iters, trace=float(tr), det=float(det),
                       rotation_number=float(th / 2 / np.pi), amps=amps, slope=[float(x) for x in s], richardson=float(rich)), open(KW["json"], "w"), indent=1)


if __name__ == "__main__":
    main()
