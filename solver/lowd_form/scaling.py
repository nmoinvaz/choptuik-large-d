#!/usr/bin/env python3
"""How the low-D solution scales as D -> 3, measured on stored tilted states (notes/LOW_D_FORM_S.md, section 2).

Per state (zh + zl the state, json meta; layout: centre p1, c0 (M each), 4M per node (p, m, a, c on the half grid),
horizon m_h, a_h (M each), Delta last), with eps = D - 3 = n - 1:
- the centre pulse: p1's odd harmonics F_k fitted as ln|F_k| = c + gamma ln k - beta k over k 41-161 (gamma 0 is a
  simple pole pair at theta_r +- i beta, gamma -1/2 an inverse square root), theta_r from the slope of the unwrapped
  phase of F_k (mod pi), max |p1|, the top band (largest |F_k| over k > 0.9 M against |F_1|);
- the pole term's size cpole (|F_k| e^{beta k} averaged over the window), and the pulse's width in x,
  w_x = c0(theta_r) beta / omega (the optical-time width, which the 2+1 point source carries unchanged in r);
- the centre lapse c0: its min, max, mean and its value at theta_r over its mean (the stretch of the optical-time map
  d sigma / d theta = c0 / <c0>);
- the metric in B = eps a^2: its largest value over the nodes and where, its tau-mean at the last node and at x 0.5,
  the horizon's mean eps a_h^2, and x_in, where the tau-mean of B first reaches 0.1 (log-interpolated between nodes);
- the inner zone: at each node with x <= 0.005 the fit (gamma, beta) of p;
- the outer floor: the rms of m's odd harmonics k > 61 at x 0.5 over |F_1| of m there.

Planted truth (`selftest`, criteria fixed before any state was read): spectra with a known pole pair (beta 0.0173 and
0.033, gamma 0), a known inverse square root (beta 0.02, gamma -1/2), each over a smooth part, sampled on the M 320 half
grid with relative noise 1e-6 and a flat floor of 1e-4 above k 241, and read through the same code: beta within 2%, gamma
within 0.06, theta_r within 0.01 rad; a planted flat floor of 1e-5 over a fast-decaying field: the floor read within
20%. Also printed, as information: the bias of (gamma, beta) when the pole carries a (1 +- 3/k) factor. `--mutate=gamma` plants gamma -1/2 where 0 is expected and
must fail (exit 1).

    python3 solver/lowd_form/scaling.py selftest [--mutate=gamma]
    python3 solver/lowd_form/scaling.py measure STATE.npz [...] [--csv=PATH]   (one row per state, then the power-law
                                                                        fits; --csv also writes the rows to PATH)
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))
import la  # noqa: E402  (double-double fits, AGENTS.md)

LO, HI = 41, 161


def odd_spec(f):
    """complex odd harmonics F_k, k = 1, 3, ..., M - 1 of an antiperiodic half-grid field"""
    M = len(f)
    return np.arange(1, M, 2), (np.fft.rfft(np.r_[f, -f]) / M)[1::2]


def pole_fit(f, lo=LO, hi=HI):
    """(gamma, beta, theta_r) of the odd field f's spectrum on k in [lo, hi]"""
    ks, F = odd_spec(f)
    sel = (ks >= lo) & (ks <= hi)
    X = np.c_[np.ones(sel.sum()), np.log(ks[sel]), ks[sel]]
    co = la.lstsq(X, np.log(np.abs(F[sel])), cov=False).x
    ph = np.unwrap(np.angle(F[sel]))
    slope = la.polyfit(ks[sel].astype(float), ph, 1)[0]
    return float(co[1]), float(-co[2]), float((-slope) % np.pi)


def floor_level(f, kmin=61):
    """rms of the odd harmonics k > kmin over |F_1|"""
    ks, F = odd_spec(f)
    return float(np.sqrt(np.mean(np.abs(F[ks > kmin]) ** 2)) / abs(F[0]))


def unpack(path):
    z = np.load(path, allow_pickle=True)
    meta = json.loads(str(z["meta"]))
    M, nodes = int(meta["M"]), list(meta["nodes"])
    s = z["zh"] + z["zl"]
    K = len(nodes)
    nd = s[2 * M:2 * M + 4 * M * K].reshape(K, 4, M)
    mh = s[2 * M + 4 * M * K:3 * M + 4 * M * K]
    ah = s[3 * M + 4 * M * K:4 * M + 4 * M * K]
    return meta, M, np.array(nodes), s[:M], s[M:2 * M], nd, mh, ah, s[-1]


def measure(path):
    meta, M, nodes, p1, c0, nd, mh, ah, Delta = unpack(path)
    D = float(meta["D"])
    eps = D - 3.0
    g, b, th = pole_fit(p1)
    ks, F = odd_spec(p1)
    top = float(np.abs(F[ks > 0.9 * M]).max() / abs(F[0]))
    theta = np.arange(M) * np.pi / M
    # c0 at theta_r by its trigonometric interpolant (even field: period pi on the half grid)
    C = np.fft.rfft(np.r_[c0, c0]) / (2 * M)
    kk = np.arange(len(C))
    w = np.where((kk > 0) & (kk < M), 2.0, 1.0)
    c0_at = float(np.real(np.sum(w * C * np.exp(1j * kk * th))))
    B = eps * nd[:, 2, :] ** 2
    Bmean = B.mean(axis=1)
    i_max = int(np.unravel_index(np.argmax(B), B.shape)[0])
    j = int(np.argmax(Bmean >= 0.1))
    x_in = float(np.exp(np.interp(np.log(0.1), np.log(Bmean[j - 1:j + 1]), np.log(nodes[j - 1:j + 1]))))
    i5 = int(np.argmin(np.abs(nodes - 0.5)))
    inner = []
    for i, x in enumerate(nodes):
        if x <= 0.0051:
            gp, bp, _ = pole_fit(nd[i, 0])
            inner.append((float(x), round(gp, 3), round(bp, 4)))
    sel = (ks >= LO) & (ks <= HI)
    cpole = float(np.exp(np.mean(np.log(np.abs(F[sel])) + b * ks[sel])))     # |F_k| e^{beta k} at gamma 0
    omega = 2 * np.pi / float(Delta)
    return dict(path=path, D=D, eps=eps, Delta=float(Delta), M=M, gamma=g, beta=b, theta_r=th, p1max=float(np.abs(p1).max()),
                cpole=cpole, c0_r=c0_at, w_x=c0_at * b / omega,
                F1=float(abs(F[0])), top=top, c0min=float(c0.min()), c0max=float(c0.max()), c0mean=float(c0.mean()),
                stretch=c0_at / float(c0.mean()), Bmax=float(B.max()), x_Bmax=float(nodes[i_max]),
                B_last=float(Bmean[-1]), B_half=float(Bmean[i5]), B_h=float(np.mean(eps * ah ** 2)), x_in=x_in,
                floor=floor_level(nd[i5, 1]), inner=inner)


# ------------------------------------------------------------------ planted truth
def planted(M, beta, gamma, theta_r, rng, floor=0.0, sub=0.0, kfl=61):
    """half-grid samples of an antiperiodic field: C k^gamma e^{-beta k} e^{-i k theta_r} (1 + sub / k) on odd k, over
    a smooth part 50 e^{-0.4 k}, with relative noise 1e-6 on every k and a flat floor of relative size `floor` on
    k > kfl"""
    F = np.zeros(M + 1, complex)
    k = np.arange(1, M, 2)
    F[k] = 30.0 * k ** gamma * np.exp(-beta * k) * np.exp(-1j * k * theta_r) * (1 + sub / k) + 50.0 * np.exp(-0.4 * k)
    F[k] *= 1 + 1e-6 * rng.standard_normal(len(k))
    if floor:
        big = k > kfl
        ph = np.exp(2j * np.pi * rng.random(big.sum()))
        F[k[big]] += floor * abs(F[1]) * ph
    return np.fft.irfft(F * M, n=2 * M)[:M]


def selftest(mutate):
    rng = np.random.default_rng(3)
    M = 320
    ok = True
    cases = [(0.0173, 0.0, 1.94), (0.033, 0.0, 1.94), (0.02, -0.5, 0.8)]
    for beta, gamma, th in cases:
        plant_g = -0.5 if (mutate == "gamma" and gamma == 0.0) else gamma
        f = planted(M, beta, plant_g, th, rng, floor=1e-4, kfl=241)
        g, b, t = pole_fit(f)
        good = abs(b - beta) / beta < 0.02 and abs(g - gamma) < 0.06 and abs(t - th % np.pi) < 0.01
        ok &= good
        print(f"plant beta {beta} gamma {plant_g} theta {th}: read beta {b:.5f} gamma {g:.3f} theta {t:.4f} "
              f"(expect gamma {gamma}) {'ok' if good else 'FAIL'}")
    for sub in (-3.0, 3.0):
        g, b, t = pole_fit(planted(M, 0.0173, 0.0, 1.94, rng, floor=1e-4, kfl=241, sub=sub))
        print(f"information: plant gamma 0 with a (1 {sub:+.0f}/k) factor: read beta {b:.5f} gamma {g:.3f}")
    f = planted(M, 0.6, 0.0, 1.0, rng, floor=1e-5)
    fl = floor_level(f)
    good = abs(fl / 1e-5 - 1) < 0.2
    ok &= good
    print(f"plant floor 1e-5: read {fl:.3e} {'ok' if good else 'FAIL'}")
    print("selftest", "PASS" if ok else "FAIL")
    return ok


def powerlaw(eps, y):
    """exponent q of y ~ eps^q by least squares in logs"""
    return float(la.polyfit(np.log(eps), np.log(y), 1)[0])


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    cmd = sys.argv[1]
    mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
    if cmd == "selftest":
        return 0 if selftest(mutate) else 1
    if cmd == "measure":
        rows = sorted((measure(p) for p in sys.argv[2:] if not p.startswith("--")), key=lambda r: -r["D"])
        keys = ["D", "Delta", "beta", "gamma", "theta_r", "p1max", "cpole", "F1", "top", "c0min", "c0max", "c0_r",
                "stretch", "w_x", "Bmax", "B_last", "B_h", "x_in", "floor"]
        print(" ".join(f"{k:>9s}" for k in keys))
        for r in rows:
            print(" ".join(f"{r[k]:9.4g}" for k in keys))
        out = next((x.split("=", 1)[1] for x in sys.argv if x.startswith("--csv=")), "")
        if out:
            # each value as the repr of its float64, the state named by its file
            with open(out, "w") as f:
                f.write(",".join(["state"] + keys) + "\n")
                for r in rows:
                    f.write(",".join([os.path.basename(r["path"])] + [repr(float(r[k])) for k in keys]) + "\n")
        for r in rows:
            print(f"D {r['D']}: inner p fits (x, gamma, beta) {r['inner']}")
        eps = np.array([r["eps"] for r in rows])
        print("power laws y ~ eps^q (all states; the five closest to D 3):")
        for k in ["beta", "p1max", "cpole", "F1", "c0min", "c0max", "c0mean", "c0_r", "w_x", "Bmax", "B_last", "B_h",
                  "x_in", "floor"]:
            y = np.array([r[k] for r in rows])
            print(f"  {k:7s} q = {powerlaw(eps, y):+.3f} ({powerlaw(eps[-5:], y[-5:]):+.3f});  y/sqrt(eps): "
                  f"{y[0] / np.sqrt(eps[0]):.4g} .. {y[-1] / np.sqrt(eps[-1]):.4g}")
        s = np.sqrt(eps)
        for k in ["B_h", "beta"]:
            y = np.array([r[k] for r in rows])
            b1, b0 = la.polyfit(s, y, 1)
            print(f"  {k} = {b0:.4f} + {b1:.4f} sqrt(eps), largest residual {np.max(np.abs(y - b0 - b1 * s)):.1e}")
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
