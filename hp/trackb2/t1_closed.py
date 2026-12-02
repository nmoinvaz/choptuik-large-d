"""T1 of hp/trackb2/PLAN.md (#1148), the closed-form side: shares no code with the path.

The free field's centre-regular solution for harmonic lambda is f = 2F1(lambda/2, (lambda+1)/2; (n+1)/2; z)
(LARGE_D_BASICS 3.4). At z0 = n xi1^2 > 1 it is read above and below the cut:

  f+-(z0) = mpmath.hyp2f1(a, b, c, z0 +- i eps),  eps = 10^-(dps + 20)
  J(lambda) = f+(z0) - f-(z0)                     the jump, analytic in lambda; 2i Im f+ for real lambda
  kappa_J(lambda) = |f+(z0)| / |dJ/dlambda|        error in lambda per unit relative change of the readout state

dJ/dlambda is a complex-step central difference, h = 10^-(dps/3), checked against h/10.

Gauss's connection formula gives |J| = 2 pi^(1/2) |Gamma((n+1)/2) / Gamma(n/2 + 1 - lambda)| / |2^(1-lambda) Gamma(lambda)|
times a factor of z0 that depends on n and xi1 only through xi1 and O(1/n) terms. Hence kappa_J grows like (n/2)^(1/2 - lambda)
at a planted root lambda = -k (1/Gamma has a simple zero there), and like (n/2)^(1/2) e^(-O(|lambda|^2/n)) at
lambda = i j omega.

    python3 t1_closed.py [--dps 160] [--out FILE.json]

prints, for n = 998 and 3998, xi1 = 0.2 and 0.3, lambda = i j omega (j = 1, 3, 5, 7, omega = 2 pi / 1.645) and
lambda = -1, -2, -3: Im f+(z0), |J|, kappa_J, and the ratios kappa_J(3998)/kappa_J(998).
"""
import json
import sys

import mpmath as mp


def f_pm(lam, n, z0, sgn, eps):
    return mp.hyp2f1(lam / 2, (lam + 1) / 2, (n + 1) / mp.mpf(2), z0 + sgn * 1j * eps)


def jump(lam, n, z0, eps):
    return f_pm(lam, n, z0, +1, eps) - f_pm(lam, n, z0, -1, eps)


def djump(lam, n, z0, eps, h):
    return (jump(lam + h, n, z0, eps) - jump(lam - h, n, z0, eps)) / (2 * h)


def main():
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    dps = int(o.get("dps", "160"))
    mp.mp.dps = dps + 40
    eps = mp.mpf(10) ** (-(dps + 20))
    h = mp.mpf(10) ** (-(dps // 3))
    om = 2 * mp.pi / mp.mpf("1.645")
    lams = [("j%d" % j, 1j * j * om) for j in (1, 3, 5, 7)] + [("r%d" % k, mp.mpf(-k)) for k in (1, 2, 3)]
    rows = []
    for xi1 in ("0.2", "0.3"):
        for n in (998, 3998):
            z0 = n * mp.mpf(xi1) ** 2
            for tag, lam in lams:
                fp = f_pm(lam, n, z0, +1, eps)
                J = jump(lam, n, z0, eps)
                dJ = djump(lam, n, z0, eps, h)
                dJ2 = djump(lam, n, z0, eps, h / 10)
                kap = abs(fp) / abs(dJ)
                rows.append(dict(xi1=xi1, n=n, lam=tag, im_fp=mp.nstr(mp.im(fp), 25), abs_J=mp.nstr(abs(J), 6),
                                 kappa_J=mp.nstr(kap, 8), dJ_rel_check=mp.nstr(abs(dJ - dJ2) / abs(dJ), 3)))
                print(json.dumps(rows[-1]))
    print("ratios kappa_J(3998)/kappa_J(998):")
    for xi1 in ("0.2", "0.3"):
        for tag, _ in lams:
            k = {r["n"]: mp.mpf(r["kappa_J"]) for r in rows if r["xi1"] == xi1 and r["lam"] == tag}
            print("  xi1 %s %s %s" % (xi1, tag, mp.nstr(k[3998] / k[998], 6)))
    if "out" in o:
        with open(o["out"], "w") as fh:
            json.dump(rows, fh, indent=1)


if __name__ == "__main__":
    main()
