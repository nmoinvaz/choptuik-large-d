#!/usr/bin/env python3
"""third_361_check.py STATE.txt CENTRE [--Jmax=60] [--mutate=omega|coef]: the certificate's center of the third solution
against a state of ladder_newton.cpp, which shares the equations with it and nothing else (proof/A_all_third.md).

STATE: "M J a", omega, then for each power of v = u/(u + a) the real and imaginary parts of the odd harmonics of Y and of Z.
CENTRE: a center .json of nk_point.py, an exact center of third_361_run.py sharpen, or its nk_second.py center.
The state's Y is taken to the series in u (mpmath, 60 digits) and its phase to Y(0,1) imaginary.  Passes, exit 0, when
omega agrees within 1e-11 and the sum of |difference| rho^j over j <= Jmax and every harmonic of the state within 1e-9;
--mutate=omega moves the center's omega by 1e-9 and --mutate=coef one coefficient by 1e-6, and each must exit 1."""
import json
import sys
from decimal import Decimal
from fractions import Fraction
from math import comb

import mpmath as mp

mp.mp.dps = 60
kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))


def mpq(x): return mp.mpf(x.numerator) / x.denominator


def read_state(path):
    t = open(path).read().split(); M, J, a = int(t[0]), int(t[1]), mp.mpf(t[2]); w = mp.mpf(t[3]); K = (M + 1) // 2
    v = [mp.mpf(x) for x in t[4:]]; assert len(v) == (J + 1) * 4 * K, "not the layout of ladder_newton.cpp"
    Y = [[mp.mpc(v[j * 4 * K + 2 * k], v[j * 4 * K + 2 * k + 1]) for k in range(K)] for j in range(J + 1)]
    return M, J, a, w, Y


def read_centre(path):
    """{(j, mu)}: the coefficient of u^j e^(i mu theta) (mu > 0), omega, and the rho of the file"""
    o = json.load(open(path)); out = {}
    if "Yre" in o:                                                     # nk_second.py's center
        unit = mp.mpf(2) ** -o["S"]; rho = mp.mpf(o["rho"][0]) / o["rho"][1]; M = (len(o["Yre"][0]) - 1) // 2
        for j, (p, q) in enumerate(zip(o["Yre"], o["Yim"])):
            for i in range(M + 1, 2 * M + 1):
                if (i - M) % 2: out[j, i - M] = mp.mpc(int(p[i]), int(q[i])) * unit / rho ** j
        return out, int(o["w"]) * unit, rho
    rho = mpq(Fraction(o["rho"]))
    if "S" in o:
        unit = mp.mpf(2) ** -o["S"]
        for j, m, a, b in o["Y"]:
            if m > 0: out[j, m] = mp.mpc(int(a), int(b)) * unit / rho ** j
        return out, int(o["omega"]) * unit, rho
    for v in o["Y"]:
        if v[1] > 0:
            z = mp.mpc(v[2], v[3]) + (mp.mpc(v[4], v[5]) if len(v) > 4 else 0); out[v[0], v[1]] = z / rho ** v[0]
    return out, mp.mpf(str(Decimal(o["omega"]))), rho


def main():
    a_ = [v for v in sys.argv[1:] if not v.startswith("--")]
    M, J, a, ws, Ys = read_state(a_[0]); cen, wc, rho = read_centre(a_[1]); mutate = kw.get("mutate"); Jmax = min(int(kw.get("Jmax", 60)), J)
    if mutate == "omega": wc += mp.mpf("1e-9")
    if mutate == "coef": cen[3, 3] += mp.mpf("1e-6") / rho ** 3
    K = (M + 1) // 2
    # u = a v/(1 - v): the coefficient of u^j in v^k is C(j-1, k-1) (-1)^(j-k) a^-j
    U = [[Ys[0][k]] + [mp.fsum(Ys[n][k] * (comb(j - 1, n - 1) * (-1) ** (j - n)) for n in range(1, j + 1)) / a ** j for j in range(1, Jmax + 1)] for k in range(K)]
    turn = 1j if abs(1j * U[0][0] - cen[0, 1]) < abs(-1j * U[0][0] - cen[0, 1]) else -1j                # theta -> theta +- pi/2
    worst, total, big = (0, None), mp.mpf(0), mp.mpf(0)
    for k in range(K):
        mu = 2 * k + 1
        for j in range(Jmax + 1):
            d = abs(U[k][j] * turn ** mu - cen.get((j, mu), 0)) * rho ** j; total += 2 * d; big += 2 * abs(cen.get((j, mu), 0)) * rho ** j
            if d > worst[0]: worst = (d, (j, mu))
    dw = abs(wc - ws); D = 2 * mp.pi / wc; Ds = 2 * mp.pi / ws
    print(f"state M {M} J {J} a {mp.nstr(a, 8)}; center at rho {mp.nstr(rho, 8)}; j <= {Jmax}, mu <= {M}")
    print(f"omega center {mp.nstr(wc, 25)}\nomega state  {mp.nstr(ws, 25)}\n  difference {mp.nstr(dw, 3)} (limit 1e-11)")
    print(f"Delta center {mp.nstr(D, 20)}, state {mp.nstr(Ds, 20)}, difference {mp.nstr(abs(D - Ds), 3)}")
    print(f"sum of |Y center - Y state| rho^j: {mp.nstr(total, 3)} (limit 1e-9) of |Y| {mp.nstr(big, 5)}; largest {mp.nstr(worst[0], 3)} at (j, mu) {worst[1]}")
    ok = dw < mp.mpf("1e-11") and total < mp.mpf("1e-9")
    print("PASS" if ok else "FAIL"); return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
