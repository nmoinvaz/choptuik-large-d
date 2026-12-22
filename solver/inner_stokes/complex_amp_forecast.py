"""Forecast of sup |S_1| on |x| = R from the 22 stored sigma_k alone (#363, proof/P5_scope.md 7). Written before any
complex-amplitude solve was run.

S_1/S_1^(1) = sum_k sigma_k x^k, sigma_0..sigma_22 at w/w_inf = 1 from ../inner_amp/scan45J1250 (the file
solver/proof/entire_cert.py reads for K = 22). Three columns per R and form:
  sum22   the 22nd partial sum itself (a number only where the terms have died: see `tailrel`)
  law     the same sum with sigma_k, k = 23..60 from the fitted law sigma_k = C a^k/Gamma(k + b) (C, a, b fitted on
          k = 17..22 by two-point ratios): an extrapolation, not data
  tailrel the 23..60 part of `law` at the maximizing point over the 22nd sum there
Also the G form G = e^{-kbar x} S_1, kbar = 0.893 + 0.550i (D_entire.md 2). Where on the circle: arg x at the max.
    python3 complex_amp_forecast.py       writes ../../data/complex_amp_forecast.csv
"""
import glob
import json
import os
import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SCAN = os.path.join(HERE, "..", "inner_amp", "scan45J1250")
KBAR = 0.893 + 0.550j
X0 = 7.397
RS = (2, 5, 10, 11, 12, 13, 15, 20)


def load(wf=1.0):
    for fn in glob.glob(os.path.join(SCAN, "*.json")):
        r = json.load(open(fn))
        if abs(r["wf"] - wf) < 1e-9:
            return [complex(mp.mpc(mp.mpf(a), mp.mpf(b))) for a, b in r["sigma_str"]]


def law_extend(sig, K=60, k0=17):
    """sigma_k, k > 22 from |sigma_{k+1}/sigma_k| = a/(k + b) with complex a/(k+b) fitted on k0..22"""
    ks = np.arange(k0, 22)
    rat = np.array([sig[k] / sig[k + 1] for k in ks])          # (k + b)/a
    c = np.polyfit(ks, rat, 1)                                  # complex linear fit
    out = list(sig)
    for k in range(22, K):
        out.append(out[k] / (c[0] * k + c[1]))
    return out


def gco(sig, kap):
    n = len(sig)
    return [complex(sum(mp.mpc(sig[m]) * (-mp.mpc(kap)) ** (k - m) / mp.factorial(k - m) for m in range(k + 1))) for k in range(n)]


def sup_circle(co, R, n=4096):
    ph = np.linspace(0, 2 * np.pi, n, endpoint=False)
    x = R * np.exp(1j * ph)
    v = np.polyval(co[::-1], x)
    i = np.abs(v).argmax()
    return abs(v[i]), ph[i]


def main():
    sig = load()
    ext = law_extend(sig)
    rows = []
    for form, kap in (("S1", 0.0), ("G", KBAR)):
        c22 = gco(sig, kap) if kap else sig
        c60 = gco(ext, kap) if kap else ext
        for R in RS:
            m22, p22 = sup_circle(c22, R)
            m60, p60 = sup_circle(c60, R)
            lead = max(abs(c22[k]) * R ** k for k in range(23))
            rows.append((form, R, m22, p22, m60, p60, lead, abs(c22[22]) * R ** 22))
    # what a tail bound M (x0/R)^{K+1}/(1 - x0/R) <= eps needs of M = sup |G| (proof/D_entire.md 3: eps = 2.6e-3 for a box of
    # radius 0.01, 2.6e-4 for 1e-3), x0 = 7.397
    need = {}
    for R in RS:
        for K in (12, 22):
            for eps in (2.6e-3, 2.6e-4):
                need[(R, K, eps)] = eps * (1 - X0 / R) / (X0 / R) ** (K + 1) if R > X0 else float("nan")
    out = os.path.join(HERE, "..", "..", "data", "complex_amp_forecast.csv")
    with open(out, "w") as f:
        f.write("form,R,sup22,argmax22,sup_law60,argmax_law60,largest_term22,last_term22,M_allowed_K12_eps2.6e-3,M_allowed_K22_eps2.6e-3,M_allowed_K12_eps2.6e-4,M_allowed_K22_eps2.6e-4\n")
        for r in rows:
            nd = [need[(r[1], K, e)] for e in (2.6e-3, 2.6e-4) for K in (12, 22)]
            nd = [nd[0], nd[1], nd[2], nd[3]]
            f.write("%s,%d,%.6e,%.4f,%.6e,%.4f,%.6e,%.6e,%.4e,%.4e,%.4e,%.4e\n" % (r + tuple(nd)))
            print("%s R=%2d  sup22 %.3e at arg %+.3f | law-extended %.3e at arg %+.3f | largest term of the 22 %.2e, last %.2e | allowed M: %.2e %.2e %.2e %.2e" % (r + tuple(nd)))


if __name__ == "__main__":
    main()
