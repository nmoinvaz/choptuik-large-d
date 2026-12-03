#!/usr/bin/env python3
"""Do p1's high harmonics follow Darboux's law from its nearest complex-time singularity?

    python3 harmonics_darboux.py OUT.csv STATE.npz [STATE.npz ...]     # each state's highest released harmonic is K
    python3 harmonics_darboux.py --planted                             # the planted test only

    # the stored table: the ladder records' h23 states of D 4000-8000 (I1098-mac-a/ladder_records) and D 50000's h21
    # tail state (I1098-mm5/ladder/D50000/tail), from the raw-data repository at 2874443f9, copied into one folder
    python3 harmonics_darboux.py data/harmonics_darboux.csv S/release_ls_h23_D4000.0000.npz ... S/release_ls_h21_D50000.0000.npz

For a periodic solution analytic in a strip, the Fourier coefficients' late orders follow
|c_k| ~ C k^(-beta) e^(-a k) (1 + d/k + ...), a the singularity's distance from the real axis in the harmonic angle and
beta its type (Darboux's method; P. Henrici, Applied and Computational Complex Analysis vol. 2, 1977, sec. 11.1 and
13.1). The law is fitted, linear in log |c_k|, on the odd k = 5..13 at each D, and predicts k = 15..K; the control is
the pure geometric law log |c_k| = L - a k fitted on the same k, which must do worse wherever the law holds.

Criteria, written before any run:
- Planted: c_k of (1 - r e^(i t))^(-g) - (1 + r e^(i t))^(-g), odd k, r = 17.42^(-1/2), g = 1/2 (exactly
  2 Gamma(k + g) r^k / (Gamma(g) k!), so a = -ln r, beta = 1 - g). The law's prediction at k = 15..23 within 1e-3
  relative, a within 1e-3 and beta within 0.05 of the truth; the geometric control above 1e-2 at k = 23.
- Real states: OK when the law predicts |c_15| and |c_17| within 1e-2 relative at every D, WATCH within 1e-1, BAD
  otherwise. Harmonics 19 and up are reported, not judged: at D 50000 harmonic 19 holds its patch value (#1146).
Exit 1 if the planted test fails.
"""
import csv
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import harmonics_vs_D as H  # noqa: E402

mp.mp.dps = 160
FIT = [5, 7, 9, 11, 13]


def lstsq(rows, ys):
    A = mp.matrix(rows)
    y = mp.matrix(ys)
    return mp.lu_solve(A.T * A, A.T * y)


def fit(mags):
    """the law's (L, beta, a, d) and the control's (L, a), each from log |c_k| at the FIT orders"""
    ys = [mp.log(mags[k]) for k in FIT]
    law = lstsq([[1, -mp.log(k), -k, mp.mpf(1) / k] for k in FIT], ys)
    geo = lstsq([[1, -k] for k in FIT], ys)
    return law, geo


def predict(law, geo, k):
    pl = mp.exp(law[0] - law[1] * mp.log(k) - law[2] * k + law[3] / k)
    pg = mp.exp(geo[0] - geo[1] * k)
    return pl, pg


def planted():
    r, g = 1 / mp.sqrt(mp.mpf("17.42")), mp.mpf(1) / 2
    mags = {k: 2 * mp.gamma(k + g) * r ** k / (mp.gamma(g) * mp.factorial(k)) for k in range(1, 24, 2)}
    law, geo = fit(mags)
    ok = abs(law[2] / -mp.log(r) - 1) <= 1e-3 and abs(law[1] - (1 - g)) <= 0.05
    print(f"planted: a {mp.nstr(law[2], 8)} (truth {mp.nstr(-mp.log(r), 8)}), beta {mp.nstr(law[1], 6)} (truth 0.5)")
    for k in range(15, 24, 2):
        pl, pg = predict(law, geo, k)
        el, eg = abs(pl / mags[k] - 1), abs(pg / mags[k] - 1)
        print(f"  k {k}: law {mp.nstr(el, 3)}, geometric {mp.nstr(eg, 3)}")
        ok = ok and el <= 1e-3
    ok = ok and abs(predict(law, geo, 23)[1] / mags[23] - 1) > 1e-2
    print("planted:", "PASS" if ok else "FAIL")
    return ok


def main():
    ok = planted()
    if "--planted" in sys.argv or not ok:
        sys.exit(0 if ok else 1)
    out, states = sys.argv[1], sys.argv[2:]
    rows = []
    for path in states:
        parts, meta = H.load(path)
        K = int(os.path.basename(path).split("_h")[1].split("_")[0])
        n = mp.mpf(meta["D_str"]) - 2
        ks = list(range(1, K + 1, 2))
        cc = H.coeffs(parts, int(meta["M"]), ks)
        mags = {k: mp.sqrt(cc[k][0] ** 2 + cc[k][1] ** 2) * mp.sqrt(n) for k in ks}
        law, geo = fit(mags)
        print(f"D {meta['D_str']} (h{K}): a {mp.nstr(law[2], 6)}, beta {mp.nstr(law[1], 5)}, d {mp.nstr(law[3], 4)}; "
              f"geometric a {mp.nstr(geo[1], 6)}")
        for k in range(15, K + 1, 2):
            pl, pg = predict(law, geo, k)
            el, eg = pl / mags[k] - 1, pg / mags[k] - 1
            print(f"  k {k}: |c_k| sqrt(n) {mp.nstr(mags[k], 6)}, law {mp.nstr(el, 3)}, geometric {mp.nstr(eg, 3)}")
            rows.append(dict(D=meta["D_str"], k=k, abs_sqrt_n=mp.nstr(mags[k], 12), law_rel=mp.nstr(el, 4),
                             geo_rel=mp.nstr(eg, 4), a=mp.nstr(law[2], 8), beta=mp.nstr(law[1], 6),
                             d=mp.nstr(law[3], 6), geo_a=mp.nstr(geo[1], 8)))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    worst = max(abs(mp.mpf(r["law_rel"])) for r in rows if r["k"] in (15, 17))
    print(f"worst law error at k 15, 17: {mp.nstr(worst, 3)} ->",
          "OK" if worst <= 1e-2 else "WATCH" if worst <= 1e-1 else "BAD")


if __name__ == "__main__":
    main()
