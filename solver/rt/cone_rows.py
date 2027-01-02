"""Bounds of one output coefficient of a matrix on Chebyshev data of sup norm at most 1 on an ellipse E_eta, for the weighted
coordinates of cone_matrix.py: a_j = cosh(j eta_star) c_j, with f = sum_j c_j T_j (j < N per component).

Two bounds of |sum_j K_ij a_j| hold for every f with sup |f| <= 1 on E_eta (eta >= eta_star):
  inf  sum_j |K_ij| km_j                      from |c_j| <= 2 e^(-j eta) (Laurent coefficients on |w| = e^eta)
  l2   sqrt(sum_j (K_ij km_j)^2)              from the mean of |f|^2 on E_eta: c_0^2 + sum_(j>=1) x_j^2 (1 + e^(-4 j eta)) <= 1 with
                                              x_j = c_j e^(j eta) / 2, and a_j = km_j x_j
with km_0 = 1 and km_j = (1 + e^(-2 j eta_star)) e^(-j (eta - eta_star)). A matrix with two components (columns j < N and N <= j
< 2N) has two independent functions, so the bounds of the halves add. Both are upper bounds of the same number; `rows` takes the
smaller per row.

    python3 cone_rows.py --parseval   sqrt(1 + sum_(j>=1) km_j^2) of the class eta_m, all degrees and above 550, and the sum of km_j above 550
    python3 cone_rows.py --selftest [--mutate=shrink]
        random K and random f of unit sup (sampled on the boundary of E_eta), and f = T_j / cosh(j eta), for which (K a)_i = K_ij
        cosh(j eta_star) / cosh(j eta); the bound must not lie below any of them. --mutate=shrink (bound times 0.9) must exit 1.
"""
import sys
import numpy as np

MUT = None
if __name__ == "__main__":
    for _a in sys.argv[1:]:
        if _a.startswith("--mutate="):
            MUT = _a.split("=", 1)[1]


def class_weights(N, eta_star=0.215, eta=None):
    """km_j for the data class of sup <= 1 on E_eta (eta = eta_star when omitted), N degrees."""
    eta = eta_star if eta is None else eta
    j = np.arange(N)
    return np.r_[1.0, (1 + np.exp(-2 * eta_star * j[1:])) * np.exp(-j[1:] * (eta - eta_star))]


def rows(K, km):
    """(inf, l2) bounds of every row of K (columns: two components of len(km) each)."""
    N = len(km)
    pieces = [K[:, k * N:(k + 1) * N] * km for k in range(K.shape[1] // N)]
    inf = sum(np.abs(p).sum(1) for p in pieces)
    l2 = sum(np.sqrt((p ** 2).sum(1)) for p in pieces)
    if MUT == "shrink":
        inf, l2 = 0.9 * inf, 0.9 * l2
    return inf, l2


def selftest():
    rng = np.random.default_rng(7)
    N, eta_star, worst = 40, 0.215, 0.0
    th = np.linspace(0, 2 * np.pi, 4000, endpoint=False)
    for eta in (0.215, 0.2156637, 0.3):
        km = class_weights(N, eta_star, eta)
        z = np.cosh(eta + 1j * th)
        V = np.polynomial.chebyshev.chebvander(z, N - 1)
        K = rng.standard_normal((30, 2 * N)) * np.tile(np.exp(-0.05 * np.arange(N)), 2)
        inf, l2 = rows(K, km)
        bound = np.minimum(inf, l2)
        for trial in range(300):
            val = np.zeros(30, dtype=complex)
            for k in range(2):
                c = (rng.standard_normal(N) + 1j * rng.standard_normal(N) * (trial % 2)) * np.exp(-rng.uniform(0, 0.4) * np.arange(N))
                f = V @ c
                c = c / np.abs(f).max()
                val += K[:, k * N:(k + 1) * N] @ (c * np.cosh(eta_star * np.arange(N)))
            worst = max(worst, (np.abs(val) / bound).max())
        E = np.hstack([np.eye(N), np.zeros((N, N))])
        einf, el2 = rows(E, km)
        for j in range(N):
            c = np.zeros(N)
            c[j] = 1 / np.cosh(j * eta)
            a = c * np.cosh(eta_star * np.arange(N))
            worst = max(worst, (np.abs(K[:, :N] @ a) / bound).max(), (np.abs(a[j]) / min(einf[j], el2[j])))
    print(f"largest value over bound {worst:.4f} (must be at most 1)")
    if worst > 1 + 1e-12:
        print("FAIL: a bound lies below a value")
        sys.exit(1)
    print("PASS")


def parseval(N=20000, eta_star=0.215, delta=6.637e-4, nc=550):
    km = class_weights(N, eta_star, eta_star + delta)
    print(f"(P) sup <= 1 on E_eta_m: sum_j |a_j| <= {np.sqrt((km ** 2).sum()):.3f} per component over all degrees, "
          f"{np.sqrt((km[nc + 1:] ** 2).sum()):.3f} above {nc}; coefficient by coefficient above {nc}: {km[nc + 1:].sum():.1f}")


if __name__ == "__main__":
    if "--parseval" in sys.argv:
        parseval()
    elif "--selftest" in sys.argv:
        selftest()
    else:
        print(__doc__)
