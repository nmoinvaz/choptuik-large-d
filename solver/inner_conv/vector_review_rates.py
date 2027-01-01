#!/usr/bin/env python3
"""vector_review_rates.py: vector-mode rates at D = infinity from the pair of the review's section 1, on its own series code (#1335).

Shares no code with conv.py, mode_tensor.py or mode_vector.py; it reads only the stored state of the first solution (the array x of
conv.py's npz: M, J, rho, omega and D_(j,mu), y = sum_j D_(j,mu) xi^(2j+1) e^(i mu theta), scaled by rho^j), as data.
Background, rebuilt here from y alone with u = xi^2, Y = y / xi = sum_j D_j u^j, E = Y^2 / 2, 2 T c = c u E (T = u d_u, c(0) = 1),
Z = (2T + 1 + omega d_theta) Y / c. Its own check: u (2T + 2 + omega d_theta) Z = 2 T (c Y) order by order (printed as `background`).
Pair at e = 0 (D = infinity), s = lambda + l, A_s = s + omega d_theta + 2T:
    A_s chi = c Q,    A_(s+1) Q = 2 (c chi)_u = c E chi + 2 c chi_u.
Truncation: series in u / rho up to order J, harmonics |mu| <= Mh of one parity, chi_(J+1) = 0. The eigenvalues s of that matrix
are listed, lambda = s - l, and compared with the rows of data/mode_vector.csv (first solution, D inf) at l = 2, 3, 4.
The tensor pair (no E term) gives the map of section 2: tensor s plus 1 is a vector s.

    vector_review_rates.py STATE [--J=30 --Mh=13 --csv=data/mode_vector.csv] [--mutate=noE|shift|sign|scale]

Exit 0 when the background residual is below 1e-5, the rightmost stable eigenvalue of each class matches the CSV to 1e-4 (1.6e-5 at J 24, Mh 9) at l = 2, 3, 4 and every
tensor eigenvalue with Re s >= -2.5 has a vector partner at s + 1 except the kernel s = -i mu omega, chi constant in u and Q = 0. --mutate=noE drops c E chi, --mutate=shift uses A_s on the second equation, --mutate=sign flips
the sign of chi_u, --mutate=scale reads the state without its rho^j; each must exit 1. Float64 only; no 80-bit longdouble."""
import csv
import os
import sys

import numpy as np

kw = {a.split("=")[0][2:]: a.split("=")[1] for a in sys.argv[1:] if a.startswith("--") and "=" in a}
pos = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = kw.get("mutate", "")
NT = 256


def fourier(P, mus):
    th = 2 * np.pi * np.arange(NT) / NT
    return P @ np.exp(1j * np.outer(mus, th))


def load(path, J, scale=True):
    z = np.load(path)
    M, Js, rho, om = int(z["M"]), int(z["J"]), float(z["rho"]), float(z["x"][-1])
    L = M + 1
    mus = np.arange(-L, L + 1)
    pos_odd = [m for m in range(1, L + 1) if m % 2 == 1]
    K = len(pos_odd)
    a = z["x"][:2 * K * (Js + 1)].reshape(Js + 1, K, 2)
    c = a[..., 0] + 1j * a[..., 1]
    D = np.zeros((Js + 1, 2 * L + 1), complex)
    for i, m in enumerate(pos_odd):
        D[:, L + m] = c[:, i]
        D[:, L - m] = np.conj(c[:, i])
    return D, mus, rho, om, Js


def background(path, J, Jb=None):
    D, mus, rho, om, Js = load(path, J, scale=(MUT != "scale"))
    J = min(J, Js)
    Yk = fourier(D[:J + 1], mus)                      # Y_j(theta) in units of (u / rho)^j (series coefficient scaled by rho^j)
    if MUT == "scale":
        Yk = fourier(D[:J + 1] * (rho ** np.arange(J + 1))[:, None] ** 2, mus)
    mu = np.fft.fftfreq(NT, 1.0 / NT)
    Lh = (len(mus) - 1) // 2

    def cut(f):
        """drop harmonics above those the stored series carries (its own truncation); no effect on the modes' matrix below"""
        g = np.fft.fft(f, axis=-1); g[..., np.abs(mu) > Lh] = 0
        return np.fft.ifft(g, axis=-1)

    E = np.zeros_like(Yk)
    for j in range(J + 1):
        E[j] = cut(0.5 * sum(Yk[i] * Yk[j - i] for i in range(j + 1)))
    c = np.zeros_like(Yk); c[0] = 1
    for j in range(1, J + 1):                         # j c_j = (rho / 2) sum_(i<j) E_i c_(j-1-i), c_u = c E / 2 with u = rho w
        c[j] = cut(0.5 * rho * sum(E[i] * c[j - 1 - i] for i in range(j)) / j)

    def dth(f):
        return np.fft.ifft(1j * mu * np.fft.fft(f, axis=-1), axis=-1)

    X = np.array([(2 * j + 1) * Yk[j] for j in range(J + 1)]) + om * dth(Yk)     # (2T + 1 + omega d_theta) Y
    # c Z = X  ->  Z = X / c as a series
    ci = np.zeros_like(c); ci[0] = 1
    for j in range(1, J + 1):
        ci[j] = cut(-sum(c[i] * ci[j - i] for i in range(1, j + 1)))
    Zk = np.array([cut(sum(ci[i] * X[j - i] for i in range(j + 1))) for j in range(J + 1)])
    cY = np.array([cut(sum(c[i] * Yk[j - i] for i in range(j + 1))) for j in range(J + 1)])
    res = []
    sc = max(np.abs(2 * j * cY[j]).max() for j in range(1, J + 1))
    for j in range(1, J + 1):
        lhs = rho * ((2 * (j - 1) + 2) * Zk[j - 1] + om * dth(Zk[j - 1]))
        rhs = 2 * j * cY[j]
        g = np.fft.fft(lhs - rhs) / NT; g[np.abs(mu) > 9] = 0
        res.append(np.abs(np.fft.ifft(g) * NT).max() / sc)
    return Yk, E, c, om, rho, res, J


def fmat(f, mus):
    """multiplication by f(theta) on the harmonics mus"""
    fh = np.fft.fft(f) / NT
    return np.array([[fh[(a - b) % NT] for b in mus] for a in mus])


def pair(E, c, om, rho, J, mus, kind):
    H = len(mus); n = (J + 1) * H
    C = [fmat(c[k], mus) for k in range(J + 1)]
    CE = [fmat(sum(c[i] * E[k - i] for i in range(k + 1)), mus) for k in range(J + 1)]
    A = np.zeros((2 * n, 2 * n), complex)
    sh = 0 if MUT != "shift" else 1
    ix = lambda part, j: slice(part * n + j * H, part * n + (j + 1) * H)
    diag = np.diag(1j * om * mus)
    for j in range(J + 1):
        A[ix(0, j), ix(0, j)] += -(diag + 2 * j * np.eye(H))
        A[ix(1, j), ix(1, j)] += -(diag + (2 * j + 1 - sh) * np.eye(H))
        for k in range(J + 1 - j):                                   # (c Q)_(j + k) and (c E chi)_(j + k) from order j
            A[ix(0, j + k), ix(1, j)] += C[k]
            if kind == "vector" and MUT != "noE":
                A[ix(1, j + k), ix(0, j)] += CE[k]
        sg = -1 if MUT == "sign" else 1
        if j >= 1:
            for k in range(J + 1 - (j - 1)):                         # 2 c chi_u: chi_j enters order j - 1 + k with (2 j / rho) C_k
                if j - 1 + k <= J:
                    A[ix(1, j - 1 + k), ix(0, j)] += sg * (2 * j / rho) * C[k]
    return A


def rates(path, J, Mh, par, kind, Jb):
    Yk, E, c, om, rho, res, Jb = background(path, Jb)
    J = min(J, Jb)
    mus = np.array([m for m in range(-Mh, Mh + 1) if m % 2 == par])
    A = pair(E, c, om, rho, J, mus, kind)
    w = np.linalg.eigvals(A)
    return w[np.argsort(-w.real)], om, res


def stable(w1, w2, om, lo=-3.5, tol=1e-4):
    """eigenvalues of w1 with Re s >= lo and |Im s| <= 2.5 omega that w2 (larger J and Mh) also has, sorted by real part"""
    r = [x for x in w1 if x.real >= lo and abs(x.imag) <= 2.5 * om and np.min(np.abs(w2 - x)) < tol]
    return sorted(r, key=lambda x: -x.real)


def fold(z, om):
    """Im reduced to (-omega, omega]: the class is invariant under a shift by 2 i omega of the harmonics"""
    return complex(z.real, ((z.imag + om) % (2 * om)) - om)


def main():
    path = pos[0]
    J, Mh = int(kw.get("J", 30)), int(kw.get("Mh", 13))
    csvf = kw.get("csv", os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "mode_vector.csv"))
    ok = True
    Yk, E, c, om, rho, res, Jb = background(path, J)
    print(f"omega = {om:.9f}, rho = {rho}; background u (2T + 2 + omega d_th) Z = 2 T (c Y), |mu| <= 9, residual per order j = 1..{Jb} over the "
          f"largest right side: max {max(res):.1e} (j <= 3: {max(res[:3]):.1e})")
    good = max(res) < 1e-5
    print(f"  {'ok' if good else 'FAIL'}: background residual below 1e-5 (the state's harmonic cut M = 17 leaks inward, 3e-7 at worst)")
    ok &= good
    rows = [r for r in csv.DictReader(open(csvf)) if r["solution"] == "first" and r["D"] == "inf"]
    spec = {}
    for par, name in ((0, "even"), (1, "odd")):
        wv = rates(path, J, Mh, par, "vector", J)[0]
        wv2 = rates(path, J + 6, Mh + 2, par, "vector", J + 6)[0]
        wt = rates(path, J, Mh, par, "tensor", J)[0]
        wt2 = rates(path, J + 6, Mh + 2, par, "tensor", J + 6)[0]
        spec[name] = (stable(wv, wv2, om), stable(wt, wt2, om))
    for l in (2, 3, 4):
        for name in ("even", "odd"):
            sv = spec[name][0]
            top = fold(sv[0] - l, om)
            ref = [r for r in rows if int(r["l"]) == l and r["class"] == name and r["sign"] == "any"][0]
            rl = complex(float(ref["lambda_re"]), float(ref["lambda_im"]))
            d = min(abs(top - rl), abs(top - np.conj(rl)))
            print(f"  l = {l} {name:4s}: top stable rate {top.real:+.9f} {top.imag:+.9f}i (Im mod 2 omega), csv any {rl.real:+.9f} {rl.imag:+.9f}i, |diff| {d:.1e}")
            ok &= d < 1e-4
    for name in ("even", "odd"):
        sv, st = spec[name]
        miss = [x for x in st if x.real >= -2.5 and np.min(np.abs(np.array(sv) - (x + 1))) > 1e-4]
        cnt = len([x for x in st if x.real >= -2.5])
        kern = [m for m in miss if abs(m.real) < 1e-4 and abs(m.imag / om - round(m.imag / om)) < 1e-4]
        print(f"  map s_t -> s_t + 1, {name}: tensor eigenvalues with Re s >= -2.5: {cnt}; without a vector partner: {len(miss)}, of them s_t = -i mu omega "
              f"(chi constant in u, Q = 0: the kernel): {len(kern)}" + (f" at {[complex(round(m.real, 6), round(m.imag, 6)) for m in miss]}" if miss else ""))
        ok &= len(kern) == len(miss) and cnt - len(miss) >= 1
    print("ALL OK" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
