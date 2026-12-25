#!/usr/bin/env python3
"""The least value of q = (1 - c/x) p^2 + (1 + c/x) m^2 on stored states of the critical solution, for paper/physics, Eq. (8): the bound
1/(n - 1 + min q) needs n - 1 + min q > 0. Double precision, numerical evidence.

  python3 paper_review_phys_minq.py STATE.npz ... [--csv=FILE] [--mutate=sign|metric]
States: hp's (center 2M values, 4M a node, horizon) or form S's (2M, 3M a node); the fields are read at the nodes, q is needed between them too. So
  0 to the first node: the power series in x from the state's p_1 and c_0;
  node to node, and from the last node to x = 0.97: Eqs. (A1) integrated outward (DOP853), a from the slaved equation at each x.
  x >= 0.97: only the horizon's q = 2 m_h^2 >= 0 is read. Where x >= c, q >= 0.
Checks: each integration must meet the next stored node, the series the first one, to 1e-4 of the largest field. For hp's
states the slaved 1/a^2 must equal the stored one to 1e-3,
and q by the formula must equal ((omega B_theta + n - 1)/B - (n - 1)) with the stored a, to 1e-2 n. The misses are printed; they reach 4e-5 and 5e-4 only for the 48-harmonic states below D = 5.5.
The norm of the inverse is that of the matrix on the state's grid.
A state with n - 1 + min q < 0 is reported in capitals; that is a result, not a failure.
Controls, exit 1: sign (c/x with the other sign in q), metric (n for n - 1 in the slaved equation)."""
import csv
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp

opt = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:] if v.startswith("--")); mut = opt.get("mutate", ""); bad = 0; rows = [["D", "min_q", "x", "min_q_on_the_stored_grid", "max_q", "n_minus_1_plus_min_q", "least_n_minus_1_plus_mean_q", "largest_norm_of_inverse_times_n_minus_1", "worst_miss", "state"]]
sg = -1 if mut == "sign" else 1; q_of = lambda x, p, m, c: (1 - sg * c / x) * p * p + (1 + sg * c / x) * m * m


def least(x, p, m, c):
    """the least q over theta, between the grid points too: q < 0 only in a window about 1/n wide, which the grid steps over at large D"""
    H = len(p) // 2; k = np.arange(-H, H + 1); co = []
    for v in (p, m, c): h = np.fft.fftshift(np.fft.fft(v)) / (2 * H); h = np.append(h, h[0]); h[[0, -1]] *= 0.5; co.append(h)
    q = lambda t: q_of(x, *[(np.exp(1j * t[:, None] * k) @ h).real for h in co])
    t = np.arange(16 * H) * np.pi / (8 * H); v = q(t); lo, at = 9e9, 0
    for i in np.flatnonzero((v <= np.roll(v, 1)) & (v <= np.roll(v, -1))):
        a, h = t[i], t[1]
        for _ in range(5): g = np.linspace(a - h, a + h, 21); w_ = q(g); a = g[np.argmin(w_)]; h /= 8; lo = min(lo, w_.min())
    return lo


for name in [v for v in sys.argv[1:] if not v.startswith("--")]:
    z = np.load(name, allow_pickle=False); meta = json.loads(str(z["meta"])); M, nodes = meta["M"], meta["nodes"]; y = sum(z[k].astype(float) for k in ("z4", "z3", "z2", "zl", "zh") if k in z.files); n = float(meta["D"]) - 2; w = 2 * np.pi / y[-1]
    F = 4 if len(y) == 4 * M + 4 * M * len(nodes) + 1 else 3; assert F == 4 or len(y) == 3 * M + 3 * M * len(nodes) + 1; k = 1j * np.fft.fftfreq(2 * M, 1 / (2 * M)); k[M] = 0
    odd = lambda v: np.concatenate([v, -v]); even = lambda v: np.concatenate([v, v]); d = lambda v: np.fft.ifft(k * np.fft.fft(v)).real; st = [y[2 * M + F * M * i: 2 * M + F * M * (i + 1)].reshape(F, M) for i in range(len(nodes))]
    node = [(odd(s[0]), odd(s[1]), even(s[F - 1])) for s in st]; Dm = np.fft.ifft(k[:, None] * np.fft.fft(np.eye(2 * M), axis=0), axis=0).real

    def B_of(x, p, m, c):              # omega B_theta = (n - 1 + q) B - (n - 1)
        q = (1 - c / x) * p * p + (1 + c / x) * m * m; nn = n - (mut != "metric"); return np.linalg.solve(w * Dm - np.diag(nn + q), -nn * np.ones(2 * M))

    def rhs(x, v):
        p, m, c = v.reshape(3, -1); G = (n - 1) * c * (1 / B_of(x, p, m, c) - 1); s = n / 2 * c * (p + m)
        return np.concatenate([(-w * x * d(p) + (G - c) * p + s) / (x * (x - c)), (-w * x * d(m) - (G - c) * m - s) / (x * (x + c)), G / x])

    def center(p1, c0, K):              # coefficients of p, m, c, a in x
        N = 2 * M; P, Q, C, A = (np.zeros((K + 1, N)) for _ in range(4)); P[1], Q[1], C[0], A[0] = p1, -p1, c0, 1; mul = lambda a, b, k_: sum(a[i] * b[k_ - i] for i in range(k_ + 1))
        A2, PP, QQ, CS, G = (np.zeros((K + 1, N)) for _ in range(5)); A2[0] = 1
        for j in range(1, K + 1):
            # x a_x = a (p^2 + m^2 + (n-1)(1 - a^2))/2; the terms with a_j: j a_j = -(n-1) a_j + known
            PP[j], QQ[j] = mul(P, P, j), mul(Q, Q, j); kn = mul(A, A, j) - 2 * A[0] * A[j]; rest = sum((A[i] * ((PP[j - i] + QQ[j - i]) - (n - 1) * A2[j - i]) for i in range(1, j)), 0 * p1) / 2 + (PP[j] + QQ[j] - (n - 1) * kn) / 2
            A[j] = rest / (j + n - 1); A2[j] = kn + 2 * A[j]; C[j] = (n - 1) * sum((C[i] * A2[j - i] for i in range(j)), 0 * p1) / j; G[j] = j * C[j]
            if j == 1: continue
            # x (x - c) p_x = -omega x p_theta + (G - c) p + (n/2) c (p + m) and the one for m, at the power j
            S = P + Q; l1 = -w * d(P[j - 1]) - (j - 1) * P[j - 1] + sum((((j - i) * C[i] + G[i] - C[i]) * P[j - i] + n / 2 * C[i] * S[j - i] for i in range(1, j)), 0 * p1); l2 = -w * d(Q[j - 1]) - (j - 1) * Q[j - 1] - sum((((j - i) * C[i] + G[i] - C[i]) * Q[j - i] + n / 2 * C[i] * S[j - i] for i in range(1, j)), 0 * p1)
            # -c0 j p + c0 p - (n/2) c0 (p + m) = l1;  c0 j m - c0 m + (n/2) c0 (p + m) = l2
            t = j - 1 + n / 2; h = n / 2; a1, a2 = -l1 / c0, l2 / c0; det = t * t - h * h; P[j], Q[j] = (t * a1 - h * a2) / det, (t * a2 - h * a1) / det
        return P, Q, C
    norm = lambda q: 1 / np.linalg.svd(w * Dm - np.diag(n - 1 + q), compute_uv=False)[-1]; mean, worst = 9e9, 0
    big = max(abs(v[0]).max() + abs(v[1]).max() for v in node); best, where, top, miss, da, dq = 9e9, 0, -9e9, [], 0, 0; low = min(q_of(x, *v).min() for x, v in zip(nodes, node))
    K = 60; P, Q, C = center(odd(y[:M]), even(y[M:2 * M]), K); at = lambda x: [sum(a[j] * x ** j for j in range(K, -1, -1)) for a in (P, Q, C)]; v = at(nodes[0]); miss.append(max(abs(v[i] - node[0][i]).max() for i in (0, 1)) / big)
    for x in np.linspace(nodes[0] / 40, nodes[0], 40):
        q = q_of(x, *at(x)); top = max(top, q.max())
        if (v := least(x, *at(x))) < best: best, where = v, x
    for i, x0 in enumerate(nodes):
        x1 = nodes[i + 1] if i + 1 < len(nodes) else 0.97; xs = np.linspace(x0, x1, 25); r = solve_ivp(rhs, (x0, x1), np.concatenate(node[i]), method="DOP853", t_eval=xs, rtol=1e-9, atol=1e-13)
        if not r.success: miss.append(9e9); break
        for x, v in zip(xs, r.y.T):
            q = q_of(x, *v.reshape(3, -1)); top = max(top, q.max()); mean = min(mean, q.mean())
            if x in xs[::4]: worst = max(worst, norm(q))
            if (v := least(x, *v.reshape(3, -1))) < best: best, where = v, x
        if i + 1 < len(nodes): miss.append(max(abs(a - b).max() for a, b in zip(r.y[:, -1].reshape(3, -1)[:2], node[i + 1][:2])) / big)
        if F == 4: b = 1 / even(st[i][2]) ** 2; da = max(da, abs(B_of(x0, *node[i]) - b).max()); dq = max(dq, abs((w * d(b) + n - 1) / b - (n - 1) - q_of(x0, *node[i])).max() / n)
    mh = y[-1 - (2 if F == 4 else 1) * M:][:M]; top = max(top, 2 * (mh ** 2).max()); ok = max(miss) < 1e-4 and da < 1e-3 and dq < 1e-2; bad += not ok; holds = n - 1 + best > 0
    print(("ok    " if ok else "FAIL  ") + f"D {meta['D']}: min q {best:.4e} at x {where:.3f} (on the stored grid {low:.4e}), max q {top:.4f}, n - 1 + min q = {n - 1 + best:.7g}{'' if holds else ' < 0, THE BOUND DOES NOT APPLY'}, n - 1 + mean q >= {n - 1 + mean:.4f}, (n - 1) |inverse| <= {(n - 1) * worst:.4f}; misses: " + " ".join(f"{v:.0e}" for v in miss) + (f"; slaved 1/a^2 against the stored {da:.0e}, q from the stored a {dq:.0e} n" if F == 4 else ""), flush=True)
    rows.append([meta["D"], f"{best:.4e}", f"{where:.3f}", f"{low:.4e}", f"{top:.4f}", f"{n - 1 + best:.7g}", f"{n - 1 + mean:.5g}", f"{(n - 1) * worst:.4f}", f"{max(max(miss), da):.0e}", name.split("/")[-1]])
if "csv" in opt:
    with open(opt["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows([rows[0]] + sorted(rows[1:], key=lambda r: r[0]))
print(f"{bad} failures"); sys.exit(int(bad > 0))
