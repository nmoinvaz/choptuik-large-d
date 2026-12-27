#!/usr/bin/env python3
"""cone_states.py: the field on the past light cone, for outer_patch.py, from states of the series, of the log-radius solver and of the shooting
solver rtshoot (#1332).

    cone_states.py add SOLUTION:POINTS:STATE ...      adds rows to data/cone_data.csv; STATE is a .txt of ladder_newton_n (the center series in
                                                      v = u/(u + a)), an .npz of log_colloc.py or an .rts of rtshoot;
                                                      POINTS the points in half a period
    cone_states.py check SOLUTION:STATE ... [--mutate=norm|cone]     the harmonics of m against the row of cone_data.csv at the same solution and D

Variables (log_colloc.py): u = x^2/n with x = r/(-t), n = D - 2, theta = w ln(1/(-t)), and Y, Z with r phi_r = u Z/(2 sqrt n) and
r phi_t/c = sqrt(u) Y/2 in the normalization of outer_patch.py: the field equation of c there, 2 c_u = c E, makes u E its g, and the E equation then
reads r b_r/b = u Q/2 - g, which is 2 (r phi_r)^2 + 2 (r phi_t/c)^2 - g.  The past light cone is u = h(theta) with w x' = x - c, x^2 = n h.  Along it
r falls as t rises, so m = d phi/d ln r = r phi_r - r phi_t/c, and the time of outer_patch.py is -ln r = theta/w - ln x.
In an .rts the cone is xi = 1, where D^- = -d/dt (solver/rt/gg_to_rt.py, delta_cone.py): -ln r grows at the rate mu - omega_2^-, by half a period
while t goes round once, and m = omega_4^-/(sqrt 2 (mu - omega_2^-)).
Needs gmpy2, numpy, scipy and, for an .npz, multidouble."""
import csv
import os
import struct
import sys

import gmpy2
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "inner_conv")]
from outer_patch import CONE, from_cone, mp                                      # noqa: E402

BITS = 200


def wave(co, th, even):
    """sum re cos(k th) - im sin(k th) over odd k (co = re, im, re, im ...), or over even k (co = mean, re, im ...), and its derivative; co may
    hold one column for each th"""
    f, d = (co[0], 0 * co[0]) if even else (mp(0), mp(0))
    q = co[1:] if even else co
    for i in range(len(q) // 2):
        k = 2 * i + (2 if even else 1)
        c, s = gmpy2.cos(k * th), gmpy2.sin(k * th)
        f, d = f + q[2 * i] * c - q[2 * i + 1] * s, d - k * (q[2 * i] * s + q[2 * i + 1] * c)
    return f, d


def big(h, l):
    return np.vectorize(lambda a, b: mp(float(a)) + mp(float(b)), otypes=[object])(h, l)


def from_log(path):
    """w, D, harmonics of ln h, and Y(theta), Z(theta) at the light cone"""
    from log_colloc import Log, load
    t, x = load(path, lambda *a, **k: Log(*a, dense=False, **k))
    y, z, l, w = t.unpack(x)
    at, y, z = (big(v.h, v.l) for v in (t.at1, y, z))
    y, z = y @ at.ravel(), z @ at.ravel()
    return mp(str(t.D)), big(w.h, w.l).ravel()[0], big(l.h, l.l).ravel(), lambda th, h: (wave(y, th, False)[0], wave(z, th, False)[0])


def from_series(path, D):
    from log_colloc import cone
    with open(path) as f:
        M, J, a = f.readline().split()[:3]
        q = np.array([mp(v) for v in f.read().split()], dtype=object)
    M, J, a, D, K = int(M), int(J), mp(a), mp(D), (int(M) + 1) // 2
    b = q[1:].reshape(J + 1, 2, 2 * K) * 2
    w, n, e = q[0], D - 2, 1 / (D - 2)
    e1, G = e / (1 - e), 2 * M + 8                                                # lines of theta on [0, pi)
    th = np.array([gmpy2.const_pi() * g / G for g in range(G)], dtype=object)
    cs = np.array([[f((2 * i + 1) * t) for i in range(K) for f in (gmpy2.cos, lambda v: -gmpy2.sin(v))] for t in th], dtype=object)
    Y, Z = b[:, 0] @ cs.T, b[:, 1] @ cs.T                                         # [power of v, line]
    conv = lambda A, B, k, lo=0: (A[lo:k + 1] * B[k - lo::-1][:k + 1 - lo]).sum(0) if k >= lo else 0 * A[0]
    zero = lambda: np.full((J + 1, G), mp(0), dtype=object)
    uZZ, E, X, uE, c = (zero() for _ in range(5))
    c[0], run, cum = mp(1), mp(0), mp(0)
    for k in range(J + 1):                                                        # the recursion of conv_v.py on each line
        uZZ[k], run = a * run, run + conv(Z, Z, k)
        q2 = (conv(Y, Y, k) + e * uZZ[k]) / 2
        uE[k] = a * cum
        rhs = q2 + e1 * conv(uE, X, k, 1) + (2 * e1 * (k - 1) * E[k - 1] if k else 0)
        E[k] = rhs / (1 + 2 * e1 * (1 + k))
        X[k], cum = q2 - E[k], cum + E[k]
        if k < J:
            c[k + 1] = (a * conv(c, E, k) / 2 + 2 * k * c[k] - ((k - 1) * c[k - 1] if k > 1 else 0)) / (k + 1)

    def at(F, v):
        r, d = F[J], 0 * F[J]
        for k in range(J - 1, -1, -1):
            d, r = d * v + r, r * v + F[k]
        return r, d
    fl = np.vectorize(float)
    uu = np.geomspace(1e-3, 40, 400)
    vv = uu / (uu + float(a))
    P = np.polynomial.polynomial.polyval(vv, fl(c))
    good = (P > 0).all(0)
    lh = cone(G, float(w), float(n), np.log(P[:, :np.argmin(good) if not good.all() else len(uu)]), uu[:np.argmin(good) if not good.all() else len(uu)])
    k = 2 * np.fft.fftfreq(G, 1 / G)
    k[G // 2] = 0
    Dm = np.real(np.fft.ifft(1j * k[:, None] * np.fft.fft(np.eye(G), axis=0), axis=0))
    ex = np.array([[gmpy2.cos(2 * i * t) for i in range(G // 2)] + [gmpy2.sin(2 * i * t) for i in range(G // 2)] for t in th], dtype=object)
    x = np.array([gmpy2.sqrt(n * gmpy2.exp(mp(float(v)))) for v in lh], dtype=object)
    for it in range(12):                                                          # w x' = x - c(x, theta) by Newton, harmonics below G
        co = ex.T @ x * 2 / G
        co[0], co[G // 2] = co[0] / 2, mp(0)
        dx = ex[:, G // 2:] @ (co[:G // 2] * np.array([-2 * i for i in range(G // 2)], dtype=object)) + ex[:, :G // 2] @ (co[G // 2:] * np.array([2 * i for i in range(G // 2)], dtype=object))
        u = x * x / n
        cv, cd = at(c, u / (u + a))
        res = w * dx - x + cv
        slope = cd * a / (u + a) ** 2 * 2 * x / n
        step = np.linalg.solve(float(w) * Dm + np.diag(fl(slope) - 1), -fl(res))
        x = x + np.array([mp(float(v)) for v in step], dtype=object)
        if abs(step).max() < 1e-24:
            break
    left = abs(fl(res)).max()
    if left > 1e-10:
        raise SystemExit(f"{path}: the light cone is not found, {left:.1e} left")
    lnh = np.array([gmpy2.log(v * v / n) for v in x], dtype=object)
    co = ex.T @ lnh * 2 / G
    l = np.array([co[0] / 2] + [s for i in range(1, G // 2) for s in (co[i], -co[G // 2 + i])], dtype=object)

    def field(t, h):
        v, s = h / (h + a), np.array([f((2 * i + 1) * t) for i in range(K) for f in (gmpy2.cos, lambda q: -gmpy2.sin(q))], dtype=object)
        return at(b[:, 0] @ s, v)[0], at(b[:, 1] @ s, v)[0]
    return D, w, l, field


def from_rts(path, points, mutate=None):
    with open(path) as f:
        L = f.read().split("\n")
    D, M, nodes = sum(mp(v) for v in L[1].split()[1:]), int(L[2].split()[1]), len(L[3].split()) - 1
    q = [sum((mp(struct.unpack(">d", bytes.fromhex(v))[0]) for v in r.split()), mp(0)) for r in L[6:] if r.strip()]
    o, mu, pi = (3 + 7 * nodes) * M, q[-1], gmpy2.const_pi()
    assert len(q) == o + 4 * M + 1, path
    w2, w4 = np.array(q[o + M:o + 2 * M], dtype=object), np.array(q[o + 3 * M:o + 4 * M], dtype=object)
    trig = lambda t, k: (gmpy2.cos(k * t), gmpy2.sin(k * t))
    H = M // 2
    grid = [2 * pi * j / M for j in range(M)]
    a = [[2 * sum((w2[j] * trig(grid[j], k)[i] for j in range(M)), mp(0)) / M for i in (0, 1)] for k in range(H)]
    b = [[2 * sum((w4[j] * trig(grid[j], k + mp("0.5"))[i] for j in range(M)), mp(0)) / M for i in (0, 1)] for k in range(H)]
    mean = mu - a[0][0] / 2
    Delta, m = 4 * pi * mean, []
    for i in range(points):
        want = mean * 2 * pi * i / points
        t = 2 * pi * i / points
        for _ in range(60):
            cs = [trig(t, k) for k in range(1, H)]
            s = mean * t - sum((a[k][0] * cs[k - 1][1] + a[k][1] * (1 - cs[k - 1][0])) / k for k in range(1, H))
            rate = mean - sum(a[k][0] * cs[k - 1][0] + a[k][1] * cs[k - 1][1] for k in range(1, H))
            dt = (s - want) / rate
            t -= dt
            if abs(dt) < mp(2) ** (-BITS + 30):
                break
        cs = [trig(t, k + mp("0.5")) for k in range(H)]
        v = sum(b[k][0] * cs[k][0] + b[k][1] * cs[k][1] for k in range(H)) / (gmpy2.sqrt(mp(2)) * (rate if mutate != "cone" else mean))
        m.append(v * (mp("1.001") if mutate == "norm" else 1))
    return D, Delta, np.array(m, dtype=object)


def field(path, points, mutate=None):
    """D, Delta and m at the points of half a period"""
    if path.endswith(".rts"):
        return from_rts(path, points, mutate)
    D, w, l, F = from_log(path) if path.endswith(".npz") else from_series(path, os.path.basename(path).split("_D")[1].split("_")[0])
    n, pi, m = D - 2, gmpy2.const_pi(), []
    zero = gmpy2.log(n) / 2 + wave(l, mp(0), True)[0] / 2
    for k in range(points):
        th = mp(0) + pi * k / points
        for _ in range(60):                                                       # theta/w - ln x = its value at theta = 0 plus k steps
            f, d = wave(l, th, True)
            if mutate == "cone":
                d = f = 0 * f
            dt = (th / w - gmpy2.log(n) / 2 - f / 2 + (zero if mutate != "cone" else gmpy2.log(n) / 2) - pi * k / points / w) / (1 / w - d / 2)
            th -= dt
            if abs(dt) < mp(2) ** (-BITS + 30):
                break
        h = gmpy2.exp(wave(l, th, True)[0])
        y, z = F(th, h)
        m.append(h * z / (2 * gmpy2.sqrt(n)) * (mp("1.001") if mutate == "norm" else 1) - gmpy2.sqrt(h) * y / 2)
    return D, 2 * pi / w, np.array(m, dtype=object)


def harmonics(m):
    f = np.array([float(v) for v in m])
    return abs(np.fft.fft(np.r_[f, -f]))[1:len(f):2] / len(f)


def name(D):
    return f"{D:.6f}".rstrip("0").rstrip(".")


def main(a):
    gmpy2.get_context().precision = BITS
    mutate = next((v[9:] for v in a if v.startswith("--mutate=")), None)
    a = [v for v in a if not v.startswith("--")]
    if a[0] == "check":
        bad = 0
        for job in a[1:]:
            sol, path = job.split(":", 1)
            rows = {(r["solution"], r["D"], r["M"]) for r in csv.DictReader(open(CONE))}
            D, Delta, m = field(path, 128, mutate)
            M = max((int(q[2]) for q in rows if q[:2] == (sol, name(D))), default=None)
            if M is None:
                print(f"FAIL solution {sol} D {name(D)}: no row to compare with")
                bad += 1
                continue
            _, _, D2, m2, _ = from_cone(f"{name(D)}:{M}:{sol}")
            p, q = harmonics(m), harmonics(m2)
            k = min(len(p), len(q)) // 2
            off = abs(p[:k] - q[:k]).max() / q.max()
            ok = off < 1e-5 and abs(Delta / D2 - 1) < 1e-5
            bad += not ok
            print(f"{'ok  ' if ok else 'FAIL'} solution {sol} D {name(D)}: Delta {float(Delta):.10f}, {float(Delta - D2):+.1e} from the grid state; the first {k} odd harmonics of m differ by at most {off:.1e} of the largest, {q.max():.6f}")
        print("CHECK FAIL" if bad else "CHECK PASS")
        return bad > 0
    if a[0] != "add":
        raise SystemExit(__doc__)
    new = {}
    for job in a[1:]:
        sol, points, path = job.split(":", 2)
        D, Delta, m = field(path, int(points))
        h = harmonics(m)
        new[sol, name(D), points] = [[sol, name(D), points, f"{Delta:.32f}", str(k), f"{v:.32f}"] for k, v in enumerate(m)]
        print(f"solution {sol} D {name(D)} Delta {float(Delta):.12f} points {points}, the last harmonics of m are {h[-3:].max() / h.max():.0e} of the largest", flush=True)
    old = [r for r in list(csv.reader(open(CONE)))[1:] if tuple(r[:3]) not in new]
    with open(CONE, "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["solution", "D", "M", "Delta", "k", "m"])
        out.writerows(sorted(old + [r for v in new.values() for r in v], key=lambda r: (int(r[0]), float(r[1]), int(r[2]), int(r[4]))))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
