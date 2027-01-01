#!/usr/bin/env python3
"""Which equations a saved quad-double state solves (matter/SIGMA_DSS.md section 11, "Quad double").

    qd_floor.py KERNEL SOLVER=STATE.npz [SOLVER=STATE.npz ...] [--csv F] [--mutate]

For each state: max |F| of the residual on the sigmams build on PYTHONPATH, and of the centre series' block (the series
at the first node minus the node-0 state) formed here in mpmath at 100 digits as model.rs `centre_series` forms it, with
exact constants and with the D matrix alone in double-double. KERNEL is that build's multidouble version and SOLVER the one
of the build that solved the state; the rows go to data/qd_floor.csv under the two.

Check: with the D matrix, 2 pi, k^2 and the 2x2 solve's constants in double-double, the series here matches the build's
block to 1e-39. --mutate leaves the D matrix exact in the check and must exit 1."""
import argparse
import csv
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import smdriver as sd  # noqa: E402

DPS = 100
TOL = "1e-39"
COLUMNS = ["kernel", "state", "F", "F_centre_exact", "F_centre_D_dd", "check_diff"]


def dd(x):
    """the double-double nearest x"""
    h = float(x)
    return mp.mpf(h) + mp.mpf(float(x - h))


def dmat(M, rounded):
    if rounded:
        hi, lo = sd.dmat_odd(M)
        return [[mp.mpf(float(hi[i, j])) + mp.mpf(float(lo[i, j])) for j in range(M)] for i in range(M)]
    term = lambda d: (-1) ** d * mp.cot(d * mp.pi / (2 * M)) / 2
    return [[mp.fsum(sign * term(i - jj) for jj, sign in ((j, 1), (j + M, -1)) if jj != i) for j in range(M)]
            for i in range(M)]


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def scale(a, s):
    return [x * s for x in a]


def largest(a):
    return max(abs(x) for x in a)


def centre_block(z, meta, d_dd, rest_dd):
    """The centre series at nodes[0] minus the node-0 state, 5 M values (p, m, a, c, psi)."""
    M, KC = int(meta["M"]), int(meta["kc"])
    n = mp.mpf(float(meta.get("D", 4.0))) - 2
    rnd = dd if rest_dd else (lambda x: x)
    D = dmat(M, d_dd)
    zero = [mp.mpf(0)] * M

    def cs(x, y, k, lo=0, hi=None, w=lambda j: 1):
        out = zero
        for j in range(lo, (k if hi is None else hi) + 1):
            wj = w(j)
            out = [o + wj * a * b for o, a, b in zip(out, x[j], y[k - j])]
        return out

    omega = rnd(2 * mp.pi) / z[-1]
    k2 = mp.mpf(0) if meta["eta"] in ("inf", None) else rnd(n / mp.mpf(meta["eta"]))
    sig, x = mp.mpf(2) ** -10, mp.mpf(meta["nodes"][0]) * 2**10
    n1, nh = n - 1, n / 2
    q1, c0 = z[:M], z[M : 2 * M]
    pp, mm, aa, cc, qq, sn, co, a2, q2, ss, g2, sg, hs = ([zero] * (KC + 1) for _ in range(13))
    one = [mp.mpf(1)] * M
    aa[0], cc[0], co[0], a2[0] = one, c0, one, one
    pp[1] = scale(q1, sig)
    mm[1] = qq[1] = sn[1] = sg[1] = hs[1] = pp[1]
    invc = [1 / c for c in c0]
    for k in range(1, KC + 1):
        if k >= 2:
            co[k] = scale(cs(qq, sn, k, 1, k - 1, lambda j: j), -k2 / k)
            sn[k] = scale(cs(qq, co, k, 1, k - 1, lambda j: j), mp.mpf(1) / k)
        q2[k] = add(cs(pp, pp, k), cs(mm, mm, k))
        ss[k] = cs(sn, sn, k)
        a2[k] = cs(aa, aa, k)
        s, t3 = cs(aa, q2, k), cs(aa, a2, k)
        g2[k] = cs(a2, ss, k)
        u = cs(aa, g2, k)
        aa[k] = [(a / 2 + b * n - c * n1 / 2) / (k + n1) for a, b, c in zip(s, u, t3)]
        a2[k] = cs(aa, aa, k)
        cc[k] = [(a * n1 - b * 2 * n) / k for a, b in zip(cs(cc, a2, k), cs(cc, g2, k))]
        if k == 1:
            continue
        dtau = lambda h: [omega * mp.fdot(row, h) for row in D]
        dp, dm = scale(dtau(pp[k - 1]), sig), scale(dtau(mm[k - 1]), sig)
        s1p = cs(cc, pp, k, 1, k - 1, lambda i: k - i)
        s1m = cs(cc, mm, k, 1, k - 1, lambda i: k - i)
        xpx = sub(scale(pp[k - 1], (k - 1) * sig), s1p)
        xmx = add(scale(mm[k - 1], (k - 1) * sig), s1m)
        xcxp, xcxm = cs(cc, pp, k, 1, k, lambda j: j), cs(cc, mm, k, 1, k, lambda j: j)
        cp, cm = cs(cc, pp, k), cs(cc, mm, k)
        cpm = add(cp, cm)
        sg[k] = cs(sn, co, k)
        hs[k] = cs(a2, sg, k)
        ch = scale(cs(cc, hs, k), n)
        r3 = [a + b - c + d - e * nh + g for a, b, c, d, e, g in zip(dp, xpx, xcxp, cp, cpm, ch)]
        r4 = [a + b + c - d + e * nh - g for a, b, c, d, e, g in zip(dm, xmx, xcxm, cm, cpm, ch)]
        al = rnd(nh - rnd(nh / k))
        mu11, mu22 = rnd((1 - k) - al), rnd((k - 1) + al)
        idel = rnd(1 / rnd(rnd(mu11 * mu22) + rnd(al * al)))
        pp[k] = [(b * -al - a * mu22) * i * idel for a, b, i in zip(r3, r4, invc)]
        mm[k] = [(a * al - b * mu11) * i * idel for a, b, i in zip(r3, r4, invc)]
        qq[k] = scale(add(pp[k], mm[k]), mp.mpf(1) / (2 * k))
        sn[k] = add(sn[k], qq[k])
        sg[k] = cs(sn, co, k)
        hs[k] = cs(a2, sg, k)
    out = []
    for f, series in enumerate((pp, mm, aa, cc, qq)):
        value = zero
        for k in range(KC, -1, -1):
            value = add(scale(value, x), series[k])
        out += sub(value, z[(2 + f) * M : (3 + f) * M])
    return out


def measure(kernel, name, path, mutate):
    parts, meta = sd.load(path)
    solver = sd.solver_of(meta, threads=1)
    F = solver.residual(parts)
    exact = lambda a, i: mp.fsum(mp.mpf(float(p[i])) for p in a)
    z = [exact(parts, i) for i in range(len(parts[0]))]
    full = [exact(F, i) for i in range(len(F[0]))]
    build = full[: 5 * int(meta["M"])]
    diff = largest(sub(centre_block(z, meta, not mutate, True), build))
    values = [largest(full), largest(centre_block(z, meta, False, False)), largest(centre_block(z, meta, True, False)),
              diff]
    return dict(zip(COLUMNS, [kernel, name] + [f"{float(v):.3e}" for v in values])), diff < mp.mpf(TOL)


def write(path, rows):
    old = list(csv.DictReader(open(path))) if os.path.exists(path) else []
    merged = {(r["kernel"], r["state"]): r for r in old + rows}
    version = lambda key: [[int(v) for v in x.split(".")] for x in key]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(merged[key] for key in sorted(merged, key=version))


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("kernel")
    p.add_argument("states", nargs="+", metavar="SOLVER=STATE.npz")
    p.add_argument("--csv", default=os.path.join(HERE, "data", "qd_floor.csv"))
    p.add_argument("--mutate", action="store_true")
    a = p.parse_args()
    mp.mp.dps = DPS
    rows, ok = [], True
    print(" ".join(COLUMNS))
    for spec in a.states:
        name, path = spec.split("=", 1)
        row, good = measure(a.kernel, name, path, a.mutate)
        print(" ".join(row[c] for c in COLUMNS), flush=True)
        rows.append(row)
        ok &= good
    if not ok:
        print(f"FAIL: the series here and the build's centre block differ by more than {TOL}")
        return 1
    if not a.mutate:
        write(a.csv, rows)
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
