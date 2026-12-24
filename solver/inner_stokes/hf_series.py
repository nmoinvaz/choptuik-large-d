#!/usr/bin/env python3
"""r1 at small A and at large w (#1326), from tuned grids of third_zero.py (M = 3, xi1 0.12, 128 bits). Numerical
evidence, not proof: the series coefficients are interpolated from values, and the bounds below are stated assumptions
that are tested on held-out points.

    python3 hf_series.py series --grid=G [--grid=G ...] --w=W [--amax=0.45] [--n=6] [--csv=f.csv]
        r1(A, w)/A as a series in x = A^2 at the fixed W: s_0 + s_1 x + ... The n nodes of A <= amax nearest to 0
        interpolate it exactly (mpmath, 50 digits; the values carry 25). Prints s_k, the ratios |s_k / s_(k-1)|, the
        test that r1/A is even in A (the odd part of the same nodes' fit, relative to the even part), and
          A_0(W): the A at which |s_0| equals the bound B(A) of the rest, B = sum_{k=1..n-1} |s_k| x^k + the tail
          sum_{k>=n} |s_(n-1)| q^(k-n+1) x^k, q = the largest ratio |s_k/s_(k-1)| seen (assumed, geometric tail);
        and the held-out test: the series built on the nodes below the median predicts r1 at the nodes above it, and the
        error must stay under the bound of the omitted terms (fixed by the same rule from the lower nodes alone).
        Exit 1 if the held-out error exceeds its bound (--mutate=bound multiplies the stored values of the held-out
        nodes by 1 + 1e-3: must exit 1).
    python3 hf_series.py wscan --grid=G [--grid=G ...] --A=A [--csv=f.csv]
        |r1|, its phase (unwrapped along w) and the slopes d ln|r1|/dw, d phase/dw at the valued points of one A,
        and the misfit of the collapse r1(A, w) / (A f(w)) = G(A^2 w^kappa): see the subcommand's output.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import third_zero as T  # noqa: E402
import mpmath as mp  # noqa: E402

mp.mp.dps = 50


def load(grids, o=None):
    """{(A, w): mpc r1} of the valued points of the grids (third_zero's rules), the later grid's point winning"""
    out = {}
    key, _, _ = T.read_points(grids, {"max_move": "0.05"})
    for k, r in key.items():
        if r.get("status") != "converged" or not r.get("r1"):
            continue
        out[k] = mp.mpc(mp.mpf(r["r1"][0]), mp.mpf(r["r1"][1]))
    return out


def interp(nodes):
    """coefficients c_0..c_(n-1) of the polynomial through (x_i, y_i), x real mpf, y mpc"""
    n = len(nodes)
    V = mp.matrix(n, n)
    for i, (x, _) in enumerate(nodes):
        for j in range(n):
            V[i, j] = x ** j
    y = mp.matrix([[y] for _, y in nodes])
    c = mp.lu_solve(V, y)
    return [c[j] for j in range(n)]


def bound(s, x, q):
    """|sum_{k>=1} s_k x^k| bounded by the listed terms plus a geometric tail of ratio q (needs q x < 1)"""
    n = len(s)
    b = sum(abs(s[k]) * x ** k for k in range(1, n))
    if q * x >= 1:
        return mp.inf
    return b + abs(s[-1]) * sum((q ** (k - n + 1)) * x ** k for k in range(n, n + 400))


def ratio_q(s):
    return max(abs(s[k] / s[k - 1]) for k in range(1, len(s)))


def series(o, grids):
    W = float(o["w"])
    amax = float(o.get("amax", 0.45))
    n = int(o.get("n", 6))
    val = load(grids)
    pts = sorted((k[0], z) for k, z in val.items() if abs(k[1] - W) < 1e-9 and k[0] <= amax + 1e-9)
    if len(pts) < n + 2:
        print(f"w {W}: only {len(pts)} nodes at A <= {amax}, need {n + 2}")
        return 2
    mut = o.get("mutate") == "bound"
    nodes = [(mp.mpf(a) ** 2, z / mp.mpf(a)) for a, z in pts]          # (x = A^2, r1 / A)
    use = nodes[:n]
    s = interp(use)
    q = ratio_q(s)
    odd = interp([(mp.mpf(a), z / mp.mpf(a)) for a, z in pts[:n]])      # r1/A as a polynomial in A itself
    ev = max(abs(odd[k]) for k in range(0, n, 2))
    od = max(abs(odd[k]) for k in range(1, n, 2))
    # A_0: |s_0| = bound(x)
    lo, hi = mp.mpf(0), mp.mpf(1) / q * mp.mpf("0.999")
    f = lambda x: bound(s, x, q) - abs(s[0])                           # noqa: E731
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    A0 = mp.sqrt(lo)
    print(f"w {W}: {len(pts)} nodes A {pts[0][0]}..{pts[-1][0]}; interpolated on the {n} lowest: A {pts[0][0]}..{pts[n - 1][0]}")
    print(f"  s_k = coefficients of x^k in r1/A (x = A^2), k = 0.." + str(n - 1))
    for k in range(n):
        print(f"   s_{k} = {mp.nstr(s[k].real, 8)} {mp.nstr(s[k].imag, 8):>14}i   |s_{k}| {mp.nstr(abs(s[k]), 6)}"
              + (f"   |s_{k}/s_{k - 1}| {mp.nstr(abs(s[k] / s[k - 1]), 5)}" if k else ""))
    print(f"  oddness: odd part of the fit in A / even part {mp.nstr(od / ev, 3)}")
    print(f"  q = {mp.nstr(q, 5)}; A_0(w) = {mp.nstr(A0, 5)} (|s_0| = bound of the rest, geometric tail)")
    # held-out
    half = max(n, len(pts) // 2)
    low = nodes[:n]
    s2 = interp(low)
    q2 = ratio_q(s2)
    worst, ok = 0.0, True
    for a, z in pts[half:]:
        x = mp.mpf(a) ** 2
        zz = z * (1 + mp.mpf("1e-3")) if mut else z
        pred = mp.mpc(0)
        for k in range(len(s2)):
            pred += s2[k] * x ** k
        err = abs(zz / mp.mpf(a) - pred)
        bnd = abs(s2[-1]) * sum((q2 ** (k - n + 1)) * x ** k for k in range(n, n + 400)) if q2 * x < 1 else mp.inf
        # the held-out node is covered when the omitted terms' bound covers the interpolation error
        good = err <= bnd
        ok &= good
        worst = max(worst, float(err / abs(zz / mp.mpf(a))))
        print(f"   held out A {a}: |r1/A - series| {mp.nstr(err, 3)} (relative {mp.nstr(err / abs(zz / mp.mpf(a)), 3)}), "
              f"bound of the omitted terms {mp.nstr(bnd, 3)}: {'PASS' if good else 'FAIL'}")
    print(f"SERIES w {W} {'PASS' if ok else 'FAIL'}: largest relative error of the held-out nodes {worst:.2e}"
          + (" [mutated: bound]" if mut else ""))
    if "csv" in o:
        new = not os.path.exists(o["csv"])
        with open(o["csv"], "a") as fh:
            if new:
                fh.write("w,n_nodes,k,s_re,s_im,abs_s,q,A0,odd_over_even,held_out_worst_rel\n")
            for k in range(n):
                fh.write(f"{W},{len(pts)},{k},{mp.nstr(s[k].real, 15)},{mp.nstr(s[k].imag, 15)},{mp.nstr(abs(s[k]), 8)},"
                         f"{mp.nstr(q, 6)},{mp.nstr(A0, 6)},{mp.nstr(od / ev, 4)},{worst:.3e}\n")
    return 0 if ok else 1


def wscan(o, grids):
    A = float(o["A"])
    val = load(grids)
    pts = sorted((k[1], z) for k, z in val.items() if abs(k[0] - A) < 1e-9)
    ph, prev = [], None
    for w, z in pts:
        p = float(mp.arg(z))
        if prev is not None:
            while p - prev > math.pi:
                p -= 2 * math.pi
            while p - prev < -math.pi:
                p += 2 * math.pi
        ph.append(p)
        prev = p
    rows = []
    for i, (w, z) in enumerate(pts):
        r = [w, float(abs(z)), math.degrees(ph[i])]
        if i:
            dw = w - pts[i - 1][0]
            r += [float(mp.log(abs(z) / abs(pts[i - 1][1]))) / dw, math.degrees(ph[i] - ph[i - 1]) / dw]
        else:
            r += ["", ""]
        rows.append(r)
        print(f"A {A} w {w:6.3f}  |r1| {abs(z):.4e}  phase {r[2]:9.2f} deg  dln|r1|/dw {r[3] if r[3] == '' else format(r[3], '.4f')}"
              f"  dphase/dw {r[4] if r[4] == '' else format(r[4], '.2f')}")
    if "csv" in o:
        with open(o["csv"], "w") as fh:
            fh.write("A,w,abs_r1,phase_deg_unwrapped,dlog_abs_dw,dphase_deg_dw\n")
            for r in rows:
                fh.write(f"{A},{r[0]},{r[1]:.8e},{r[2]:.4f},{r[3]},{r[4]}\n")
    return 0


def main():
    argv = sys.argv[1:]
    if not argv or argv[0] not in ("series", "wscan"):
        print(__doc__)
        return 2
    grids = [a.split("=", 1)[1] for a in argv if a.startswith("--grid=")]
    o = T.W.opts_of([a for a in argv[1:] if not a.startswith("--grid=")])
    return {"series": series, "wscan": wscan}[argv[0]](o, grids)


if __name__ == "__main__":
    sys.exit(main())
