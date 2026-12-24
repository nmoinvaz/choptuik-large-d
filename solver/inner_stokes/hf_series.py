#!/usr/bin/env python3
"""r1 at small A and at large w (#1326), from tuned grids of third_zero.py (M = 3, xi1 0.12, 128 bits). Numerical
evidence, not proof: the series coefficients are interpolated from values, and the bounds below are stated assumptions
that are tested on held-out points.

    python3 hf_series.py series --grid=G [--grid=G ...] --w=W [--amax=0.5] [--n=6] [--hold=0.25] [--csv=f.csv]
        r1(A, w)/A as a series in x = A^2 at the fixed W: s_0 + s_1 x + ... The n lowest nodes of A <= amax, leaving out
        the --hold values, interpolate it exactly (mpmath, 50 digits; the values carry 25). Prints s_k, the ratios
        |s_k / s_(k-1)|, how far s_0 and s_1 move with a seventh node, and
          A_0(W): the A at which |s_0| equals the bound B(A) of the rest, B = sum_{k=1..n-1} |s_k| x^k + the tail
          sum_{k>=n} |s_(n-1)| q^(k-n+1) x^k, q = the largest ratio |s_k/s_(k-1)| seen (assumed, geometric tail);
        and the held-out test: the series predicts r1 at the held values (A = 0.25, a point of the counted grids' A
        column) and at the nodes above its last node, and the error must stay under the bound of the omitted terms.
        (a node where q A^2 >= 1 has no finite bound and is not counted). Exit 1 if the held-out error exceeds its
        bound. --mutate=bound multiplies the stored values of the held-out nodes by 1 + 1e-3: must exit 1.
    python3 hf_series.py wscan --grid=G [--grid=G ...] --A=A [--csv=data/hf_wscan_A.csv]
        |r1|, its phase (unwrapped along w, valid where the w step is 0.1 or less) and the slopes d ln|r1|/dw,
        d phase/dw at the valued points of one A.
    python3 hf_series.py collapse --grid=G [--grid=G ...] [--ref=0.25] [--w0=2.5 --w1=3.6] [--amax=1.65] [--deg=6]
                                  [--kind=exp] [--csv=data/hf_collapse.csv]
        whether R(A, w) = (r1/A)(A, w) / (r1/A)(ref, w) is a function of x = A^2 w^kappa alone: for each kappa the rms
        residual of a degree-deg polynomial fit of ln|R| and of the phase of R against ln x (mpmath, 50 digits).
        --kind=exp takes x = A^2 exp(lambda w) and scans lambda = -2..1.
    python3 hf_series.py band [--csv=data/hf_series.csv]
        the forecast of section 4: the band of A where the ladder's scaled A^2 / x_c, x_c = |s_0/s_1|, would put zeros.
    The tables of notes/HIGH_FREQUENCY.md, from the g_grid.jsonl of raw I1326-highfreq-sprite: data/hf_series.csv (series
    --amax=1.6 --csv, one call per w), data/hf_wscan_A0.25.csv, data/hf_wscan_A1.0.csv and data/hf_wscan_A1.05.csv (wscan
    --A=0.25, 1.0, 1.05) with a --grid for each of its folders chainA, chainB, chainU, series, seed3, gap7, gap8, gap9;
    data/hf_collapse.csv (collapse --kind=exp) with gap7 alone.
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
    amax = float(o.get("amax", 0.5))
    n = int(o.get("n", 6))
    hold = [float(x) for x in str(o.get("hold", "0.25")).split(",") if x]
    val = load(grids)
    pts = sorted((k[0], z) for k, z in val.items() if abs(k[1] - W) < 1e-9 and k[0] <= amax + 1e-9)
    fit = [(a, z) for a, z in pts if min([abs(a - h) for h in hold] + [1]) > 1e-9][:n]
    if len(fit) < n or len(pts) < n + 2:
        print(f"w {W}: only {len(pts)} nodes at A <= {amax}, need {n + 2}")
        return 2
    mut = o.get("mutate") == "bound"
    nodes = lambda ps: [(mp.mpf(a) ** 2, z / mp.mpf(a)) for a, z in ps]       # (x = A^2, r1 / A)  # noqa: E731
    s = interp(nodes(fit))
    q = ratio_q(s)
    # stability of s_0, s_1 against one more node
    s7 = interp(nodes([(a, z) for a, z in pts if min([abs(a - h) for h in hold] + [1]) > 1e-9][:n + 1]))
    stab = max(abs(s7[k] - s[k]) / abs(s[k]) for k in (0, 1))
    lo, hi = mp.mpf(0), mp.mpf(1) / q * mp.mpf("0.999")
    f = lambda x: bound(s, x, q) - abs(s[0])                                   # noqa: E731
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    A0 = mp.sqrt(lo)
    print(f"w {W}: {len(pts)} nodes A {pts[0][0]}..{pts[-1][0]}; the series is interpolated on the {n} lowest without "
          f"A = {hold}: A {fit[0][0]}..{fit[-1][0]}")
    print(f"  s_k = coefficients of x^k in r1/A (x = A^2), k = 0..{n - 1}")
    for k in range(n):
        print(f"   s_{k} = {mp.nstr(s[k].real, 8)} {mp.nstr(s[k].imag, 8):>14}i   |s_{k}| {mp.nstr(abs(s[k]), 6)}"
              + (f"   |s_{k}/s_{k - 1}| {mp.nstr(abs(s[k] / s[k - 1]), 5)}" if k else ""))
    print(f"  s_0, s_1 move by {mp.nstr(stab, 3)} (relative) when a seventh node is added")
    print(f"  q = {mp.nstr(q, 5)} (the largest |s_k/s_(k-1)|, the tail's assumed ratio); A_0(w) = {mp.nstr(A0, 5)} "
          f"(|s_0| = the bound of the rest)")
    held = [(a, z) for a, z in pts if a in [p[0] for p in pts] and (min([abs(a - h) for h in hold] + [1]) <= 1e-9 or a > fit[-1][0])]
    worst, ok = 0.0, True
    for a, z in held:
        x = mp.mpf(a) ** 2
        zz = z * (1 + mp.mpf("1e-3")) if mut else z
        pred = sum((s[k] * x ** k for k in range(n)), mp.mpc(0))
        err = abs(zz / mp.mpf(a) - pred)
        bnd = abs(s[-1]) * sum((q ** (k - n + 1)) * x ** k for k in range(n, n + 400)) if q * x < 1 else mp.inf
        good = err <= bnd
        void = bnd == mp.inf                                # q x >= 1: the bound says nothing, the node is not counted
        ok &= good or void
        if not void:
            worst = max(worst, float(err / abs(zz / mp.mpf(a))))
        print(f"   held out A {a}: |r1/A - series| {mp.nstr(err, 3)} (relative {mp.nstr(err / abs(zz / mp.mpf(a)), 3)}), "
              f"bound of the omitted terms {mp.nstr(bnd, 3)}: {'void (q A^2 >= 1)' if void else 'PASS' if good else 'FAIL'}")
    # the statement itself, on the values: |r1/A - s_0| / |s_0| at each node (below 1 while the leading term dominates)
    rat = [(a, abs(z / mp.mpf(a) - s[0]) / abs(s[0])) for a, z in pts]
    first = next((a for a, r in rat if r >= 1), None)
    nearA0 = min(rat, key=lambda t: abs(t[0] - float(A0)))
    print(f"  observed |r1/A - s_0| / |s_0|: {mp.nstr(nearA0[1], 3)} at A {nearA0[0]} (nearest node to A_0); "
          f"first node at 1 or more: {first}")
    print(f"SERIES w {W} {'PASS' if ok else 'FAIL'}: largest relative error of the held-out nodes {worst:.2e}"
          + (" [mutated: bound]" if mut else ""))
    if "csv" in o:
        new = not os.path.exists(o["csv"])
        with open(o["csv"], "a") as fh:
            if new:
                fh.write("w,n_nodes,k,s_re,s_im,abs_s,q,A0,s01_stability,held_out_worst_rel\n")
            for k in range(n):
                fh.write(f"{W},{len(pts)},{k},{mp.nstr(s[k].real, 15)},{mp.nstr(s[k].imag, 15)},{mp.nstr(abs(s[k]), 8)},"
                         f"{mp.nstr(q, 6)},{mp.nstr(A0, 6)},{mp.nstr(stab, 4)},{worst:.3e}\n")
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
        r = [w, float(abs(z)), math.degrees(ph[i]), math.degrees(float(mp.arg(z))) % 360]
        if i:
            dw = w - pts[i - 1][0]
            r += [float(mp.log(abs(z) / abs(pts[i - 1][1]))) / dw, math.degrees(ph[i] - ph[i - 1]) / dw]
        else:
            r += ["", ""]
        rows.append(r)
        print(f"A {A} w {w:6.3f}  |r1| {float(abs(z)):.4e}  phase {r[3]:7.2f} deg (mod 360), unwrapped {r[2]:9.2f}  "
              f"dln|r1|/dw {r[4] if r[4] == '' else format(r[4], '.4f')}  dphase/dw {r[5] if r[5] == '' else format(r[5], '.2f')}")
    if "csv" in o:
        with open(o["csv"], "w") as fh:
            fh.write("A,w,abs_r1,phase_deg_unwrapped,phase_deg_mod360,dlog_abs_dw,dphase_deg_dw\n")
            for r in rows:
                fh.write(f"{A},{r[0]},{r[1]:.8e},{r[2]:.4f},{r[3]:.4f},{r[4]},{r[5]}\n")
    return 0


def lsq(xs, ys, deg):
    """least-squares polynomial of degree deg through (xs, ys), Chebyshev basis on [min, max], mpmath normal equations at
    50 digits; returns the rms residual"""
    lo, hi = min(xs), max(xs)
    t = [(2 * x - lo - hi) / (hi - lo) for x in xs]
    rows = []
    for ti in t:
        r = [mp.mpf(1), ti]
        for _ in range(deg - 1):
            r.append(2 * ti * r[-1] - r[-2])
        rows.append(r[:deg + 1])
    M = mp.matrix(rows)
    c = mp.lu_solve(M.T * M, M.T * mp.matrix(ys))
    res = M * c - mp.matrix(ys)
    return mp.sqrt(sum(r * r for r in res) / len(ys))


def collapse(o, grids):
    """is R(A, w) = (r1(A, w)/A) / (r1(A_ref, w)/A_ref) a function of x = A^2 w^kappa alone? For each kappa the
    points (ln x, ln|R|) and (ln x, phase R) are fitted by a polynomial of degree --deg (6) and the rms residuals
    printed, over the points with w in [--w0, --w1] and A in [A_ref, --amax]."""
    ref = float(o.get("ref", 0.25))
    w0, w1 = float(o.get("w0", 2.5)), float(o.get("w1", 3.6))
    amax = float(o.get("amax", 1.65))
    deg = int(o.get("deg", 6))
    val = load(grids)
    R = {}
    for (A, w), z in val.items():
        if w0 <= w <= w1 and ref - 1e-9 <= A <= amax and (ref, w) in val:
            R[(A, w)] = (z / mp.mpf(A)) / (val[(ref, w)] / mp.mpf(ref))
    pts = sorted(R)
    # phase of R unwrapped along A at each w
    ph = {}
    for w in sorted({k[1] for k in pts}):
        prev = 0.0
        for k in [k for k in pts if k[1] == w]:
            p = float(mp.arg(R[k]))
            while p - prev > math.pi:
                p -= 2 * math.pi
            while p - prev < -math.pi:
                p += 2 * math.pi
            ph[k] = p
            prev = p
    print(f"{len(pts)} points, w {w0}..{w1}, A {ref}..{amax} (R = 1 at A = {ref})")
    best = None
    out = []
    expo = o.get("kind") == "exp"            # x = A^2 exp(lambda w) instead of A^2 w^kappa; the scanned number is lambda
    for kappa in ([x / 10 for x in range(-20, 11)] if expo else [x / 4 for x in range(-16, 17)]):
        pk = [k for k in pts if k[0] > ref + 1e-9]
        xs = [mp.log(mp.mpf(k[0]) ** 2) + mp.mpf(kappa) * mp.mpf(k[1]) if expo else
              mp.log(mp.mpf(k[0]) ** 2 * mp.mpf(k[1]) ** mp.mpf(kappa)) for k in pk]
        e1 = lsq(xs, [mp.log(abs(R[k])) for k in pk], deg)
        e2 = lsq(xs, [ph[k] for k in pk], deg)
        tot = float(mp.sqrt(e1 ** 2 + e2 ** 2))
        out.append((kappa, float(e1), float(e2), tot))
        if best is None or tot < best[1]:
            best = (kappa, tot)
    for kappa, e1, e2, tot in out:
        mark = "  <- least" if kappa == best[0] else ""
        print(f"  kappa {kappa:5.2f}: rms ln|R| {e1:.3e}  rms phase {e2:.3e} rad  total {tot:.3e}{mark}")
    if "csv" in o:
        with open(o["csv"], "w") as fh:
            fh.write("kappa,rms_ln_abs_R,rms_phase_rad,total\n")
            for r in out:
                fh.write(f"{r[0]},{r[1]:.6e},{r[2]:.6e},{r[3]:.6e}\n")
    return 0


LADDER = ((2.7265, 1.0156), (3.7706, 1.1286), (4.3242, 1.1263), (5.0036, 1.4037))     # solutions 1-4 at M = 3


def band(o, grids):
    """where a forecast puts the next zeros: x_c(w) = |s_0/s_1| from data/hf_series.csv (the A^2 at which the first
    correction equals the leading term), ln x_c interpolated linearly in w; the four known zeros sit at A^2 / x_c = q_i;
    the band of A at w is sqrt(q x_c(w)) for q from the smallest to the largest q_i. A forecast from four points, not a
    result."""
    import csv
    s = {}
    with open(o.get("csv", "data/hf_series.csv")) as fh:
        for r in csv.DictReader(fh):
            s.setdefault(float(r["w"]), {})[int(r["k"])] = complex(float(r["s_re"]), float(r["s_im"]))
    xc = {w: abs(d[0] / d[1]) for w, d in sorted(s.items())}
    ws = sorted(xc)

    def lx(w):
        for a, b in zip(ws, ws[1:]):
            if a <= w <= b:
                return math.log(xc[a]) + (math.log(xc[b]) - math.log(xc[a])) * (w - a) / (b - a)
        raise SystemExit(f"w {w} outside {ws[0]}..{ws[-1]}")
    q = [A * A / math.exp(lx(w)) for A, w in LADDER]
    print("x_c(w) = |s_0/s_1|: " + ", ".join(f"{w} {v:.3f}" for w, v in xc.items()))
    print("A^2 / x_c at the ladder's zeros: " + ", ".join(f"{x:.1f}" for x in q))
    for w in (2.55, 3.05, 3.55, 4.0):
        x = math.exp(lx(w))
        print(f"w {w}: x_c {x:.2f}, band A {math.sqrt(min(q) * x):.2f} to {math.sqrt(max(q) * x):.2f}")
    return 0


def main():
    argv = sys.argv[1:]
    if not argv or argv[0] not in ("series", "wscan", "collapse", "band"):
        print(__doc__)
        return 2
    grids = [a.split("=", 1)[1] for a in argv if a.startswith("--grid=")]
    o = T.W.opts_of([a for a in argv[1:] if not a.startswith("--grid=")])
    return {"series": series, "wscan": wscan, "collapse": collapse, "band": band}[argv[0]](o, grids)


if __name__ == "__main__":
    sys.exit(main())
