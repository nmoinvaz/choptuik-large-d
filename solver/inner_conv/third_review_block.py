#!/usr/bin/env python3
"""third_review_block.py: columns of I - A DF at the block of the third solution, with my own DF, my own exact product and my own
rounding bound (proof/A_all_third_review.md, step 7).  It imports third_review.py (my ball-arithmetic columns of DG), numpy and
python-flint, and nothing of nk_second.py or third_361_run.py.  It needs no 80-bit long double.

  third_review_block.py CENTRE.json --blk=J,M,N --akeep=DIR [--kappa=5,6,16] [--cols=60] [--seed=1] [--reps=i,j,...]
                        [--block=DIR/block.npz] [--prec=128] [--rows=1024] [--out=R.json] [--both] [--mutate=NAME]
      DIR holds A.npy and, when `inverse` made it, Al.npy (n x n float64, C order; read by memory map, --rows rows at a time).
      It takes --cols complex columns (the representative x(j, +m) of each pair, m >= 0): the first Y column, the first c column with
      nu = 0 and p > 0, the last Y and c representatives and the omega column, then random ones (--seed); --reps gives indices
      into the representatives (Y, then c, then omega) instead.  For each column it forms DF e_+ at the center in ball arithmetic,
      weights it, takes its real form, forms A DF in exact arithmetic (sliced products below), R = I - A DF, the complex l1 norm N of
      R e_+, and my bound E of what the float arithmetic here adds.  With --block (the program's block.npz, keys colR, err) it needs
      |N - colR| <= err + E and N + E <= colR + err for every column.  Exit 0 when every column does, 1 otherwise.
      Time at n 21115 and 60 columns: about 21 matrix products per 1024 rows; memory about 2.5 GB.
  --scale=S reads A.npy and Al.npy times S, rounded entry by entry as numpy does: `third_361_run.py verify --mutate=inverse` keeps the
            block.npz of 2.1 A, so with --scale=2.1 that file can be compared.
  --most=B  needs N + E <= B for every column (B: the certificate's bound of the block).
  --both    forms DF e_- too and checks DF e_- = S DF e_+ on every Y column (S x(j, mu) = conj x(j, -mu)): the real columns use it.
  --mutate  order: Y's a and b coordinates swapped in the read of A;  A: A times 1.1;  weight: kappa_block 4 for the written 5;
            drop: the c rows' entry of DF's first Y column left out.  Each must exit 1.

The product A u (u a real column of DF, as three float64 parts) has no rounding in its big terms.  A_h = X0 + X1 + X2 + Xr with X_s on the
grid of its row's largest entry, beta = (52 - ceil(log2(n + 1))) // 2 bits (18 at n 21115); u1 = Z0 + Z1 + Z2 + Zr likewise by
columns.  X_s Z_t are integer multiples of g_i g'_j below 2^(2 beta + ceil(log2 n)) <= 2^52 units, so every partial sum of a float64
matrix product is exact, in any order, with FMA.  What is rounded: Xr u1, X_s Zr, A_h (u2 + u3), A_l u1; each by at most
gamma(n + 8) times the product of absolute values (gamma(k) = k 2^-53 / (1 - k 2^-53)), kept in an array; the sum of the exact products and
those terms is kept as (hi, lo) by two_sum, whose errors e add into lo with 16 2^-53 sum|e| more.  DF's parts (u - u1 - u2 - u3, the
balls' radii, u2 + u3 in one double) go in by |A| row sums times the largest of them.  R = e - hi - lo adds 4 2^-53 (|R| + |lo|); the
norm is bounded in relative 1e-9 more.  E = (sum over the real rows of the errors of the a and b columns) (1 + 1e-9)

ORDER OF THE REAL COORDINATES (the rows and columns of A.npy).  The complex unknowns of the block are Y(j, mu) for j <= J, odd |mu| <= M;
c(p, nu) for p <= J, even |nu| <= N; omega.  Representatives are those with mu >= 0, listed by j and then mu.
  Y: (j, mu), mu = 1, 3, ..., M, j-major: index r = 0 .. nY - 1.  Real index of the a coordinate: r; of the b coordinate: nY + r.  x(j, +-mu) = a +- i b.
  c: (p, nu), nu = 0, 2, ..., N, p-major: index q = 0 .. nc - 1.  a: 2 nY + q.  b, for those with nu > 0 only, in their order:
     2 nY + nc + (the number of representatives before it with nu > 0).  x(p, 0) = a.
  omega: n - 1.   n = 2 nY + nc + #(nu > 0) + 1.
  A.npy is the inverse of the weighted real matrix: row i of DF times d_i, column k divided by d_k, d = 1 on Y, kappa_block on c, 1 on omega.
  The complex column of R e_+ is (R f_a - i R f_b) / 2, f_a = e_+ + e_-, f_b = i (e_+ - e_-); pair row (a, b): x_+ = [(w^a_a + w^b_b) + i (w^a_b - w^b_a)] / 2,
  x_- = [(w^a_a - w^b_b) - i (w^a_b + w^b_a)] / 2.  This order is tested at (20, 21, 20) against the program's own inverse and block.npz."""
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import third_review as tr

U = 2.0 ** -53


def gam(n): return n * U / (1 - n * U)


def geometry(blk, swap_y=False):
    """representatives and the real index of each coordinate, in the order of the docstring"""
    JB, MB, NB = blk
    yreps = [(j, m) for j in range(JB + 1) for m in range(1, MB + 1, 2)]
    creps = [(p, nu) for p in range(JB + 1) for nu in range(0, NB + 1, 2)]
    ny, nc = len(yreps), len(creps)
    ia = {("Y", r): i for i, r in enumerate(yreps)}; ib = {("Y", r): ny + i for i, r in enumerate(yreps)}
    if swap_y: ia, ib = ib, ia
    off = 2 * ny; k = 0
    for q, (p, nu) in enumerate(creps):
        ia[("c", (p, nu))] = off + q
        if nu > 0: ib[("c", (p, nu))] = off + nc + k; k += 1
    return yreps, creps, ia, ib, off + nc + k + 1


def slices(M, axis, beta, count):
    """M = P_0 + ... + P_(count-1) + rest exactly; P_s is a multiple of a power of two set by the largest entry of the row (axis 1) or column (axis 0)"""
    parts = []; r = M.copy()
    for _ in range(count):
        mu = np.max(np.abs(r), axis=axis, keepdims=True); e = np.frexp(mu)[1]
        sig = np.where(mu > 0, np.ldexp(1.0, e + 53 - beta), 0.0)
        P = (r + sig) - sig; parts.append(P); r = r - P
    return parts, r


def two_sum(a, b):
    s = a + b; bb = s - a
    return s, (a - (s - bb)) + (b - bb)


def product(Ah, Al, u, delta, n, rows):
    """A u for the memory-mapped pair, u (3, n, m) three float parts.  hi, lo, err with |A u - (hi + lo)| <= err entrywise"""
    m = u.shape[2]; lg = math.ceil(math.log2(n + 1)); beta = (52 - lg) // 2
    assert 2 * beta + lg <= 52
    u1 = u[0]; u23 = u[1] + u[2]
    Z, Zr = slices(u1, 0, beta, 3)
    Hi, Lo, Err = np.zeros((n, m)), np.zeros((n, m)), np.zeros((n, m)); g = gam(n + 8)
    absu1, absu23, absZr = np.abs(u1), np.abs(u23), np.abs(Zr)
    for i0 in range(0, n, rows):
        sl = slice(i0, min(n, i0 + rows)); Xh = np.array(Ah[sl]); X, Xr = slices(Xh, 1, beta, 3)
        hi = np.zeros((Xh.shape[0], m)); lo = np.zeros_like(hi); sabs = np.zeros_like(hi)
        for s in range(3):
            for t in range(3):
                hi, e = two_sum(hi, X[s] @ Z[t]); lo += e; sabs += np.abs(e)
        T = [Xr @ u1] + [X[s] @ Zr for s in range(3)] + [Xh @ u23]
        err = (np.abs(Xr) @ absu1 + sum(np.abs(X[s]) @ absZr for s in range(3)) + np.abs(Xh) @ absu23) * g
        rowabs = np.abs(Xh).sum(1)
        if Al is not None:
            Xl = np.array(Al[sl]); T.append(Xl @ u1); err += (np.abs(Xl) @ absu1) * g; rowabs = rowabs + np.abs(Xl).sum(1)
        for P in T: hi, e = two_sum(hi, P); lo += e; sabs += np.abs(e)
        err += 16 * U * sabs + rowabs[:, None] * delta[None, :] * (1 + 1e-9) + 64 * U * U * np.abs(hi)
        hi, lo = two_sum(hi, lo); Hi[sl], Lo[sl], Err[sl] = hi, lo, err
        print(f"    product rows {i0}..{sl.stop} of {n}", flush=True)
    return Hi, Lo, Err


def split_float(x, parts=3):
    from flint import arb
    out = []; r = x
    for _ in range(parts):
        h = float(r.mid()); out.append(h); r = r - arb(h)
    return out


def df_column(cn, blk, kind, j0, m0, mutate=None):
    """DF e at the unit vector (kind, j0, m0), block rows only, in complex coordinates: {(kind, j, mu): acb}.  DF = I - DG; the omega row has
    the gauge entry 1 on Y(0, +-1)"""
    from flint import acb
    JB, MB, NB = blk
    if kind == "w":
        om = tr.omega_column(cn, JB); z = {}
        for r, (poly, o) in om.items():
            for k, x in enumerate(poly.coeffs()):
                mu = k - o
                if abs(mu) <= MB and mu % 2 != 0: z[("Y", r, mu)] = -x
        return z
    dY, dc = tr.column(cn, kind, j0, m0, rmax=JB); z = {}
    for r, (poly, o) in dY.items():
        for k, x in enumerate(poly.coeffs()):
            mu = k - o
            if r <= JB and abs(mu) <= MB and mu % 2 != 0: z[("Y", r, mu)] = -x
    for r, (poly, o) in dc.items():
        for k, x in enumerate(poly.coeffs()):
            nu = k - o
            if r <= JB and abs(nu) <= NB and nu % 2 == 0: z[("c", r, nu)] = -x
    if mutate == "drop":
        for key in [k for k in z if k[0] == "c"]: del z[key]
    key = (kind, j0, m0); z[key] = z.get(key, acb(0)) + 1
    if kind == "Y" and j0 == 0 and abs(m0) == 1: z[("w", 0, 0)] = acb(1)
    return z


class Scaled:
    """a matrix file times a number, read by rows"""
    def __init__(s, A, by): s.A, s.by, s.shape, s.dtype = A, by, A.shape, A.dtype
    def __getitem__(s, k): return s.A[k] * s.by


def run(args):
    from flint import acb, arb, ctx
    t0 = time.time(); centre, blk, kappa, prec, mutate = args["centre"], args["blk"], args["kappa"], args["prec"], args["mutate"]
    JB, MB, NB = blk; kin = 4.0 if mutate == "weight" else kappa[0]
    yreps, creps, ia, ib, n = geometry(blk, mutate == "order")
    nm = os.path.join(args["akeep"], "A.npy"); Ah = np.load(nm, mmap_mode="r")
    Al = np.load(os.path.join(args["akeep"], "Al.npy"), mmap_mode="r") if os.path.exists(os.path.join(args["akeep"], "Al.npy")) else None
    if args["scale"] != 1: Ah, Al = Scaled(Ah, args["scale"]), Scaled(Al, args["scale"]) if Al is not None else None
    assert Ah.shape == (n, n) and Ah.dtype == np.float64, f"A.npy is {Ah.shape}, the block (J, M, N) = {blk} has n = {n}"
    cn = tr.Cen(centre, prec); cn.products()
    print(f"center and products {time.time() - t0:.0f} s; n {n}, {len(yreps)} Y and {len(creps)} c representatives, A_l {'read' if Al is not None else 'absent'}", flush=True)
    reps = [("Y", r) for r in yreps] + [("c", r) for r in creps] + [("w", (0, 0))]; ny = len(yreps)
    if args["reps"]: pick = sorted(set(args["reps"]))
    else:
        rng = np.random.default_rng(args["seed"])
        zero_c = next(i for i, (k, r) in enumerate(reps) if k == "c" and r[1] == 0 and r[0] > 0)
        fixed = [0, zero_c, ny - 1, len(reps) - 2, len(reps) - 1]
        pick = sorted(set(fixed + [int(x) for x in rng.choice(len(reps) - 1, max(0, args["cols"] - len(fixed)), replace=False)]))
    wt = lambda kind: kin if kind == "c" else 1.0
    cols = []
    for q in pick:
        kind, (j0, m0) = reps[q]
        if kind == "w": cols.append((q, "a", n - 1))
        elif kind == "Y": cols += [(q, "a", ia[("Y", (j0, m0))]), (q, "b", ib[("Y", (j0, m0))])]
        else:
            cols.append((q, "a", ia[("c", (j0, m0))]))
            if m0 > 0: cols.append((q, "b", ib[("c", (j0, m0))]))
    m = len(cols); u = np.zeros((3, n, m)); delta = np.zeros(m); zs = {}; ctx.prec = prec
    for q in pick:
        kind, (j0, m0) = reps[q]; t1 = time.time(); zs[q] = df_column(cn, blk, kind, j0, m0, mutate if q == pick[0] else None)
        if args["both"] and kind == "Y":
            z2 = df_column(cn, blk, kind, j0, -m0); worst = 0.0
            for (kk, r, mu), x in zs[q].items():
                other = z2.get((kk, r, -mu) if kk != "w" else (kk, r, mu), acb(0)).conjugate()
                worst = max(worst, float(abs(x - other).upper()))
            for (kk, r, mu), x in z2.items():
                if (kk, r, -mu if kk != "w" else mu) not in zs[q]: worst = max(worst, float(abs(x).upper()))
            print(f"    DF e_- = S DF e_+: largest difference {worst:.3e} {'ok' if worst < 2.0 ** -90 else 'FAIL'}", flush=True)
            if worst >= 2.0 ** -90: return 1
        print(f"  DF column of rep {q} {kind} ({j0},{m0}): {len(zs[q])} entries ({time.time() - t1:.0f} s)", flush=True)
    for ci, (q, which, ridx) in enumerate(cols):
        kind, (j0, m0) = reps[q]; z = zs[q]; single = kind == "w" or (kind == "c" and m0 == 0)
        keys = {(kk, r, abs(mu)) for (kk, r, mu) in z if kk != "w"}; ent = {}
        for kk, r, mu in keys:
            zp, zm = z.get((kk, r, mu), acb(0)), z.get((kk, r, -mu), acb(0))
            y = zp if single else (zp + zm.conjugate() if which == "a" else acb(0, 1) * (zp - zm.conjugate()))
            if mu > 0: ent[ia[(kk, (r, mu))]] = (y.real, wt(kk)); ent[ib[(kk, (r, mu))]] = (y.imag, wt(kk))
            else: ent[ia[(kk, (r, 0))]] = (y.real, wt(kk))
        if ("w", 0, 0) in z:
            zw = z[("w", 0, 0)]; ent[n - 1] = ((zw if single else (zw + zw.conjugate() if which == "a" else acb(0, 1) * (zw - zw.conjugate()))).real, 1.0)
        for idx, (x, wi) in ent.items():
            val = x * (arb(wi) / arb(wt(reps[q][0])))
            assert float(val.rad()) < 2.0 ** -90, "a ball of DF is too wide"
            p3 = split_float(val); u[0, idx, ci], u[1, idx, ci], u[2, idx, ci] = p3
            delta[ci] = max(delta[ci], float(val.rad()) + 2.0 ** -150 * abs(p3[0]) + 2.0 ** -104 * abs(p3[0]))
    print(f"DF columns formed {time.time() - t0:.0f} s", flush=True)
    Hi, Lo, Err = product(Ah, Al, u, delta, n, args["rows"])
    if mutate == "A": Hi *= 1.1; Lo *= 1.1
    ya = np.array([ia[("Y", r)] for r in yreps]); yb = np.array([ib[("Y", r)] for r in yreps])
    cp = [r for r in creps if r[1] > 0]; c0 = [r for r in creps if r[1] == 0]
    ca = np.array([ia[("c", r)] for r in cp]); cb = np.array([ib[("c", r)] for r in cp]); c0a = np.array([ia[("c", r)] for r in c0])
    PA, PB = np.concatenate([ya, ca]), np.concatenate([yb, cb])
    bz = np.load(args["block"]) if args["block"] else None
    results = []; bad = 0
    for q in pick:
        kind, (j0, m0) = reps[q]; w, e = {}, {}
        for ci, (q2, which, ridx) in enumerate(cols):
            if q2 != q: continue
            r = -Hi[:, ci]; r[ridx] += 1; r = r - Lo[:, ci]
            w[which] = r; e[which] = Err[:, ci] + 4 * U * np.abs(r) + 4 * U * np.abs(Lo[:, ci])
        if kind == "w":
            tot = abs(w["a"][n - 1]) + 2 * np.hypot(w["a"][PA], w["a"][PB]).sum() + np.abs(w["a"][c0a]).sum(); E = 2 * float(e["a"].sum())
        elif kind == "c" and m0 == 0:
            tot = 2 * np.hypot(w["a"][PA], w["a"][PB]).sum() + np.abs(w["a"][c0a]).sum() + abs(w["a"][n - 1]); E = 2 * float(e["a"].sum())
        else:
            wa, wb = w["a"], w["b"]
            xp = ((wa[PA] + wb[PB]) + 1j * (wa[PB] - wb[PA])) / 2; xm = ((wa[PA] - wb[PB]) - 1j * (wa[PB] + wb[PA])) / 2
            x0 = (wa[c0a] - 1j * wb[c0a]) / 2; xw = (wa[n - 1] - 1j * wb[n - 1]) / 2
            tot = np.abs(xp).sum() + np.abs(xm).sum() + np.abs(x0).sum() + abs(xw); E = float((e["a"] + e["b"]).sum())
        tot *= 1 + 1e-9; E = E * (1 + 1e-9) + 1e-12 * tot
        line = dict(rep=int(q), kind=kind, j=j0, m=m0, norm=float(tot), E=float(E))
        if bz is not None:
            colR, perr = float(bz["colR"][q]), float(bz["err"][q]); line.update(colR=colR, err=perr)
            ok = abs(tot - colR) <= perr + E and tot + E <= colR + perr; bad += not ok; line["ok"] = bool(ok)
        if args["most"] is not None: under = tot + E <= args["most"]; bad += not under; line["under"] = bool(under)
        results.append(line)
        print("  " + "  ".join(f"{k} {v:.6e}" if isinstance(v, float) else f"{k} {v}" for k, v in line.items()), flush=True)
    if args["out"]: json.dump(results, open(args["out"], "w"), indent=1)
    print(f"third_review_block: {len(results)} columns, {bad} outside the program's bound; largest E {max(r['E'] for r in results):.3e}  ({time.time() - t0:.0f} s)")
    return 1 if bad else 0


def main():
    a = [x for x in sys.argv[1:] if not x.startswith("--")]; kw = dict(x[2:].split("=", 1) if "=" in x else (x[2:], "1") for x in sys.argv[1:] if x.startswith("--"))
    if not a or "blk" not in kw or "akeep" not in kw: raise SystemExit(__doc__)
    args = dict(centre=a[0], blk=tuple(int(x) for x in kw["blk"].split(",")), kappa=tuple(float(x) for x in kw.get("kappa", "5,6,16").split(",")),
                akeep=kw["akeep"], cols=int(kw.get("cols", 60)), seed=int(kw.get("seed", 1)), reps=[int(x) for x in kw["reps"].split(",")] if "reps" in kw else None,
                block=kw.get("block"), prec=int(kw.get("prec", 128)), rows=int(kw.get("rows", 1024)), out=kw.get("out"), both="both" in kw, mutate=kw.get("mutate"),
                scale=float(kw.get("scale", 1)), most=float(kw["most"]) if "most" in kw else None)
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
