"""The table of S of cone_matrix.py with the chains and the products in double-double (multidouble's dd_matmul, fast), so that the
first-order rounding margin of S's sums falls from the float64 one (1.4 times S at 280 groups) to the size of the float64 sums of |K|
alone. The group matrices U_c, A, J and the weights of the norm are float64 arrays taken as exact; what runs in double-double is
P(c, 0), P(G, b), P(c, b), the product A J P(G, b), P(c, 0) A J P(G, b) - P(c, b) and the scaling by the weights. The sums of |K|
are float64 sums of the leading parts (`margin` keeps its 2500 u term for them).

    python3 cone_matrix_dd.py chain --gdir DIR --cdir DIR --G 280
        F = P(c, 0) and B = P(G, b) as hi parts (F.npy, B.npy) and lo parts (Flo.npy, Blo.npy)
    python3 cone_matrix_dd.py sweep --orbit ... --float ... --gdir DIR --cdir DIR --k1 400 --procs 12 --out DIR [--bs 140,141]
        one file per column b, restartable; the time of each column is printed
    python3 cone_matrix_dd.py ssum  --orbit ... --float ... --gdir DIR --cdir DIR --k1 400 --out DIR
        S and its margin (S.json), and the difference to the float64 sweep's S when `--against DIR` is given
    python3 cone_matrix_dd.py stest
        the entries of K(c, b) of a small random case against exact rational arithmetic (`--mutate=dropsub` and `f64`, the
        products rounded to float64 after each step, must exit 1)

Every dd_matmul is the fast one unless `--mode default` is given (chain, sweep). multidouble's documentation gives its error "to about" (min(m, 64) / 8 + 13 + m^3 2^-71 / 3) 2^-106
of sum |a||b|, and that constant is false as a bound (normalized pairs of length 64 err by 30.9 2^-106). `G_DD` = 128 2^-106 is an
constant above the proved 88 2^-106 of the fast mode (theorem fastDot_53 of multidouble's branch proof/fast-dot: proved, in a branch not
released yet; it needs |lo| <= 2^-53 |hi| in every pair, which `normcheck` checks). `G_DEFAULT` = 2^-106 + 2^-143 is the proved bound of
the default mode, |computed - exact| <= 2^-106 |sum| + 2^-143 sum |x y| (multidouble 10.12.0, dd_matmul_bound, not released yet), taken with
|sum| <= sum |x y|, times the 1 + 2^-41 of the float64 |Ahi||Bhi| (inner size up to 2000); the sweep then runs in blocks of at most
127 columns of B, where the ordered sums and the Lean theorem exactRow_53 apply: `ssum` gives the margin that a sweep in that mode would have, next to the fast one. The margin is a first-order bound
with no directed rounding.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import multidouble as md
import cone_matrix as cm
from cone_dd import D, dd_mm

MUT = cm.MUT
G_DD = 128 * 2.0 ** -106
G_DEFAULT = (2.0 ** -106 + 2.0 ** -143) * (1 + 2.0 ** -41)
FAST = True
U_DD = 2.0 ** -100


def mm(a, b):
    """dd_matmul of two D arrays (fast unless --mode default)."""
    r = D(*dd_mm(a.h, a.l, b.h, b.l, FAST))
    return D(r.h) if MUT == "f64" else r


def column_dd(b, Us, Fd, Bd, A, idx, rs, J, km):
    """Yields (c, K, Q) for the column b: K = P(c, 0) A J P(G, b) - [1 <= b <= c] P(c, b) on the degrees in `idx`, weighted (D), and
    Q = P(c, b) (D) when it enters the sums (c >= b; P(c, 0) for b = 0)."""
    G, n = len(Us), Us[0].shape[0]
    ri = rs[idx]
    Wsc = D(rs[:, None]) / D(ri[None, :])
    col = D(1.0) / D(ri[None, :])
    Pb = Bd(b)
    if b:
        inner = D(Pb.h[np.ix_(idx, idx)], Pb.l[np.ix_(idx, idx)]) * D((J * rs)[idx][:, None]) * col
        comps = mm(D(A[:-1, :-1]), inner)
    else:
        comps = D(A[:-1, :-1])
    P = D(np.eye(n))
    for c in range(G):
        Fc = Fd[0](c)
        left = D(Fc.h[:, idx], Fc.l[:, idx]) * Wsc
        K = mm(left, comps)
        if b == 0:
            Q = Fc
        else:
            if c > b:
                P = mm(D(Us[c - 1]), P)
            Q = P if c >= b else None
            if Q is not None and MUT != "dropsub":
                K = K - D(Q.h[:, idx], Q.l[:, idx]) * Wsc
        yield c, K, Q


def sweep_b_dd(b, Us, Fd, Bd, Fh, Bh, A, idx, rs, J, km):
    """The counterpart of cone_matrix.sweep_b: the same outputs, from the double-double columns."""
    G, n = len(Us), Fh.shape[1]
    ri = rs[idx]
    w = km / ri
    if b:
        Pb = np.asarray(Bh[b])
        comps_h = A[:-1, :-1] @ ((J * rs)[idx, None] * Pb[np.ix_(idx, idx)] / ri[None, :])
        dB = rs[idx] * (np.abs(Pb[np.ix_(idx, idx)]) @ w)
    else:
        comps_h, dB = A[:-1, :-1], km.copy()
    cvec = np.abs(comps_h) @ km
    lam, lam2 = np.zeros(G), np.zeros(G)
    V, Y = np.zeros((G, n)), np.zeros((G, n))
    for c, K, Q in column_dd(b, Us, Fd, Bd, A, idx, rs, J, km):
        lam[c] = np.abs(K.h).sum(0) @ km
        lam2[c] = cm.row_min(K.h, km)
        if Q is not None:
            aq = np.abs(Q.h)
            V[c] = rs @ aq
            Y[c] = aq[:, idx] @ w
    return lam, V, Y, cvec, dB, lam2


def open_chains(cdir, mode="r"):
    mp = lambda nm: np.load(os.path.join(cdir, nm + ".npy"), mmap_mode=mode)
    Fh, Fl, Bh, Bl = mp("F"), mp("Flo"), mp("B"), mp("Blo")
    Fd = (lambda c: D(Fh[c], Fl[c]),)
    Bd = lambda b: D(Bh[b], Bl[b])
    return Fh, Fl, Bh, Bl, Fd, Bd


def cmd_chain(gdir, cdir, G):
    os.makedirs(cdir, exist_ok=True)
    t0 = time.time()
    Us, Es, info = cm.load_groups(gdir, G)
    n = Us[0].shape[0]
    arr = lambda nm: np.lib.format.open_memmap(os.path.join(cdir, nm + ".npy"), mode="w+", dtype=np.float64, shape=(G + 1, n, n))
    Fh, Fl, Bh, Bl = arr("F"), arr("Flo"), arr("B"), arr("Blo")
    P = D(np.eye(n))
    Fh[0], Fl[0] = P.h, P.l
    for c in range(G):
        P = mm(D(Us[c]), P)
        Fh[c + 1], Fl[c + 1] = P.h, P.l
    P = D(np.eye(n))
    Bh[G], Bl[G] = P.h, P.l
    for b in range(G - 1, -1, -1):
        P = mm(P, D(Us[b]))
        Bh[b], Bl[b] = P.h, P.l
    for x in (Fh, Fl, Bh, Bl):
        x.flush()
    print(f"dd chains of {G} groups, {n} coefficients: {time.time() - t0:.0f} s; largest |P(G,0)| {np.abs(Fh[G]).max():.6e}")


def cmd_normcheck(cdir, G):
    """Every pair (hi, lo) of the chains satisfies |lo| <= 2^-53 |hi|, the condition of the proved bound of the fast sum (and lo = 0 where
    hi = 0): the operands of every product in the sweep are those pairs. `--mutate=unnorm` multiplies the lo parts by 4 and must exit 1."""
    F, Fl, B, Bl = (np.load(os.path.join(cdir, f"{x}.npy"), mmap_mode="r") for x in ("F", "Flo", "B", "Blo"))
    worst, bad = 0.0, 0
    for h, l in ((F, Fl), (B, Bl)):
        for c in range(G + 1):
            hh, ll = np.abs(np.asarray(h[c])), np.abs(np.asarray(l[c]))
            if MUT == "unnorm":
                ll = ll * 4
            bad += int(((hh == 0) & (ll != 0)).sum())
            nz = hh > 0
            worst = max(worst, float((ll[nz] / hh[nz]).max()))
    print(f"largest |lo| / |hi| {worst / 2.0 ** -53:.4f} 2^-53; entries with hi = 0 and lo != 0: {bad}")
    if worst > 2.0 ** -53 or bad:
        cm.fail("the chains are not normalized pairs")
    print("PASS")


def _job(b):
    t0 = time.time()
    r = sweep_b_dd(b, *_SW)
    return b, r, time.time() - t0


def cmd_sweep(orbit, flt, gdir, cdir, G, nc, k1, procs, out, bs):
    import multiprocessing as mp
    global _SW
    os.makedirs(out, exist_ok=True)
    tg = cm.tangent_class()(orbit, flt, 0.22, nc)
    N = tg.b.N
    J, rs, km0 = cm.weights(N)
    Us, Es, info = cm.load_groups(gdir, G)
    Fh, Fl, Bh, Bl, Fd, Bd = open_chains(cdir)
    vc, psi = cm.end_vectors(tg, k1, N)
    idx, A, Mst = cm.bordered_inverse(np.asarray(Fh[G]), vc, psi, k1, N, rs, J)
    np.save(os.path.join(out, "A.npy"), A)
    km = np.r_[km0[:k1 + 1], km0[:k1 + 1]]
    _SW = (Us, Fd, Bd, Fh, Bh, A, idx, rs, J, km)
    todo = [b for b in (bs or range(G)) if not os.path.exists(os.path.join(out, f"s{b:03d}.npz"))]
    t0 = time.time()
    with mp.get_context("fork").Pool(procs) as pool:
        for b, (lam, V, Y, cvec, dB, lam2), dt in pool.imap_unordered(_job, todo):
            nm = os.path.join(out, f"s{b:03d}.npz")
            np.savez(nm + ".tmp.npz", lam=lam, V=V, Y=Y, cvec=cvec, dB=dB, lam2=lam2)
            os.replace(nm + ".tmp.npz", nm)
            print(f"b {b}: {dt:.0f} s, {time.time() - t0:.0f} s since the start", flush=True)


def cmd_ssum(orbit, flt, gdir, cdir, G, nc, k1, sdir, against, gns):
    tg = cm.tangent_class()(orbit, flt, 0.22, nc)
    N = tg.b.N
    J, rs, km0 = cm.weights(N)
    Us, Es, info = cm.load_groups(gdir, G)
    Fh, Fl, Bh, Bl, Fd, Bd = open_chains(cdir)
    idx = np.r_[np.arange(k1 + 1), N + np.arange(k1 + 1)]
    km = np.r_[km0[:k1 + 1], km0[:k1 + 1]]
    A = np.load(os.path.join(sdir, "A.npy"))
    tabs = []
    for b in range(G):
        z = np.load(os.path.join(sdir, f"s{b:03d}.npz"))
        tabs.append((z["lam"], z["V"], z["Y"], z["cvec"], z["dB"]))
    lam, mar = cm.margin(Us, Fh, Bh, A, idx, rs, J, km, tabs, G, g=G_DD, ug=U_DD)
    lam_d, mar_d = cm.margin(Us, Fh, Bh, A, idx, rs, J, km, tabs, G, g=G_DEFAULT, ug=U_DD)
    lam2 = sum(np.load(os.path.join(sdir, f"s{b:03d}.npz"))["lam2"] for b in range(G))
    if MUT == "halved":
        lam, mar, lam2 = lam / 2, mar / 2, lam2 / 2
    noise = {}
    for gn in gns:
        lam_n, mar_n = cm.margin(Us, Fh, Bh, A, idx, rs, J, km, tabs, G, g=G_DD, ug=U_DD, gn=gn)
        noise[f"{gn:.3g}"] = float((lam_n + mar_n).max())
    r = dict(S_float=float(lam.max()), margin_at_worst_c=float(mar[lam.argmax()]), S_plus_margin=float((lam + mar).max()),
             worst_c=int(lam.argmax()), smallest_over_c=float(lam.min()), groups=G, k1=k1, nc=nc, eta_S=cm.ETA_S,
             S_rows=float(lam2.max()), S_rows_plus_margin=float((lam2 + mar).max()), S_rows_plus_margin_default_mode=float((lam2 + mar_d).max()),
             worst_c_rows=int(lam2.argmax()), arithmetic="double-double chains and products",
             classes=dict(S_float="estimate: sums of the leading parts of K in float64", S_plus_margin="first-order rounding bound (no directed "
                          "rounding, second-order terms left out); the propagators' own error is not in it (that is Z1's)"))
    r["S_plus_margin_default_mode"] = float((lam_d + mar_d).max())
    r["g_fast_placeholder"], r["g_default"] = G_DD, G_DEFAULT
    r["S_plus_margin_with_noise_gn"] = noise
    if against:
        with open(os.path.join(against, "S.json")) as f:
            r0 = json.load(f)
        z0 = [np.load(os.path.join(against, f"s{b:03d}.npz"))["lam"] for b in range(G)]
        l0 = sum(z0)
        r["float64_S"] = r0["S_float"]
        r["relative_difference_S"] = abs(r["S_float"] - r0["S_float"]) / r0["S_float"]
        r["largest_relative_difference_over_c"] = float(np.abs(lam - l0).max() / l0.max())
        r["float64_margin_at_worst_c"] = r0["margin_at_worst_c"]
    print(json.dumps(r))
    with open(os.path.join(sdir, "S.json"), "w") as f:
        json.dump(r, f, indent=1)


def cmd_stest():
    """K(c, b) of the dd column against exact rational arithmetic at N = 12 coefficients per component and G = 5 groups: every entry
    within 1e-27 of the sum of the absolute values of the products that form it (a float64 product is off by 1e-16 of it)."""
    from flint import fmpq, fmpq_mat
    rng = np.random.default_rng(5)
    N, G, k1 = 12, 5, 8
    J, rs, km0 = cm.weights(N)
    n = 2 * N
    Us = [np.eye(n) + 0.6 * rng.standard_normal((n, n)) / np.sqrt(n) for _ in range(G)]
    idx = np.r_[np.arange(k1 + 1), N + np.arange(k1 + 1)]
    km = np.r_[km0[:k1 + 1], km0[:k1 + 1]]
    Fh, Bh = cm.chains(Us)
    vc, psi = rng.standard_normal(n), rng.standard_normal(n)
    idx, A, _ = cm.bordered_inverse(Fh[G], vc, psi, k1, N, rs, J)
    Fdl, Bdl = [D(np.eye(n))], [None] * (G + 1)
    for c in range(G):
        Fdl.append(mm(D(Us[c]), Fdl[-1]))
    Bdl[G] = D(np.eye(n))
    for b in range(G - 1, -1, -1):
        Bdl[b] = mm(Bdl[b + 1], D(Us[b]))
    q = lambda x: fmpq(*float(x).as_integer_ratio())
    Q_ = lambda M: fmpq_mat(M.shape[0], M.shape[1], [q(x) for x in np.asarray(M).ravel()])
    Ur = [Q_(u) for u in Us]
    ri = rs[idx]
    worst = 0.0
    for b in range(G):
        PGb = fmpq_mat(n, n, [fmpq(int(i == j)) for i in range(n) for j in range(n)])
        for g in range(b, G):
            PGb = Ur[g] * PGb
        sel = lambda M: fmpq_mat(len(idx), len(idx), [M[int(i), int(j)] for i in idx for j in idx])
        if b:
            inner = fmpq_mat(len(idx), len(idx), [PGb[int(i), int(j)] * q((J * rs)[i]) / q(ri[jj]) for i in idx for jj, j in enumerate(idx)])
            comps = Q_(A[:-1, :-1]) * inner
        else:
            comps = Q_(A[:-1, :-1])
        for c, K, Qd in column_dd(b, Us, (lambda c: Fdl[c],), lambda b: Bdl[b], A, idx, rs, J, km):
            Pc0 = fmpq_mat(n, n, [fmpq(int(i == j)) for i in range(n) for j in range(n)])
            for g in range(c):
                Pc0 = Ur[g] * Pc0
            left = fmpq_mat(n, len(idx), [Pc0[i, int(j)] * q(rs[i]) / q(ri[jj]) for i in range(n) for jj, j in enumerate(idx)])
            Kx = left * comps
            scale = np.zeros((n, len(idx)))
            lx = np.array([[abs(float(left[i, j])) for j in range(len(idx))] for i in range(n)])
            scale = lx @ np.abs(np.array([float(x) for x in comps.entries()]).reshape(len(idx), len(idx)))
            if 1 <= b <= c:
                Pcb = fmpq_mat(n, n, [fmpq(int(i == j)) for i in range(n) for j in range(n)])
                for g in range(b, c):
                    Pcb = Ur[g] * Pcb
                sub = fmpq_mat(n, len(idx), [Pcb[i, int(j)] * q(rs[i]) / q(ri[jj]) for i in range(n) for jj, j in enumerate(idx)])
                Kx = Kx - sub
                scale = scale + np.array([[abs(float(sub[i, j])) for j in range(len(idx))] for i in range(n)])
            Kxf = np.array([[float(Kx[i, j]) for j in range(len(idx))] for i in range(n)])
            Kxr = np.array([[float(Kx[i, j] - fmpq(*float(float(Kx[i, j])).as_integer_ratio())) for j in range(len(idx))] for i in range(n)])
            err = np.abs((K.h - Kxf) + (K.l - Kxr)) / np.maximum(scale, 1e-300)
            worst = max(worst, float(err.max()))
    print(f"largest entry error over the sum of the absolute values of its products: {worst:.2e}")
    if worst > 1e-27:
        cm.fail("the double-double column is off by more than 1e-27 of its products")
    print("PASS")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("--orbit")
    ap.add_argument("--float", dest="flt")
    ap.add_argument("--mutate")
    ap.add_argument("--G", type=int, default=280)
    ap.add_argument("--nc", type=int, default=550)
    ap.add_argument("--k1", type=int, default=400)
    ap.add_argument("--mode", choices=["fast", "default"], default="fast", help="chain, sweep: the mode of dd_matmul")
    ap.add_argument("--procs", type=int, default=12)
    ap.add_argument("--gdir")
    ap.add_argument("--cdir")
    ap.add_argument("--out")
    ap.add_argument("--against", help="ssum: the float64 sweep's folder")
    ap.add_argument("--gn", default="", help="ssum: relative entrywise errors of the group maps (the noise of B) to add, as g1,g2,...")
    ap.add_argument("--bs", help="sweep: the columns to make, as b1,b2,...")
    a = ap.parse_args()
    global FAST
    FAST = a.mode == "fast"
    if a.cmd == "chain":
        cmd_chain(a.gdir, a.cdir, a.G)
    elif a.cmd == "normcheck":
        cmd_normcheck(a.cdir, a.G)
    elif a.cmd == "sweep":
        cmd_sweep(a.orbit, a.flt, a.gdir, a.cdir, a.G, a.nc, a.k1, a.procs, a.out, [int(x) for x in a.bs.split(",")] if a.bs else None)
    elif a.cmd == "ssum":
        cmd_ssum(a.orbit, a.flt, a.gdir, a.cdir, a.G, a.nc, a.k1, a.out, a.against, [float(x) for x in a.gn.split(',') if x])
    elif a.cmd == "stest":
        cmd_stest()
    else:
        cm.fail("unknown command " + a.cmd)


if __name__ == "__main__":
    main()
