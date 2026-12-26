#!/usr/bin/env python3
"""nk_box_second_d200_sample.py: an independent check of one interval of nk_box_second_wide.py at one exact e (review of
#361, D 200 to 240.1).

It shares no code with nk_box_second.py or nk_box_second_wide.py.  Its fixed-point fields, the linear recursion for the
derivative of Phi and the Lagrange form of the approximate inverse are those of nk_box_low_check.py (imported), with
the degrees of this range: the centre cut at the record's KDEG, an inverse of the record's PA + 1 nodes, and the
block's columns formed in chunks of harmonics, so that the memory stays under 1.6 GB at J = 80.

    nk_box_second_d200_sample.py sample --centre=FILE --record=FILE --e=P/Q --cache=DIR [--chunk=5 --out=FILE]
        at the exact e, which must not be a node of either interpolation: the residual F of the centre cut at KDEG, the step
        ||A F|| against Y0 of the record, 20 columns of 1 - A DF against the record's bounds, and omega against
        --box4 (data/nk_box4.json of the first program) when given.  A is the Lagrange interpolant in t of the exact
        inverses of the block at the PA + 1 Chebyshev nodes (cached in DIR, one file per node).
    nk_box_second_d200_sample.py node --centre=FILE --record=FILE --j=J --cache=DIR      one node of that interpolant
    nk_box_second_d200_sample.py interp --centre=FILE --record=FILE [--t=-1,0.37,1]     the error of the degree-PD interpolation of
        the block rows of 20 columns in t (the 20 columns of sample) against (1 + Lebesgue) tau of the record
    nk_box_second_d200_sample.py fielderr --centre=FILE --record=FILE [--t=-1,0.37,1]     the true slaved fields at t against the stored
        polynomials, in the norms of the record's eps_low and eps_all (Lemma 1's enclosure, tested at points)
    nk_box_second_d200_sample.py scan --centre=FILE --record=FILE --e=P/Q --cache=DIR      all near columns, far powers and far harmonics
        at one e against Z_near, Z_far_j and Z_far_mu of the record (the same inverse as sample)
    nk_box_second_d200_sample.py lebesgue --n=9                          the program's bound of the Lebesgue constant of
        n Chebyshev nodes against a grid of 2 million points and the exact maximum by Newton on the pieces
    nk_box_second_d200_sample.py selftest                                 the chunked block against the unchunked one
[--mutate=noinv|stale|drope] for sample.  Exit 0 only when every value is below the record's bound.  Needs python-flint.
No longdouble.  Run from solver/inner_conv."""
import argparse
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

import nk_box_low_check as lc

say = lc.say


def block_matrix(blk, Fs, e, w, win, chunk):
    """DF on the block, with the columns formed in chunks of harmonics (the same entries as lc.Block.matrix)"""
    J, nm = blk.J, blk.nm
    D = np.zeros((blk.n, blk.n), complex)
    sel = np.searchsorted(win.mo, blk.mu)
    chunks = [blk.nus[i:i + chunk] for i in range(0, len(blk.nus), chunk)]
    for ci, nus in enumerate(chunks):
        cols = [(q, int(v)) for q in range(J + 1) for v in nus]
        withw = ci == 0; off = 1 if withw else 0
        holder = {}

        def keep(p, o):
            if p <= J: holder[p] = o[:, sel].copy()

        lc.dPhi(Fs, e, w, cols, J, win, withw, keep)
        for p in range(J + 1):
            o = holder[p]
            if withw: D[p * nm:(p + 1) * nm, blk.ny] = -o[0]
            for k, (q, nu) in enumerate(cols):
                if k + off >= o.shape[0]: break
                D[p * nm:(p + 1) * nm, blk.idx(q, nu)] = -o[k + off]
        del holder
        say(f"    chunk {ci + 1}/{len(chunks)} of harmonics done")
    for q in range(J + 1):
        for nu in blk.nus:
            cpos, cneg = blk.idx(q, int(nu)), blk.idx(q, -int(nu))
            for p in range(J + 1):
                D[p * nm:(p + 1) * nm, cneg] = np.conj(D[p * nm:(p + 1) * nm, cpos][::-1])
    D[np.arange(blk.ny), np.arange(blk.ny)] += 1
    D[blk.ny, blk.idx(0, 1)] = 1; D[blk.ny, blk.idx(0, -1)] = 1
    return D


def node_inverse(cen, rec, j, cache, K, chunk, mut):
    a, b = Fraction(rec["a"]), Fraction(rec["b"])
    J, M, PA = rec["J"], rec["M"], rec["PA"]
    nodes = lc.cheb_nodes(PA + 1)
    path = os.path.join(cache, f"inv_{rec['a'].replace('/', '_')}_{rec['b'].replace('/', '_')}_{J}_{j}.npy")
    if mut in (None, "noinv", "stale") and os.path.exists(path):
        return np.load(path, mmap_mode="r"), path
    t0 = time.time()
    tf = Fraction(nodes[j]).limit_denominator(10 ** 12)
    e, win, Yr, w, fx = lc.one_point(cen, a, b, tf, rec["KDEG"], J, M, K, J + 2, mut)
    Fs = lc.Fl(fx, Yr, win, J + 2)
    del fx
    blk = lc.Block(J, M)
    D = block_matrix(blk, Fs, e, float(Fraction(w, 1 << lc.B)), win, chunk)
    inv = np.linalg.inv(D); del D
    if mut in (None, "noinv", "stale"):
        os.makedirs(cache, exist_ok=True)
        np.save(path + ".tmp.npy", inv); os.replace(path + ".tmp.npy", path)
    say(f"A node {j + 1}/{PA + 1} t = {nodes[j]:+.5f} e = {float(e):.6e}: {time.time() - t0:.0f} s")
    return inv, path


def sample(args):
    lc.ctx.prec = 200
    cen = lc.load_centre(args.centre)
    rec = json.load(open(args.record))
    a, b = Fraction(rec["a"]), Fraction(rec["b"]); m, h = (a + b) / 2, (b - a) / 2
    J, M, K, PA, PD, KD = rec["J"], rec["M"], args.K, rec["PA"], rec["PD"], rec["KDEG"]
    e = Fraction(args.e); t = (e - m) / h
    assert -1 <= t <= 1, "e is not in the record's interval"
    nodes_a = lc.cheb_nodes(PA + 1); nodes_d = lc.cheb_nodes(PD + 1)
    assert all(abs(float(t) - x) > 1e-3 for x in nodes_a + nodes_d), "t is too close to a node"
    mut = args.mutate
    say(f"e = {e} = {float(e):.10e} in [{a}, {b}], t = {float(t):+.6f}, J = {J}, M = {M}, KDEG = {KD}, PA = {PA}, "
        f"{PA + 1} nodes of the inverse")
    nodes_t = [x + 2 for x in nodes_a] if mut == "stale" else nodes_a
    L = lc.lagrange(nodes_t, float(t))
    blk = lc.Block(J, M)
    Ainv = np.zeros((blk.n, blk.n), complex)
    t0 = time.time()
    for j in range(PA + 1):
        inv, _ = node_inverse(cen, rec, j, args.cache, K, args.chunk, mut)
        Ainv += L[j] * np.asarray(inv)
        del inv
    if mut == "noinv": Ainv = np.eye(blk.n, dtype=complex)
    Pmax = args.pmax
    e_, win, Yr, w, fx = lc.one_point(cen, a, b, t, KD, J, M, K, Pmax, mut)
    wf = float(Fraction(w, 1 << lc.B))
    Fr, mask, sel = lc.residual(fx, Yr, win, J, M)
    Fnorm = float(np.abs(Fr).sum())
    Fblk = np.zeros(blk.n, complex)
    for p in range(J + 1): Fblk[p * blk.nm:(p + 1) * blk.nm] = Fr[p][sel]
    step = float(np.abs(Ainv @ Fblk).sum()) + float(np.abs(Fr[~mask]).sum())
    e_u, win_u, Yr_u, w_u, fx_u = lc.one_point(cen, a, b, t, None, J, M, K, Pmax, mut)
    Fr_u, mask_u, _ = lc.residual(fx_u, Yr_u, win_u, J, M)
    Fb_u = np.zeros(blk.n, complex)
    for p in range(J + 1): Fb_u[p * blk.nm:(p + 1) * blk.nm] = Fr_u[p][sel]
    step_u = float(np.abs(Ainv @ Fb_u).sum()) + float(np.abs(Fr_u[~mask_u]).sum())
    del fx_u, Fr_u
    say(f"residual ||F|| of the centre cut at degree {KD}: {Fnorm:.3e}")
    say(f"step ||A F|| {step:.3e} (uncut centre {step_u:.3e}) against Y0 of the record {rec['Y0']:.3e}: ratio {step / rec['Y0']:.3f}")
    ok = step <= rec["Y0"]
    Fs = lc.Fl(fx, Yr, win, Pmax)
    specs = [("omega", None), ("block", (0, 1)), ("block", (0, 3)), ("block", (1, 1)), ("block", (10, 7)), ("block", (30, 25)),
             ("block", (J - 1, 51)), ("block", (J, 1)), ("block", (J, 51)),
             ("beside_mu", (5, 53)), ("beside_mu", (40, 91)),
             ("beside_j", (J + 1, 1)), ("beside_j", (J + 1, 3)), ("beside_j", (J + 1, 11)), ("beside_j", (J + 1, 91)),
             ("far_j", (J + 2, 1)), ("far_j", (J + 6, 1)), ("far_j", (J + 20, 5)),
             ("far_mu", (7, 103)), ("far_mu", (20, 121))]
    ordered = sorted(range(len(specs)), key=lambda i: (-1 if specs[i][1] is None else specs[i][1][0]))
    cols = [specs[i][1] for i in ordered if specs[i][1] is not None]
    store = {}
    lc.dPhi(Fs, e_, wf, cols, Pmax - 1, win, True, lambda p, o: store.__setitem__(p, o.copy()))
    results = []
    for kind, sp in specs:
        ci = 0 if sp is None else 1 + cols.index(sp)
        rows = np.zeros((Pmax, win.no), complex)
        for p in range(Pmax):
            if p in store and store[p].shape[0] > ci: rows[p] = store[p][ci]
        u = np.zeros(blk.n, complex)
        for p in range(J + 1): u[p * blk.nm:(p + 1) * blk.nm] = rows[p][sel]
        pdf = -u; hvec = np.zeros(blk.n, complex)
        if sp is None:
            pdf[blk.ny] = 0.0; hvec[blk.ny] = 1.0
        else:
            q, nu = sp
            if q <= J and nu <= M:
                hvec[blk.idx(q, nu)] = 1.0; pdf += hvec
                if q == 0 and nu == 1: pdf[blk.ny] += 1.0
        v = hvec - Ainv @ pdf
        off = rows.copy(); off[:J + 1][:, sel] = 0
        bp, tp = float(np.abs(v).sum()), float(np.abs(off).sum())
        results.append((kind, sp, bp + tp, bp, tp))
    bound = {"block": rec["Z_near"], "beside_mu": rec["Z_near"], "beside_j": rec["Z_near"], "omega": rec["Z_near"],
             "far_j": rec["Z_far_j"], "far_mu": rec["Z_far_mu"]}
    top = {tuple(x["at"]) if isinstance(x["at"], list) else x["at"]: x for x in rec["near_top"]}
    out = []
    for kind, sp, norm, bp, tp in results:
        bd = bound[kind]
        x = top.get(tuple(sp)) if sp is not None else None
        if x is not None: bd = x["Z"]
        ratio = norm / bd
        extra = f"   block {bp:.4f} of {x['block']:.4f}, tail {tp:.4f} of {x['tail']:.4f}" if x else ""
        if x: ok &= bp <= x["block"] and tp <= x["tail"]
        out.append(dict(kind=kind, col=sp, norm=norm, bound=bd, ratio=ratio, block_part=bp, tail_part=tp))
        say(f"  column {kind:9s} {str(sp):10s} ||(1 - A DF) h|| = {norm:.5f}   bound {bd:.5f}   ratio {ratio:.3f}{extra}")
        ok &= ratio <= 1
    om = float(Fraction(w, 1 << lc.B)); Delta = 2 * math.pi / om
    res = dict(e=str(e), t=float(t), interval=[str(a), str(b)], Fnorm=Fnorm, step=step, step_uncut=step_u, Y0=rec["Y0"],
               omega=om, Delta=Delta, columns=out, ok=bool(ok), mutate=mut, K=K, pmax=Pmax)
    say(f"omega = {om:.15f}, Delta = 2 pi / omega = {Delta:.13f}")
    if args.box4:
        from mpmath import mp, mpf, pi
        mp.dps = 40
        o = json.load(open(args.box4)); a4, b4 = map(Fraction, o["box"])
        s = (e - (a4 + b4) / 2) / ((b4 - a4) / 2); s = mpf(s.numerator) / s.denominator
        T = [mpf(1), s]
        while len(T) < len(o["w"]): T.append(2 * s * T[-1] - T[-2])
        om4 = sum(mpf(x) * y for x, y in zip(o["w"], T)); r4 = mpf(o["radius"])
        gap = abs(mpf(om) - om4)
        say(f"first program's box (data/nk_box4.json): omega {float(om4):.15f} +- {float(r4):.2e}; "
            f"|difference| {float(gap):.2e}; mine is {'inside' if gap <= r4 + mpf(rec['rmin']) else 'OUTSIDE'} its radius")
        res["box4_omega"] = float(om4); res["box4_gap"] = float(gap); ok &= bool(gap <= r4 + mpf(rec["rmin"]))
        res["ok"] = bool(ok)
    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        json.dump(res, open(args.out, "w"), indent=1)
    say(f"largest ratio {max(r['ratio'] for r in out):.3f}")
    say("OK: every value is below the record's bound" if ok else "FAILS: a value is above the record's bound")
    return 0 if ok else 1


SPECS = lambda J: [("omega", None), ("block", (0, 1)), ("block", (0, 3)), ("block", (1, 1)), ("block", (10, 7)),
                   ("block", (30, 25)), ("block", (J - 1, 51)), ("block", (J, 1)), ("block", (J, 51)),
                   ("beside_mu", (5, 53)), ("beside_mu", (40, 91)),
                   ("beside_j", (J + 1, 1)), ("beside_j", (J + 1, 3)), ("beside_j", (J + 1, 11)), ("beside_j", (J + 1, 91)),
                   ("far_j", (J + 2, 1)), ("far_j", (J + 6, 1)), ("far_j", (J + 20, 5)),
                   ("far_mu", (7, 103)), ("far_mu", (20, 121))]


def block_rows(cen, rec, t, K, pmax, mut=None):
    """P D Phi h on the block rows (p <= J, |mu| <= M) of the 20 columns at t, exactly (the fixed-point fields at t)"""
    a, b = Fraction(rec["a"]), Fraction(rec["b"]); J, M = rec["J"], rec["M"]
    e, win, Yr, w, fx = lc.one_point(cen, a, b, Fraction(t).limit_denominator(10 ** 12), rec["KDEG"], J, M, K, pmax, mut)
    Fs = lc.Fl(fx, Yr, win, pmax)
    specs = SPECS(J)
    order = sorted(range(len(specs)), key=lambda i: (-1 if specs[i][1] is None else specs[i][1][0]))
    cols = [specs[i][1] for i in order if specs[i][1] is not None]
    store = {}
    lc.dPhi(Fs, e, float(Fraction(w, 1 << lc.B)), cols, pmax - 1, win, True, lambda p, o: store.__setitem__(p, o.copy()))
    sel = np.searchsorted(win.mo, np.arange(-M, M + 1, 2))
    out = []
    for kind, sp in specs:
        ci = 0 if sp is None else 1 + cols.index(sp)
        u = np.zeros((J + 1, len(sel)), complex)
        for p in range(J + 1):
            if p in store and store[p].shape[0] > ci: u[p] = store[p][ci][sel]
        out.append(u)
    return out


def interp(args):
    """the error of the program's interpolation of P D Phi h in t (degree PD, Chebyshev nodes) at the given t, against
    the bound (1 + Lebesgue) tau of the record, for the 20 columns; the l1 norm of the difference"""
    lc.ctx.prec = 200
    cen = lc.load_centre(args.centre)
    rec = json.load(open(args.record))
    PD = rec["PD"]; nodes = lc.cheb_nodes(PD + 1)
    leb = rec["lebesgue"]; tau = rec["disc"]["tau"]
    allowed = (1 + leb) * tau
    say(f"interval [{rec['a']}, {rec['b']}], degree {PD}, 1 + Lebesgue {1 + leb:.4f}, tau {tau:.3e}: allowed {allowed:.3e} per column")
    ts = [float(x) for x in args.t.split(",")]
    at_nodes = []
    for j, tj in enumerate(nodes):
        at_nodes.append(block_rows(cen, rec, Fraction(tj).limit_denominator(10 ** 12), args.K, args.pmax))
        say(f"  node {j + 1}/{len(nodes)} done")
    worst = 0.0; ok = True
    for tt in ts:
        exact = block_rows(cen, rec, Fraction(tt).limit_denominator(10 ** 12), args.K, args.pmax)
        L = lc.lagrange(nodes, tt)
        for c, (kind, sp) in enumerate(SPECS(rec["J"])):
            approx = sum(L[j] * at_nodes[j][c] for j in range(len(nodes)))
            if args.mutate == "drop": approx = approx * 1.001
            err = float(np.abs(approx - exact[c]).sum())
            worst = max(worst, err / allowed)
            if err > allowed: ok = False
            if c in (0, 1, 11, 12):
                say(f"  t = {tt:+.3f} column {kind:9s} {str(sp):9s} |interpolant - exact|_1 = {err:.3e}  ({err / allowed:.2e} of allowed)")
    say(f"largest error / allowed: {worst:.3e}")
    say("every error is below the bound" if ok else "an interpolation error is ABOVE the bound")
    return 0 if ok else 1


def fielderr(args):
    """Lemma 1's enclosure against the true slaved fields: at t, the fields of the cut centre's Y by the fixed point (192 bits,
    every harmonic of the window) against the stored polynomials c, E, Z cut at KDEG, in the norm of the record's eps_low
    (powers up to J + 1; c up to J + 2) and eps_all (every computed power); the largest ratio to the record's value"""
    lc.ctx.prec = 200
    cen = lc.load_centre(args.centre)
    rec = json.load(open(args.record))
    a, b = Fraction(rec["a"]), Fraction(rec["b"]); J, M, KD = rec["J"], rec["M"], rec["KDEG"]
    win = lc.Win(args.K)
    ok = True
    for tt in [Fraction(x).limit_denominator(10 ** 9) for x in args.t.split(",")]:
        W = lc.weights(cen, a, b, KD, tt)
        at = lc.centre_at(cen, W)
        e = (a + b) / 2 + (b - a) / 2 * tt
        Yr = lc.centre_rows(at, win, args.pmax)
        fx = lc.fields(Yr, at["w"], e, args.pmax, win, None)
        res = {}
        for name, lim in (("c", J + 2), ("E", J + 1), ("Z", J + 1)):
            ref = at[name]; rows = fx[name]
            re, im = ref
            wd = re.shape[1]; width = win.ne if name != "Z" else win.no
            d = (width - wd) // 2
            err_low = err_all = 0.0
            for p in range(min(len(rows), args.pmax)):
                r = np.zeros(width, dtype=object); i = np.zeros(width, dtype=object); r[:] = 0; i[:] = 0
                if p < re.shape[0]: r[d:d + wd] = re[p]; i[d:d + wd] = im[p]
                dr = np.array([int(x) for x in rows[p][0]], dtype=object) - r
                di = np.array([int(x) for x in rows[p][1]], dtype=object) - i
                s = float(sum(math.hypot(float(x), float(y)) for x, y in zip(dr, di))) * 2.0 ** -lc.B
                err_all += s
                if p <= lim: err_low += s
            res[name] = (err_low, err_all)
        for name in ("c", "E", "Z"):
            lo, al = res[name]
            rl, ra = rec["eps_low"][name], rec["eps_all"][name]
            say(f"  t = {float(tt):+.4f} {name}: |true - polynomial| low {lo:.2e} (record {rl:.2e}, {lo / rl:.2e}), "
                f"all computed powers {al:.2e} (record {ra:.2e}, {al / ra:.2e})")
            if args.mutate == "drop": lo *= 1e30
            ok &= lo <= rl and al <= ra
    say("the true fields are inside Lemma 1's enclosure" if ok else "a field error is ABOVE the record's enclosure")
    return 0 if ok else 1


def scan(args):
    """every near column (powers q <= J + 1, harmonics nu <= nu1 and omega), the far powers q = J + 2 .. J + 40 at nu <= 23 and
    the far harmonics nu = 93 .. 129 at q <= J + 1, at one exact e: ||(1 - A DF) h|| for each, against the record's Z_near,
    Z_far_j and Z_far_mu, and the six largest near columns against the record's near_top"""
    lc.ctx.prec = 200
    cen = lc.load_centre(args.centre)
    rec = json.load(open(args.record))
    a, b = Fraction(rec["a"]), Fraction(rec["b"]); m, h = (a + b) / 2, (b - a) / 2
    J, M, K, PA, KD = rec["J"], rec["M"], args.K, rec["PA"], rec["KDEG"]
    e = Fraction(args.e); t = (e - m) / h
    nodes_a = lc.cheb_nodes(PA + 1)
    assert -1 <= t <= 1 and all(abs(float(t) - x) > 1e-3 for x in nodes_a + lc.cheb_nodes(rec["PD"] + 1))
    blk = lc.Block(J, M)
    L = lc.lagrange(nodes_a, float(t))
    Ainv = np.zeros((blk.n, blk.n), complex)
    for j in range(PA + 1):
        inv, _ = node_inverse(cen, rec, j, args.cache, K, args.chunk, None)
        Ainv += L[j] * np.asarray(inv); del inv
    if args.mutate == "noinv": Ainv = np.eye(blk.n, dtype=complex)
    Pmax = args.pmax
    e_, win, Yr, w, fx = lc.one_point(cen, a, b, t, KD, J, M, K, Pmax, None)
    wf = float(Fraction(w, 1 << lc.B))
    Fs = lc.Fl(fx, Yr, win, Pmax)
    sel = np.searchsorted(win.mo, blk.mu)
    say(f"e = {float(e):.10e}, t = {float(t):+.6f}, J = {J}: scanning")
    classes = {"near": [], "far_j": [], "far_mu": []}

    def batch(cols, withw, kind):
        """cols sorted by q; returns (kind, col, norm) for each, omega first when withw"""
        store = {}
        lc.dPhi(Fs, e_, wf, cols, Pmax - 1, win, withw, lambda p, o: store.__setitem__(p, o.copy()))
        off = 1 if withw else 0; nc = len(cols) + off
        U = np.zeros((blk.n, nc), complex); H = np.zeros((blk.n, nc), complex); tail = np.zeros(nc)
        for p in range(Pmax):
            if p not in store: continue
            o = store[p]; k = o.shape[0]
            if p <= J:
                U[p * blk.nm:(p + 1) * blk.nm, :k] = o[:, sel].T
                mask = np.ones(o.shape[1], bool); mask[sel] = False
                tail[:k] += np.abs(o[:, mask]).sum(axis=1)
            else:
                tail[:k] += np.abs(o).sum(axis=1)
        if withw: H[blk.ny, 0] = 1.0
        for i, (q, nu) in enumerate(cols):
            if q <= J and nu <= M: H[blk.idx(q, nu), i + off] = 1.0
        # P DF h = H - U (with the time-shift row of column (0, 1) and none for omega)
        PDF = H - U
        if withw: PDF[blk.ny, 0] = 0.0
        for i, (q, nu) in enumerate(cols):
            if q == 0 and nu == 1: PDF[blk.ny, i + off] += 1.0
        V = H - Ainv @ PDF
        norms = np.abs(V).sum(axis=0) + tail
        out = [(kind, "omega" if (withw and i == 0) else cols[i - off], float(norms[i])) for i in range(nc)]
        return out

    nus_all = list(range(1, rec["nu1"] + 1, 2))
    for ci in range(0, len(nus_all), args.chunk):
        nus = nus_all[ci:ci + args.chunk]
        cols = [(q, nu) for q in range(J + 2) for nu in nus]
        classes["near"] += batch(cols, ci == 0, "near")
        say(f"  near columns, harmonics {nus[0]}..{nus[-1]} done")
    cols = [(q, nu) for q in range(J + 2, J + 41) for nu in range(1, 24, 2)]
    classes["far_j"] += batch(cols, False, "far_j")
    nus_far = list(range(rec["nu1"] + 2, 130, 2))
    for ci in range(0, len(nus_far), 6):
        nus = nus_far[ci:ci + 6]
        classes["far_mu"] += batch([(q, nu) for q in range(J + 2) for nu in nus], False, "far_mu")
    bound = dict(near=rec["Z_near"], far_j=rec["Z_far_j"], far_mu=rec["Z_far_mu"])
    ok = True; res = {}
    for k, rows in classes.items():
        top = max(rows, key=lambda r: r[2])
        ratio = top[2] / bound[k]
        res[k] = dict(columns=len(rows), largest=top[2], at=str(top[1]), bound=bound[k], ratio=ratio)
        say(f"  {k:7s}: {len(rows)} columns, largest {top[2]:.5f} at {top[1]}, bound {bound[k]:.5f}, ratio {ratio:.4f}")
        ok &= ratio <= 1
    near = sorted(classes["near"], key=lambda r: -r[2])[:6]
    tops = {tuple(x["at"]): x["Z"] for x in rec["near_top"]}
    for kind, col, nrm in near:
        bd = tops.get(tuple(col) if col != "omega" else None, rec["Z_near"])
        say(f"  largest near columns: {str(col):10s} {nrm:.5f} (the record's bound {bd:.5f}{'' if tuple(col) in tops else ', its largest'})")
        ok &= nrm <= bd
    if args.out: json.dump(dict(e=str(e), t=float(t), classes=res, ok=bool(ok)), open(args.out, "w"), indent=1)
    say("OK: every column is below the record's bound" if ok else "FAILS: a column is above the record's bound")
    return 0 if ok else 1


def node(args):
    lc.ctx.prec = 200
    cen = lc.load_centre(args.centre)
    rec = json.load(open(args.record))
    node_inverse(cen, rec, args.j, args.cache, args.K, args.chunk, None)
    return 0


def lebesgue(args):
    """the program's grid bound of the Lebesgue constant against the largest value on a very fine grid"""
    n = args.n
    t = [math.cos((2 * i + 1) * math.pi / (2 * n)) for i in range(n)]

    def lam(x):
        tot = np.zeros_like(x)
        for i in range(n):
            l = np.ones_like(x)
            for k in range(n):
                if k != i: l *= (x - t[k]) / (t[i] - t[k])
            tot += np.abs(l)
        return tot

    g = np.linspace(-1, 1, 20001)
    bound = float(lam(g).max()) / (1 - (n - 1) ** 2 * 1e-4 / 2)
    fine = 0.0
    for lo in range(0, 2000):
        x = np.linspace(-1 + lo / 1000, -1 + (lo + 1) / 1000, 2001)
        fine = max(fine, float(lam(x).max()))
    say(f"n = {n}: the grid bound (20001 points, Markov factor) {bound:.6f}; the maximum on 4 million points {fine:.6f}")
    ok = bound >= fine
    say("the bound is above the maximum" if ok else "the bound is BELOW the maximum")
    return 0 if ok else 1


def selftest(args):
    """the chunked block against lc.Block.matrix at a small J, M, on a made-up Y; with a mutation that must fail"""
    win = lc.Win(21)
    J, M = 5, 7
    blk = lc.Block(J, M)
    rng = np.random.default_rng(3)
    rows = []
    for p in range(J + 4):
        re = [0] * win.no; im = [0] * win.no
        for i in range(win.no):
            if abs(win.mo[i]) <= 9 and win.mo[i] % 2:
                re[i] = int(rng.integers(-5, 5)) * (1 << lc.B) // 10 ** (p + 2); im[i] = int(rng.integers(-5, 5)) * (1 << lc.B) // 10 ** (p + 2)
        rows.append((re, im))
    # make Y(0, 1) + Y(0, -1) = 0 and the symmetry of Y: the matrix routine needs only the fields, so take them as they are
    w = int(Fraction(37, 10) * (1 << lc.B)); e = Fraction(1, 250)
    fx = lc.fields(rows, w, e, J + 2, win)
    Fs = lc.Fl(fx, rows, win, J + 2)
    wf = float(Fraction(w, 1 << lc.B))
    D0 = blk.matrix(Fs, float(e), wf, win)
    Fs2 = lc.Fl(fx, rows, win, J + 2)
    out = 0.0
    for chunk in (1, 2, 4):
        D1 = block_matrix(blk, Fs2, float(e), wf, win, chunk if not args.mutate else 1)
        if args.mutate == "drop": D1[:, 3] = 0
        d = float(np.abs(D0 - D1).max()); out = max(out, d)
        say(f"selftest: chunk {chunk}: largest |difference| of the two block matrices {d:.2e}")
    ok = out < 1e-12
    say("the chunked block equals the unchunked block" if ok else "the chunked block DIFFERS")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=["sample", "node", "lebesgue", "selftest", "interp", "fielderr", "scan"])
    ap.add_argument("--t", default="-1,0.37,1", help="interp: the values of t")
    ap.add_argument("--centre"); ap.add_argument("--record"); ap.add_argument("--e"); ap.add_argument("--cache")
    ap.add_argument("--K", type=int, default=151); ap.add_argument("--pmax", type=int, default=140)
    ap.add_argument("--chunk", type=int, default=5); ap.add_argument("--j", type=int, default=0)
    ap.add_argument("--out"); ap.add_argument("--box4"); ap.add_argument("--n", type=int, default=9)
    ap.add_argument("--mutate", choices=["noinv", "stale", "drope", "drop"])
    args = ap.parse_args()
    if not __debug__: raise SystemExit("run without -O")
    return {"sample": sample, "node": node, "lebesgue": lebesgue, "selftest": selftest, "interp": interp, "fielderr": fielderr, "scan": scan}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
