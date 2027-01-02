"""A second program for the table of S of the closing test (solution 2 at D = 4, notes/SECOND_EXISTENCE_S_review.md).

S_c = sum_b sum_j km_j sum_i |K(c, b)_ij|, K(c, b) = P(c,0) A J P(G,b) - [1 <= b <= c] P(c,b) on the degrees <= k1, formed from the
stored group maps U_a. It shares with cone_matrix.py the maps U_a and the end vectors vc and psi (made by `prep` from its tangent
class), and the conventions of J, rs and km of its `weights`; the chains, the bordered inverse, K and the sums are formed here, in
float64, double-double (multidouble, column blocks of at most 127) or balls (python-flint), from the derivation in the review note.
The conjugation to the eta* coordinates is moved out of the chains: K = R K0 R_I^-1 with K0 made from the unscaled maps, so the
norm is sum_ij rs_i |K0_ij| km_j / rs_j and the border of the bordered matrix is (vc / rs_I, psi rs_I).

    python3 s_review.py prep  --orbit ORBIT.npz --float F.npz --nc NC --k1 K1 --G G --out vec.npz
    python3 s_review.py run   --gdir DIR --vec vec.npz --be f64|dd|arb --c 0,145,253 [--b LIST] [--procs P] --out DIR
    python3 s_review.py cmp   --out DIR --theirs SWEEPDIR --be arb     every (c, b) against the table of `cone_matrix.py sweep`
    python3 s_review.py ddcheck --gdir DIR --vec vec.npz --c C --b B  the bound of the double-double product against balls
    python3 s_review.py eig   --gdir DIR --vec vec.npz                 J U(G,0) vc against vc (the time column is a multiplier 1)

--mutate=weight (km_0 = 2) and --mutate=dropgroup (U_100 left out of every chain) must make `cmp` exit 1.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

ETA_S, ETA_A = 0.215, 0.22
MUT = None
AFILE = None
CAP = 127
KEEP = 24


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


def weights(N, prec=200):
    """J, rs, km as balls (lists of arb), two components of N coefficients: the formulas of cone_matrix.weights."""
    from flint import arb, ctx
    ctx.prec = prec
    e_s, e_a = arb(ETA_S), arb(ETA_A)
    rs = [((m * (e_s - e_a)).exp() * (1 + (-2 * m * e_s).exp()) / (1 + (-2 * m * e_a).exp())) for m in map(arb, range(N))]
    km = [arb(1)] + [1 + (-2 * e_s * m).exp() for m in map(arb, range(1, N))]
    if MUT == "weight":
        km[0] = arb(2)
    return [-1.0] * N + [1.0] * N, rs * 2, km * 2


def parts(x):
    from flint import arb
    hi = float(x)
    return hi, float(x - arb(hi))


def to_dd(xs):
    p = [parts(x) for x in xs]
    return np.array([a for a, _ in p]), np.array([b for _, b in p])


class F64:
    name = "f64"

    def mat(self, M):
        return np.asarray(M, dtype=float)

    def mm(self, A, B):
        return A @ B

    def sub(self, A, B):
        return A - B

    def neg_rows(self, A, J):
        return A * J[:, None]

    def inv(self, A):
        return np.linalg.inv(A)

    def block(self, A, r, c):
        return A[np.ix_(r, c)]

    def vec(self, xs):
        return np.array([float(x) for x in xs])

    def ents(self, xs, r, c):
        return self.vec(xs).reshape(r, c)

    def wsum(self, K, rw, cw):
        return float((rw[:, None] * np.abs(K) * cw[None, :]).sum()), 0.0

    def tonp(self, A):
        return A

    def border(self, Y, v, p):
        M = np.zeros((len(v) + 1, len(v) + 1))
        M[:-1, :-1], M[:-1, -1], M[-1, :-1] = Y, v, p
        return M


class DD:
    name = "dd"

    def mat(self, M):
        M = np.asarray(M, dtype=float)
        return M, np.zeros_like(M)

    def mm(self, A, B):
        from multidouble import dd_matmul
        k = B[0].shape[1]
        if k <= CAP:
            return dd_matmul(A[0], A[1], B[0], B[1])
        hs, ls = zip(*[dd_matmul(A[0], A[1], np.ascontiguousarray(B[0][:, j:j + CAP]), np.ascontiguousarray(B[1][:, j:j + CAP]))
                       for j in range(0, k, CAP)])
        return np.hstack(hs), np.hstack(ls)

    def sub(self, A, B):
        from multidouble import dd_add
        return dd_add(A[0], A[1], -B[0], -B[1])

    def neg_rows(self, A, J):
        return A[0] * J[:, None], A[1] * J[:, None]

    def inv(self, A):
        from multidouble import dd_inv
        r = dd_inv(A)
        x = r.x
        if not r.converged:
            fail("dd_inv did not converge")
        return x

    def block(self, A, r, c):
        return A[0][np.ix_(r, c)], A[1][np.ix_(r, c)]

    def vec(self, xs):
        return to_dd(xs)

    def ents(self, xs, r, c):
        h, l = to_dd(xs)
        return h.reshape(r, c), l.reshape(r, c)

    def wsum(self, K, rw, cw):
        from multidouble import dd_dot, dd_matvec
        neg = K[0] < 0
        h, l = np.where(neg, -K[0], K[0]), np.where(neg, -K[1], K[1])
        ch, cl = dd_matvec(np.ascontiguousarray(h.T), np.ascontiguousarray(l.T), rw[0], rw[1])
        sh, sl = dd_dot(ch, cl, cw[0], cw[1])
        return float(sh) + float(sl), float(sh), float(sl)

    def tonp(self, A):
        return A[0] + A[1]

    def border(self, Y, v, p):
        out = []
        for k in (0, 1):
            M = np.zeros((len(v[0]) + 1, len(v[0]) + 1))
            M[:-1, :-1], M[:-1, -1], M[-1, :-1] = Y[k], v[k], p[k]
            out.append(M)
        return tuple(out)


class ARB:
    name = "arb"

    def __init__(self, prec=200):
        import flint
        flint.ctx.prec = prec
        self.fl = flint

    def ents(self, xs, r, c):
        return self.fl.arb_mat(r, c, list(xs))

    def mat(self, M):
        M = np.asarray(M, dtype=float)
        return self.fl.arb_mat(M.shape[0], M.shape[1], [self.fl.arb(float(x)) for x in M.ravel()])

    def mm(self, A, B):
        return A * B

    def sub(self, A, B):
        return A - B

    def neg_rows(self, A, J):
        n, m = A.nrows(), A.ncols()
        e = A.entries()
        return self.fl.arb_mat(n, m, [e[i * m + j] * J[i] for i in range(n) for j in range(m)])

    def inv(self, A):
        return A.inv()

    def block(self, A, r, c):
        m = A.ncols()
        e = A.entries()
        return self.fl.arb_mat(len(r), len(c), [e[i * m + j] for i in r for j in c])

    def vec(self, xs):
        return list(xs)

    def wsum(self, K, rw, cw):
        n, m = K.nrows(), K.ncols()
        e = K.entries()
        tot = self.fl.arb(0)
        for j in range(m):
            col = self.fl.arb(0)
            for i in range(n):
                col += rw[i] * abs(e[i * m + j])
            tot += col * cw[j]
        return float(tot.mid()), float(tot.rad())

    def tonp(self, A):
        return np.array([float(x.mid()) for x in A.entries()]).reshape(A.nrows(), A.ncols())

    def border(self, Y, v, p):
        n = len(v)
        e = Y.entries()
        rows = []
        for i in range(n):
            rows += e[i * n:(i + 1) * n] + [v[i]]
        return self.fl.arb_mat(n + 1, n + 1, rows + list(p) + [self.fl.arb(0)])


def backend(name, prec):
    return {"f64": F64, "dd": DD}[name]() if name != "arb" else ARB(prec)


def load_U(gdir, a):
    if MUT == "dropgroup" and a == 100:
        return None
    return np.load(os.path.join(gdir, f"g{a:03d}.npz"))["U"]


def cmd_prep(orbit, flt, nc, k1, G, out):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from cone_matrix import end_vectors, tangent_class
    tg = tangent_class()(orbit, flt, 0.22, nc)
    N = tg.b.N
    vc, psi = end_vectors(tg, k1, N)
    np.savez(out, vc=vc, psi=psi, N=N, k1=k1, G=G, nc=nc)


class Cache:
    def __init__(self, be, gdir, G):
        self.be, self.gdir, self.G, self.c = be, gdir, G, {}

    def get(self, a):
        if a not in self.c:
            if len(self.c) >= KEEP:
                self.c.pop(next(iter(self.c)))
            u = load_U(self.gdir, a)
            self.c[a] = None if u is None else self.be.mat(u)
        return self.c[a]


def step(be, U, Q):
    return Q if U is None else be.mm(U, Q)


def right_rows(be, cache, idx, n, G):
    """P(G,b)[idx, idx] for b = G-1 .. 0, as (b, matrix): the chain P(G,b) = P(G,b+1) U_b on the rows idx."""
    P = be.mat(np.eye(n)[idx, :])
    for b in range(G - 1, -1, -1):
        U = cache.get(b)
        if U is not None:
            P = be.mm(P, U)
        yield b, be.block(P, list(range(len(idx))), idx)


def setup(gdir, vecf, bename, prec):
    v = np.load(vecf)
    vc, psi, N, k1, G = v["vc"], v["psi"], int(v["N"]), int(v["k1"]), int(v["G"])
    idx = list(np.r_[np.arange(k1 + 1), N + np.arange(k1 + 1)])
    be = backend(bename, prec)
    Jl, rsl, kml = weights(N, prec)
    d = dict(be=be, vc=vc, psi=psi, N=N, k1=k1, G=G, n=2 * N, idx=idx, nI=len(idx), J=np.array(Jl), rsl=rsl,
             cw=be.vec([kml[i] / rsl[i] for i in idx]), rw=be.vec(rsl), cache=Cache(be, gdir, G))
    return d


def bordered_inverse(d):
    """Axx: the x block of the inverse of [[J P(G,0)_II - I, vc / rs_I], [psi rs_I, 0]], and P(G,b)_II for every b."""
    be, idx, nI, n, G = d["be"], d["idx"], d["nI"], d["n"], d["G"]
    from flint import arb
    PG = dict(right_rows(be, d["cache"], idx, n, G))
    rI = [d["rsl"][i] for i in idx]
    if AFILE:
        At = np.load(AFILE)[:-1, :-1]
        return be.ents([arb(float(At[i, j])) * rI[j] / rI[i] for i in range(nI) for j in range(nI)], nI, nI), PG
    Y = be.sub(be.neg_rows(PG[0], d["J"][idx]), be.mat(np.eye(nI)))
    v = be.vec([arb(float(d["vc"][i])) / r for i, r in zip(idx, rI)])
    p = be.vec([arb(float(d["psi"][i])) * r for i, r in zip(idx, rI)])
    Ai = be.inv(be.border(Y, v, p))
    return be.block(Ai, list(range(nI)), list(range(nI))), PG


def contributions(d, Axx, PG, cs, b, X):
    """{c: contribution of column b to S_c} for the targets cs, from the left factors X[c] = P(c,0)_I Axx."""
    be, idx, nI, n = d["be"], d["idx"], d["nI"], d["n"]
    Mb = be.mat(np.eye(nI)) if b == 0 else be.neg_rows(PG[b], d["J"][idx])
    Q = be.mat(np.eye(n)[:, idx])
    out = {}
    for c in range(b, max(cs) + 1):
        if c in X:
            K = be.mm(X[c], Mb)
            out[c] = be.wsum(be.sub(K, Q) if b >= 1 else K, d["rw"], d["cw"])
        if c < max(cs):
            Q = step(be, d["cache"].get(c), Q)
    for c in cs:
        if c < b:
            out[c] = be.wsum(be.mm(X[c], Mb), d["rw"], d["cw"])
    return out


def left_factors(d, Axx, cs):
    be, idx, n = d["be"], d["idx"], d["n"]
    X, P = {}, be.mat(np.eye(n)[:, idx])
    for c in range(max(cs) + 1):
        if c in cs:
            X[c] = be.mm(P, Axx)
        if c < max(cs):
            P = step(be, d["cache"].get(c), P)
    return X


_D = {}


def _job(b):
    r = contributions(_D["d"], _D["Axx"], _D["PG"], _D["cs"], b, _D["X"])
    return b, r


def cmd_run(gdir, vecf, bename, cs, bs, out, prec, procs):
    import multiprocessing as mp
    t0 = time.time()
    d = setup(gdir, vecf, bename, prec)
    Axx, PG = bordered_inverse(d)
    print(f"bordered inverse ({bename}, {d['nI'] + 1}): {time.time() - t0:.0f} s", flush=True)
    X = left_factors(d, Axx, cs)
    print(f"left factors at {cs}: {time.time() - t0:.0f} s", flush=True)
    _D.update(d=d, Axx=Axx, PG=PG, cs=cs, X=X)
    os.makedirs(out, exist_ok=True)
    todo = [b for b in bs if not os.path.exists(os.path.join(out, f"{bename}_b{b:03d}.json"))]
    todo.sort(key=lambda b: -(max(cs) - b))
    with mp.get_context("fork").Pool(procs) as pool:
        for b, r in pool.imap_unordered(_job, todo):
            nm = os.path.join(out, f"{bename}_b{b:03d}.json")
            with open(nm + ".tmp", "w") as f:
                json.dump({str(c): r[c] for c in r}, f)
            os.replace(nm + ".tmp", nm)
            print(f"b {b}: {time.time() - t0:.0f} s", flush=True)


def read_mine(out, bename, G):
    mine = {}
    for b in range(G):
        nm = os.path.join(out, f"{bename}_b{b:03d}.json")
        if os.path.exists(nm):
            for c, v in json.load(open(nm)).items():
                mine.setdefault(int(c), {})[b] = [v[0], 0.0] + v[1:] if bename == "dd" else v
    return mine


def cmd_cmp(out, theirs, bename, G, tol):
    """Each (c, b) of my run against lam[c] of their s{b}.npz, and the sums over b of the columns both have. Exit 1 above tol."""
    mine = read_mine(out, bename, G)
    worst, rows = 0.0, []
    for c in sorted(mine):
        bs = sorted(mine[c])
        th = {b: float(np.load(os.path.join(theirs, f"s{b:03d}.npz"))["lam"][c]) for b in bs}
        mi = {b: mine[c][b][0] for b in bs}
        rel = max(abs(mi[b] / th[b] - 1) for b in bs if th[b] > 0)
        ss, st = sum(mi.values()), sum(th.values())
        rad = sum(mine[c][b][1] for b in bs)
        rows.append((c, len(bs), ss, st, ss / st - 1, rel, rad / ss))
        worst = max(worst, rel)
    print(f"{'c':>4} {'cols':>5} {'mine':>15} {'theirs':>15} {'sum rel':>10} {'worst (c,b) rel':>16} {'my ball rad/S':>14}")
    for r in rows:
        print(f"{r[0]:>4} {r[1]:>5} {r[2]:>15.9e} {r[3]:>15.9e} {r[4]:>10.2e} {r[5]:>16.2e} {r[6]:>14.1e}")
    if worst > tol:
        fail(f"a contribution differs from theirs by {worst:.2e} > {tol:.0e}")
    print(f"PASS: every contribution within {tol:.0e} (worst {worst:.2e})")


def cmd_eig(gdir, vecf):
    d = setup(gdir, vecf, "f64", 200)
    PG = dict(right_rows(d["be"], d["cache"], d["idx"], d["n"], d["G"]))
    rI = np.array([float(d["rsl"][i]) for i in d["idx"]])
    v = d["vc"][d["idx"]] / rI
    Y = PG[0] * d["J"][d["idx"], None] - np.eye(d["nI"])
    r = np.abs(Y @ v).max() / np.abs(v).max()
    print(f"max|(J P(G,0) - I)_II vc/rs| / max|vc/rs| = {r:.2e}")
    return r


def cmd_ddcheck(gdir, vecf, c, b, prec):
    """One step of the chain, P(c,b)_I = U_{c-1} P(c-1,b)_I, with the second factor in double-double: the computed entries against
    the exact product (balls, exact inputs) and against 2^-106 |sum| + 2^-143 (|A||B|)_ij (1 + 2^-41)."""
    import flint
    d = setup(gdir, vecf, "dd", 200)
    be, idx, n = d["be"], d["idx"], d["n"]
    Q = be.mat(np.eye(n)[:, idx])
    for a in range(b, c - 1):
        Q = step(be, d["cache"].get(a), Q)
    U = np.load(os.path.join(gdir, f"g{c - 1:03d}.npz"))["U"]
    Cc = be.mm(be.mat(U), Q)
    if MUT == "ddperturb":
        Cc = (Cc[0], Cc[1] + 2.0 ** -95 * Cc[0])
    flint.ctx.prec = 3000
    A = flint.arb_mat(n, n, [flint.arb(float(x)) for x in U.ravel()])
    Bh = flint.arb_mat(n, Q[0].shape[1], [flint.arb(float(x)) + flint.arb(float(y)) for x, y in zip(Q[0].ravel(), Q[1].ravel())])
    E = (A * Bh).entries()
    m = Q[0].shape[1]
    M = np.abs(U) @ (np.abs(Q[0]) + np.abs(Q[1]))
    worst_ratio, worst_rel = 0.0, 0.0
    for i in range(n):
        for j in range(m):
            ex = E[i * m + j]
            err = float(abs(flint.arb(float(Cc[0][i, j])) + flint.arb(float(Cc[1][i, j])) - ex).upper())
            bound = 2.0 ** -143 * M[i, j] * (1 + 2.0 ** -41)
            if MUT != "dropsum":
                bound += 2.0 ** -106 * float(abs(ex).upper())
            if bound > 0:
                worst_ratio = max(worst_ratio, err / bound)
            if ex != 0:
                worst_rel = max(worst_rel, err / float(abs(ex).upper()))
    print(f"c {c}, b {b}, shape {n}x{n} @ {n}x{m}: max error / bound {worst_ratio:.3e}, max relative error {worst_rel:.2e}")
    if worst_ratio > 1:
        fail("a computed entry is off by more than the bound")
    print("PASS: every entry within the bound")


def cmd_mparts(gdir, cdir, sdir, vecf, cs):
    """The terms of the first-order margin of cone_matrix.margin at c in cs, each over S_c, and Q_c, S_c formed from absolute values of
    the same matrices (the size the margin scales with). The sum of the terms times 1.01 must be their margin (checked)."""
    from cone_matrix import U53, gam, load_groups, margin as their_margin
    d = setup(gdir, vecf, "f64", 200)
    idx, G, nI = d["idx"], d["G"], d["nI"]
    rs = np.array([float(x) for x in d["rsl"]])
    km = np.array([float(x) for x in weights(d["N"])[2]])
    ri = rs[idx]
    Us, _, _ = load_groups(gdir, G)
    F, B = (np.load(os.path.join(cdir, f"{x}.npy"), mmap_mode="r") for x in ("F", "B"))
    A = np.load(os.path.join(sdir, "A.npy"))
    tabs = []
    for b in range(G):
        z = np.load(os.path.join(sdir, f"s{b:03d}.npz"))
        tabs.append((z["lam"], z["V"], z["Y"], z["cvec"], z["dB"]))
    n, g = F.shape[1], gam(F.shape[1])
    nu, t3, Dv = np.zeros((G, nI)), np.zeros(G), np.zeros(nI)
    for a_ in range(G):
        Ua = np.abs(Us[a_])
        Fa = np.abs(np.asarray(F[a_])[:, idx]) / ri[None, :]
        if a_ + 1 < G:
            M = tabs[a_ + 1][1][a_ + 1:G]
            nu[a_ + 1:G] += (M @ (g * Ua)) @ Fa
        Z = g * (Ua @ np.stack([tabs[b][2][a_] for b in range(a_ + 1)], axis=1))
        Dv += rs[idx] * (np.abs(np.asarray(B[a_ + 1])[idx]) @ Z).sum(1)
        if a_ + 1 < G and a_ >= 1:
            t3[a_ + 1:G] += (tabs[a_ + 1][1][a_ + 1:G] @ Z[:, 1:]).sum(1)
    Ap = np.abs(A[:-1, :-1])
    Cs, DBs, lam = sum(t[3] for t in tabs), sum(t[4] for t in tabs[1:]), sum(t[0] for t in tabs)
    _, mar_their = their_margin(Us, F, B, A, idx, rs, d["J"], np.r_[km[:d["k1"] + 1], km[:d["k1"] + 1]][:nI], tabs, G)
    print(f"{'c':>4} {'S_c':>11} {'Q_c/S_c':>9} | terms over S_c: {'left chain':>10} {'right chain':>11} {'sub chain':>10} {'products':>9} {'2500u(S+sub)':>12} | {'margin/S':>9} {'margin/(u Q)':>12} {'their mar ok':>12}")
    out = {}
    for c in cs:
        al = (rs @ np.abs(np.asarray(F[c])))[idx] / ri
        a1 = al @ Ap
        kmI = np.r_[km[:d["k1"] + 1], km[:d["k1"] + 1]]
        sub = sum(t[1][c][idx] @ (kmI / ri) for b, t in enumerate(tabs) if 1 <= b <= c)
        T = [nu[c] @ Cs, a1 @ Dv, t3[c], (2 * gam(nI) + 2 * U53) * (a1 @ DBs + al @ kmI), 2500 * U53 * (lam[c] + sub)]
        Q = a1 @ DBs + al @ kmI + sub
        tot = 1.01 * sum(T)
        out[c] = dict(S=lam[c], Q=Q, terms=T, margin=tot, their=mar_their[c])
        print(f"{c:>4} {lam[c]:>11.4e} {Q / lam[c]:>9.2e} | {'':>16}" + " ".join(f"{t / lam[c]:>11.2e}" for t in T)
              + f" | {tot / lam[c]:>9.2e} {tot / (U53 * Q):>12.2e} {abs(tot / mar_their[c] - 1) < 1e-9!s:>12}")
    return out


def main():
    global MUT, AFILE
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("--orbit")
    ap.add_argument("--float", dest="flt")
    ap.add_argument("--nc", type=int)
    ap.add_argument("--k1", type=int)
    ap.add_argument("--G", type=int, default=280)
    ap.add_argument("--out")
    ap.add_argument("--gdir")
    ap.add_argument("--vec")
    ap.add_argument("--be", default="f64")
    ap.add_argument("--c", default="0")
    ap.add_argument("--b", default=None)
    ap.add_argument("--prec", type=int, default=200)
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--mutate")
    ap.add_argument("--theirs")
    ap.add_argument("--afile")
    ap.add_argument("--cdir")
    ap.add_argument("--sdir")
    ap.add_argument("--tol", type=float, default=1e-6)
    a = ap.parse_args()
    MUT = a.mutate
    AFILE = a.afile
    if a.cmd == "prep":
        cmd_prep(a.orbit, a.flt, a.nc, a.k1, a.G, a.out)
    elif a.cmd == "run":
        cs = [int(x) for x in a.c.split(",")]
        bs = list(range(a.G)) if a.b is None else [int(x) for x in a.b.split(",")]
        cmd_run(a.gdir, a.vec, a.be, cs, bs, a.out, a.prec, a.procs)
    elif a.cmd == "cmp":
        cmd_cmp(a.out, a.theirs, a.be, a.G, a.tol)
    elif a.cmd == "mparts":
        cmd_mparts(a.gdir, a.cdir, a.sdir, a.vec, [int(x) for x in a.c.split(",")])
    elif a.cmd == "eig":
        cmd_eig(a.gdir, a.vec)
    elif a.cmd == "ddcheck":
        cmd_ddcheck(a.gdir, a.vec, int(a.c), int(a.b), a.prec)


if __name__ == "__main__":
    main()
