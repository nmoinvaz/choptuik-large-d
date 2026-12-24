"""A second look at the finite-D inner problem with every harmonic: the center, and a float estimate of the Newton-
Kantorovich quantities. It is NOT a certificate: no bound here is rigorous (float64 throughout, no ball arithmetic);
proof/A_all_finite_second.md says what is measured and what does not close.

The equations (checked against the field equations by nk_finite_second_eqs.py), n = D - 2, e = 1/n, e1 = e/(1-e):
  (2T + 1 + omega d_th) Y = (1 + e(2T+1)) (cZ),   u (2T + 2 + omega d_th) Z = 2T (cY),   c = exp(1/2 int_0^u E du),
  (1 + e1(2T+2)) E = P + e1 u E (P - E),   P = (Y^2 + e u Z^2)/2,   Y_(0,1) + Y_(0,-1) = 0.
They are made polynomial of degree 2 by the unknowns Y, Z, P, E, g = c - 1 and omega (nk_finite_second_core.py).

  python3 nk_finite_second.py start   OUT.npy                    shooting ladder (python-flint, 256 bits) at a1 = 2.72 for
                                                                  omega = 2 pi / Delta(1000), then Newton at rho 0.06,
                                                                  M 15, J 24
  python3 nk_finite_second.py ladder  IN.npy M0 J0 OUT_PREFIX M,J [M,J ...]   Newton at each (M, J) from the previous one
        exit 0 when the last Delta is within 1e-12 of the stored Delta(1000), else 1
  python3 nk_finite_second.py estimate CENTER.npy Mc Jc Jbig Mbig rho Jblk Mblk
        float estimate of ||A_b||, the return path and the leakage of the block (exact tail inverse on the truncated tail)
        in the best field weights; exit 0 when both are < 1, the block's own residual I - A_b J_b is < 1e-6 and the center's
        residual on its own rows is < 1e-10
  --integrity   (estimate) exit 0 when only the block inverse and the center pass, whatever the two parts are: the
        baseline of the estimate's controls
  --mutate=c_exp | e_E | omega | inverse   control mutations (ladder: c_exp, e_E; estimate: inverse, omega): each
        must exit 1 (omega moves the center's omega by 1e-6: Newton in the ladder would repair it, so it is an estimate control)

Needs numpy, scipy and python-flint (the start only). Reads no file outside the arguments. Memory: the estimate with
Jbig 76, Mbig 25 uses about 6 GB.
"""
import sys
import time
import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import nk_finite_second_core as C
from nk_finite_second_core import Layout, FIELDS, resvec, newton, jacobian_analytic

E = 1 / 998
DELTA_STR = "1.65424085414589171645655842384388151905073884530552946821427018769834"
DELTA_REF = float(DELTA_STR)


def embed(Lo, Ln, vo):
    Xo, om = Lo.unpack(vo)
    Xn = Ln.zeros()
    jm = min(Lo.J, Ln.J)
    for f in FIELDS:
        Xn[f][:jm, Ln.M - Lo.M:Ln.M + Lo.M + 1] = Xo[f][:jm]
    return Ln.pack(Xn, om)


def rescale(Lo, Ln, vo):
    """Same coefficients at another rho (arrays are scaled by rho^j)."""
    Xo, om = Lo.unpack(vo)
    Xn = Ln.zeros()
    jm, mm = min(Lo.J, Ln.J), min(Lo.M, Ln.M)
    for f in FIELDS:
        for j in range(jm):
            Xn[f][j, Ln.M - mm:Ln.M + mm + 1] = Xo[f][j, Lo.M - mm:Lo.M + mm + 1] / Lo.rho ** j * Ln.rho ** j
    return Ln.pack(Xn, om)


# ---------------------------------------------------------------- start: shooting ladder
def cmd_start(out):
    from flint import arb, acb, ctx, arb_mat
    import nk_finite_second_hp as H
    ctx.prec = 256
    e = arb(1) / 998
    om = 2 * arb.pi() / arb(DELTA_STR)
    mid = lambda M_: arb_mat(M_.nrows(), M_.ncols(), [x.mid() for x in M_.entries()])
    nrm = lambda r: max(abs(float(x)) for x in r)

    def run(M, J, a1, f, rs=0.03):
        """Newton for f_3..f_M with Y_{J,mu} = 0 (mu = 3..M), given a1 and omega; returns f, residual, Y_{J,1} * rs^J."""
        nh = (M + 1) // 2
        sc = arb(rs) ** J
        f = list(f) + [arb(0)] * (2 * (nh - 1) - len(f))

        def cond(f):
            row = H.formal_hp(J, M, e, om, a1, [acb(f[2 * k], f[2 * k + 1]) for k in range(nh - 1)])[0][J]
            out_ = []
            for m in range(3, M + 1, 2):
                out_ += [(row[M + m].real * sc).mid(), (row[M + m].imag * sc).mid()]
            return out_, ((row[M + 1].real * sc).mid(), (row[M + 1].imag * sc).mid())

        n = len(f)
        r, s1 = cond(f)
        for _ in range(12):
            if nrm(r) < 1e-50:
                break
            A = arb_mat(len(r), n)
            for c in range(n):
                h = arb(10) ** (-42) * (abs(f[c]) + arb("1e-6"))
                ff = list(f)
                ff[c] = ff[c] + h
                rr, _ = cond(ff)
                for i in range(len(r)):
                    A[i, c] = (rr[i] - r[i]) / h
            d = mid(A).solve(arb_mat(len(r), 1, r))
            t = arb(1)
            while True:
                fn = [(f[i] - t * d[i, 0]).mid() for i in range(n)]
                rn, sn = cond(fn)
                if nrm(rn) < nrm(r) or t < 1e-8:
                    break
                t = t / 2
            f, r, s1 = fn, rn, sn
        return f, r, s1

    a1 = arb("2.72")
    f = []
    stages = [(5, 6), (7, 8), (7, 10), (9, 12), (11, 14), (13, 16), (15, 18)]
    for M, J in stages:
        f, r, s1 = run(M, J, a1, f)
        print(f"hp stage M {M} J {J}: inner residual {nrm(r):.1e}, Y_J,1 * 0.03^J = {float(s1[0]):.2e} {float(s1[1]):.2e}", flush=True)
    M, Jt = stages[-1]
    rows = H.formal_hp(Jt, M, e, om, a1, [acb(f[2 * k], f[2 * k + 1]) for k in range((M + 1) // 2 - 1)])
    rho = 0.06
    L = Layout(24, M, E, rho)
    X = L.zeros()
    for fi, name in enumerate(FIELDS):
        for j in range(14):
            for k in range(L.K):
                c = rows[fi][j][k]
                X[name][j, k] = complex(float(c.real), float(c.imag)) * rho ** j
    v = L.pack(X, float(om))
    print("start residual", np.abs(resvec(L, v)).max(), flush=True)
    v = newton(L, v, steps=30, tol=1e-11, verbose=True)
    Xs, omv = L.unpack(v)
    print(f"Delta {(2 * np.pi / omv).real:.15f}  |Y_(0,1)| {abs(Xs['Y'][0, L.M + 1]):.12f}")
    np.save(out, v)
    return 0


# ---------------------------------------------------------------- ladder
def cmd_ladder(inp, M0, J0, prefix, stages, mutate):
    C.MUT.update(m for m in mutate if m in ("c_exp", "e_E"))
    rho = 0.06
    Lo = Layout(J0, M0, E, rho)
    v = np.load(inp)
    D = None
    for M, J in stages:
        Ln = Layout(J, M, E, rho)
        v = embed(Lo, Ln, v)
        Lo = Ln
        t = time.time()
        v = newton(Lo, v, steps=25, tol=1e-12, verbose=False)
        X, om = Lo.unpack(v)
        D = (2 * np.pi / om).real
        res = np.abs(resvec(Lo, v)).max()
        print(f"M {M} J {J} N {Lo.N} residual {res:.1e} Delta {D:.15f} err {D - DELTA_REF:+.2e} |Y01| {abs(X['Y'][0, M + 1]):.12f} t {time.time() - t:.0f}s", flush=True)
        np.save(f"{prefix}_M{M}_J{J}.npy", v)
    ok = abs(D - DELTA_REF) < 1e-12 and res < 1e-10
    print("ladder:", "OK" if ok else "FAILED (Delta not within 1e-12 of the stored value, or residual above 1e-10)")
    return 0 if ok else 1


# ---------------------------------------------------------------- estimate
def cmd_estimate(src, Mc, Jc, Jb, Mb, rho, Jblk, Mblk, mutate):
    from scipy.optimize import minimize
    Lc = Layout(Jc, Mc, E, 0.06)
    vc = np.load(src)
    Lb = Layout(Jb, Mb, E, rho)
    Lp = Layout(Jc, Mb, E, 0.06)
    vb = rescale(Lp, Lb, embed(Lc, Lp, vc))
    if "omega" in mutate:
        vb = vb.copy()
        vb[-1] += 1e-6
    Jm = jacobian_analytic(Lb, vb)
    N = Lb.N
    fidx = np.array([FIELDS.index(f) for (f, j, k) in Lb.idx] + [5])
    inb = np.array([(j < Jblk and abs(k - Mb) <= Mblk) for (f, j, k) in Lb.idx] + [True])
    B = np.nonzero(inb)[0]
    T = np.nonzero(~inb)[0]
    Jbb = Jm[np.ix_(B, B)]
    Ab = np.linalg.inv(Jbb)
    if "inverse" in mutate:
        Ab = Ab * 1.001
    Ti = np.linalg.inv(Jm[np.ix_(T, T)])
    tj = np.array([Lb.idx[t][1] if t < N - 1 else 0 for t in T])
    ok_cols = tj <= Jb - 8  # tail columns away from the truncation of the big layout
    R = Ab @ Jm[np.ix_(B, T)]
    Lk = Ti @ Jm[np.ix_(T, B)]
    roundoff = np.abs(Ab @ Jbb - np.eye(len(B))).sum(axis=0).max()

    def S(Mx, rowf):
        return np.array([np.abs(Mx[rowf == f]).sum(axis=0) for f in range(6)])

    SR, SL, SA = S(R, fidx[B])[:, ok_cols], S(Lk, fidx[T]), S(Ab, fidx[B])
    cR, cL, cA = fidx[T][ok_cols], fidx[B], fidx[B]

    def z(lw):
        w = np.exp(lw)
        return ((w[:, None] * SR).sum(0) / w[cR]).max(), ((w[:, None] * SL).sum(0) / w[cL]).max(), ((w[:, None] * SA).sum(0) / w[cA]).max()

    obj = lambda lw: max(z(lw)[0], z(lw)[1])
    best = None
    for trial in range(8):
        x0 = np.random.default_rng(trial).normal(0, 1.5, 6) if trial else np.zeros(6)
        r = minimize(obj, x0, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-4, fatol=1e-6))
        if best is None or r.fun < best.fun:
            best = r
    ret, leak, nA = z(best.x)
    w = np.exp(best.x - best.x[0])
    # defect of the embedded center: A F(X_0) with A = A_b on the block and the exact inverse of the truncated tail
    Fv = resvec(Lb, vb)
    xB = Ab @ Fv[B]
    xT = Ti @ Fv[T]
    wf = np.exp(best.x)
    y0 = sum(wf[fidx[B[i]]] * abs(xB[i]) for i in range(len(B))) + sum(wf[fidx[T[i]]] * abs(xT[i]) for i in range(len(T)))
    y0_blk = sum(wf[fidx[B[i]]] * abs(xB[i]) for i in range(len(B)))
    print(f"defect ||A F(X_0)|| in the same weights: block part {y0_blk:.3e}, total {y0:.3e} (the tail part is the truncation of the center at J_0 = {Jc}, M_0 = {Mc})")
    print(f"rho {rho} big (J {Jb}, M {Mb}) block (J {Jblk}, M {Mblk}) block size {len(B)} tail size {len(T)}")
    print(f"residual of the embedded center {np.abs(resvec(Lb, vb)).max():.2e}  (rows beyond the center's J are its truncation)")
    print(f"unweighted: return {z(np.zeros(6))[0]:.3e} leakage {z(np.zeros(6))[1]:.3e} ||A_b|| {z(np.zeros(6))[2]:.3e}")
    print("best weights Y,Z,P,E,g,omega:", np.array2string(w, precision=4))
    print(f"weighted: return {ret:.4f}  leakage {leak:.4f}  ||A_b|| {nA:.3e}  rounding of I - A_b J_b {roundoff:.2e}")
    # field-level coupling of the tail columns (Lemma 6): rows of field fr over the diagonal, column of field fc
    dall = np.diag(Jm)
    jlo = max(Jblk // 2 - 2, 2)
    Q = np.zeros((5, 5))
    for ci in range(5):
        cols = [i for i, (f, j, k) in enumerate(Lb.idx) if fidx[i] == ci and jlo <= j <= jlo + 4]
        for ri in range(5):
            rows = np.array([i for i in range(N - 1) if fidx[i] == ri])
            for c in cols:
                col = np.abs(Jm[rows, c] / dall[rows])
                col[rows == c] = 0
                Q[ri, ci] = max(Q[ri, ci], col.sum())
    print("tail coupling Q[row field][column field], fields Y Z P E g, columns j =", jlo, "to", jlo + 4, "(row-diagonal normalised):")
    print(np.array2string(Q, precision=3, suppress_small=True))
    print("spectral radius of Q:", np.abs(np.linalg.eigvals(Q)).max())
    rr = resvec(Lb, vb)
    ctr = max(abs(rr[i]) for i, (f, j, k) in enumerate(Lb.idx) if j < Jc and abs(k - Mb) <= Mc)
    print(f"center residual on rows j < {Jc}, |mu| <= {Mc}: {ctr:.2e}")
    integrity = roundoff < 1e-6 and ctr < 1e-10
    print("integrity (block inverse and center):", "OK" if integrity else "FAILED")
    ok = integrity and (max(ret, leak) < 1 or "--integrity" in sys.argv)
    print("return and leakage:", "both below 1" if max(ret, leak) < 1 else "NOT both below 1 (does not close)")
    print("estimate:", "OK" if ok else "FAILED (a part is >= 1, the block inverse is wrong, or the center is not a solution)")
    return 0 if ok else 1


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--mutate=") and a != "--integrity"]
    mutate = [a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")]
    cmd = args[0]
    if cmd == "start":
        sys.exit(cmd_start(args[1]))
    if cmd == "ladder":
        st = [tuple(int(y) for y in x.split(",")) for x in args[5:]]
        sys.exit(cmd_ladder(args[1], int(args[2]), int(args[3]), args[4], st, mutate))
    if cmd == "estimate":
        sys.exit(cmd_estimate(args[1], int(args[2]), int(args[3]), int(args[4]), int(args[5]), float(args[6]), int(args[7]), int(args[8]), mutate))
    sys.exit("unknown command")
