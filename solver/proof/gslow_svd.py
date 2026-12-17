#!/usr/bin/env python3
"""Singular values of lemma 6a's G_slow at the midpoint of a stored B (issue #370).

A DIAGNOSTIC, NOT A CERTIFICATE. The singular values, the condition number and the inverse printed here are those of
the midpoint matrix of G_slow, computed in mpmath at 50 digits from arb's exact midpoints: they describe one matrix in
the enclosure and prove nothing about lemma 6a. The rigorous code is lemma6_jump_M.py.

What it does. It loads a backward enclosure B stored by `lemma6_jump_M.py --save-B` with that script's loader
(lemma6_jump_M.load_B, the one --load-B uses, at VI.PREC), forms G = T_a B and its slow block G_slow with
lemma6_jump_M.slow_fast (the code its main runs, at its POST_PREC), and prints, for the midpoint of G_slow (a square
complex matrix of size n = 2M + 3):
  - the singular values (descending) and the condition number sigma_max/sigma_min;
  - the largest |entry| of the midpoint's inverse, with its row (a u-component) and its column (a slow row);
  - for the --top smallest singular values, the slow rows that carry the left singular vector and the u-components that
    carry the right one, as weights |entry|^2 (summing to 1), labeled by field and harmonic and also summed over +-mu;
  - for comparison with the enclosure: the ball inverse that lemma6_jump_M prints ("G_slow^-1 entries <=", arb's
    inv()), here for the reloaded B (a B stored in the older short form, with rounded midpoints, reloads wider than the
    run's B); the same ball inverted by arb's preconditioned solve (solve(I, algorithm="precond")), and by inv()
    after an exact scaling of its rows and columns by powers of two; and delta = || |G_slow - mid| ||_2 in double
    precision: by Weyl's inequality (applied to the Hermitian matrix [[0, A], [A^H, 0]]) every singular value of every
    matrix in the ball lies within delta of the midpoint's;
  - the condition number after its rows, then its columns, are scaled once to unit 2-norm, and the rows' and columns'
    2-norms;
  - with --attribute: arb's inv() bound with the radii of one group of rows or of columns (one field, one |harmonic|)
    set to zero, and with the radii kept in that group only.
Labels. Slow rows: p(mu) = D_mu/xi at xi_a (mu odd, |mu| <= M) and c(nu) = C_nu (nu even, |nu| <= M + 1). Columns
(the free part u of psi(xi1)): S(mu) = psi_S,mu and C(nu) = psi_C,nu. The frequency w enters only T_a's fast rows, so
G_slow does not depend on it: the script passes the stored zero's w (fixed_point_M.ZEROS[M], or --x=A,wf,..).

Acceptance (1 to 3 written before the first real run, 4 and the layout part of 1 before their first run; issue #370):
  1. Planted first. It runs first on every run but --selftest, at the B's M (alone with --planted, at --M). A matrix P =
     U diag(s) V^H of size n with known singular values s (log-spaced from 1e2 down to 1e-3), U and V unitary to 60
     digits, the smallest pair planted on one slow row, p(+M), and one u-component, C(-(M+1)), is embedded in an nd x nd
     B (each slow row of the u-columns divided by the factor that slow_fast applies to it, found by running slow_fast on
     an all-ones B; random entries elsewhere; exact entries, radius 0), written with lemma6_jump_M.enc in the --save-B
     format, and run through the same path as a real B (load_B, slow_fast, midpoint, SVD, inverse, labels).
     Why radius 0: FLINT's acb_mat_mul rounds a product's midpoint to about 4e-8 times its inputs' radius (n >= 9
     here; a 2 x 2 product is exact). The first planted run, before any real run, had radius 1e-6 on every entry of B,
     and that drift (3.9e-14) moved s_min = 1e-3 by 2.4e-11 relative, so this check failed for a reason outside this
     script. On a real B the drift is printed ("midpoint drift": mid(T_a B) against T_a mid(B)).
     Pass: every singular value reproduced to 1e-12 relative; the smallest pair's top row and top column are the
     planted labels with weight >= 0.999; the largest |inverse| entry is 1/s_min to 1e-12 relative, at the planted
     (column, row). --mutate=plant moves one planted singular value (the middle one) by 1e-6 relative after the
     matrix is built (P + 1e-6 s_k u_k v_k^H), and the check must then fail.
     It also compares labels() and slow_fast's split with the state layout of lemma6_usys_M.SysXiM.pack (a state of
     tagged values [D odd asc, S odd asc, C even asc]), which the planted B's construction cannot check, because it
     reads its labels back through the same labels(): the slow rows are the D and C slots, the u-columns the S and C
     slots, every label is its slot's field and harmonic, and slow_fast's row factor is 1/xi_a on p rows and 1 on c
     rows. --mutate=labels (labels() takes the odd harmonics in descending order, in every use) must fail it.
  2. --bound=X: the midpoint's largest |G_slow^-1| entry does not exceed X, the rigorous bound printed by the lemma 6a
     run that stored the B (1.28e3 for I97-macm3's sub-box 1e-16: "G_slow^-1 entries <= 1.28e+03"). The ratio is
     printed. Its control, --mutate=gs, divides the midpoint's smallest singular value by 1e4 after G_slow is formed
     (G_mid - (1 - 1e-4) s_min u v^H), which must make this check fail.
  3. The script exits non-zero when a check fails: 1 the planted check, 2 the bound check, 3 a malformed input, 4 the
     selftest. The exit code names the first failure, in the order the checks run (1, 4, 2).
  4. --selftest (also run before every --B analysis): controls for what a radius-0 planted run never reaches, on a
     planted 13 x 13 ball with exact dyadic midpoints, rows and columns scaled by 2^a 3^b, unequal real and imaginary
     radii. Truths come from mpmath at 50 digits. (a) rad_np's R >= the exact radii rr + ri and within 1e-12 of them;
     (b) weyl_delta equals mpmath's sigma_max(R) to 1e-9 relative; (c) the corner of the ball aligned with the top
     singular pair, and two random corners, move no singular value by more than delta (1 + 1e-9); (d) inv(), the scaled
     inverse and the preconditioned solve, on the radius-0 ball: the bound equals the largest |entry| of mpmath's
     inverse to 1e-12 relative; on the ball: the bound is at least that of the first-order worst corner (chosen from
     the midpoint inverse's largest entry), and for the scaled and the preconditioned ones at most twice it (inv() is a
     ball LU, sound but loose here: no upper bound); the worst corner's inverse must exceed the midpoint's by 1e-10, or
     the fixture is blunt. Mutations: --mutate=scaled (mapped back with dr and dc exchanged; (d) fires), =precond (the
     solution's midpoints in place of its upper bounds; (d) on the ball fires), =weyl (the largest entry of R in place
     of its 2-norm; (b) fires, (c) does not: the aligned corner moves sigma_1 by 0.74 delta only), =weyl_half (delta
     halved; (b) and (c) fire).

    python3 gslow_svd.py --planted [--M=5] [--mutate=plant|labels] [--plant-rad=0]
    python3 gslow_svd.py --selftest [--mutate=scaled|precond|weyl|weyl_half]
    python3 gslow_svd.py --B=<B.json> [--bound=1.28e3] [--x=A,wf,..] [--top=3] [--attribute] [--json=out.json]
                         [--mutate=plant|gs|labels|scaled|precond|weyl|weyl_half]

Reference: H. Weyl, Das asymptotische Verteilungsgesetz der Eigenwerte linearer partieller Differentialgleichungen,
Math. Ann. 71 (1912) 441-479, doi:10.1007/BF01456804 (Weyl's inequality).
"""
import argparse
import json
import math
import os
import sys
import tempfile

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lemma6_jump_M as L6J  # noqa: E402
import lemma6_usys_M as UM  # noqa: E402
import fixed_point_M as FPM  # noqa: E402
import validated_int as VI  # noqa: E402
from flint import arb, acb, acb_mat, ctx  # noqa: E402

DPS = 50                # mpmath digits for the midpoint's SVD and inverse
PLANT_TOL = mp.mpf("1e-12")
PLANT_W = 0.999         # weight of the planted row and column in the smallest singular pair
PLANT_MOVE = mp.mpf("1e-6")
GS_FACTOR = mp.mpf("1e-4")
BALL_N = 13             # size of the selftest's planted ball (n = 2M + 3 at M = 5)
BALL_RHO = 1e-11        # its radii relative to an entry's scale (inv() proves nothing on a wider ball at this scaling)
BALL_TRUTH_TOL = 1e-12  # a bound on the exact ball against mpmath's inverse
BALL_WEYL_TOL = 1e-9    # delta against mpmath's sigma_max(R), and the corners' shifts against delta
BALL_SLACK = 2.0        # a ball bound may exceed the worst corner's inverse by at most this factor
BALL_MIN_GAIN = 1e-10   # the worst corner's inverse must exceed the midpoint's by this much, or the fixture is blunt
LABEL_MUTATION = False  # --mutate=labels: labels() takes the odd harmonics in descending order, in every use


def labels(M, ucols, slow_rows):
    """(field, harmonic) of each slow row and each u-column, from slow_fast's indices into the state
    [D_mu, S_mu, C_nu]"""
    odd, even = UM.harmonics(M)
    if LABEL_MUTATION:
        odd = odd[::-1]
    no = len(odd)

    def lab(i, names):
        if i < no:
            return (names[0], odd[i])
        if i < 2 * no:
            return (names[1], odd[i - no])
        return (names[2], even[i - 2 * no])
    return [lab(i, ("p", "v", "c")) for i in slow_rows], [lab(j, ("D", "S", "C")) for j in ucols]


def fmt(lab):
    return f"{lab[0]}({lab[1]:+d})"


def to_mpf(a):
    """an exact arb (a midpoint) as an mpf"""
    m, e = a.man_exp()
    return mp.ldexp(mp.mpf(int(m)), int(e))


def mid_mp(G):
    A = mp.matrix(G.nrows(), G.ncols())
    for i in range(G.nrows()):
        for j in range(G.ncols()):
            z = G[i, j]
            A[i, j] = mp.mpc(to_mpf(z.real.mid()), to_mpf(z.imag.mid()))
    return A


def rad_np(G):
    """|G - mid(G)| <= R entrywise, in double (rounded up by one part in 1e15)"""
    return np.array([[(float(G[i, j].real.rad()) + float(G[i, j].imag.rad())) * (1 + 1e-15)
                      for j in range(G.ncols())] for i in range(G.nrows())])


def svd_sorted(A):
    """A = U diag(s) V^H with s descending; returns (s, U, Vh, relative reconstruction residual)"""
    U, S, Vh = mp.svd_c(A)
    n = len(S)
    order = sorted(range(n), key=lambda k: -S[k])
    s = [S[k] for k in order]
    U2 = mp.matrix(A.rows, n)
    V2 = mp.matrix(n, A.cols)
    for a, k in enumerate(order):
        for i in range(A.rows):
            U2[i, a] = U[i, k]
        for j in range(A.cols):
            V2[a, j] = Vh[k, j]
    res = mp.mnorm(U2 * mp.diag(s) * V2 - A, 1) / mp.mnorm(A, 1)
    return s, U2, V2, res


def weights_left(U, k):
    return [abs(U[i, k]) ** 2 for i in range(U.rows)]


def weights_right(Vh, k):
    return [abs(Vh[k, j]) ** 2 for j in range(Vh.cols)]


def by_abs_harmonic(wts, labs):
    agg = {}
    for wgt, (f, h) in zip(wts, labs):
        agg[(f, abs(h))] = agg.get((f, abs(h)), 0) + wgt
    return agg


def scaled_cond(A):
    """condition number after scaling rows, then columns, once to unit 2-norm"""
    B = A.copy()
    for i in range(B.rows):
        r = mp.sqrt(sum(abs(B[i, j]) ** 2 for j in range(B.cols)))
        for j in range(B.cols):
            B[i, j] /= r
    for j in range(B.cols):
        c = mp.sqrt(sum(abs(B[i, j]) ** 2 for i in range(B.rows)))
        for i in range(B.rows):
            B[i, j] /= c
    s = svd_sorted(B)[0]
    return s[0] / s[-1]


def ball_inv_max(X):
    """the largest |entry| upper bound of arb's inv() of the ball matrix X, or None if inv() does not prove it"""
    try:
        Y = X.inv()
    except ZeroDivisionError:
        return None
    return max(float(abs(Y[i, j]).upper()) for i in range(Y.nrows()) for j in range(Y.ncols()))


def scaled_ball_inv_max(Gs, mutate=None):
    """arb's inv() after an exact scaling by powers of two, rows then columns to about unit 2-norm (of the midpoint),
    mapped back: G^-1 = D_c (D_r G D_c)^-1 D_r. None if inv() does not prove it"""
    n = Gs.nrows()
    pow2 = lambda x: 2.0 ** -round(math.log2(x))  # noqa: E731
    dr = [pow2(math.sqrt(sum(float(abs(Gs[i, j].mid())) ** 2 for j in range(n)))) for i in range(n)]
    S1 = acb_mat([[Gs[i, j] * dr[i] for j in range(n)] for i in range(n)])
    dc = [pow2(math.sqrt(sum(float(abs(S1[i, j].mid())) ** 2 for i in range(n)))) for j in range(n)]
    S2 = acb_mat([[S1[i, j] * dc[j] for j in range(n)] for i in range(n)])
    try:
        Y = S2.inv()
    except ZeroDivisionError:
        return None
    a, b = (dr, dc) if mutate == "scaled" else (dc, dr)
    return max(float(abs(Y[i, j] * a[i] * b[j]).upper()) for i in range(n) for j in range(n))


def precond_inv_max(Gs, mutate=None):
    """the largest |entry| upper bound of arb's preconditioned solve of G X = I, or None if it does not prove it"""
    n = Gs.nrows()
    try:
        Y = Gs.solve(acb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)]), algorithm="precond")
    except ZeroDivisionError:
        return None
    pick = (lambda z: z.mid()) if mutate == "precond" else (lambda z: z)
    return max(float(abs(pick(Y[i, j])).upper()) for i in range(n) for j in range(n))


def weyl_delta(R, mutate=None):
    """delta = || R ||_2 in double: |E| <= R entrywise gives || E ||_2 <= || |E| ||_2 <= delta"""
    if mutate in ("weyl", "weyl_half"):
        return float(R.max()) if mutate == "weyl" else 0.5 * float(np.linalg.norm(R, 2))
    return float(np.linalg.norm(R, 2))


def attribute(Gs, rowl, coll):
    """arb's inv() bound with the radii of one group of rows (or columns), one field and one |harmonic|, set to zero,
    and with the radii kept in that group only: which groups' widths the inverse bound is sensitive to"""
    n = Gs.nrows()
    out = {}
    for by, labs in (("rows", rowl), ("columns", coll)):
        groups = sorted({(f, abs(h)) for f, h in labs})

        def zeroed(keys):
            def key(i, j):
                f, h = rowl[i] if by == "rows" else coll[j]
                return (f, abs(h))
            return acb_mat([[Gs[i, j].mid() if key(i, j) in keys else Gs[i, j] for j in range(n)] for i in range(n)])
        z = {f"{f}|{h}|": ball_inv_max(zeroed({(f, h)})) for f, h in groups}
        k = {f"{f}|{h}|": ball_inv_max(zeroed(set(groups) - {(f, h)})) for f, h in groups}
        g = lambda v: "not proved" if v is None else f"{v:.3g}"  # noqa: E731
        print(f"  {by}, radii of one group set to 0 -> inv() bound: " + ", ".join(f"{a} {g(v)}" for a, v in z.items()))
        print(f"  {by}, radii kept in one group only -> inv() bound: " + ", ".join(f"{a} {g(v)}" for a, v in k.items()))
        out[by] = {"zeroed": z, "only": k}
    return out


def stored_w(M, x):
    ctx.prec = L6J.POST_PREC
    wf = x.split(",")[1] if x else FPM.ZEROS[M][1]
    return FPM.W0() * arb(wf)


def analyse(M, Gs, ucols, slow_rows, top, mutate=None, quiet=False):
    """the midpoint's SVD, inverse and singular-vector labels; returns a dict (mp numbers kept for the checks)"""
    say = (lambda *a, **k: None) if quiet else print
    n = Gs.nrows()
    rowl, coll = labels(M, ucols, slow_rows)
    A = mid_mp(Gs)
    s, U, Vh, res = svd_sorted(A)
    if mutate == "gs":
        k = n - 1
        for i in range(n):
            for j in range(n):
                A[i, j] -= (1 - GS_FACTOR) * s[k] * U[i, k] * Vh[k, j]
        say(f"[MUTATION gs] the midpoint's smallest singular value divided by {mp.nstr(1 / GS_FACTOR, 3)} after G_slow "
            f"is formed: the bound check must fail")
        s, U, Vh, res = svd_sorted(A)
    Ai = A ** -1
    imax, jmax, vmax = 0, 0, mp.mpf(0)
    for i in range(n):
        for j in range(n):
            if abs(Ai[i, j]) > vmax:
                imax, jmax, vmax = i, j, abs(Ai[i, j])
    out = {"n": n, "s": s, "U": U, "Vh": Vh, "res": res, "inv_max": vmax, "inv_at": (coll[imax], rowl[jmax]),
           "rowl": rowl, "coll": coll, "A": A}
    say(f"midpoint of G_slow ({n} x {n}): SVD residual |U S V^H - A|_1/|A|_1 = {mp.nstr(res, 3)}")
    say("  singular values (descending): " + ", ".join(mp.nstr(x, 6) for x in s))
    say(f"  condition number sigma_max/sigma_min = {mp.nstr(s[0] / s[-1], 6)}; 1/sigma_min = {mp.nstr(1 / s[-1], 6)}")
    say(f"  largest |G_slow^-1| entry of the midpoint = {mp.nstr(vmax, 8)}, at row {fmt(coll[imax])} (a u-component), "
        f"column {fmt(rowl[jmax])} (a slow row)")
    for k in range(n - 1, max(n - 1 - top, -1), -1):
        wl, wr = weights_left(U, k), weights_right(Vh, k)
        out.setdefault("pairs", []).append({"k": k, "sigma": s[k], "rows": wl, "cols": wr})
        say(f"  sigma_{k + 1} = {mp.nstr(s[k], 6)}:")
        for name, wts, labs in (("rows (left vector)", wl, rowl), ("columns (right vector)", wr, coll)):
            idx = sorted(range(n), key=lambda i: -wts[i])
            shown, cum = [], mp.mpf(0)
            for i in idx:
                if cum >= 0.95 or len(shown) >= 8:
                    break
                shown.append(f"{fmt(labs[i])} {mp.nstr(wts[i], 3)}")
                cum += wts[i]
            agg = by_abs_harmonic(wts, labs)
            say(f"    {name}: " + ", ".join(shown) + f"  (these {len(shown)}: {mp.nstr(cum, 3)})")
            say("      summed over +-mu: " + ", ".join(f"{f}|{h}| {mp.nstr(v, 3)}" for (f, h), v in
                                                       sorted(agg.items(), key=lambda t: (t[0][0], t[0][1]))))
    return out


def layout_check(M, ucols, slow_rows, d, xia):
    """labels() and slow_fast's split against the state layout of lemma6_usys_M.SysXiM (its pack, read through none of
    this file's code): the slow rows are the D and C slots, the u-columns the S and C slots, each label is its slot's
    field and harmonic, and the factor slow_fast applies to a slow row is 1/xi_a on a p row and 1 on a c row"""
    sysm = UM.SysXiM(M)
    odd, even = sysm.odd, sysm.even
    Y = sysm.pack({m: ("D", m) for m in odd}, {m: ("S", m) for m in odd}, {k: ("C", k) for k in even}, 0)
    row_name = {"D": "p", "S": "v", "C": "c"}
    split_ok = (list(slow_rows) == [i for i in range(sysm.nd) if Y[i][0] in "DC"]
                and list(ucols) == [j for j in range(sysm.nd) if Y[j][0] in "SC"])
    rowl, coll = labels(M, ucols, slow_rows)
    lab_ok = (rowl == [(row_name[Y[i][0]], Y[i][1]) for i in slow_rows] and coll == [Y[j] for j in ucols])
    inv_xa = 1 / acb(arb(xia))
    fac_ok = all(float(abs(d[a] - (inv_xa if rowl[a][0] == "p" else acb(1))).upper()) < 1e-80 for a in range(len(rowl)))
    return split_ok, lab_ok, fac_ok


def planted(M, mutate, keep=None, seed=370, plant_rad="0"):
    """acceptance 1: a planted G_slow through load_B and slow_fast; returns (reproduced?, a summary dict)"""
    mp.mp.dps = 60
    odd, even = UM.harmonics(M)
    no, ne = len(odd), len(even)
    nd, n = 2 * no + ne, no + ne
    xia = "0.067"
    ctx.prec = L6J.POST_PREC
    w = stored_w(M, None)
    ones = acb_mat([[1] * nd for _ in range(nd)])
    G1, _, ucols, slow_rows = L6J.slow_fast(M, ones, xia, w)
    d = [G1[i, 0] for i in range(n)]            # the factor slow_fast applies to slow row i
    rowl, coll = labels(M, ucols, slow_rows)
    split_ok, lab_map_ok, fac_ok = layout_check(M, ucols, slow_rows, d, xia)
    i0, j0 = rowl.index(("p", M)), coll.index(("C", -(M + 1)))
    rng = np.random.default_rng(seed)
    s = [mp.mpf(10) ** (mp.mpf(2) - mp.mpf(5) * k / (n - 1)) for k in range(n)]

    def unitary(at):
        """a random n x n unitary whose last column is the unit vector at row `at`"""
        R = mp.matrix(n - 1, n - 1)
        for a in range(n - 1):
            for b in range(n - 1):
                R[a, b] = mp.mpc(rng.standard_normal(), rng.standard_normal())
        Q, _ = mp.qr(R)
        Uu = mp.matrix(n, n)
        for a, i in enumerate([i for i in range(n) if i != at]):
            for b in range(n - 1):
                Uu[i, b] = Q[a, b]
        Uu[at, n - 1] = 1
        return Uu
    U, V = unitary(i0), unitary(j0)
    P = U * mp.diag(s) * V.H
    if mutate == "plant":
        k = n // 2
        for i in range(n):
            for j in range(n):
                P[i, j] += PLANT_MOVE * s[k] * U[i, k] * mp.conj(V[j, k])
        print(f"[MUTATION plant] sigma_{k + 1} = {mp.nstr(s[k], 6)} moved by {mp.nstr(PLANT_MOVE, 2)} relative after "
              f"the matrix is built: the planted check must fail")
    rad = arb(plant_rad)

    def ball(x):
        return arb(x.mid(), rad)
    Bm = [[acb(ball(arb(rng.standard_normal())), ball(arb(rng.standard_normal()))) for _ in range(nd)]
          for _ in range(nd)]
    for a, i in enumerate(slow_rows):
        for b, j in enumerate(ucols):
            z = acb(arb(mp.nstr(P[a, b].real, 70)), arb(mp.nstr(P[a, b].imag, 70))) / d[a]
            Bm[i][j] = acb(ball(z.real), ball(z.imag))
    sb = {"M": M, "xi1": "planted", "xia": xia, "steps": 0, "sec": 0.0, "balls": L6J.EXACT,
          "X": [L6J.enc(acb(0)) for _ in range(nd)], "B": [[L6J.enc(Bm[i][j]) for j in range(nd)] for i in range(nd)]}
    fd, path = tempfile.mkstemp(suffix=".json", prefix="gslow_planted_")
    with os.fdopen(fd, "w") as fh:
        json.dump(sb, fh)
    try:
        ctx.prec = VI.PREC
        _, Vb, _ = L6J.load_B(path)
    finally:
        if keep:
            os.replace(path, keep)
        else:
            os.remove(path)
    ctx.prec = L6J.POST_PREC
    Gs, _, uc2, sr2 = L6J.slow_fast(M, Vb, xia, w)
    mp.mp.dps = DPS
    r = analyse(M, Gs, uc2, sr2, 1, quiet=True)
    errs = [abs(r["s"][k] - s[k]) / s[k] for k in range(n)]
    e = max(errs)
    pair = r["pairs"][0]
    top_row = max(range(n), key=lambda i: pair["rows"][i])
    top_col = max(range(n), key=lambda i: pair["cols"][i])
    inv_err = abs(r["inv_max"] * s[-1] - 1)
    ok_s = e <= PLANT_TOL
    ok_lab = (r["rowl"][top_row] == ("p", M) and pair["rows"][top_row] >= PLANT_W
              and r["coll"][top_col] == ("C", -(M + 1)) and pair["cols"][top_col] >= PLANT_W)
    ok_inv = inv_err <= PLANT_TOL and r["inv_at"] == (("C", -(M + 1)), ("p", M))
    print(f"PLANTED (M = {M}, {n} x {n}, s = 1e2 .. 1e-3, smallest pair on row p({M:+d}) and column C({-(M + 1):+d}), "
          f"B radius {plant_rad}, through load_B and slow_fast):")
    print(f"  singular values: max relative error {mp.nstr(e, 3)} (sigma_{errs.index(e) + 1}; tolerance "
          f"{mp.nstr(PLANT_TOL, 1)}): {'OK' if ok_s else 'FAIL'}")
    print(f"  smallest pair: top row {fmt(r['rowl'][top_row])} weight {mp.nstr(pair['rows'][top_row], 12)}, top column "
          f"{fmt(r['coll'][top_col])} weight {mp.nstr(pair['cols'][top_col], 12)}: {'OK' if ok_lab else 'FAIL'}")
    print(f"  largest |inverse| entry {mp.nstr(r['inv_max'], 12)} at {fmt(r['inv_at'][0])}, {fmt(r['inv_at'][1])}; "
          f"|value s_min - 1| = {mp.nstr(inv_err, 3)}: {'OK' if ok_inv else 'FAIL'}")
    ok_layout = split_ok and lab_map_ok and fac_ok
    print(f"  layout against lemma6_usys_M.SysXiM.pack [D, S, C]: slow rows = D and C slots, u-columns = S and C "
          f"slots: {'OK' if split_ok else 'FAIL'}; labels = the slots' fields and harmonics: "
          f"{'OK' if lab_map_ok else 'FAIL'}; slow_fast's row factors 1/xi_a (p), 1 (c): {'OK' if fac_ok else 'FAIL'}")
    ok = ok_s and ok_lab and ok_inv and ok_layout
    print("PLANTED CHECK " + ("PASSED" if ok else "FAILED")
          + (f"   [MUTATION {mutate}]" if mutate in ("plant", "labels") else ""))
    return ok, {"max_rel_err": mp.nstr(e, 6), "labels_ok": ok_lab, "inv_rel_err": mp.nstr(inv_err, 6),
                "layout_ok": ok_layout, "ok": ok}


def ball_fixture(n, rho, seed=3703):
    """acceptance 4's planted ball: n x n, exact dyadic midpoints k/1024 (|k| <= 1024) with row i scaled by r_i and
    column j by c_j (products of a power of 2 and of 3), real and imaginary radii of unequal size, about rho times an
    entry's scale. Returns (G, rr, ri): the acb_mat and the radii read back from its entries as mp matrices"""
    rng = np.random.default_rng(seed)
    ctx.prec = L6J.POST_PREC

    def scale():
        return arb(2) ** int(rng.integers(-12, 13)) * arb(3) ** int(rng.integers(0, 7))
    r, c = [scale() for _ in range(n)], [scale() for _ in range(n)]

    def part(s):
        return arb(arb(int(rng.integers(-1024, 1025))) / 1024 * s, arb(float(rho * rng.uniform(0.1, 1.0))) * s)
    G = acb_mat([[acb(part(r[i] * c[j]), part(r[i] * c[j])) for j in range(n)] for i in range(n)])
    rr, ri = mp.matrix(n, n), mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            rr[i, j], ri[i, j] = to_mpf(G[i, j].real.rad()), to_mpf(G[i, j].imag.rad())
    return G, rr, ri


def corner(A, rr, ri, sre, sim):
    """the matrix mid + sre * rr + i sim * ri (entrywise signs sre, sim), a member of the ball"""
    n = A.rows
    return mp.matrix([[A[i, j] + mp.mpc(sre[i][j] * rr[i, j], sim[i][j] * ri[i, j]) for j in range(n)]
                      for i in range(n)])


def max_abs(X):
    return max(abs(X[i, j]) for i in range(X.rows) for j in range(X.cols))


def sgn(x):
    return 1 if x >= 0 else -1


def ball_controls(mutate=None):
    """acceptance 4: the quantities of a real run that its radius-0 planted check never reaches (rad_np, Weyl's delta,
    the inverse bounds of inv(), of the scaled inverse and of the preconditioned solve), on a planted ball, against
    mpmath"""
    mp.mp.dps = DPS
    n = BALL_N
    G, rr, ri = ball_fixture(n, BALL_RHO)
    A = mid_mp(G)
    G0 = acb_mat([[G[i, j].mid() for j in range(n)] for i in range(n)])
    out, oks = {}, []

    def line(name, ok, text):
        oks.append(ok)
        out[name] = ok
        print(f"  {name}: {text}: {'OK' if ok else 'FAIL'}")
    print(f"SELFTEST (a planted {n} x {n} ball, radii about {BALL_RHO:g} of an entry's scale, rows and columns "
          f"scaled by 2^a 3^b, |a| <= 12, 0 <= b <= 6; truths from mpmath at {DPS} digits):")
    R = rad_np(G)
    Rt = mp.matrix([[rr[i, j] + ri[i, j] for j in range(n)] for i in range(n)])
    lo = all(mp.mpf(R[i, j]) >= Rt[i, j] for i in range(n) for j in range(n))
    hi = max(mp.mpf(R[i, j]) / Rt[i, j] for i in range(n) for j in range(n)) - 1
    line("rad_np", lo and hi <= BALL_TRUTH_TOL, f"R >= the exact radii rr + ri, and at most {mp.nstr(hi, 2)} above "
         f"(tolerance {BALL_TRUTH_TOL:g})")
    delta = weyl_delta(R, mutate)
    sv = mp.svd_r(Rt, compute_uv=False)
    sig_R = max(sv[k] for k in range(n))
    d_err = abs(delta / sig_R - 1)
    line("weyl delta", d_err <= BALL_WEYL_TOL, f"delta {delta:.6e} against mpmath's sigma_max(R) "
         f"{mp.nstr(sig_R, 8)}, relative difference {mp.nstr(d_err, 2)} (tolerance {BALL_WEYL_TOL:g})")
    s, U, Vh, _ = svd_sorted(A)
    w = [[mp.conj(U[i, 0]) * mp.conj(Vh[0, j]) for j in range(n)] for i in range(n)]
    corners = [("aligned", corner(A, rr, ri, [[sgn(w[i][j].real) for j in range(n)] for i in range(n)],
                                 [[-sgn(w[i][j].imag) for j in range(n)] for i in range(n)]))]
    rng = np.random.default_rng(3704)
    for k in range(2):
        corners.append((f"random {k + 1}", corner(A, rr, ri, rng.choice([-1, 1], (n, n)).tolist(),
                                                  rng.choice([-1, 1], (n, n)).tolist())))
    shifts = {}
    for name, C in corners:
        sC = svd_sorted(C)[0]
        shifts[name] = max(abs(sC[k] - s[k]) for k in range(n))
    worst = max(shifts.values())
    line("weyl corners", worst <= delta * (1 + BALL_WEYL_TOL),
         "largest |sigma_k(corner) - sigma_k(mid)|: " + ", ".join(f"{k} {mp.nstr(v, 3)}" for k, v in shifts.items())
         + f" against delta {delta:.3e} (ratio {mp.nstr(worst / delta, 3)})")
    Ai = A ** -1
    t0 = max_abs(Ai)
    i0, j0 = max(((i, j) for i in range(n) for j in range(n)), key=lambda t: abs(Ai[t[0], t[1]]))
    ph = Ai[i0, j0] / abs(Ai[i0, j0])
    # d(G^-1)_{i0 j0} = -sum_kl Ai[i0, k] dG[k, l] Ai[l, j0]: the signs that raise its modulus most to first order
    t = [[mp.conj(ph) * Ai[i0, k] * Ai[l, j0] for l in range(n)] for k in range(n)]
    Cw = corner(A, rr, ri, [[-sgn(t[k][l].real) for l in range(n)] for k in range(n)],
                [[sgn(t[k][l].imag) for l in range(n)] for k in range(n)])
    tw = max_abs(Cw ** -1)
    gain = tw / t0 - 1
    line("fixture", gain >= BALL_MIN_GAIN, f"first-order worst corner's largest inverse entry {mp.nstr(tw, 10)} "
         f"exceeds the midpoint's {mp.nstr(t0, 10)} by {mp.nstr(gain, 3)} (at least {BALL_MIN_GAIN:g}, or the checks "
         f"below are blunt)")
    # arb's inv() is a ball LU: sound but loose on this ball (why the scaled inverse exists), so it gets no slack bound
    for name, fn, slack in (("inv()", ball_inv_max, None),
                            ("scaled inverse", lambda X: scaled_ball_inv_max(X, mutate), BALL_SLACK),
                            ("precond solve", lambda X: precond_inv_max(X, mutate), BALL_SLACK)):
        b0, b1 = fn(G0), fn(G)
        e0 = None if b0 is None else abs(b0 / t0 - 1)
        line(f"{name}, radius 0", e0 is not None and e0 <= BALL_TRUTH_TOL,
             f"bound {'not proved' if b0 is None else f'{b0:.10e}'} against mpmath's largest inverse entry "
             f"{mp.nstr(t0, 10)} (tolerance {BALL_TRUTH_TOL:g})")
        ok1 = b1 is not None and b1 >= tw * (1 - BALL_TRUTH_TOL) and (slack is None or b1 <= slack * tw)
        line(f"{name}, ball", ok1, f"bound {'not proved' if b1 is None else f'{b1:.10e}'}, at least the worst "
             f"corner's inverse {mp.nstr(tw, 10)}" + ("" if slack is None else f" and at most {slack:g} times it"))
        out[f"{name}_bounds"] = [b0, b1]
    ok = all(oks)
    muted = mutate in ("scaled", "precond", "weyl", "weyl_half")
    print("SELFTEST " + ("PASSED" if ok else "FAILED") + (f"   [MUTATION {mutate}]" if muted else ""))
    return ok, {"checks": out, "ok": ok}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--B", help="a B file written by lemma6_jump_M.py --save-B")
    ap.add_argument("--planted", action="store_true", help="only the planted check (at --M)")
    ap.add_argument("--selftest", action="store_true", help="only the controls of the ball quantities (planted ball)")
    ap.add_argument("--M", type=int, default=5)
    ap.add_argument("--x", help="the centre A,wf,.. whose w is passed (G_slow does not depend on it)")
    ap.add_argument("--bound", type=float, help="the rigorous |G_slow^-1| bound of the run that stored B")
    ap.add_argument("--top", type=int, default=3, help="how many of the smallest singular pairs to label")
    ap.add_argument("--json", help="write the results here")
    ap.add_argument("--keep-planted", help="keep the planted B file here")
    ap.add_argument("--plant-rad", default="0", help="radius of the planted B's entries (0; 1e-6 shows the drift)")
    ap.add_argument("--attribute", action="store_true",
                    help="inv() bounds with the radii of one group of rows or columns set to 0, or kept alone")
    ap.add_argument("--mutate", choices=["plant", "gs", "labels", "scaled", "precond", "weyl", "weyl_half"])
    a = ap.parse_args()
    mp.mp.dps = DPS
    if not a.planted and not a.B and not a.selftest:
        ap.error("give --B=<file>, --planted or --selftest")
    global LABEL_MUTATION
    LABEL_MUTATION = a.mutate == "labels"
    sb = None
    if a.B:
        with open(a.B) as fh:
            sb = json.load(fh)
        try:
            M = int(sb["M"])
            nd = len(sb["B"])
            odd, even = UM.harmonics(M)
            assert nd == 2 * len(odd) + len(even) and all(len(row) == nd for row in sb["B"])
        except (KeyError, AssertionError, TypeError, ValueError):
            print(f"{a.B}: not a lemma 6a B file of a consistent size")
            return 3
    else:
        M = a.M
    print(f"gslow_svd.py: DIAGNOSTIC, NOT A CERTIFICATE (the midpoint of G_slow only). python-flint/FLINT versions: "
          f"{__import__('flint').__version__}/{__import__('flint').__FLINT_VERSION__}, mpmath {mp.__version__}")
    result = {"M": M, "mutate": a.mutate}
    rc = 0
    if a.planted or a.B:
        ok_p, rep_p = planted(M, a.mutate, keep=a.keep_planted, plant_rad=a.plant_rad)
        mp.mp.dps = DPS
        result["planted"] = rep_p
        rc = 0 if ok_p else 1
    if a.selftest or a.B:
        ok_t, rep_t = ball_controls(a.mutate)
        mp.mp.dps = DPS
        result["selftest"] = rep_t
        if not ok_t and rc == 0:
            rc = 4
    if a.B:
        short = not isinstance(sb["B"][0][0][0], list)
        ctx.prec = VI.PREC
        _, V, _ = L6J.load_B(a.B)
        ctx.prec = L6J.POST_PREC
        w = stored_w(M, a.x)
        Gs, _, ucols, slow_rows = L6J.slow_fast(M, V, sb["xia"], w)
        if Gs.nrows() != Gs.ncols():
            print(f"G_slow is {Gs.nrows()} x {Gs.ncols()}: not square")
            return 3
        rB = max(VI.rad_of(V[i, j]) for i in range(nd) for j in range(nd))
        print(f"\nB = {a.B}: M = {M}, xi1 = {sb['xi1']}, xi_a = {sb['xia']}, {sb['steps']} steps, "
              f"{'older short form (rounded midpoints)' if short else 'exact form'}; max radius of B {rB:.2e}")
        gb = ball_inv_max(Gs)
        print("ball inverse of the reloaded G_slow (arb's inv(), lemma6_jump_M's bound): "
              + (f"G_slow^-1 entries <= {gb:.6e}" if gb is not None else "not proved"))
        gp = precond_inv_max(Gs, a.mutate)
        print("the same ball inverted by arb's preconditioned solve (solve(I, algorithm='precond'), for comparison; "
              "lemma6_jump_M uses inv()): " + (f"entries <= {gp:.6e}" if gp is not None else "not proved"))
        gsc = scaled_ball_inv_max(Gs, a.mutate)
        print("the same ball scaled exactly by powers of two (rows, then columns, to about unit 2-norm), inverted by "
              "inv() and scaled back: " + (f"entries <= {gsc:.6e}" if gsc is not None else "not proved"))
        R = rad_np(Gs)
        delta = weyl_delta(R, a.mutate)
        print(f"max radius of G_slow {R.max():.2e}; Weyl radius delta = || |G_slow - mid| ||_2 <= {delta:.3e}")
        Gm, _, _, _ = L6J.slow_fast(M, V.mid(), sb["xia"], w)
        drift = max(float(abs(Gs[i, j].mid() - Gm[i, j].mid()).upper()) for i in range(Gs.nrows())
                    for j in range(Gs.ncols()))
        print(f"midpoint drift: max |mid(T_a B) - mid(T_a mid(B))| over G_slow = {drift:.2e} (arb's midpoint rounding "
              f"in the ball product; the analysis below is of mid(T_a B))")
        r = analyse(M, Gs, ucols, slow_rows, a.top, a.mutate)
        smin = float(r["s"][-1])
        if smin > delta:
            tail = f"; every matrix in the ball has |G^-1|_2 <= 1/(sigma_min - delta) = {1 / (smin - delta):.4e}"
        else:
            tail = "; delta >= sigma_min: Weyl's bound does not exclude a singular matrix in the ball"
        print(f"  sigma_min/delta = {smin / delta:.3e}" + tail)
        A = r["A"]
        rn = [mp.sqrt(sum(abs(A[i, j]) ** 2 for j in range(A.cols))) for i in range(A.rows)]
        cn = [mp.sqrt(sum(abs(A[i, j]) ** 2 for i in range(A.rows))) for j in range(A.cols)]
        print("  row 2-norms: " + ", ".join(f"{fmt(l)} {mp.nstr(v, 3)}" for l, v in zip(r["rowl"], rn)))
        print("  column 2-norms: " + ", ".join(f"{fmt(l)} {mp.nstr(v, 3)}" for l, v in zip(r["coll"], cn)))
        sc = scaled_cond(A)
        print(f"  condition number after scaling rows, then columns, to unit 2-norm: {mp.nstr(sc, 6)}")
        if a.attribute:
            print("attribution of arb's inv() bound to the widths of groups of rows and columns (field, |harmonic|):")
            result["attribution"] = attribute(Gs, r["rowl"], r["coll"])
        result.update({"B": a.B, "xi1": sb["xi1"], "xia": sb["xia"], "short_form": short, "B_max_rad": rB,
                       "drift": drift, "ball_inv_max": gb, "ball_inv_precond_max": gp, "ball_inv_scaled_max": gsc,
                       "delta": delta,
                       "sigma": [mp.nstr(x, 15) for x in r["s"]],
                       "cond": mp.nstr(r["s"][0] / r["s"][-1], 10), "cond_scaled": mp.nstr(sc, 10),
                       "inv_max": mp.nstr(r["inv_max"], 15), "inv_at": [fmt(r["inv_at"][0]), fmt(r["inv_at"][1])],
                       "row_norms": {fmt(l): mp.nstr(v, 8) for l, v in zip(r["rowl"], rn)},
                       "col_norms": {fmt(l): mp.nstr(v, 8) for l, v in zip(r["coll"], cn)},
                       "smallest": [{"k": p["k"] + 1, "sigma": mp.nstr(p["sigma"], 15),
                                     "rows": {fmt(l): mp.nstr(v, 6) for l, v in zip(r["rowl"], p["rows"])},
                                     "cols": {fmt(l): mp.nstr(v, 6) for l, v in zip(r["coll"], p["cols"])}}
                                    for p in r["pairs"]]})
        if a.bound is not None:
            ratio = r["inv_max"] / a.bound
            ok_b = r["inv_max"] <= a.bound
            print(f"BOUND CHECK: midpoint's largest |G_slow^-1| entry {mp.nstr(r['inv_max'], 8)} <= {a.bound:g} (the "
                  f"run's rigorous bound): {ok_b}; ratio {mp.nstr(ratio, 6)}"
                  + (f"   [MUTATION {a.mutate}]" if a.mutate == "gs" else ""))
            result.update({"bound": a.bound, "bound_ratio": mp.nstr(ratio, 10), "bound_ok": ok_b})
            if not ok_b and rc == 0:
                rc = 2
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(result, fh, indent=1)
    print(f"exit {rc}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
