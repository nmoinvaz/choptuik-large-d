#!/usr/bin/env python3
"""Review of #413: a second enclosure of G_slow^-1 that shares no code with lemma6_jump_M.inv_precond, and its
comparison with inv_precond's on stored B files.

The second enclosure, in exact rational arithmetic (Fraction and FLINT's fmpq_mat), from the stored B alone:
    G_slow is formed here from B's stored balls, exactly: its p rows are B's D rows over xi_a = 67/1000, its c rows are
    B's C rows, its columns the S and C columns (state order [D_mu, S_mu, C_nu], M + 1, M + 1 and M + 2 entries). Each
    entry is a box Gc_ij + Delta_ij with |Re Delta_ij| <= rr_ij and |Im Delta_ij| <= ri_ij, all exact rationals.
    A = Gc^-1 exactly (fmpq_mat on the real form [[Re, -Im], [Im, Re]]).
    a_ij >= |A_ij|, d_ij >= rr_ij + ri_ij >= |Delta_ij|, P = a d, q >= max_i sum_k P_ik, every one rounded up.
    If q < 1: ||A Delta||_inf <= q, so G' = Gc (I + A Delta) is invertible for every G' in the ball, and
    F = G'^-1 - A = -A Delta G'^-1 = -A Delta (A + F), so |F| <= P a + P |F| entrywise. Column j, y = |F_.j|,
    u = P a_.j: ||y||_inf <= ||u||_inf / (1 - q) = Y_j, and y <= u + P y <= u + s Y_j = b with s_i = sum_k P_ik;
    since P >= 0, y <= b gives y <= u + P b (REFINE such steps). So |G'^-1_ij - A_ij| <= r_ij = b_i: a disc of
    centre A_ij (exact) and radius r_ij (rounded up).
What it shares with the code under review: python-flint/FLINT (fmpq_mat here, acb_mat there; no arb or acb arithmetic
on this side's path), the stored B files, and the reading of the state order from the docstring of lemma6_jump_M.py.
The code's G_slow (load_B, slow_fast) is formed only to run inv_precond and to check that it contains this side's.

Checks, per B file: (1) this side's G_slow ball lies inside the code's (each real and imaginary part); (2) the code's
enclosure (inv_precond) and this disc meet in every entry, and so does acb_mat.inv's; (3) the ratio of the largest
radii; (4) the exact inverses of Gc and of K vertices Gc + (+-rr) + i(+-ri) (fmpq_mat) lie in this disc and in both
of the code's enclosures.

Control (--mutate): a copy of inv_precond with one change, run on the same G_slow and judged by checks 2 and 4.
    noeps   X_0 = I, the eps term (the Neumann tail) dropped. With FLINT's R it moves the result by about delta^4, far
            below E's radius, so nothing can see it; --rbits=N rounds R to N bits (any R is allowed), which raises
            delta and shows the term.
    midG    E = I - R mid(G): the enclosure covers mid(G)^-1 only (caught by the vertices, not by the intersection).
    none    the copy unchanged (with --rbits: the crude R alone, which must pass).
--planted runs the control on a seeded point matrix of dyadic entries instead (exact inverse known).

    cd solver/proof && python3 review_413/indep_inv.py [--K=4] B.json [B2.json ..]
    python3 review_413/indep_inv.py --mutate=noeps --rbits=6 B.json
    python3 review_413/indep_inv.py --planted --mutate=noeps --rbits=24
    python3 review_413/indep_inv.py --nan-row=B_M3.json --box=data/A_M_6a_M3_1e-10_in.json [--at=5,6]   a NaN in one S
        row of B through lemma 6a (exit 0: the lemma fails, as it must; 1: rho_6a < 1 is reported)
Exit 0: every check as expected (a mutation caught); 1: a clean check fails; 3: a mutation not caught.
"""
import json
import os
import random
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
PROOF = os.path.dirname(HERE)
BITS = 96               # mantissa bits of the upward-rounded bound quantities
REFINE = 3              # the steps b <- u + P b of disc_enclosure
XIA = Fraction(67, 1000)


# ---------------------------------------------------------------------------------------------------------------- exact side

def ru(x):
    """the dyadic of BITS bits at or above the Fraction x >= 0"""
    if x <= 0:
        assert x == 0
        return Fraction(0)
    p, q = x.numerator, x.denominator
    e = p.bit_length() - q.bit_length() - BITS          # x / 2^e has about BITS bits
    if e >= 0:
        num, den = p, q << e
    else:
        num, den = p << -e, q
    m = -(-num // den)                                  # ceil
    return Fraction(m) * Fraction(2) ** int(e)


def isqrt(n):
    """floor of the square root of the integer n >= 0, by Newton's iteration on integers"""
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def sqrt_ub(x):
    """an upper bound of sqrt(x), x a Fraction >= 0: sqrt(p/q) = sqrt(p q)/q <= ceil(isqrt(p q))/q"""
    p, q = x.numerator, x.denominator
    s = isqrt(p * q)
    if s * s < p * q:
        s += 1
    return ru(Fraction(s, q))


def read_B(path):
    """(M, xia string, B) from a --save-B file: B[i][j] = ((mid_re, rad_re), (mid_im, rad_im)) as exact Fractions of the
    stored decimals. Both stored formats here are [mid, rad] decimal strings; the arb-string format is refused"""
    with open(path) as fh:
        d = json.load(fh)
    cell = d["B"][0][0]
    if not (isinstance(cell[0], list) and len(cell[0]) == 2):
        raise ValueError(f"{path}: not a [mid, rad] file")
    B = [[tuple((Fraction(m), Fraction(r)) for m, r in z) for z in row] for row in d["B"]]
    for row in B:
        for z in row:
            assert all(r >= 0 for _, r in z)
    return int(d["M"]), d["xia"], B


def slow_ball(M, B):
    """G_slow from B, exactly: [(cr, ci, rr, ri)] rows p (D rows / xi_a) then c (C rows), columns S then C"""
    no, ne = M + 1, M + 2
    nd = 2 * no + ne
    assert len(B) == nd
    cols = list(range(no, nd))
    rows = [(r, XIA) for r in range(no)] + [(2 * no + r, Fraction(1)) for r in range(ne)]
    G = []
    for r, s in rows:
        G.append([(B[r][c][0][0] / s, B[r][c][1][0] / s, B[r][c][0][1] / s, B[r][c][1][1] / s) for c in cols])
    return G


def exact_inv(C):
    """the exact inverse of a complex rational matrix C[i][j] = (re, im), by fmpq_mat on its real form"""
    from flint import fmpq, fmpq_mat
    n = len(C)
    q = lambda x: fmpq(x.numerator, x.denominator)  # noqa: E731
    W = [[None] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            a, b = C[i][j]
            W[i][j], W[i][n + j], W[n + i][j], W[n + i][n + j] = q(a), q(-b), q(b), q(a)
    Wi = fmpq_mat(2 * n, 2 * n, [x for row in W for x in row]).inv()
    fr = lambda x: Fraction(int(x.p), int(x.q))  # noqa: E731
    return [[(fr(Wi[i, j]), fr(Wi[n + i, j])) for j in range(n)] for i in range(n)]


def disc_enclosure(G):
    """(A, r, q): A = Gc^-1 exact, r[i][j] the disc radii of the module docstring, q the bound of ||A Delta||; None if
    q < 1 is not met"""
    n = len(G)
    A = exact_inv([[(e[0], e[1]) for e in row] for row in G])
    a = [[sqrt_ub(re * re + im * im) for re, im in row] for row in A]
    d = [[ru(e[2] + e[3]) for e in row] for row in G]
    P = [[ru(sum(a[i][k] * d[k][j] for k in range(n))) for j in range(n)] for i in range(n)]
    s = [ru(sum(row)) for row in P]
    q = max(s)
    if q >= 1:
        return A, None, q
    r = [[None] * n for _ in range(n)]
    for j in range(n):
        u = [ru(sum(P[i][k] * a[k][j] for k in range(n))) for i in range(n)]
        Y = ru(max(u) / (1 - q))
        b = [ru(u[i] + s[i] * Y) for i in range(n)]
        for _ in range(REFINE):                         # y <= b implies y <= u + P b, since P >= 0
            b = [ru(u[i] + sum(P[i][k] * b[k] for k in range(n))) for i in range(n)]
        for i in range(n):
            r[i][j] = b[i]
    return A, r, q


def in_disc(z, c, rad):
    return (z[0] - c[0]) ** 2 + (z[1] - c[1]) ** 2 <= rad * rad


# -------------------------------------------------------------------------------------------------------------- the code's side

def arb_q(a):
    """an arb's midpoint and radius as exact Fractions"""
    m, e = a.mid().man_exp()
    rm, re_ = a.rad().man_exp()
    return Fraction(int(m)) * Fraction(2) ** int(e), Fraction(int(rm)) * Fraction(2) ** int(re_)


def box_q(z):
    """an acb as (cr, ci, rr, ri), exact"""
    (cr, rr), (ci, ri) = arb_q(z.real), arb_q(z.imag)
    return cr, ci, rr, ri


def box_meets_disc(b, c, rad):
    """does the box b = (cr, ci, rr, ri) meet the disc of centre c and radius rad? Exact"""
    dx = max(Fraction(0), abs(c[0] - b[0]) - b[2])
    dy = max(Fraction(0), abs(c[1] - b[1]) - b[3])
    return dx * dx + dy * dy <= rad * rad


def in_box(z, b):
    return abs(z[0] - b[0]) <= b[2] and abs(z[1] - b[1]) <= b[3]


def code_side(path):
    """the code's G_slow (load_B, slow_fast at POST_PREC) and its two enclosures of the inverse"""
    sys.path.insert(0, PROOF)
    import lemma6_jump_M as J
    import validated_int as VI
    from flint import arb, ctx
    ctx.prec = VI.PREC
    sb, V, _ = J.load_B(path)
    ctx.prec = J.POST_PREC
    Gs, _, _, _ = J.slow_fast(int(sb["M"]), V, sb["xia"], arb(1))     # w enters only the fast rows
    Gsi, delta = J.inv_precond(Gs)
    try:
        Gso = Gs.inv()
    except ZeroDivisionError:
        Gso = None
    return J, Gs, Gsi, Gso, delta


def mutant(G, which, rbits=None, steps=3):
    """a copy of inv_precond (888b055c) with one change (which), and R rounded to rbits bits if given"""
    from flint import acb, acb_mat, arb
    n = G.nrows()
    eye = acb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])
    R = G.mid().solve(eye, algorithm="approx").mid()
    if rbits is not None:
        def rnd(x):                                     # the midpoint's mantissa cut to rbits bits (toward 0)
            m, e = (int(v) for v in x.mid().man_exp())
            cut = max(0, abs(m).bit_length() - rbits)
            return (arb((m >> cut) if m >= 0 else -((-m) >> cut)) * arb(2) ** int(e + cut)).mid()
        R = acb_mat([[acb(rnd(R[i, j].real), rnd(R[i, j].imag)) for j in range(n)] for i in range(n)])
    E = eye - R * (G.mid() if which == "midG" else G)
    delta = max(sum((abs(E[i, j]).upper() for j in range(n)), arb(0)).upper() for i in range(n))
    if not bool(delta < 1):
        return None, delta
    eps = (delta / (1 - delta)).upper()
    if which == "noeps":
        X = eye
    else:
        X = acb_mat([[(1 if i == j else 0) + acb(arb(0, eps), arb(0, eps)) for j in range(n)] for i in range(n)])
    for _ in range(steps):
        X = eye + E * X
    return X * R, delta


# ------------------------------------------------------------------------------------------------------------------ runs

def vertices(G, K, seed):
    rng = random.Random(seed)
    out = []
    for _ in range(K):
        out.append([[(e[0] + rng.choice((-1, 1)) * e[2], e[1] + rng.choice((-1, 1)) * e[3]) for e in row] for row in G])
    return out


def adversarial(G, A, boxes):
    """(5) for every entry (i, j), part (Re, Im) and sign: the vertex of G's ball that moves that part of G'^-1_ij
    outward most to first order (the change is -(A Delta A)_ij = -sum_kl A_ik Delta_kl A_lj), its exact column j by
    fmpq_mat.solve, and how far it reaches in each box of boxes (name -> n x n of (cr, ci, rr, ri)): the largest
    |T - centre| / radius, and the number of entries outside (> 1). Exact"""
    from flint import fmpq, fmpq_mat
    n = len(G)
    q = lambda x: fmpq(x.numerator, x.denominator)  # noqa: E731
    reach = {k: Fraction(0) for k in boxes}
    out = {k: 0 for k in boxes}
    for i in range(n):
        for j in range(n):
            for part in (0, 1):
                for sg in (1, -1):
                    W = [[None] * (2 * n) for _ in range(2 * n)]
                    for k in range(n):
                        for l in range(n):
                            a = A[i][k]
                            b = A[l][j]
                            c = (-(a[0] * b[0] - a[1] * b[1]), -(a[0] * b[1] + a[1] * b[0]))     # -A_ik A_lj
                            # part of c (x + i y): Re = x c0 - y c1, Im = x c1 + y c0; take x, y at the corners
                            cx, cy = (c[0], -c[1]) if part == 0 else (c[1], c[0])
                            e = G[k][l]
                            x = e[0] + (e[2] if sg * cx >= 0 else -e[2])
                            y = e[1] + (e[3] if sg * cy >= 0 else -e[3])
                            W[k][l], W[k][n + l], W[n + k][l], W[n + k][n + l] = q(x), q(-y), q(y), q(x)
                    rhs = fmpq_mat(2 * n, 1, [1 if t == j else 0 for t in range(2 * n)])
                    col = fmpq_mat(2 * n, 2 * n, [v for row in W for v in row]).solve(rhs)
                    t = Fraction(int(col[i, 0].p), int(col[i, 0].q)), Fraction(int(col[n + i, 0].p), int(col[n + i, 0].q))
                    for k, bx in boxes.items():
                        b = bx[i][j]
                        for pp in (0, 1):
                            if b[2 + pp] == 0:
                                rr = Fraction(10 ** 9)
                            else:
                                rr = abs(t[pp] - b[pp]) / b[2 + pp]
                            reach[k] = max(reach[k], rr)
                            out[k] += rr > 1
    return reach, out


def judge(name, X, A, r, truths):
    """intersection with the disc in every entry, and every truth inside X; (meets, contains, worst entry)"""
    n = len(A)
    bx = [[box_q(X[i, j]) for j in range(n)] for i in range(n)]
    meets = all(box_meets_disc(bx[i][j], A[i][j], r[i][j]) for i in range(n) for j in range(n))
    inside = {t: all(in_box(T[i][j], bx[i][j]) for i in range(n) for j in range(n)) for t, T in truths}
    # how far out the truths reach: the largest |T - centre| / radius of a real or imaginary part (1 is the edge)
    reach = max(float(abs(T[i][j][p] - bx[i][j][p]) / bx[i][j][2 + p]) if bx[i][j][2 + p] else float("inf")
                for _, T in truths for i in range(n) for j in range(n) for p in (0, 1))
    judge.reach = reach
    return meets, inside, max(max(float(b[2]), float(b[3])) for row in bx for b in row)


def run_file(path, K, mutate, rbits):
    M, xia, B = read_B(path)
    assert xia == "0.067", xia
    G = slow_ball(M, B)
    n = len(G)
    J, Gs, Gsi, Gso, delta = code_side(path)
    print(f"{path}\n   M = {M}: G_slow {n} x {n} (code: {Gs.nrows()} x {Gs.ncols()})")
    # (1) this side's G_slow inside the code's
    sub = all(abs(G[i][j][0] - b[0]) + G[i][j][2] <= b[2] and abs(G[i][j][1] - b[1]) + G[i][j][3] <= b[3]
              for i in range(n) for j in range(n) for b in [box_q(Gs[i, j])])
    gr = max(float(max(e[2], e[3])) for row in G for e in row)
    print(f"   (1) G_slow formed here from B (largest radius {gr:.3e}) lies inside the code's: {sub}")
    A, r, q = disc_enclosure(G)
    if r is None:
        print(f"   second enclosure: q = {float(q):.3e} not below 1")
        return False
    rmax = max(float(x) for row in r for x in row)
    truths = [("Gc^-1", A)] + [(f"vertex {k + 1}", exact_inv(V)) for k, V in enumerate(vertices(G, K, 413))]
    self_ok = all(in_disc(T[i][j], A[i][j], r[i][j]) for _, T in truths[1:] for i in range(n) for j in range(n))
    print(f"   second enclosure: ||A Delta|| <= {float(q):.3e}; largest disc radius {rmax:.3e}; |A| <= "
          f"{max(float(sqrt_ub(re * re + im * im)) for row in A for re, im in row):.3e}; the {K} vertex inverses inside "
          f"its discs: {self_ok}")
    if mutate is not None:
        X, dm = mutant(Gs, mutate, rbits)
        if X is None:
            print(f"   mutant {mutate} (rbits {rbits}): delta {float(dm):.3e} not below 1: not run")
            return None
        meets, inside, xr = judge(mutate, X, A, r, truths)
        meet_old = Gso is None or all(bool(X[i, j].overlaps(Gso[i, j])) for i in range(n) for j in range(n))
        caught = not (meets and all(inside.values()))
        print(f"   mutant {mutate} (R rounded to {rbits} bits): delta {float(dm):.3e}, largest radius {xr:.3e}; meets "
              f"the disc in every entry: {meets}; truths inside: "
              + ", ".join(f"{t} {v}" for t, v in inside.items())
              + f"; overlaps acb_mat.inv's in every entry (the code's own check): {meet_old}")
        if mutate == "none":
            print(f"   COPY UNCHANGED (R rounded to {rbits} bits): {'FAILS' if caught else 'PASSES'}")
            return not caught
        print(f"   MUTATION {mutate}: {'CAUGHT' if caught else 'NOT CAUGHT'}")
        return caught
    ok = True
    for name, X in (("inv_precond", Gsi), ("acb_mat.inv", Gso)):
        if X is None:
            print(f"   {name}: no enclosure (delta {float(delta):.3e})")
            ok &= name != "inv_precond"
            continue
        meets, inside, xr = judge(name, X, A, r, truths)
        ratio = xr / rmax
        print(f"   (2-4) {name}: largest radius {xr:.3e} (ratio to the disc {ratio:.3f}); meets the disc in every entry: "
              f"{meets}; truths inside: " + ", ".join(f"{t} {v}" for t, v in inside.items())
              + f"; the truths reach {judge.reach:.3f} of the radius"
              + (f"; delta {float(delta):.3e}" if name == "inv_precond" else ""))
        ok &= meets and all(inside.values())
    if "adv" in OPTS:
        boxes = {nm: [[box_q(X[i, j]) for j in range(n)] for i in range(n)] for nm, X in (("inv_precond", Gsi),
                                                                                     ("acb_mat.inv", Gso)) if X is not None}
        boxes["disc (as its bounding box)"] = [[(A[i][j][0], A[i][j][1], r[i][j], r[i][j]) for j in range(n)] for i in range(n)]
        reach, out = adversarial(G, A, boxes)
        for nm in boxes:
            print(f"   (5) adversarial vertices ({4 * n * n}, one per entry, part and sign) in {nm}: they reach "
                  f"{float(reach[nm]):.4f} of the radius; parts outside: {out[nm]}")
            ok &= out[nm] == 0
    ok &= sub and self_ok
    print(f"   {'ALL CHECKS PASS' if ok else 'A CHECK FAILS'}")
    return ok


def planted(mutate, rbits, n=13, seed=4130):
    """the control on a seeded point matrix: dyadic entries, its first rows scaled by 16, its last row near the one
    before; the exact inverse by fmpq_mat"""
    from flint import acb, acb_mat, arb, ctx
    ctx.prec = 320
    rng = random.Random(seed)
    S = 1 << 12
    C = [[(Fraction(rng.randint(-S, S), S), Fraction(rng.randint(-S, S), S)) for _ in range(n)] for _ in range(n)]
    for i in range(5):
        C[i] = [(16 * a, 16 * b) for a, b in C[i]]
    C[n - 1] = [(a + Fraction(rng.randint(-S, S), S * S), b) for a, b in C[n - 2]]
    T = exact_inv(C)
    G = acb_mat([[acb(arb(a.numerator) / a.denominator, arb(b.numerator) / b.denominator) for a, b in row] for row in C])
    X, dm = mutant(G, mutate or "none", rbits)
    if X is None:
        print(f"planted: delta {float(dm):.3e} not below 1")
        return None
    inside = all(in_box(T[i][j], box_q(X[i, j])) for i in range(n) for j in range(n))
    worst = max(max(abs(float(T[i][j][0] - box_q(X[i, j])[0])) - float(box_q(X[i, j])[2]),
                    abs(float(T[i][j][1] - box_q(X[i, j])[1])) - float(box_q(X[i, j])[3]))
                for i in range(n) for j in range(n))
    print(f"planted {n} x {n} point matrix, copy {mutate or 'none'}, R rounded to {rbits} bits: delta {float(dm):.3e}; "
          f"exact inverse inside: {inside} (largest excess of |error| over the radius {worst:.3e})")
    return inside


def nan_row(path, box, row, col):
    """a copy of the [mid, rad] B file path with B[row][col]'s real midpoint set to "nan", run through lemma 6a
    (lemma6_jump_M.py --load-B, M = 3 and its box file box); prints its verdict lines. A NaN in one S row of B reaches
    one row of G_fast only, so one row of H; the lemma must then fail (rho_6a not below 1). Returns the run's exit"""
    import subprocess
    import tempfile
    with open(path) as fh:
        d = json.load(fh)
    # the older arb-string format ("[mid +/- rad]"), which load_B reads without man_exp (the [mid, rad] decimal reader
    # refuses a NaN: its inflation statistics call man_exp); the radii are rounded up, so the balls still contain B's
    d["B"] = [[[f"[{m} +/- {r}]" for m, r in z] for z in row_] for row_ in d["B"]]
    d["X"] = [[f"[{m} +/- {r}]" for m, r in z] for z in d["X"]]
    d.pop("balls", None)
    if row is not None:
        d["B"][row][col][0] = "nan"
    fd, tmp = tempfile.mkstemp(suffix=".json", prefix="nan_row_")
    os.close(fd)
    try:
        with open(tmp, "w") as fh:
            json.dump(d, fh)
        p = subprocess.run([sys.executable, "-u", "lemma6_jump_M.py", f"--M={d['M']}", f"--box={box}", f"--load-B={tmp}"],
                           cwd=PROOF, capture_output=True, text=True)
    finally:
        os.remove(tmp)
    lines = [ln for ln in p.stdout.splitlines() if "rho_6a" in ln or "G_slow^-1" in ln or "|H|" in ln or "NOT" in ln]
    print(f"B[{row}][{col}] real part = nan in {os.path.basename(path)} (arb-string copy):" if row is not None
          else f"{os.path.basename(path)} as an arb-string copy, no NaN (the probe's control):")
    for ln in lines:
        print("   " + ln[:300])
    print(f"   exit {p.returncode}" + (f"; stderr: {p.stderr.strip().splitlines()[-1][:200]}" if p.stderr.strip() else ""))
    return p.returncode


OPTS = {}


def main():
    opts = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    OPTS.update(opts)
    files = [a for a in sys.argv[1:] if not a.startswith("--")]
    mutate = opts.get("mutate")
    rbits = int(opts["rbits"]) if "rbits" in opts else None
    if "nan-row" in opts:
        r, c = (None, None) if opts.get("at") == "none" else (int(v) for v in opts.get("at", "5,6").split(","))
        code = nan_row(opts["nan-row"], opts["box"], r, c)
        if r is None:
            print("ARB-STRING COPY " + ("PASSES" if code == 0 else "FAILS"))
            return 0 if code == 0 else 1
        print("NAN ROW " + ("REFUSED (the lemma fails)" if code != 0 else "ACCEPTED: rho_6a < 1 reported with a NaN in B"))
        return 0 if code != 0 else 1
    if "planted" in opts:
        inside = planted(mutate, rbits)
        if inside is None:
            return 1
        if mutate in (None, "none"):
            return 0 if inside else 1
        print(f"MUTATION {mutate}: {'NOT CAUGHT' if inside else 'CAUGHT'}")
        return 3 if inside else 0
    res = [run_file(f, int(opts.get("K", "4")), mutate, rbits) for f in files]
    if mutate in (None,):
        return 0 if all(res) else 1
    return 0 if all(x is True for x in res) else 3


if __name__ == "__main__":
    sys.exit(main())
