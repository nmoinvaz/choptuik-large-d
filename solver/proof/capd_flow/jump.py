#!/usr/bin/env python3
"""Lemma 6a's backward flow along the real axis in capd_flow (#360), and its checks. Exact rational arithmetic (fractions)
for everything that reaches or leaves capd_flow; no code of lemma6_jump_M.py. python-flint is used only by `weights`.

    python3 jump.py start <box.json> <outdir> [--mutate=swap] [--synth=M --both]
        <outdir>/c1.txt: the hull of B1 and sigma(B1) at xi_1 (sigma: mu -> -mu with complex conjugation) as capd_flow's
        start set, in the variables (P, V, c, w), with one derivative column per complex column of u = (psi_S, psi_C).
        <outdir>/hull.json: the stored hull's centre and radii in (D, S, C, w), for the containment check.
        --synth=M --both: a planted start at M harmonics (no box file), both real directions of every column.
    python3 jump.py path <outdir> [--stops=0.14,0.13,...] [--xi1=0.15] [--xia=0.0625]
        <outdir>/path.txt: the real axis from xi_1 down to xi_a, in u = 1/xi^2, with a stop at each xi of --stops.
    python3 jump.py inside <outdir> [--mutate=shrink]
        random points of the stored hull, mapped to (P, V, c, w) in exact rationals, must lie in the start set (exit 0
        if they do; --mutate=shrink halves the set's radii: some point must fall out, exit 0 if it does)

Why one real direction per complex column. For a real path and a fixed real w, the field of lemma6_usys_M is holomorphic
in the complex state y (the labels mu and -mu are separate components, and the equations contain no conjugate). So the
flow map Phi is holomorphic in y, d Phi / d Re y_j = B_j and d Phi / d Im y_j = i B_j, and B_ij = J[2i][col j] + i
J[2i+1][col j] from the column of Re y_j alone. `--both` writes both directions, and `holo` checks the relation on a run.

The change of variables (box_start.py's convert): P = D / xi, V = S / xi^2 - (1 + i mu w) D / xi, c = C - delta_nu0, with
w a state component. The stored hull is a box in (D, S, C, w); the start set is x + C r0 + R, with r0 the hull's radii,
C the Jacobian of the change at the hull's centre, and R the product -i mu dw dD / xi, the only part of the change that is
not linear. So the set contains the image of the hull; it is wider than the image only by R, of order 5e-28 against the
hull's radii of 1e-15 and 1e-14 (the worst case is printed). Rational entries are rounded outward at 70 digits.
"""
import json
import math
import os
import random
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "review_189"))
import stored as S  # noqa: E402
sys.path.insert(0, HERE)
import flow_io as F  # noqa: E402

W0_STR = "1.64389375"
PI_LO = Fraction("3.14159265358979323846264338327950288419716939937510")
PI = (PI_LO, PI_LO + Fraction(1, 10 ** 50))


def opt(k, d=None):
    for a in sys.argv[1:]:
        if a == f"--{k}":
            return "1"
        if a.startswith(f"--{k}="):
            return a.split("=", 1)[1]
    return d


def idiv(a, b):
    return S.imul(a, (1 / b[1], 1 / b[0]))


def pt(x):
    return (Fraction(x), Fraction(x))


def harmonics(M):
    return list(range(-M, M + 1, 2)), list(range(-M - 1, M + 2, 2))


def sigma_index(M):
    odd, even = harmonics(M)
    no, ne = len(odd), len(even)
    return [no - 1 - i for i in range(no)] + [no + no - 1 - i for i in range(no)] \
        + [2 * no + ne - 1 - i for i in range(ne)]


def hull_of(y, M, swap=False):
    """y: nd complex components as (re, im) intervals in [D, S, C] order. The hull of y and sigma(y)"""
    sig = sigma_index(M)
    out = []
    for i, (re, im) in enumerate(y):
        r, m = y[i] if swap else y[sig[i]]
        out.append((S.ihull(re, r), S.ihull(im, (-m[1], -m[0]))))
    return out


def read_box(fn, swap):
    with open(fn) as fh:
        d = json.load(fh)
    M = int(d["M"])
    y = [(S.arb_str(re), S.arb_str(im)) for re, im in d["yX_xi1"]]
    w = S.imul(idiv((2 * PI[0], 2 * PI[1]), pt(Fraction(W0_STR))), (Fraction(d["p"][1]) - Fraction(d["h"]),
                                                                  Fraction(d["p"][1]) + Fraction(d["h"])))
    return M, Fraction(d["xi1"]), hull_of(y, M, swap), w, d


def synth(M, xi1):
    rng = random.Random(360)
    nd = 3 * M + 4
    y = []
    for i in range(nd):
        a = [Fraction(rng.randint(-10 ** 6, 10 ** 6), 10 ** 9) for _ in range(2)]
        y.append(tuple((v - Fraction(1, 10 ** 14), v + Fraction(1, 10 ** 14)) for v in a))
    w = (Fraction(1) - Fraction(1, 10 ** 13), Fraction(1) + Fraction(1, 10 ** 13))
    return M, xi1, y, w


def layout(M):
    """slots of (D, S, C) in the state of capd_flow: the first coordinate index of each complex slot, and mu or nu"""
    odd, even = harmonics(M)
    no, ne = len(odd), len(even)
    return odd, even, no, ne, 2 * (2 * no + ne) + 1


def start_set(M, xi, hull, w):
    """x (intervals), C (sparse real matrix as {(i, j): Fraction}), r0 (radii), the centre values; all in capd_flow's order"""
    odd, even, no, ne, dim = layout(M)
    nc = 2 * no + ne
    cen = [(S.mid(re), S.mid(im)) for re, im in hull]
    rad = [(S.rad(re), S.rad(im)) for re, im in hull]
    w0, rw = S.mid(w), S.rad(w)
    x = [None] * dim
    r0 = [None] * dim
    C = {}
    rem = [Fraction(0)] * dim
    for k in range(nc):
        a, b = cen[k]
        ra, rb = rad[k]
        i = 2 * k
        r0[i], r0[i + 1] = ra, rb
        if k < no:
            x[i], x[i + 1] = pt(a / xi), pt(b / xi)
            C[(i, i)] = 1 / xi
            C[(i + 1, i + 1)] = 1 / xi
        elif k < 2 * no:
            q = k - no
            mu = odd[q]
            ad, bd = cen[q]
            x[i] = pt(a / xi ** 2 - (ad - mu * w0 * bd) / xi)
            x[i + 1] = pt(b / xi ** 2 - (bd + mu * w0 * ad) / xi)
            C[(i, i)] = 1 / xi ** 2
            C[(i + 1, i + 1)] = 1 / xi ** 2
            ip = 2 * q
            C[(i, ip)] = -1 / xi
            C[(i + 1, ip)] = -mu * w0 / xi
            C[(i, ip + 1)] = mu * w0 / xi
            C[(i + 1, ip + 1)] = -1 / xi
            C[(i, dim - 1)] = mu * bd / xi
            C[(i + 1, dim - 1)] = -mu * ad / xi
            dd = max(rad[q])
            rem[i] = rem[i + 1] = abs(mu) * rw * dd / xi
        else:
            n = even[k - 2 * no]
            x[i], x[i + 1] = pt(a - (1 if n == 0 else 0)), pt(b)
            C[(i, i)] = 1
            C[(i + 1, i + 1)] = 1
    x[dim - 1] = pt(w0)
    r0[dim - 1] = rw
    C[(dim - 1, dim - 1)] = Fraction(1)
    for i in range(dim):
        x[i] = (x[i][0] - rem[i], x[i][1] + rem[i])
    return x, C, r0, cen, rad, w0, rw, max(rem)


def tmap(M, xi, y, w):
    """the exact change of variables (D, S, C, w) -> (P, V, c, w), y complex pairs (re, im) of Fractions"""
    odd, even, no, ne, dim = layout(M)
    out = []
    for k in range(no):
        out += [y[k][0] / xi, y[k][1] / xi]
    for q in range(no):
        mu = odd[q]
        ad, bd = y[q]
        out.append(y[no + q][0] / xi ** 2 - (ad - mu * w * bd) / xi)
        out.append(y[no + q][1] / xi ** 2 - (bd + mu * w * ad) / xi)
    for j, n in enumerate(even):
        a, b = y[2 * no + j]
        out += [a - (1 if n == 0 else 0), b]
    return out + [w]


def columns(M, xi, both):
    """derivative start columns {(i, j): value}: T_1 e for the real (and imaginary) direction of each complex column of
    u = (S_mu, C_nu), in the order S ascending then C ascending"""
    odd, even, no, ne, dim = layout(M)
    cols = {}
    j = 0
    for k in list(range(no, 2 * no)) + list(range(2 * no, 2 * no + ne)):
        v = 1 / xi ** 2 if k < 2 * no else Fraction(1)
        cols[(2 * k, j)] = v
        j += 1
        if both:
            cols[(2 * k + 1, j)] = v
            j += 1
    return cols, j


def line(a):
    return S.iv_line(a)


def write_start(outdir, M, xi, hull, w, both, shrink=1):
    x, C, r0, cen, rad, w0, rw, remmax = start_set(M, xi, hull, w)
    odd, even, no, ne, dim = layout(M)
    cols, m = columns(M, xi, both)
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "c1.txt"), "w") as fh:
        fh.write(f"# lemma 6a at M = {M}, xi_1 = {xi}: hull of B1 and sigma(B1) in (P, V, c, w), {m} derivative columns\n")
        fh.write(f"dim {dim}\ncols {m}\n")
        for i in range(dim):
            fh.write(f"x {i} {line(x[i])}\n")
        for (i, j), v in sorted(C.items()):
            fh.write(f"C {i} {j} {line((v, v))}\n")
        for j in range(dim):
            r = r0[j] / shrink
            fh.write(f"r0 {j} {line((-r, r))}\n")
        for (i, j), v in sorted(cols.items()):
            fh.write(f"D {i} {j} {line((v, v))}\n")
    with open(os.path.join(outdir, "hull.json"), "w") as fh:
        json.dump(dict(M=M, xi1=str(xi), cen=[[str(a), str(b)] for a, b in cen], rad=[[str(a), str(b)] for a, b in rad],
                       w=[str(w0), str(rw)], rem=str(remmax), m=m, both=both), fh)
    big = max(max(r) for r in rad)
    print(f"start set: dim {dim}, {m} derivative columns, hull radius up to {float(big):.3e} (D, S, C), w {float(rw):.3e}; "
          f"nonlinear remainder {float(remmax):.3e} ({float(remmax / big):.1e} of the hull's radius)")
    return 0


def inside(outdir):
    with open(os.path.join(outdir, "hull.json")) as fh:
        h = json.load(fh)
    with open(os.path.join(outdir, "c1.txt")) as fh:
        rows = [ln.split() for ln in fh if ln[0] != "#"]
    M, xi = h["M"], Fraction(h["xi1"])
    dim = layout(M)[4]

    def num(s):
        return Fraction(s)
    x = {int(r[1]): (num(r[2]), num(r[3])) for r in rows if r[0] == "x"}
    shrink = opt("mutate") == "shrink"
    r0 = {int(r[1]): num(r[3]) / (2 if shrink else 1) for r in rows if r[0] == "r0"}
    C = {(int(r[1]), int(r[2])): (num(r[3]), num(r[4])) for r in rows if r[0] == "C"}
    rng = random.Random(1)
    bad = 0
    nd = len(h["cen"])
    cen = [(Fraction(a), Fraction(b)) for a, b in h["cen"]]
    rad = [(Fraction(a), Fraction(b)) for a, b in h["rad"]]
    w0, rw = Fraction(h["w"][0]), Fraction(h["w"][1])
    for trial in range(400):
        corner = trial < 100
        pick = (lambda: rng.choice((-1, 1))) if corner else (lambda: Fraction(rng.randint(-1000, 1000), 1000))
        y = [(c[0] + pick() * r[0], c[1] + pick() * r[1]) for c, r in zip(cen, rad)]
        w = w0 + pick() * rw
        img = tmap(M, xi, y, w)
        for i in range(dim):
            lo, hi = x[i]
            for j in range(dim):
                if (i, j) in C:
                    t = (S.imul(C[(i, j)], (-r0[j], r0[j])))
                    lo, hi = lo + t[0], hi + t[1]
            if not lo <= img[i] <= hi:
                bad += 1
                break
    print(f"{400 - bad} of 400 points of the stored hull (100 corners) lie in the start set; {bad} do not")
    if shrink:
        return 0 if bad else 3
    return 0 if not bad else 3


def path(outdir):
    xi1, xia = Fraction(opt("xi1", "0.15")), Fraction(opt("xia", "0.0625"))
    stops = [Fraction(s) for s in opt("stops", "0.14,0.13,0.11,0.09,0.075,0.0625").split(",")]
    xs = [xi1] + stops
    u = [1 / v ** 2 for v in xs]
    lines = ["phi 0 1", "# real axis, u = 1/xi^2, xi = " + ", ".join(str(v) for v in xs)]
    for a, b, v in zip(u, u[1:], stops):
        lines.append(f"real {a.numerator}/{a.denominator} {b.numerator}/{b.denominator} x{float(v)}")
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "path.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


# ---------------------------------------------------------------- complex interval arithmetic in rationals

BITS = 200


def rd(x, up):
    """x (a Fraction) rounded outward to BITS significant bits"""
    if x == 0:
        return x
    e = x.numerator.bit_length() - x.denominator.bit_length()
    sc = Fraction(2) ** (BITS - e)
    v = x * sc
    return Fraction(math.ceil(v) if up else math.floor(v)) / sc


def rdi(a):
    return (rd(a[0], False), rd(a[1], True))


def ineg(a):
    return (-a[1], -a[0])


def cadd(a, b):
    return (S.iadd(a[0], b[0]), S.iadd(a[1], b[1]))


def cmul(a, b):
    return (S.iadd(S.imul(a[0], b[0]), ineg(S.imul(a[1], b[1]))), S.iadd(S.imul(a[0], b[1]), S.imul(a[1], b[0])))


def crd(a):
    return (rdi(a[0]), rdi(a[1]))


def cpt(re, im=0):
    return (pt(re), pt(im))


def abs_up(a):
    """an upper bound of |z| over the box a, in rationals"""
    if opt("abs") == "sum":
        return sum((max(abs(a[q][0]), abs(a[q][1])) for q in (0, 1)), Fraction(0))
    m = max(abs(a[0][0]), abs(a[0][1])) ** 2 + max(abs(a[1][0]), abs(a[1][1])) ** 2
    k = 100
    n = math.ceil(m * 4 ** k)
    r = math.isqrt(n)
    return Fraction(r + (r * r < n), 2 ** k)


def cmat_mul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    out = []
    for i in range(n):
        row = []
        for j in range(p):
            acc = cpt(0)
            for k in range(m):
                acc = cadd(acc, cmul(A[i][k], B[k][j]))
            row.append(crd(acc))
        out.append(row)
    return out


def cmid(a):
    return complex(float(S.mid(a[0])), float(S.mid(a[1])))


def inv_enclosure(G, mutate=None):
    """an enclosure of G'^-1 for every G' in the square interval matrix G (Krawczyk 1969, Rump 2010 section 10): R, a
    point inverse of mid(G), E = I - R G, delta >= ||E||_inf (row sums of |E_ij|), delta < 1. Then X' = (R G')^-1 = I + E' X'
    has ||X' - I||_inf <= delta / (1 - delta) = eps, X' lies in X_0 = I +- eps and in X_(k+1) = I + E X_k, and G'^-1 =
    X' R. Returns (the enclosure, delta); (None, delta) if delta >= 1. mutate=dropE: the correction dropped, X = I"""
    import numpy as np
    n = len(G)
    R = np.linalg.inv(np.array([[cmid(G[i][j]) for j in range(n)] for i in range(n)]))
    Rq = [[cpt(Fraction(R[i, j].real), Fraction(R[i, j].imag)) for j in range(n)] for i in range(n)]
    one = [[cpt(int(i == j)) for j in range(n)] for i in range(n)]
    RG = cmat_mul(Rq, G)
    E = [[crd(cadd(one[i][j], (ineg(RG[i][j][0]), ineg(RG[i][j][1])))) for j in range(n)] for i in range(n)]
    delta = max(sum((abs_up(E[i][j]) for j in range(n)), Fraction(0)) for i in range(n))
    if delta >= 1:
        return None, delta
    eps = delta / (1 - delta)
    X = [[cadd(one[i][j], ((-eps, eps), (-eps, eps))) for j in range(n)] for i in range(n)]
    if mutate == "dropE":
        X = one
    else:
        for _ in range(3):
            EX = cmat_mul(E, X)
            X = [[crd(cadd(one[i][j], EX[i][j])) for j in range(n)] for i in range(n)]
    return cmat_mul(X, Rq), delta


def inv_selftest(mutate=None):
    """planted truth: G = A + [-1e-9, 1e-9] noise for an integer matrix A with an exact rational inverse; every entry of
    A^-1 must lie in the enclosure. --mutate=dropE must lose it"""
    rng = random.Random(7)
    n = 6
    A = [[Fraction(rng.randint(-3, 3) + (4 if i == j else 0)) for j in range(n)] for i in range(n)]
    Ai = [[Fraction(int(i == j)) for j in range(n)] + [Fraction(0)] * 0 for i in range(n)]
    M = [r[:] + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for c in range(n):
        p_ = next(i for i in range(c, n) if M[i][c] != 0)
        M[c], M[p_] = M[p_], M[c]
        M[c] = [v / M[c][c] for v in M[c]]
        for i in range(n):
            if i != c and M[i][c]:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[c])]
    Ai = [r[n:] for r in M]
    e = Fraction(1, 10 ** 9)
    G = [[((A[i][j] - e, A[i][j] + e), (-e, e)) for j in range(n)] for i in range(n)]
    X, delta = inv_enclosure(G, mutate)
    inside = X is not None and all(X[i][j][0][0] <= Ai[i][j] <= X[i][j][0][1] and X[i][j][1][0] <= 0 <= X[i][j][1][1]
                                   for i in range(n) for j in range(n))
    print(f"planted {n} x {n} inverse: delta {float(delta):.3e}; the exact inverse is inside every entry: {inside}")
    if mutate:
        return 0 if not inside else 3
    return 0 if inside else 3


def ncols_u(M):
    odd, even, no, ne, dim = layout(M)
    return no + ne


def cap_complex(M, box, jac, tag, both=False):
    """capd_flow's stop `tag`: the state as complex intervals (P, V, c) with w, and the u-columns as lists of complex
    intervals, one real direction per column (columns j = 0 .. no + ne - 1)"""
    odd, even, no, ne, dim = layout(M)
    nc = 2 * no + ne
    b, J = box[tag], jac[tag]
    y = [(b[2 * k], b[2 * k + 1]) for k in range(nc)]
    cols = [[(J[(2 * k, j)], J[(2 * k + 1, j)]) for k in range(nc)] for j in range(no + ne)]
    return y, cols, b[dim - 1]


def to_stored(M, xi, w, a, state):
    """capd (P, V, c) complex entries a -> stored (D, S, C): D = xi P, S = xi^2 (V + (1 + i mu w) P), C = c (+ 1 at nu = 0
    for a state); intervals, with w the interval of the stop"""
    odd, even, no, ne, dim = layout(M)
    out = [None] * (2 * no + ne)
    for k in range(no):
        out[k] = (S.imul(a[k][0], pt(xi)), S.imul(a[k][1], pt(xi)))
        mu = pt(odd[k])
        mw = S.imul(mu, w)
        re = S.iadd(S.iadd(a[no + k][0], a[k][0]), ineg(S.imul(mw, a[k][1])))
        im = S.iadd(S.iadd(a[no + k][1], a[k][1]), S.imul(mw, a[k][0]))
        out[no + k] = (S.imul(re, pt(xi * xi)), S.imul(im, pt(xi * xi)))
    for j in range(ne):
        re, im = a[2 * no + j]
        if state and even[j] == 0:
            re = S.iadd(re, pt(1))
        out[2 * no + j] = (re, im)
    return out


WIDTH = 2.0


def words(t):
    if t.miss:
        return "miss"
    return "agree" if t.ratio <= WIDTH else "overlap only"


def compare_stored(M, log, tag, bfile):
    """step 5a: capd_flow's state and u-columns at `tag`, in the stored variables, against the stored X and B"""
    box, jac, stops, failed = F.read_log(log)
    if tag not in box or tag not in jac:
        print(f"no stop {tag} in the log" + (f" ({failed})" if failed else ""))
        return 3
    odd, even, no, ne, dim = layout(M)
    nd = 2 * no + ne
    xi = Fraction(tag[1:])  # tags are decimals
    y, cols, w = cap_complex(M, box, jac, tag)
    X = to_stored(M, xi, w, y, True)
    Bc = [to_stored(M, xi, w, c, False) for c in cols]
    with open(bfile) as fh:
        d = json.load(fh)
    tx, tb = F.Tally(), F.Tally()
    for k in range(nd):
        for q, nm in ((0, "re"), (1, "im")):
            tx.add(f"X{k} {nm}", X[k][q], S.midrad(d["X"][k][q]))
    for j in range(no + ne):
        for i in range(nd):
            for q, nm in ((0, "re"), (1, "im")):
                tb.add(f"B{i},{no + j} {nm}", Bc[j][i][q], S.midrad(d["B"][i][no + j][q]))
    for nm, t in (("X", tx), ("B (u-columns)", tb)):
        print(f"{nm}: {t.line()}; {words(t)}")
    allm = tx.miss + tb.miss
    if allm:
        print(f"disjoint: {len(allm)}, first {', '.join(allm[:6])}")
    verdict = "miss" if allm else ("agree" if max(tx.ratio, tb.ratio) <= WIDTH else "overlap only")
    print(f"COMPARE {tag}: {verdict}; w at the stop: radius {float(S.rad(w)):.3e}")
    rec = dict(M=M, tag=tag, verdict=verdict, X=tx.record(), B=tb.record(), log=os.path.basename(log))
    if opt("json"):
        with open(opt("json"), "w") as fh:
            json.dump(rec, fh, indent=1, default=str)
    want = opt("expect", "overlap")
    return 0 if (verdict == "miss") == (want == "miss") else 3


def read_m5(fn):
    """capd_m5 c1mp's log: HBOX (hex) and JACD (decimal) lines"""
    box, jac = {}, {}
    with open(fn) as fh:
        for ln in fh:
            p = ln.split()
            if not p:
                continue
            if p[0] == "HBOX":
                box.setdefault(p[1], {})[int(p[2])] = (Fraction(float.fromhex(p[3])), Fraction(float.fromhex(p[4])))
            elif p[0] == "BOX":
                box.setdefault(p[1], {})[int(p[2])] = (Fraction(p[3]), Fraction(p[4]))
            elif p[0] == "JACD":
                jac.setdefault(p[1], {})[(int(p[2]), int(p[3]))] = (Fraction(p[4]), Fraction(p[5]))
    return box, jac


def known(log, bfile):
    """the known case: capd_m5's #426 log at xia against I184's stored B, read by this file's code (not compare.py). In
    that log (D, S, C) are the variables and every real column is run, so B_ij = J[2i][2j] + i J[2i+1][2j] and, by
    holomorphy, = J[2i+1][2j+1] - i J[2i][2j+1]: four real enclosures per complex entry, as the stored B has"""
    box, jac = read_m5(log)
    b, J = box["xia"], jac["xia"]
    with open(bfile) as fh:
        d = json.load(fh)
    nd = int(len(d["X"]))
    tx, tb = F.Tally(), F.Tally()
    for k in range(nd):
        for q in (0, 1):
            tx.add(f"X{k}{'re' if q == 0 else 'im'}", b[2 * k + q], S.midrad(d["X"][k][q]))
    sgn = -1 if opt("mutate") == "sign" else 1
    for i in range(nd):
        for j in range(nd):
            re, im = S.midrad(d["B"][i][j][0]), S.midrad(d["B"][i][j][1])
            tb.add(f"B{i},{j} re(a)", J[(2 * i, 2 * j)], re)
            tb.add(f"B{i},{j} re(b)", J[(2 * i + 1, 2 * j + 1)], re)
            ia, ib = J[(2 * i + 1, 2 * j)], ineg(J[(2 * i, 2 * j + 1)])
            if sgn < 0:
                ia, ib = ineg(ia), ineg(ib)
            tb.add(f"B{i},{j} im(a)", ia, im)
            tb.add(f"B{i},{j} im(b)", ib, im)
    for nm, t in (("X", tx), ("B", tb)):
        print(f"{nm}: {t.line()}; {words(t)}")
    miss = tx.miss + tb.miss
    n = tx.n + tb.n
    print(f"KNOWN CASE: {n - len(miss)}/{n} overlap, inside {tx.inside + tb.inside}/{n}"
          + (f"; disjoint {', '.join(miss[:6])}" if miss else ""))
    want = opt("expect", "overlap")
    return 0 if (bool(miss) == (want == "miss")) else 3


def holo(M, log, tag):
    """both real directions of every u-column (start --both): J[:, 2s+1] = i J[:, 2s] row by row, every interval pair
    overlapping. --mutate=sign flips the relation: must be disjoint somewhere"""
    box, jac, stops, failed = F.read_log(log)
    odd, even, no, ne, dim = layout(M)
    nc = 2 * no + ne
    J = jac[tag]
    sgn = -1 if opt("mutate") == "sign" else 1
    t = F.Tally()
    for s_ in range(no + ne):
        for k in range(nc):
            a, b = J[(2 * k, 2 * s_)], J[(2 * k + 1, 2 * s_)]
            t.add(f"re row {k} col {s_}", J[(2 * k, 2 * s_ + 1)], ineg(b) if sgn > 0 else b)
            t.add(f"im row {k} col {s_}", J[(2 * k + 1, 2 * s_ + 1)], a if sgn > 0 else ineg(a))
    big = max(float(max(abs(v[0]), abs(v[1]))) for v in J.values())
    print(f"HOLOMORPHY {tag}: {t.line()}; entries up to {big:.2e}")
    ok = not t.miss
    want = opt("mutate") is None
    print(f"VERDICT: {'PASS' if ok == want else 'FAIL'} ({'relation holds' if ok else 'relation fails'}; expected "
          f"{'to hold' if want else 'to fail'})")
    return 0 if ok == want else 3


def rho(M, log, tag, bfile, rfile, wfile):
    """step 5b: rho_6a from capd_flow's G in rational interval arithmetic and an inverse enclosure of this file's own"""
    box, jac, stops, failed = F.read_log(log)
    odd, even, no, ne, dim = layout(M)
    nc = 2 * no + ne
    y, cols, w = cap_complex(M, box, jac, tag)
    n = no + ne
    mut = opt("mutate")
    slow = list(range(no)) + list(range(2 * no, nc))
    fast = list(range(no, 2 * no))
    jcols = list(range(n))
    if mut == "partial":
        extra = [i for i, m in enumerate(odd) if abs(m) >= 3]
        print(f"MUTATION partial: only J_D,1 = 0 assumed, {len(extra)} more columns join u: G_slow is {len(slow)} x "
              f"{n + len(extra)}, not square; beta is not determined; refused")
        return 0
    Gs = [[cols[j][k] for j in jcols] for k in slow]
    Gf = [[cols[j][k] for j in jcols] for k in fast]
    if mut == "Bscale":
        xi = Fraction(opt("xia", "0.0625"))
        five = cpt(5)
        new_cols = []
        for c in cols:
            st = to_stored(M, xi, w, c, False)
            st = [cmul(five, v) if no <= i < 2 * no else v for i, v in enumerate(st)]
            new_cols.append(from_stored(M, xi, w, st))
        Gs = [[new_cols[j][k] for j in jcols] for k in slow]
        Gf = [[new_cols[j][k] for j in jcols] for k in fast]
    if mut and mut.startswith("slowcol"):
        jj = int(mut.split(":")[1])
        fifth = cpt(Fraction(1, 5))
        Gs = [[cmul(fifth, r[c]) if c == jj else r[c] for c in range(n)] for r in Gs]
    if mut and mut.startswith("colscale"):
        jj = int(mut.split(":")[1])
        five = cpt(5)
        Gf = [[cmul(five, r[c]) if c == jj else r[c] for c in range(n)] for r in Gf]
    if mut == "Vscale":
        Gf = [[cmul(cpt(5), v) for v in r] for r in Gf]
    Gi, delta = inv_enclosure(Gs, "dropE" if mut == "dropE" else None)
    if Gi is None:
        print(f"G_slow: ||I - R G_slow|| <= {float(delta):.3e} is not below 1: invertibility not proved")
        return 2
    H = cmat_mul(Gf, Gi)
    with open(wfile) as fh:
        wd = json.load(fh)
    lam_hi = Fraction(wd["Lambda_mid"]) + Fraction(wd["Lambda_rad"])
    lam_lo = Fraction(wd["Lambda_mid"]) - Fraction(wd["Lambda_rad"])
    comps = [tuple(c) for c in wd["comps"]]
    wt = [Fraction(float.fromhex(v)) for v in wd["wts"]]
    cidx = {cp: i for i, cp in enumerate(comps)}
    k0 = wd["k"]
    slow_comps = [("p", m) for m in odd] + [("c", nu) for nu in even]
    kj = [k0 if t == "p" else k0 + 1 for t, _ in slow_comps]
    ws = [wt[cidx[cp]] for cp in slow_comps]
    wv = [wt[cidx[("v", m)]] for m in odd]
    Z = Fraction(wd["Z"])
    rows = []
    for r in range(no):
        acc = sum((abs_up(H[r][j]) * Z ** (kj[j] - k0) / ws[j] for j in range(n)), Fraction(0))
        rows.append(wv[r] * acc)
    top = max(rows)
    hi = lam_hi / (1 - lam_hi) * top
    lo = lam_lo / (1 - lam_lo) * top
    hmax = max(float(abs_up(H[r][j])) for r in range(no) for j in range(n))
    gmax = max(float(abs_up(Gi[i][j])) for i in range(n) for j in range(n))
    grad = max(float(S.rad(Gi[i][j][q])) for i in range(n) for j in range(n) for q in (0, 1))
    ok = hi < 1
    print(f"G_slow^-1: delta {float(delta):.3e}, entries up to {gmax:.4f}, largest radius {grad:.3e}; |H| up to "
          f"{hmax:.4f}; Lambda in [{float(lam_lo):.12f}, {float(lam_hi):.12f}] (shared with the stored proof)")
    print(f"rho_6a = {float(hi):.15f} (upper bound; the same with the lower Lambda {float(lo):.15f}) < 1: {ok}"
          + (f"   [MUTATION {mut}]" if mut else ""))
    with open(rfile) as fh:
        st = json.load(fh)
    sm, sr = st["rho6a_ball"]
    sball = (Fraction(sm) - Fraction(sr), Fraction(sm) + Fraction(sr))
    tol = Fraction(opt("tol", "1e-6"))
    diff = (hi - Fraction(sm)) / Fraction(sm)
    over = abs(diff) <= tol
    print(f"stored rho_6a {float(Fraction(sm)):.15f} (an arb ball of radius {float(Fraction(sr)):.0e} around its own upper "
          f"bound): this one differs by {float(diff):+.2e} relative; within {float(tol):.0e}: {over}")
    rec = dict(M=M, tag=tag, rho_upper=float(hi), rho_upper_exact=str(hi), rho_lower_Lambda=float(lo), ok=ok,
               within_tol_of_stored=over, rel_diff=float(diff), stored=float(Fraction(sm)), H_max=hmax, Gslow_inv_max=gmax, Gslow_inv_radius=grad,
               precond_delta=float(delta), Lambda=[float(lam_lo), float(lam_hi)], mutate=mut, log=os.path.basename(log))
    if opt("json"):
        with open(opt("json"), "w") as fh:
            json.dump(rec, fh, indent=1)
    if mut:
        return 0 if not ok else 3
    return 0 if ok and over else 3


def logcmp(a, b, tag):
    """two capd_flow logs at one stop: every component of the state and of the columns must overlap (expect=miss for a
    mutated run, which must not)"""
    ba, ja = F.read_log(a)[:2]
    bb, jb = F.read_log(b)[:2]
    tx, tj = F.Tally(), F.Tally()
    for i, v in ba[tag].items():
        tx.add(f"x{i}", v, bb[tag][i])
    for k, v in ja[tag].items():
        tj.add(f"J{k}", v, jb[tag][k])
    for nm, t in (("state", tx), ("columns", tj)):
        print(f"{nm}: {t.line()}; {words(t)}")
    miss = tx.miss + tj.miss
    want = opt("expect", "overlap")
    good = bool(miss) == (want == "miss")
    print(f"LOGCMP {tag}: {len(miss)} disjoint of {tx.n + tj.n}; expected {want}: {'PASS' if good else 'FAIL'}")
    return 0 if good else 3


def from_stored(M, xi, w, a):
    """stored (D, S, C) complex entries -> capd (P, V, c) (the inverse of to_stored, for a column: no state shift)"""
    odd, even, no, ne, dim = layout(M)
    out = [None] * (2 * no + ne)
    ix = idiv(pt(1), pt(xi))
    for k in range(no):
        P = (S.imul(a[k][0], ix), S.imul(a[k][1], ix))
        out[k] = P
        mw = S.imul(pt(odd[k]), w)
        re = S.iadd(S.imul(a[no + k][0], pt(1 / (xi * xi))), ineg(S.iadd(P[0], ineg(S.imul(mw, P[1])))))
        im = S.iadd(S.imul(a[no + k][1], pt(1 / (xi * xi))), ineg(S.iadd(P[1], S.imul(mw, P[0]))))
        out[no + k] = (re, im)
    for j in range(ne):
        out[2 * no + j] = a[2 * no + j]
    return out


def proxy(M, bfile, boxfile, outlog):
    """the stored B as a capd_flow log at xia (u-columns only): the input of `rho` whose answer is known, rho_6a =
    0.148046..., so the rho code is checked against the stored value before CAPD's B reaches it"""
    odd, even, no, ne, dim = layout(M)
    nd = 2 * no + ne
    xi = Fraction(opt("xia", "0.0625"))
    with open(bfile) as fh:
        d = json.load(fh)
    w = read_box(boxfile, False)[3]
    lines = []

    def put(key, a):
        lines.append(f"{key} {a[0]} {a[1]}")
    for j in range(no + ne):
        col = [(S.midrad(d["B"][i][no + j if j < no else 2 * no + (j - no)][0]),
                S.midrad(d["B"][i][no + j if j < no else 2 * no + (j - no)][1])) for i in range(nd)]
        cap = from_stored(M, xi, w, col)
        for k in range(nd):
            put(f"JAC xia {2 * k} {j}", cap[k][0])
            put(f"JAC xia {2 * k + 1} {j}", cap[k][1])
    for k in range(2 * nd + 1):
        put(f"BOX xia {k}", w if k == 2 * nd else pt(0))
    with open(outlog, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"proxy log {outlog}: {len(lines)} lines")
    return 0


def weights(box, out):
    """Lambda and the Perron weights of the flat estimate (lemma S and part R of lemma6_sector_M.py): SHARED with the
    stored proof, as is the lemma 6a(7) flat estimate itself. Written to out as exact decimals and float hex"""
    sys.path.insert(0, os.path.join(HERE, ".."))
    from flint import arb, ctx
    import lemma6_common
    lemma6_common.install()
    import lemma6_sector_M as L6SM
    import fixed_point_M as FPM
    with open(box) as fh:
        d = json.load(fh)
    M = int(d["M"])
    FPM.ZEROS[M] = list(d["p"])
    rp, k, bx, xia = opt("rp", "0.075"), int(opt("k", "20")), opt("hbox", "1e-6"), opt("xia", "0.0625")
    ctx.prec = 320
    from decimal import Decimal
    Z = str(Decimal(xia) ** 2)
    St = L6SM.lemma_S_M(M, rp, k, bx, verbose=False)
    R = L6SM.flat_estimate_M(St, Z, diag=False, verbose=False)
    if not (St["ok"] and R["ok"]):
        print("lemma S or the flat estimate failed")
        return 1
    lam = R["lam"]
    rec = dict(M=M, rp=rp, k=k, hbox=bx, xia=xia, Z=Z, Lambda=lam.str(15, radius=True),
               Lambda_mid=str(Fraction(*[int(v) for v in lam.mid().man_exp()[:1]]) * Fraction(2) ** int(lam.mid().man_exp()[1])),
               Lambda_rad=str(Fraction(*[int(v) for v in lam.rad().man_exp()[:1]]) * Fraction(2) ** int(lam.rad().man_exp()[1])),
               comps=[[t, m] for t, m in R["comps"]], wts=[float(v).hex() for v in R["wts"]])
    with open(out, "w") as fh:
        json.dump(rec, fh, indent=1)
    print(f"Lambda = {rec['Lambda']}, {len(rec['wts'])} weights -> {out}")
    return 0


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if args and args[0] == "weights":
        return weights(args[1], args[2])
    if args and args[0] == "compare":                    # compare <M> <log> <tag> <B.json>
        return compare_stored(int(args[1]), *args[2:5])
    if args and args[0] == "proxy":                      # proxy <M> <B.json> <box.json> <out.log>
        return proxy(int(args[1]), *args[2:5])
    if args and args[0] == "logcmp":
        return logcmp(args[1], args[2], args[3])
    if args and args[0] == "known":
        return known(args[1], args[2])
    if args and args[0] == "holo":
        return holo(int(args[1]), args[2], args[3])
    if args and args[0] == "rho":                        # rho <M> <log> <tag> <B.json> <rho.json> <weights.json>
        return rho(int(args[1]), *args[2:7])
    if args and args[0] == "invtest":
        return inv_selftest(opt("mutate"))
    if not args or args[0] not in ("start", "path", "inside"):
        print(__doc__)
        return 2
    if args[0] == "path":
        return path(args[1])
    if args[0] == "inside":
        return inside(args[1])
    if opt("synth"):
        M, xi, hull, w = synth(int(opt("synth")), Fraction("0.15"))
    else:
        M, xi, hull, w, _ = read_box(args[1], opt("mutate") == "swap")
    return write_start(args[-1], M, xi, hull, w, bool(opt("both")))


if __name__ == "__main__":
    sys.exit(main())
