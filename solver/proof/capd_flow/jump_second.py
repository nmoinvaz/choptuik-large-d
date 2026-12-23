#!/usr/bin/env python3
"""A second implementation of the jump bound rho_6a(7) from CAPD's log (#360), in python-flint balls.

It shares no code with jump.py or lemma6_jump_M.py (jump.py works in exact rationals). Run `jump_second.py --help`.

    rho    <run.log> <weights.json> [--tag=x0.0625]
        Reads the JAC lines of one stop. capd_flow's state is (P, V, c, w) and its derivative columns are the 17 real
        directions Re S_mu (8) and Re C_nu (9) of the start set, with the factor 1/xi_1^2 of V = S/xi^2 - ... already in
        them (D rows of c1.txt). So G = d(P, V, c)(xi_a) / d(Re S, Re C): the complex entry of row k, column j is
        JAC[2k][j] + i JAC[2k+1][j], by holomorphy in the unknowns. G_slow = the P rows and c rows (17 x 17), G_fast =
        the V rows (8 x 17). G_slow^-1 is enclosed by a Neumann series around an approximate inverse R (a point
        matrix): E = I - R G_slow, delta = max row sum of |E| (upper bound) < 1, then
        G_slow^-1 in (I + E + ... + E^(m-1) + T) R with every entry of T within delta^m / (1 - delta). Then
        rho = Lambda/(1 - Lambda) max_mu w_v,mu sum_j |H_mu,j| Z^(k_j - k) / w_j, H = G_fast G_slow^-1, k_j - k = 0
        for a P row and 1 for a c row, every |.| and every ratio rounded up.
        --mutate=S5: the S rows of B times 5 (v -> 5 v + 4 (1 + i mu w) p), must make rho >= 1: exit 1.
    start  <hull.json> <c1.txt>   (see its own help below)
        The start set contains the image of the hull under the exact change of variables, in exact rationals.
    weights  <rec.json>
        The flat estimate's weights and Lambda from its formulas (stage 2 of the review).

Exit 0 when the claim holds, 1 when it does not, 2 on a malformed input.
"""
import argparse
import json
import re
import sys
from fractions import Fraction

from flint import acb, acb_mat, arb, ctx, fmpq

PREC = 320
ctx.prec = PREC
KEYS = ("p", "v", "c")


def ball(s):
    """a ball that contains the decimal string s"""
    return arb(s)


def interval(lo, hi):
    return ball(lo).union(ball(hi))


def read_log(path, tag, nc=25):
    jac, box = {}, {}
    steps = None
    done = False
    for ln in open(path):
        t = ln.split()
        if not t:
            continue
        if t[0] == "JAC" and t[1] == tag:
            jac[(int(t[2]), int(t[3]))] = interval(t[4], t[5])
        elif t[0] == "BOX" and t[1] == tag:
            box[int(t[2])] = interval(t[3], t[4])
        elif t[0] == "STOP" and t[1] == tag:
            steps = int(t[3])
        elif t[0] == "EXIT":
            done = t[1] == "0"
    return jac, box, steps, done


def hexw(s):
    return arb(fmpq(*float.fromhex(s).as_integer_ratio()))


def upper_exact(x):
    """an upper bound of the ball x as an exact fraction: (num, den)"""
    u = x.upper()
    m, e = u.mid().man_exp()
    m, e = int(m), int(e)
    return (m * 2 ** e, 1) if e >= 0 else (m, 2 ** (-e))


def decimal_up(x, digits=15):
    """x.upper() rounded up to `digits` decimals, as a string"""
    n, d = upper_exact(x)
    s = 10 ** digits
    q = -((-n * s) // d)
    return f"{q // s}.{q % s:0{digits}d}"


def neumann_inverse(G, m=4):
    """a ball matrix that contains G^-1 for every matrix in the ball matrix G, and delta; or None if delta >= 1"""
    n = G.nrows()
    mid = acb_mat(n, n, [acb(G[i, j].real.mid(), G[i, j].imag.mid()) for i in range(n) for j in range(n)])
    R0 = mid.inv()
    R = acb_mat(n, n, [acb(R0[i, j].real.mid(), R0[i, j].imag.mid()) for i in range(n) for j in range(n)])
    I = acb_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)])
    E = I - R * G
    delta = max((sum((E[i, j].abs_upper() for j in range(n)), arb(0))).upper() for i in range(n))
    if not delta < 1:
        return None, delta
    S, P = I, I
    for _ in range(m - 1):
        P = P * E
        S = S + P
    tau = delta ** m / (1 - delta)
    tau = tau.upper()
    T = acb_mat(n, n, [acb(arb(0, tau), arb(0, tau)) for _ in range(n * n)])
    return (S + T) * R, delta


def cmat(jac, rows, cols, scale=None):
    """complex ball matrix with entry (k, j) = JAC[2k][j] + i JAC[2k + 1][j] for k in rows, j in cols"""
    return acb_mat(len(rows), len(cols), [acb(jac[(2 * k, j)], jac[(2 * k + 1, j)]) for k in rows for j in cols])


def rho_cmd(a):
    w = json.load(open(a.weights))
    M = int(w["M"])
    odd, even = list(range(-M, M + 1, 2)), list(range(-M - 1, M + 2, 2))
    no, ne = len(odd), len(even)
    nc = 2 * no + ne
    comps = [tuple(c) for c in w["comps"]]
    want = [("p", mu) for mu in odd] + [("v", mu) for mu in odd] + [("c", nu) for nu in even]
    if comps != want:
        print("the weights record's labels are not (p, v, c) in ascending order", file=sys.stderr)
        return 2
    wts = [hexw(h) for h in w["wts"]]
    Zf = Fraction(w["Z"])
    Zq = fmpq(Zf.numerator, Zf.denominator)
    Z = arb(Zq)
    lam = arb(fmpq(*[int(t) for t in w["Lambda_mid"].split("/")])) + arb(fmpq(*[int(t) for t in w["Lambda_rad"].split("/")] if "/" in w["Lambda_rad"] else (int(w["Lambda_rad"]), 1)))
    lam = lam.upper()
    jac, box, steps, done = read_log(a.log, a.tag, nc)
    n = no + ne
    if len(jac) != (2 * nc + 1) * n or len(box) != 2 * nc + 1:
        print(f"stop {a.tag}: {len(jac)} JAC entries and {len(box)} BOX entries, not {(2 * nc + 1) * n} and {2 * nc + 1}", file=sys.stderr)
        return 2
    print(f"M = {M}, stop {a.tag}: steps {steps}, run finished with exit 0: {done}")
    slow = list(range(0, no)) + list(range(2 * no, nc))
    fast = list(range(no, 2 * no))
    cols = list(range(n))
    Gs = cmat(jac, slow, cols)
    Gf = cmat(jac, fast, cols)
    if a.mutate == "S5":
        om = box[2 * nc]
        Gf = acb_mat(no, n, [5 * Gf[i, j] + 4 * (1 + acb(0, 1) * odd[i] * om) * Gs[i, j] for i in range(no) for j in cols])
    Ginv, delta = neumann_inverse(Gs)
    print(f"delta = ||I - R G_slow||_inf <= {delta.str(8, radius=False)}")
    if Ginv is None:
        print("G_slow is not proved invertible")
        return 1
    H = Gf * Ginv
    gmax = max(Ginv[i, j].abs_upper().upper() for i in range(n) for j in range(n))
    hmax = max(H[i, j].abs_upper().upper() for i in range(no) for j in range(n))
    grad = max(max(Ginv[i, j].real.rad(), Ginv[i, j].imag.rad()) for i in range(n) for j in range(n))
    print(f"max |G_slow^-1| <= {gmax.str(8, radius=False)}, max radius {grad.str(3, radius=False)}, max |H| <= {hmax.str(8, radius=False)}")
    wp, wv, wc = wts[0:no], wts[no:2 * no], wts[2 * no:]
    wj = wp + wc
    zj = [arb(1)] * no + [Z] * ne
    best = arb(0)
    for mu in range(no):
        s = sum((H[mu, j].abs_upper() * zj[j] / wj[j] for j in range(n)), arb(0))
        best = max(best, (wv[mu] * s).upper())
    rho = (lam / (1 - lam) * best).upper()
    print(f"Lambda <= {decimal_up(lam, 15)}")
    print(f"rho_6a <= {decimal_up(rho, 15)}")
    if a.ref:
        print(f"reference {a.ref}; difference {float(rho.mid()) - float(a.ref):.3e}")
    if not rho < 1:
        print("rho_6a >= 1")
        return 1
    print("rho_6a < 1")
    return 0


def frac(s):
    return Fraction(s)


def read_start(path):
    x, C, r0, D = {}, {}, {}, {}
    for ln in open(path):
        t = ln.split()
        if not t or t[0] == "#" or t[0].startswith("#"):
            continue
        if t[0] == "x":
            x[int(t[1])] = (frac(t[2]), frac(t[3]))
        elif t[0] == "r0":
            r0[int(t[1])] = (frac(t[2]), frac(t[3]))
        elif t[0] == "C":
            C[(int(t[1]), int(t[2]))] = (frac(t[3]), frac(t[4]))
        elif t[0] == "D":
            D[(int(t[1]), int(t[2]))] = (frac(t[3]), frac(t[4]))
    return x, C, r0, D


BALL = re.compile(r"\[\s*(-?[0-9.]+(?:e[+-]?[0-9]+)?)\s*\+/-\s*([0-9.]+(?:e[+-]?[0-9]+)?)\s*\]")


def parse_ball(s):
    m = BALL.fullmatch(s.strip())
    return (frac(m[1]) - frac(m[2]), frac(m[1]) + frac(m[2]))


def b1_cmd(h, b1path, mutate):
    """the hull box contains B1 and its reflection sigma(B1): y_mu -> conj(y_-mu), in every coordinate and in w"""
    b = json.load(open(b1path))
    y = [[parse_ball(z) for z in pair] for pair in b["yX_xi1"]]
    cen = [(frac(p[0]), frac(p[1])) for p in h["cen"]]
    rad = [(frac(p[0]), frac(p[1])) for p in h["rad"]]
    n, bad, worst = len(y), 0, None
    groups = [range(0, 8), range(8, 16), range(16, 25)]
    refl = {}
    for g in groups:
        g = list(g)
        for pos, k in enumerate(g):
            refl[k] = g[len(g) - 1 - pos]
    for k in range(n):
        sk = refl[k]
        re_s, im_s = y[sk]
        if mutate != "noconj":
            im_s = (-im_s[1], -im_s[0])
        for part, boxes in ((0, (y[k][0], re_s)), (1, (y[k][1], im_s))):
            lo = min(bx[0] for bx in boxes)
            hi = max(bx[1] for bx in boxes)
            c, r = (cen[k][part], rad[k][part])
            mg = min(lo - (c - r), (c + r) - hi)
            worst = mg if worst is None else min(worst, mg)
            if mg < 0:
                bad += 1
    # omega: the box of the chart, omega/omega_inf in p1 +- 1e-14, omega_inf = 2 pi / 1.64389375
    winf = 2 * arb.pi() / arb(fmpq(164389375, 10 ** 8))
    p1 = ball(b["p"][1])
    hh = ball(b["h"])
    need_lo, need_hi = (winf * (p1 - hh)).lower(), (winf * (p1 + hh)).upper()
    wc, wr = frac(h["w"][0]), frac(h["w"][1])
    lo_ok = arb(fmpq((wc - wr).numerator, (wc - wr).denominator)) <= need_lo
    hi_ok = need_hi <= arb(fmpq((wc + wr).numerator, (wc + wr).denominator))
    print(f"B1 and sigma(B1) in the hull: {2 * n} real intervals, {bad} outside, smallest margin {float(worst):.3e}; "
          f"omega range contained: {bool(lo_ok and hi_ok)}")
    return bad == 0 and bool(lo_ok and hi_ok)


def start_cmd(a):
    """The start set (x + C r0, x an interval vector) contains the image of the hull under the exact change of variables."""
    h = json.load(open(a.hull))
    x, C, r0, D = read_start(a.c1)
    if (h["M"], len(x), len(r0), len(h["cen"])) != (7, 51, 51, 25):
        print("expects M = 7, 51 coordinates", file=sys.stderr)
        return 2
    xi = frac(h["xi1"])
    wc, wr = frac(h["w"][0]), frac(h["w"][1])
    cen = [(frac(p[0]), frac(p[1])) for p in h["cen"]]
    rad = [(frac(p[0]), frac(p[1])) for p in h["rad"]]
    mus = list(range(-7, 8, 2))
    nus = list(range(-8, 9, 2))
    # the hull's coordinates, in proof order: D (8), S (8), C (9) complex, then w; real part at 2k, imaginary at 2k + 1
    hc = [v for p in cen for v in p] + [wc]
    hr = [v for p in rad for v in p] + [wr]
    # T(centre): (P, V, c, w) with the shift of c, and the exact Jacobian entries J[(i, j)]
    T = [Fraction(0)] * 51
    J = {}
    rem = [Fraction(0)] * 51
    for m, mu in enumerate(mus):
        Dr, Di = hc[2 * m], hc[2 * m + 1]
        Sr, Si = hc[16 + 2 * m], hc[17 + 2 * m]
        T[2 * m], T[2 * m + 1] = Dr / xi, Di / xi
        T[16 + 2 * m] = Sr / xi ** 2 - (Dr - mu * wc * Di) / xi
        T[17 + 2 * m] = Si / xi ** 2 - (Di + mu * wc * Dr) / xi
        J[(2 * m, 2 * m)] = J[(2 * m + 1, 2 * m + 1)] = 1 / xi
        J[(16 + 2 * m, 16 + 2 * m)] = J[(17 + 2 * m, 17 + 2 * m)] = 1 / xi ** 2
        J[(16 + 2 * m, 2 * m)] = J[(17 + 2 * m, 2 * m + 1)] = -1 / xi
        J[(16 + 2 * m, 2 * m + 1)] = mu * wc / xi
        J[(17 + 2 * m, 2 * m)] = -mu * wc / xi
        J[(16 + 2 * m, 50)] = mu * Di / xi
        J[(17 + 2 * m, 50)] = -mu * Dr / xi
        # second-order term -i mu dw dD / xi: real part mu dw dDi / xi, imaginary part -mu dw dDr / xi
        rem[16 + 2 * m] = abs(mu) * wr * hr[2 * m + 1] / xi
        rem[17 + 2 * m] = abs(mu) * wr * hr[2 * m] / xi
    for n, nu in enumerate(nus):
        shift = 0 if a.mutate == "noshift" else (1 if nu == 0 else 0)
        T[32 + 2 * n] = hc[32 + 2 * n] - shift
        T[33 + 2 * n] = hc[33 + 2 * n]
        J[(32 + 2 * n, 32 + 2 * n)] = J[(33 + 2 * n, 33 + 2 * n)] = Fraction(1)
    T[50] = wc
    J[(50, 50)] = Fraction(1)
    if a.mutate == "rem0":
        # the start set built without the remainder: each centre interval loses the width that covers it
        x = {i: (lo + rem[i], hi - rem[i]) for i, (lo, hi) in x.items()}
    bad = 0

    def fail(msg):
        nonlocal bad
        bad += 1
        if bad <= 12:
            print("FAIL", msg)

    # (1) the hull's radii are within r0
    for i in range(51):
        if not (r0[i][0] == -r0[i][1] and hr[i] <= r0[i][1]):
            fail(f"r0[{i}] = {float(r0[i][1])} does not cover the hull radius {float(hr[i])}")
    # (2) the exact Jacobian is inside C, and C has no other entry
    for (i, j), v in J.items():
        if (i, j) not in C or not C[(i, j)][0] <= v <= C[(i, j)][1]:
            fail(f"J[{i},{j}] = {float(v)} is not in C")
    for (i, j), (lo, hi) in C.items():
        if (i, j) not in J and not lo <= 0 <= hi:
            fail(f"C[{i},{j}] lists an entry of the exact Jacobian's zero")
    # (3) x covers T(centre) + remainder in every coordinate
    margin = []
    for i in range(51):
        lo, hi = x[i]
        mg = min(T[i] - rem[i] - lo, hi - (T[i] + rem[i]))
        margin.append(mg)
        if mg < 0:
            fail(f"x[{i}] = [{float(lo)}, {float(hi)}] does not contain T(centre) = {float(T[i])} +- {float(rem[i])}")
    # (4) the initial derivative columns: S_mu (real direction) and C_nu (real direction)
    colmap = list(range(16, 32, 2)) + list(range(32, 50, 2))
    nD = 0
    for (i, jp), (lo, hi) in D.items():
        jj = colmap[jp]
        v = J.get((i, jj), Fraction(0))
        nD += 1
        if not lo <= v <= hi:
            fail(f"D[{i},{jp}] does not contain the exact derivative {float(v)}")
    for (i, jj), v in J.items():
        if jj in colmap and v != 0 and (i, colmap.index(jj)) not in D:
            fail(f"the exact derivative in row {i}, column {jj} is missing from D")
    print(f"{sum(1 for i in range(51) if rem[i] > 0)} coordinates have a remainder (largest {float(max(rem)):.3e}); "
          f"smallest margin of x over T(centre) + remainder {float(min(margin)):.3e}")
    print(f"checked: 51 radii, {len(J)} Jacobian entries against {len(C)} listed, 51 centre intervals, {nD} derivative entries")
    if bad:
        print(f"{bad} failures")
        if a.b1 and a.mutate == "noconj":
            b1_cmd(h, a.b1, a.mutate)
        return 1
    print("the start set contains the image of the hull in all 51 coordinates")
    if a.b1 and not b1_cmd(h, a.b1, a.mutate):
        print("the hull does not contain B1 and its reflection")
        return 1
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rho")
    r.add_argument("log")
    r.add_argument("weights")
    r.add_argument("--tag", default="x0.0625")
    r.add_argument("--mutate", default=None, choices=[None, "S5"])
    r.add_argument("--ref", default=None, help="a value to print the difference to")
    t = sub.add_parser("start")
    t.add_argument("hull")
    t.add_argument("c1")
    t.add_argument("--b1", default=None, help="A_M2_6a_M7_cert015.json: check that the hull contains B1 and sigma(B1) too")
    t.add_argument("--mutate", default=None, choices=[None, "rem0", "noshift", "noconj"])
    a = ap.parse_args()
    if a.cmd == "rho":
        return rho_cmd(a)
    if a.cmd == "start":
        return start_cmd(a)
    return 2


if __name__ == "__main__":
    sys.exit(main())
