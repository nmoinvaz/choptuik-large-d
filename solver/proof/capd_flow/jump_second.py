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

from flint import acb, acb_mat, arb, ctx, fmpq

PREC = 320
ctx.prec = PREC
KEYS = ("p", "v", "c")


def ball(s):
    """a ball that contains the decimal string s"""
    return arb(s)


def interval(lo, hi):
    return ball(lo).union(ball(hi))


def read_log(path, tag):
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
    comps = [tuple(c) for c in w["comps"]]
    want = [("p", mu) for mu in range(-7, 8, 2)] + [("v", mu) for mu in range(-7, 8, 2)] + [("c", nu) for nu in range(-8, 9, 2)]
    if comps != want or w["M"] != 7:
        print("the weights record's labels are not (p, v, c) in ascending order", file=sys.stderr)
        return 2
    wts = [hexw(h) for h in w["wts"]]
    k = int(w["k"])
    Z = arb(fmpq(1, 256)) if w["xia"] == "0.0625" else None
    if Z is None or str(w["Z"]) != "0.00390625":
        print("expects xi_a = 1/16", file=sys.stderr)
        return 2
    lam = arb(fmpq(*[int(t) for t in w["Lambda_mid"].split("/")])) + arb(fmpq(*[int(t) for t in w["Lambda_rad"].split("/")] if "/" in w["Lambda_rad"] else (int(w["Lambda_rad"]), 1)))
    lam = lam.upper()
    jac, box, steps, done = read_log(a.log, a.tag)
    if len(jac) != 51 * 17 or len(box) != 51:
        print(f"stop {a.tag}: {len(jac)} JAC entries and {len(box)} BOX entries, not 867 and 51", file=sys.stderr)
        return 2
    print(f"stop {a.tag}: steps {steps}, run finished with exit 0: {done}")
    slow = list(range(0, 8)) + list(range(16, 25))
    fast = list(range(8, 16))
    cols = list(range(17))
    Gs = cmat(jac, slow, cols)
    Gf = cmat(jac, fast, cols)
    if a.mutate == "S5":
        om = box[50]
        mus = list(range(-7, 8, 2))
        Gf = acb_mat(8, 17, [5 * Gf[i, j] + 4 * (1 + acb(0, 1) * mus[i] * om) * Gs[i, j] for i in range(8) for j in cols])
    Ginv, delta = neumann_inverse(Gs)
    print(f"delta = ||I - R G_slow||_inf <= {delta.str(8, radius=False)}")
    if Ginv is None:
        print("G_slow is not proved invertible")
        return 1
    H = Gf * Ginv
    gmax = max(Ginv[i, j].abs_upper().upper() for i in range(17) for j in range(17))
    hmax = max(H[i, j].abs_upper().upper() for i in range(8) for j in range(17))
    grad = max(max(Ginv[i, j].real.rad(), Ginv[i, j].imag.rad()) for i in range(17) for j in range(17))
    print(f"max |G_slow^-1| <= {gmax.str(8, radius=False)}, max radius {grad.str(3, radius=False)}, max |H| <= {hmax.str(8, radius=False)}")
    wp, wv, wc = wts[0:8], wts[8:16], wts[16:25]
    wj = wp + wc
    zj = [arb(1)] * 8 + [Z] * 9
    best = arb(0)
    for mu in range(8):
        s = sum((H[mu, j].abs_upper() * zj[j] / wj[j] for j in range(17)), arb(0))
        best = max(best, (wv[mu] * s).upper())
    rho = (lam / (1 - lam) * best).upper()
    print(f"Lambda <= {decimal_up(lam, 15)}")
    print(f"rho_6a <= {decimal_up(rho, 15)}")
    ref = 0.148046206504445
    print(f"jump.py's value {ref}; difference {float(rho.mid()) - ref:.3e}")
    if not rho < 1:
        print("rho_6a >= 1")
        return 1
    print("rho_6a < 1")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rho")
    r.add_argument("log")
    r.add_argument("weights")
    r.add_argument("--tag", default="x0.0625")
    r.add_argument("--mutate", default=None, choices=[None, "S5"])
    a = ap.parse_args()
    if a.cmd == "rho":
        return rho_cmd(a)
    return 2


if __name__ == "__main__":
    sys.exit(main())
