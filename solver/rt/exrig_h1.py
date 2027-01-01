"""H1 of step 1 (notes/SECOND_EXISTENCE_PROOF_STEPS.md): an enclosure of c1 = 1 + s c_hat from below on 0 <= s <= 1 for every
time of the stored orbit of solution 2 (data/exist2_orbit.json), in ball arithmetic.

    python3 exrig_h1.py [--first 0 --last 140] [--share R/M] [--ns 1000 --nu 100] [--csv OUT.csv] [--mutate=NAME]

Each window is taken through cone_defect.check_window, so the enclosure of c_hat is the one of `verify`: the candidate polynomial
(degree (K, N) in the window time u and in s) plus the error that `check_window` proves on the closed ellipse E, which contains
0 <= s <= 1 and all times of the window. On the real rectangle the polynomial is evaluated in balls at ns x nu points; between
them it moves by at most L_s ds + L_u du, with L_s = sum |c_kn| n^2 / h and L_u = sum k |c_kn| (|T_n| <= 1, |T_n'| <= n^2
on -1 <= t <= 1). The lower bound of 1 + s c_hat on the rectangle is the least point value minus those moves minus the error.
Exits 1 when a window's lower bound is not above 0, or when `check_window` fails.

Mutations (each must exit 1): noone (c in place of 1 + c: it is 0 at s = 0), shift (1 taken from the polynomial: the bound becomes -0.02), err (the error
radius scaled by 1e50), coarse (ns = 3, nu = 2: the Lipschitz move uses the margin up).
"""
import argparse
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cone_defect as cd
from flint import arb, arb_mat, ctx, fmpz

MUT = None
for _a in sys.argv[1:]:
    if _a.startswith("--mutate="):
        MUT = _a.split("=", 1)[1]


def lower(S, f, ns, nu):
    """(lower bound, upper bound) of the function f (Enc) on 0 <= s <= 1, 0 <= u <= 1, as arb."""
    p = ctx.prec
    ctx.prec = 120
    N, K = S.N, S.K
    h, sc = arb(13) / 20, arb(2) / 5
    ds, du = arb(1) / (2 * ns), arb(1) / (2 * nu)
    ts = []
    for i in range(ns):
        s = (2 * i + 1) * ds
        t = (s - sc) / h
        th = t.acos()
        ts.append([(th * n).cos() for n in range(N + 1)])
    Tm = arb_mat(ts).transpose()                                  # (N + 1) x ns
    C = arb_mat(f.c)                                              # (K + 1) x (N + 1)
    G = (C * Tm).transpose()                                      # ns x (K + 1): the time coefficients at each s
    U = arb_mat([[((2 * j + 1) * du) ** k for j in range(nu)] for k in range(K + 1)])
    V = G * U                                                     # ns x nu
    vals = V.entries()
    lo = min((v.lower() for v in vals), key=lambda x: x)
    hi = max((v.upper() for v in vals), key=lambda x: x)
    sa = arb(0)
    lu = arb(0)
    for k, row in enumerate(f.c):
        for n, v in enumerate(row):
            a = abs(v).upper()
            sa += a * n * n
            lu += a * k
    Ls, Lu = cd.up(sa / h), cd.up(lu)
    move = cd.up(Ls * ds + Lu * du)
    r = cd.up(f.r)
    ctx.prec = p
    return lo - move - r, hi + move + r, move, r


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit", nargs="?", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "exist2_orbit.json"))
    ap.add_argument("--first", type=int, default=0)
    ap.add_argument("--last", type=int, default=10 ** 6)
    ap.add_argument("--share", default="0/1", help="R/M: this process takes the windows j with j mod M = R")
    ap.add_argument("--ns", type=int, default=1000)
    ap.add_argument("--nu", type=int, default=100)
    ap.add_argument("--extra", default="120:12:60")
    ap.add_argument("--csv")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    MUT = a.mutate
    if MUT == "coarse":
        a.ns, a.nu = 3, 2
    rr, mm = (int(v) for v in a.share.split("/"))
    with open(a.orbit) as fh:
        st = json.load(fh)
    P, Nw, T = st["P"], st["Nw"], int(st["T"], 16)
    dN, dK, dP = (int(v) for v in a.extra.split(":"))
    parts = [(0, st["N"], st["K"])] + [tuple(v) for v in st.get("plan", [])]
    a.last = min(a.last, Nw)
    ctx.prec = P + dP + 32
    sc, sc2 = arb(fmpz(1)) / arb(fmpz(1 << P)), arb(fmpz(1)) / arb(fmpz(1 << (P + dP)))
    w_ball = (arb(fmpz(T)) / Nw) * sc
    nd2 = cd.Nodal(max(n for _, n, _ in parts) + dN, P + dP)
    t0 = time.time()
    rows_out, worst = [], None
    cur = {}
    for j, _, _, _, Fq, FW in cd.walk(st, a.last):
        if j < a.first or j % mm != rr:
            continue
        N, K = [(n, k) for jj, n, k in parts if jj <= j][-1]
        S = cur.get((N, K))
        if S is None:
            S = cur[(N, K)] = cd.Space(N + dN, K + dK)
        nd2 = cur.get(("nd", N)) or cur.setdefault(("nd", N), cd.Nodal(N + dN, P + dP))
        ser = lambda F: [[arb(fmpz(v)) * sc2 for v in row] for row in F]
        wide = lambda F: [[v << dP for v in row] + [0] * dN for row in F]
        keys = ("ch", "chi", "ichi", "beta", "Z", "M", "a", "ia")
        xq, xW = wide(Fq), wide(FW)
        cf = cd.Window.of(nd2, [nd2.to(r) for r in xq], [nd2.to(r) for r in xW], K + dK)
        rows = nd2.back([r for k in keys for r in cf.F[k]])
        n = K + dK + 1
        cand = {k: ser(rows[i * n:(i + 1) * n]) for i, k in enumerate(keys)}
        zero = [[0] * (N + dN + 1)] * dK
        cand["q"], cand["W"] = ser(xq + zero), ser(xW + zero)
        try:
            (rq, rW), info = cd.check_window(S, cand, w_ball, True, None)
        except cd.Failure as ex:
            print(f"FAIL: window {j + 1}: {ex}")
            sys.exit(1)
        coef = info["coef"]
        f = coef[3] if MUT == "noone" else coef[4]
        if MUT == "shift":
            f = f - S.const(arb(1))
        if MUT == "err":
            f = f.widen(arb(10) ** 50 * info["c_hat"])
        lo, hi, move, r = lower(S, f, a.ns, a.nu)
        ok = lo > 0
        num = lambda v: f"{float(v.lower() if v < 0 else v.upper()):.6e}"
        rows_out.append([j + 1, num(lo), num(hi), num(move), num(r)])
        print(f"window {j + 1}: 1 + s c_hat in [{float(lo.lower()):.6f}, {float(hi.upper()):.6f}], Lipschitz move {float(move.upper()):.2e}, "
              f"error {float(r.upper()):.2e}, residual q {rq.str(2, radius=False)} W {rW.str(2, radius=False)}  {time.time() - t0:.0f} s "
              f"{'ok' if ok else 'NOT POSITIVE'}", flush=True)
        worst = lo if worst is None or lo < worst else worst
        if not ok:
            print(f"FAIL: window {j + 1}")
            sys.exit(1)
    if a.csv:
        import csv
        with open(a.csv, "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow("window,lower,upper,lipschitz_move,error".split(","))
            w.writerows(rows_out)
    print(f"{len(rows_out)} windows, least lower bound {float(worst.lower()):.6f}" if worst is not None else "no windows")
    print("PASS")


if __name__ == "__main__":
    main()
