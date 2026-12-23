#!/usr/bin/env python3
"""Tests on capd_flow's runs of the point certificate's path (inputs from box_start.py). Exact rational arithmetic; no
python-flint and no code of the certificate.

    box_test.py at <c1.log> <tag> <at.json> [--expect=miss]
        the state and the derivative columns at a stop against box_start.py's own enclosures there: both enclose y+ and
        dy+/dx over X', so every component must overlap
    box_test.py end <point.log> <c1.log> <tag> <box2.json> [--expect=miss] [--mutate=stored]
        at the path's end, the point run's state against the stored run's centre set and the C^1 run's columns against
        its first derivatives at the centre: every component must overlap. --mutate=stored: the stored run's first
        component moved by three times the two radii together; must fail
    box_test.py zero <point.log> <c1.log> <tag> <chart.json> [--json=f.json] [--mutate=shift|loose|chart|start]
        the Krawczyk test of J(x) = 0 on X': K = -Y J(0) + (1 - Y J'(X')) X' in the interior of X', with
        J_nu = P_nu - conj(P_-nu) at the real end point (xi_1 J is the certificate's g). If it passes, J has exactly one
        zero in p^ + T X', and J' is non-singular there. --mutate=shift: J(0) + 2 X'_0 dJ/dx_0, so the zero lies 2
        half-widths away in x_0; --mutate=loose: the largest derivative's interval widened by its own size. Before the
        test, the runs are tied to X': the start file c1.txt beside the chart must have r0 covering X', the C^1 log's
        start must enclose that file's set and columns, and the point run must start inside it. --mutate=chart: X'
        doubled; --mutate=start: the log's start shifted by 2 X'_0 along column 0. All four must fail
    box_test.py inside <chart.json> <box2.json> [--mutate=wide]
        whether p^ + T X' lies in the stored certificate's box, the image of X under p^ + C x + Gamma[x, x] / 2. "zero"
        then proves again that a zero exists there, not that X has only one. --mutate=wide: x_0 up to 10 times X's
Exit 0 if the test gives what is expected, 3 otherwise.
"""
import json
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import flow_io as F  # noqa: E402
S = F.S


def opt(k, d=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{k}="):
            return a.split("=", 1)[1]
    return d


def neg(a):
    return (-a[1], -a[0])


def comp_name(M, i):
    k, part = divmod(i, 2)
    no = M + 1
    if k == F.ncomp(M):
        return "w"
    kind, h = ("P", 2 * k - M) if k < no else ("V", 2 * (k - no) - M) if k < 2 * no else ("c", 2 * (k - 2 * no) - M - 1)
    return f"{'Re' if part == 0 else 'Im'} {kind}_{h}"


def tally_run(M, box, jac, x, V):
    t, tv = F.Tally(), F.Tally()
    for i in range(len(x)):
        t.add(comp_name(M, i), box[i], x[i])
    for k, col in enumerate(V):
        for i, v in enumerate(col):
            tv.add(f"d{comp_name(M, i)}/dx_{k}", jac[i, k], v)
    return t, tv


def finish(tallies):
    miss = [n for t in tallies for n in t.miss]
    for t, name in zip(tallies, ("state", "derivatives")):
        print(f"{name}: {t.line()}")
    want = opt("expect", "overlap")
    good = bool(miss) if want == "miss" else not miss
    if miss:
        print(f"disjoint: {len(miss)}, first {', '.join(miss[:4])}")
    print(f"VERDICT (expected: {want}): {'PASS' if good else 'FAIL'}")
    return 0 if good else 3


def iv(a):
    return (Fraction(a[0]), Fraction(a[1]))


def at(log, tag, ref):
    box, jac = F.read_log(log)[:2]
    d = F.load(ref)
    return finish(tally_run(d["M"], box[tag], jac[tag], [iv(v) for v in d["x"]], [[iv(v) for v in c] for c in d["V"]]))


def stored_end(fn):
    """the stored run's centre state and first derivatives in the variables P, V, c, w at xi_1 (real)"""
    d = F.load(fn)
    M, s, xi = d["M"], d["sets"], Fraction(d["path"][3])
    nc, n, m, no = F.ncomp(M), len(s["c"]), len(s["pdx"]), d["M"] + 1

    def flt(r):
        return [(Fraction(float.fromhex(v)),) * 2 for v in r]
    Qq = F.matvec([flt(r) for r in s["Q"]], [S.arb_str(v) for v in s["q"]])
    QV, qV = [flt(r) for r in s["QV"]], [[S.arb_str(v) for v in r] for r in s["qV"]]
    y = [[S.iadd(S.arb_str(s["c"][k][p]), Qq[k + p * n]) for p in (0, 1)] for k in range(n)]
    cols = []
    for j in range(m):
        e = F.matvec(QV, [r[j] for r in qV])
        cols.append([[S.iadd(S.arb_str(s["cV"][k][j][p]), e[k + p * n]) for p in (0, 1)] for k in range(n)])

    def convert(z, dw=None):
        a = y if dw is None else z
        w = y[nc][0]
        P = [[F.scale(v, 1 / xi) for v in a[i]] for i in range(no)]
        P0 = [[F.scale(v, 1 / xi) for v in y[i]] for i in range(no)]
        V = []
        for i in range(no):
            mu = 2 * i - M
            mw = S.imul((Fraction(mu),) * 2, w)
            q = [F.scale(v, 1 / xi ** 2) for v in a[no + i]]
            r = [S.iadd(S.iadd(q[0], neg(P[i][0])), S.imul(mw, P[i][1])),
                 S.iadd(S.iadd(q[1], neg(P[i][1])), neg(S.imul(mw, P[i][0])))]
            if dw is not None:
                md = S.imul((Fraction(mu),) * 2, dw)
                r = [S.iadd(r[0], S.imul(md, P0[i][1])), S.iadd(r[1], neg(S.imul(md, P0[i][0])))]
            V.append(r)
        C = [list(a[2 * no + j]) for j in range(M + 2)]
        if dw is None:
            z0 = C[(M + 1) // 2]
            z0[0] = S.iadd(z0[0], (Fraction(-1),) * 2)
        return [v for r in P + V + C for v in r] + [w if dw is None else dw]
    return M, convert(None), [convert(c, c[nc][0]) for c in cols]


def end(point, c1, tag, ref):
    M, x, V = stored_end(ref)
    mine = F.read_log(point)[0][tag]
    if opt("mutate") == "stored":
        x[0] = S.iadd(x[0], (3 * (S.rad(x[0]) + S.rad(mine[0])),) * 2)
    return finish(tally_run(M, mine, F.read_log(c1)[1][tag], x, V))


def solve_inverse(A):
    """an approximate inverse in rationals: Gauss-Jordan with rows of 40-digit fractions"""
    n = len(A)
    R = [[Fraction(v) for v in r] + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for c in range(n):
        p = max(range(c, n), key=lambda i: abs(R[i][c]))
        R[c], R[p] = R[p], R[c]
        R[c] = [v / R[c][c] for v in R[c]]
        for i in range(n):
            if i != c and R[i][c]:
                f = R[i][c]
                R[i] = [a - f * b for a, b in zip(R[i], R[c])]
    return [[Fraction(f"{float(v):.17e}") for v in r[n:]] for r in R]


def read_start(fn):
    """(x, C, D, r0) of box_start.py's C^1 start set, as intervals"""
    x, C, D, r0 = {}, {}, {}, {}
    with open(fn) as fh:
        for ln in fh:
            p = ln.split()
            if p and p[0] in ("x", "r0"):
                (x if p[0] == "x" else r0)[int(p[1])] = (Fraction(p[2]), Fraction(p[3]))
            elif p and p[0] in ("C", "D"):
                (C if p[0] == "C" else D)[int(p[1]), int(p[2])] = (Fraction(p[3]), Fraction(p[4]))
    return x, C, D, r0


def tied(chart, X, box_p, box_c, jac_c):
    """whether the runs started from X': r0 covers it, the C^1 log's start encloses the start file, the point is inside"""
    x, C, D, r0 = read_start(os.path.join(os.path.dirname(os.path.abspath(chart)), "c1.txt"))

    def holds(a, b):
        return a[0] <= b[0] and b[1] <= a[1]
    wide = [k for k in range(len(X)) if not holds(r0[k], (-X[k], X[k]))]
    if opt("mutate") == "start":
        box_c = {i: S.iadd(v, S.imul((2 * X[0],) * 2, C[i, 0])) for i, v in box_c.items()}
    off = []
    for i, v in x.items():
        for k in range(len(X)):
            v = S.iadd(v, S.imul(C[i, k], r0[k]))
        if not (holds(box_c[i], v) and holds(box_c[i], box_p[i])):
            off.append(i)
    cols = [q for q, v in D.items() if not holds(jac_c[q], v)]
    print(f"  the runs' start: r0 covers X' in {len(X) - len(wide)} of {len(X)}, the C^1 log's start encloses the start set "
          f"and the point run's in {len(x) - len(off)} of {len(x)}, its columns in {len(D) - len(cols)} of {len(D)}")
    return not (wide or off or cols)


def zero(point, c1, tag, chart):
    ch = F.load(chart)
    M, X = ch["M"], [Fraction(v) * (2 if opt("mutate") == "chart" else 1) for v in ch["X"]]
    m = M + 1
    (box_p, *_), (box_c, jac_c, *_) = F.read_log(point), F.read_log(c1)
    y, jac = box_p[tag], jac_c[tag]
    start = tied(chart, X, box_p["start"], box_c["start"], jac_c["start"])

    def jump(get):
        out = []
        for nu in range(1, M + 1, 2):
            a, b = (nu + M), (M - nu)                    # the index of Re P_nu and of Re P_-nu
            out += [S.iadd(get(a), neg(get(b))), S.iadd(get(a + 1), get(b + 1))]
        return out
    J0 = jump(lambda i: y[i])
    D = [jump(lambda i, k=k: jac[i, k]) for k in range(m)]
    D = [[D[k][i] for k in range(m)] for i in range(m)]
    Y = solve_inverse([[S.mid(v) for v in r] for r in D])
    if opt("mutate") == "shift":
        J0 = [S.iadd(a, S.imul((2 * X[0],) * 2, r[0])) for a, r in zip(J0, D)]
    if opt("mutate") == "loose":
        i, k = max(((i, k) for i in range(m) for k in range(m)), key=lambda q: abs(S.mid(D[q[0]][q[1]])))
        e = abs(S.mid(D[i][k]))
        D[i][k] = S.iadd(D[i][k], (-e, e))
    ok, rows = True, []
    for i in range(m):
        c = r = Fraction(0)
        for j in range(m):
            c += abs(Y[i][j]) * max(abs(J0[j][0]), abs(J0[j][1]))
        for k in range(m):
            e = (Fraction(int(i == k)),) * 2
            for j in range(m):
                e = S.iadd(e, neg(S.imul((Y[i][j],) * 2, D[j][k])))
            r += max(abs(e[0]), abs(e[1])) * X[k]
        good = c + r < X[i]
        ok = ok and good
        rows.append(dict(coord=i, half_width=float(X[i]), centre=float(c / X[i]), slope=float(r / X[i]), ok=good))
        print(f"  x_{i}: half-width {float(X[i]):.2e}, |Y J(0)| / width {float(c / X[i]):.3e}, |1 - Y J'| X' / width "
              f"{float(r / X[i]):.3e}: {'inside' if good else 'NOT inside'}")
    ok = ok and start
    print(f"KRAWCZYK ON X' ({tag}): {'PASS: exactly one zero, J non-singular' if ok else 'FAIL'}")
    if opt("json"):
        with open(opt("json"), "w") as fh:
            rec = dict(M=M, tag=tag, rows=rows, start_tied=start, passed=ok, point=os.path.basename(point), c1=os.path.basename(c1))
            json.dump(rec, fh, indent=1)
    return 0 if ok else 3


def inside(chart, ref):
    ch, d = F.load(chart), F.load(ref)
    X1, X = [Fraction(v) for v in ch["X"]], [Fraction(d["h"])] * 2 + [Fraction(w) for w in d["w"] for _ in range(2)]
    if opt("mutate") == "wide":
        X1[0] = 10 * X[0]
    ok = ch["p"] == d["p"]
    print(f"the same centre: {ok}")
    for i in range(len(X)):
        size = X1[i]
        if i >= 2:
            T, C, G = (r[i - 2] for r in (ch["T"][2:], d["C"], d["Gamma"]))
            size += sum(max(map(abs, S.iadd((Fraction(a),) * 2, neg(S.arb_str(b))))) * h for a, b, h in zip(T, C, X1))
            g = [max(map(abs, S.arb_str(v))) for v in G]
            size += (g[0] * X1[0] ** 2 + 2 * g[1] * X1[0] * X1[1] + g[2] * X1[1] ** 2) / 2
        good = size < X[i]
        ok = ok and good
        print(f"  x_{i}: X' reaches {float(size):.4e} in the stored chart, X {float(X[i]):.0e}: "
              f"{'inside' if good else 'NOT inside'}")
    print(f"X' IN X: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 3


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    cmd = {"at": (at, 3), "end": (end, 4), "zero": (zero, 4), "inside": (inside, 2)}.get(args[0] if args else "")
    if not cmd or len(args) != cmd[1] + 1:
        print(__doc__)
        return 2
    return cmd[0](*args[1:])


if __name__ == "__main__":
    sys.exit(main())
